"""Reproducible run directories for hardware (and stand-in) executions.

A run directory ``<root>/<run_id>/`` keeps everything needed to check,
re-fetch and re-analyse an experiment without the Python session that
submitted it::

    manifest.json                    RunManifest (schema_version 1)
    circuits/<basis>_measured.qpy    measured circuit(s), plus a .txt drawing
    circuits/<basis>_transpiled.qpy  compiled circuit(s), plus a .txt drawing
    predictions.json                 optional reference predictions
    counts/<basis>.json              canonical counts, written by fetch_results
    analysis/                        written by analyse_run

Workflow: :func:`create_run` compiles offline and writes the directory
(nothing is submitted); :func:`submit_run` submits the recorded plans through
the executor (its own submission lock applies) and calls :func:`record_jobs`;
:func:`fetch_results` collects finished jobs, from in-memory handles or by job
id in a later session; :func:`analyse_run` decodes the stored counts.

Conventions: count keys use the package format (registers in reverse
creation order, each most-significant bit first; record bit ``j`` is term
``j``, bit 0 means ``s = +1``), so stored counts decode with
:func:`execution.decode_counts` and
:func:`measurements.conditioned_energy_from_counts`.  IonQ random-basis runs
store every instance circuit in one QPY file (instance order) and the job
grouping in the job record.

The manifest is JSON with sorted keys.  It stores IBM profile and instance
*names* only; option mappings are scrubbed of credential-like keys
(:data:`config.SECRET_MARKERS`) before anything is written.
"""

from __future__ import annotations

from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import dataclass, field, fields, replace
from datetime import datetime, timezone
import json
import math
from pathlib import Path
import re
import subprocess
from typing import Any
import uuid

import numpy as np
import pandas as pd
from qiskit import QuantumCircuit, qpy

from .circuits import CircuitBundle, add_final_measurements, build_tfim_circuit
from .config import SECRET_MARKERS
from .execution import CircuitExecution, decode_counts
from .executors.base import ExecutionJob, check_basis, job_status_name
from .measurements import conditioned_energy_from_counts
from .models import TFIMSpec
from .protocols import ITEProtocol
from .workflows import (
    bundle_description,
    circuit_resources,
    environment_report,
    lattice_description,
    lattice_label,
)

SCHEMA_VERSION = 1
MANIFEST_NAME = "manifest.json"
#: Circuit files of a run: ``circuits/<basis>_<stage>.qpy``.
CIRCUIT_STAGES = ("measured", "transpiled", "readout_calibration")
REDACTED = "<redacted>"
DONE = "DONE"
RETRIEVE_FAILED = "RETRIEVE_FAILED"

_EXECUTOR_OPTION_ATTRIBUTES: Mapping[str, tuple[str, ...]] = {
    "ibm": ("initial_layout", "require_swap_free", "seed_transpiler", "readout_calibration"),
    "ionq": ("noise_model", "error_mitigation", "input_instances", "mixed_input"),
}


# --------------------------------------------------------------- JSON helpers
def json_safe(value: Any) -> Any:
    """Convert ``value`` to JSON-native types (NaN becomes ``None``)."""

    if isinstance(value, Mapping):
        return {str(key): json_safe(item) for key, item in value.items()}
    if isinstance(value, (set, frozenset)):
        return sorted((json_safe(item) for item in value), key=repr)
    if isinstance(value, (list, tuple)):
        return [json_safe(item) for item in value]
    if isinstance(value, np.ndarray):
        return json_safe(value.tolist())
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    if isinstance(value, (int, np.integer)):
        return int(value)
    if isinstance(value, (float, np.floating)):
        number = float(value)
        return None if math.isnan(number) else number
    if value is None or isinstance(value, str):
        return value
    if isinstance(value, Path):
        return str(value)
    name = getattr(value, "name", None)  # enums such as JobStatus / ErrorMitigation
    return str(name) if isinstance(name, str) else str(value)


def redact_secrets(value: Any) -> Any:
    """Replace values stored under credential-like keys by ``"<redacted>"``."""

    if isinstance(value, Mapping):
        output = {}
        for key, item in value.items():
            lowered = str(key).lower()
            if any(marker in lowered for marker in SECRET_MARKERS):
                output[str(key)] = REDACTED
            else:
                output[str(key)] = redact_secrets(item)
        return output
    if isinstance(value, (list, tuple)):
        return [redact_secrets(item) for item in value]
    return value


def _clean(value: Any) -> Any:
    return redact_secrets(json_safe(value))


def _write_json(path: Path, value: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def _utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _safe_name(text: Any) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", str(text)).strip("_") or "run"


def _tupleize(value: Any) -> Any:
    if isinstance(value, list):
        return tuple(_tupleize(item) for item in value)
    return value


# ------------------------------------------------------------------ records
@dataclass(frozen=True)
class JobRecord:
    """Provider job(s) of one measurement basis.

    ``status`` is the provider status (``"QUEUED"``, ``"DONE"``, ...) or
    ``"RETRIEVE_FAILED"``.  ``counts_path`` is relative to the run directory
    and set once counts are stored.  ``metadata`` keeps what re-fetching
    needs (IonQ job grouping, instance shots and basis bits).
    """

    basis: str
    job_ids: tuple[str, ...]
    status: str = "SUBMITTED"
    submitted_utc: str | None = None
    shots: int | None = None
    usage_seconds: float | None = None
    counts_path: str | None = None
    metadata: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        object.__setattr__(self, "basis", check_basis(self.basis))
        object.__setattr__(self, "job_ids", tuple(str(value) for value in self.job_ids))
        object.__setattr__(self, "status", str(self.status).upper())
        object.__setattr__(self, "metadata", _clean(self.metadata))

    def to_dict(self) -> dict[str, Any]:
        return {
            "basis": self.basis,
            "job_ids": list(self.job_ids),
            "status": self.status,
            "submitted_utc": self.submitted_utc,
            "shots": self.shots,
            "usage_seconds": self.usage_seconds,
            "counts_path": self.counts_path,
            "metadata": self.metadata,
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> JobRecord:
        _reject_unknown(cls, data, "job record")
        return cls(**{**data, "job_ids": tuple(data.get("job_ids", ()))})


@dataclass(frozen=True)
class RunManifest:
    """Everything recorded about a run except circuits and counts (schema 1).

    Dictionary fields are stored JSON-normalised (tuples become lists, NaN
    becomes ``None``) and with credential-like keys redacted, so a manifest
    read back from disk compares equal to the one written.
    """

    run_id: str
    created_utc: str
    provider: str
    backend: str
    shots: int
    bases: tuple[str, ...]
    optimization_level: int | None = None
    seed: int | None = None
    local_backend: bool = False
    git: dict[str, Any] = field(default_factory=dict)
    package_version: str | None = None
    environment: dict[str, Any] = field(default_factory=dict)
    account: dict[str, Any] = field(default_factory=dict)
    provider_options: dict[str, Any] = field(default_factory=dict)
    sampler_options: dict[str, Any] | None = None
    input_strategy: str | None = None
    model: dict[str, Any] = field(default_factory=dict)
    protocol: dict[str, Any] = field(default_factory=dict)
    bundle: dict[str, Any] = field(default_factory=dict)
    calibration: dict[str, Any] | None = None
    compile_stats: dict[str, Any] = field(default_factory=dict)
    jobs: tuple[JobRecord, ...] = ()
    notes: str | None = None
    schema_version: int = SCHEMA_VERSION

    def __post_init__(self) -> None:
        if self.schema_version != SCHEMA_VERSION:
            raise ValueError(
                f"Unsupported run manifest schema_version {self.schema_version!r}; "
                f"this package reads version {SCHEMA_VERSION}."
            )
        object.__setattr__(self, "bases", tuple(check_basis(basis) for basis in self.bases))
        for name in (
            "git",
            "environment",
            "account",
            "provider_options",
            "model",
            "protocol",
            "bundle",
            "compile_stats",
        ):
            object.__setattr__(self, name, _clean(getattr(self, name)))
        for name in ("sampler_options", "calibration"):
            value = getattr(self, name)
            object.__setattr__(self, name, None if value is None else _clean(value))
        jobs = tuple(
            job if isinstance(job, JobRecord) else JobRecord.from_dict(job) for job in self.jobs
        )
        object.__setattr__(self, "jobs", jobs)

    def job(self, basis: str) -> JobRecord | None:
        basis = check_basis(basis)
        return next((job for job in self.jobs if job.basis == basis), None)

    def to_dict(self) -> dict[str, Any]:
        output: dict[str, Any] = {}
        for item in fields(self):
            value = getattr(self, item.name)
            if item.name == "jobs":
                value = [job.to_dict() for job in value]
            elif item.name == "bases":
                value = list(value)
            output[item.name] = value
        return output

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> RunManifest:
        _reject_unknown(cls, data, "run manifest")
        values = dict(data)
        values["bases"] = tuple(values.get("bases", ()))
        values["jobs"] = tuple(JobRecord.from_dict(job) for job in values.get("jobs", ()))
        return cls(**values)


def _reject_unknown(cls: type, data: Mapping[str, Any], label: str) -> None:
    unknown = sorted(set(data) - {item.name for item in fields(cls)})
    if unknown:
        raise ValueError(f"Unknown {label} field(s) {unknown}; written by a newer version?")


@dataclass
class Run:
    """A run directory and its manifest.

    ``plans`` holds the compile plans of this session (not serialised), so
    :func:`submit_run` sends exactly the circuits stored in ``circuits/``.
    """

    path: Path
    manifest: RunManifest
    plans: dict[str, Any] = field(default_factory=dict, repr=False, compare=False)

    @property
    def run_id(self) -> str:
        return self.manifest.run_id

    @property
    def manifest_path(self) -> Path:
        return self.path / MANIFEST_NAME

    def save(self) -> Path:
        _write_json(self.manifest_path, self.manifest.to_dict())
        return self.manifest_path

    def circuit_path(self, basis: str, stage: str = "measured") -> Path:
        if stage not in CIRCUIT_STAGES:
            raise ValueError(f"stage must be one of {list(CIRCUIT_STAGES)}.")
        return self.path / "circuits" / f"{check_basis(basis)}_{stage}.qpy"

    def load_circuits(self, basis: str, stage: str = "measured") -> list[QuantumCircuit]:
        """Stored circuits of one basis and stage (empty if none were stored)."""

        path = self.circuit_path(basis, stage)
        if not path.exists():
            return []
        with path.open("rb") as handle:
            return list(qpy.load(handle))

    def counts_path(self, basis: str) -> Path:
        return self.path / "counts" / f"{check_basis(basis)}.json"

    def load_counts(self, basis: str) -> dict[str, int] | None:
        path = self.counts_path(basis)
        if not path.exists():
            return None
        payload = json.loads(path.read_text(encoding="utf-8"))
        return {str(key): int(value) for key, value in payload["counts"].items()}

    def load_readout_calibration_counts(self, basis: str) -> dict[str, Any] | None:
        """Raw counts of a basis job's readout-calibration circuits, else ``None``.

        ``{"qubits": [...], "counts": {"0": {...}, "1": {...}}, "job_id": ...}``:
        the all-|0> and all-|1> circuits of IBM ``readout_calibration``, as
        stored with the basis's counts; classical bit ``k`` reads ``qubits[k]``.
        """

        path = self.counts_path(basis)
        if not path.exists():
            return None
        payload = json.loads(path.read_text(encoding="utf-8"))
        data = (payload.get("metadata") or {}).get("readout_calibration")
        if not data:
            return None
        return {
            "qubits": [int(qubit) for qubit in data["qubits"]],
            "counts": data["counts"],
            "job_id": payload.get("job_id"),
        }

    def load_readout_calibration(self, basis: str) -> Any:
        """Same-job readout calibration stored with a basis's counts, else ``None``.

        Returns a :class:`.mitigation.ReadoutCalibration` built from the
        counts of the job's calibration circuits (IBM ``readout_calibration``).
        """

        data = self.load_readout_calibration_counts(basis)
        if data is None:
            return None
        from .mitigation import ReadoutCalibration

        counts = data["counts"]
        return ReadoutCalibration.from_counts(
            counts["0"],
            counts["1"],
            data["qubits"],
            source=f"same-job calibration of the {check_basis(basis)} job {data['job_id']}",
        )

    def load_predictions(self) -> Any:
        path = self.path / "predictions.json"
        return json.loads(path.read_text(encoding="utf-8")) if path.exists() else None

    # Method form of the run lifecycle. Each method calls the module function of the
    # same step, which stays the implementation and keeps working on its own.

    @classmethod
    def create(cls, bundle: CircuitBundle, executor: Any, **options: Any) -> Run:
        """Compile every basis offline and write a new run directory; see :func:`create_run`."""
        return create_run(bundle, executor, **options)

    @classmethod
    def load(cls, path: str | Path) -> Run:
        """Read a run directory or its ``manifest.json``; see :func:`load_run`."""
        return load_run(path)

    def rebuild_bundle(self) -> CircuitBundle:
        """Rebuild the circuit bundle from the manifest; see :func:`rebuild_bundle`."""
        return rebuild_bundle(self)

    def submit(
        self, executor: Any, bundle: CircuitBundle | None = None
    ) -> dict[str, ExecutionJob]:
        """Submit every basis and record the jobs; see :func:`submit_run`.

        ``bundle`` defaults to the one rebuilt from the manifest.
        """
        return submit_run(self, executor, bundle if bundle is not None else rebuild_bundle(self))

    def refresh(self, *, executor: Any = None) -> dict[str, str]:
        """Ask the provider for the status of unfinished jobs; see :func:`refresh_status`."""
        return refresh_status(self, executor=executor)

    def fetch(self, **options: Any) -> dict[str, CircuitExecution]:
        """Collect finished jobs and store their counts; see :func:`fetch_results`."""
        return fetch_results(self, **options)

    def analyse(self, **options: Any) -> dict[str, Any]:
        """Decode the stored counts and estimate class energies; see :func:`analyse_run`."""
        return analyse_run(self, **options)


def _as_run(run: Run | str | Path) -> Run:
    return run if isinstance(run, Run) else load_run(run)


# ------------------------------------------------------- descriptions / env
def git_info(path: str | Path | None = None) -> dict[str, Any]:
    """Commit and dirty flag of the git checkout containing ``path``.

    ``dirty`` ignores untracked files (run directories inside the checkout
    would otherwise always count).  Without git or outside a checkout both
    values are ``None``.
    """

    directory = Path(path) if path is not None else Path(__file__).resolve().parent
    try:
        commit = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=directory,
            capture_output=True,
            text=True,
            timeout=10,
            check=True,
        ).stdout.strip()
        status = subprocess.run(
            ["git", "status", "--porcelain", "--untracked-files=no"],
            cwd=directory,
            capture_output=True,
            text=True,
            timeout=10,
            check=True,
        ).stdout
    except (OSError, subprocess.SubprocessError):
        return {"commit": None, "dirty": None}
    return {"commit": commit or None, "dirty": bool(status.strip())}


def model_description(spec: TFIMSpec) -> dict[str, Any]:
    """Model fields needed to rebuild ``spec`` (plus ``spec.describe()`` when defined)."""

    lattice = spec.lattice
    description: dict[str, Any] = {
        "model": "tfim",
        "lattice": {
            **lattice_description(lattice),
            "label": lattice_label(lattice),
            "num_vertices": int(lattice.num_vertices),
            "edges": [list(edge) for edge in lattice.edges],
        },
        "gamma": list(spec.gamma),
        "eta": list(spec.eta),
        "compiled_bond_signs": list(spec.compiled_bond_signs),
    }
    describe = getattr(spec, "describe", None)
    if callable(describe):
        description["spec"] = describe()
    return _clean(description)


def spec_from_model(model: Mapping[str, Any]) -> TFIMSpec:
    """Rebuild a :class:`TFIMSpec` from :func:`model_description` output."""

    from_description = getattr(TFIMSpec, "from_description", None)
    if model.get("spec") is not None and callable(from_description):
        spec = from_description(model["spec"])
    else:
        lattice = dict(model["lattice"])
        gamma = tuple(float(value) for value in model["gamma"])
        eta = tuple(float(value) for value in model["eta"])
        signs = tuple(int(value) for value in model["compiled_bond_signs"])
        if lattice.get("kind", "rectangular") == "rectangular" and "rows" in lattice:
            spec = TFIMSpec.rectangular(
                int(lattice["rows"]),
                int(lattice["cols"]),
                gamma=gamma,
                eta=eta,
                compiled_bond_signs=signs,
                boundary=str(lattice.get("boundary", "open")),
            )
        else:
            from . import topology

            builder = getattr(topology, "lattice_from_description", None)
            if not callable(builder):
                raise ValueError(
                    f"Cannot rebuild a {lattice.get('kind')!r} lattice: this version has no "
                    "topology.lattice_from_description; pass bundle= explicitly."
                )
            spec = TFIMSpec(
                lattice=builder(lattice), gamma=gamma, eta=eta, compiled_bond_signs=signs
            )
    edges = [list(edge) for edge in spec.lattice.edges]
    if edges != model["lattice"]["edges"] or list(spec.gamma) != list(model["gamma"]):
        raise ValueError(
            "The rebuilt model does not match the manifest (edges or couplings differ)."
        )
    return spec


def protocol_from_dict(values: Mapping[str, Any]) -> ITEProtocol:
    """Rebuild an :class:`ITEProtocol` from ``dataclasses.asdict`` output."""

    names = {item.name for item in fields(ITEProtocol)}
    unknown = sorted(set(values) - names)
    if unknown:
        raise ValueError(f"Protocol field(s) {unknown} are not known to this version.")
    return ITEProtocol(**{key: _tupleize(value) for key, value in values.items()})


def _protocol_dict(protocol: ITEProtocol) -> dict[str, Any]:
    return {item.name: getattr(protocol, item.name) for item in fields(protocol)}


def _rebuild_generic(
    spec: TFIMSpec, protocol: ITEProtocol, bundle_info: Mapping[str, Any]
) -> CircuitBundle:
    return build_tfim_circuit(spec, protocol)


def _rebuild_heavy_hex(
    spec: TFIMSpec, protocol: ITEProtocol, bundle_info: Mapping[str, Any]
) -> CircuitBundle:
    """Rebuild from the embedding JSON and gate order that ``build_heavy_hex_bundle`` stores.

    Manifests without ``heavy_hex_gate_order`` predate the option and used ``"compact"``.
    """

    from .heavy_hex import HoneycombEmbedding
    from .workflows import heavy_hex_bundle

    data = bundle_info.get("heavy_hex_embedding")
    if data is None:
        raise ValueError(
            "The manifest's bundle section has no heavy_hex_embedding; pass bundle= explicitly."
        )
    basis_bits = protocol.basis_bits if protocol.input_mode == "basis" else None
    return heavy_hex_bundle(
        HoneycombEmbedding.from_dict(data),
        spec,
        protocol.beta,
        protocol.input_mode,
        basis_bits,
        gate_order=bundle_info.get("heavy_hex_gate_order", "compact"),
    )


#: Bundle kind -> ``rebuilder(spec, protocol, bundle_info) -> CircuitBundle``.
#: ``bundle_info`` is the manifest's ``bundle`` section (kind, physical
#: layout, layout backend, heavy-hex embedding and gate order).  Register a rebuilder for
#: new bundle kinds to analyse their runs without passing ``bundle=``.
BUNDLE_REBUILDERS: dict[
    str, Callable[[TFIMSpec, ITEProtocol, Mapping[str, Any]], CircuitBundle]
] = {
    "generic": _rebuild_generic,
    "heavy_hex": _rebuild_heavy_hex,
}


def rebuild_bundle(run: Run | str | Path) -> CircuitBundle:
    """Rebuild the run's :class:`CircuitBundle` from its manifest.

    The rebuilt bundle's measured register structure is checked against the
    stored measured circuit of the first basis.
    """

    run = _as_run(run)
    manifest = run.manifest
    kind = str(manifest.bundle.get("kind", "generic"))
    rebuilder = BUNDLE_REBUILDERS.get(kind)
    if rebuilder is None:
        raise ValueError(
            f"No bundle rebuilder registered for kind {kind!r} (known: "
            f"{sorted(BUNDLE_REBUILDERS)}). Register one in runs.BUNDLE_REBUILDERS or "
            "pass bundle= explicitly."
        )
    bundle = rebuilder(
        spec_from_model(manifest.model), protocol_from_dict(manifest.protocol), manifest.bundle
    )
    for basis in manifest.bases:
        stored = run.load_circuits(basis, "measured")
        if stored:
            expected = add_final_measurements(bundle, basis)
            shape = [(register.name, register.size) for register in expected.cregs]
            found = [(register.name, register.size) for register in stored[0].cregs]
            if shape != found:
                raise ValueError(
                    f"Rebuilt bundle measures registers {shape} in basis {basis!r}, but the run "
                    f"stored {found}; the manifest does not describe these circuits."
                )
            break
    return bundle


def executor_options(executor: Any) -> dict[str, Any]:
    """Provider-specific executor settings worth recording (never credentials)."""

    names = _EXECUTOR_OPTION_ATTRIBUTES.get(str(getattr(executor, "provider", "")), ())
    return _clean({name: getattr(executor, name) for name in names if hasattr(executor, name)})


# ------------------------------------------------------------ plan helpers
def _plan_circuits(plan: Any) -> tuple[list[QuantumCircuit], list[QuantumCircuit]]:
    instances = getattr(plan, "instances", None)
    if instances is not None:  # IonQPlan: one CompiledPlan per input instance
        return (
            [item.measured_circuit for item in instances],
            [item.transpiled_circuit for item in instances],
        )
    return [plan.measured_circuit], [plan.transpiled_circuit]


def _save_circuits(path: Path, circuits: Sequence[QuantumCircuit]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("wb") as handle:
        qpy.dump(list(circuits), handle)
    header = f"# {len(circuits)} circuit(s); drawing of circuit 0\n"
    drawing = str(circuits[0].draw(output="text", fold=160))
    path.with_suffix(".txt").write_text(header + drawing + "\n", encoding="utf-8")


def _local_backend(executor: Any, plans: Mapping[str, Any]) -> bool:
    provider = str(getattr(executor, "provider", ""))
    if provider in ("aer", "planted"):
        return True
    if provider == "ionq":
        return not bool(getattr(executor, "remote", True))
    if provider == "ibm":
        return any(
            bool(getattr(plan, "metadata", {}).get("local_backend")) for plan in plans.values()
        )
    return False


def _calibration(plans: Mapping[str, Any]) -> dict[str, Any] | None:
    backend = next(
        (plan.backend for plan in plans.values() if getattr(plan, "backend", None) is not None),
        None,
    )
    if backend is None:
        return None
    from .executors.ibm import calibration_snapshot

    qubits = sorted(
        {int(qubit) for plan in plans.values() for qubit in getattr(plan, "physical_qubits", ())}
    )
    try:
        return calibration_snapshot(backend, qubits)
    except Exception as exc:  # noqa: BLE001 - calibration is informative, never fatal
        return {"error": f"{type(exc).__name__}: {exc}"}


def _default_run_id(provider: str, backend: str, bundle: CircuitBundle) -> str:
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    label = lattice_label(bundle.spec.lattice)
    return _safe_name(f"{stamp}-{provider}-{backend}-{label}-{uuid.uuid4().hex[:6]}")


# --------------------------------------------------------------- public API
def _compile_plans(
    bundle: CircuitBundle,
    executor: Any,
    bases: tuple[str, ...],
    plans: Mapping[str, Any] | None,
) -> dict[str, Any]:
    """Given plans, plus ``executor.compile`` for the other bases when it exists."""

    compiled: dict[str, Any] = dict(plans or {})
    compile_plan = getattr(executor, "compile", None)
    for basis in bases:
        if basis not in compiled and callable(compile_plan):
            compiled[basis] = compile_plan(bundle, basis)
    return compiled


def _run_backend(executor: Any, compiled: Mapping[str, Any], bases: tuple[str, ...]) -> str:
    """Backend of the first compiled plan, else the executor's backend."""

    first_plan = next((compiled[basis] for basis in bases if basis in compiled), None)
    if first_plan is not None:
        return str(first_plan.backend_name)
    from .executors.base import backend_name

    return backend_name(getattr(executor, "backend", executor))


def _new_run_directory(root: str | Path, run_id: str) -> Path:
    path = Path(root) / _safe_name(run_id)
    if path.exists():
        raise FileExistsError(f"Run directory {path} already exists; choose another run_id.")
    path.mkdir(parents=True)
    return path


def _save_basis_circuits(
    path: Path, bundle: CircuitBundle, basis: str, plan: Any
) -> dict[str, Any]:
    """Write one basis's circuits under ``path/circuits``; return its compile statistics."""

    if plan is not None:
        measured, transpiled = _plan_circuits(plan)
        stats = plan.to_dict()
    else:
        measured, transpiled = [add_final_measurements(bundle, basis)], []
        stats = circuit_resources(measured[0], "measured")
    _save_circuits(path / "circuits" / f"{basis}_measured.qpy", measured)
    if transpiled:
        _save_circuits(path / "circuits" / f"{basis}_transpiled.qpy", transpiled)
    calibration_circuits = getattr(plan, "calibration_circuits", ())
    if calibration_circuits:
        _save_circuits(path / "circuits" / f"{basis}_readout_calibration.qpy", calibration_circuits)
    return stats


def _input_strategy(executor: Any, bundle: CircuitBundle) -> Any:
    input_strategy = getattr(executor, "input_strategy", None)
    if callable(input_strategy):
        return input_strategy(bundle)
    return getattr(bundle, "input_strategy", None) or bundle.protocol.input_mode


def _bundle_info(bundle: CircuitBundle) -> dict[str, Any]:
    """:func:`bundle_description`, plus the heavy-hex embedding and gate order if any."""

    info = bundle_description(bundle)
    metadata = bundle.circuit.metadata or {}
    embedding = metadata.get("heavy_hex_embedding")
    if embedding is not None:
        info["heavy_hex_embedding"] = embedding
        info["heavy_hex_gate_order"] = metadata.get("gate_order", "compact")
    return info


def create_run(
    bundle: CircuitBundle,
    executor: Any,
    *,
    bases: Sequence[str] = ("z", "x"),
    root: str | Path = "runs",
    run_id: str | None = None,
    plans: Mapping[str, Any] | None = None,
    predictions: Any = None,
    include_calibration: bool = True,
    notes: str | None = None,
) -> Run:
    """Compile every basis offline and write a new run directory; submits nothing.

    ``plans`` may supply compile plans per basis; otherwise
    ``executor.compile(bundle, basis)`` is used when the executor has it
    (IBM, IonQ).  Executors without ``compile`` (Aer) get measured circuits
    only.  ``predictions`` (any JSON-serialisable value) is stored in
    ``predictions.json``.  The directory must not exist yet.
    """

    unique_bases = tuple(dict.fromkeys(check_basis(basis) for basis in bases))
    if not unique_bases:
        raise ValueError("bases must name at least one measurement basis.")
    compiled = _compile_plans(bundle, executor, unique_bases, plans)
    provider = str(getattr(executor, "provider", "unknown"))
    backend = _run_backend(executor, compiled, unique_bases)
    path = _new_run_directory(root, run_id or _default_run_id(provider, backend, bundle))
    compile_stats = {
        basis: _save_basis_circuits(path, bundle, basis, compiled.get(basis))
        for basis in unique_bases
    }
    if predictions is not None:
        _write_json(path / "predictions.json", _clean(predictions))

    strategy = _input_strategy(executor, bundle)
    environment = environment_report(backend)
    bundle_info = _bundle_info(bundle)
    sampler_options = getattr(executor, "sampler_options", None)
    manifest = RunManifest(
        run_id=path.name,
        created_utc=_utc_now(),
        provider=provider,
        backend=backend,
        shots=int(getattr(executor, "shots")),
        bases=unique_bases,
        optimization_level=getattr(executor, "optimization_level", None),
        seed=getattr(executor, "seed", None),
        local_backend=_local_backend(executor, compiled),
        git=git_info(),
        package_version=environment["packages"].get("gauge_simulation"),
        environment=environment,
        account={
            "profile": getattr(executor, "profile", None),
            "instance": getattr(executor, "instance", None),
        },
        provider_options=executor_options(executor),
        sampler_options=None if sampler_options is None else dict(sampler_options),
        input_strategy=strategy,
        model=model_description(bundle.spec),
        protocol=_protocol_dict(bundle.protocol),
        bundle=bundle_info,
        calibration=_calibration(compiled) if include_calibration and provider == "ibm" else None,
        compile_stats=compile_stats,
        notes=notes,
    )
    run = Run(path=path, manifest=manifest, plans=compiled)
    run.save()
    return run


def load_run(path: str | Path) -> Run:
    """Read a run directory (or its ``manifest.json``)."""

    path = Path(path)
    if path.is_file():
        path = path.parent
    manifest_path = path / MANIFEST_NAME
    if not manifest_path.exists():
        raise FileNotFoundError(f"{manifest_path} does not exist; not a run directory.")
    data = json.loads(manifest_path.read_text(encoding="utf-8"))
    return Run(path=path, manifest=RunManifest.from_dict(data))


def _job_status(job: ExecutionJob) -> str:
    try:
        return job.status()
    except Exception:  # noqa: BLE001 - status needs the network for remote jobs
        return "SUBMITTED"


def record_jobs(
    run: Run,
    jobs: Mapping[str, ExecutionJob],
    *,
    submitted_utc: str | None = None,
) -> Run:
    """Store job ids, status, shots and re-fetch metadata of submitted jobs."""

    records = {record.basis: record for record in run.manifest.jobs}
    stamp = submitted_utc or _utc_now()
    for basis, job in jobs.items():
        basis = check_basis(basis)
        metadata = dict(job.metadata)
        shots = metadata.get("shots")
        if shots is None and "instance_shots" in metadata:
            shots = sum(int(value) for value in metadata["instance_shots"])
        records[basis] = JobRecord(
            basis=basis,
            job_ids=tuple(job.job_ids),
            status=_job_status(job),
            submitted_utc=stamp,
            shots=int(shots) if shots is not None else run.manifest.shots,
            metadata=metadata,
        )
    order = list(run.manifest.bases) + sorted(set(records) - set(run.manifest.bases))
    run.manifest = replace(
        run.manifest, jobs=tuple(records[basis] for basis in order if basis in records)
    )
    run.save()
    return run


def submit_run(run: Run, executor: Any, bundle: CircuitBundle) -> dict[str, ExecutionJob]:
    """Submit every basis of ``run`` and record the jobs.

    IBM plans recorded by :func:`create_run` in this session are submitted
    as compiled (``submit_plan``); other executors resubmit from the bundle
    (IonQ recompiles for the real backend with the same seeded instances).
    The executor's submission lock applies.
    """

    jobs: dict[str, ExecutionJob] = {}
    submit_plan = getattr(executor, "submit_plan", None)
    for basis in run.manifest.bases:
        plan = run.plans.get(basis)
        if plan is not None and callable(submit_plan) and getattr(plan, "instances", None) is None:
            jobs[basis] = submit_plan(bundle, plan)
        else:
            jobs[basis] = executor.submit(bundle, basis)
    record_jobs(run, jobs)
    return jobs


def write_counts(run: Run, execution: CircuitExecution) -> Path:
    """Store an execution's canonical counts in ``counts/<basis>.json``."""

    path = run.counts_path(execution.basis)
    _write_json(
        path,
        {
            "basis": execution.basis,
            "provider": execution.provider,
            "backend": execution.backend_name,
            "job_id": execution.job_id,
            "shots": int(sum(execution.counts.values())),
            "counts": {str(key): int(value) for key, value in sorted(execution.counts.items())},
            "register_counts": _clean(execution.register_counts),
            "metadata": _clean(execution.metadata),
        },
    )
    return path


def executor_for_run(
    manifest: RunManifest, *, profile: str | None = None, instance: str | None = None
) -> Any:
    """Executor that retrieves this run's jobs by id (submission stays locked).

    IBM uses ``profile``/``instance`` when given, else the names recorded in
    the manifest; IonQ reads ``IONQ_API_KEY`` when a job is retrieved.
    """

    if manifest.provider == "ibm":
        from .executors.ibm import IBMRuntimeExecutor

        return IBMRuntimeExecutor(
            backend=manifest.backend,
            shots=manifest.shots,
            profile=profile or manifest.account.get("profile"),
            instance=instance or manifest.account.get("instance"),
        )
    if manifest.provider == "ionq":
        from .executors.ionq import IonQExecutor

        return IonQExecutor(manifest.backend, shots=manifest.shots, seed=manifest.seed)
    raise ValueError(f"Results of provider {manifest.provider!r} cannot be retrieved by job id.")


def _fetch_ibm(run: Run, record: JobRecord, executor: Any, bundle: CircuitBundle):
    from .executors.ibm import (
        execution_from_sampler_result,
        readout_calibration_payload,
        usage_seconds,
    )

    if len(record.job_ids) != 1:
        raise ValueError(
            f"IBM basis {record.basis!r} should have one job id, found {record.job_ids}."
        )
    raw = executor.retrieve_job(record.job_ids[0])
    status = job_status_name(raw)
    if status != DONE:
        return status, None, None
    usage = usage_seconds(raw)
    transpiled = run.load_circuits(record.basis, "transpiled")
    results = raw.result()
    metadata: dict[str, Any] = {"usage_seconds": usage}
    calibration = record.metadata.get("readout_calibration")
    if calibration:
        metadata["readout_calibration"] = readout_calibration_payload(results, calibration)
    execution = execution_from_sampler_result(
        results[0],
        bundle=bundle,
        basis=record.basis,
        measured=run.load_circuits(record.basis, "measured")[0],
        compiled=transpiled[0] if transpiled else None,
        backend_name=run.manifest.backend,
        job_id=record.job_ids[0],
        metadata=metadata,
    )
    return status, execution, usage


def _fetch_ionq(run: Run, record: JobRecord, executor: Any, bundle: CircuitBundle):
    from .executors.ionq import execution_from_ionq_results

    raw_jobs = [executor.retrieve_job(job_id) for job_id in record.job_ids]
    status = ExecutionJob(
        provider="ionq", backend=run.manifest.backend, raw_jobs=raw_jobs, loader=lambda raw: raw
    ).status()
    if status != DONE:
        return status, None, None
    metadata = record.metadata
    groups = [tuple(int(index) for index in group) for group in metadata["job_groups"]]
    instance_shots = [int(value) for value in metadata["instance_shots"]]
    bits = [
        None if value is None else tuple(int(bit) for bit in str(value))
        for value in metadata["instance_basis_bits"]
    ]
    measured = run.load_circuits(record.basis, "measured")
    if len(measured) != len(instance_shots):
        measured = [measured[0]] * len(instance_shots)  # all instances share registers
    execution = execution_from_ionq_results(
        [job.result() for job in raw_jobs],
        bundle=bundle,
        basis=record.basis,
        measured_circuits=measured,
        transpiled_circuits=None,
        job_groups=groups,
        instance_shots=instance_shots,
        instance_basis_bits=bits,
        backend_name=run.manifest.backend,
        job_ids=list(record.job_ids),
        seed=run.manifest.seed,
        metadata={"input_strategy": metadata.get("input_strategy")},
    )
    return status, execution, None


def _with_error(metadata: Mapping[str, Any], exc: Exception) -> dict[str, Any]:
    return {**metadata, "error": f"{type(exc).__name__}: {exc}"}


def _without_error(metadata: Mapping[str, Any]) -> dict[str, Any]:
    return {key: value for key, value in metadata.items() if key != "error"}


def _pending_records(
    run: Run, jobs: Mapping[str, ExecutionJob], refetch: bool
) -> list[JobRecord]:
    """Records still to fetch; a local run must have their jobs in ``jobs``."""

    pending = [
        record
        for record in run.manifest.jobs
        if refetch or record.status != DONE or not run.counts_path(record.basis).exists()
    ]
    missing_local = [record.basis for record in pending if record.basis not in jobs]
    if run.manifest.local_backend and missing_local:
        raise ValueError(
            f"Run {run.run_id!r} used a local backend; its results exist only in the "
            f"submitting session. Pass jobs= (from submit_run) for bases {missing_local}."
        )
    return pending


def _in_memory_result(run: Run, handle: ExecutionJob):
    """(status, execution or None, usage seconds) of a job from this session."""

    status = _job_status(handle)
    if status != DONE and not run.manifest.local_backend:
        return status, None, None
    execution = handle.result()
    return DONE, execution, execution.metadata.get("usage_seconds")


def _retrieved_result(run: Run, record: JobRecord, executor: Any, bundle: CircuitBundle):
    """(status, execution or None, usage seconds), retrieved from the provider by job id."""

    if run.manifest.provider == "ibm":
        return _fetch_ibm(run, record, executor, bundle)
    if run.manifest.provider == "ionq":
        return _fetch_ionq(run, record, executor, bundle)
    raise ValueError(f"Provider {run.manifest.provider!r} has no job retrieval.")


def _stored_record(
    run: Run, record: JobRecord, execution: CircuitExecution, usage: Any
) -> JobRecord:
    """Write the counts of a finished job; return its ``DONE`` record."""

    path = write_counts(run, execution)
    return replace(
        record,
        status=DONE,
        usage_seconds=None if usage is None else float(usage),
        counts_path=str(path.relative_to(run.path)),
        metadata=_without_error(record.metadata),
    )


def fetch_results(
    run: Run | str | Path,
    *,
    executor: Any = None,
    jobs: Mapping[str, ExecutionJob] | None = None,
    bundle: CircuitBundle | None = None,
    refetch: bool = False,
) -> dict[str, CircuitExecution]:
    """Collect finished jobs, write ``counts/<basis>.json`` and update the manifest.

    Results come from in-memory ``jobs`` (required for local backends: Aer,
    fake IBM backends, IonQ stand-ins) or are retrieved by job id through
    ``executor.retrieve_job`` (IBM Runtime, IonQ).  Without ``executor`` one
    is built from the manifest (profile/instance names, backend); retrieval
    contacts the provider.  Unfinished jobs keep their reported status;
    retrieval errors set ``RETRIEVE_FAILED`` with the message in
    ``metadata["error"]``.  Records already ``DONE`` with stored counts are
    skipped unless ``refetch``.  Returns the executions fetched by this call.
    """

    run = _as_run(run)
    jobs = dict(jobs or {})
    pending = _pending_records(run, jobs, refetch)
    if not pending:
        return {}
    bundle = bundle or rebuild_bundle(run)
    fetched: dict[str, CircuitExecution] = {}
    updated = {record.basis: record for record in run.manifest.jobs}
    for record in pending:
        try:
            if record.basis in jobs:
                status, execution, usage = _in_memory_result(run, jobs[record.basis])
            else:
                executor = executor or executor_for_run(run.manifest)
                status, execution, usage = _retrieved_result(run, record, executor, bundle)
        except Exception as exc:  # noqa: BLE001 - keep other bases fetchable
            updated[record.basis] = replace(
                record, status=RETRIEVE_FAILED, metadata=_with_error(record.metadata, exc)
            )
            continue
        if execution is None:
            updated[record.basis] = replace(record, status=status)
            continue
        updated[record.basis] = _stored_record(run, record, execution, usage)
        fetched[record.basis] = execution
    run.manifest = replace(
        run.manifest, jobs=tuple(updated[record.basis] for record in run.manifest.jobs)
    )
    run.save()
    return fetched


def refresh_status(run: Run | str | Path, *, executor: Any = None) -> dict[str, str]:
    """Ask the provider for the status of every unfinished job; update the manifest.

    Local runs keep their recorded status (their jobs lived in the submitting
    session).  Query errors keep the old status and store the message in
    ``metadata["error"]``.  Returns ``{basis: status}``.
    """

    run = _as_run(run)
    updated = []
    for record in run.manifest.jobs:
        if record.status == DONE or run.manifest.local_backend:
            updated.append(record)
            continue
        try:
            executor = executor or executor_for_run(run.manifest)
            raw_jobs = [executor.retrieve_job(job_id) for job_id in record.job_ids]
            status = ExecutionJob(
                provider=run.manifest.provider,
                backend=run.manifest.backend,
                raw_jobs=raw_jobs,
                loader=lambda raw: raw,
            ).status()
            updated.append(replace(record, status=status, metadata=_without_error(record.metadata)))
        except Exception as exc:  # noqa: BLE001 - report, keep the other bases
            updated.append(replace(record, metadata=_with_error(record.metadata, exc)))
    run.manifest = replace(run.manifest, jobs=tuple(updated))
    run.save()
    return {record.basis: record.status for record in run.manifest.jobs}


def analyse_run(
    run: Run | str | Path,
    *,
    bundle: CircuitBundle | None = None,
    write: bool = True,
    readout: Any = "auto",
) -> dict[str, Any]:
    """Decode stored counts; with Z and X counts also estimate class energies.

    Returns ``{"summary": dict, "tables": {name: DataFrame}}`` and, with
    ``write``, stores ``analysis/summary.json`` and one CSV per table.

    ``readout`` adds readout-error mitigation to the planted comparison
    (:mod:`.mitigation`); the raw analysis is unchanged.

    * ``"auto"``: the same-job readout calibration when every analysed job
      has one (IBM ``readout_calibration``; its binomial uncertainty enters
      the standard errors), otherwise the manifest's calibration snapshot
      (IBM runs; symmetric errors for fake/Aer backends, ``prob_meas*`` for
      devices and the device-like emulator);
    * ``"calibration"`` / ``"snapshot"``: only that source;
    * ``None``: no mitigation;
    * a :class:`.mitigation.ReadoutErrors`, a
      :class:`.mitigation.ReadoutCalibration` or a mapping ``{basis: either}``:
      used as given.

    Results: ``tables["readout_mitigated_comparison"]`` (and
    ``"readout_mitigated_classes"`` with ancilla counts) and
    ``summary["readout_mitigation"]``. With a same-job calibration also
    ``tables["readout_calibration"]`` (per job and qubit, with the
    snapshot's values and drift z-scores), ``summary["readout_mitigation"]
    ["calibration"]`` and, when there is a snapshot, the snapshot-mitigated
    energy in ``summary["readout_mitigation"]["snapshot"]``. The calibration
    counts also test the per-qubit readout model:
    ``tables["readout_flip_correlations"]`` (per job, preparation and qubit
    pair; :func:`.mitigation.calibration_flip_correlations`, Holm-adjusted
    over the run) and ``summary["readout_mitigation"]["calibration"]
    ["correlated_flips"]`` (pairs flagged at ``FLIP_CORRELATION_ALPHA``).
    """

    run = _as_run(run)
    bundle = bundle or rebuild_bundle(run)
    available = {
        basis: counts
        for basis in run.manifest.bases
        if (counts := run.load_counts(basis)) is not None
    }
    summary: dict[str, Any] = {
        "run_id": run.run_id,
        "provider": run.manifest.provider,
        "backend": run.manifest.backend,
        "bases_available": sorted(available),
        "shots": {basis: int(sum(counts.values())) for basis, counts in available.items()},
        "records": {},
    }
    tables: dict[str, pd.DataFrame] = {}
    for basis, counts in available.items():
        decoded = decode_counts(bundle, counts)
        tables[f"{basis}_classes"] = decoded["classes"]
        summary["records"][basis] = decoded["summary"]
    if "z" in available and "x" in available:
        energies = conditioned_energy_from_counts(bundle, available["z"], available["x"])
        tables["class_energies"] = energies["class_energies"]
        for key in (
            "direct_unconditioned_energy",
            "class_reconstructed_energy",
            "absolute_closure_error",
        ):
            summary[key] = energies[key]
        summary["interpretation"] = energies["interpretation"]
    predictions = run.load_predictions()
    if predictions is not None:
        summary["predictions"] = predictions
        if "z" in available and "x" in available:
            from .planted import planted_comparison

            try:
                comparison = planted_comparison(
                    bundle, available["z"], available["x"], available.get("ancilla")
                )
            except (ValueError, KeyError, IndexError):
                comparison = None  # not a one-step planted-model bundle
            if comparison is not None:
                tables["planted_comparison"] = comparison
                scores = comparison["z_score"].abs().replace(np.inf, np.nan)
                summary["planted_max_abs_z_score"] = float(scores.max())
                mitigation = _readout_mitigation(run, bundle, available, readout)
                if mitigation is not None:
                    summary["readout_mitigation"] = mitigation["summary"]
                    tables.update(mitigation["tables"])
    summary = json_safe(summary)
    if write:
        directory = run.path / "analysis"
        directory.mkdir(parents=True, exist_ok=True)
        _write_json(directory / "summary.json", summary)
        for name, table in tables.items():
            table.to_csv(directory / f"{name}.csv", index=False)
    return {"summary": summary, "tables": tables}


#: String choices of ``analyse_run(readout=...)``.
READOUT_CHOICES = ("auto", "calibration", "snapshot")

#: Family-wise error rate at which ``analyse_run`` flags correlated calibration flips.
FLIP_CORRELATION_ALPHA = 0.01


def _readout_mitigation(
    run: Run,
    bundle: CircuitBundle,
    available: Mapping[str, Mapping[str, int]],
    readout: Any,
) -> dict[str, Any] | None:
    """Readout-mitigated planted comparison for :func:`analyse_run` (never fatal)."""

    from .mitigation import ReadoutCalibration, ReadoutErrors

    if readout is None:
        return None
    snapshot = None
    calibrations: dict[str, Any] = {}
    if isinstance(readout, str):
        if readout not in READOUT_CHOICES:
            raise ValueError(
                f"readout must be one of {list(READOUT_CHOICES)}, None, a ReadoutErrors, "
                "a ReadoutCalibration or a mapping {basis: either}."
            )
        if readout in ("auto", "calibration"):
            try:
                loaded = {basis: run.load_readout_calibration(basis) for basis in available}
            except (ValueError, KeyError, TypeError) as exc:
                error = f"same-job readout calibration: {type(exc).__name__}: {exc}"
                return {"summary": {"error": error}, "tables": {}}
            missing = sorted(basis for basis, value in loaded.items() if value is None)
            if not missing:
                calibrations = loaded
            elif readout == "calibration":
                error = f"No same-job readout calibration for the {missing} run(s)."
                return {"summary": {"error": error}, "tables": {}}
        snapshot_error = None
        if readout in ("auto", "snapshot"):
            stored = run.manifest.calibration
            if stored and "error" not in stored and stored.get("qubits"):
                try:
                    snapshot = ReadoutErrors.from_calibration_snapshot(stored)
                except (ValueError, KeyError, TypeError) as exc:
                    snapshot_error = f"{type(exc).__name__}: {exc}"
        if calibrations:
            primary: Any = calibrations
        elif snapshot is not None:
            primary = snapshot
        elif snapshot_error is not None:
            return {"summary": {"error": snapshot_error}, "tables": {}}
        else:
            return None
    elif isinstance(readout, (ReadoutErrors, ReadoutCalibration, Mapping)):
        primary = readout
    else:
        raise TypeError(
            "readout must be 'auto', 'calibration', 'snapshot', None, a ReadoutErrors, "
            "a ReadoutCalibration or a mapping {basis: either}."
        )
    circuits = {}
    for basis in available:
        transpiled = run.load_circuits(basis, "transpiled")
        if len(transpiled) == 1:  # device qubits as executed
            circuits[basis] = transpiled[0]
    result = _mitigated_comparison(bundle, primary, circuits, available)
    if calibrations and "error" not in result["summary"]:
        table = _calibration_table(calibrations, snapshot)
        result["tables"]["readout_calibration"] = table
        result["summary"]["calibration"] = _calibration_summary(table)
        correlations = _flip_correlations(run, calibrations)
        if isinstance(correlations, pd.DataFrame):
            result["tables"]["readout_flip_correlations"] = correlations
            correlated = _flip_correlation_summary(correlations)
        else:
            correlated = {"error": correlations}
        result["summary"]["calibration"]["correlated_flips"] = correlated
        if snapshot is not None:
            result["summary"]["snapshot"] = _mitigated_comparison(
                bundle, snapshot, circuits, available
            )["summary"]
    return result


def _readout_label(readout: Any) -> str:
    if isinstance(readout, Mapping):
        names = ", ".join(sorted(readout))
        kinds = {type(source).__name__ for source in readout.values()}
        if kinds == {"ReadoutCalibration"}:
            return f"same-job readout calibration ({names} jobs)"
        return f"per-basis readout errors ({names})"
    return str(getattr(readout, "source", readout))


def _mitigated_comparison(
    bundle: CircuitBundle,
    readout: Any,
    circuits: Mapping[str, QuantumCircuit],
    available: Mapping[str, Mapping[str, int]],
) -> dict[str, Any]:
    from .mitigation import ReadoutMitigator

    label = _readout_label(readout)
    try:
        mitigator = ReadoutMitigator(bundle, readout, circuits)
        table = mitigator.comparison(available["z"], available["x"], available.get("ancilla"))
        tables = {"readout_mitigated_comparison": table}
        if "ancilla" in available and bundle.spec.lattice.cycle_rank <= 12:
            tables["readout_mitigated_classes"] = mitigator.class_probabilities(
                available["ancilla"]
            )
    except (ValueError, KeyError) as exc:
        return {
            "summary": {"source": label, "error": f"{type(exc).__name__}: {exc}"},
            "tables": {},
        }
    energy = table[table["quantity"] == "direct energy"].iloc[0]
    scores = table["z_score"].abs().replace(np.inf, np.nan)
    summary = {
        "source": label,
        "direct_energy": float(energy["mitigated"]),
        "direct_energy_stderr": float(energy["stderr"]),
        "direct_energy_calibration_stderr": float(energy["calibration_stderr"]),
        "raw_direct_energy": float(energy["raw"]),
        "max_abs_z_score": float(scores.max()),
    }
    return {"summary": summary, "tables": tables}


def _calibration_table(calibrations: Mapping[str, Any], snapshot: Any) -> pd.DataFrame:
    """Per job and qubit: same-job estimates, their errors and the snapshot's values."""

    frames = []
    for basis in sorted(calibrations):
        frame = calibrations[basis].table()
        frame.insert(0, "basis", basis)
        if snapshot is not None:
            for name in ("p1_given_0", "p0_given_1"):
                published = getattr(snapshot, name)
                frame[f"snapshot_{name}"] = [published.get(int(q), np.nan) for q in frame["qubit"]]
                frame[f"drift_z_{name}"] = (
                    frame[name] - frame[f"snapshot_{name}"]
                ) / frame[f"{name}_stderr"]
        frames.append(frame)
    return pd.concat(frames, ignore_index=True)


def _flip_correlations(run: Run, bases: Iterable[str]) -> pd.DataFrame | str:
    """Flip-correlation tests of each job's calibration, Holm-adjusted over the run.

    Returns the table, or the reason there is none (never fatal).
    """

    from .mitigation import calibration_flip_correlations, holm_adjusted

    frames = []
    try:
        for basis in sorted(bases):
            data = run.load_readout_calibration_counts(basis)
            if data is None:
                continue
            counts = data["counts"]
            frame = calibration_flip_correlations(counts["0"], counts["1"], data["qubits"])
            frame.insert(0, "basis", basis)
            frames.append(frame)
    except (ValueError, KeyError, TypeError) as exc:
        return f"{type(exc).__name__}: {exc}"
    if not frames:
        return "no readout-calibration counts stored"
    table = pd.concat(frames, ignore_index=True)
    table["p_value_holm"] = holm_adjusted(table["p_value"].to_numpy())
    return table


def _flip_correlation_summary(
    table: pd.DataFrame, alpha: float = FLIP_CORRELATION_ALPHA, listed: int = 10
) -> dict[str, Any]:
    flagged = table[table["p_value_holm"] <= alpha].sort_values("p_value_holm", kind="stable")
    return {
        "tests": len(table),
        "alpha": float(alpha),
        "min_p_value_holm": None if table.empty else float(table["p_value_holm"].min()),
        "flagged_count": len(flagged),
        "flagged": [
            {
                "basis": str(row.basis),
                "preparation": str(row.preparation),
                "qubits": [int(row.qubit_a), int(row.qubit_b)],
                "joint_flips": int(row.joint_flips),
                "expected_joint_flips": float(row.expected_joint_flips),
                "p_value_holm": float(row.p_value_holm),
            }
            for row in flagged.head(listed).itertuples(index=False)
        ],
    }


def _calibration_summary(table: pd.DataFrame) -> dict[str, Any]:
    summary: dict[str, Any] = {
        "jobs": sorted(table["basis"].unique().tolist()),
        "qubits": int(table["qubit"].nunique()),
        "shots_per_circuit": int(table["shots_prepared_0"].min()),
        "mean_p1_given_0": float(table["p1_given_0"].mean()),
        "mean_p0_given_1": float(table["p0_given_1"].mean()),
    }
    if "drift_z_p1_given_0" in table:
        drift = table[["drift_z_p1_given_0", "drift_z_p0_given_1"]].abs()
        if drift.notna().any().any():
            row = int(drift.max(axis=1).idxmax())
            summary["max_abs_drift_z"] = float(drift.max().max())
            summary["max_drift_at"] = {
                "basis": str(table.loc[row, "basis"]),
                "qubit": int(table.loc[row, "qubit"]),
            }
    return summary


# ----------------------------------------------------------- experiment files
def _beta_label(beta: float) -> str:
    return f"beta{beta:g}".replace(".", "p")


def _experiment_executor(config: Mapping[str, Any], submit: bool) -> Any:
    from .config import ExecutionConfig
    from .executors import create_executor

    return create_executor(
        ExecutionConfig(
            provider=config["provider"],
            backend=config["backend"] or "auto",
            shots=config["shots"],
            seed=config["seed"],
            optimization_level=config["optimization_level"],
            profile=config["profile"],
            instance=config["instance"],
            submit=submit,
            provider_options=config["provider_options"],
        )
    )


def _embedding_backend(config: Mapping[str, Any], executor: Any) -> Any:
    """Device whose coupling map (and calibration) hosts heavy-hex patches."""

    from .executors.ibm import IBMRuntimeExecutor

    if not isinstance(executor, IBMRuntimeExecutor):
        executor = IBMRuntimeExecutor(
            backend=config["backend"], profile=config["profile"], instance=config["instance"]
        )
    return executor.resolve_backend()


def _experiment_bundles(config: Mapping[str, Any], executor: Any):
    """Yield ``(patch_label, beta, bundle, predictions)`` for every (patch, beta)."""

    from .workflows import heavy_hex_bundle, heavy_hex_patch, planted_predictions

    backend = None
    for patch in config["patches"]:
        if patch["type"] == "heavy_hex":
            if backend is None:
                backend = _embedding_backend(config, executor)
            embedding, spec = heavy_hex_patch(
                backend,
                patch["spins"],
                calibration=config["calibration"],
                exclude=sorted({*config["exclude"], *patch["exclude"]}),
                gamma=config["gamma"],
                eta=config["eta"],
            )
            for beta in config["betas"]:
                bundle = heavy_hex_bundle(
                    embedding,
                    spec,
                    beta,
                    config["input"],
                    patch["basis_bits"],
                    gate_order=config["gate_order"],
                )
                yield f"hh{patch['spins']}", beta, bundle, planted_predictions(spec, beta)
            continue
        spec = TFIMSpec.rectangular(
            patch["rows"],
            patch["cols"],
            gamma=config["gamma"],
            eta=config["eta"],
            boundary=patch["boundary"],
        )
        for beta in config["betas"]:
            bundle = build_tfim_circuit(
                spec, protocol_from_dict({**config["protocol"], "beta": beta})
            )
            protocol = bundle.protocol
            predictions = None
            if protocol.steps == 1 and protocol.input_mode in ("purification", "basis"):
                try:
                    predictions = planted_predictions(spec, beta, protocol.angle_mapping)
                except ValueError:
                    predictions = None
            yield f"{patch['rows']}x{patch['cols']}", beta, bundle, predictions


def run_preflight(compile_stats: Mapping[str, Mapping[str, Any]]) -> dict[str, Any]:
    """What a run would send, from its manifest's ``compile_stats``.

    ``jobs``: provider jobs (one per basis; IonQ plans may group instances
    into several). ``swap_count``: SWAPs inserted over all bases (``None``
    when no basis was transpiled). ``problems``: ``{basis: [...]}`` for the
    bases that have any. ``qpu_time_estimate_seconds``: the rough IBM
    estimate summed over bases, same-job readout calibration included
    (:func:`executors.ibm.plan_qpu_seconds`); ``None`` when a basis has none
    (other providers, missing durations). Per-job overhead is not included.
    """

    from .executors.ibm import plan_qpu_seconds

    jobs = 0
    swaps: list[int] = []
    problems: dict[str, list[str]] = {}
    seconds: float | None = 0.0
    for basis, stats in compile_stats.items():
        jobs += int(stats.get("num_jobs", 1))
        if stats.get("swap_count") is not None:
            swaps.append(int(stats["swap_count"]))
        if stats.get("problems"):
            problems[str(basis)] = [str(problem) for problem in stats["problems"]]
        metadata = stats.get("metadata")
        estimate = plan_qpu_seconds(metadata) if isinstance(metadata, Mapping) else None
        seconds = None if seconds is None or estimate is None else seconds + estimate
    return {
        "jobs": jobs,
        "swap_count": sum(swaps) if swaps else None,
        "problems": problems,
        "qpu_time_estimate_seconds": (
            None if seconds is None or not compile_stats else round(seconds, 3)
        ),
    }


def run_experiment_file(
    experiment: Mapping[str, Any] | str | Path,
    *,
    submit: bool = False,
    output_root: str | Path = "runs",
    stamp: str | None = None,
) -> list[dict[str, Any]]:
    """Create one run directory per (patch, beta) of an experiment file.

    ``experiment`` is a path or a mapping in the format of
    :func:`config.validate_experiment_file`.  By default this is a dry run:
    every run is compiled offline and written by :func:`create_run` (with
    planted predictions where they apply); nothing is submitted.  With
    ``submit=True`` the executor is built with ``submit=True`` and each run
    goes through :func:`submit_run`, so the executor's own checks still apply.
    Runs on local backends (fake IBM devices, planted, Aer) are then fetched
    and analysed in this session.  Remote jobs are only recorded; fetch them
    later with ``gauge-ite jobs fetch <run_dir>``.  Returns one summary row
    per run, with the :func:`run_preflight` fields (jobs, SWAPs, problems,
    rough QPU time) to check before submitting.
    """

    from .config import load_experiment_file, validate_experiment_file

    if isinstance(experiment, (str, Path)):
        config = load_experiment_file(experiment)
    else:
        config = validate_experiment_file(experiment)
    stamp = stamp or datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    executor = _experiment_executor(config, submit)
    rows: list[dict[str, Any]] = []
    for label, beta, bundle, predictions in _experiment_bundles(config, executor):
        run = create_run(
            bundle,
            executor,
            bases=config["bases"],
            root=output_root,
            run_id=f"{stamp}-{config['name']}-{label}-{_beta_label(beta)}",
            predictions=predictions,
            notes=config["description"] or config["notes"],
        )
        row: dict[str, Any] = {
            "run_dir": str(run.path),
            "patch": label,
            "beta": beta,
            "provider": run.manifest.provider,
            "backend": run.manifest.backend,
            "submitted": False,
            "dynamic": any(
                bool(stats.get("dynamic", stats.get("measured_dynamic", False)))
                for stats in run.manifest.compile_stats.values()
            ),
            "predicted_energy": None if predictions is None else predictions["energy"],
            **run_preflight(run.manifest.compile_stats),
        }
        if submit:
            jobs = submit_run(run, executor, bundle)
            row["submitted"] = True
            if run.manifest.local_backend:
                fetch_results(run, jobs=jobs, bundle=bundle)
                summary = analyse_run(run, bundle=bundle)["summary"]
                row["measured_energy"] = summary.get("direct_unconditioned_energy")
            row["status"] = {record.basis: record.status for record in run.manifest.jobs}
        rows.append(row)
    return rows


__all__ = [
    "BUNDLE_REBUILDERS",
    "CIRCUIT_STAGES",
    "FLIP_CORRELATION_ALPHA",
    "JobRecord",
    "Run",
    "READOUT_CHOICES",
    "RunManifest",
    "SCHEMA_VERSION",
    "analyse_run",
    "create_run",
    "executor_for_run",
    "executor_options",
    "fetch_results",
    "git_info",
    "json_safe",
    "load_run",
    "model_description",
    "protocol_from_dict",
    "rebuild_bundle",
    "record_jobs",
    "redact_secrets",
    "refresh_status",
    "run_experiment_file",
    "run_preflight",
    "spec_from_model",
    "submit_run",
    "write_counts",
]
