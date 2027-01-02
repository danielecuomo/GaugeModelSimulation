"""Run manifests, records, bundle rebuilding and on-disk directory access."""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field, fields
import json
from pathlib import Path
import subprocess
from typing import Any

from qiskit import QuantumCircuit, qpy

from ..circuits import CircuitBundle, add_final_measurements, build_tfim_circuit
from ..execution import CircuitExecution
from ..executors.base import (
    _FINAL_FAILURE_STATES,
    _PROGRESS_ORDER,
    ExecutionJob,
    check_basis,
)
from ..models import TFIMSpec
from ..protocols import ITEProtocol
from ..workflows import lattice_description, lattice_label
from ._json import _clean, _tupleize, _write_json

SCHEMA_VERSION = 1
MANIFEST_NAME = "manifest.json"
#: Circuit files of a run: ``circuits/<basis>_<stage>.qpy``.
CIRCUIT_STAGES = ("measured", "transpiled", "readout_calibration")
DONE = "DONE"
#: Only in manifests of earlier versions, which replaced the status of a job by it when a
#: download failed. Now the job keeps its last known status and the error is saved next to it.
RETRIEVE_FAILED = "RETRIEVE_FAILED"
#: Statuses of a job that the provider accepted and that has not failed, as far as known.
ACCEPTED = (*_PROGRESS_ORDER, RETRIEVE_FAILED)
#: Status of a basis whose submission stopped part-way: some of its provider jobs
#: (IonQ groups) were accepted and recorded, the rest were never submitted or had
#: uncertain outcomes.
INCOMPLETE = "INCOMPLETE"
#: Status persisted right before calling a provider to submit a job, so a timeout
#: after acceptance blocks automatic retries until the outcome is checked.
SUBMITTING = "SUBMITTING"


@dataclass(frozen=True)
class JobRecord:
    """Provider job(s) of one measurement basis.

    ``status`` is the last status the provider reported (``"QUEUED"``,
    ``"DONE"``, ...), ``"SUBMITTING"`` (persisted before calling the
    provider so an interrupted submission is not automatically retried), or
    ``"INCOMPLETE"`` when a multi-job basis's submission stopped part-way
    (``job_ids`` holds the jobs accepted so far, aligned with ``job_groups``,
    and ``metadata["job_statuses"]`` tracks each slot). A failed lookup or
    download changes no status: its message is in ``metadata["error"]``. The
    provider's reason for a failed IonQ job is in ``metadata["failure"]``.
    ``counts_path`` is relative to the run directory and set once counts are
    stored. ``metadata`` keeps what re-fetching and resuming need (the
    ``run_settings`` the jobs were sent with; IonQ job grouping, per-slot
    ``job_statuses``, instance shots and basis bits) and, after a
    resubmission, the ``replaced_job_ids`` of the earlier jobs. A job that ran
    other circuits than the run was created with names them in
    ``circuit_files`` (:meth:`Run.circuit_path`). It has a
    ``calibration_snapshot`` of its own qubits then, and also if the backend had
    other values for them than :attr:`RunManifest.calibration` when it was sent; it
    is only the ``error`` if reading them failed. ``unconfirmed_rerun`` has the
    same data for a ``rerun`` that got no answer from the provider.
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

    def slots(self) -> list[tuple[str, str]]:
        """``(job_id, last known status)`` of each provider job the basis needs.

        One, or one per IonQ job group. The id is empty if the provider has not accepted
        that job. A job with an id was accepted, so it is at least ``"SUBMITTED"``; its
        status is ``"UNKNOWN"`` only if a failure was saved for the basis, but not for which
        of its jobs.
        """

        groups = self.metadata.get("job_groups")
        several = isinstance(groups, list) and len(groups) > 1
        size = len(groups) if several else max(len(self.job_ids), 1)
        ids = [self.job_ids[i] if i < len(self.job_ids) else "" for i in range(size)]
        saved = [self.status] if size == 1 else self.metadata.get("job_statuses")
        listed = isinstance(saved, list) and len(saved) == size
        statuses = [str(value).upper() for value in saved] if listed else ["UNKNOWN"] * size
        # Earlier versions saved "UNKNOWN", or nothing, for a job they did not reach.
        if self.status in ACCEPTED:
            known = self.status  # that of the least advanced job of the basis
        elif self.status in _FINAL_FAILURE_STATES and not any(
            status in _FINAL_FAILURE_STATES for status in statuses
        ):
            known = "UNKNOWN"
        else:
            known = "SUBMITTED"
        return [
            (job_id, known if job_id and status == "UNKNOWN" else status)
            for job_id, status in zip(ids, statuses)
        ]

    @property
    def error(self) -> str | None:
        """Why a lookup, a download or a job failed, and whether a rerun got no answer."""

        messages = [self.metadata.get("error"), self.metadata.get("failure")]
        rerun = self.metadata.get("unconfirmed_rerun")
        if rerun:
            messages.append(
                f"the rerun of {rerun.get('submitted_utc')} got no answer: check with the "
                "provider whether it accepted the job"
            )
        return "; ".join(message for message in messages if message) or None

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

    def _repr_html_(self) -> str:
        from ..display import manifest_html

        return manifest_html(self)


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

    def reload(self) -> RunManifest:
        """Re-read ``manifest.json`` from disk and replace :attr:`manifest`."""

        data = json.loads(self.manifest_path.read_text(encoding="utf-8"))
        self.manifest = RunManifest.from_dict(data)
        return self.manifest

    def circuit_path(self, basis: str, stage: str = "measured") -> Path:
        """File of the circuits of one basis: those its current job ran.

        ``circuits/<basis>_<stage>.qpy``, written by :func:`create_run`, unless the job's
        record names other files (``metadata["circuit_files"]``, e.g. ``"x_2"``): a
        ``rerun`` can use another layout, and a new calibration can move a retry.
        IonQ circuits are compiled at submission, so for IonQ these are always the ones
        of :func:`create_run`; the record of a job has its input instances
        (``metadata["instance_basis_bits"]``), and results are read with them.
        """

        if stage not in CIRCUIT_STAGES:
            raise ValueError(f"stage must be one of {list(CIRCUIT_STAGES)}.")
        record = self.manifest.job(basis)
        name = record.metadata.get("circuit_files") if record is not None else None
        return _circuit_file(self.path, name or check_basis(basis), stage)

    def load_circuits(self, basis: str, stage: str = "measured") -> list[QuantumCircuit]:
        """Circuits in :meth:`circuit_path` (empty if none were stored)."""

        return _read_circuits(self.circuit_path(basis, stage))

    def counts_path(self, basis: str) -> Path:
        return self.path / "counts" / f"{check_basis(basis)}.json"

    def _counts_payload(self, basis: str) -> dict[str, Any] | None:
        """``counts/<basis>.json``, or ``None`` if missing or written for another job.

        Counts stay tied to the job that produced them: when the basis's record
        names other job ids (the basis was resubmitted), the stored counts are
        ignored until the new job's counts are fetched over them.
        """

        path = self.counts_path(basis)
        if not path.exists():
            return None
        record = self.manifest.job(basis)
        if record is not None and record.status in (INCOMPLETE, SUBMITTING):
            return None
        payload = json.loads(path.read_text(encoding="utf-8"))
        stored = {part for part in str(payload.get("job_id") or "").split(",") if part}
        recorded = {job_id for job_id in (record.job_ids if record else ()) if job_id}
        if stored != recorded:
            return None
        return payload

    def has_counts(self, basis: str) -> bool:
        """Whether counts of the basis's recorded job are stored."""

        return self._counts_payload(basis) is not None

    def load_counts(self, basis: str) -> dict[str, int] | None:
        """Stored counts of the basis's recorded job, else ``None``."""

        payload = self._counts_payload(basis)
        if payload is None:
            return None
        return {str(key): int(value) for key, value in payload["counts"].items()}

    def load_readout_calibration_counts(self, basis: str) -> dict[str, Any] | None:
        """Raw counts of a basis job's readout-calibration circuits, else ``None``.

        ``{"qubits": [...], "counts": {"0": {...}, "1": {...}}, "job_id": ...}``:
        the all-|0> and all-|1> circuits of IBM ``readout_calibration``, as
        stored with the basis's counts; classical bit ``k`` reads ``qubits[k]``.
        """

        payload = self._counts_payload(basis)
        if payload is None:
            return None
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
        from ..mitigation import ReadoutCalibration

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
        from .lifecycle import create_run

        return create_run(bundle, executor, **options)

    @classmethod
    def load(cls, path: str | Path) -> Run:
        """Read a run directory or its ``manifest.json``; see :func:`load_run`."""
        from .lifecycle import load_run

        return load_run(path)

    def rebuild_bundle(self) -> CircuitBundle:
        """Rebuild the circuit bundle from the manifest; see :func:`rebuild_bundle`."""
        return rebuild_bundle(self)

    def submit(
        self,
        executor: Any,
        bundle: CircuitBundle | None = None,
        *,
        resubmit: Sequence[str] = (),
        rerun: Sequence[str] = (),
    ) -> dict[str, ExecutionJob]:
        """Submit the bases without a job and record each job; see :func:`submit_run`.

        ``bundle`` defaults to the one rebuilt from the manifest. ``resubmit``
        retries uncertain, missing or failed jobs with their original settings;
        ``rerun`` replaces whole bases with the settings of ``executor``.
        """
        from .lifecycle import submit_run

        bundle = bundle if bundle is not None else rebuild_bundle(self)
        return submit_run(self, executor, bundle, resubmit=resubmit, rerun=rerun)

    def refresh(self, *, executor: Any = None) -> dict[str, str]:
        """Ask the provider for the status of unfinished jobs; see :func:`refresh_status`."""
        from .lifecycle import refresh_status

        return refresh_status(self, executor=executor)

    def fetch(self, **options: Any) -> dict[str, CircuitExecution]:
        """Collect finished jobs and store their counts; see :func:`fetch_results`."""
        from .lifecycle import fetch_results

        return fetch_results(self, **options)

    def analyse(self, **options: Any) -> dict[str, Any]:
        """Decode the stored counts and estimate class energies; see :func:`analyse_run`."""
        from .analysis import analyse_run

        return analyse_run(self, **options)

    def status_table(self):
        """Per-basis status table (DataFrame) for notebooks and inspection."""
        import pandas as pd

        by_basis = {record.basis: record for record in self.manifest.jobs}
        rows = []
        for basis in self.manifest.bases:
            record = by_basis.get(basis)
            if record is None:
                rows.append(
                    {
                        "basis": basis,
                        "status": "NOT_SUBMITTED",
                        "job_ids": "",
                        "shots": self.manifest.shots,
                        "counts_stored": False,
                        "usage_seconds": None,
                        "error": None,
                    }
                )
            else:
                rows.append(
                    {
                        "basis": basis,
                        "status": record.status,
                        "job_ids": ",".join(record.job_ids),
                        "shots": record.shots,
                        "counts_stored": self.has_counts(basis),
                        "usage_seconds": record.usage_seconds,
                        "error": record.error,
                    }
                )
        return pd.DataFrame(rows)

    def _repr_html_(self) -> str:
        from ..display import run_html

        return run_html(self)


def _circuit_file(run_path: Path, name: str, stage: str) -> Path:
    return run_path / "circuits" / f"{name}_{stage}.qpy"


def _read_circuits(path: Path) -> list[QuantumCircuit]:
    if not path.exists():
        return []
    with path.open("rb") as handle:
        return list(qpy.load(handle))


def _as_run(run: Run | str | Path) -> Run:
    if isinstance(run, Run):
        return run
    from .lifecycle import load_run

    return load_run(run)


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
            from .. import topology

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
    """Rebuild from the embedding JSON and gate order that ``build_heavy_hex_bundle`` stores."""

    from ..heavy_hex import HoneycombEmbedding
    from ..workflows import heavy_hex_bundle

    data = bundle_info.get("heavy_hex_embedding")
    if data is None:
        raise ValueError(
            "The manifest's bundle section has no heavy_hex_embedding; pass bundle= explicitly."
        )
    gate_order = bundle_info.get("heavy_hex_gate_order")
    if gate_order is None:
        raise ValueError(
            "The manifest's bundle section has no heavy_hex_gate_order; pass bundle= explicitly."
        )
    basis_bits = protocol.basis_bits if protocol.input_mode == "basis" else None
    return heavy_hex_bundle(
        HoneycombEmbedding.from_dict(data),
        spec,
        protocol.beta,
        protocol.input_mode,
        basis_bits,
        gate_order=gate_order,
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
