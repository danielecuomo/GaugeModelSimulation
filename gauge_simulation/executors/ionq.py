"""IonQ executor through qiskit-ionq, with offline dry runs and stand-in testing.

Safety model:

* String backends (``"simulator"``, ``"qpu.aria-1"``, ``"qpu.forte-1"``, ...)
  and IonQ backend objects are remote.  Submitting to them requires
  ``submit=True``; otherwise :meth:`IonQExecutor.submit` raises
  ``PermissionError``.  ``qiskit_ionq.IonQProvider()`` is created only inside
  ``submit``/retrieval, and reads the token from the ``IONQ_API_KEY``
  environment variable itself; this module never accepts, stores or logs a
  token.
* Any other ``BackendV2`` object (for example ``AerSimulator()``) is a local
  stand-in for offline tests and runs without ``submit=True``.
* :meth:`IonQExecutor.compile` is offline.  Constructing a qiskit-ionq
  backend performs an HTTP request (``helpers.get_n_qubits``), so the dry run
  transpiles to a generic all-to-all CNOT basis instead; its two-qubit count
  is the CNOT count that IonQ's compiler maps to native MS/ZZ gates.

Mixed input: with ``mixed_input="random_basis"`` (default) a purification
input is replaced by ``input_instances`` random basis inputs
(:mod:`.inputs`), whose counts are summed.  Static circuits go in one
multi-circuit job per distinct per-instance shot count (one job when
``shots`` is a multiple of the number of instances); dynamic circuits
(mid-circuit measurement/reset) use one job per instance, as qiskit-ionq
requires.  PauliEvolution gates are expanded to standard gates before
submission so no ``pauliexp`` term-ordering convention is relied upon.
"""

from __future__ import annotations

import copy
import re
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field, replace
from typing import Any
import uuid
import warnings

import numpy as np
from qiskit import QuantumCircuit, transpile
from scipy.sparse import SparseEfficiencyWarning

from ..circuits import CircuitBundle, add_final_measurements, build_tfim_circuit
from ..execution import CircuitExecution
from .base import (
    BASIS_SEED_STREAMS,
    BackendExecutor,
    CompiledPlan,
    ExecutionJob,
    active_qubits,
    backend_name,
    canonical_counts,
    check_basis,
    combine_job_statuses,
    is_dynamic_circuit,
    job_status_name,
    raw_job_id,
    register_marginals,
    two_qubit_gate_count,
    two_qubit_gate_counts,
)
from .inputs import aggregate_counts, random_basis_instances


MIXED_INPUTS = ("random_basis", "purification")
ERROR_MITIGATION_CHOICES = ("debiasing", "no_debiasing")

#: Simulator noise-model names per IonQ device family.  qiskit-ionq 1.1.1
#: does not validate names itself (the IonQ API does): its
#: ``helpers.NATIVE_2Q_BY_FAMILY`` knows the families ``aria`` and ``forte``.
#: IonQ's simulator guide (docs.ionq.com, "Simulation with noise models",
#: checked Dec 2026) lists ``"aria-1"``, ``"aria-2"``, ``"forte-1"`` and
#: ``"forte-enterprise-1"``; ``"aria-2"`` is marked legacy (its QPU was
#: retired in October 2025, the noise model is still offered).  The
#: qiskit-ionq README notes that per-shot memory needs a QPU or a noisy
#: simulator with ``memory=True``, and that mid-circuit measurement runs on
#: the simulator only with a noise model.
IONQ_NOISE_MODEL_VARIANTS: Mapping[str, tuple[str, ...]] = {
    "aria": ("aria-1", "aria-2"),
    "forte": ("forte-1", "forte-enterprise-1"),
}
#: Names IonQ documents as legacy (device retired, noise model kept).
LEGACY_NOISE_MODELS = ("aria-2",)

#: Basis of the offline all-to-all dry run (two-qubit gate = CNOT).
GENERIC_ALL_TO_ALL_BASIS = ("rz", "sx", "x", "cx")
_BACKEND_PATTERN = re.compile(r"^(simulator|qpu(\.[a-z0-9][a-z0-9._-]*)?)$")


def supported_noise_models() -> tuple[str, ...]:
    """``"ideal"`` plus the noise models of the families qiskit-ionq knows.

    All four named models are documented by IonQ; ``"aria-2"`` is legacy
    (:data:`LEGACY_NOISE_MODELS`).
    """

    families: Sequence[str]
    try:
        from qiskit_ionq.helpers import NATIVE_2Q_BY_FAMILY

        families = tuple(NATIVE_2Q_BY_FAMILY)
    except ImportError:  # pragma: no cover - optional dependency
        families = tuple(IONQ_NOISE_MODEL_VARIANTS)
    names = ["ideal"]
    for family in families:
        names.extend(IONQ_NOISE_MODEL_VARIANTS.get(family, (f"{family}-1",)))
    return tuple(names)


def normalize_backend_name(name: str) -> str:
    """Return ``"simulator"`` or ``"qpu[.<device>]"`` for an IonQ backend name."""

    value = str(name).strip().lower()
    if value.startswith("ionq_"):
        value = value[len("ionq_") :]
    if not _BACKEND_PATTERN.match(value):
        raise ValueError(
            f"Unknown IonQ backend {name!r}. Use 'simulator' or 'qpu.<device>' such as "
            "'qpu.aria-1' or 'qpu.forte-1', or pass a BackendV2 object as a local stand-in."
        )
    return value


def _is_ionq_backend(backend: Any) -> bool:
    return type(backend).__module__.split(".")[0] == "qiskit_ionq"


def expand_pauli_evolution(circuit: QuantumCircuit) -> QuantumCircuit:
    """Decompose every ``PauliEvolution`` gate into standard gates."""

    expanded = circuit
    for _ in range(8):
        if not any(item.operation.name == "PauliEvolution" for item in expanded.data):
            return expanded
        expanded = expanded.decompose(gates_to_decompose=["PauliEvolution"])
    raise RuntimeError("PauliEvolution gates could not be expanded.")  # pragma: no cover


def _transpile_batch(circuits: Sequence[QuantumCircuit], **options: Any) -> list[QuantumCircuit]:
    """Transpile several circuits with one pass manager, in this process.

    One call builds the pass manager once (per-circuit calls rebuild it from
    the backend target, ~60 ms each); ``num_processes=1`` avoids forking a
    multi-threaded interpreter, which is slower for small batches and can
    deadlock.
    """

    with warnings.catch_warnings():
        # PauliEvolution synthesis uses scipy.sparse.expm; its format hints are noise.
        warnings.filterwarnings("ignore", category=SparseEfficiencyWarning)
        compiled = transpile(list(circuits), num_processes=1, **options)
    return list(compiled) if isinstance(compiled, list) else [compiled]


def _instance_totals(
    rows: Sequence[Mapping[str, Any]], job_groups: Sequence[Sequence[int]]
) -> dict[str, Any]:
    """The numbers of a dry run that depend on which input instances are sent."""

    gates = [row["two_qubit_gate_count"] for row in rows]
    return {
        "shots": sum(row["shots"] for row in rows),
        "num_instances": len(rows),
        "num_jobs": len(job_groups),
        "job_groups": [list(group) for group in job_groups],
        "num_qubits": max(row["num_qubits"] for row in rows),
        "two_qubit_gates_per_instance": max(gates),
        "two_qubit_gates_total": sum(gates),
        "max_depth": max(row["depth"] for row in rows),
        "instances": list(rows),
    }


def stats_of_groups(
    stats: Mapping[str, Any], metadata: Mapping[str, Any], group_indices: Sequence[int]
) -> dict[str, Any]:
    """The dry run ``stats`` of a basis, for only some jobs of its saved record.

    ``metadata`` is the record's: the jobs repeat its instances and shots. Without all of
    these instances in ``stats``, only the numbers that the record contains are returned.
    """

    groups = [metadata["job_groups"][index] for index in group_indices]
    shots = {index: metadata["instance_shots"][index] for group in groups for index in group}
    rows = [
        {**row, "shots": shots[row["index"]]}
        for row in stats.get("instances", ())
        if row["index"] in shots
        and row["basis_bits"] == metadata["instance_basis_bits"][row["index"]]
    ]
    if len(rows) == len(shots):
        return {**stats, **_instance_totals(rows, groups)}
    return {
        "shots": sum(shots.values()),
        "num_instances": len(shots),
        "num_jobs": len(groups),
        "job_groups": groups,
    }


@dataclass(frozen=True)
class IonQPlan:
    """Offline dry run for an IonQ submission: one :class:`CompiledPlan` per input instance."""

    backend_name: str
    basis: str
    mixed_input: str
    input_strategy: str
    noise_model: str | None
    error_mitigation: str | None
    shots: int
    seed: int | None
    instances: tuple[CompiledPlan, ...]
    instance_shots: tuple[int, ...]
    instance_basis_bits: tuple[tuple[int, ...] | None, ...]
    job_groups: tuple[tuple[int, ...], ...]
    dynamic: bool
    target: str = "generic all-to-all (rz, sx, x, cx); no IonQ backend object is built offline"
    metadata: dict[str, Any] = field(default_factory=dict)

    @property
    def num_jobs(self) -> int:
        return len(self.job_groups)

    @property
    def num_qubits(self) -> int:
        return max(plan.num_qubits for plan in self.instances)

    @property
    def two_qubit_gates_per_instance(self) -> tuple[int, ...]:
        return tuple(plan.two_qubit_gate_count for plan in self.instances)

    @property
    def problems(self) -> tuple[str, ...]:
        return tuple(problem for plan in self.instances for problem in plan.problems)

    def to_dict(self) -> dict[str, object]:
        per_instance = []
        for index, (plan, shots, bits) in enumerate(
            zip(self.instances, self.instance_shots, self.instance_basis_bits)
        ):
            per_instance.append(
                {
                    "index": index,
                    "basis_bits": None if bits is None else "".join(str(bit) for bit in bits),
                    "shots": shots,
                    "num_qubits": plan.num_qubits,
                    "two_qubit_gate_count": plan.two_qubit_gate_count,
                    "two_qubit_gate_counts": dict(plan.two_qubit_gate_counts),
                    "depth": plan.depth,
                    "dynamic": plan.dynamic,
                }
            )
        return {
            "provider": "ionq",
            "backend": self.backend_name,
            "basis": self.basis,
            "mixed_input": self.mixed_input,
            "input_strategy": self.input_strategy,
            "noise_model": self.noise_model,
            "error_mitigation": self.error_mitigation,
            "seed": self.seed,
            "target": self.target,
            "dynamic": self.dynamic,
            **_instance_totals(per_instance, self.job_groups),
            "problems": list(self.problems),
            "metadata": dict(self.metadata),
        }


def _incomplete_submission(raw: Any) -> CircuitExecution:
    """Loader of a part-submitted basis: its results cannot be decoded."""

    raise ValueError("This basis was only partly submitted; its results cannot be decoded.")


def job_groups_for(
    instance_shots: Sequence[int], one_per_instance: bool
) -> tuple[tuple[int, ...], ...]:
    """Group instance indices into provider jobs.

    ``one_per_instance``: one job per instance (dynamic circuits, and the
    seeded ideal cloud simulator, see :meth:`IonQExecutor.one_job_per_instance`).
    Otherwise one multi-circuit job per distinct shot count, because a
    multi-circuit job applies one ``shots`` value to every circuit.
    """

    if one_per_instance:
        return tuple((index,) for index in range(len(instance_shots)))
    groups: dict[int, list[int]] = {}
    for index, shots in enumerate(instance_shots):
        groups.setdefault(int(shots), []).append(index)
    return tuple(tuple(indices) for _, indices in sorted(groups.items(), key=lambda item: -item[0]))


def execution_from_ionq_results(
    results: Sequence[Any],
    *,
    bundle: CircuitBundle,
    basis: str,
    measured_circuits: Sequence[QuantumCircuit],
    transpiled_circuits: Sequence[QuantumCircuit | None] | None,
    job_groups: Sequence[Sequence[int]],
    instance_shots: Sequence[int],
    instance_basis_bits: Sequence[Sequence[int] | None],
    backend_name: str,
    job_ids: Sequence[str],
    seed: int | None = None,
    metadata: Mapping[str, Any] | None = None,
) -> CircuitExecution:
    """Convert IonQ (or stand-in) results into one aggregated :class:`CircuitExecution`.

    ``results[j]`` is the Qiskit ``Result`` of provider job ``j``; experiment
    ``k`` of that job is instance ``job_groups[j][k]``.  Each experiment's
    counts are rewritten in canonical Qiskit key format for its measured
    circuit (qiskit-ionq returns compact or register-separated keys) and the
    instances are summed.  All instances share the original bundle's record
    and system registers, so the aggregate decodes with ``bundle``.
    """

    basis = check_basis(basis)
    if len(results) != len(job_groups):
        raise ValueError(f"Expected {len(job_groups)} job results, received {len(results)}.")
    per_instance: list[dict[str, object]] = []
    instance_counts: list[dict[str, int]] = []
    for job_index, (result, group) in enumerate(zip(results, job_groups)):
        for position, instance_index in enumerate(group):
            raw = result.get_counts(position)
            counts = canonical_counts(raw, measured_circuits[instance_index])
            instance_counts.append(counts)
            bits = instance_basis_bits[instance_index]
            per_instance.append(
                {
                    "instance": int(instance_index),
                    "job_index": job_index,
                    "experiment_index": position,
                    "basis_bits": None if bits is None else "".join(str(bit) for bit in bits),
                    "requested_shots": int(instance_shots[instance_index]),
                    "shots": int(sum(counts.values())),
                    "counts": counts,
                }
            )
    counts = aggregate_counts(instance_counts)
    combined = {
        "instances": per_instance,
        "job_groups": [list(group) for group in job_groups],
        "representative_instance": 0,
    }
    combined.update(dict(metadata or {}))
    transpiled = None
    if transpiled_circuits:
        transpiled = transpiled_circuits[0]
    return CircuitExecution(
        bundle=bundle,
        basis=basis,
        shots=int(sum(counts.values())),
        seed=seed,
        measured_circuit=measured_circuits[0],
        transpiled_circuit=transpiled,
        counts=counts,
        backend_name=backend_name,
        provider="ionq",
        job_id=",".join(job_ids) if job_ids else None,
        register_counts=register_marginals(counts, measured_circuits[0]),
        metadata=combined,
    )


class _KeptIonQJob:
    """Lazy reference to a previously accepted IonQ job preserved during a partial resume."""

    def __init__(self, identifier: str, retrieve: Callable[[str], Any]) -> None:
        self._identifier = identifier
        self._retrieve = retrieve

    def job_id(self) -> str:
        return self._identifier

    def status(self) -> Any:
        if not self._identifier:
            return "UNKNOWN"
        return self._retrieve(self._identifier).status()

    def result(self) -> Any:
        if not self._identifier:
            raise RuntimeError("IonQ job group has no recorded job id.")
        return self._retrieve(self._identifier).result()


def _variants_from_metadata(
    bundle: CircuitBundle, metadata: Mapping[str, Any]
) -> tuple[
    list[tuple[CircuitBundle, int]],
    tuple[tuple[int, ...], ...],
    tuple[int, ...],
    tuple[tuple[int, ...] | None, ...],
]:
    """Rebuild instance bundles, groups and shots from a saved ``JobRecord.metadata``.

    Only random-basis instances are rebuilt from their bits. With any other input the
    bundle itself was sent, and rebuilding it here would lose its own circuit
    (heavy-hex bundles, for example, are not built by :func:`build_tfim_circuit`).
    """

    required = ("job_groups", "instance_shots", "instance_basis_bits")
    if not all(key in metadata for key in required):
        raise ValueError(
            "This IonQ job record cannot be used: its metadata must contain job_groups, "
            "instance_shots and instance_basis_bits."
        )
    groups = tuple(tuple(int(index) for index in group) for group in metadata["job_groups"])
    instance_shots = tuple(int(value) for value in metadata["instance_shots"])
    raw_bits = metadata["instance_basis_bits"]
    if len(raw_bits) != len(instance_shots):
        raise ValueError("instance_basis_bits and instance_shots lengths do not match.")
    if not groups or any(not group for group in groups):
        raise ValueError("job_groups must be a non-empty sequence of non-empty index lists.")
    if any(index < 0 or index >= len(instance_shots) for group in groups for index in group):
        raise ValueError("job_groups contains an out-of-range instance index.")
    bits: tuple[tuple[int, ...] | None, ...] = tuple(
        None if value is None else tuple(int(bit) for bit in str(value)) for value in raw_bits
    )
    own_circuit = metadata.get("input_strategy") == "bundle"
    variants: list[tuple[CircuitBundle, int]] = []
    for row, shots in zip(bits, instance_shots):
        if row is None or own_circuit:
            variants.append((bundle, shots))
        else:
            protocol = replace(bundle.protocol, input_mode="basis", basis_bits=row)
            variants.append((build_tfim_circuit(bundle.spec, protocol), shots))
    return variants, groups, instance_shots, bits


def _resolve_resume_state(
    n_groups: int, previous: Any, group_indices: Sequence[int] | None
) -> tuple[list[str], list[str], list[int]]:
    """Initial slot ids, per-slot statuses and indices to submit for a basis."""

    if previous is None:
        job_ids = [""] * n_groups
        statuses = ["NOT_SUBMITTED"] * n_groups
    else:
        prev_ids = list(previous.job_ids)
        job_ids = [prev_ids[i] if i < len(prev_ids) else "" for i in range(n_groups)]
        prev_statuses = previous.metadata.get("job_statuses")
        if (
            isinstance(prev_statuses, Sequence)
            and not isinstance(prev_statuses, str)
            and len(prev_statuses) == n_groups
        ):
            statuses = [str(value).upper() for value in prev_statuses]
        else:
            statuses = ["SUBMITTED" if job_ids[i] else "NOT_SUBMITTED" for i in range(n_groups)]
    if group_indices is None:
        to_run = list(range(n_groups))
    else:
        to_run = list(dict.fromkeys(int(index) for index in group_indices))
        bad = [index for index in to_run if index < 0 or index >= n_groups]
        if bad:
            raise ValueError(f"group_indices out of range for {n_groups} group(s): {bad}.")
    return job_ids, statuses, to_run


class IonQExecutor(BackendExecutor):
    """Run ancilla-resolved circuits on IonQ (simulator or QPU) through qiskit-ionq.

    ``noise_model`` applies to the IonQ cloud simulator only (``None`` means
    ``"ideal"``) and must be one of :func:`supported_noise_models`.
    ``error_mitigation`` (``"debiasing"``/``"no_debiasing"`` or a
    ``qiskit_ionq.ErrorMitigation`` member) applies to QPUs only.  ``seed``
    fixes the random-basis instances, the transpiler and the per-job
    simulator seeds (:meth:`job_seed`); with a seed, the ideal cloud
    simulator runs one job per instance (:meth:`one_job_per_instance`).
    """

    provider = "ionq"

    def __init__(
        self,
        backend: str | Any = "simulator",
        *,
        shots: int = 1024,
        input_instances: int = 32,
        mixed_input: str = "random_basis",
        noise_model: str | None = None,
        error_mitigation: Any = None,
        submit: bool = False,
        seed: int | None = 2026,
        optimization_level: int = 1,
        provider: Any = None,
    ) -> None:
        if isinstance(shots, bool) or int(shots) != shots or int(shots) <= 0:
            raise ValueError("shots must be a positive integer.")
        if (
            isinstance(input_instances, bool)
            or int(input_instances) != input_instances
            or int(input_instances) <= 0
        ):
            raise ValueError("input_instances must be a positive integer.")
        mixed = str(mixed_input).lower()
        if mixed not in MIXED_INPUTS:
            raise ValueError(
                f"mixed_input must be one of {list(MIXED_INPUTS)}; got {mixed_input!r}."
            )
        if optimization_level not in range(4):
            raise ValueError("optimization_level must be 0, 1, 2, or 3 (IonQ recommends 0 or 1).")

        if isinstance(backend, str):
            self.backend_selection: str | Any = normalize_backend_name(backend)
            self.remote = True
            self.is_simulator = self.backend_selection == "simulator"
            self.backend_label = self.backend_selection
        else:
            if not callable(getattr(backend, "run", None)):
                raise ValueError("backend must be an IonQ backend name or a BackendV2 object.")
            self.backend_selection = backend
            self.remote = _is_ionq_backend(backend)
            self.is_simulator = bool(getattr(backend, "_simulator", not self.remote))
            self.backend_label = backend_name(backend)

        self.noise_model = self._validated_noise_model(noise_model)
        self.error_mitigation = self._validated_error_mitigation(error_mitigation)
        self.shots = int(shots)
        self.input_instances = int(input_instances)
        self.mixed_input = mixed
        self.hardware_submission_enabled = bool(submit)
        self.seed = seed
        self.optimization_level = int(optimization_level)
        self._provider = provider
        self._backend_object: Any = None

    # ------------------------------------------------------------ validation
    def _validated_noise_model(self, noise_model: str | None) -> str | None:
        if noise_model is None:
            return None
        name = str(noise_model).strip().lower()
        allowed = supported_noise_models()
        if name not in allowed:
            raise ValueError(
                f"Unknown IonQ noise_model {noise_model!r}; allowed values: {list(allowed)}. "
                "Re-check the list against IonQ's current simulator documentation."
            )
        if not (self.remote and self.is_simulator):
            raise ValueError(
                "noise_model applies to the IonQ cloud simulator only "
                f"(backend {self.backend_label!r}); omit it for QPUs and local stand-ins."
            )
        return name

    def _validated_error_mitigation(self, value: Any) -> str | None:
        if value is None:
            return None
        member = getattr(value, "name", None)
        name = str(member if member is not None else value).strip().lower()
        if name not in ERROR_MITIGATION_CHOICES:
            raise ValueError(
                f"error_mitigation must be one of {list(ERROR_MITIGATION_CHOICES)} or a "
                f"qiskit_ionq.ErrorMitigation member; got {value!r}."
            )
        if not self.remote or self.is_simulator:
            raise ValueError(
                f"error_mitigation applies to IonQ QPUs only (backend {self.backend_label!r})."
            )
        return name

    @property
    def effective_noise_model(self) -> str | None:
        if self.remote and self.is_simulator:
            return self.noise_model or "ideal"
        return None

    # -------------------------------------------------------------- instances
    def input_strategy(self, bundle: CircuitBundle) -> str:
        """``"random_basis"`` when the purification input is replaced, else ``"bundle"``."""

        if (
            self.mixed_input == "random_basis"
            and getattr(bundle, "kind", "generic") == "generic"
            and bundle.protocol.input_mode == "purification"
        ):
            return "random_basis"
        return "bundle"

    def instances(self, bundle: CircuitBundle) -> list[tuple[CircuitBundle, int]]:
        """``(bundle, shots)`` pairs that are actually executed."""

        if self.input_strategy(bundle) == "random_basis":
            return random_basis_instances(bundle, self.input_instances, self.shots, self.seed)
        return [(bundle, self.shots)]

    def one_job_per_instance(self, dynamic: bool) -> bool:
        """Whether every instance gets its own provider job.

        Dynamic circuits always do.  So does the ideal IonQ cloud simulator
        when a seed is set: qiskit-ionq (1.1.1 and main, December 2026) draws
        the counts of every circuit of a job client-side from
        ``numpy.random.RandomState(sampler_seed)``, so the circuits of one
        seeded job reuse the same random numbers.  For 32 random-basis
        instances in one job this made the spread of the energy about 3.4
        times its reported standard error.  One job per instance gives every
        circuit its own ``sampler_seed``; ``seed=None`` keeps multi-circuit
        jobs with fresh randomness for each circuit.
        """

        if dynamic:
            return True
        return (
            self.remote
            and self.is_simulator
            and self.effective_noise_model == "ideal"
            and self.seed is not None
        )

    def _check_dynamic_support(self, dynamic: bool) -> None:
        if dynamic and self.remote and self.is_simulator and self.effective_noise_model == "ideal":
            raise ValueError(
                "Dynamic circuits (mid-circuit measurement/reset) return per-shot register "
                "data on the IonQ simulator only with a noise model; pass e.g. "
                "noise_model='aria-1' or use a QPU."
            )

    # ---------------------------------------------------------------- compile
    def compile(self, bundle: CircuitBundle, basis: str = "ancilla") -> IonQPlan:
        """Offline dry run on a generic all-to-all target; never contacts IonQ."""

        basis = check_basis(basis)
        variants = self.instances(bundle)
        measured_circuits = [
            add_final_measurements(variant, basis=basis) for variant, _ in variants
        ]
        compiled_circuits = _transpile_batch(
            measured_circuits,
            basis_gates=list(GENERIC_ALL_TO_ALL_BASIS),
            optimization_level=self.optimization_level,
            seed_transpiler=self.seed,
        )
        plans = []
        for measured, compiled in zip(measured_circuits, compiled_circuits):
            plans.append(
                CompiledPlan(
                    provider=self.provider,
                    backend_name=self.backend_label,
                    basis=basis,
                    measured_circuit=measured,
                    transpiled_circuit=compiled,
                    optimization_level=self.optimization_level,
                    num_qubits=int(measured.num_qubits),
                    physical_qubits=active_qubits(compiled),
                    depth=int(compiled.depth() or 0),
                    two_qubit_gate_counts=two_qubit_gate_counts(compiled),
                    two_qubit_gate_count=two_qubit_gate_count(compiled),
                    swap_count=0,
                    initial_layout=None,
                    final_layout=None,
                    dynamic=is_dynamic_circuit(measured),
                    metadata={"target": "generic all-to-all"},
                )
            )
        dynamic = any(plan.dynamic for plan in plans)
        self._check_dynamic_support(dynamic)
        instance_shots = tuple(shots for _, shots in variants)
        return IonQPlan(
            backend_name=self.backend_label,
            basis=basis,
            mixed_input=self.mixed_input,
            input_strategy=self.input_strategy(bundle),
            noise_model=self.effective_noise_model,
            error_mitigation=self.error_mitigation,
            shots=self.shots,
            seed=self.seed,
            instances=tuple(plans),
            instance_shots=instance_shots,
            instance_basis_bits=tuple(variant.protocol.basis_bits for variant, _ in variants),
            job_groups=job_groups_for(instance_shots, self.one_job_per_instance(dynamic)),
            dynamic=dynamic,
            metadata={"remote": self.remote, "submit_enabled": self.hardware_submission_enabled},
        )

    # ----------------------------------------------------------------- submit
    def _resolve_backend(self) -> Any:
        if not isinstance(self.backend_selection, str):
            return self.backend_selection
        if self._backend_object is None:
            provider = self._provider
            if provider is None:
                try:
                    from qiskit_ionq import IonQProvider
                except ImportError as exc:  # pragma: no cover - optional dependency
                    raise ImportError(
                        "Install the [ionq] extra (qiskit-ionq) to submit to IonQ."
                    ) from exc
                provider = IonQProvider()  # token from IONQ_API_KEY, read by qiskit-ionq
                self._provider = provider
            self._backend_object = provider.get_backend(self.backend_selection)
        return self._backend_object

    def _transpile(self, measured: Sequence[QuantumCircuit], backend: Any) -> list[QuantumCircuit]:
        circuits = [expand_pauli_evolution(item) if self.remote else item for item in measured]
        return _transpile_batch(
            circuits,
            backend=backend,
            optimization_level=self.optimization_level,
            seed_transpiler=self.seed,
        )

    def job_seed(self, job_index: int, basis: str | None = None) -> int | None:
        """Simulator seed of provider job ``job_index`` (``None`` without a seed).

        Aer seeds shot ``i`` of a per-shot (dynamic-circuit) simulation with
        ``seed + i``, so consecutive seeds replay almost the same random
        stream: one-job-per-instance runs seeded ``seed + job_index`` gave
        strongly correlated instances and a far too small error bar.  Job
        seeds therefore start from a hash of ``seed`` and of ``basis`` (runs
        with nearby seeds, and the bases of one run, are unrelated) and are
        spaced by the total shot count (the jobs of one basis never share a
        stream).  The result fits IonQ's 32-bit ``sampler_seed``.
        :meth:`submit` passes the basis; ``basis=None`` hashes the seed alone.
        """

        if self.seed is None:
            return None
        if basis is None:
            sequence = np.random.SeedSequence(int(self.seed))
        else:
            stream = BASIS_SEED_STREAMS[check_basis(basis)]
            sequence = np.random.SeedSequence(int(self.seed), spawn_key=(stream,))
        base = int(sequence.generate_state(1)[0])
        return (base + int(job_index) * self.shots) % 2**32

    def run_settings(self) -> dict[str, Any]:
        """Backend, shots, input instances, seed, noise model, error mitigation, compile level."""

        return {
            **super().run_settings(),
            "backend": self.backend_label,
            "noise_model": self.effective_noise_model,
        }

    def with_run_settings(self, settings: Mapping[str, Any]) -> IonQExecutor:
        """Copy of this executor (same backend, provider and lock) with saved settings.

        ``settings`` uses the names of :meth:`run_settings`; names it lacks keep this
        executor's value.  Settings saved for another backend are refused.
        """

        saved = {**self.run_settings(), **settings}
        self._check_run_backend(saved["backend"])
        restored = copy.copy(self)
        restored.shots = int(saved["shots"])
        restored.seed = saved["seed"]
        restored.optimization_level = int(saved["optimization_level"])
        restored.input_instances = int(saved["input_instances"])
        restored.mixed_input = str(saved["mixed_input"])
        restored.noise_model = self._validated_noise_model(saved["noise_model"])
        restored.error_mitigation = self._validated_error_mitigation(saved["error_mitigation"])
        return restored

    def _check_run_backend(self, run_backend: Any) -> None:
        if str(run_backend) != self.backend_label:
            raise ValueError(
                f"Run was created on backend {str(run_backend)!r}, but this executor is "
                f"configured for {self.backend_label!r}."
            )

    def _run_options(self, job_index: int, settings: Mapping[str, Any]) -> dict[str, Any]:
        seed = settings["job_seeds"][job_index]
        if not self.remote:
            return {} if seed is None else {"seed_simulator": seed}
        options: dict[str, Any] = {}
        if self.is_simulator:
            options["noise_model"] = settings["noise_model"]
            if seed is not None:
                options["sampler_seed"] = seed
        elif settings["error_mitigation"] is not None:
            from qiskit_ionq import ErrorMitigation

            options["error_mitigation"] = ErrorMitigation[str(settings["error_mitigation"]).upper()]
        return options

    def submit(
        self,
        bundle: CircuitBundle,
        basis: str = "ancilla",
        *,
        on_job: Callable[[ExecutionJob], None] | None = None,
        previous: Any = None,
        group_indices: Sequence[int] | None = None,
    ) -> ExecutionJob:
        """Submit one basis: one provider job per group of input instances.

        ``on_job`` is called right before each provider job is sent, with
        ``job_ids`` aligned to ``job_groups`` and ``metadata["job_statuses"]``
        marking the in-flight slot ``"SUBMITTING"`` (keeping earlier accepted
        ids), so an interrupted submission blocks accidental duplicates
        (:func:`..runs.submit_run` uses this). It is called again as soon as
        the provider returns the job id, with the slot ``"SUBMITTED"``, before
        the job's status is queried.

        Pass ``previous`` (a saved :class:`..runs.JobRecord`) and optional
        ``group_indices`` to resume only those groups while preserving the
        original ``job_groups``, ``instance_shots``, ``instance_basis_bits``,
        kept provider job ids, and the saved ``metadata["run_settings"]``
        (:meth:`run_settings` and the per-group ``job_seeds``): the retried
        groups are checked, compiled and run with the original settings whatever
        this executor's defaults.  A record without them, or from another
        backend, is refused before anything is sent.
        """

        basis = check_basis(basis)
        if self.remote and not self.hardware_submission_enabled:
            raise PermissionError(
                "IonQ submission is locked. Set submit=True in Python or add --submit on "
                "the command line after reviewing the dry run (compile() or --dry-run)."
            )
        runner = self  # the executor whose settings compile, check and seed the jobs
        saved: Mapping[str, Any] = {}
        if previous is not None:
            variants, saved_groups, instance_shots, bits = _variants_from_metadata(
                bundle, previous.metadata
            )
            strategy = str(previous.metadata.get("input_strategy") or self.input_strategy(bundle))
            saved = previous.metadata.get("run_settings") or {}
            if len(saved.get("job_seeds", ())) != len(saved_groups):
                raise ValueError(
                    f"Cannot resume IonQ basis {basis!r}: its record does not store the settings "
                    "its jobs ran with, so a retried group could differ from the kept ones. Pass "
                    f"rerun=[{basis!r}] to submit the whole basis again."
                )
            runner = self.with_run_settings(saved)
        else:
            variants = self.instances(bundle)
            saved_groups = None
            instance_shots = tuple(shots for _, shots in variants)
            bits = tuple(variant.protocol.basis_bits for variant, _ in variants)
            strategy = self.input_strategy(bundle)
        measured = [add_final_measurements(variant, basis=basis) for variant, _ in variants]
        dynamic = any(is_dynamic_circuit(circuit) for circuit in measured)
        runner._check_dynamic_support(dynamic)
        backend = self._resolve_backend()
        transpiled = runner._transpile(measured, backend)
        groups = (
            saved_groups
            if saved_groups is not None
            else job_groups_for(instance_shots, self.one_job_per_instance(dynamic))
        )
        label = (
            backend_name(backend)
            if not isinstance(self.backend_selection, str)
            else self.backend_label
        )
        job_metadata = {
            "basis": basis,
            "job_groups": [list(group) for group in groups],
            "instance_shots": list(instance_shots),
            "instance_basis_bits": [
                None if row is None else "".join(str(bit) for bit in row) for row in bits
            ],
            "input_strategy": strategy,
            "dynamic": dynamic,
        }
        settings = {
            **runner.run_settings(),
            "job_seeds": [runner.job_seed(index, basis) for index in range(len(groups))],
            **saved,
        }
        job_metadata["run_settings"] = settings
        job_ids, statuses, to_run = _resolve_resume_state(len(groups), previous, group_indices)
        raw_by_index: dict[int, Any] = {}
        for job_index in to_run:
            group = groups[job_index]
            circuits = [transpiled[index] for index in group]
            run_input = circuits[0] if len(circuits) == 1 else circuits
            job_ids[job_index] = ""
            statuses[job_index] = "SUBMITTING"
            if on_job is not None:
                on_job(
                    ExecutionJob(
                        provider=self.provider,
                        backend=label,
                        raw_job=None,
                        loader=_incomplete_submission,
                        job_ids=tuple(job_ids),
                        metadata={**job_metadata, "job_statuses": list(statuses)},
                    )
                )
            raw = backend.run(
                run_input,
                shots=instance_shots[group[0]],
                **self._run_options(job_index, settings),
            )
            raw_by_index[job_index] = raw
            identifier = raw_job_id(raw) or (
                "" if self.remote else f"ionq-local-{basis}-{job_index}-{uuid.uuid4().hex}"
            )
            job_ids[job_index] = identifier
            if not identifier:
                statuses[job_index] = "SUBMITTING"
                continue
            # Save the accepted id before asking for its status: an interrupted status
            # lookup must leave a job that a later session can retrieve.
            statuses[job_index] = "SUBMITTED"
            if on_job is not None:
                on_job(
                    ExecutionJob(
                        provider=self.provider,
                        backend=label,
                        raw_job=None,
                        loader=_incomplete_submission,
                        job_ids=tuple(job_ids),
                        metadata={**job_metadata, "job_statuses": list(statuses)},
                    )
                )
            try:
                statuses[job_index] = job_status_name(raw)
            except Exception:  # noqa: BLE001 - status may need the network
                statuses[job_index] = "SUBMITTED"
        identifiers = tuple(job_ids)
        raw_jobs = [
            raw_by_index[index]
            if index in raw_by_index
            else _KeptIonQJob(identifiers[index], self.retrieve_job)
            for index in range(len(groups))
        ]

        def load(raw) -> CircuitExecution:
            jobs = raw if isinstance(raw, tuple) else (raw,)
            return execution_from_ionq_results(
                [job.result() for job in jobs],
                bundle=bundle,
                basis=basis,
                measured_circuits=measured,
                transpiled_circuits=transpiled,
                job_groups=groups,
                instance_shots=instance_shots,
                instance_basis_bits=bits,
                backend_name=label,
                job_ids=identifiers,
                seed=settings["seed"],
                metadata={
                    "input_strategy": strategy,
                    "noise_model": settings["noise_model"],
                    "error_mitigation": settings["error_mitigation"],
                },
            )

        return ExecutionJob(
            provider=self.provider,
            backend=label,
            raw_jobs=raw_jobs,
            loader=load,
            job_ids=identifiers,
            metadata={**job_metadata, "job_statuses": list(statuses)},
        )

    def compile_for_saved_run(
        self,
        bundle: CircuitBundle,
        bases: Sequence[str],
        plans: Mapping[str, Any] | None = None,
        *,
        run_backend: str,
        local_backend: bool,
    ) -> dict[str, Any]:
        """Check, before anything is sent, that ``bases`` can run on the saved run's backend.

        IonQ circuits are compiled at submission, so ``plans`` are returned unchanged.
        Random-basis instances change only the input layer, so ``bundle`` itself tells
        whether they are dynamic.
        """

        if self.remote or not local_backend:
            self._check_run_backend(run_backend)
        for basis in bases:
            self._check_dynamic_support(is_dynamic_circuit(add_final_measurements(bundle, basis)))
        return dict(plans or {})

    def submit_for_run(
        self,
        bundle: CircuitBundle,
        basis: str,
        plan: Any = None,
        *,
        on_job: Callable[[ExecutionJob], None] | None = None,
    ) -> ExecutionJob:
        """Submit one basis of a saved run (recompiled with the same seeded instances)."""

        return self.submit(bundle, basis, on_job=on_job)

    def resume_for_run(
        self,
        bundle: CircuitBundle,
        basis: str,
        record: Any,
        group_indices: Sequence[int],
        *,
        on_job: Callable[[ExecutionJob], None] | None = None,
    ) -> ExecutionJob:
        """Resume only ``group_indices`` of a saved basis with its settings, keeping other jobs."""

        return self.submit(
            bundle, basis, on_job=on_job, previous=record, group_indices=group_indices
        )

    # -------------------------------------------------------------- retrieval
    def retrieve_job(self, job_id: str):
        """Fetch a submitted IonQ job by id (creates the provider lazily; network)."""

        if not self.remote:
            raise ValueError("Local stand-in jobs cannot be retrieved by id.")
        return self._resolve_backend().retrieve_job(str(job_id))

    # --------------------------------------------------- run-lifecycle hooks
    def run_options(self) -> dict[str, Any]:
        return {
            "noise_model": self.noise_model,
            "error_mitigation": self.error_mitigation,
            "input_instances": self.input_instances,
            "mixed_input": self.mixed_input,
        }

    def is_local_run(self, plans: Mapping[str, Any] | None = None) -> bool:
        return not bool(self.remote)

    @classmethod
    def from_manifest(
        cls,
        manifest: Any,
        *,
        profile: str | None = None,
        instance: str | None = None,
    ) -> IonQExecutor:
        return cls(manifest.backend, shots=manifest.shots, seed=manifest.seed)

    @classmethod
    def fetch_job_record_with(
        cls,
        retriever: Any,
        run: Any,
        record: Any,
        bundle: CircuitBundle,
    ) -> tuple[str, CircuitExecution | None, float | None]:
        raw_jobs: list[Any] = []
        statuses: list[str] = []
        errors: list[str] = []
        for job_id in record.job_ids:
            if not job_id:
                raw_jobs.append(None)
                statuses.append("UNKNOWN")
                continue
            try:
                raw = retriever.retrieve_job(job_id)
                raw_jobs.append(raw)
                statuses.append(job_status_name(raw))
            except Exception as exc:  # noqa: BLE001 - inspect remaining jobs in the group
                raw_jobs.append(None)
                statuses.append("UNKNOWN")
                errors.append(f"{job_id}: {type(exc).__name__}: {exc}")
        record.metadata["job_statuses"] = statuses
        if errors:
            record.metadata["error"] = "; ".join(errors)
            if all(raw is None for raw in raw_jobs):
                return "RETRIEVE_FAILED", None, None
        else:
            record.metadata.pop("error", None)
        status = combine_job_statuses(statuses)
        if status != "DONE":
            return status, None, None
        # After a rerun, the instances and the seed are the job's own, not the run's.
        metadata = record.metadata
        variants, groups, instance_shots, bits = _variants_from_metadata(bundle, metadata)
        settings = metadata.get("run_settings") or {}
        execution = execution_from_ionq_results(
            [job.result() for job in raw_jobs],
            bundle=bundle,
            basis=record.basis,
            measured_circuits=[
                add_final_measurements(variant, basis=record.basis) for variant, _ in variants
            ],
            transpiled_circuits=None,
            job_groups=groups,
            instance_shots=instance_shots,
            instance_basis_bits=bits,
            backend_name=run.manifest.backend,
            job_ids=list(record.job_ids),
            seed=settings.get("seed", run.manifest.seed),
            metadata={"input_strategy": metadata.get("input_strategy")},
        )
        return status, execution, None


__all__ = [
    "ERROR_MITIGATION_CHOICES",
    "GENERIC_ALL_TO_ALL_BASIS",
    "IONQ_NOISE_MODEL_VARIANTS",
    "IonQExecutor",
    "IonQPlan",
    "LEGACY_NOISE_MODELS",
    "MIXED_INPUTS",
    "execution_from_ionq_results",
    "expand_pauli_evolution",
    "job_groups_for",
    "normalize_backend_name",
    "supported_noise_models",
]
