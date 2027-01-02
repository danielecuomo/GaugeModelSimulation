"""Common executor and asynchronous-job interfaces.

Conventions shared by every provider (see the package documentation):

* Qiskit count keys list classical registers in reverse creation order,
  separated by single spaces, each register written most-significant bit
  first.  :func:`canonical_counts` converts any provider key format into this
  form for a given measured circuit.
* Every circuit built by this package stores record bits in clbits
  ``0..R-1`` and system bits in clbits ``R..R+n-1``; decoders therefore only
  need the little-endian clbit order (``measurements.displayed_bits_little_endian``).
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from collections import Counter
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from types import MappingProxyType
from typing import Any

import numpy as np
from qiskit import QuantumCircuit
from qiskit.circuit import ControlFlowOp

from ..circuits import CircuitBundle
from ..execution import CircuitExecution
from ..measurements import displayed_bits_little_endian, shot_number


#: Instructions that never count as gates in resource statistics.
NON_GATE_OPERATIONS = frozenset({"barrier", "measure", "delay"})
_DIRECTIVES = frozenset({"barrier", "delay"})


def backend_name(backend: Any) -> str:
    """Return a stable readable name for a simulator or hardware backend (or its name)."""

    if isinstance(backend, str):
        return backend
    name = getattr(backend, "name", None)
    if callable(name):
        name = name()
    return str(name or backend.__class__.__name__)


def raw_job_id(job: Any) -> str | None:
    """Read a provider job identifier without assuming a specific SDK."""

    value = getattr(job, "job_id", None)
    if callable(value):
        value = value()
    return None if value is None or value == "" else str(value)


def _says_job_failed(exc: Exception) -> bool:
    """Whether a provider raised ``exc`` because the job itself failed.

    qiskit-ionq has no status for such a job: it raises ``IonQJobFailureError``, also when
    the job is retrieved by id.
    """

    return any(cls.__name__ == "IonQJobFailureError" for cls in type(exc).__mro__)


def job_status_name(job: Any) -> str:
    """Return a provider job status as an upper-case string such as ``"DONE"``.

    IBM Runtime returns strings, Aer and IonQ return ``JobStatus`` enums.
    """

    value = getattr(job, "status", None)
    if callable(value):
        try:
            value = value()
        except Exception as exc:
            if not _says_job_failed(exc):
                raise
            value = "ERROR"
    name = getattr(value, "name", value)
    return str(name or "UNKNOWN").upper()


def two_qubit_gate_counts(circuit: QuantumCircuit) -> dict[str, int]:
    """Count operations acting on exactly two qubits, by operation name.

    Barriers, measurements and delays are excluded.  On a transpiled (ISA)
    circuit this is the native entangling-gate count; on a logical circuit a
    two-qubit ``PauliEvolution`` box counts once and three-qubit boxes are not
    counted, so use transpiled circuits for hardware budgets.
    """

    counts: Counter[str] = Counter()
    for instruction in circuit.data:
        operation = instruction.operation
        if operation.name in NON_GATE_OPERATIONS or len(instruction.qubits) != 2:
            continue
        counts[operation.name] += 1
    return dict(sorted(counts.items()))


def two_qubit_gate_count(circuit: QuantumCircuit) -> int:
    """Total number of two-qubit operations (see :func:`two_qubit_gate_counts`)."""

    return int(sum(two_qubit_gate_counts(circuit).values()))


def active_qubits(circuit: QuantumCircuit) -> tuple[int, ...]:
    """Indices of qubits touched by any instruction other than barriers/delays."""

    used: set[int] = set()
    for instruction in circuit.data:
        if instruction.operation.name in _DIRECTIVES:
            continue
        used.update(circuit.find_bit(qubit).index for qubit in instruction.qubits)
    return tuple(sorted(used))


def is_dynamic_circuit(circuit: QuantumCircuit) -> bool:
    """Return whether a circuit needs mid-circuit measurement or reset support.

    A circuit is dynamic when it contains a reset, a control-flow operation, or
    any operation (including a second measurement) on a qubit that has
    already been measured.  This is slightly stricter than qiskit-ionq's own
    test, so a circuit classified as static here is always accepted in a
    multi-circuit IonQ job.
    """

    measured: set[int] = set()
    for instruction in circuit.data:
        operation = instruction.operation
        if operation.name in _DIRECTIVES:
            continue
        if isinstance(operation, ControlFlowOp) or operation.name == "reset":
            return True
        indices = {circuit.find_bit(qubit).index for qubit in instruction.qubits}
        if measured & indices:
            return True
        if operation.name == "measure":
            measured.update(indices)
    return False


def _register_slices(circuit: QuantumCircuit) -> list[tuple[str, list[int]]]:
    """Return ``(name, clbit indices)`` for each classical register in creation order."""

    slices = []
    covered: list[int] = []
    for register in circuit.cregs:
        indices = [circuit.find_bit(bit).index for bit in register]
        slices.append((register.name, indices))
        covered.extend(indices)
    if sorted(covered) != list(range(circuit.num_clbits)):
        raise ValueError(
            "Count conversion needs every classical bit to belong to exactly one "
            f"register; circuit {circuit.name!r} has registers "
            f"{[register.name for register in circuit.cregs]} over {circuit.num_clbits} clbits."
        )
    return slices


def _little_endian_bits(key: Any, total_bits: int) -> tuple[int, ...]:
    if isinstance(key, int):
        if key < 0 or key >= 2**total_bits:
            raise ValueError(f"Integer count key {key} does not fit in {total_bits} bits.")
        return tuple((key >> index) & 1 for index in range(total_bits))
    text = str(key).replace(" ", "").replace("_", "")
    if text and not text.startswith(("0x", "0X")):
        text = text.zfill(total_bits)  # a provider can leave out leading zeros
    return displayed_bits_little_endian(text, total_bits)


def canonical_counts(counts: Mapping[Any, int], circuit: QuantumCircuit) -> dict[str, int]:
    """Rewrite counts in Qiskit's canonical key format for ``circuit``.

    Accepted input keys: compact or space-separated binary strings (most
    significant clbit first), ``0x`` hexadecimal strings, or integers whose
    bit ``i`` is clbit ``i``.  Output keys list the registers in reverse
    creation order, separated by spaces, each most-significant bit first, so
    they are identical to Aer's ``get_counts`` keys.  Equal keys are summed and
    zero counts dropped.
    """

    slices = _register_slices(circuit)
    total_bits = circuit.num_clbits
    output: Counter[str] = Counter()
    for key, raw_value in counts.items():
        value = shot_number(key, raw_value)
        if value == 0:
            continue
        bits = _little_endian_bits(key, total_bits)
        parts = [
            "".join(str(bits[index]) for index in reversed(indices))
            for _, indices in reversed(slices)
        ]
        output[" ".join(parts)] += value
    return dict(sorted(output.items()))


def register_marginals(
    counts: Mapping[str, int],
    circuit: QuantumCircuit,
) -> dict[str, dict[str, int]]:
    """Marginal counts per classical register, keyed by register name."""

    slices = _register_slices(circuit)
    marginals: dict[str, Counter[str]] = {name: Counter() for name, _ in slices}
    for key, value in canonical_counts(counts, circuit).items():
        for (name, _), part in zip(reversed(slices), key.split(" ")):
            marginals[name][part] += value
    return {name: dict(sorted(values.items())) for name, values in marginals.items()}


@dataclass(frozen=True)
class CompiledPlan:
    """Result of an offline compilation (dry run) for one measurement basis.

    ``initial_layout``/``final_layout`` map logical circuit qubit ``i`` to a
    physical device qubit before and after routing.  ``problems`` lists
    native-layout violations (SWAPs, uncoupled pairs, qubits outside the
    layout image, moved layout); they are fatal only when an executor is
    asked for a SWAP-free compilation.  ``backend`` holds the backend object
    the plan was compiled for and is never serialised.
    ``calibration_circuits`` are transpiled readout-calibration circuits that
    run in the same job after the measured circuit (IBM
    ``readout_calibration``); ``metadata["readout_calibration"]`` describes
    them.
    """

    provider: str
    backend_name: str
    basis: str
    measured_circuit: QuantumCircuit
    transpiled_circuit: QuantumCircuit
    optimization_level: int
    num_qubits: int
    physical_qubits: tuple[int, ...]
    depth: int
    two_qubit_gate_counts: dict[str, int]
    two_qubit_gate_count: int
    swap_count: int
    initial_layout: tuple[int, ...] | None
    final_layout: tuple[int, ...] | None
    dynamic: bool
    problems: tuple[str, ...] = ()
    metadata: dict[str, Any] = field(default_factory=dict)
    calibration_circuits: tuple[QuantumCircuit, ...] = field(
        default=(), repr=False, compare=False
    )
    backend: Any = field(default=None, repr=False, compare=False)

    @property
    def ok(self) -> bool:
        return not self.problems

    def to_dict(self) -> dict[str, object]:
        """JSON-friendly statistics; circuits and the backend object are omitted."""

        return {
            "provider": self.provider,
            "backend": self.backend_name,
            "basis": self.basis,
            "optimization_level": self.optimization_level,
            "num_qubits": self.num_qubits,
            "num_clbits": int(self.measured_circuit.num_clbits),
            "physical_qubits": list(self.physical_qubits),
            "num_physical_qubits": len(self.physical_qubits),
            "depth": self.depth,
            "two_qubit_gate_counts": dict(self.two_qubit_gate_counts),
            "two_qubit_gate_count": self.two_qubit_gate_count,
            "swap_count": self.swap_count,
            "initial_layout": None if self.initial_layout is None else list(self.initial_layout),
            "final_layout": None if self.final_layout is None else list(self.final_layout),
            "dynamic": self.dynamic,
            "problems": list(self.problems),
            "metadata": dict(self.metadata),
        }

    def _repr_html_(self) -> str:
        from ..display import compiled_plan_html

        return compiled_plan_html(self)


_FINAL_FAILURE_STATES = ("ERROR", "CANCELLED", "FAILED")
_PROGRESS_ORDER = ("SUBMITTED", "INITIALIZING", "VALIDATING", "QUEUED", "RUNNING", "DONE")


def combine_job_statuses(statuses: Sequence[str]) -> str:
    """Combine per-job statuses: identical statuses pass through, failures
    dominate, unknown states beat partial progress, otherwise the least
    advanced state is reported."""

    if not statuses:
        return "UNKNOWN"
    normalized = [str(status).upper() for status in statuses]
    unique = set(normalized)
    if len(unique) == 1:
        return normalized[0]
    for failure in _FINAL_FAILURE_STATES:
        if failure in unique:
            return failure
    if unique - set(_PROGRESS_ORDER):
        return "UNKNOWN"
    for status in _PROGRESS_ORDER:
        if status in unique:
            return status
    return "UNKNOWN"


def look_up_jobs(retriever: Any, record: Any) -> tuple[list[Any], list[str]]:
    """Provider jobs of a run's ``JobRecord`` and their statuses, asked by id.

    A job that cannot be reached is returned as ``None`` and keeps its last known status: a
    lost connection says nothing about the job. The reason is saved in
    ``record.metadata["error"]``. A failed job that the provider does not return (IonQ) is
    ``None`` with the status ``"ERROR"``, and the provider's reason is saved in
    ``record.metadata["failure"]``. The statuses of several jobs are saved in
    ``record.metadata["job_statuses"]``.
    """

    jobs: list[Any] = []
    statuses: list[str] = []
    messages: dict[str, list[str]] = {"error": [], "failure": []}
    for job_id, status in record.slots():
        job = None
        if job_id:
            try:
                found = retriever.retrieve_job(job_id)
                status, job = job_status_name(found), found
            except Exception as exc:  # noqa: BLE001 - ask for the remaining jobs too
                failed = _says_job_failed(exc)
                status = "ERROR" if failed else status
                messages["failure" if failed else "error"].append(
                    f"{job_id}: {type(exc).__name__}: {exc}"
                )
        jobs.append(job)
        statuses.append(status)
    if len(statuses) > 1 or "job_statuses" in record.metadata:
        record.metadata["job_statuses"] = statuses
    record.metadata.update({name: "; ".join(texts) for name, texts in messages.items() if texts})
    return jobs, statuses


class ExecutionJob:
    """Provider-neutral handle for one or more submitted provider jobs.

    Submission and result collection are separate, which matters for hardware
    queues.  Calling :meth:`result` waits for completion and converts provider
    output into the same :class:`CircuitExecution` used by Aer.

    Most providers submit one job per measured circuit (``raw_job``).  IonQ
    random-basis inputs may need several provider jobs; pass them as
    ``raw_jobs``.  ``loader`` receives ``raw_job`` (the single provider job,
    or the tuple of jobs when there are several).  ``job_id`` is the
    comma-joined list of provider identifiers; ``job_ids`` keeps them apart.
    """

    def __init__(
        self,
        *,
        provider: str,
        backend: str,
        loader: Callable[[Any], CircuitExecution],
        raw_job: Any = None,
        job_id: str | None = None,
        raw_jobs: Sequence[Any] | None = None,
        job_ids: Sequence[str] | None = None,
        metadata: Mapping[str, Any] | None = None,
    ) -> None:
        if raw_jobs is not None and raw_job is not None:
            raise ValueError("Pass either raw_job or raw_jobs, not both.")
        jobs = tuple(raw_jobs) if raw_jobs is not None else (raw_job,)
        if not jobs:
            raise ValueError("An ExecutionJob needs at least one provider job.")
        self.provider = provider
        self.backend_name = backend
        self.raw_jobs = jobs
        self.raw_job = jobs[0] if len(jobs) == 1 else jobs
        if job_ids is not None:
            identifiers = tuple(str(value) for value in job_ids)
        elif job_id is not None:
            identifiers = tuple(part for part in str(job_id).split(",") if part)
        else:
            identifiers = tuple(
                identifier
                for identifier in (raw_job_id(job) for job in jobs)
                if identifier is not None
            )
        self._job_ids = identifiers
        self.metadata = dict(metadata or {})
        self._loader = loader
        self._execution: CircuitExecution | None = None

    @property
    def job_ids(self) -> tuple[str, ...]:
        return self._job_ids

    @property
    def job_id(self) -> str | None:
        return ",".join(self._job_ids) if self._job_ids else None

    def statuses(self) -> tuple[str, ...]:
        """Status of every provider job, in submission order."""

        return tuple(job_status_name(job) for job in self.raw_jobs)

    def status(self) -> str:
        """Combined status: identical statuses pass through, failures dominate,
        unknown states beat partial progress, otherwise the least advanced state
        is reported."""

        return combine_job_statuses(self.statuses())

    def result(self) -> CircuitExecution:
        if self._execution is None:
            self._execution = self._loader(self.raw_job)
        return self._execution


class BackendExecutor(ABC):
    """Minimal interface implemented by all execution providers.

    Executors that support offline dry runs also implement
    ``compile(bundle, basis)``; it never submits anything.  The optional run
    lifecycle hooks (:meth:`run_options`, :meth:`run_settings`,
    :meth:`is_local_run`, :meth:`run_calibration`, :meth:`check_for_run`,
    :meth:`submit_for_run`, :meth:`fetch_job_record`, :meth:`from_manifest`) let
    :mod:`~gauge_simulation.runs` work with any provider without
    provider-specific branching.  An executor that can repeat a job with its
    original settings also implements ``with_run_settings(settings)``: it
    returns a copy for the same device, account and submission lock that uses
    all the saved :meth:`run_settings`, and raises ``ValueError`` for another
    device.  Without it, a saved run refuses an executor whose settings differ.
    The settings can include ``backend``, the name of the device that a job ran
    on: an executor that chooses devices itself then keeps to that one.
    """

    provider: str
    # Whether submit_for_run calls ``on_job`` right before each job is sent; an override must
    # then pass it on. Without it, a saved run records the attempt before it calls submit_for_run.
    # resume_for_run must call ``on_job`` in either case.
    reports_attempts: bool = False

    @abstractmethod
    def submit(self, bundle: CircuitBundle, basis: str = "ancilla") -> ExecutionJob:
        """Submit one measured circuit and return its job handle."""

    def run(self, bundle: CircuitBundle, basis: str = "ancilla") -> CircuitExecution:
        return self.submit(bundle, basis=basis).result()

    def on_device(self, name: str) -> BackendExecutor:
        """The executor for more jobs on the device ``name``, where it ran one.

        This is the executor itself, unless it chooses a device for each job (IBM with
        ``backend="auto"``): then it returns a copy that keeps to ``name``.
        """

        return self

    # --------------------------------------------------- run-lifecycle hooks
    def run_options(self) -> dict[str, Any]:
        """Provider-specific settings to record in a run manifest (never credentials)."""

        return {}

    def run_settings(self) -> dict[str, Any]:
        """Settings that decide what a job runs, under the names a run manifest stores.

        Saved with each job as ``metadata["run_settings"]``, so a retry in a later
        session can repeat it whatever the new executor's defaults.
        """

        names = ("shots", "seed", "optimization_level", "sampler_options")
        common = {name: getattr(self, name) for name in names if hasattr(self, name)}
        return {**common, **self.run_options()}

    def is_local_run(self, plans: Mapping[str, Any] | None = None) -> bool:
        """True when submitted jobs live only in this Python session."""

        return False

    def compile_for_run(
        self,
        bundle: CircuitBundle,
        bases: Sequence[str],
        plans: Mapping[str, Any] | None = None,
    ) -> dict[str, Any]:
        """Compile missing ``bases`` for a run; providers may pin one backend across bases."""

        compiled: dict[str, Any] = dict(plans or {})
        compile_plan = getattr(self, "compile", None)
        for basis in bases:
            if basis not in compiled and callable(compile_plan):
                compiled[basis] = compile_plan(bundle, basis)
        return compiled

    def run_calibration(self, plans: Mapping[str, Any]) -> dict[str, Any] | None:
        """Optional snapshot of the backend's calibration as it is now.

        It is saved in the manifest of a new run, and again with each job whose values
        differ. ``None`` for a job means that they are not known: the analysis does not use
        the earlier ones for it. ``plans`` are the compiled circuits by basis. It is empty
        without ``compile``, and for a job in a later session also without
        ``compile_for_saved_run``.
        """

        return None

    def check_for_run(
        self, bundle: CircuitBundle, basis: str, plan: Any = None, *, record: Any = None
    ) -> None:
        """Raise if this executor would refuse to submit one basis of a saved run.

        Called for every basis before the first job of any of them is sent, so it must not
        send anything itself.  ``record`` is the saved ``JobRecord`` when only some of its
        jobs are repeated.
        """

    def submit_for_run(
        self,
        bundle: CircuitBundle,
        basis: str,
        plan: Any = None,
        *,
        on_job: Callable[[ExecutionJob], None] | None = None,
    ) -> ExecutionJob:
        """Submit one basis of a saved run.

        Default: a saved single-circuit ``plan`` is submitted as compiled when
        the executor has ``submit_plan(bundle, plan)``; otherwise the basis is
        resubmitted via :meth:`submit`.  ``on_job`` is for executors with
        ``reports_attempts`` (IBM, IonQ): after their last check, they call it
        right before they send a job, with the jobs accepted so far and no id
        for this one.  Others ignore it; the run saves their job when it returns.
        """

        submit_plan = getattr(self, "submit_plan", None)
        if plan is not None and callable(submit_plan) and getattr(plan, "instances", None) is None:
            return submit_plan(bundle, plan)
        return self.submit(bundle, basis=basis)

    @classmethod
    def from_manifest(
        cls,
        manifest: Any,
        *,
        profile: str | None = None,
        instance: str | None = None,
    ) -> BackendExecutor:
        """Build an executor that can retrieve jobs recorded in ``manifest``."""

        raise ValueError(f"Results of provider {manifest.provider!r} cannot be retrieved by job id.")

    @classmethod
    def fetch_job_record_with(
        cls,
        retriever: Any,
        run: Any,
        record: Any,
        bundle: CircuitBundle,
    ) -> tuple[str, CircuitExecution | None, float | None]:
        """Fetch one :class:`JobRecord` using any object with ``retrieve_job(job_id)``.

        Returns ``(status, execution or None, usage seconds or None)``.  When the job is
        done but its results cannot be downloaded or read, the status is still ``"DONE"``
        and the message goes to ``record.metadata["error"]``.
        """

        raise ValueError(f"Provider {run.manifest.provider!r} has no job retrieval.")

    def fetch_job_record(
        self,
        run: Any,
        record: Any,
        bundle: CircuitBundle,
    ) -> tuple[str, CircuitExecution | None, float | None]:
        """Fetch one :class:`JobRecord` from this provider; return ``(status, execution, usage)``."""

        return self.fetch_job_record_with(self, run, record, bundle)


def check_basis(basis: str) -> str:
    """Normalise a measurement-basis name or raise an actionable error."""

    value = str(basis).lower()
    if value not in {"ancilla", "z", "x"}:
        raise ValueError(f"basis must be 'ancilla', 'z', or 'x'; received {basis!r}.")
    return value


#: Spawn key of the random stream of each measurement basis (see :func:`basis_seed`).
BASIS_SEED_STREAMS = MappingProxyType({"ancilla": 0, "z": 1, "x": 2})


def check_seed(seed: Any, name: str = "seed") -> int | None:
    """Return ``seed`` as a non-negative ``int`` (or ``None``), else raise ``ValueError``."""

    if seed is None:
        return None
    if isinstance(seed, bool) or not isinstance(seed, (int, np.integer)) or int(seed) < 0:
        raise ValueError(f"{name} must be a non-negative integer or None; received {seed!r}.")
    return int(seed)


def transpiler_seed(seed: int | None) -> int | None:
    """``seed`` for Qiskit's transpiler, which takes at most 64 bits."""

    return None if seed is None else int(seed) % 2**64


def basis_seed(seed: int | None, basis: str) -> int | None:
    """Simulator seed of one measurement basis, derived from an executor seed.

    For a circuit with mid-circuit measurements or resets, Aer seeds shot
    ``k`` with ``seed_simulator + k`` (Qiskit/qiskit-aer#1916, open upstream
    since 2023). Two jobs whose seeds differ by less than the shot count
    therefore reuse each other's random numbers, shifted by a few shots; one
    seed for every basis would correlate the ancilla, z and x jobs of a run.
    The executor seed is hashed with the basis instead:
    ``numpy.random.SeedSequence(seed, spawn_key=(BASIS_SEED_STREAMS[basis],))``
    gives a 62-bit integer ``s`` (so ``s + shots`` stays below ``2**63``, the
    largest seed Aer accepts). The shot blocks ``[s, s + shots)`` of two bases,
    or of two neighbouring executor seeds, overlap with probability about
    ``2 * shots / 2**62``. ``None`` stays ``None``: fresh entropy for every job.

    Within one ``run`` call Aer also seeds circuit ``i`` with
    ``seed_simulator + 2113 * i`` (Aer 0.17 and 0.18, seeded or not), whatever
    the shot count, so circuits of more than 2113 shots in one call share
    random numbers too; to batch copies of one circuit in one call, keep each
    at or below 2113 shots. The executors run one basis per call. The IBM
    local sampler of qiskit-ibm-runtime 0.52 (``SamplerV2`` built on the
    executor) runs each pub of a job in its own Aer call, all seeded ``s``, so
    the readout-calibration pubs draw from the experiment's random streams
    (``s``, or ``s + k`` for shot ``k``). They are different circuits and use
    the numbers for different operations: at 20000 shots no dependence of
    their per-shot outcomes on the experiment's was measurable (December
    2026). Two copies of one circuit in one job would return identical shots;
    the executors never put copies in one job.
    """

    seed = check_seed(seed)
    if seed is None:
        return None
    stream = BASIS_SEED_STREAMS[check_basis(basis)]
    state = np.random.SeedSequence(seed, spawn_key=(stream,)).generate_state(1, dtype=np.uint64)
    return int(state[0] >> np.uint64(2))


__all__ = [
    "BASIS_SEED_STREAMS",
    "BackendExecutor",
    "CompiledPlan",
    "ExecutionJob",
    "NON_GATE_OPERATIONS",
    "active_qubits",
    "backend_name",
    "basis_seed",
    "canonical_counts",
    "check_basis",
    "check_seed",
    "combine_job_statuses",
    "is_dynamic_circuit",
    "job_status_name",
    "look_up_jobs",
    "raw_job_id",
    "register_marginals",
    "two_qubit_gate_count",
    "two_qubit_gate_counts",
]
