"""IBM Quantum Runtime executor with safe account and submission defaults.

Safety model:

* ``submit=False`` is the default lock: :meth:`IBMRuntimeExecutor.submit`
  raises ``PermissionError`` until it is explicitly enabled.
* :meth:`IBMRuntimeExecutor.compile` is a dry run.  It never submits; for
  fake backends (``"fake_fez"``, ...) and ``BackendV2`` objects it does not
  contact any service either.
* No API token is ever accepted or stored; the Runtime service is created
  lazily from a locally saved profile only when a real device is named.

With ``submit=True`` and a fake backend, circuits run locally through the
Runtime ``SamplerV2`` local mode (noisy Aer simulation, never a real QPU).
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Iterable, Mapping, Sequence
from typing import Any
import math
import warnings

from qiskit import ClassicalRegister, QuantumCircuit, QuantumRegister
from scipy.sparse import SparseEfficiencyWarning

from ..circuits import CircuitBundle, add_final_measurements
from ..execution import CircuitExecution
from ..heavy_hex import MAX_COUPLER_ERROR, faulty_components
from ..mitigation import CALIBRATION_PREPARATIONS, measured_qubits
from .base import (
    BackendExecutor,
    CompiledPlan,
    ExecutionJob,
    active_qubits,
    backend_name,
    basis_seed,
    check_basis,
    is_dynamic_circuit,
    job_status_name,
    raw_job_id,
    two_qubit_gate_count,
    two_qubit_gate_counts,
)


#: Snake-case names resolved to ``qiskit_ibm_runtime.fake_provider`` classes
#: without any service.  Other ``fake_<name>`` strings are looked up as
#: ``Fake<Name>`` / ``Fake<Name>V2`` in the same module.
FAKE_BACKENDS: Mapping[str, str] = {
    "fake_fez": "FakeFez",
    "fake_torino": "FakeTorino",
    "fake_sherbrooke": "FakeSherbrooke",
    "fake_marrakesh": "FakeMarrakesh",
    "fake_kingston": "FakeKingston",
    "fake_brisbane": "FakeBrisbane",
}

_LOCK_MESSAGE = (
    "IBM hardware submission is locked. Set submit=True in Python "
    "or add --submit on the command line after reviewing the job "
    "(run compile() or --dry-run first)."
)


EMULATOR_PREFIX = "emulator:"
# Idle-time placement of ``"emulator:<device>:<scheduling>"`` names; the first is the default.
EMULATOR_SCHEDULING = ("alap", "asap")
#: Default wait (seconds) of :meth:`IBMRuntimeExecutor.server_dry_run` for its job.
SERVER_DRY_RUN_TIMEOUT = 600.0

#: Classical register of the readout-calibration circuits.
CALIBRATION_REGISTER = "readout_cal"


def parse_emulator_name(selection: str) -> tuple[str, str] | None:
    """``(device, scheduling)`` of an ``"emulator:<device>[:alap|:asap]"`` name.

    Returns ``None`` for any other selection. The device keeps its spelling
    (fake names are matched case-insensitively later); the scheduling is
    lower case and ``"alap"`` when omitted.
    """

    text = selection.strip()
    if not text.lower().startswith(EMULATOR_PREFIX):
        return None
    device_name, separator, qualifier = text[len(EMULATOR_PREFIX) :].partition(":")
    device_name = device_name.strip()
    if not device_name or device_name.lower() == "auto":
        raise ValueError(
            "Name the emulated device: 'emulator:fake_fez' (offline) or "
            "'emulator:ibm_fez' (calibration read with the saved profile)."
        )
    scheduling = qualifier.strip().lower() if separator else EMULATOR_SCHEDULING[0]
    if scheduling not in EMULATOR_SCHEDULING:
        raise ValueError(
            f"Unknown emulator scheduling {qualifier.strip()!r} in {text!r}: use "
            f"'emulator:{device_name}' or 'emulator:{device_name}:alap' (idle time as late "
            f"as possible, the default) or 'emulator:{device_name}:asap' (as soon as possible)."
        )
    return device_name, scheduling


def fake_backend(name: str):
    """Instantiate a ``qiskit_ibm_runtime`` fake backend from a snake-case name.

    Works offline: no account, service or network access is involved.
    """

    key = str(name).strip().lower()
    if not key.startswith("fake_"):
        raise ValueError(f"{name!r} is not a fake backend name (expected 'fake_<device>').")
    try:
        from qiskit_ibm_runtime import fake_provider
    except ImportError as exc:  # pragma: no cover - environment dependent
        raise ImportError("Install qiskit-ibm-runtime to use fake IBM backends.") from exc
    stem = "Fake" + "".join(part.capitalize() for part in key[len("fake_") :].split("_"))
    candidates = [FAKE_BACKENDS.get(key), stem, f"{stem}V2"]
    for class_name in candidates:
        if class_name and hasattr(fake_provider, class_name):
            return getattr(fake_provider, class_name)()
    raise ValueError(
        f"Unknown fake backend {name!r}. Known names: {sorted(FAKE_BACKENDS)} "
        "(other qiskit_ibm_runtime.fake_provider classes work as 'fake_<device>')."
    )


def _operation_names(backend: Any) -> set[str]:
    target = getattr(backend, "target", None)
    operations = set(getattr(target, "operation_names", ()) or ())
    if not operations:
        configuration = getattr(backend, "configuration", None)
        configuration = configuration() if callable(configuration) else configuration
        operations = set(getattr(configuration, "basis_gates", ()) or ())
    return operations


def supports_dynamic_circuits(backend: Any) -> bool:
    """Return whether a backend exposes mid-circuit measurement and reset.

    This is the capability our dynamic circuits need (measure-reset
    trajectories, heavy-hex ancilla reuse); they use no classical
    feed-forward.  IBM backends evolve, so capability is read from the
    selected backend's target rather than from a list of device names.
    """

    return {"measure", "reset"}.issubset(_operation_names(backend))


#: Backward-compatible name used by earlier releases.
supports_measure_reset = supports_dynamic_circuits


def coupling_edges(backend: Any) -> tuple[tuple[int, int], ...]:
    """Directed coupling edges ``(control, target)`` of a backend, sorted."""

    coupling_map = getattr(backend, "coupling_map", None)
    if coupling_map is not None and hasattr(coupling_map, "get_edges"):
        return tuple(sorted({(int(a), int(b)) for a, b in coupling_map.get_edges()}))
    target = getattr(backend, "target", None)
    edges: set[tuple[int, int]] = set()
    if target is not None:
        for name in target.operation_names:
            for qargs in target.qargs_for_operation_name(name) or ():
                if qargs is not None and len(qargs) == 2:
                    edges.add((int(qargs[0]), int(qargs[1])))
    return tuple(sorted(edges))


def check_native_layout(
    compiled: QuantumCircuit,
    initial_layout: Sequence[int] | None,
    coupling_edges: Iterable[Sequence[int]],
    *,
    swap_count: int | None = None,
) -> list[str]:
    """List native-layout problems of a transpiled (ISA) circuit.

    Checks, in order: SWAPs inserted by routing (``swap_count`` as measured
    during compilation; otherwise ``swap`` gates left in ``compiled``),
    two-qubit gates on physical pairs absent from ``coupling_edges``
    (treated as undirected), active physical qubits outside the image of
    ``initial_layout`` (logical qubit ``i`` -> physical ``initial_layout[i]``),
    and a final layout that differs from the initial one.  An empty list
    means the circuit runs exactly on the requested qubits without routing.
    """

    problems: list[str] = []
    swaps = int(swap_count) if swap_count is not None else int(compiled.count_ops().get("swap", 0))
    if swaps:
        problems.append(f"routing inserted {swaps} SWAP gate(s)")

    edges = {frozenset((int(a), int(b))) for a, b in coupling_edges if int(a) != int(b)}
    uncoupled: Counter[tuple[str, tuple[int, int]]] = Counter()
    for instruction in compiled.data:
        name = instruction.operation.name
        if name in {"barrier", "measure", "delay"} or len(instruction.qubits) != 2:
            continue
        pair = tuple(sorted(compiled.find_bit(qubit).index for qubit in instruction.qubits))
        if frozenset(pair) not in edges:
            uncoupled[(name, pair)] += 1
    if uncoupled:
        listed = ", ".join(
            f"{name} on {pair} x{count}" for (name, pair), count in sorted(uncoupled.items())[:5]
        )
        more = "" if len(uncoupled) <= 5 else f" (+{len(uncoupled) - 5} more pairs)"
        problems.append(f"two-qubit gates on uncoupled physical pairs: {listed}{more}")

    layout = getattr(compiled, "layout", None)
    expected: list[int] | None = None
    if initial_layout is not None:
        expected = [int(qubit) for qubit in initial_layout]
        outside = sorted(set(active_qubits(compiled)) - set(expected))
        if outside:
            problems.append(f"active physical qubits outside the layout image: {outside}")
    if layout is not None:
        applied = list(layout.initial_index_layout(filter_ancillas=True))
        if expected is None:
            expected = applied
        elif applied != expected:
            problems.append(
                f"transpiler used initial layout {applied} instead of the requested {expected}"
            )
        final = list(layout.final_index_layout(filter_ancillas=True))
        if final != expected:
            problems.append(f"final layout {final} differs from the initial layout {expected}")
    return problems


def check_faulty_components(compiled: QuantumCircuit, backend: Any) -> list[str]:
    """List uses of broken couplers and faulty qubits in a transpiled circuit.

    Broken couplers and faulty qubits are those of
    :func:`~gauge_simulation.ancilla_resolved.heavy_hex.faulty_components`
    without its readout threshold: couplers whose calibrated two-qubit error
    is at least ``MAX_COUPLER_ERROR`` (IBM reports a broken coupler with error
    1.0) or that the backend properties flag, and qubits the properties flag.
    A gate on a broken coupler wipes out its term, so a layout saved on an
    earlier calibration must be checked again before it runs.
    """

    flagged, broken = faulty_components(backend, max_readout_error=math.inf)
    problems: list[str] = []
    if broken:
        hits: Counter[tuple[str, tuple[int, int]]] = Counter()
        for instruction in compiled.data:
            if len(instruction.qubits) != 2 or instruction.operation.name == "barrier":
                continue
            p, q = sorted(compiled.find_bit(qubit).index for qubit in instruction.qubits)
            if (p, q) in broken:
                hits[(instruction.operation.name, (p, q))] += 1
        if hits:
            listed = ", ".join(
                f"{name} on {pair} x{count}" for (name, pair), count in sorted(hits.items())[:5]
            )
            more = "" if len(hits) <= 5 else f" (+{len(hits) - 5} more pairs)"
            problems.append(
                f"two-qubit gates on broken couplers (error >= {MAX_COUPLER_ERROR} or flagged "
                f"faulty): {listed}{more}"
            )
    if flagged:
        on_faulty = sorted(set(active_qubits(compiled)) & set(flagged))
        if on_faulty:
            problems.append(f"active qubits flagged faulty by the backend: {on_faulty}")
    return problems


def _counts(bit_array: Any) -> dict[str, int]:
    return {str(key): int(value) for key, value in bit_array.get_counts().items()}


def _joint_register_counts(
    data: Any, names: Sequence[str] = ("record", "system")
) -> dict[str, int]:
    """Combine registers shot by shot into canonical Qiskit keys.

    Marginal count dictionaries cannot recover correlations.  Energy
    estimation needs the system outcome paired with its record outcome, so we
    use the Runtime ``BitArray`` shot strings.  ``names`` are given in register
    creation order; keys list them in reverse order (``"system record"``).
    """

    shots = [list(getattr(data, name).get_bitstrings()) for name in names]
    lengths = {len(rows) for rows in shots}
    if len(lengths) != 1:
        raise RuntimeError("IBM result registers contain different shot counts.")
    return dict(Counter(" ".join(parts) for parts in zip(*reversed(shots))))


def execution_from_sampler_result(
    pub_result: Any,
    *,
    bundle: CircuitBundle,
    basis: str,
    measured: QuantumCircuit,
    compiled: QuantumCircuit | None,
    backend_name: str,
    job_id: str | None,
    metadata: Mapping[str, Any] | None = None,
    provider: str = "ibm",
) -> CircuitExecution:
    """Convert one SamplerV2 pub result into a :class:`CircuitExecution`.

    Works for results collected right after submission and for jobs
    retrieved later by id.  Every classical register of the circuit must be
    present in ``pub_result.data``; registers are joined shot by shot in the
    canonical key order (``"measurement"`` alone, or ``"system record"``),
    so counts are identical in format to Aer's.
    """

    basis = check_basis(basis)
    data = pub_result.data
    reference = compiled if compiled is not None else measured
    names = [register.name for register in reference.cregs]
    missing = [name for name in names if getattr(data, name, None) is None]
    if missing or not names:
        available = list(data.keys()) if hasattr(data, "keys") else []
        raise RuntimeError(
            f"Sampler result lacks classical register(s) {missing or names}; "
            f"available registers: {available}."
        )
    register_counts = {name: _counts(getattr(data, name)) for name in names}
    if len(names) == 1:
        counts = register_counts[names[0]]
    else:
        counts = _joint_register_counts(data, names)
    combined_metadata = dict(getattr(pub_result, "metadata", {}) or {})
    combined_metadata.update(dict(metadata or {}))
    return CircuitExecution(
        bundle=bundle,
        basis=basis,
        shots=int(sum(counts.values())),
        seed=None,
        measured_circuit=measured,
        transpiled_circuit=compiled,
        counts=counts,
        backend_name=backend_name,
        provider=provider,
        job_id=job_id,
        register_counts=register_counts,
        metadata=combined_metadata,
    )


def readout_calibration_circuits(num_qubits: int) -> tuple[QuantumCircuit, ...]:
    """Logical readout-calibration circuits: every qubit in |0>, then every qubit in |1>.

    One circuit per entry of ``mitigation.CALIBRATION_PREPARATIONS``; a
    barrier aligns the measurements, and classical bit ``k`` of register
    :data:`CALIBRATION_REGISTER` reads qubit ``k``. Transpile them with
    ``initial_layout`` set to the device qubits to calibrate.
    """

    if int(num_qubits) <= 0:
        raise ValueError("num_qubits must be positive.")
    circuits = []
    for prepared in CALIBRATION_PREPARATIONS:
        circuit = QuantumCircuit(
            QuantumRegister(num_qubits, "q"),
            ClassicalRegister(num_qubits, CALIBRATION_REGISTER),
            name=f"readout_calibration_{prepared}",
            metadata={"readout_calibration": prepared},
        )
        if prepared == "1":
            circuit.x(range(num_qubits))
        circuit.barrier()
        circuit.measure(range(num_qubits), range(num_qubits))
        circuits.append(circuit)
    return tuple(circuits)


def measured_device_qubits(circuit: QuantumCircuit) -> tuple[int, ...]:
    """Sorted qubits of a transpiled circuit that any top-level measurement reads."""

    return tuple(
        sorted(
            {
                circuit.find_bit(instruction.qubits[0]).index
                for instruction in circuit.data
                if instruction.operation.name == "measure"
            }
        )
    )


def readout_calibration_payload(results: Any, spec: Mapping[str, Any]) -> dict[str, Any]:
    """Counts of a job's readout-calibration pubs, as stored with the run's counts.

    ``spec`` is ``plan.metadata["readout_calibration"]`` (also kept in the job
    record): the calibrated ``qubits``, the ``preparations`` and the ``pubs``
    that hold them. Returns ``{"qubits", "preparations", "counts":
    {preparation: counts}}``; :meth:`mitigation.ReadoutCalibration.from_counts`
    turns it into errors.
    """

    register = str(spec.get("register", CALIBRATION_REGISTER))
    preparations = [str(value) for value in spec["preparations"]]
    pubs = [int(value) for value in spec["pubs"]]
    if len(preparations) != len(pubs):
        raise ValueError("readout_calibration needs one pub index per preparation.")
    if len(results) <= max(pubs):
        raise RuntimeError(
            f"The job returned {len(results)} pub result(s); its readout calibration "
            f"expects pubs {pubs}."
        )
    counts = {}
    for prepared, index in zip(preparations, pubs):
        bits = getattr(results[index].data, register, None)
        if bits is None:
            raise RuntimeError(f"Pub {index} has no classical register {register!r}.")
        counts[prepared] = _counts(bits)
    return {
        "qubits": [int(qubit) for qubit in spec["qubits"]],
        "preparations": preparations,
        "counts": counts,
    }


def usage_seconds(raw_job: Any) -> float | None:
    """Quantum (QPU-charged) seconds of a Runtime job, or ``None`` if unknown.

    qiskit-ibm-runtime 0.52 reports ``job.usage()`` as
    ``metrics()["usage"]["qpu_charge_time_seconds"]`` and returns ``0`` while
    the usage status is still ``"pending"``; older releases used
    ``quantum_seconds``/``seconds``.  Pending or unreadable usage gives
    ``None``; local (fake-backend) jobs report ``0.0``.
    """

    usage_block: Mapping[str, Any] | None = None
    metrics = getattr(raw_job, "metrics", None)
    if callable(metrics):
        try:
            report = metrics()
        except Exception:  # noqa: BLE001 - network or provider errors: usage unknown
            report = None
        if isinstance(report, Mapping) and isinstance(report.get("usage"), Mapping):
            usage_block = report["usage"]
    if usage_block is not None:
        if str(usage_block.get("status", "")).lower() == "pending":
            return None
        for key in ("qpu_charge_time_seconds", "quantum_seconds", "seconds"):
            value = usage_block.get(key)
            if isinstance(value, (int, float)) and not isinstance(value, bool):
                return float(value)
    usage = getattr(raw_job, "usage", None)
    if callable(usage):
        try:
            value = usage()
        except Exception:  # noqa: BLE001
            return None
        if isinstance(value, (int, float)) and not isinstance(value, bool):
            # Without a usage status, 0 is ambiguous (pending) unless metrics said otherwise.
            return float(value) if value > 0 else None
    return None


def _json_number(value: Any) -> float | None:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if number == number else None  # drop NaN


def calibration_snapshot(backend: Any, physical_qubits: Iterable[int]) -> dict[str, object]:
    """Calibration data for the physical qubits a circuit uses.

    Contains the backend name, qubit count and operation names, per-qubit
    readout error and duration, T1/T2 (seconds) when published, the error and
    duration of every two-qubit gate on coupling edges among those qubits,
    and the properties timestamp if the backend exposes one.  Values are
    read from the backend ``Target`` (works for fake backends offline).
    Where ``backend.properties()`` publishes them, each qubit row also has
    the asymmetric assignment errors ``prob_meas1_prep0`` = P(1|0) and
    ``prob_meas0_prep1`` = P(0|1), used by readout-error mitigation
    (:mod:`gauge_simulation.ancilla_resolved.mitigation`). A backend that
    simulates its own readout errors and exposes them as ``readout_errors``
    (``backends.emulator.DeviceLikeEmulator``) has those values stored
    instead, with ``readout_model = "emulated"``.
    """

    qubits = sorted({int(qubit) for qubit in physical_qubits})
    target = getattr(backend, "target", None)
    emulated = _emulated_readout(backend)
    device_properties = _device_properties(backend)
    snapshot: dict[str, object] = {
        "backend": backend_name(backend),
        "num_qubits": int(getattr(backend, "num_qubits", 0) or 0),
        "operation_names": sorted(_operation_names(backend)),
        "physical_qubits": qubits,
        "supports_dynamic_circuits": supports_dynamic_circuits(backend),
    }
    snapshot["qubits"] = [
        _calibration_qubit_row(qubit, target, device_properties, emulated) for qubit in qubits
    ]
    if emulated is not None:
        snapshot["readout_model"] = "emulated"
    snapshot["two_qubit_gates"] = _two_qubit_gate_rows(target, set(qubits))
    snapshot["properties_timestamp"] = _properties_timestamp(device_properties)
    return snapshot


def _emulated_readout(backend: Any) -> Any:
    """The backend's simulated readout errors (``DeviceLikeEmulator``), else None."""

    emulated = getattr(backend, "readout_errors", None)
    if hasattr(emulated, "p1_given_0") and hasattr(emulated, "p0_given_1"):
        return emulated
    return None


def _device_properties(backend: Any) -> Any:
    """``backend.properties()`` if the backend has it and it works, else None."""

    properties_method = getattr(backend, "properties", None)
    if not callable(properties_method):
        return None
    try:
        return properties_method()
    except Exception:  # noqa: BLE001 - optional, provider dependent
        return None


def _target_qubit_properties(target: Any, qubit: int) -> Any:
    if target is None:
        return None
    try:
        return target.qubit_properties[qubit] if target.qubit_properties else None
    except (IndexError, TypeError):
        return None


def _target_readout(target: Any, qubit: int) -> dict[str, object]:
    if target is None:
        return {}
    measure = target.get("measure") if "measure" in target.operation_names else None
    instruction = measure.get((qubit,)) if measure else None
    if instruction is None:
        return {}
    return {
        "readout_error": _json_number(instruction.error),
        "readout_duration_s": _json_number(instruction.duration),
    }


def _calibration_qubit_row(
    qubit: int, target: Any, device_properties: Any, emulated: Any
) -> dict[str, object]:
    """One qubit's row of :func:`calibration_snapshot`."""

    row: dict[str, object] = {"qubit": qubit, **_target_readout(target, qubit)}
    properties = _target_qubit_properties(target, qubit)
    if properties is not None:
        row["t1_s"] = _json_number(getattr(properties, "t1", None))
        row["t2_s"] = _json_number(getattr(properties, "t2", None))
        row["frequency_hz"] = _json_number(getattr(properties, "frequency", None))
    for name in ("prob_meas1_prep0", "prob_meas0_prep1"):
        value = _qubit_property(device_properties, qubit, name)
        if value is not None:
            row[name] = value
    if emulated is not None and qubit in emulated.p1_given_0:
        row["prob_meas1_prep0"] = float(emulated.p1_given_0[qubit])
        row["prob_meas0_prep1"] = float(emulated.p0_given_1[qubit])
    return row


def _two_qubit_gate_rows(target: Any, chosen: set[int]) -> list[dict[str, object]]:
    """Error and duration of every two-qubit gate whose qubits are all in ``chosen``."""

    rows: list[dict[str, object]] = []
    if target is None:
        return rows
    for name in sorted(target.operation_names):
        properties_map = target.get(name) or {}
        for qargs, instruction in sorted(
            ((qargs, value) for qargs, value in properties_map.items() if qargs),
            key=lambda item: item[0],
        ):
            if len(qargs) != 2 or not set(qargs) <= chosen:
                continue
            rows.append(
                {
                    "gate": name,
                    "qubits": [int(qargs[0]), int(qargs[1])],
                    "error": _json_number(getattr(instruction, "error", None)),
                    "duration_s": _json_number(getattr(instruction, "duration", None)),
                }
            )
    return rows


def _properties_timestamp(device_properties: Any) -> str | None:
    stamp = getattr(device_properties, "last_update_date", None)
    if stamp is None:
        return None
    return stamp.isoformat() if hasattr(stamp, "isoformat") else str(stamp)


def _qubit_property(properties: Any, qubit: int, name: str) -> float | None:
    """One published qubit property (``BackendProperties.qubit_property``), else ``None``."""

    getter = getattr(properties, "qubit_property", None)
    if not callable(getter):
        return None
    try:
        value = getter(qubit, name)
    except Exception:  # noqa: BLE001 - BackendPropertyError when not published
        return None
    if isinstance(value, tuple):
        value = value[0] if value else None
    return _json_number(value)


class IBMRuntimeExecutor(BackendExecutor):
    """Compile and (only when unlocked) submit circuits through IBM Runtime SamplerV2.

    ``submit=False`` is the default safety lock.  The service loads a locally
    saved account profile; this class never accepts or stores an API token.

    ``initial_layout`` maps logical circuit qubit ``i`` to physical qubit
    ``initial_layout[i]``; by default the bundle's ``physical_layout`` is used
    (heavy-hex bundles).  ``require_swap_free=None`` resolves to ``True`` for
    heavy-hex bundles: then any SWAP, uncoupled two-qubit gate, qubit outside
    the layout or moved final layout makes :meth:`compile`/:meth:`submit`
    raise ``ValueError`` (a layout built for one device is rejected on
    another).  ``sampler_options`` are passed to ``SamplerV2(mode=backend,
    options=...)``; ``seed_transpiler`` makes layout/routing reproducible so a
    dry run and the later submission compile identically.  A fixed
    ``sampler_options["simulator"]["seed_simulator"]`` (local fake-backend
    runs) is turned into one seed per basis with
    :func:`~gauge_simulation.ancilla_resolved.executors.base.basis_seed`, so
    the ancilla, z and x jobs do not share Aer's per-shot random numbers.

    ``readout_calibration=True`` adds two circuits to every job, after the
    measured circuit and with the same shots: every measured device qubit in
    |0>, then in |1> (:func:`readout_calibration_circuits`). Their counts are
    stored with the run's counts, and the run analysis mitigates readout
    errors with these same-job values (and their binomial uncertainty)
    instead of the published calibration, which drifts. It costs two more
    circuits' worth of shots per job (:attr:`CompiledPlan.metadata`
    ``["readout_calibration"]["qpu_time_estimate_seconds"]``).
    """

    provider = "ibm"

    def __init__(
        self,
        *,
        shots: int = 4096,
        backend: str | Any = "auto",
        profile: str | None = None,
        instance: str | None = None,
        optimization_level: int = 3,
        submit: bool = False,
        service: Any = None,
        initial_layout: Sequence[int] | None = None,
        sampler_options: Mapping[str, Any] | None = None,
        require_swap_free: bool | None = None,
        seed_transpiler: int | None = 2026,
        readout_calibration: bool = False,
    ) -> None:
        if isinstance(shots, bool) or int(shots) <= 0:
            raise ValueError("shots must be positive.")
        if optimization_level not in range(4):
            raise ValueError("optimization_level must be 0, 1, 2, or 3.")
        if require_swap_free not in (None, True, False):
            raise ValueError("require_swap_free must be True, False or None (auto).")
        if not isinstance(readout_calibration, bool):
            raise ValueError("readout_calibration must be true or false.")
        if sampler_options is not None and not isinstance(sampler_options, Mapping):
            raise ValueError(
                "sampler_options must be a mapping of SamplerV2 options, e.g. "
                "{'default_shots': 4096, 'twirling': {'enable_measure': True}}."
            )
        self.shots = int(shots)
        self.backend_selection = backend
        self.profile = profile
        self.instance = instance
        self.optimization_level = int(optimization_level)
        self.hardware_submission_enabled = bool(submit)
        self.initial_layout = _validated_layout(initial_layout)
        self.sampler_options = _plain_mapping(sampler_options) if sampler_options else None
        self.require_swap_free = require_swap_free
        self.seed_transpiler = seed_transpiler
        self.readout_calibration = readout_calibration
        self._service = service
        self._fake_backends: dict[str, Any] = {}

    # ------------------------------------------------------------------ setup
    def _runtime_classes(self):
        try:
            from qiskit.transpiler import generate_preset_pass_manager
            from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2
        except ImportError as exc:  # pragma: no cover - environment dependent
            raise ImportError("Install qiskit-ibm-runtime to use IBM Quantum backends.") from exc
        return QiskitRuntimeService, SamplerV2, generate_preset_pass_manager

    @property
    def service(self):
        """The Runtime service, created lazily from a saved profile.

        The saved account is looked up on disk first (no network), so a
        missing profile fails with instructions instead of a service error.
        """

        if self._service is None:
            service_class, _, _ = self._runtime_classes()
            _require_saved_account(service_class, self.profile)
            kwargs = {}
            if self.profile:
                kwargs["name"] = self.profile
            if self.instance:
                kwargs["instance"] = self.instance
            self._service = service_class(**kwargs)
        return self._service

    def swap_free_required(self, bundle: CircuitBundle) -> bool:
        if self.require_swap_free is not None:
            return bool(self.require_swap_free)
        return getattr(bundle, "kind", "generic") == "heavy_hex"

    def layout_for(self, bundle: CircuitBundle) -> tuple[int, ...] | None:
        if self.initial_layout is not None:
            return self.initial_layout
        return _validated_layout(getattr(bundle, "physical_layout", None))

    def resolve_backend(self):
        """Backend object of an explicit selection, without a circuit.

        Fake names (``"fake_fez"``) and backend objects resolve offline; a
        device name needs the saved profile (``QiskitRuntimeService(name=...)``),
        even for a dry run, because the target comes from IBM Quantum.
        ``"emulator:<device>"`` wraps the device in a local
        :class:`~gauge_simulation.ancilla_resolved.backends.DeviceLikeEmulator`
        (``"emulator:fake_fez"`` offline; ``"emulator:ibm_fez"`` reads the
        device's current target and calibration with the saved profile and
        never submits to it). A ``":asap"`` suffix (``"emulator:fake_fez:asap"``)
        schedules idle time as soon as possible instead of as late as possible
        (``":alap"``, the default), and names the backend
        ``"emulator_<device>_asap"``. ``"auto"`` needs a circuit: use
        :meth:`select_backend`.
        """

        selection = self.backend_selection
        if not isinstance(selection, str):
            return selection
        key = selection.strip().lower()
        emulated = parse_emulator_name(selection)
        if emulated is not None:
            device_name, scheduling = emulated
            key = f"{EMULATOR_PREFIX}{device_name.lower()}:{scheduling}"
            if key not in self._fake_backends:
                from ..backends.emulator import DeviceLikeEmulator

                if device_name.lower().startswith("fake_"):
                    device = fake_backend(device_name)
                else:
                    kwargs = {"instance": self.instance} if self.instance else {}
                    device = self.service.backend(device_name, **kwargs)
                self._fake_backends[key] = DeviceLikeEmulator(device, scheduling=scheduling)
            return self._fake_backends[key]
        if key.startswith("fake_"):
            if key not in self._fake_backends:
                self._fake_backends[key] = fake_backend(key)
            return self._fake_backends[key]
        if key == "auto":
            raise ValueError(
                "backend='auto' picks a device per circuit; name the device (e.g. 'ibm_fez') "
                "or a fake backend (e.g. 'fake_fez')."
            )
        kwargs = {"instance": self.instance} if self.instance else {}
        return self.service.backend(selection, **kwargs)

    def select_backend(self, bundle: CircuitBundle):
        """Resolve the backend; fake names and objects need no service."""

        selection = self.backend_selection
        dynamic = is_dynamic_circuit(bundle.circuit)
        if not isinstance(selection, str) or selection.strip().lower().startswith("fake_"):
            backend = self.resolve_backend()
        elif selection.lower() == "auto":
            backend = self.service.least_busy(
                min_num_qubits=bundle.circuit.num_qubits,
                operational=True,
                simulator=False,
                filters=supports_dynamic_circuits if dynamic else None,
            )
        else:
            backend = self.resolve_backend()

        num_qubits = int(getattr(backend, "num_qubits", 0) or 0)
        if num_qubits < bundle.circuit.num_qubits:
            raise ValueError(
                f"Backend {backend_name(backend)!r} has {num_qubits} qubits; "
                f"the circuit requires {bundle.circuit.num_qubits}."
            )
        status_method = getattr(backend, "status", None)
        status = status_method() if callable(status_method) else None
        if status is not None and not getattr(status, "operational", True):
            raise ValueError(f"Backend {backend_name(backend)!r} is not operational.")
        if dynamic and not supports_dynamic_circuits(backend):
            raise ValueError(
                f"Backend {backend_name(backend)!r} does not advertise the "
                "mid-circuit measure/reset support this dynamic circuit needs."
            )
        return backend

    def _sampler_options_for(self, basis: str | None) -> dict[str, Any] | None:
        """Plain copy of ``sampler_options``; with ``basis``, a per-basis simulator seed."""

        if not self.sampler_options:
            return None
        options = _plain_mapping(self.sampler_options)
        simulator = options.get("simulator")
        if basis is not None and isinstance(simulator, dict):
            seed = simulator.get("seed_simulator")
            if isinstance(seed, int) and not isinstance(seed, bool) and seed >= 0:
                simulator["seed_simulator"] = basis_seed(seed, basis)
        return options

    def _make_sampler(self, backend: Any, basis: str | None = None):
        _, sampler_class, _ = self._runtime_classes()
        options = self._sampler_options_for(basis)
        try:
            if options:
                return sampler_class(mode=backend, options=options)
            return sampler_class(mode=backend)
        except (TypeError, ValueError) as exc:
            raise ValueError(f"Invalid sampler_options {self.sampler_options!r}: {exc}") from exc

    # ---------------------------------------------------------------- compile
    def compile(self, bundle: CircuitBundle, basis: str = "ancilla") -> CompiledPlan:
        """Dry run: build, transpile and check the measured circuit; never submits."""

        basis = check_basis(basis)
        _, _, pass_manager_factory = self._runtime_classes()
        backend = self.select_backend(bundle)
        measured = add_final_measurements(bundle, basis=basis)
        dynamic = is_dynamic_circuit(measured)
        layout = self.layout_for(bundle)
        if layout is not None:
            if len(layout) != measured.num_qubits:
                raise ValueError(
                    f"initial_layout has {len(layout)} entries but the circuit has "
                    f"{measured.num_qubits} qubits (logical qubit i -> physical layout[i])."
                )
            num_qubits = int(getattr(backend, "num_qubits", 0) or 0)
            if max(layout) >= num_qubits:
                raise ValueError(
                    f"initial_layout uses physical qubit {max(layout)} but backend "
                    f"{backend_name(backend)!r} has {num_qubits} qubits."
                )
        pass_manager = pass_manager_factory(
            backend=backend,
            optimization_level=self.optimization_level,
            initial_layout=list(layout) if layout is not None else None,
            seed_transpiler=self.seed_transpiler,
        )
        swap_peak = {"count": 0}

        def track_swaps(pass_=None, dag=None, **_kwargs) -> None:
            if dag is not None:
                swap_peak["count"] = max(swap_peak["count"], dag.count_ops().get("swap", 0))

        with warnings.catch_warnings():
            # PauliEvolution synthesis uses scipy.sparse.expm; its format hints are noise.
            warnings.filterwarnings("ignore", category=SparseEfficiencyWarning)
            compiled = pass_manager.run(measured, callback=track_swaps)
        transpile_layout = getattr(compiled, "layout", None)
        initial = final = None
        if transpile_layout is not None:
            initial = tuple(
                int(q) for q in transpile_layout.initial_index_layout(filter_ancillas=True)
            )
            final = tuple(int(q) for q in transpile_layout.final_index_layout(filter_ancillas=True))
        problems = tuple(
            check_native_layout(
                compiled,
                layout,
                coupling_edges(backend),
                swap_count=swap_peak["count"],
            )
            + check_faulty_components(compiled, backend)
        )
        name = backend_name(backend)
        if self.swap_free_required(bundle) and problems:
            raise ValueError(
                f"Compilation for {name!r} is not SWAP-free on working couplers of the "
                "requested layout: "
                + "; ".join(problems)
                + ". Re-embed the patch for this backend (on its current calibration) "
                "or pass require_swap_free=False."
            )
        self._make_sampler(backend)  # validates sampler_options during the dry run
        calibration_circuits: tuple[QuantumCircuit, ...] = ()
        extra: dict[str, Any] = {}
        if self.readout_calibration:
            calibration_circuits, extra["readout_calibration"] = self._compile_readout_calibration(
                compiled, backend, pass_manager_factory
            )
        return CompiledPlan(
            provider=self.provider,
            backend_name=name,
            basis=basis,
            measured_circuit=measured,
            transpiled_circuit=compiled,
            optimization_level=self.optimization_level,
            num_qubits=int(measured.num_qubits),
            physical_qubits=active_qubits(compiled),
            depth=int(compiled.depth() or 0),
            two_qubit_gate_counts=two_qubit_gate_counts(compiled),
            two_qubit_gate_count=two_qubit_gate_count(compiled),
            swap_count=int(swap_peak["count"]),
            initial_layout=initial,
            final_layout=final,
            dynamic=dynamic,
            problems=problems,
            metadata={
                "requested_layout": None if layout is None else list(layout),
                "require_swap_free": self.swap_free_required(bundle),
                "seed_transpiler": self.seed_transpiler,
                "bundle_kind": getattr(bundle, "kind", "generic"),
                "layout_backend": getattr(bundle, "layout_backend", None),
                "local_backend": is_local_backend(backend),
                "qpu_time_estimate": qpu_time_estimate(compiled, backend, self.shots),
                **extra,
            },
            calibration_circuits=calibration_circuits,
            backend=backend,
        )

    def _compile_readout_calibration(
        self, compiled: QuantumCircuit, backend: Any, pass_manager_factory: Any
    ) -> tuple[tuple[QuantumCircuit, ...], dict[str, Any]]:
        """Transpile the calibration circuits onto the device qubits ``compiled`` measures."""

        qubits = measured_device_qubits(compiled)
        if not qubits:
            raise ValueError("The circuit measures no qubit, so there is no readout to calibrate.")
        pass_manager = pass_manager_factory(
            backend=backend,
            optimization_level=self.optimization_level,
            initial_layout=list(qubits),
            seed_transpiler=self.seed_transpiler,
        )
        circuits = tuple(
            pass_manager.run(circuit) for circuit in readout_calibration_circuits(len(qubits))
        )
        for prepared, circuit in zip(CALIBRATION_PREPARATIONS, circuits):
            if measured_qubits(circuit) != qubits:
                raise RuntimeError(
                    f"The all-|{prepared}> calibration circuit reads device qubits "
                    f"{list(measured_qubits(circuit))}, not {list(qubits)}."
                )
        estimates = [qpu_time_estimate(circuit, backend, self.shots) for circuit in circuits]
        seconds = (
            None
            if any(estimate is None for estimate in estimates)
            else round(sum(float(estimate["seconds"]) for estimate in estimates), 3)
        )
        return circuits, {
            "qubits": list(qubits),
            "preparations": list(CALIBRATION_PREPARATIONS),
            "pubs": list(range(1, len(circuits) + 1)),
            "register": CALIBRATION_REGISTER,
            "shots_per_circuit": self.shots,
            "qpu_time_estimate_seconds": seconds,
        }

    # ----------------------------------------------------------------- submit
    def submit(self, bundle: CircuitBundle, basis: str = "ancilla") -> ExecutionJob:
        if not self.hardware_submission_enabled:
            raise PermissionError(_LOCK_MESSAGE)
        return self.submit_plan(bundle, self.compile(bundle, basis=basis))

    def submit_plan(self, bundle: CircuitBundle, plan: CompiledPlan) -> ExecutionJob:
        """Submit exactly the transpiled circuit of a previous :meth:`compile`."""

        if not self.hardware_submission_enabled:
            raise PermissionError(_LOCK_MESSAGE)
        if self.swap_free_required(bundle) and plan.problems:
            raise ValueError(
                "Refusing to submit a plan with layout problems: " + "; ".join(plan.problems)
            )
        backend = plan.backend if plan.backend is not None else self.select_backend(bundle)
        sampler = self._make_sampler(backend, basis=plan.basis)
        seed_simulator = ((self._sampler_options_for(plan.basis) or {}).get("simulator") or {}).get(
            "seed_simulator"
        )
        calibration = (
            plan.metadata.get("readout_calibration") if plan.calibration_circuits else None
        )
        raw_job = sampler.run(
            [plan.transpiled_circuit, *plan.calibration_circuits], shots=self.shots
        )
        name = backend_name(backend)
        identifier = raw_job_id(raw_job)

        def load(job) -> CircuitExecution:
            results = job.result()
            metadata: dict[str, Any] = {
                "usage_seconds": usage_seconds(job),
                "seed_simulator": seed_simulator,
            }
            if calibration is not None:
                metadata["readout_calibration"] = readout_calibration_payload(results, calibration)
            return execution_from_sampler_result(
                results[0],
                bundle=bundle,
                basis=plan.basis,
                measured=plan.measured_circuit,
                compiled=plan.transpiled_circuit,
                backend_name=name,
                job_id=identifier,
                metadata=metadata,
                provider=self.provider,
            )

        job_metadata: dict[str, Any] = {"basis": plan.basis, "shots": self.shots}
        if calibration is not None:
            job_metadata["readout_calibration"] = {
                key: calibration[key] for key in ("qubits", "preparations", "pubs", "register")
            }
        return ExecutionJob(
            provider=self.provider,
            backend=name,
            raw_job=raw_job,
            loader=load,
            job_id=identifier,
            metadata=job_metadata,
        )

    # --------------------------------------------------------- server dry run
    def server_dry_run(
        self,
        bundle: CircuitBundle,
        plan: CompiledPlan,
        *,
        timeout: float | None = SERVER_DRY_RUN_TIMEOUT,
    ) -> dict[str, Any]:
        """Check a compiled plan on IBM's servers without QPU time (Runtime ``dry_run``).

        Sends exactly the pubs of :meth:`submit_plan` (the experiment circuit,
        then any readout-calibration circuits) with ``SamplerV2.run(...,
        dry_run=True)`` (qiskit-ibm-runtime 0.52 or later). IBM runs them on
        the device's ``mock_`` counterpart: the job is validated server-side
        and its QPU time is estimated, and the results are random mock data.
        They are decoded once, to check that this package reads the server's
        result format, and never stored. The job lives on IBM Quantum (no QPU
        time), so a device backend and the saved profile are needed; local and
        fake backends are refused, because Runtime ignores the flag there.
        IBM notes that access to the dry run may be restricted, so errors are
        reported, not raised. ``timeout`` bounds the wait for the job in
        seconds (``None``: no limit; ``0``: return after submitting).

        Returns ``basis``, ``backend``, ``pubs``, ``shots``, ``job_id``,
        ``status``, ``quantum_seconds_estimate`` (IBM's),
        ``local_estimate_seconds`` (this package's rough estimate of the same
        pubs), ``decoded``, ``note`` and, when something failed, ``error``.
        """

        if timeout is not None and not float(timeout) >= 0:
            raise ValueError("timeout must be None or a non-negative number of seconds.")
        if self.swap_free_required(bundle) and plan.problems:
            raise ValueError(
                "Refusing a dry run of a plan with layout problems: " + "; ".join(plan.problems)
            )
        backend = plan.backend if plan.backend is not None else self.select_backend(bundle)
        name = backend_name(backend)
        if is_local_backend(backend):
            raise ValueError(
                f"Server dry runs need an IBM device backend; {name!r} runs locally, where "
                "Runtime ignores dry_run. Name the device (e.g. 'ibm_fez') with a saved profile."
            )
        calibration = (
            plan.metadata.get("readout_calibration") if plan.calibration_circuits else None
        )
        pubs = [plan.transpiled_circuit, *plan.calibration_circuits]
        local = plan_qpu_seconds(plan.metadata)
        report: dict[str, Any] = {
            "basis": plan.basis,
            "backend": name,
            "pubs": len(pubs),
            "shots": self.shots,
            "job_id": None,
            "status": None,
            "quantum_seconds_estimate": None,
            "local_estimate_seconds": None if local is None else round(local, 3),
            "decoded": False,
            "note": "dry run on the device's mock counterpart: no QPU time, random mock data",
        }
        sampler = self._make_sampler(backend, basis=plan.basis)
        try:
            job = sampler.run(pubs, shots=self.shots, dry_run=True)
        except Exception as exc:  # noqa: BLE001 - access limits and validation errors are results
            report["error"] = f"{type(exc).__name__}: {exc}"
            if isinstance(exc, TypeError) and "dry_run" in str(exc):
                report["error"] += " (SamplerV2 dry runs need qiskit-ibm-runtime 0.52 or later)"
            return report
        report["job_id"] = raw_job_id(job)
        if timeout is None or timeout > 0:
            try:
                results = job.result(timeout=timeout)
                execution = execution_from_sampler_result(
                    results[0],
                    bundle=bundle,
                    basis=plan.basis,
                    measured=plan.measured_circuit,
                    compiled=plan.transpiled_circuit,
                    backend_name=name,
                    job_id=report["job_id"],
                )
                if calibration is not None:
                    readout_calibration_payload(results, calibration)
                report["decoded"] = execution.shots == self.shots
                if not report["decoded"]:
                    report["error"] = (
                        f"The result decoded to {execution.shots} shots; {self.shots} were sent."
                    )
            except Exception as exc:  # noqa: BLE001 - reported with the job id for a later look
                report["error"] = f"{type(exc).__name__}: {exc}"
        try:
            report["status"] = job_status_name(job)
        except Exception:  # noqa: BLE001 - status needs the network
            report["status"] = None
        try:
            estimate = job.usage_estimation
        except Exception:  # noqa: BLE001 - the estimate may not exist yet
            estimate = None
        if isinstance(estimate, Mapping):
            report["quantum_seconds_estimate"] = _json_number(estimate.get("quantum_seconds"))
        return report

    # -------------------------------------------------------------- retrieval
    def retrieve_job(self, job_id: str):
        """Fetch a previously submitted Runtime job by id (``service.job``)."""

        return self.service.job(str(job_id))

    def job_status(self, job_id: str) -> str:
        return job_status_name(self.retrieve_job(job_id))

    # --------------------------------------------------- run-lifecycle hooks
    def run_options(self) -> dict[str, Any]:
        return {
            "initial_layout": self.initial_layout,
            "require_swap_free": self.require_swap_free,
            "seed_transpiler": self.seed_transpiler,
            "readout_calibration": self.readout_calibration,
        }

    def is_local_run(self, plans: Mapping[str, Any] | None = None) -> bool:
        return any(
            bool(getattr(plan, "metadata", {}).get("local_backend"))
            for plan in (plans or {}).values()
        )

    def run_calibration(self, plans: Mapping[str, Any]) -> dict[str, Any] | None:
        backend = next(
            (plan.backend for plan in plans.values() if getattr(plan, "backend", None) is not None),
            None,
        )
        if backend is None:
            return None
        qubits = sorted(
            {int(qubit) for plan in plans.values() for qubit in getattr(plan, "physical_qubits", ())}
        )
        try:
            return calibration_snapshot(backend, qubits)
        except Exception as exc:  # noqa: BLE001 - calibration is informative, never fatal
            return {"error": f"{type(exc).__name__}: {exc}"}

    def submit_for_run(
        self, bundle: CircuitBundle, basis: str, plan: Any = None
    ) -> ExecutionJob:
        if plan is not None:
            return self.submit_plan(bundle, plan)
        return self.submit(bundle, basis=basis)

    @classmethod
    def from_manifest(
        cls,
        manifest: Any,
        *,
        profile: str | None = None,
        instance: str | None = None,
    ) -> IBMRuntimeExecutor:
        return cls(
            backend=manifest.backend,
            shots=manifest.shots,
            profile=profile or manifest.account.get("profile"),
            instance=instance or manifest.account.get("instance"),
        )

    @classmethod
    def fetch_job_record_with(
        cls,
        retriever: Any,
        run: Any,
        record: Any,
        bundle: CircuitBundle,
    ) -> tuple[str, CircuitExecution | None, float | None]:
        if len(record.job_ids) != 1:
            raise ValueError(
                f"IBM basis {record.basis!r} should have one job id, found {record.job_ids}."
            )
        raw = retriever.retrieve_job(record.job_ids[0])
        status = job_status_name(raw)
        if status != "DONE":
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


def _require_saved_account(service_class: Any, profile: str | None) -> None:
    """Raise ``ValueError`` unless a saved IBM account (or ``profile``) exists on disk."""

    saved_accounts = getattr(service_class, "saved_accounts", None)
    if not callable(saved_accounts):
        return
    try:
        accounts = saved_accounts(name=profile) if profile else saved_accounts()
    except Exception:  # noqa: BLE001 - AccountNotFoundError and friends mean "missing"
        accounts = {}
    if not accounts:
        which = f"profile {profile!r}" if profile else "default IBM account"
        raise ValueError(
            f"No saved {which} found. IBM devices need a saved profile even for a dry run "
            "(the device target comes from IBM Quantum). Save it once, outside this repository: "
            "`gauge-ite configure ibm --profile NAME` or "
            "QiskitRuntimeService.save_account(token=..., name=NAME); then pass --profile NAME."
        )


def qpu_time_estimate(
    compiled: QuantumCircuit, backend: Any, shots: int
) -> dict[str, object] | None:
    """Rough QPU time: ``shots * (circuit duration + default rep delay)``.

    The duration comes from ``QuantumCircuit.estimate_duration(target)`` and
    the repetition delay from the backend's ``default_rep_delay``.  Queueing,
    compilation and per-job overheads are not included.  Returns ``None``
    when either number is unavailable (old Qiskit, missing durations,
    control flow).
    """

    target = getattr(backend, "target", None)
    estimate = getattr(compiled, "estimate_duration", None)
    rep_delay = getattr(backend, "default_rep_delay", None)
    if rep_delay is None:
        configuration = getattr(backend, "configuration", None)
        try:
            configuration = configuration() if callable(configuration) else configuration
        except Exception:  # noqa: BLE001 - optional information
            configuration = None
        rep_delay = getattr(configuration, "default_rep_delay", None)
    if target is None or not callable(estimate) or rep_delay is None:
        return None
    try:
        duration = float(estimate(target, unit="s"))
        rep_delay = float(rep_delay)
    except Exception:  # noqa: BLE001 - durations are optional target data
        return None
    if not (math.isfinite(duration) and math.isfinite(rep_delay)):
        return None
    return {
        "seconds": round(int(shots) * (duration + rep_delay), 3),
        "circuit_duration_s": duration,
        "rep_delay_s": rep_delay,
        "shots": int(shots),
        "note": "rough: shots x (circuit duration + default rep delay); excludes queue "
        "time and per-job overhead (a few seconds per job)",
    }


def plan_qpu_seconds(metadata: Mapping[str, Any]) -> float | None:
    """Rough QPU seconds of one compiled IBM job, from a plan's ``metadata``.

    The experiment circuit's :func:`qpu_time_estimate` plus, when the plan
    carries same-job readout calibration, the estimate of its calibration
    pubs. ``None`` when either is unknown. Accepts ``CompiledPlan.metadata``
    and the ``metadata`` of a saved ``compile_stats`` entry alike.
    """

    estimate = metadata.get("qpu_time_estimate")
    seconds = _json_number(estimate.get("seconds")) if isinstance(estimate, Mapping) else None
    calibration = metadata.get("readout_calibration")
    if seconds is None or not calibration:
        return seconds
    if not isinstance(calibration, Mapping):
        return None
    extra = _json_number(calibration.get("qpu_time_estimate_seconds"))
    return None if extra is None else seconds + extra


def is_local_backend(backend: Any) -> bool:
    """True for fake/simulator backends that never reach a real QPU."""

    module = type(backend).__module__
    if "fake_provider" in module or module.startswith("qiskit_aer"):
        return True
    return not module.startswith("qiskit_ibm_runtime")


def _validated_layout(layout: Sequence[int] | None) -> tuple[int, ...] | None:
    if layout is None:
        return None
    if isinstance(layout, (str, bytes)) or not isinstance(layout, Iterable):
        raise ValueError("initial_layout must be a sequence of physical qubit indices.")
    values = []
    for qubit in layout:
        if isinstance(qubit, bool) or int(qubit) != qubit or int(qubit) < 0:
            raise ValueError(
                f"initial_layout entries must be non-negative integers; got {qubit!r}."
            )
        values.append(int(qubit))
    if len(set(values)) != len(values):
        raise ValueError(f"initial_layout must not repeat physical qubits: {values}.")
    if not values:
        raise ValueError("initial_layout must not be empty.")
    return tuple(values)


def _plain_mapping(value: Any) -> Any:
    """Deep-copy mappings into plain dicts (read-only proxies are not accepted by pydantic)."""

    if isinstance(value, Mapping):
        return {str(key): _plain_mapping(item) for key, item in value.items()}
    if isinstance(value, list):
        return [_plain_mapping(item) for item in value]
    return value


__all__ = [
    "CALIBRATION_REGISTER",
    "EMULATOR_PREFIX",
    "EMULATOR_SCHEDULING",
    "FAKE_BACKENDS",
    "SERVER_DRY_RUN_TIMEOUT",
    "IBMRuntimeExecutor",
    "calibration_snapshot",
    "check_faulty_components",
    "check_native_layout",
    "coupling_edges",
    "execution_from_sampler_result",
    "fake_backend",
    "is_local_backend",
    "measured_device_qubits",
    "parse_emulator_name",
    "plan_qpu_seconds",
    "qpu_time_estimate",
    "readout_calibration_circuits",
    "readout_calibration_payload",
    "supports_dynamic_circuits",
    "supports_measure_reset",
    "two_qubit_gate_count",
    "two_qubit_gate_counts",
    "usage_seconds",
]
