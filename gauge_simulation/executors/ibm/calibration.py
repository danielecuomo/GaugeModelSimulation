"""IBM SamplerV2 result decoding, same-job readout calibration and calibration snapshots."""

from __future__ import annotations

from collections import Counter
from collections.abc import Iterable, Mapping, Sequence
from typing import Any

from qiskit import ClassicalRegister, QuantumCircuit, QuantumRegister

from ...circuits import CircuitBundle
from ...execution import CircuitExecution
from ...mitigation import CALIBRATION_PREPARATIONS
from ..base import backend_name, check_basis
from .backends import _json_number, _operation_names, supports_dynamic_circuits

#: Classical register of the readout-calibration circuits.
CALIBRATION_REGISTER = "readout_cal"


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
    (:mod:`gauge_simulation.mitigation`). A backend that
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
    if emulated is None:
        pair = [
            _qubit_property(device_properties, qubit, name)
            for name in ("prob_meas1_prep0", "prob_meas0_prep1")
        ]
    else:  # what is simulated, not what the device publishes
        pair = [errors.get(qubit) for errors in (emulated.p1_given_0, emulated.p0_given_1)]
        row["readout_error"] = None if None in pair else sum(pair) / 2
    for name, value in zip(("prob_meas1_prep0", "prob_meas0_prep1"), pair):
        if value is not None:
            row[name] = float(value)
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
