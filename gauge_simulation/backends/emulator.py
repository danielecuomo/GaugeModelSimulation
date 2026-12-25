"""Local emulation of an IBM device with the noise that ``NoiseModel.from_backend`` leaves out.

Aer's ``NoiseModel.from_backend`` (also what a fake backend's own ``run`` uses)
puts depolarising and thermal-relaxation errors on the operands of each gate
and measurement, and a readout error that is symmetric in the outcome. A real
device also has

* asymmetric readout: on Fez qubit 21 the published calibration has
  P(0|1) = 1.3 % and P(1|0) = 0.05 %, the noise model 0.68 % both ways;
* relaxation of idle qubits: a qubit waiting for a slower gate or a
  mid-circuit measurement on another qubit decays with its T1 and T2.

Both break gauge covariance (``docs/physics.md``, section 5), so a rehearsal
of input dependence and of readout-error mitigation needs them.
:class:`DeviceLikeEmulator` is an ``AerSimulator`` with the device's
``Target`` and a noise model that adds them. Circuits transpiled for the
device run unchanged, and it can be passed wherever a fake backend can,
including ``IBMRuntimeExecutor(backend=emulator, submit=True)``: Runtime's
local mode runs an ``AerSimulator`` it is given as is (any other backend it
replaces by ``AerSimulator.from_backend``, which would drop this noise).

Not modelled: crosstalk, leakage, readout errors that depend on other qubits,
measurement-induced dephasing beyond T2, feed-forward latency, calibration
drift.
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from typing import Any, Literal

from qiskit import QuantumCircuit
from qiskit.circuit import ControlFlowOp, Delay
from qiskit.transpiler import PassManager, TranspilerError
from qiskit.transpiler.passes import ALAPScheduleAnalysis, ASAPScheduleAnalysis, PadDelay
from qiskit_aer import AerSimulator
from qiskit_aer.backends.backendconfiguration import AerBackendConfiguration
from qiskit_aer.backends.backendproperties import target_to_backend_properties
from qiskit_aer.noise import NoiseModel, ReadoutError, RelaxationNoisePass

from ..mitigation import ReadoutErrors
from .aer import MPS_CHOP_THRESHOLD

ReadoutChoice = Literal["asymmetric", "symmetric", "none"]
_READOUT_CHOICES = ("asymmetric", "symmetric", "none")
SchedulingChoice = Literal["alap", "asap"]
_SCHEDULING_CHOICES = ("alap", "asap")
_UNTIMED = frozenset({"barrier", "delay"})
_NOT_GATES = frozenset(
    {"barrier", "delay", "measure", "reset", "if_else", "for_loop", "while_loop", "switch_case", "box"}
)


class DeviceLikeEmulator(AerSimulator):
    """Aer emulation of ``device``: its gate errors, asymmetric readout and idle relaxation.

    Parameters
    ----------
    device:
        A ``BackendV2`` with a calibrated ``Target`` (a fake backend such as
        ``FakeFez()``, or a device object fetched with a saved profile;
        nothing is ever submitted to it).
    readout:
        ``"asymmetric"`` (default): P(1|0) and P(0|1) per qubit from the
        device properties ``prob_meas1_prep0``/``prob_meas0_prep1``, falling
        back to the symmetric ``Target`` measure error where they are not
        published (:meth:`ReadoutErrors.from_backend`). ``"symmetric"``: the
        ``Target`` measure error both ways, as in Aer's own model. ``"none"``:
        perfect readout. A :class:`ReadoutErrors` is used as given; qubits it
        does not list read out perfectly. With the device's errors, a circuit
        that uses a qubit without a usable one (none published, or 50 % or
        more) raises ``ValueError``.
    idle_noise:
        Schedule every circuit with the device durations (see ``scheduling``;
        ``PadDelay`` fills the gaps), keep the delays on qubits the circuit
        uses, and give each delay the thermal-relaxation channel of its qubit
        (``RelaxationNoisePass``; T2 is capped at 2 T1). Circuits with control
        flow cannot be scheduled this way and raise ``ValueError``.
    scheduling:
        Where the schedule puts idle time. ``"alap"`` (default): every
        operation as late as possible, so a qubit waits before its first
        operation (in ``|0>``) rather than after its last. ``"asap"``: every
        operation as soon as possible, so single-qubit preparations and basis
        changes run early and their states wait for the next two-qubit gate.
        How a device places idle time is not published; running both
        brackets it.
    gate_noise:
        Include Aer's ``NoiseModel.from_backend`` gate and measurement errors
        (depolarising + relaxation during each operation). ``False`` isolates
        readout and idle noise, e.g. for checks.
    method:
        Aer simulation method; matrix product state by default, with
        ``chop_threshold=1e-30`` (``backends.aer.MPS_CHOP_THRESHOLD``).
    name:
        Backend name; default ``"emulator_<device name>"``, with ``"_asap"``
        appended under ASAP scheduling so runs of the two brackets differ, and
        ``"_custom"`` with other noise than the default: the name alone would
        build another emulator.

    Notes
    -----
    ``properties()`` returns the device's, and :attr:`readout_errors` is what
    the emulator applies, for every qubit that a circuit can use.
    ``executors.ibm.calibration_snapshot`` stores the
    latter as ``prob_meas1_prep0``/``prob_meas0_prep1`` with
    ``readout_model="emulated"``, so readout-error mitigation of a run on the
    emulator uses exactly the applied values.
    """

    def __init__(
        self,
        device: Any,
        *,
        readout: ReadoutChoice | ReadoutErrors = "asymmetric",
        idle_noise: bool = True,
        scheduling: SchedulingChoice = "alap",
        gate_noise: bool = True,
        method: str = "matrix_product_state",
        name: str | None = None,
    ) -> None:
        target = getattr(device, "target", None)
        if target is None:
            raise ValueError("device must be a BackendV2 with a Target (e.g. FakeFez()).")
        if scheduling not in _SCHEDULING_CHOICES:
            raise ValueError(
                f"scheduling must be one of {_SCHEDULING_CHOICES}; received {scheduling!r}."
            )
        device_name = getattr(device, "name", "device")
        device_name = str(device_name() if callable(device_name) else device_name)
        suffix = "" if scheduling == "alap" else f"_{scheduling}"
        if readout != "asymmetric" or not (idle_noise and gate_noise):
            suffix += "_custom"
        backend_name = name or f"emulator_{device_name}{suffix}"
        readout_errors = _readout_errors(device, readout)
        noise_model = _noise_model(device, readout_errors, gate_noise=bool(gate_noise))
        coupling_map = getattr(device, "coupling_map", None)
        configuration = AerBackendConfiguration(
            backend_name=backend_name,
            backend_version="1",
            n_qubits=int(target.num_qubits),
            basis_gates=list(target.operation_names),
            gates=[],
            max_shots=int(1e6),
            coupling_map=None if coupling_map is None else list(coupling_map.get_edges()),
            max_experiments=getattr(device, "max_circuits", None),
            description=(
                f"Aer emulation of {device_name}: gate errors, "
                f"{'asymmetric ' if _asymmetric(readout_errors) else ''}readout"
                f"{f', idle relaxation ({scheduling.upper()})' if idle_noise else ''}"
            ),
        )
        options: dict[str, Any] = {"method": str(method), "noise_model": noise_model}
        if method == "matrix_product_state":
            options["chop_threshold"] = MPS_CHOP_THRESHOLD
        super().__init__(
            configuration=configuration,
            properties=_device_properties(device),
            target=target,
            **options,
        )
        # Aer appends the method to names without "from"; keep the chosen name.
        self._configuration.backend_name = backend_name
        self.name = backend_name
        self.device_name = device_name
        self.readout_errors = readout_errors
        self.idle_noise = bool(idle_noise)
        self.scheduling: SchedulingChoice = scheduling
        self.gate_noise = bool(gate_noise)
        t1s, t2s = _coherence_times(target, range(target.num_qubits))
        self._t1s, self._t2s = t1s, t2s

    # ---------------------------------------------------------------- noise
    def schedule(self, circuit: QuantumCircuit) -> QuantumCircuit:
        """Schedule (ALAP or ASAP) with the device durations; idle gaps of used qubits become delays.

        Qubits the circuit never acts on get no delays: relaxation of a qubit
        left in ``|0>`` is the identity, and dropping them keeps the
        simulation narrow.
        """

        if any(isinstance(item.operation, ControlFlowOp) for item in circuit.data):
            raise ValueError(
                "Idle noise needs a scheduled circuit, and circuits with control flow "
                "cannot be scheduled here; use DeviceLikeEmulator(..., idle_noise=False)."
            )
        used = _used_qubits(circuit)
        analysis = ALAPScheduleAnalysis if self.scheduling == "alap" else ASAPScheduleAnalysis
        scheduler = PassManager([analysis(target=self.target), PadDelay(target=self.target)])
        try:
            scheduled = scheduler.run(circuit)
        except TranspilerError as exc:
            raise ValueError(
                f"Cannot schedule circuit {circuit.name!r} with the durations of the emulated "
                f"device ({exc}). Transpile it for the device first."
            ) from exc
        trimmed = scheduled.copy_empty_like()
        for item in scheduled.data:
            if isinstance(item.operation, Delay) and not all(
                scheduled.find_bit(qubit).index in used for qubit in item.qubits
            ):
                continue
            trimmed.append(item.operation, item.qubits, item.clbits, copy=False)
        return trimmed

    def prepare(self, circuit: QuantumCircuit) -> QuantumCircuit:
        """The circuit as simulated: scheduled, with relaxation on every delay (if ``idle_noise``)."""

        _check_on_target(circuit, self.target)
        unusable = sorted(_used_qubits(circuit) - set(self.readout_errors.qubits))
        if unusable:
            raise ValueError(
                f"Circuit {circuit.name!r} uses qubits {unusable}, for which {self.device_name} "
                "publishes no readout error below 50 %. Use other qubits, or choose the readout "
                "errors yourself: DeviceLikeEmulator(device, readout=ReadoutErrors(...))."
            )
        if not self.idle_noise:
            return circuit
        if self.target.dt is None:
            raise ValueError("Idle noise needs the device time step dt; this Target has none.")
        # Separate pass manager: the scheduler's start times do not cover inserted errors.
        relaxation = PassManager(
            [RelaxationNoisePass(t1s=self._t1s, t2s=self._t2s, dt=self.target.dt, op_types=[Delay])]
        )
        return relaxation.run(self.schedule(circuit))

    def run(
        self,
        circuits: QuantumCircuit | Sequence[QuantumCircuit],
        parameter_binds: Any = None,
        **run_options: Any,
    ):
        """Run circuits transpiled for the device, after :meth:`prepare`; as ``AerSimulator.run``."""

        single = isinstance(circuits, QuantumCircuit)
        batch = [circuits] if single else list(circuits)
        if not batch:
            raise ValueError("circuits must contain at least one circuit.")
        prepared = [self.prepare(circuit) for circuit in batch]
        return super().run(
            prepared[0] if single else prepared, parameter_binds=parameter_binds, **run_options
        )


# --------------------------------------------------------------------- helpers
def _readout_errors(device: Any, readout: ReadoutChoice | ReadoutErrors) -> ReadoutErrors:
    """The errors to simulate, for every qubit of ``device`` that a circuit can use."""

    perfect = dict.fromkeys(range(int(device.target.num_qubits)), 0.0)
    if isinstance(readout, ReadoutErrors):
        return ReadoutErrors(
            {**perfect, **readout.p1_given_0},
            {**perfect, **readout.p0_given_1},
            source=readout.source,
        )
    if readout not in _READOUT_CHOICES:
        raise ValueError(
            f"readout must be one of {_READOUT_CHOICES} or a ReadoutErrors; received {readout!r}."
        )
    if readout == "none":
        return ReadoutErrors.symmetric(perfect, source="no readout error")
    return ReadoutErrors.from_backend(device, asymmetric=readout == "asymmetric")


def _asymmetric(readout: ReadoutErrors) -> bool:
    return any(readout.offset(qubit) != 0 for qubit in readout.qubits)


def _noise_model(device: Any, readout: ReadoutErrors, *, gate_noise: bool) -> NoiseModel:
    if gate_noise:
        noise_model = NoiseModel.from_backend(device, readout_error=False)
        _drop_delay_relaxation(noise_model)
    else:
        # The simulator's basis is the noise model's: keep every device gate.
        gates = [name for name in device.target.operation_names if name not in _NOT_GATES]
        noise_model = NoiseModel(basis_gates=gates)
    for qubit in readout.qubits:
        p1_given_0 = float(readout.p1_given_0[qubit])
        p0_given_1 = float(readout.p0_given_1[qubit])
        if p1_given_0 == 0.0 and p0_given_1 == 0.0:
            continue
        matrix = [[1.0 - p1_given_0, p1_given_0], [p0_given_1, 1.0 - p0_given_1]]
        noise_model.add_readout_error(ReadoutError(matrix), [qubit])
    return noise_model


def _drop_delay_relaxation(noise_model: NoiseModel) -> None:
    """Remove the run-time relaxation of ``Delay`` that ``NoiseModel.from_backend`` adds.

    ``from_backend`` appends a ``RelaxationNoisePass`` for delays to the model's
    custom noise passes, which Aer applies when it runs a circuit. The emulator
    relaxes the delays of its own schedule in :meth:`DeviceLikeEmulator.prepare`,
    so keeping both would apply idle relaxation twice (the decay factor squared).
    """

    passes = getattr(noise_model, "_custom_noise_passes", None)
    if isinstance(passes, list):
        passes[:] = [item for item in passes if not isinstance(item, RelaxationNoisePass)]


def _device_properties(device: Any) -> Any:
    method = getattr(device, "properties", None)
    if callable(method):
        try:
            properties = method()
        except Exception:  # noqa: BLE001 - provider dependent
            properties = None
        if properties is not None:
            return properties
    return target_to_backend_properties(device.target)


def _coherence_times(target: Any, qubits: Iterable[int]) -> tuple[list[float], list[float]]:
    """T1 and T2 per qubit from the Target (``inf`` where unpublished; T2 <= 2 T1)."""

    properties = target.qubit_properties or []
    t1s: list[float] = []
    t2s: list[float] = []
    for qubit in qubits:
        row = properties[qubit] if qubit < len(properties) else None
        t1 = _positive(getattr(row, "t1", None))
        t2 = _positive(getattr(row, "t2", None))
        t1s.append(t1)
        t2s.append(min(t2, 2.0 * t1))
    return t1s, t2s


def _positive(value: Any) -> float:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return float("inf")
    return number if number > 0 else float("inf")  # NaN > 0 is False


def _used_qubits(circuit: QuantumCircuit) -> set[int]:
    return {
        circuit.find_bit(qubit).index
        for item in circuit.data
        if item.operation.name not in _UNTIMED
        for qubit in item.qubits
    }


def _check_on_target(circuit: QuantumCircuit, target: Any) -> None:
    if circuit.num_qubits > target.num_qubits:
        raise ValueError(
            f"Circuit {circuit.name!r} has {circuit.num_qubits} qubits; the emulated device has "
            f"{target.num_qubits}. Transpile it for the device first."
        )


__all__ = ["DeviceLikeEmulator"]
