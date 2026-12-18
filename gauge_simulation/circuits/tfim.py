"""TFIM circuit construction with explicit multi-step architectures."""

from __future__ import annotations

from dataclasses import dataclass
from math import log2

from qiskit import ClassicalRegister, QuantumCircuit

from ..models import TFIMSpec
from ..protocols import NATIVE_INPUT_MODES, ITEProtocol
from .primitive import append_term_interaction


BUNDLE_KINDS = ("generic", "heavy_hex")


@dataclass(frozen=True)
class RegisterLayout:
    """Logical qubit roles and classical-bit layout of a bundle.

    Record bit ``j`` belongs to term ``j`` (bonds in ``lattice.edges`` order,
    then fields), with bit 0 meaning ``s_j = +1``. In every measured circuit
    the record bits occupy clbits ``0 .. num_record_bits - 1`` and the system
    bits (z/x bases) the following clbits. When
    ``dynamic_record_register_name`` is set the record is measured inside the
    circuit into that register (created first), and
    :func:`add_final_measurements` only adds a ``"system"`` register.
    ``record_qubits_by_step`` names the qubit measured for each record bit; in
    a dynamic layout a qubit may repeat, because ancillas are reset and reused
    (across steps in measure-reset trajectories, and within the step when a
    heavy-hex field term runs on a bond ancilla). Only a static layout keeps
    every record value on its own qubit until the end of the circuit.
    """

    system_qubits: tuple[int, ...]
    record_qubits_by_step: tuple[tuple[int, ...], ...]
    purification_qubits: tuple[int, ...]
    num_record_bits: int
    dynamic_record_register_name: str | None = None

    @property
    def record_qubits(self) -> tuple[int, ...]:
        return tuple(qubit for row in self.record_qubits_by_step for qubit in row)


@dataclass(frozen=True)
class CircuitBundle:
    """A logical circuit together with its spec, protocol and register layout.

    ``kind`` is ``"generic"`` (``build_tfim_circuit``) or ``"heavy_hex"``
    (``heavy_hex.build_heavy_hex_bundle``). ``physical_layout[i]`` is the
    device qubit that logical circuit qubit ``i`` must occupy (``None``: free
    placement), and ``layout_backend`` names the backend the layout was built
    for.
    """

    circuit: QuantumCircuit
    spec: TFIMSpec
    protocol: ITEProtocol
    layout: RegisterLayout
    kind: str = "generic"
    physical_layout: tuple[int, ...] | None = None
    layout_backend: str | None = None

    def __post_init__(self) -> None:
        if self.kind not in BUNDLE_KINDS:
            raise ValueError(f"kind must be one of {list(BUNDLE_KINDS)}, received {self.kind!r}.")
        if self.physical_layout is not None:
            layout = tuple(int(qubit) for qubit in self.physical_layout)
            if len(layout) != self.circuit.num_qubits:
                raise ValueError(
                    f"physical_layout has {len(layout)} entries; the circuit has "
                    f"{self.circuit.num_qubits} qubits."
                )
            if len(set(layout)) != len(layout) or any(qubit < 0 for qubit in layout):
                raise ValueError("physical_layout must contain distinct non-negative qubits.")
            object.__setattr__(self, "physical_layout", layout)

    @property
    def interpretation(self) -> str:
        return self.protocol.interpretation

    def measure(self, basis: str = "ancilla") -> QuantumCircuit:
        """Return a measured copy of this bundle; see :func:`add_final_measurements`."""

        return add_final_measurements(self, basis=basis)

    def resources(self) -> dict:
        """Resource summary of this bundle; see :func:`bundle_resource_row`."""

        return bundle_resource_row(self)

    def check_on(self, backend) -> list[str]:
        """Reasons this bundle's layout cannot run SWAP-free on ``backend``."""

        from ..heavy_hex import check_layout_on_backend

        return check_layout_on_backend(self, backend)


def _prepare_system_input(
    circuit: QuantumCircuit,
    spec: TFIMSpec,
    protocol: ITEProtocol,
    purification_qubits: tuple[int, ...],
) -> None:
    system = tuple(range(spec.num_system_qubits))
    if protocol.input_mode == "purification":
        # gauge_simulation.thermal_ite.models pairs system qubit i with the reference qubit at
        # ``total_qubits - 1 - i``. Preserve that order exactly.
        for system_qubit, reference_qubit in zip(
            system, reversed(purification_qubits)
        ):
            circuit.h(system_qubit)
            circuit.cx(system_qubit, reference_qubit)
    elif protocol.input_mode == "basis":
        if len(protocol.basis_bits or ()) != spec.num_system_qubits:
            raise ValueError(
                f"basis_bits must contain {spec.num_system_qubits} entries."
            )
        for qubit, bit in enumerate(protocol.basis_bits or ()):
            if bit:
                circuit.x(qubit)
    circuit.barrier()


def build_tfim_circuit(spec: TFIMSpec, protocol: ITEProtocol) -> CircuitBundle:
    """Build the circuit with the interaction primitive of gauge_simulation.thermal_ite.models.

    ``coherent_reuse`` reproduces the ancilla schedule of :mod:`gauge_simulation.thermal_ite.models`
    exactly.
    ``fresh_trajectory`` defers measurement but allocates fresh ancillas for
    every step. ``measure_reset_trajectory`` records and resets the same
    ancillas after every step.
    """

    if protocol.input_mode in NATIVE_INPUT_MODES:
        raise ValueError(
            f"input_mode={protocol.input_mode!r} is prepared only by layout-specific "
            "builders (heavy_hex.build_heavy_hex_bundle); build_tfim_circuit supports "
            "'purification', 'basis' and 'zero'."
        )
    n_system = spec.num_system_qubits
    n_terms = spec.num_terms
    n_reference = n_system if protocol.input_mode == "purification" else 0
    if protocol.architecture == "fresh_trajectory":
        n_ancilla = protocol.steps * n_terms
    else:
        n_ancilla = n_terms
    total_qubits = n_system + n_ancilla + n_reference

    if protocol.architecture == "measure_reset_trajectory":
        record_register = ClassicalRegister(protocol.steps * n_terms, "record")
        circuit = QuantumCircuit(total_qubits)
        circuit.add_register(record_register)
        dynamic_name = record_register.name
    else:
        circuit = QuantumCircuit(total_qubits)
        record_register = None
        dynamic_name = None

    system_qubits = tuple(range(n_system))
    ancilla_start = n_system
    purification_start = n_system + n_ancilla
    purification_qubits = tuple(
        range(purification_start, purification_start + n_reference)
    )
    _prepare_system_input(circuit, spec, protocol, purification_qubits)

    if protocol.architecture == "fresh_trajectory":
        record_rows = tuple(
            tuple(
                range(
                    ancilla_start + step * n_terms,
                    ancilla_start + (step + 1) * n_terms,
                )
            )
            for step in range(protocol.steps)
        )
    else:
        shared = tuple(range(ancilla_start, ancilla_start + n_terms))
        record_rows = tuple(shared for _ in range(protocol.steps))

    if protocol.architecture == "coherent_reuse":
        for ancilla in record_rows[0]:
            circuit.h(ancilla)
        circuit.barrier()
        for _step in range(protocol.steps):
            for term, ancilla in zip(spec.terms, record_rows[0]):
                append_term_interaction(
                    circuit,
                    term,
                    ancilla,
                    beta=protocol.beta,
                    steps=protocol.steps,
                    mapping=protocol.angle_mapping,
                )
            circuit.barrier()
        for ancilla in record_rows[0]:
            circuit.sx(ancilla)
        output_rows = (record_rows[0],)
        num_record_bits = n_terms
    else:
        for step, ancillas in enumerate(record_rows):
            for ancilla in ancillas:
                circuit.h(ancilla)
            circuit.barrier()
            for term, ancilla in zip(spec.terms, ancillas):
                append_term_interaction(
                    circuit,
                    term,
                    ancilla,
                    beta=protocol.beta,
                    steps=protocol.steps,
                    mapping=protocol.angle_mapping,
                )
            circuit.barrier()
            for local_index, ancilla in enumerate(ancillas):
                circuit.sx(ancilla)
                if record_register is not None:
                    cbit = step * n_terms + local_index
                    circuit.measure(ancilla, record_register[cbit])
                    if step + 1 < protocol.steps:
                        circuit.reset(ancilla)
            circuit.barrier()
        output_rows = record_rows
        num_record_bits = protocol.steps * n_terms

    layout = RegisterLayout(
        system_qubits=system_qubits,
        record_qubits_by_step=output_rows,
        purification_qubits=purification_qubits,
        num_record_bits=num_record_bits,
        dynamic_record_register_name=dynamic_name,
    )
    circuit.metadata = {
        "ancilla_resolved": True,
        "architecture": protocol.architecture,
        "interpretation": protocol.interpretation,
        "angle_mapping": protocol.angle_mapping,
        "steps": protocol.steps,
        "beta": protocol.beta,
        "input_mode": protocol.input_mode,
        "system_qubits": list(system_qubits),
        "record_qubits_by_step": [list(row) for row in output_rows],
        "purification_qubits": list(purification_qubits),
    }
    return CircuitBundle(circuit=circuit, spec=spec, protocol=protocol, layout=layout)


def add_final_measurements(
    bundle: CircuitBundle,
    basis: str = "ancilla",
) -> QuantumCircuit:
    """Return a copy with final record and optional system measurements.

    Static circuits get one ``"measurement"`` register: record bits first,
    then (z/x bases) the system bits. Circuits whose record is already
    measured in-circuit (``layout.dynamic_record_register_name`` set:
    measure-reset trajectories and heavy-hex bundles) only get a ``"system"``
    register for the z/x bases; their Qiskit count keys read
    ``"<system> <record>"``. The x basis applies H to every system qubit
    before measuring; bit 0 means eigenvalue +1.
    """

    basis = basis.lower()
    if basis not in {"ancilla", "z", "x"}:
        raise ValueError("basis must be 'ancilla', 'z', or 'x'.")
    if bundle.layout.dynamic_record_register_name is not None:
        circuit = bundle.circuit.copy()
        include_system = basis in {"z", "x"}
        if basis == "x":
            for qubit in bundle.layout.system_qubits:
                circuit.h(qubit)
        if include_system:
            system_measurement = ClassicalRegister(
                len(bundle.layout.system_qubits), "system"
            )
            circuit.add_register(system_measurement)
            for index, qubit in enumerate(bundle.layout.system_qubits):
                circuit.measure(qubit, system_measurement[index])
        circuit.metadata = {
            **(circuit.metadata or {}),
            "measurement_basis": basis,
            "num_record_bits": bundle.layout.num_record_bits,
            "num_system_bits": (
                len(bundle.layout.system_qubits) if include_system else 0
            ),
        }
        return circuit

    circuit = bundle.circuit.copy()
    include_system = basis in {"z", "x"}
    if basis == "x":
        for qubit in bundle.layout.system_qubits:
            circuit.h(qubit)

    total_bits = bundle.layout.num_record_bits
    if include_system:
        total_bits += len(bundle.layout.system_qubits)
    measurement = ClassicalRegister(total_bits, "measurement")
    circuit.add_register(measurement)
    for index, qubit in enumerate(bundle.layout.record_qubits):
        circuit.measure(qubit, measurement[index])
    if include_system:
        offset = bundle.layout.num_record_bits
        for index, qubit in enumerate(bundle.layout.system_qubits):
            circuit.measure(qubit, measurement[offset + index])
    circuit.metadata = {
        **(circuit.metadata or {}),
        "measurement_basis": basis,
        "num_record_bits": bundle.layout.num_record_bits,
        "num_system_bits": (
            len(bundle.layout.system_qubits) if include_system else 0
        ),
    }
    return circuit


def _resource_row(bundle: CircuitBundle) -> dict:
    spec = bundle.spec
    protocol = bundle.protocol
    lattice = spec.lattice
    dense_gib = 16 * (2**bundle.circuit.num_qubits) / 2**30
    label = getattr(lattice, "label", None)
    if label is None:  # pragma: no cover - third-party lattice objects
        label = f"{lattice.rows}x{lattice.cols}"
    return {
        "lattice": label,
        "boundary": getattr(lattice, "boundary", "graph"),
        "system_qubits": spec.num_system_qubits,
        "bond_terms": spec.num_bond_terms,
        "field_terms": spec.num_system_qubits,
        "cycle_rank": lattice.cycle_rank,
        "gauge_classes": lattice.num_classes,
        "architecture": protocol.architecture,
        "steps": protocol.steps,
        "input_mode": protocol.input_mode,
        "record_bits": bundle.layout.num_record_bits,
        "total_circuit_qubits": bundle.circuit.num_qubits,
        "dense_statevector_GiB": dense_gib,
        "dense_statevector_log2_amplitudes": int(log2(2**bundle.circuit.num_qubits)),
    }


def circuit_resource_row(spec: TFIMSpec, protocol: ITEProtocol) -> dict:
    """Resource summary of the generic circuit ``build_tfim_circuit(spec, protocol)``."""

    return _resource_row(build_tfim_circuit(spec, protocol))


def bundle_resource_row(bundle: CircuitBundle) -> dict:
    """Resource summary of an existing bundle (generic or heavy-hex).

    Same keys as :func:`circuit_resource_row`, plus ``kind``,
    ``layout_backend``, ``multi_qubit_operations`` (logical instructions on two
    or more qubits, barriers excluded; exactly ``2|E| + n`` for a heavy-hex
    bundle), ``mid_circuit_resets`` and ``logical_depth``.
    """

    operations = bundle.circuit.count_ops()
    multi_qubit = sum(
        1
        for instruction in bundle.circuit.data
        if instruction.operation.name != "barrier" and len(instruction.qubits) >= 2
    )
    return {
        **_resource_row(bundle),
        "kind": bundle.kind,
        "layout_backend": bundle.layout_backend,
        "multi_qubit_operations": int(multi_qubit),
        "mid_circuit_resets": int(operations.get("reset", 0)),
        "logical_depth": int(bundle.circuit.depth() or 0),
    }
