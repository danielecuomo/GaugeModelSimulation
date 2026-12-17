"""One-step SWAP-free heavy-hex circuit construction."""

from __future__ import annotations

from typing import Any, Sequence

from qiskit import ClassicalRegister, QuantumCircuit

from ..circuits import CircuitBundle, RegisterLayout
from ..circuits.primitive import ite_angle
from ..models import TFIMSpec
from ..protocols import ITEProtocol
from .embedding import HoneycombEmbedding

HEAVY_HEX_INPUT_STRATEGIES = ("measure_plus", "zero", "basis")
#: Gate orders of :func:`build_heavy_hex_bundle` (package docstring).
HEAVY_HEX_GATE_ORDERS = ("pinned", "compact")


def _bipartite_edge_colouring(pairs: Sequence[tuple[int, int]]) -> list[int]:
    """Proper edge colouring of a bipartite (ancilla, spin) graph with max-degree colours.

    König's theorem guarantees max-degree colours; conflicts are resolved by
    swapping two colours along an alternating path.
    """

    at: dict[tuple[str, int], dict[int, int]] = {}
    colours: list[int] = [-1] * len(pairs)

    def ends(edge: int) -> tuple[tuple[str, int], tuple[str, int]]:
        return ("a", pairs[edge][0]), ("s", pairs[edge][1])

    for edge, _ in enumerate(pairs):
        left, right = ends(edge)
        left_colours = at.setdefault(left, {})
        right_colours = at.setdefault(right, {})
        alpha = next(c for c in range(len(pairs) + 1) if c not in left_colours)
        beta = next(c for c in range(len(pairs) + 1) if c not in right_colours)
        if alpha in right_colours:
            path = []
            node, colour = right, alpha
            while colour in at.get(node, {}):
                step = at[node][colour]
                path.append(step)
                a, b = ends(step)
                node = b if node == a else a
                colour = beta if colour == alpha else alpha
            for step in path:
                for end in ends(step):
                    del at[end][colours[step]]
            for step in path:
                colours[step] = beta if colours[step] == alpha else alpha
                for end in ends(step):
                    at[end][colours[step]] = step
        colours[edge] = alpha
        left_colours[alpha] = edge
        right_colours[alpha] = edge
    return colours


def _parse_basis_bits(
    input_strategy: str,
    basis_bits: Sequence[int] | None,
    num_spins: int,
) -> tuple[int, ...] | None:
    if input_strategy != "basis":
        if basis_bits is not None:
            raise ValueError(
                f"basis_bits are used only with input_strategy='basis', not {input_strategy!r}."
            )
        return None
    if basis_bits is None:
        raise ValueError("input_strategy='basis' needs basis_bits: one 0/1 value per spin.")
    bits = tuple(int(bit) for bit in basis_bits)
    if len(bits) != num_spins or any(bit not in (0, 1) for bit in bits):
        raise ValueError(
            f"basis_bits must hold {num_spins} values in {{0, 1}}; received {bits!r}."
        )
    return bits


def _validate_bundle_inputs(
    embedding: HoneycombEmbedding,
    spec: TFIMSpec,
    input_strategy: str,
    basis_bits: Sequence[int] | None,
    gate_order: str,
) -> tuple[int, ...] | None:
    """Validate bundle arguments and return normalised ``basis_bits`` (or None)."""

    if input_strategy not in HEAVY_HEX_INPUT_STRATEGIES:
        raise ValueError(
            f"input_strategy must be one of {list(HEAVY_HEX_INPUT_STRATEGIES)}, "
            f"received {input_strategy!r}."
        )
    if gate_order not in HEAVY_HEX_GATE_ORDERS:
        raise ValueError(
            f"gate_order must be one of {list(HEAVY_HEX_GATE_ORDERS)}, received {gate_order!r}."
        )
    bits = _parse_basis_bits(input_strategy, basis_bits, embedding.num_spins)
    lattice = spec.lattice
    if lattice.num_vertices != embedding.num_spins or tuple(lattice.edges) != embedding.edges:
        raise ValueError(
            "spec.lattice must have the embedding's spins and edges in the same order; "
            "build the spec with embedding.spec(...)."
        )
    return bits


def _append_spin_input(
    circuit: QuantumCircuit,
    record: ClassicalRegister,
    num_spins: int,
    num_bonds: int,
    input_strategy: str,
    bits: tuple[int, ...] | None,
) -> None:
    """Prepare the spin register for ``measure_plus``, ``basis`` or ``zero``."""

    if input_strategy == "measure_plus":
        # Maximally mixed input: H + scratch measurement into the spin's field bit.
        for spin in range(num_spins):
            circuit.h(spin)
        for spin in range(num_spins):
            circuit.measure(spin, record[num_bonds + spin])
    elif input_strategy == "basis" and bits is not None:
        for spin, bit in enumerate(bits):
            if bit:
                circuit.x(spin)


def _append_bond_preparations(
    circuit: QuantumCircuit,
    embedding: HoneycombEmbedding,
    bond_logical: Sequence[int],
    field_logical: Sequence[int],
    angles: Sequence[float],
    *,
    pinned: bool,
) -> None:
    """Prepare bond ancillas (and, in compact order, free field ancillas)."""

    num_bonds = embedding.num_bonds
    for b, (u, v) in enumerate(embedding.edges):
        if pinned:
            circuit.barrier(bond_logical[b], u, v)
        circuit.ry(2 * angles[b], bond_logical[b])
    if not pinned:
        for spin, bond in enumerate(embedding.field_reuse_bonds):
            if bond is None:
                circuit.ry(2 * angles[num_bonds + spin], field_logical[spin])


def _append_bond_cz_layers(
    circuit: QuantumCircuit,
    embedding: HoneycombEmbedding,
    bond_logical: Sequence[int],
    *,
    pinned: bool,
) -> None:
    """Append the bond CZ gates in proper edge-colouring order."""

    half_edges = [
        (bond_logical[b], site) for b, (u, v) in enumerate(embedding.edges) for site in (u, v)
    ]
    colours = _bipartite_edge_colouring(half_edges)
    reused = {bond_logical[b] for b in embedding.field_reuse_bonds if b is not None}
    # CZs colour by colour; with "pinned", the CZs of reused ancillas come first.
    order = sorted(
        range(len(half_edges)),
        key=lambda i: (pinned and half_edges[i][0] not in reused, colours[i]),
    )
    for i in order:
        circuit.cz(*half_edges[i])


def _append_bond_measurements(
    circuit: QuantumCircuit,
    record: ClassicalRegister,
    bond_logical: Sequence[int],
) -> None:
    for b, ancilla in enumerate(bond_logical):
        circuit.h(ancilla)
        circuit.measure(ancilla, record[b])


def _append_field_terms(
    circuit: QuantumCircuit,
    record: ClassicalRegister,
    embedding: HoneycombEmbedding,
    field_logical: Sequence[int],
    angles: Sequence[float],
    *,
    pinned: bool,
) -> None:
    """Append field terms after all incident bonds (reusing ancillas via reset where needed)."""

    num_bonds = embedding.num_bonds
    for spin, bond in enumerate(embedding.field_reuse_bonds):
        ancilla = field_logical[spin]
        if bond is not None:
            circuit.reset(ancilla)
        if pinned:
            circuit.barrier(ancilla, spin)
        if bond is not None or pinned:
            circuit.ry(2 * angles[num_bonds + spin], ancilla)
        circuit.cx(ancilla, spin)
        circuit.h(ancilla)
        circuit.measure(ancilla, record[num_bonds + spin])


def _heavy_hex_metadata(
    embedding: HoneycombEmbedding,
    protocol: ITEProtocol,
    layout: RegisterLayout,
    record_qubits: Sequence[int],
    bits: tuple[int, ...] | None,
    gate_order: str,
) -> dict[str, Any]:
    return {
        "ancilla_resolved": True,
        "kind": "heavy_hex",
        "architecture": protocol.architecture,
        "interpretation": protocol.interpretation,
        "angle_mapping": protocol.angle_mapping,
        "steps": protocol.steps,
        "beta": protocol.beta,
        "input_mode": protocol.input_mode,
        "basis_bits": None if bits is None else list(bits),
        "gate_order": gate_order,
        "system_qubits": list(layout.system_qubits),
        "record_qubits_by_step": [list(record_qubits)],
        "purification_qubits": [],
        "physical_layout": list(embedding.physical_qubits),
        "layout_backend": embedding.backend_name,
        "two_qubit_gates": embedding.num_two_qubit_gates,
        "heavy_hex_embedding": embedding.to_dict(),
    }


def build_heavy_hex_bundle(
    embedding: HoneycombEmbedding,
    spec: TFIMSpec,
    beta: float,
    input_strategy: str = "measure_plus",
    basis_bits: Sequence[int] | None = None,
    *,
    gate_order: str = "pinned",
) -> CircuitBundle:
    """Build the one-step SWAP-free heavy-hex circuit for ``spec`` on ``embedding``.

    ``spec.lattice`` must have the embedding's spins and edges in the same order
    (use :meth:`HoneycombEmbedding.spec`). The bundle has ``kind="heavy_hex"``,
    ``physical_layout = embedding.physical_qubits``, a ``"record"`` register of
    ``spec.num_terms`` bits created first (record bit ``j`` = term ``j``, bit 0
    = ``s_j = +1``), and the protocol ``ITEProtocol(beta, steps=1,
    angle_mapping="exact_kraus", architecture="coherent_reuse",
    input_mode=input_strategy, basis_bits=basis_bits)``, so
    ``build_heavy_hex_bundle(embedding, spec, p.beta, input_strategy=p.input_mode,
    basis_bits=p.basis_bits, gate_order=m["gate_order"])`` rebuilds it from
    ``p = bundle.protocol`` and ``m = bundle.circuit.metadata``.
    ``input_strategy`` is ``"measure_plus"``, ``"zero"`` or ``"basis"`` (package
    docstring); ``basis_bits`` (one 0/1 per spin) is required for ``"basis"``
    and refused otherwise. ``gate_order`` is ``"pinned"`` (default) or
    ``"compact"`` (package docstring): it only reorders commuting gates and adds
    barriers. The embedding is stored as JSON in
    ``circuit.metadata["heavy_hex_embedding"]`` (see :func:`embedding_from_bundle`).
    """

    bits = _validate_bundle_inputs(embedding, spec, input_strategy, basis_bits, gate_order)
    pinned = gate_order == "pinned"
    protocol = ITEProtocol(
        beta=float(beta),
        steps=1,
        angle_mapping="exact_kraus",
        architecture="coherent_reuse",
        input_mode=input_strategy,
        basis_bits=bits,
    )
    n, num_bonds = embedding.num_spins, embedding.num_bonds
    angles = [
        ite_angle(protocol.beta, 1, term.signed_coefficient, protocol.angle_mapping)
        for term in spec.terms
    ]
    field_logical = embedding.logical_field_qubits()
    bond_logical = tuple(range(n, n + num_bonds))

    record = ClassicalRegister(spec.num_terms, "record")
    circuit = QuantumCircuit(embedding.num_qubits)
    circuit.add_register(record)

    _append_spin_input(circuit, record, n, num_bonds, input_strategy, bits)
    _append_bond_preparations(
        circuit, embedding, bond_logical, field_logical, angles, pinned=pinned
    )
    _append_bond_cz_layers(circuit, embedding, bond_logical, pinned=pinned)
    _append_bond_measurements(circuit, record, bond_logical)
    _append_field_terms(circuit, record, embedding, field_logical, angles, pinned=pinned)

    record_qubits = (*bond_logical, *field_logical)
    layout = RegisterLayout(
        system_qubits=tuple(range(n)),
        record_qubits_by_step=(tuple(record_qubits),),
        purification_qubits=(),
        num_record_bits=spec.num_terms,
        dynamic_record_register_name=record.name,
    )
    circuit.metadata = _heavy_hex_metadata(
        embedding, protocol, layout, record_qubits, bits, gate_order
    )
    return CircuitBundle(
        circuit=circuit,
        spec=spec,
        protocol=protocol,
        layout=layout,
        kind="heavy_hex",
        physical_layout=embedding.physical_qubits,
        layout_backend=embedding.backend_name,
    )


def embedding_from_bundle(bundle: CircuitBundle) -> HoneycombEmbedding:
    """Recover the embedding stored by :func:`build_heavy_hex_bundle`.

    ``build_heavy_hex_bundle(embedding_from_bundle(b), b.spec, b.protocol.beta,
    input_strategy=b.protocol.input_mode, basis_bits=b.protocol.basis_bits)``
    rebuilds the same circuit.
    """

    data = (bundle.circuit.metadata or {}).get("heavy_hex_embedding")
    if data is None:
        raise ValueError("The bundle carries no heavy_hex_embedding metadata.")
    return HoneycombEmbedding.from_dict(data)


def logical_two_qubit_pairs(bundle: CircuitBundle) -> list[tuple[int, int]]:
    """Logical qubit pairs of every two-qubit instruction (barriers excluded)."""

    pairs = []
    for instruction in bundle.circuit.data:
        if instruction.operation.name == "barrier" or len(instruction.qubits) < 2:
            continue
        indices = [bundle.circuit.find_bit(qubit).index for qubit in instruction.qubits]
        if len(indices) > 2:
            raise ValueError(
                f"Instruction {instruction.operation.name!r} acts on {len(indices)} qubits; "
                "only two-qubit interactions can be checked against a coupling map."
            )
        pairs.append((indices[0], indices[1]))
    return pairs
