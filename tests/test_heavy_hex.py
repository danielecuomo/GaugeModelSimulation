"""SWAP-free heavy-hex honeycomb patches: embedding, circuit, compilation, physics."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import replace
import json
import time
from types import SimpleNamespace

import numpy as np
import pytest
from qiskit import transpile
from qiskit.circuit.library import CZGate
from qiskit.circuit import Measure
from qiskit.transpiler import CouplingMap, InstructionProperties, PassManager, Target
from qiskit.transpiler.passes import ALAPScheduleAnalysis, ASAPScheduleAnalysis, PadDelay
from qiskit_aer import AerSimulator
from qiskit_ibm_runtime.fake_provider import (
    FakeFez,
    FakeSherbrooke,
    FakeStrasbourg,
    FakeTorino,
)

from gauge_simulation import ITEProtocol, PlantedExecutor
from gauge_simulation.backends import (
    default_simulator,
    exact_class_probabilities,
    exact_probability_dict,
    sampled_counts,
)
from gauge_simulation.circuits import (
    add_final_measurements,
    build_tfim_circuit,
    bundle_resource_row,
)
from gauge_simulation.execution import decode_counts
from gauge_simulation.executors.base import is_dynamic_circuit
from gauge_simulation.executors import IBMRuntimeExecutor
from gauge_simulation.heavy_hex import (
    MAX_COUPLER_ERROR,
    HoneycombEmbedding,
    build_heavy_hex_bundle,
    check_layout_on_backend,
    coupling_edges_from_backend,
    embed_honeycomb,
    embedding_from_bundle,
    faulty_components,
    logical_two_qubit_pairs,
    qubit_error_scores,
)
from gauge_simulation.measurements import (
    conditioned_energy_from_counts,
    direct_energy_from_counts,
    displayed_bits_little_endian,
)
from gauge_simulation.planted import (
    cycle_flux_expectations,
    native_class_probabilities,
    native_energy,
    per_term_predictions,
    planted_comparison,
)

BACKENDS = {"fake_fez": FakeFez, "fake_torino": FakeTorino, "fake_sherbrooke": FakeSherbrooke}
_CACHE: dict = {}
MPS = default_simulator()
# Static generic circuits are sampled from the statevector (one evolution, then
# sampling), which is at least as fast as MPS for them.
STATEVECTOR = AerSimulator(method="statevector")
# Aer seeds shot k of a run with seed_simulator + k, so runs whose seeds differ by
# less than the shot count share most of their samples; keep every run disjoint.
SEED_STRIDE = 1_000_000


def _backend(name: str):
    if name not in _CACHE:
        _CACHE[name] = BACKENDS[name]()
    return _CACHE[name]


def _embedding(name: str, num_spins: int) -> HoneycombEmbedding:
    key = (name, num_spins)
    if key not in _CACHE:
        backend = _backend(name)
        _CACHE[key] = embed_honeycomb(backend, num_spins, qubit_error=qubit_error_scores(backend))
    return _CACHE[key]


def _pairs(couplers) -> set[tuple[int, int]]:
    return {(min(a, b), max(a, b)) for a, b in couplers}


def test_coupling_edges_and_error_scores() -> None:
    fez = _backend("fake_fez")
    edges = coupling_edges_from_backend(fez)
    assert len(edges) == 176 and edges == sorted(set(edges))
    assert all(u < v for u, v in edges)
    assert coupling_edges_from_backend(fez.coupling_map) == edges
    assert coupling_edges_from_backend([(1, 0), (0, 1), (2, 1)]) == [(0, 1), (1, 2)]
    scores = qubit_error_scores(fez)
    assert sorted(scores) == list(range(156))
    assert all(np.isfinite(value) and value > 0 for value in scores.values())

    # Missing and non-finite calibration data fall back to medians.
    target = Target(num_qubits=3)
    target.add_instruction(
        CZGate(), {(0, 1): InstructionProperties(error=0.01), (1, 2): InstructionProperties(error=None)}
    )
    target.add_instruction(
        Measure(),
        {
            (0,): InstructionProperties(error=0.02),
            (1,): None,
            (2,): InstructionProperties(error=float("nan")),
        },
    )

    class Partial:
        name = "partial"
        num_qubits = 3

        def __init__(self) -> None:
            self.target = target
            self.coupling_map = target.build_coupling_map()

    assert qubit_error_scores(Partial()) == pytest.approx({0: 0.03, 1: 0.04, 2: 0.03})
    assert qubit_error_scores([(0, 1), (1, 2)]) == {0: 0.0, 1: 0.0, 2: 0.0}


# (cycle rank, bonds). Broken couplers (error 1.0) remove bonds: on the FakeFez
# snapshot they leave 7 of its 13 hexagons, so the 7-hexagon "flower" (rank 7)
# is gone. Every rank below is the largest any connected patch of that size
# reaches on the usable spin graph (checked with an integer program).
EXPECTED_PATCHES = {
    ("fake_fez", 6): (1, 6),
    ("fake_fez", 14): (3, 16),
    ("fake_fez", 24): (5, 28),  # one cycle is a 10-cycle around a broken bond
    ("fake_torino", 6): (1, 6),
    ("fake_torino", 14): (3, 16),
    ("fake_torino", 24): (5, 28),
    ("fake_sherbrooke", 6): (1, 6),
    ("fake_sherbrooke", 14): (3, 16),
    ("fake_sherbrooke", 24): (5, 28),
}


@pytest.mark.parametrize(("name", "num_spins"), sorted(EXPECTED_PATCHES))
def test_embedding_on_fake_devices(name, num_spins) -> None:
    backend = _backend(name)
    start = time.perf_counter()
    embedding = embed_honeycomb(backend, num_spins, qubit_error=qubit_error_scores(backend))
    assert time.perf_counter() - start < 5.0
    rank, bonds = EXPECTED_PATCHES[(name, num_spins)]
    assert (embedding.num_spins, embedding.cycle_rank, embedding.num_bonds) == (num_spins, rank, bonds)
    assert embedding.backend_name == name

    faulty_qubits, broken = faulty_components(backend)
    adjacency: dict[int, set[int]] = {}
    for u, v in coupling_edges_from_backend(backend):
        adjacency.setdefault(u, set()).add(v)
        adjacency.setdefault(v, set()).add(u)

    def working(a: int, b: int) -> bool:
        return (min(a, b), max(a, b)) not in broken

    spins = embedding.spin_qubits
    assert list(spins) == sorted(spins)
    assert all(len(adjacency[q]) == 3 for q in spins)
    for (u, v), ancilla in zip(embedding.edges, embedding.bond_ancillas):
        assert adjacency[ancilla] == {spins[u], spins[v]}
    # Induced subgraph: every working bridge between two chosen spins is a bond.
    chosen = set(spins)
    induced = {
        frozenset(adjacency[a])
        for a in adjacency
        if len(adjacency[a]) == 2
        and adjacency[a] <= chosen
        and a not in faulty_qubits
        and all(working(a, q) for q in adjacency[a])
    }
    assert induced == {frozenset((spins[u], spins[v])) for u, v in embedding.edges}
    patch = set(spins) | set(embedding.bond_ancillas)
    for v, (field, bond) in enumerate(zip(embedding.field_ancillas, embedding.field_reuse_bonds)):
        if field is None:
            assert v in embedding.edges[bond]
            # Reuse only when the spin has no free neighbour behind a working coupler.
            reachable = {
                q for q in adjacency[spins[v]] if working(q, spins[v]) and q not in faulty_qubits
            }
            assert reachable <= patch | set(embedding.free_field_ancillas)
        else:
            assert field in adjacency[spins[v]] and field not in patch
    assert len(set(embedding.physical_qubits)) == embedding.num_qubits
    assert embedding.num_qubits == num_spins + bonds + len(embedding.free_field_ancillas)
    assert embedding.num_two_qubit_gates == 2 * bonds + num_spins
    # Hexagons, or a 10-cycle where a broken bond merges two of them.
    assert all(len(cycle) in (6, 10) for cycle in embedding.cycles)
    assert not set(embedding.physical_qubits) & faulty_qubits
    assert all(working(a, b) for a, b in embedding.interaction_edges())
    assert check_layout_on_backend(embedding, backend) == []


def test_faulty_components_follow_the_calibration() -> None:
    fez = _backend("fake_fez")
    qubits, couplers = faulty_components(fez)
    assert (106, 107) in couplers and qubits == frozenset()
    cz = fez.target["cz"]
    for u, v in coupling_edges_from_backend(fez):
        error = min(cz[(u, v)].error, cz[(v, u)].error)
        assert ((u, v) in couplers) == (error >= MAX_COUPLER_ERROR)
    # The readout threshold is a parameter; plain edges carry no calibration.
    assert len(faulty_components(fez, max_readout_error=0.0)[0]) == fez.num_qubits
    assert faulty_components(coupling_edges_from_backend(fez)) == (frozenset(), frozenset())

    # Here the one-qubit gates of a qubit are broken, on a real calibration.
    strasbourg = FakeStrasbourg()
    assert strasbourg.target["sx"][(72,)].error == 1.0
    assert faulty_components(strasbourg)[0] == {72}
    assert 72 not in HoneycombEmbedding.from_backend(strasbourg, 14).physical_qubits


def test_given_faulty_couplers_add_to_those_of_the_calibration() -> None:
    fez = _backend("fake_fez")
    broken = faulty_components(fez)[1]
    cut = max(_pairs(embed_honeycomb(fez, 24).interaction_edges()))
    for given in ([cut], [cut[::-1]], np.array([cut])):
        rerouted = embed_honeycomb(fez, 24, faulty_couplers=given)
        assert not _pairs(rerouted.interaction_edges()) & (broken | {cut})

    # Plain edges carry no calibration: there only the given couplers are avoided.
    edges = coupling_edges_from_backend(fez)
    assert _pairs(embed_honeycomb(edges, 24).interaction_edges()) & broken
    cut = min(_pairs(embed_honeycomb(edges, 6).interaction_edges()))
    rerouted = embed_honeycomb(edges, 6, faulty_couplers=[cut])
    assert cut not in _pairs(rerouted.interaction_edges()) and rerouted.cycle_rank == 1


def test_a_single_spin_is_placed_next_to_a_qubit_for_its_field() -> None:
    """Excluded qubits may isolate some spins, as long as another one keeps a neighbour."""

    edges = coupling_edges_from_backend(_backend("fake_fez"))
    first = embed_honeycomb(edges, 1)
    around = {q for edge in edges if first.spin_qubits[0] in edge for q in edge}
    moved = embed_honeycomb(edges, 1, exclude=around - set(first.spin_qubits))
    assert moved.spin_qubits != first.spin_qubits and moved.free_field_ancillas

    star = [(0, 1), (0, 2), (0, 3)]
    assert embed_honeycomb(star, 1, exclude=[1, 2]).field_ancillas == (3,)
    with pytest.raises(ValueError, match="No connected set of 1 spin"):
        embed_honeycomb(star, 1, exclude=[1, 2, 3])


@pytest.mark.parametrize(
    "gate, reason", [("cz", "broken coupler"), ("sx", "faulty")], ids=["coupler", "qubit"]
)
def test_layout_on_hardware_that_broke_since_is_flagged_and_refused(gate, reason) -> None:
    pilot = _embedding("fake_fez", 6)
    spin, ancilla = pilot.spin_qubits[pilot.edges[0][0]], pilot.bond_ancillas[0]
    broken = FakeFez()  # a fresh copy: the cached backend stays intact
    for qargs in [(spin,)] if gate == "sx" else [(spin, ancilla), (ancilla, spin)]:
        duration = broken.target[gate][qargs].duration
        broken.target.update_instruction_properties(
            gate, qargs, InstructionProperties(error=1.0, duration=duration)
        )
    qubits, couplers = faulty_components(broken)
    assert qubits == ({spin} if gate == "sx" else set())
    assert (_pairs([(spin, ancilla)]) <= couplers) == (gate == "cz")

    problems = check_layout_on_backend(pilot, broken)
    assert len(problems) == 1 and reason in problems[0]
    moved = embed_honeycomb(broken, 6, qubit_error=qubit_error_scores(broken))
    assert not _pairs(moved.interaction_edges()) & couplers
    assert not set(moved.physical_qubits) & qubits
    assert check_layout_on_backend(moved, broken) == []

    bundle = build_heavy_hex_bundle(pilot, pilot.spec(), 1.0, input_strategy="zero")
    with pytest.raises(ValueError, match=reason):
        IBMRuntimeExecutor(backend=broken, optimization_level=1).compile(bundle, "z")


def test_embedding_round_trip_lattice_and_validation() -> None:
    embedding = _embedding("fake_fez", 14)
    restored = HoneycombEmbedding.from_dict(json.loads(json.dumps(embedding.to_dict())))
    assert restored == embedding
    lattice = embedding.lattice()
    assert lattice.label == "honeycomb-14" and lattice.cycle_rank == 3
    spec = embedding.spec(gamma=0.5, eta=0.25)
    assert spec.lattice == lattice and spec.gamma == (0.5,) * 16
    assert embedding.summary()["dynamic"] is True

    with pytest.raises(ValueError, match="objective"):
        embed_honeycomb(_backend("fake_fez"), 6, objective="error")
    with pytest.raises(ValueError, match="usable degree-3"):
        embed_honeycomb(_backend("fake_sherbrooke"), 37)
    with pytest.raises(ValueError, match="distinct"):
        replace(embedding, bond_ancillas=(embedding.spin_qubits[0], *embedding.bond_ancillas[1:]))
    with pytest.raises(ValueError, match="exactly one"):
        replace(embedding, field_reuse_bonds=(0,) + embedding.field_reuse_bonds[1:])

    first = _embedding("fake_fez", 6)
    avoided = embed_honeycomb(_backend("fake_fez"), 6, exclude=first.spin_qubits[:1])
    assert first.spin_qubits[0] not in avoided.physical_qubits
    assert avoided.cycle_rank == 1


def _forced_reuse(embedding: HoneycombEmbedding) -> HoneycombEmbedding:
    """Hexagon where spin 0 reuses its first bond ancilla and both ends of bond 3 share it."""

    fields = list(embedding.field_ancillas)
    reuse = list(embedding.field_reuse_bonds)
    first_bond = next(b for b, edge in enumerate(embedding.edges) if 0 in edge)
    fields[0], reuse[0] = None, first_bond
    shared = next(b for b, edge in enumerate(embedding.edges) if 0 not in edge and b != first_bond)
    for spin in embedding.edges[shared]:
        fields[spin], reuse[spin] = None, shared
    return replace(embedding, field_ancillas=tuple(fields), field_reuse_bonds=tuple(reuse))


def _variant_embedding(variant: str) -> HoneycombEmbedding:
    return {
        "fez-6": lambda: _embedding("fake_fez", 6),
        "fez-14": lambda: _embedding("fake_fez", 14),
        "fez-6-forced-reuse": lambda: _forced_reuse(_embedding("fake_fez", 6)),
    }[variant]()


@pytest.mark.parametrize("gate_order", ["pinned", "compact"])
@pytest.mark.parametrize("variant", ["fez-6", "fez-14", "fez-6-forced-reuse"])
def test_heavy_hex_bundle_structure(variant, gate_order) -> None:
    embedding = _variant_embedding(variant)
    spec = embedding.spec(compiled_bond_signs=[(-1) ** b for b in range(embedding.num_bonds)])
    bundle = build_heavy_hex_bundle(embedding, spec, 1.25, gate_order=gate_order)
    circuit = bundle.circuit
    n, num_bonds = embedding.num_spins, embedding.num_bonds
    assert (bundle.kind, bundle.layout_backend) == ("heavy_hex", "fake_fez")
    assert bundle.physical_layout == embedding.physical_qubits
    assert circuit.num_qubits == embedding.num_qubits
    assert [(r.name, r.size) for r in circuit.cregs] == [("record", spec.num_terms)]
    ops = circuit.count_ops()
    assert ops["cz"] == 2 * num_bonds and ops["cx"] == n
    assert len(logical_two_qubit_pairs(bundle)) == 2 * num_bonds + n
    assert ops.get("reset", 0) == sum(b is not None for b in embedding.field_reuse_bonds)
    max_degree = max(2, *(sum(spin in edge for edge in embedding.edges) for spin in range(n)))
    assert max_degree == (3 if variant == "fez-14" else 2)
    cz_depth = circuit.depth(filter_function=lambda instruction: instruction.operation.name == "cz")
    names_on: dict[int, list[str]] = {qubit: [] for qubit in range(circuit.num_qubits)}
    for instruction in circuit.data:
        for qubit in instruction.qubits:
            names_on[circuit.find_bit(qubit).index].append(instruction.operation.name)
    if gate_order == "compact":
        # Parallel CZ layers: a proper edge colouring needs max-degree layers (König).
        assert cz_depth == max_degree and "barrier" not in ops
    else:
        # The CZs of reused ancillas come first: at most one colouring per group.
        assert max_degree <= cz_depth <= 2 * max_degree
        reused = {n + b for b in embedding.field_reuse_bonds if b is not None}
        for spin in range(n):
            partners = [
                circuit.find_bit(instruction.qubits[0]).index
                for instruction in circuit.data
                if instruction.operation.name == "cz"
                and circuit.find_bit(instruction.qubits[1]).index == spin
            ]
            flags = [partner in reused for partner in partners]
            assert flags == sorted(flags, reverse=True), (spin, partners)
        # One pin per bond (ancilla and both spins) and per field (ancilla and spin),
        # each right before the ancilla's RY.
        field_logical = embedding.logical_field_qubits()
        pins = [
            frozenset(circuit.find_bit(qubit).index for qubit in instruction.qubits)
            for instruction in circuit.data
            if instruction.operation.name == "barrier"
        ]
        assert sorted(pins, key=sorted) == sorted(
            [frozenset((n + b, u, v)) for b, (u, v) in enumerate(embedding.edges)]
            + [frozenset((field_logical[spin], spin)) for spin in range(n)],
            key=sorted,
        )
        for qubit in range(n, circuit.num_qubits):
            names = names_on[qubit]
            assert all(names[i - 1] == "barrier" for i, name in enumerate(names) if name == "ry")
    assert circuit.metadata["gate_order"] == gate_order
    assert bundle.protocol == ITEProtocol(
        beta=1.25, steps=1, angle_mapping="exact_kraus", architecture="coherent_reuse",
        input_mode="measure_plus",
    )
    layout = bundle.layout
    assert layout.system_qubits == tuple(range(n)) and layout.purification_qubits == ()
    assert layout.num_record_bits == spec.num_terms
    assert layout.dynamic_record_register_name == "record"
    assert bundle_resource_row(bundle)["multi_qubit_operations"] == 2 * num_bonds + n

    # Gate order on every spin: H, scratch measure, all CZs, then the field CX.
    order: dict[int, list[str]] = {spin: [] for spin in range(n)}
    last_write: dict[int, int] = {}
    for instruction in circuit.data:
        qubits = [circuit.find_bit(q).index for q in instruction.qubits]
        name = instruction.operation.name
        if name == "measure":
            last_write[circuit.find_bit(instruction.clbits[0]).index] = qubits[0]
        for qubit in qubits:
            if qubit < n:
                order[qubit].append(name)
    for spin, names in order.items():
        cz_positions = [i for i, name in enumerate(names) if name == "cz"]
        assert names[:2] == ["h", "measure"] and names[-1] == "cx"
        assert len(cz_positions) == sum(spin in edge for edge in embedding.edges)
        assert max(cz_positions) < len(names) - 1
    # The final write of record bit j comes from the ancilla of term j.
    assert tuple(last_write[j] for j in range(spec.num_terms)) == layout.record_qubits

    rebuilt = build_heavy_hex_bundle(
        embedding_from_bundle(bundle),
        bundle.spec,
        bundle.protocol.beta,
        gate_order=circuit.metadata["gate_order"],
    )
    assert rebuilt.circuit == circuit and rebuilt.circuit.metadata == circuit.metadata
    assert json.loads(json.dumps(circuit.metadata))["heavy_hex_embedding"] == embedding.to_dict()

    assert [r.name for r in add_final_measurements(bundle, "z").cregs] == ["record", "system"]
    assert [r.name for r in add_final_measurements(bundle, "ancilla").cregs] == ["record"]


def _wire_words(circuit) -> dict[tuple[str, int], list]:
    """Operations on each qubit and classical bit, in order, without barriers.

    Each run of consecutive CZs on a wire becomes one set. All CZs commute, so
    two circuits with equal words differ only by swaps of adjacent commuting
    gates (projection lemma of trace monoids) and are the same instrument.
    """

    words: dict[tuple[str, int], list] = {}
    for instruction in circuit.data:
        name = instruction.operation.name
        if name == "barrier":
            continue
        qubits = tuple(circuit.find_bit(qubit).index for qubit in instruction.qubits)
        clbits = tuple(circuit.find_bit(clbit).index for clbit in instruction.clbits)
        item = (name, qubits, clbits, tuple(float(p) for p in instruction.operation.params))
        for wire in [("q", q) for q in qubits] + [("c", c) for c in clbits]:
            word = words.setdefault(wire, [])
            if name == "cz" and word and isinstance(word[-1], frozenset):
                word[-1] = word[-1] | {item}
            else:
                word.append(frozenset({item}) if name == "cz" else item)
    return words


@pytest.mark.parametrize("variant", ["fez-6", "fez-14", "fez-6-forced-reuse"])
def test_gate_orders_implement_the_same_instrument(variant) -> None:
    embedding = _variant_embedding(variant)
    n = embedding.num_spins
    spec = embedding.spec(compiled_bond_signs=[(-1) ** b for b in range(embedding.num_bonds)])
    for mode, bits in [("measure_plus", None), ("zero", None), ("basis", (1, 0) * (n // 2))]:
        pinned = build_heavy_hex_bundle(embedding, spec, 0.9, mode, bits)
        compact = build_heavy_hex_bundle(embedding, spec, 0.9, mode, bits, gate_order="compact")
        assert pinned.circuit.metadata == {**compact.circuit.metadata, "gate_order": "pinned"}
        pinned_ops, compact_ops = dict(pinned.circuit.count_ops()), compact.circuit.count_ops()
        assert pinned_ops.pop("barrier") == embedding.num_bonds + n
        assert pinned_ops == compact_ops
        assert _wire_words(pinned.circuit) == _wire_words(compact.circuit), (variant, mode)
        assert pinned.layout == compact.layout and pinned.protocol == compact.protocol


_DURATION_UNITS = {"s": 1.0, "ms": 1e-3, "us": 1e-6, "ns": 1e-9, "ps": 1e-12}
_TWO_QUBIT = ("cz", "cx", "ecr")


def _timelines(scheduled, target) -> dict[int, list[tuple[str, float, float]]]:
    """(name, start, stop) in seconds of every operation on every qubit of a padded schedule."""

    clock: dict[int, float] = {}
    events: dict[int, list[tuple[str, float, float]]] = {}
    for instruction in scheduled.data:
        name = instruction.operation.name
        qubits = [scheduled.find_bit(qubit).index for qubit in instruction.qubits]
        start = max(clock.get(qubit, 0.0) for qubit in qubits)
        if name == "barrier":
            duration = 0.0
        elif name == "delay":
            unit = instruction.operation.unit
            scale = target.dt if unit == "dt" else _DURATION_UNITS[unit]
            duration = float(instruction.operation.duration) * scale
        else:
            duration = float(target[name][tuple(qubits)].duration or 0.0)
        for qubit in qubits:
            clock[qubit] = start + duration
            events.setdefault(qubit, []).append((name, start, start + duration))
    return events


def _idle(events: list[tuple[str, float, float]], start: float, stop: float) -> float:
    return sum(
        stop_ - start_
        for name, start_, stop_ in events
        if name == "delay" and start_ >= start - 1e-12 and stop_ <= stop + 1e-12
    )


def _idle_waits(scheduled, target, spins: Sequence[int], ancillas: Sequence[int]) -> dict:
    """Longest idle time (s) of a state that dephases while it waits.

    ``"prepared"``: an ancilla between its preparation (last ``sx`` before its
    first two-qubit gate) and its measurement, per use between resets.
    ``"rotated"``: a spin between the basis change before its last two-qubit
    gate (the field's CX) and that gate.
    """

    events = _timelines(scheduled, target)
    prepared = 0.0
    for ancilla in ancillas:
        uses: list[list[tuple[str, float, float]]] = [[]]
        for event in events[ancilla]:
            if event[0] == "reset":
                uses.append([])
            else:
                uses[-1].append(event)
        for use in uses:
            first = next((event for event in use if event[0] in _TWO_QUBIT), None)
            if first is None:
                continue
            ready = [stop for name, _, stop in use if name == "sx" and stop <= first[1] + 1e-12]
            measured = next(event for event in use if event[0] == "measure")
            if ready:
                prepared = max(prepared, _idle(use, max(ready), measured[1]))
    rotated = 0.0
    for spin in spins:
        timeline = events[spin]
        last = [event for event in timeline if event[0] in _TWO_QUBIT][-1]
        ready = [stop for name, _, stop in timeline if name == "sx" and stop <= last[1] + 1e-12]
        if ready:
            rotated = max(rotated, _idle(timeline, max(ready), last[1]))
    return {"prepared": prepared, "rotated": rotated}


@pytest.mark.parametrize(
    ("num_spins", "mode", "compact_long_waits"),
    [
        # As soon as possible, the RYs wait through the scratch measurement.
        (6, "measure_plus", {("asap", "prepared")}),
        # As late as possible, CZs ahead of a reused ancilla's are pulled early and
        # their bond ancillas wait for the final measurement layer; as soon as
        # possible, the H of a field's CX runs early and its spin waits, rotated,
        # for the reused ancilla's measurement and reset.
        (14, "zero", {("alap", "prepared"), ("asap", "rotated")}),
        (14, "measure_plus", {("alap", "prepared"), ("asap", "prepared"), ("asap", "rotated")}),
    ],
)
def test_pinned_gate_order_keeps_prepared_states_from_waiting(
    num_spins, mode, compact_long_waits
) -> None:
    backend = _backend("fake_fez")
    embedding = _embedding("fake_fez", num_spins)
    layout = list(embedding.physical_qubits)
    waits = {}
    for gate_order in ("pinned", "compact"):
        bundle = build_heavy_hex_bundle(
            embedding, embedding.spec(), 1.0, mode, gate_order=gate_order
        )
        compiled = transpile(
            add_final_measurements(bundle, "z"),
            backend=backend,
            initial_layout=layout,
            optimization_level=1,
            seed_transpiler=11,
        )
        for label, analysis in (("alap", ALAPScheduleAnalysis), ("asap", ASAPScheduleAnalysis)):
            scheduled = PassManager(
                [analysis(target=backend.target), PadDelay(target=backend.target)]
            ).run(compiled)
            found = _idle_waits(scheduled, backend.target, layout[:num_spins], layout[num_spins:])
            for kind, seconds in found.items():
                waits[gate_order, label, kind] = seconds
    # Pinned: a few gate times at most, as late or as soon as possible.
    assert max(v for k, v in waits.items() if k[0] == "pinned") < 0.5e-6, waits
    for label, kind in compact_long_waits:
        assert waits["compact", label, kind] > 1e-6, (label, kind, waits)


def test_heavy_hex_bundle_rejects_mismatched_specs() -> None:
    embedding = _embedding("fake_fez", 6)
    with pytest.raises(ValueError, match="same order"):
        build_heavy_hex_bundle(embedding, _embedding("fake_fez", 14).spec(), 1.0)
    with pytest.raises(ValueError, match="input_strategy"):
        build_heavy_hex_bundle(embedding, embedding.spec(), 1.0, input_strategy="purification")
    with pytest.raises(ValueError, match="gate_order"):
        build_heavy_hex_bundle(embedding, embedding.spec(), 1.0, gate_order="layered")
    with pytest.raises(ValueError, match="beta must be finite and non-negative; received True"):
        build_heavy_hex_bundle(embedding, embedding.spec(), True)
    with pytest.raises(ValueError, match="heavy_hex_embedding"):
        embedding_from_bundle(build_tfim_circuit(embedding.spec(), ITEProtocol(beta=1.0)))


@pytest.mark.parametrize(
    ("name", "num_spins", "level", "native"),
    [
        ("fake_fez", 6, 1, "cz"),
        ("fake_fez", 6, 3, "cz"),
        ("fake_fez", 14, 1, "cz"),
        ("fake_fez", 14, 3, "cz"),
        ("fake_fez", 24, 1, "cz"),
        ("fake_torino", 14, 1, "cz"),
        ("fake_sherbrooke", 6, 1, "ecr"),
        ("fake_sherbrooke", 14, 3, "ecr"),
    ],
)
def test_swap_free_compilation_preserves_layout(name, num_spins, level, native) -> None:
    backend = _backend(name)
    embedding = _embedding(name, num_spins)
    bundle = build_heavy_hex_bundle(embedding, embedding.spec(), 1.0)
    layout = list(bundle.physical_layout)
    compiled = transpile(
        add_final_measurements(bundle, "z"),
        backend=backend,
        initial_layout=layout,
        optimization_level=level,
        seed_transpiler=11,
    )
    ops = compiled.count_ops()
    assert "swap" not in ops
    assert ops[native] == 2 * embedding.num_bonds + embedding.num_spins
    coupling = set(coupling_edges_from_backend(backend))
    used = set(layout)
    for instruction in compiled.data:
        if len(instruction.qubits) == 2 and instruction.operation.name != "barrier":
            p, q = (compiled.find_bit(qubit).index for qubit in instruction.qubits)
            assert {p, q} <= used and (min(p, q), max(p, q)) in coupling
    assert compiled.layout.initial_index_layout(filter_ancillas=True) == layout
    assert compiled.layout.final_index_layout(filter_ancillas=True) == layout
    assert len(layout) == num_spins + embedding.num_bonds + len(embedding.free_field_ancillas)


def test_layout_built_for_fez_is_rejected_on_torino() -> None:
    embedding = _embedding("fake_fez", 6)
    bundle = build_heavy_hex_bundle(embedding, embedding.spec(), 1.0)
    assert check_layout_on_backend(bundle, _backend("fake_fez")) == []
    problems = check_layout_on_backend(bundle, _backend("fake_torino"))
    assert problems and all("not a coupling edge of fake_torino" in p for p in problems)
    assert check_layout_on_backend(embedding, _backend("fake_torino")) != []
    generic = build_tfim_circuit(embedding.spec(), ITEProtocol(beta=1.0))
    assert check_layout_on_backend(generic, _backend("fake_fez")) == [
        "The bundle has no physical_layout; nothing to check."
    ]


def test_an_instruction_listed_for_the_whole_device_works_on_every_qubit() -> None:
    """A Target may name ``measure`` once, without qubits; then every qubit can be measured."""

    star = [(0, 1), (0, 2), (0, 3)]
    target = Target(num_qubits=4)
    target.add_instruction(CZGate(), {pair: None for pair in star})
    simulator = SimpleNamespace(
        name="simulator", num_qubits=4, target=target, coupling_map=CouplingMap(star)
    )
    embedding = embed_honeycomb(star, 1)
    assert check_layout_on_backend(embedding, simulator) == [
        "simulator does not support measurement."
    ]
    target.add_instruction(Measure())
    assert check_layout_on_backend(embedding, simulator) == []


def _class_agreement(bundle, counts, expected) -> float:
    """Largest |measured - exact| / sigma over gauge classes (record law from any basis)."""

    classes = decode_counts(bundle, counts)["classes"].set_index("class_id")["probability"]
    shots = sum(counts.values())
    worst = 0.0
    for row in expected.itertuples():
        sigma = np.sqrt(max(row.probability * (1 - row.probability), 1e-12) / shots)
        worst = max(worst, abs(float(classes.get(row.class_id, 0.0)) - row.probability) / sigma)
    return worst


@pytest.mark.parametrize("variant", ["natural", "forced-reuse"])
def test_heavy_hex_circuit_on_aer_matches_planted_predictions(variant) -> None:
    embedding = _embedding("fake_fez", 6)
    if variant == "forced-reuse":
        embedding = _forced_reuse(embedding)
    spec = embedding.spec(compiled_bond_signs=(1, -1, 1, 1, -1, 1))
    bundle = build_heavy_hex_bundle(embedding, spec, 1.0)
    shots = 6000
    counts = {
        basis: sampled_counts(bundle, basis, shots=shots, seed=21 + SEED_STRIDE * i, backend=MPS)
        for i, basis in enumerate(("ancilla", "z", "x"))
    }
    table = planted_comparison(bundle, counts["z"], counts["x"], counts["ancilla"])
    assert table["z_score"].abs().max() < 4, table
    expected = native_class_probabilities(spec, 1.0)
    for basis in ("ancilla", "z", "x"):
        assert _class_agreement(bundle, counts[basis], expected) < 4

    # PlantedExecutor reproduces the Aer key format and statistics of this bundle.
    executor = PlantedExecutor(shots=shots, seed=8)
    for basis in ("ancilla", "z", "x"):
        planted = executor.run(bundle, basis).counts
        shapes = {(len(k), k.find(" ")) for k in planted}
        assert shapes == {(len(k), k.find(" ")) for k in counts[basis]}
        assert _class_agreement(bundle, planted, expected) < 4
    planted_z = executor.run(bundle, "z").counts
    planted_x = executor.run(bundle, "x").counts
    e_aer, s_aer = direct_energy_from_counts(bundle, counts["z"], counts["x"])
    e_planted, s_planted = direct_energy_from_counts(bundle, planted_z, planted_x)
    assert abs(e_aer - e_planted) < 4 * np.hypot(s_aer, s_planted)
    energies = conditioned_energy_from_counts(bundle, counts["z"], counts["x"])
    assert energies["direct_unconditioned_energy"] == pytest.approx(e_aer, abs=1e-12)


def test_generic_and_heavy_hex_circuits_are_statistically_identical() -> None:
    embedding = _embedding("fake_fez", 6)
    spec = embedding.spec()
    beta = 1.2
    heavy = build_heavy_hex_bundle(embedding, spec, beta)
    generic = build_tfim_circuit(spec, ITEProtocol(beta=beta))
    shots = 5000
    counts = {}
    runs = [(label, basis) for label in ("heavy", "generic") for basis in ("z", "x")]
    for k, (label, basis) in enumerate(runs):
        bundle, backend = (heavy, MPS) if label == "heavy" else (generic, STATEVECTOR)
        counts[label, basis] = sampled_counts(
            bundle, basis, shots=shots, seed=40 + SEED_STRIDE * k, backend=backend
        )
    e_h, s_h = direct_energy_from_counts(heavy, counts["heavy", "z"], counts["heavy", "x"])
    e_g, s_g = direct_energy_from_counts(generic, counts["generic", "z"], counts["generic", "x"])
    assert abs(e_h - e_g) < 4 * np.hypot(s_h, s_g)
    heavy_classes = conditioned_energy_from_counts(heavy, counts["heavy", "z"], counts["heavy", "x"])
    generic_classes = conditioned_energy_from_counts(
        generic, counts["generic", "z"], counts["generic", "x"]
    )
    merged = heavy_classes["class_energies"].merge(
        generic_classes["class_energies"], on="class_id", suffixes=("_h", "_g")
    )
    assert len(merged) == 2
    for row in merged.itertuples():
        sigma_p = np.sqrt(row.probability_h * (1 - row.probability_h) / shots * 2)
        assert abs(row.probability_h - row.probability_g) < 4 * sigma_p
        sigma_e = np.hypot(row.energy_stderr_h, row.energy_stderr_g)
        assert abs(row.energy_estimate_h - row.energy_estimate_g) < 4 * sigma_e


@pytest.mark.slow
@pytest.mark.parametrize("beta", [0.5, 1.0, 1.5])
@pytest.mark.parametrize("num_spins", [6, 14])
def test_heavy_hex_sweep_against_planted(num_spins, beta) -> None:
    embedding = _embedding("fake_fez", num_spins)
    spec = embedding.spec()
    bundle = build_heavy_hex_bundle(embedding, spec, beta)
    shots = 20000 if num_spins == 6 else 8000
    counts = {
        basis: sampled_counts(bundle, basis, shots=shots, seed=100 + SEED_STRIDE * i, backend=MPS)
        for i, basis in enumerate(("ancilla", "z", "x"))
    }
    table = planted_comparison(bundle, counts["z"], counts["x"], counts["ancilla"])
    assert table["z_score"].abs().max() < 4.5, table
    assert _class_agreement(bundle, counts["ancilla"], native_class_probabilities(spec, beta)) < 4.5


@pytest.mark.slow
def test_24_spin_patch_with_a_ten_cycle_against_planted() -> None:
    """The 65-qubit patch on Aer MPS (the default simulator raises Aer's advertised 63-qubit cap).

    Broken couplers on the FakeFez snapshot cut one bond inside this patch, so
    one basis cycle is a 10-cycle (flux tanh^10) next to four hexagons.
    """

    embedding = _embedding("fake_fez", 24)
    assert (embedding.num_qubits, embedding.cycle_rank, embedding.is_dynamic) == (65, 5, True)
    assert sorted(len(cycle) for cycle in embedding.cycles) == [6, 6, 6, 6, 10]
    spec = embedding.spec()
    bundle = build_heavy_hex_bundle(embedding, spec, 1.0)
    shots = 4000
    counts = {
        basis: sampled_counts(bundle, basis, shots=shots, seed=300 + SEED_STRIDE * i)
        for i, basis in enumerate(("ancilla", "z", "x"))
    }
    table = planted_comparison(bundle, counts["z"], counts["x"], counts["ancilla"])
    assert len(table) == spec.num_terms + embedding.cycle_rank + 1
    assert table["z_score"].abs().max() < 4.5, table
    assert _class_agreement(bundle, counts["ancilla"], native_class_probabilities(spec, 1.0)) < 4.5


def _exact_bit_table(bundle, basis: str) -> tuple[np.ndarray, np.ndarray]:
    """(signs, probabilities) over all outcomes; columns: record bits, then system bits."""

    probabilities = exact_probability_dict(bundle, basis)
    keys = np.fromiter(probabilities, dtype=np.int64)
    width = bundle.layout.num_record_bits + (bundle.spec.num_system_qubits if basis != "ancilla" else 0)
    bits = (keys[:, None] >> np.arange(width)[None, :]) & 1
    return 1 - 2 * bits, np.fromiter(probabilities.values(), dtype=float)


@pytest.mark.parametrize("mode", ["zero", "basis"])
def test_static_inputs_reproduce_the_planted_model_exactly(mode) -> None:
    embedding = _embedding("fake_fez", 6)
    bits = tuple(int(b) for b in np.random.default_rng(7).integers(0, 2, 6)) if mode == "basis" else None
    spec = embedding.spec(compiled_bond_signs=(1, -1, 1, 1, -1, 1))
    beta = 1.3
    bundle = build_heavy_hex_bundle(embedding, spec, beta, input_strategy=mode, basis_bits=bits)
    assert (bundle.protocol.input_mode, bundle.protocol.basis_bits) == (mode, bits)
    assert bundle.circuit.metadata["basis_bits"] == (None if bits is None else list(bits))

    predictions = per_term_predictions(spec, beta, input_bits=bits or (0,) * 6)
    n_bonds = spec.num_bond_terms
    z_signs, z_p = _exact_bit_table(bundle, "z")
    x_signs, x_p = _exact_bit_table(bundle, "x")
    record_z, system_z = z_signs[:, : spec.num_terms], z_signs[:, spec.num_terms :]
    measured = [
        z_p @ (record_z[:, b] * system_z[:, u] * system_z[:, v]) for b, (u, v) in enumerate(spec.lattice.edges)
    ] + [x_p @ (x_signs[:, n_bonds + v] * x_signs[:, spec.num_terms + v]) for v in range(6)]
    np.testing.assert_allclose(measured, predictions["expected"], atol=1e-9)
    np.testing.assert_allclose(z_p @ record_z, predictions["record_mean"], atol=1e-9)
    coefficients = np.array([term.signed_coefficient for term in spec.terms])
    assert coefficients @ np.array(measured) == pytest.approx(native_energy(spec, beta), abs=1e-9)

    a_signs, a_p = _exact_bit_table(bundle, "ancilla")
    effective = a_signs[:, :n_bonds] * np.array(spec.compiled_bond_signs)
    fluxes = [a_p @ np.prod(effective[:, list(cycle)], axis=1) for cycle in spec.lattice.cycle_basis]
    np.testing.assert_allclose(fluxes, cycle_flux_expectations(spec, beta), atol=1e-9)
    classes = exact_class_probabilities(bundle)["classes"].set_index("class_id")["probability"]
    expected = native_class_probabilities(spec, beta).set_index("class_id")["probability"]
    np.testing.assert_allclose(classes.reindex(expected.index), expected, atol=1e-9)

    # PlantedExecutor samples the same input (record means included).
    counts = PlantedExecutor(shots=4000, seed=3).run(bundle, "ancilla").counts
    bits = np.array([displayed_bits_little_endian(key, spec.num_terms) for key in counts])
    weights = np.fromiter(counts.values(), dtype=float)
    means = weights @ (1 - 2 * bits) / weights.sum()
    assert np.all(np.abs(means - predictions["record_mean"]) < 5 / np.sqrt(4000))


def test_static_input_structure_and_validation() -> None:
    embedding = _embedding("fake_fez", 6)
    spec = embedding.spec()
    zero = build_heavy_hex_bundle(embedding, spec, 1.0, input_strategy="zero")
    for basis in ("ancilla", "z", "x"):
        measured = add_final_measurements(zero, basis)
        assert not is_dynamic_circuit(measured), basis
        assert "reset" not in measured.count_ops()
    assert zero.circuit.count_ops()["measure"] == spec.num_terms
    assert is_dynamic_circuit(add_final_measurements(build_heavy_hex_bundle(embedding, spec, 1.0), "z"))
    reuse = _forced_reuse(embedding)
    assert is_dynamic_circuit(
        add_final_measurements(build_heavy_hex_bundle(reuse, reuse.spec(), 1.0, "zero"), "z")
    )
    bits = (1, 0, 0, 1, 1, 0)
    basis = build_heavy_hex_bundle(embedding, spec, 1.0, "basis", basis_bits=bits)
    assert [basis.circuit.find_bit(i.qubits[0]).index for i in basis.circuit.data[:3]] == [0, 3, 4]
    assert all(i.operation.name == "x" for i in basis.circuit.data[:3])
    p = basis.protocol
    rebuilt = build_heavy_hex_bundle(
        embedding_from_bundle(basis), basis.spec, p.beta, input_strategy=p.input_mode, basis_bits=p.basis_bits
    )
    assert rebuilt.circuit == basis.circuit
    with pytest.raises(ValueError, match="needs basis_bits"):
        build_heavy_hex_bundle(embedding, spec, 1.0, "basis")
    with pytest.raises(ValueError, match="only with input_strategy='basis'"):
        build_heavy_hex_bundle(embedding, spec, 1.0, "zero", basis_bits=bits)
    with pytest.raises(ValueError, match="6 values"):
        build_heavy_hex_bundle(embedding, spec, 1.0, "basis", basis_bits=(1, 0))


_TWO_SPINS = {
    "spin_qubits": (0, 1),
    "edges": ((0, 1),),
    "bond_ancillas": (5,),
    "field_ancillas": (6, None),
    "field_reuse_bonds": (None, 0),
    "cycles": (),
}


@pytest.mark.parametrize(
    ("changes", "message"),
    [
        ({"spin_qubits": (), "edges": ((1, 0),)}, "An embedding needs at least one spin."),
        ({"bond_ancillas": (), "edges": ((1, 0),)}, "bond_ancillas must contain one qubit per edge."),
        (
            {"edges": ((1, 0),), "field_ancillas": (6,)},
            "field_ancillas and field_reuse_bonds need one entry per spin.",
        ),
        ({"edges": ((1, 0),), "bond_ancillas": (1,)}, "Edge (1, 0) must satisfy 0 <= u < v < 2."),
        (
            {"edges": ((0, 1), (0, 1)), "bond_ancillas": (5, 1)},
            "edges must be distinct.",
        ),
        (
            {"bond_ancillas": (1,), "field_ancillas": (6, 6)},
            "Spins, bond ancillas and field ancillas must be distinct qubits.",
        ),
        (
            {"field_ancillas": (6, 7), "field_reuse_bonds": (None, 3)},
            "Spin 1 needs exactly one of a field ancilla or a reused bond.",
        ),
        (
            {"field_reuse_bonds": (None, 3), "cycles": ((0,),)},
            "Spin 1 reuses bond 3, which is not incident to it.",
        ),
    ],
    ids=["no-spins", "bonds", "fields", "edge", "distinct-edges", "qubits", "field", "reuse"],
)
def test_honeycomb_embedding_reports_the_first_problem_sizes_first(changes, message) -> None:
    """Each case also breaks a check that comes later, which must not be reported."""

    assert HoneycombEmbedding(**_TWO_SPINS).num_qubits == 4
    with pytest.raises(ValueError) as error:
        HoneycombEmbedding(**{**_TWO_SPINS, **changes})
    assert str(error.value) == message
