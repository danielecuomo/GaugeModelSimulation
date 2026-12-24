"""GraphLattice, lattice descriptions and TFIMSpec on general graphs."""

from __future__ import annotations

from itertools import product
import json

import numpy as np
import pytest

from gauge_simulation import ITEProtocol, TFIMSpec
from gauge_simulation.circuits import (
    CircuitBundle,
    add_final_measurements,
    build_tfim_circuit,
    bundle_resource_row,
    circuit_resource_row,
)
from gauge_simulation.topology import (
    HONEYCOMB_SHAPES,
    GraphLattice,
    RectangularLattice,
    complete_cycle_basis,
    edge_cycle_from_walk,
    fundamental_cycle_basis,
    honeycomb_patch,
    lattice_from_description,
)


def _gf2_rank(masks: list[int]) -> int:
    pivots: dict[int, int] = {}
    for mask in masks:
        while mask:
            top = mask.bit_length() - 1
            if top not in pivots:
                pivots[top] = mask
                break
            mask ^= pivots[top]
    return len(pivots)


def _assert_valid_basis(lattice) -> None:
    masks = []
    for cycle in lattice.cycle_basis:
        degree = [0] * lattice.num_vertices
        for index in cycle:
            u, v = lattice.edges[index]
            degree[u] += 1
            degree[v] += 1
        assert all(value % 2 == 0 for value in degree)
        masks.append(sum(1 << index for index in cycle))
    assert _gf2_rank(masks) == len(masks) == lattice.num_edges - lattice.num_vertices + 1


def test_graph_lattice_normalises_edges_and_builds_fundamental_basis() -> None:
    # Square 0-1-2-3 with diagonal 0-2; edges given unnormalised.
    lattice = GraphLattice(4, [(1, 0), (1, 2), (3, 2), (3, 0), (2, 0)])
    assert lattice.edges == ((0, 1), (1, 2), (2, 3), (0, 3), (0, 2))
    assert lattice.edge_list == lattice.edges
    assert lattice.vertices == (0, 1, 2, 3)
    assert lattice.boundary == "graph"
    assert lattice.label == "graph-4"
    assert lattice.cycle_rank == 2 and lattice.num_classes == 4
    assert lattice.cycle_labels == ("c0", "c1")
    assert lattice.plaquettes == lattice.cycle_basis == lattice.cycles
    # BFS tree from 0: edges 0 (0-1), 3 (0-3), 4 (0-2); non-tree edges 1, 2.
    assert lattice.cycle_basis == ((1, 4, 0), (2, 3, 4))
    assert lattice.format_fluxes((1, -1)) == "c0=+ c1=-"
    assert lattice.cycle_fluxes((1, -1, 1, 1, 1)) == (-1, 1)
    assert lattice.class_id((1, -1, 1, 1, 1)) == 1
    assert lattice.class_id((1, 1, -1, 1, 1)) == 2
    assert lattice.cycle_vertices(0) == (0, 1, 2)
    _assert_valid_basis(lattice)


def test_tree_has_no_cycles_and_single_site_is_allowed() -> None:
    path = GraphLattice(3, [(0, 1), (1, 2)], name="path")
    assert path.cycle_basis == () and path.num_classes == 1
    assert path.format_fluxes(()) == "no cycles"
    assert path.class_id((1, -1)) == 0
    single = GraphLattice(1, [])
    assert single.num_edges == 0 and single.cycle_rank == 0


@pytest.mark.parametrize(
    ("num_sites", "edges", "message"),
    [
        (3, [(0, 0), (1, 2)], "self-loop"),
        (3, [(0, 1), (1, 0), (1, 2)], "duplicates"),
        (3, [(0, 1), (1, 3)], "outside"),
        (4, [(0, 1), (2, 3)], "connected"),
        (3, [(0, 1, 2)], "pair"),
        (0, [], "positive"),
    ],
)
def test_graph_lattice_rejects_invalid_graphs(num_sites, edges, message) -> None:
    with pytest.raises(ValueError, match=message):
        GraphLattice(num_sites, edges)


def test_graph_lattice_validates_user_cycles() -> None:
    edges = [(0, 1), (1, 2), (2, 3), (0, 3), (0, 2)]
    square = (0, 1, 2, 3)
    left, right = (0, 1, 4), (2, 3, 4)
    assert GraphLattice(4, edges, cycles=[square, left]).cycle_basis == (square, left)
    with pytest.raises(ValueError, match="odd degree"):
        GraphLattice(4, edges, cycles=[(0, 1), left])
    with pytest.raises(ValueError, match="combination"):
        GraphLattice(4, edges, cycles=[left, right, square])
    with pytest.raises(ValueError, match="exactly E - V \\+ 1 = 2"):
        GraphLattice(4, edges, cycles=[left])
    with pytest.raises(ValueError, match="outside"):
        GraphLattice(4, edges, cycles=[left, (2, 3, 7)])
    with pytest.raises(ValueError, match="repeats"):
        GraphLattice(4, edges, cycles=[left, (2, 3, 4, 4)])
    with pytest.raises(ValueError, match="whitespace"):
        GraphLattice(4, edges, name="my graph")


def test_edge_cycle_from_walk() -> None:
    edges = [(0, 1), (1, 2), (2, 3), (0, 3), (0, 2)]
    assert edge_cycle_from_walk(edges, (0, 1, 2, 3)) == (0, 1, 2, 3)
    assert edge_cycle_from_walk(edges, (0, 1, 2, 3, 0)) == (0, 1, 2, 3)
    assert edge_cycle_from_walk(edges, (2, 0, 1)) == (4, 0, 1)
    lattice = GraphLattice(4, edges, cycles=[(0, 1, 2, 3), edge_cycle_from_walk(edges, (0, 2, 3))])
    assert lattice.cycle_from_walk((3, 2, 0)) == (2, 4, 3)
    with pytest.raises(ValueError, match="not an edge"):
        edge_cycle_from_walk(edges, (0, 1, 3))
    with pytest.raises(ValueError, match="at least three"):
        edge_cycle_from_walk(edges, (0, 1, 0))


def test_graph_lattice_reproduces_rectangular_classification() -> None:
    rectangular = RectangularLattice(2, 3)
    same_basis = GraphLattice(
        rectangular.num_vertices, rectangular.edges, cycles=rectangular.cycle_basis
    )
    fundamental = GraphLattice(rectangular.num_vertices, rectangular.edges)
    _assert_valid_basis(fundamental)
    relabel: dict[int, int] = {}
    for signs in product((1, -1), repeat=rectangular.num_edges):
        assert same_basis.cycle_fluxes(signs) == rectangular.cycle_fluxes(signs)
        assert same_basis.class_id(signs) == rectangular.class_id(signs)
        # A different basis only relabels the classes: the partition is equal.
        target = fundamental.class_id(signs)
        assert relabel.setdefault(rectangular.class_id(signs), target) == target
    assert sorted(relabel.values()) == list(range(rectangular.num_classes))


def test_find_vertex_gauge_on_graph() -> None:
    lattice = honeycomb_patch("row3")
    rng = np.random.default_rng(7)
    source = tuple(int(x) for x in rng.choice((-1, 1), size=lattice.num_edges))
    gauge = tuple(int(x) for x in rng.choice((-1, 1), size=lattice.num_vertices))
    target = tuple(
        gauge[u] * sign * gauge[v] for sign, (u, v) in zip(source, lattice.edges)
    )
    found = lattice.find_vertex_gauge(source, target)
    assert tuple(found[u] * s * found[v] for s, (u, v) in zip(source, lattice.edges)) == target
    flipped = (-target[0], *target[1:])
    with pytest.raises(ValueError, match="not gauge equivalent"):
        lattice.find_vertex_gauge(source, flipped)


@pytest.mark.parametrize(
    ("shape", "sites", "bonds", "cycles"),
    [
        ("hexagon", 6, 6, 1),
        ("row2", 10, 11, 2),
        ("row3", 14, 16, 3),
        ("triangle3", 13, 15, 3),
        ("rhombus4", 16, 19, 4),
        ("staircase6", 24, 29, 6),
        ("flower7", 24, 30, 7),
    ],
)
def test_honeycomb_patches(shape, sites, bonds, cycles) -> None:
    lattice = honeycomb_patch(shape)
    assert (lattice.num_vertices, lattice.num_edges, lattice.cycle_rank) == (sites, bonds, cycles)
    assert lattice.label == f"honeycomb-{sites}"
    assert len(HONEYCOMB_SHAPES[shape]) == cycles
    degree = [0] * sites
    for u, v in lattice.edges:
        degree[u] += 1
        degree[v] += 1
    assert max(degree) <= 3 and min(degree) >= 2
    for k in range(cycles):
        # Every basis cycle is a hexagon: six edges, six vertices of degree two.
        assert len(lattice.cycle_basis[k]) == 6
        assert len(lattice.cycle_vertices(k)) == 6
    # Honeycomb patches are bipartite.
    colour = {0: 0}
    stack = [0]
    while stack:
        u = stack.pop()
        for a, b in lattice.edges:
            if u in (a, b):
                w = b if a == u else a
                if w not in colour:
                    colour[w] = 1 - colour[u]
                    stack.append(w)
                assert colour[w] != colour[u]
    _assert_valid_basis(lattice)


def test_honeycomb_patch_rejects_holes_and_unknown_shapes() -> None:
    ring = tuple(q_r for q_r in HONEYCOMB_SHAPES["flower7"] if q_r != (0, 0))
    with pytest.raises(ValueError, match="E - V \\+ 1 = 7"):
        honeycomb_patch(ring)
    with pytest.raises(ValueError, match="Unknown honeycomb shape"):
        honeycomb_patch("pentagon")


def test_complete_cycle_basis_prefers_given_cycles() -> None:
    lattice = honeycomb_patch("rhombus4")
    preferred = (lattice.cycle_basis[2], (0, 1), lattice.cycle_basis[2])
    basis = complete_cycle_basis(lattice.num_vertices, lattice.edges, preferred)
    assert basis[0] == lattice.cycle_basis[2]
    assert len(basis) == 4
    GraphLattice(lattice.num_vertices, lattice.edges, cycles=basis)
    # Non-tree edge (2, 3) first, then the tree path 3 -> 0 -> 1 -> 2 (walk order).
    assert fundamental_cycle_basis(4, ((0, 1), (1, 2), (2, 3), (0, 3))) == ((2, 3, 0, 1),)


@pytest.mark.parametrize(
    "lattice",
    [
        RectangularLattice(2, 3),
        RectangularLattice(3, 3, boundary="periodic"),
        honeycomb_patch("staircase6"),
        GraphLattice(4, [(0, 1), (1, 2), (2, 3), (0, 3), (0, 2)], name="kite"),
    ],
    ids=lambda lattice: lattice.label,
)
def test_lattice_description_round_trip(lattice) -> None:
    description = json.loads(json.dumps(lattice.describe()))
    assert lattice_from_description(description) == lattice
    assert description["kind"] in {"rectangular", "graph"}


def test_lattice_description_errors_and_labels() -> None:
    assert RectangularLattice(2, 2).label == "2x2"
    assert RectangularLattice(2, 2).describe() == {
        "kind": "rectangular",
        "rows": 2,
        "cols": 2,
        "boundary": "open",
    }
    with pytest.raises(ValueError, match="Unknown lattice kind"):
        lattice_from_description({"kind": "kagome"})
    with pytest.raises(ValueError, match="missing key 'edges'"):
        lattice_from_description({"kind": "graph", "num_sites": 3})


def test_tfim_spec_on_graph_and_exact_description_round_trip() -> None:
    lattice = honeycomb_patch("row3")
    gamma = np.linspace(0.2, 1.1, lattice.num_edges)
    eta = np.full(lattice.num_vertices, 0.1) + 1e-17 * np.arange(lattice.num_vertices)
    compiled = [(-1) ** index for index in range(lattice.num_edges)]
    spec = TFIMSpec.from_lattice(lattice, gamma=gamma, eta=eta, compiled_bond_signs=compiled)
    assert [term.kind for term in spec.terms] == ["ZZ"] * 16 + ["X"] * 14
    assert spec.terms[3].sites == lattice.edges[3]
    assert spec.terms[3].signed_coefficient == pytest.approx(-gamma[3])
    assert spec.terms[16 + 5].sites == (5,)
    restored = TFIMSpec.from_description(json.loads(json.dumps(spec.describe())))
    assert restored == spec
    assert restored.gamma == spec.gamma and restored.eta == spec.eta

    by_graph = TFIMSpec.from_graph(
        lattice.num_vertices,
        lattice.edges,
        cycles=lattice.cycle_basis,
        name="honeycomb",
        gamma=gamma,
        eta=eta,
        compiled_bond_signs=compiled,
    )
    assert by_graph == spec
    rectangular = TFIMSpec.rectangular(2, 3, gamma=0.3, eta=0.7)
    assert rectangular == TFIMSpec.from_lattice(RectangularLattice(2, 3), gamma=0.3, eta=0.7)
    assert TFIMSpec.from_description(json.loads(json.dumps(rectangular.describe()))) == rectangular
    with pytest.raises(ValueError, match="missing keys"):
        TFIMSpec.from_description({"lattice": lattice.describe()})


@pytest.mark.parametrize("coupling", ["gamma", "eta"])
@pytest.mark.parametrize("value", [float("nan"), float("inf")])
def test_couplings_must_be_finite(coupling, value) -> None:
    with pytest.raises(ValueError, match="gamma and eta must be finite"):
        TFIMSpec.rectangular(1, 2, **{coupling: value})


def test_generic_circuit_on_graph_matches_rectangular() -> None:
    rectangular = TFIMSpec.rectangular(2, 2, gamma=0.4, eta=0.6, compiled_bond_signs=(1, -1, 1, 1))
    graph = TFIMSpec.from_graph(
        4, rectangular.lattice.edges, gamma=0.4, eta=0.6, compiled_bond_signs=(1, -1, 1, 1)
    )
    protocol = ITEProtocol(beta=0.9)
    assert build_tfim_circuit(graph, protocol).circuit == build_tfim_circuit(
        rectangular, protocol
    ).circuit

    row = circuit_resource_row(rectangular, protocol)
    assert row == {
        "lattice": "2x2",
        "boundary": "open",
        "system_qubits": 4,
        "bond_terms": 4,
        "field_terms": 4,
        "cycle_rank": 1,
        "gauge_classes": 2,
        "architecture": "coherent_reuse",
        "steps": 1,
        "input_mode": "purification",
        "record_bits": 8,
        "total_circuit_qubits": 16,
        "dense_statevector_GiB": 16 * 2**16 / 2**30,
        "dense_statevector_log2_amplitudes": 16,
    }
    hexagon = TFIMSpec.from_lattice(honeycomb_patch("hexagon"))
    graph_row = bundle_resource_row(build_tfim_circuit(hexagon, protocol))
    assert graph_row["lattice"] == "honeycomb-6" and graph_row["boundary"] == "graph"
    assert graph_row["kind"] == "generic" and graph_row["multi_qubit_operations"] == 12 + 6
    assert graph_row["total_circuit_qubits"] == 6 + 12 + 6


def test_bundle_fields_and_final_measurement_registers() -> None:
    spec = TFIMSpec.from_lattice(honeycomb_patch("hexagon"))
    coherent = build_tfim_circuit(spec, ITEProtocol(beta=0.5))
    assert (coherent.kind, coherent.physical_layout, coherent.layout_backend) == (
        "generic",
        None,
        None,
    )
    assert [r.name for r in add_final_measurements(coherent, "z").cregs] == ["measurement"]
    dynamic = build_tfim_circuit(
        spec, ITEProtocol(beta=0.5, architecture="measure_reset_trajectory")
    )
    assert [r.name for r in add_final_measurements(dynamic, "x").cregs] == ["record", "system"]
    assert [r.name for r in add_final_measurements(dynamic, "ancilla").cregs] == ["record"]
    with pytest.raises(ValueError, match="kind"):
        CircuitBundle(coherent.circuit, spec, coherent.protocol, coherent.layout, kind="ionq")
    with pytest.raises(ValueError, match="physical_layout"):
        CircuitBundle(
            coherent.circuit, spec, coherent.protocol, coherent.layout, physical_layout=(0, 1)
        )
    with pytest.raises(ValueError, match="layout-specific"):
        build_tfim_circuit(spec, ITEProtocol(beta=0.5, input_mode="measure_plus"))
