"""Honeycomb patch data model and graph search on heavy-hex coupling maps."""

from __future__ import annotations

from collections import deque
from dataclasses import dataclass
import math
from statistics import median
from typing import TYPE_CHECKING, Any, Iterable, Mapping, Sequence
import warnings

from .._compat import PatchPoints
from ..models import TFIMSpec
from ..topology import GraphLattice, complete_cycle_basis, edge_cycle_from_walk
from .target import (
    PhysicalEdge,
    _backend_name,
    _looks_like_backend,
    coupling_edges_from_backend,
    faulty_components,
    qubit_error_scores,
)

# Replaceable as ``heavy_hex.faulty_components`` (the module before the refactor) or here.
_patch_points = PatchPoints(__name__, faulty_components)

if TYPE_CHECKING:
    from ..circuits import CircuitBundle

EMBEDDING_FORMAT = "heavy_hex_embedding/v1"
OBJECTIVES = ("cycles",)


def _validate_embedding(
    spins: tuple[int, ...],
    edges: tuple[tuple[int, int], ...],
    bonds: tuple[int, ...],
    fields: tuple[int | None, ...],
    reuse: tuple[int | None, ...],
) -> None:
    """Raise ``ValueError`` for the first problem, sizes before contents."""

    n = len(spins)
    if n == 0:
        raise ValueError("An embedding needs at least one spin.")
    if len(bonds) != len(edges):
        raise ValueError("bond_ancillas must contain one qubit per edge.")
    if len(fields) != n or len(reuse) != n:
        raise ValueError("field_ancillas and field_reuse_bonds need one entry per spin.")
    for u, v in edges:
        if not 0 <= u < v < n:
            raise ValueError(f"Edge {(u, v)} must satisfy 0 <= u < v < {n}.")
    if len(set(edges)) != len(edges):
        raise ValueError("edges must be distinct.")
    physical = [*spins, *bonds, *(q for q in fields if q is not None)]
    if len(set(physical)) != len(physical) or any(q < 0 for q in physical):
        raise ValueError("Spins, bond ancillas and field ancillas must be distinct qubits.")
    for spin, (field_qubit, bond) in enumerate(zip(fields, reuse)):
        if (field_qubit is None) == (bond is None):
            raise ValueError(
                f"Spin {spin} needs exactly one of a field ancilla or a reused bond."
            )
        if bond is not None and (not 0 <= bond < len(edges) or spin not in edges[bond]):
            raise ValueError(f"Spin {spin} reuses bond {bond}, which is not incident to it.")


@dataclass(frozen=True)
class HoneycombEmbedding:
    """A honeycomb patch placed on a heavy-hex device.

    Spins are indexed ``0 .. n-1`` in increasing physical-qubit order.
    ``edges`` (spin-index pairs, ``u < v``, sorted) is the bond order of
    :meth:`lattice` and of every spec built with :meth:`spec`;
    ``bond_ancillas[b]`` is the physical ancilla of ``edges[b]``.
    ``field_ancillas[v]`` is the free physical neighbour hosting the field term
    of spin ``v``, or ``None`` when the field reuses the ancilla of bond
    ``field_reuse_bonds[v]`` (incident to ``v``); ``cycles`` are edge-index
    tuples (the patch faces, hexagons first, completed to a basis if necessary).
    """

    spin_qubits: tuple[int, ...]
    edges: tuple[tuple[int, int], ...]
    bond_ancillas: tuple[int, ...]
    field_ancillas: tuple[int | None, ...]
    field_reuse_bonds: tuple[int | None, ...]
    cycles: tuple[tuple[int, ...], ...]
    backend_name: str | None = None
    objective: str = "cycles"
    error_score: float | None = None

    def __post_init__(self) -> None:
        spins = tuple(int(q) for q in self.spin_qubits)
        edges = tuple((int(u), int(v)) for u, v in self.edges)
        bonds = tuple(int(q) for q in self.bond_ancillas)
        fields = tuple(None if q is None else int(q) for q in self.field_ancillas)
        reuse = tuple(None if b is None else int(b) for b in self.field_reuse_bonds)
        cycles = tuple(tuple(int(index) for index in cycle) for cycle in self.cycles)
        _validate_embedding(spins, edges, bonds, fields, reuse)
        object.__setattr__(self, "spin_qubits", spins)
        object.__setattr__(self, "edges", edges)
        object.__setattr__(self, "bond_ancillas", bonds)
        object.__setattr__(self, "field_ancillas", fields)
        object.__setattr__(self, "field_reuse_bonds", reuse)
        object.__setattr__(self, "cycles", cycles)
        if self.error_score is not None:
            object.__setattr__(self, "error_score", float(self.error_score))
        # Validates connectivity and the cycle basis.
        self.lattice()

    @property
    def num_spins(self) -> int:
        return len(self.spin_qubits)

    @property
    def num_bonds(self) -> int:
        return len(self.edges)

    @property
    def cycle_rank(self) -> int:
        return len(self.cycles)

    @property
    def free_field_ancillas(self) -> tuple[int, ...]:
        return tuple(q for q in self.field_ancillas if q is not None)

    @property
    def physical_qubits(self) -> tuple[int, ...]:
        """Device qubit of each logical qubit: spins, bond ancillas, free field ancillas."""

        return (*self.spin_qubits, *self.bond_ancillas, *self.free_field_ancillas)

    @property
    def num_qubits(self) -> int:
        return len(self.physical_qubits)

    @property
    def num_two_qubit_gates(self) -> int:
        return 2 * self.num_bonds + self.num_spins

    @property
    def is_dynamic(self) -> bool:
        """True when some field term reuses a bond ancilla (mid-circuit reset)."""

        return any(bond is not None for bond in self.field_reuse_bonds)

    @property
    def field_qubits(self) -> tuple[int, ...]:
        """Physical qubit hosting each field term (free or reused bond ancilla)."""

        return tuple(
            self.bond_ancillas[bond] if field_qubit is None else field_qubit
            for field_qubit, bond in zip(self.field_ancillas, self.field_reuse_bonds)
        )

    def logical_field_qubits(self) -> tuple[int, ...]:
        """Logical qubit hosting each field term."""

        n, num_bonds = self.num_spins, self.num_bonds
        output = []
        free_index = 0
        for field_qubit, bond in zip(self.field_ancillas, self.field_reuse_bonds):
            if field_qubit is None:
                output.append(n + int(bond))
            else:
                output.append(n + num_bonds + free_index)
                free_index += 1
        return tuple(output)

    def interaction_edges(self) -> tuple[PhysicalEdge, ...]:
        """Physical (ancilla, spin) pairs of every two-qubit gate, bonds first."""

        pairs = []
        for (u, v), ancilla in zip(self.edges, self.bond_ancillas):
            pairs.append((ancilla, self.spin_qubits[u]))
            pairs.append((ancilla, self.spin_qubits[v]))
        for spin, field_qubit in zip(self.spin_qubits, self.field_qubits):
            pairs.append((field_qubit, spin))
        return tuple(pairs)

    def lattice(self, name: str = "honeycomb") -> GraphLattice:
        """The patch as a :class:`GraphLattice` (label ``"<name>-<num_spins>"``)."""

        return GraphLattice(self.num_spins, self.edges, cycles=self.cycles, name=name)

    def spec(
        self,
        gamma: float | Sequence[float] = math.pi / 4,
        eta: float | Sequence[float] = math.pi / 4,
        compiled_bond_signs: Sequence[int] | None = None,
    ) -> TFIMSpec:
        """TFIM spec on :meth:`lattice`, ready for :func:`build_heavy_hex_bundle`."""

        return TFIMSpec.from_lattice(
            self.lattice(), gamma=gamma, eta=eta, compiled_bond_signs=compiled_bond_signs
        )

    def summary(self) -> dict[str, Any]:
        """Compact JSON-friendly resource summary."""

        return {
            "backend": self.backend_name,
            "spins": self.num_spins,
            "bonds": self.num_bonds,
            "cycle_rank": self.cycle_rank,
            "qubits": self.num_qubits,
            "free_field_ancillas": len(self.free_field_ancillas),
            "reused_bond_ancillas": sum(bond is not None for bond in self.field_reuse_bonds),
            "two_qubit_gates": self.num_two_qubit_gates,
            "dynamic": self.is_dynamic,
            "error_score": self.error_score,
        }

    def to_dict(self) -> dict[str, Any]:
        """JSON-serialisable form; :meth:`from_dict` inverts it exactly."""

        return {
            "format": EMBEDDING_FORMAT,
            "spin_qubits": list(self.spin_qubits),
            "edges": [list(edge) for edge in self.edges],
            "bond_ancillas": list(self.bond_ancillas),
            "field_ancillas": list(self.field_ancillas),
            "field_reuse_bonds": list(self.field_reuse_bonds),
            "cycles": [list(cycle) for cycle in self.cycles],
            "backend_name": self.backend_name,
            "objective": self.objective,
            "error_score": self.error_score,
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> "HoneycombEmbedding":
        if data.get("format", EMBEDDING_FORMAT) != EMBEDDING_FORMAT:
            raise ValueError(
                f"Unsupported embedding format {data.get('format')!r}; expected {EMBEDDING_FORMAT!r}."
            )
        try:
            return cls(
                spin_qubits=tuple(data["spin_qubits"]),
                edges=tuple(tuple(edge) for edge in data["edges"]),
                bond_ancillas=tuple(data["bond_ancillas"]),
                field_ancillas=tuple(data["field_ancillas"]),
                field_reuse_bonds=tuple(data["field_reuse_bonds"]),
                cycles=tuple(tuple(cycle) for cycle in data["cycles"]),
                backend_name=data.get("backend_name"),
                objective=data.get("objective", "cycles"),
                error_score=data.get("error_score"),
            )
        except KeyError as exc:
            raise ValueError(f"Embedding description is missing key {exc.args[0]!r}.") from exc

    # Method form of the heavy-hex workflow; each method calls the module function.

    @classmethod
    def from_backend(
        cls,
        backend: Any,
        num_spins: int,
        *,
        calibration: bool = True,
        exclude: Iterable[int] = (),
        objective: str = "cycles",
        backend_name: str | None = None,
        max_clusters: int = 100_000,
        faulty_couplers: Iterable[tuple[int, int]] | None = None,
    ) -> HoneycombEmbedding:
        """Embed a ``num_spins`` patch on ``backend``; see :func:`embed_honeycomb`."""

        errors = qubit_error_scores(backend) if calibration else None
        return embed_honeycomb(
            backend,
            num_spins,
            qubit_error=errors,
            exclude=exclude,
            objective=objective,
            backend_name=backend_name,
            max_clusters=max_clusters,
            faulty_couplers=faulty_couplers,
        )

    def bundle(
        self,
        beta: float,
        *,
        spec: TFIMSpec | None = None,
        gamma: float | Sequence[float] = math.pi / 4,
        eta: float | Sequence[float] = math.pi / 4,
        compiled_bond_signs: Sequence[int] | None = None,
        input_strategy: str = "measure_plus",
        basis_bits: Sequence[int] | None = None,
        gate_order: str = "pinned",
    ) -> CircuitBundle:
        """Build a SWAP-free heavy-hex bundle; see :func:`build_heavy_hex_bundle`."""

        resolved = (
            spec
            if spec is not None
            else self.spec(gamma=gamma, eta=eta, compiled_bond_signs=compiled_bond_signs)
        )
        from .circuit import build_heavy_hex_bundle

        return build_heavy_hex_bundle(
            self,
            resolved,
            beta,
            input_strategy=input_strategy,
            basis_bits=basis_bits,
            gate_order=gate_order,
        )

    def check_on(self, backend: Any) -> list[str]:
        """Reasons this patch cannot run SWAP-free on ``backend``; see :func:`check_layout_on_backend`."""

        from .layout import check_layout_on_backend

        return check_layout_on_backend(self, backend)

    def _repr_html_(self) -> str:
        from ..display import embedding_html

        return embedding_html(self)


#: Longest face used to seed the patch search: a hexagon (6) or two hexagons
#: merged by one missing bond (10), e.g. a bridge with a broken coupler.
MAX_FACE_LENGTH = 10


def _faces(
    spin_adjacency: Mapping[int, set[int]],
    max_length: int = MAX_FACE_LENGTH,
) -> list[tuple[int, ...]]:
    """Chordless cycles of the spin graph with at most ``max_length`` spins.

    Each cycle is in cyclic order, starting at its smallest spin; the list is
    sorted by length, then by the sorted spins, so hexagons come first. On an
    intact honeycomb these are exactly the hexagons (every longer cycle has a
    chord); a missing bond merges its two hexagons into a chordless 10-cycle.
    """

    found: dict[frozenset[int], tuple[int, ...]] = {}
    for start in sorted(spin_adjacency):
        stack: list[tuple[int, ...]] = [(start,)]
        while stack:
            path = stack.pop()
            last = path[-1]
            inner = path[1:-1]
            for neighbour in sorted(spin_adjacency[last], reverse=True):
                if neighbour <= start or neighbour in path:
                    continue
                # A chord would join ``neighbour`` to a spin of the path other than its end.
                if any(spin in spin_adjacency[neighbour] for spin in inner):
                    continue
                if len(path) >= 2 and start in spin_adjacency[neighbour]:
                    found.setdefault(frozenset(path) | {neighbour}, (*path, neighbour))
                elif len(path) + 1 < max_length:
                    stack.append((*path, neighbour))
    return [
        found[key] for key in sorted(found, key=lambda key: (len(key), tuple(sorted(key))))
    ]


def _cycle_edges(cycle: Sequence[int]) -> frozenset[PhysicalEdge]:
    return frozenset(
        (min(a, b), max(a, b)) for a, b in zip(cycle, (*cycle[1:], cycle[0]))
    )


def _kuhn_matching(
    left: Sequence[int],
    options: Mapping[int, Sequence[Any]],
) -> dict[int, Any]:
    """Maximum bipartite matching; options are tried in the given (preference) order."""

    owner: dict[Any, int] = {}

    def assign(item: int, visited: set[Any]) -> bool:
        for choice in options[item]:
            if choice in visited:
                continue
            visited.add(choice)
            if choice not in owner or assign(owner[choice], visited):
                owner[choice] = item
                return True
        return False

    for item in left:
        assign(item, set())
    return {item: choice for choice, item in owner.items()}


class _HeavyHexGraph:
    """Spin graph of a heavy-hex coupling map (degree-3 spins, degree-2 bridges)."""

    def __init__(
        self,
        coupling: Sequence[PhysicalEdge],
        excluded: set[int],
        cost: Mapping[int, float],
        faulty: Iterable[PhysicalEdge] = (),
    ) -> None:
        self.adjacency: dict[int, set[int]] = {}
        for u, v in coupling:
            self.adjacency.setdefault(u, set()).add(v)
            self.adjacency.setdefault(v, set()).add(u)
        self.excluded = excluded
        self.cost = cost
        # Broken couplers keep the heavy-hex topology (degrees) but are never used:
        # a bridge with one is no bond, and no field term goes through one.
        self.faulty = frozenset((min(u, v), max(u, v)) for u, v in faulty)
        degree = {q: len(neighbours) for q, neighbours in self.adjacency.items()}
        self.spins = {q for q, d in degree.items() if d == 3 and q not in excluded}
        self.spin_adjacency: dict[int, set[int]] = {q: set() for q in self.spins}
        self.bridge: dict[PhysicalEdge, int] = {}
        for qubit in sorted(self.adjacency):
            if degree[qubit] != 2 or qubit in excluded:
                continue
            u, v = sorted(self.adjacency[qubit])
            if u in self.spins and v in self.spins and self.usable(qubit, u) and self.usable(qubit, v):
                edge = (u, v)
                current = self.bridge.get(edge)
                if current is None or (cost[qubit], qubit) < (cost[current], current):
                    self.bridge[edge] = qubit
                self.spin_adjacency[u].add(v)
                self.spin_adjacency[v].add(u)

    def usable(self, a: int, b: int) -> bool:
        """True unless the coupler ``a``-``b`` is faulty."""

        return (min(a, b), max(a, b)) not in self.faulty

    def ancilla(self, u: int, v: int) -> int:
        return self.bridge[(min(u, v), max(u, v))]

    def induced_edges(self, spins: Iterable[int]) -> list[PhysicalEdge]:
        chosen = set(spins)
        return sorted(
            (u, v) for u in chosen for v in self.spin_adjacency[u] if v in chosen and u < v
        )

    def grow(self, seed: frozenset[int], size: int) -> frozenset[int] | None:
        """Greedily add spins (most new bonds, then cheapest) until ``size``."""

        chosen = set(seed)
        while len(chosen) < size:
            best: tuple[int, float, int] | None = None
            frontier = {w for u in chosen for w in self.spin_adjacency[u] if w not in chosen}
            for candidate in frontier:
                links = [u for u in self.spin_adjacency[candidate] if u in chosen]
                cost = self.cost[candidate] + sum(self.cost[self.ancilla(candidate, u)] for u in links)
                key = (-len(links), cost, candidate)
                if best is None or key < best:
                    best = key
            if best is None:
                return None
            chosen.add(best[2])
        return frozenset(chosen)


def _assign_fields(
    graph: _HeavyHexGraph,
    spins: Sequence[int],
    edges: Sequence[tuple[int, int]],
    bond_ancillas: Sequence[int],
) -> tuple[list[int | None], list[int | None]]:
    used = set(spins) | set(bond_ancillas)
    cost = graph.cost
    free_options = {
        index: sorted(
            (
                q
                for q in graph.adjacency.get(qubit, ())
                if q not in used and q not in graph.excluded and graph.usable(q, qubit)
            ),
            key=lambda q: (cost[q], q),
        )
        for index, qubit in enumerate(spins)
    }
    order = sorted(range(len(spins)), key=lambda index: (len(free_options[index]), index))
    free = _kuhn_matching(order, free_options)
    fields: list[int | None] = [free.get(index) for index in range(len(spins))]

    needing = [index for index in range(len(spins)) if fields[index] is None]
    reuse_options = {
        index: sorted(
            (b for b, edge in enumerate(edges) if index in edge),
            key=lambda b: (cost[bond_ancillas[b]], b),
        )
        for index in needing
    }
    for index in needing:
        if not reuse_options[index]:
            raise ValueError(
                f"Spin on qubit {spins[index]} has no free neighbour and no bond ancilla "
                "for its field term; exclude fewer qubits or choose more spins."
            )
    reuse = _kuhn_matching(needing, reuse_options)
    reuse_bonds: list[int | None] = [None] * len(spins)
    for index in needing:
        # Fall back to sharing a bond ancilla (sequential reuse) if no distinct one is left.
        reuse_bonds[index] = reuse.get(index, reuse_options[index][0])
    return fields, reuse_bonds


def _embedding_for_spins(
    graph: _HeavyHexGraph,
    chosen: Iterable[int],
    faces: Sequence[tuple[int, ...]],
    backend_name: str | None,
    objective: str,
    with_score: bool,
) -> HoneycombEmbedding:
    spins = sorted(chosen)
    index = {qubit: position for position, qubit in enumerate(spins)}
    physical_edges = graph.induced_edges(spins)
    edges = sorted((min(index[u], index[v]), max(index[u], index[v])) for u, v in physical_edges)
    bond_ancillas = [graph.ancilla(spins[u], spins[v]) for u, v in edges]
    chosen_set = set(spins)
    preferred = [
        edge_cycle_from_walk(edges, [index[q] for q in face])
        for face in faces
        if chosen_set.issuperset(face)
    ]
    cycles = complete_cycle_basis(len(spins), edges, preferred)
    fields, reuse = _assign_fields(graph, spins, edges, bond_ancillas)
    score = None
    if with_score:
        cost = graph.cost
        field_qubits = [
            bond_ancillas[bond] if qubit is None else qubit for qubit, bond in zip(fields, reuse)
        ]
        score = float(
            sum(cost[q] for q in spins)
            + sum(cost[q] for q in bond_ancillas)
            + sum(cost[q] for q in field_qubits)
        )
    return HoneycombEmbedding(
        spin_qubits=tuple(spins),
        edges=tuple(edges),
        bond_ancillas=tuple(bond_ancillas),
        field_ancillas=tuple(fields),
        field_reuse_bonds=tuple(reuse),
        cycles=cycles,
        backend_name=backend_name,
        objective=objective,
        error_score=score,
    )


def _validate_embed_arguments(num_spins: int, objective: str) -> int:
    if objective not in OBJECTIVES:
        raise ValueError(f"objective must be one of {list(OBJECTIVES)}, received {objective!r}.")
    if int(num_spins) != num_spins or num_spins < 1:
        raise ValueError("num_spins must be a positive integer.")
    return int(num_spins)


def _resolve_graph_inputs(
    edges: Any,
    exclude: Iterable[int],
    faulty_couplers: Iterable[tuple[int, int]] | None,
    backend_name: str | None,
) -> tuple[list[PhysicalEdge], set[int], Iterable[tuple[int, int]], str | None]:
    """Read coupling edges, exclusions, faulty couplers and backend name."""

    is_backend = _looks_like_backend(edges) and not isinstance(edges, (list, tuple))
    if is_backend and backend_name is None:
        backend_name = _backend_name(edges)
    coupling = coupling_edges_from_backend(edges)
    excluded = {int(q) for q in exclude}
    if faulty_couplers is None:
        faulty_couplers = ()
        if is_backend:
            faulty_qubits, faulty_couplers = _patch_points("faulty_components")(edges)
            excluded |= set(faulty_qubits)
    return coupling, excluded, faulty_couplers, backend_name


def _qubit_costs(
    coupling: Sequence[PhysicalEdge],
    qubit_error: Mapping[int, float] | None,
) -> dict[int, float]:
    qubits = {q for edge in coupling for q in edge}
    if not qubit_error:
        return {q: 0.0 for q in qubits}
    default = median(float(value) for value in qubit_error.values())
    return {q: float(qubit_error.get(q, default)) for q in qubits}


def _face_neighbours(faces: Sequence[tuple[int, ...]]) -> list[set[int]]:
    """Adjacency list of faces that share at least one spin-graph edge."""

    face_edges = [_cycle_edges(face) for face in faces]
    neighbours: list[set[int]] = [set() for _ in faces]
    for i in range(len(faces)):
        for j in range(i + 1, len(faces)):
            if face_edges[i] & face_edges[j]:
                neighbours[i].add(j)
                neighbours[j].add(i)
    return neighbours


def _enqueue_cluster_extensions(
    cluster: frozenset[int],
    vertices: frozenset[int],
    face_sets: Sequence[frozenset[int]],
    neighbours: Sequence[set[int]],
    num_spins: int,
    max_clusters: int,
    visited: set[frozenset[int]],
    queue: deque[tuple[frozenset[int], frozenset[int]]],
) -> bool:
    """Queue single-face extensions of ``cluster``; return True if ``max_clusters`` is hit."""

    truncated = False
    for i in sorted(cluster):
        for j in sorted(neighbours[i]):
            if j in cluster:
                continue
            grown = cluster | {j}
            if grown in visited:
                continue
            if len(visited) >= max_clusters:
                truncated = True
                break
            visited.add(grown)
            union = vertices | face_sets[j]
            if len(union) <= num_spins:
                queue.append((grown, union))
    return truncated


def _face_cluster_seeds(
    faces: Sequence[tuple[int, ...]],
    num_spins: int,
    max_clusters: int,
) -> tuple[set[frozenset[int]], bool]:
    """Spin sets of all edge-connected face clusters with at most ``num_spins`` spins."""

    face_sets = [frozenset(face) for face in faces]
    neighbours = _face_neighbours(faces)
    seeds: set[frozenset[int]] = set()
    visited: set[frozenset[int]] = set()
    queue: deque[tuple[frozenset[int], frozenset[int]]] = deque()
    for i, vertices in enumerate(face_sets):
        if len(vertices) <= num_spins:
            key = frozenset((i,))
            visited.add(key)
            queue.append((key, vertices))
    truncated = False
    while queue:
        cluster, vertices = queue.popleft()
        seeds.add(vertices)
        if _enqueue_cluster_extensions(
            cluster, vertices, face_sets, neighbours, num_spins, max_clusters, visited, queue
        ):
            truncated = True
    return seeds, truncated


def _max_rank_finalists(
    graph: _HeavyHexGraph,
    seeds: Iterable[frozenset[int]],
    num_spins: int,
) -> set[frozenset[int]]:
    """Grow each seed to ``num_spins`` spins and keep the patches of highest cycle rank."""

    best_rank = -1
    finalists: set[frozenset[int]] = set()
    for seed in seeds:
        chosen = graph.grow(seed, num_spins)
        if chosen is None:
            continue
        rank = len(graph.induced_edges(chosen)) - num_spins + 1
        if rank > best_rank:
            best_rank, finalists = rank, {chosen}
        elif rank == best_rank:
            finalists.add(chosen)
    return finalists


def embed_honeycomb(
    edges: Any,
    num_spins: int,
    qubit_error: Mapping[int, float] | None = None,
    exclude: Iterable[int] = (),
    objective: str = "cycles",
    backend_name: str | None = None,
    max_clusters: int = 100_000,
    faulty_couplers: Iterable[tuple[int, int]] | None = None,
) -> HoneycombEmbedding:
    """Place a ``num_spins``-spin honeycomb patch on a heavy-hex coupling graph.

    Parameters
    ----------
    edges:
        Coupling edges (any iterable of qubit pairs, directed or not), a
        ``CouplingMap`` or a backend; with a backend, ``backend_name`` defaults
        to its name.
    num_spins:
        Number of spins ``n`` (degree-3 qubits).
    qubit_error:
        Optional per-qubit cost (e.g. :func:`qubit_error_scores`); qubits
        missing from the mapping get the median cost.
    exclude:
        Qubits that may not be used at all.
    faulty_couplers:
        Couplers (qubit pairs) that may not carry a gate. ``None`` with a
        backend: :func:`faulty_components` of the backend, whose faulty
        qubits are excluded as well (broken couplers have error 1.0 in IBM
        calibrations, and FakeFez has several); ``None`` with plain edges:
        none. A bond whose bridge qubit has a faulty coupler is not
        available, so patches route around it.
    objective:
        ``"cycles"``: maximise the cycle rank of the induced spin graph
        (compact face clusters); ties are broken by the total cost of the
        spins, bond ancillas and field-term qubits (when ``qubit_error`` is
        given), then by the sorted tuple of spin qubits.

    Search: the faces of the usable spin graph are enumerated (chordless
    cycles of at most :data:`MAX_FACE_LENGTH` spins: hexagons, and pairs of
    hexagons merged by a missing bond); every edge-connected cluster of faces
    with at most ``num_spins`` spins is enumerated (at most ``max_clusters``;
    a warning is emitted when the bound truncates the search) and grown
    greedily to ``num_spins`` spins by adding neighbouring spins that close the
    most bonds. Single spins seed the search when no face fits. This is
    exhaustive over "face cluster + pendant spins" patches; larger faces (around
    excluded spins) are not used as seeds. On the fake IBM devices the result
    has the largest cycle rank that any connected patch reaches (checked
    against an integer program for 14 and 24 spins).
    """

    num_spins = _validate_embed_arguments(num_spins, objective)
    coupling, excluded, faulty_couplers, backend_name = _resolve_graph_inputs(
        edges, exclude, faulty_couplers, backend_name
    )
    cost = _qubit_costs(coupling, qubit_error)
    graph = _HeavyHexGraph(coupling, excluded, cost, faulty_couplers)
    if len(graph.spins) < num_spins:
        raise ValueError(
            f"Requested {num_spins} spins but the coupling graph has only "
            f"{len(graph.spins)} usable degree-3 qubits."
        )

    faces = _faces(graph.spin_adjacency)
    seeds, truncated = _face_cluster_seeds(faces, num_spins, max_clusters)
    if truncated:
        warnings.warn(
            f"embed_honeycomb explored the maximum of {max_clusters} face clusters; "
            "the result is the best patch found, not necessarily the optimum.",
            RuntimeWarning,
            stacklevel=2,
        )
    if not seeds:
        seeds = {frozenset((q,)) for q in graph.spins}

    finalists = _max_rank_finalists(graph, seeds, num_spins)
    if not finalists:
        raise ValueError(
            f"No connected set of {num_spins} spins exists on this coupling graph "
            "(the spin graph components are too small)."
        )

    with_score = bool(qubit_error)
    candidates = [
        _embedding_for_spins(graph, chosen, faces, backend_name, objective, with_score)
        for chosen in sorted(finalists, key=lambda spins: tuple(sorted(spins)))
    ]
    return min(
        candidates,
        key=lambda embedding: (
            embedding.error_score if embedding.error_score is not None else 0.0,
            embedding.spin_qubits,
        ),
    )
