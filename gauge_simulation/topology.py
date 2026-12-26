"""Lattice topology and :math:`Z_2` cycle-flux classification.

Two lattice classes share one duck-typed interface (``vertices``, ``edges``,
``cycle_basis``, ``cycle_labels``, ``plaquettes``, ``cycle_fluxes``,
``class_id``, ``format_fluxes``, ``find_vertex_gauge``, ``label``,
``describe`` ...):

* :class:`RectangularLattice`: open or periodic square lattices;
* :class:`GraphLattice`: any connected simple graph with an explicit or
  automatically generated cycle basis, e.g. the honeycomb patches produced by
  :func:`honeycomb_patch` or embedded on IBM heavy-hex devices.

Conventions shared by both classes:

* edges are stored as ``(u, v)`` with ``u < v``; their order fixes the bond
  order of every :class:`~gauge_simulation.models.TFIMSpec`
  built on the lattice (bond term ``j`` acts on ``edges[j]``);
* a cycle is a tuple of *edge indices*; its flux for bond signs ``s`` is
  ``prod(s[j] for j in cycle)``;
* ``class_id = sum((flux_k == -1) << k)`` over the cycle basis.
"""

from __future__ import annotations

from collections import deque
from dataclasses import dataclass, field
from math import prod
from typing import Any, Iterable, Mapping, Sequence

import numpy as np

Edge = tuple[int, int]
Cycle = tuple[int, ...]
_MAX_CYCLE_RANK = 20


def _edge(u: int, v: int) -> Edge:
    return (u, v) if u < v else (v, u)


def _cycle_mask(cycle: Iterable[int]) -> int:
    """Return the GF(2) incidence vector of a cycle as a Python integer."""

    mask = 0
    for index in cycle:
        mask ^= 1 << int(index)
    return mask


class _GF2Basis:
    """Incremental Gaussian elimination over GF(2) on integer bit masks."""

    def __init__(self) -> None:
        self._pivots: dict[int, int] = {}

    def reduce(self, mask: int) -> int:
        while mask:
            pivot = mask.bit_length() - 1
            row = self._pivots.get(pivot)
            if row is None:
                return mask
            mask ^= row
        return 0

    def add(self, mask: int) -> bool:
        """Add ``mask``; return ``False`` when it is already in the span."""

        reduced = self.reduce(mask)
        if not reduced:
            return False
        self._pivots[reduced.bit_length() - 1] = reduced
        return True

    def __len__(self) -> int:
        return len(self._pivots)


def _walsh_hadamard(values: np.ndarray) -> np.ndarray:
    """Unnormalised transform ``out[x] = sum_A (-1)^popcount(A & x) values[A]``."""

    array = np.asarray(values, dtype=float).copy()
    size = array.size
    half = 1
    while half < size:
        array = array.reshape(-1, 2, half)
        array = np.stack((array[:, 0] + array[:, 1], array[:, 0] - array[:, 1]), axis=1)
        array = array.reshape(size)
        half *= 2
    return array


class _CycleSpaceMixin:
    """Flux and gauge methods shared by every lattice class.

    Subclasses provide ``vertices``, ``edges``, ``cycle_basis`` and
    ``plaquettes``.
    """

    vertices: tuple[int, ...]
    edges: tuple[Edge, ...]
    plaquettes: tuple[Cycle, ...]
    cycle_basis: tuple[Cycle, ...]

    @property
    def num_vertices(self) -> int:
        return len(self.vertices)

    @property
    def num_edges(self) -> int:
        return len(self.edges)

    @property
    def cycle_rank(self) -> int:
        return len(self.cycle_basis)

    @property
    def num_classes(self) -> int:
        return 2**self.cycle_rank

    def _validate_signs(self, bond_signs: Sequence[int]) -> tuple[int, ...]:
        signs = tuple(int(sign) for sign in bond_signs)
        if len(signs) != self.num_edges:
            raise ValueError(f"Expected {self.num_edges} bond signs, received {len(signs)}.")
        if any(sign not in (-1, 1) for sign in signs):
            raise ValueError("Bond signs must contain only +1 and -1.")
        return signs

    def fluxes_for_cycles(
        self, bond_signs: Sequence[int], cycles: Iterable[Cycle]
    ) -> tuple[int, ...]:
        signs = self._validate_signs(bond_signs)
        return tuple(prod(signs[index] for index in cycle) for cycle in cycles)

    def cycle_fluxes(self, bond_signs: Sequence[int]) -> tuple[int, ...]:
        return self.fluxes_for_cycles(bond_signs, self.cycle_basis)

    def plaquette_fluxes(self, bond_signs: Sequence[int]) -> tuple[int, ...]:
        return self.fluxes_for_cycles(bond_signs, self.plaquettes)

    def class_id(self, bond_signs: Sequence[int]) -> int:
        return sum(
            (flux == -1) << index
            for index, flux in enumerate(self.cycle_fluxes(bond_signs))
        )

    def class_fluxes(self, class_id: int) -> tuple[int, ...]:
        """Cycle fluxes of a class, the inverse of :meth:`class_id`."""

        if not 0 <= class_id < self.num_classes:
            raise ValueError(f"The {self.num_classes} classes start at 0; received {class_id}.")
        return tuple(-1 if (class_id >> k) & 1 else 1 for k in range(self.cycle_rank))

    @property
    def spanning_tree(self) -> tuple[int, ...]:
        """Bond indices of a spanning tree: each bond in order, unless it closes a loop."""

        component = list(self.vertices)
        tree = []
        for index, (u, v) in enumerate(self.edges):
            if component[u] != component[v]:
                old, new = component[v], component[u]
                component = [new if label == old else label for label in component]
                tree.append(index)
        return tuple(tree)

    def class_probabilities(self, sign_means: Sequence[float]) -> np.ndarray:
        r"""Probability of every class when the bond signs are independent and random.

        ``sign_means[b]`` is the average sign of bond ``b``; the result is ordered by
        ``class_id``. The average of a product of fluxes, :math:`E[\prod_{k\in S}W_k]`, is the
        product of the averages of the bonds that lie on an odd number of these cycles. A
        Walsh-Hadamard transform over all sets :math:`S` gives the probabilities.
        """

        means = np.asarray(sign_means, dtype=float)
        if means.shape != (self.num_edges,):
            raise ValueError(f"Expected {self.num_edges} average signs, received {means.shape}.")
        valid = np.abs(means) <= 1  # False for NaN
        if not valid.all():
            raise ValueError(f"Average signs must lie in [-1, 1]; got {means[~valid].tolist()}.")
        rank = self.cycle_rank
        if rank > _MAX_CYCLE_RANK:
            raise ValueError(f"The 2^{rank} classes exceed the limit of 2^{_MAX_CYCLE_RANK}.")
        odd = np.zeros((2**rank, self.num_edges), dtype=bool)
        for k, cycle in enumerate(self.cycle_basis):
            odd[2**k : 2 ** (k + 1)] = odd[: 2**k]
            odd[2**k : 2 ** (k + 1), list(cycle)] ^= True
        averages = np.prod(np.where(odd, means, 1.0), axis=1)
        return np.clip(_walsh_hadamard(averages) / 2**rank, 0.0, None)

    def find_vertex_gauge(
        self,
        source_bonds: Sequence[int],
        target_bonds: Sequence[int],
    ) -> tuple[int, ...]:
        """Find vertex signs ``g`` with target = g_u source g_v.

        Raises ``ValueError`` when the two configurations lie in different
        cycle-flux classes.
        """

        source = self._validate_signs(source_bonds)
        target = self._validate_signs(target_bonds)
        if self.cycle_fluxes(source) != self.cycle_fluxes(target):
            raise ValueError("Bond configurations are not gauge equivalent.")

        adjacency: dict[int, list[tuple[int, int]]] = {
            vertex: [] for vertex in self.vertices
        }
        relative = tuple(t * s for s, t in zip(source, target))
        for edge_index, (u, v) in enumerate(self.edges):
            adjacency[u].append((v, edge_index))
            adjacency[v].append((u, edge_index))

        gauges: list[int | None] = [None] * self.num_vertices
        gauges[0] = 1
        stack = [0]
        while stack:
            u = stack.pop()
            for v, edge_index in adjacency[u]:
                candidate = int(gauges[u]) * relative[edge_index]
                if gauges[v] is None:
                    gauges[v] = candidate
                    stack.append(v)
                elif gauges[v] != candidate:
                    raise ValueError("Inconsistent gauge relation on a graph cycle.")
        return tuple(int(value) for value in gauges)


@dataclass(frozen=True)
class RectangularLattice(_CycleSpaceMixin):
    """Open or periodic rectangular nearest-neighbour lattice.

    Open lattices use elementary plaquettes as the independent cycle basis.
    Periodic lattices use all but one plaquette plus two non-contractible
    Wilson loops, matching the classification in the manuscript appendix.
    """

    rows: int
    cols: int
    boundary: str = "open"
    vertices: tuple[int, ...] = field(init=False)
    edges: tuple[Edge, ...] = field(init=False)
    plaquettes: tuple[Cycle, ...] = field(init=False)
    cycle_basis: tuple[Cycle, ...] = field(init=False)
    cycle_labels: tuple[str, ...] = field(init=False)

    def __post_init__(self) -> None:
        if self.rows <= 0 or self.cols <= 0:
            raise ValueError("rows and cols must be positive integers.")
        boundary = self.boundary.lower()
        if boundary not in {"open", "periodic"}:
            raise ValueError("boundary must be 'open' or 'periodic'.")
        if boundary == "periodic" and (self.rows < 3 or self.cols < 3):
            raise ValueError(
                "Periodic lattices require at least 3 rows and 3 columns so "
                "the undirected interaction graph has no duplicate edges."
            )
        object.__setattr__(self, "boundary", boundary)

        vertices = tuple(range(self.rows * self.cols))
        edges = self._build_edges()
        edge_index = {edge: index for index, edge in enumerate(edges)}
        plaquettes = self._build_plaquettes(edge_index)

        if boundary == "open":
            cycle_basis = plaquettes
            cycle_labels = tuple(f"p{index}" for index in range(len(plaquettes)))
        else:
            horizontal = tuple(
                edge_index[_edge(col, (col + 1) % self.cols)]
                for col in range(self.cols)
            )
            vertical = tuple(
                edge_index[
                    _edge(row * self.cols, ((row + 1) % self.rows) * self.cols)
                ]
                for row in range(self.rows)
            )
            cycle_basis = (*plaquettes[:-1], horizontal, vertical)
            cycle_labels = (
                *(f"p{index}" for index in range(len(plaquettes) - 1)),
                "W_x",
                "W_y",
            )

        expected_cycles = len(edges) - len(vertices) + 1
        if len(cycle_basis) != expected_cycles:
            raise RuntimeError(
                "Internal cycle-basis construction failed: expected "
                f"{expected_cycles}, constructed {len(cycle_basis)}."
            )

        object.__setattr__(self, "vertices", vertices)
        object.__setattr__(self, "edges", edges)
        object.__setattr__(self, "plaquettes", plaquettes)
        object.__setattr__(self, "cycle_basis", tuple(cycle_basis))
        object.__setattr__(self, "cycle_labels", tuple(cycle_labels))

    def _build_edges(self) -> tuple[Edge, ...]:
        if self.boundary == "open" and (self.rows == 1 or self.cols == 1):
            return tuple((index, index + 1) for index in range(self.rows * self.cols - 1))

        edges: list[Edge] = []
        seen: set[Edge] = set()
        for vertex in range(self.rows * self.cols):
            row, col = divmod(vertex, self.cols)
            neighbours: list[int] = []
            if col + 1 < self.cols:
                neighbours.append(vertex + 1)
            elif self.boundary == "periodic":
                neighbours.append(row * self.cols)
            if row + 1 < self.rows:
                neighbours.append(vertex + self.cols)
            elif self.boundary == "periodic":
                neighbours.append(col)

            for neighbour in neighbours:
                edge = _edge(vertex, neighbour)
                if edge not in seen:
                    seen.add(edge)
                    edges.append(edge)
        return tuple(edges)

    def _build_plaquettes(self, edge_index: dict[Edge, int]) -> tuple[Cycle, ...]:
        row_range = range(self.rows if self.boundary == "periodic" else self.rows - 1)
        col_range = range(self.cols if self.boundary == "periodic" else self.cols - 1)
        plaquettes = []
        for row in row_range:
            for col in col_range:
                top_left = row * self.cols + col
                top_right = row * self.cols + (col + 1) % self.cols
                bottom_left = ((row + 1) % self.rows) * self.cols + col
                bottom_right = (
                    ((row + 1) % self.rows) * self.cols
                    + (col + 1) % self.cols
                )
                boundary_edges = (
                    _edge(top_left, top_right),
                    _edge(top_right, bottom_right),
                    _edge(bottom_left, bottom_right),
                    _edge(top_left, bottom_left),
                )
                plaquettes.append(tuple(edge_index[edge] for edge in boundary_edges))
        return tuple(plaquettes)

    @property
    def label(self) -> str:
        """Short human-readable name, ``"<rows>x<cols>"`` (boundary not included)."""

        return f"{self.rows}x{self.cols}"

    def describe(self) -> dict[str, Any]:
        """JSON-serialisable description; see :func:`lattice_from_description`."""

        return {
            "kind": "rectangular",
            "rows": int(self.rows),
            "cols": int(self.cols),
            "boundary": self.boundary,
        }

    def format_fluxes(self, fluxes: Sequence[int]) -> str:
        fluxes = tuple(int(value) for value in fluxes)
        if not fluxes:
            return "no cycles"
        if self.boundary == "open" and len(fluxes) == (self.rows - 1) * (self.cols - 1):
            symbols = ["+" if value == 1 else "-" for value in fluxes]
            width = max(self.cols - 1, 1)
            return "/".join(
                "".join(symbols[start : start + width])
                for start in range(0, len(symbols), width)
            )
        return " ".join(
            f"{label}={'+' if value == 1 else '-'}"
            for label, value in zip(self.cycle_labels, fluxes)
        )


def _normalize_edge_list(num_sites: int, edge_list: Iterable[Sequence[int]]) -> tuple[Edge, ...]:
    edges: list[Edge] = []
    seen: dict[Edge, int] = {}
    for position, raw in enumerate(edge_list):
        pair = tuple(raw)
        if len(pair) != 2:
            raise ValueError(f"Edge {position} must be a pair of vertices, received {raw!r}.")
        u, v = (int(pair[0]), int(pair[1]))
        if u != pair[0] or v != pair[1]:
            raise ValueError(f"Edge {position} must contain integer vertices, received {raw!r}.")
        if not (0 <= u < num_sites and 0 <= v < num_sites):
            raise ValueError(
                f"Edge {position} = {raw!r} references a vertex outside 0..{num_sites - 1}."
            )
        if u == v:
            raise ValueError(f"Edge {position} = {raw!r} is a self-loop; self-loops are not allowed.")
        edge = _edge(u, v)
        if edge in seen:
            raise ValueError(
                f"Edge {position} = {raw!r} duplicates edge {seen[edge]}; "
                "the interaction graph must be simple."
            )
        seen[edge] = position
        edges.append(edge)
    return tuple(edges)


def _adjacency(num_sites: int, edges: Sequence[Edge]) -> list[list[tuple[int, int]]]:
    """Neighbour lists ``(neighbour, edge_index)`` in increasing edge order."""

    adjacency: list[list[tuple[int, int]]] = [[] for _ in range(num_sites)]
    for index, (u, v) in enumerate(edges):
        adjacency[u].append((v, index))
        adjacency[v].append((u, index))
    return adjacency


def fundamental_cycle_basis(num_sites: int, edges: Sequence[Edge]) -> tuple[Cycle, ...]:
    """Deterministic fundamental cycle basis of a connected graph.

    A breadth-first spanning tree is grown from vertex 0, visiting neighbours
    in increasing edge-index order. Every non-tree edge ``e = (u, v)``, taken
    in edge order, closes one cycle, returned as edge indices in walk order:
    ``e`` first, then the tree path from ``v`` to the lowest common ancestor,
    then the tree path back down to ``u``.
    """

    adjacency = _adjacency(num_sites, edges)
    parent: list[int | None] = [None] * num_sites
    parent_edge: list[int | None] = [None] * num_sites
    depth: list[int | None] = [None] * num_sites
    depth[0] = 0
    queue = deque([0])
    while queue:
        u = queue.popleft()
        for v, edge_index in adjacency[u]:
            if depth[v] is None:
                depth[v] = int(depth[u]) + 1
                parent[v] = u
                parent_edge[v] = edge_index
                queue.append(v)
    if any(value is None for value in depth):
        raise ValueError("fundamental_cycle_basis requires a connected graph.")

    tree_edges = {index for index in parent_edge if index is not None}
    cycles: list[Cycle] = []
    for edge_index, (u, v) in enumerate(edges):
        if edge_index in tree_edges:
            continue
        path_u: list[int] = []
        path_v: list[int] = []
        a, b = u, v
        while a != b:
            if int(depth[a]) >= int(depth[b]):
                path_u.append(int(parent_edge[a]))
                a = int(parent[a])
            else:
                path_v.append(int(parent_edge[b]))
                b = int(parent[b])
        cycles.append((edge_index, *path_v, *reversed(path_u)))
    return tuple(cycles)


def edge_cycle_from_walk(edges: Sequence[Sequence[int]], walk: Sequence[int]) -> Cycle:
    """Convert a closed vertex walk into the edge-index cycle format.

    ``walk`` lists consecutive vertices of a closed walk, e.g. ``(0, 1, 4, 3)``
    or equivalently ``(0, 1, 4, 3, 0)``; consecutive vertices (and the last and
    first) must be joined by an edge of ``edges``. Each edge may be used once.
    The result lists edge indices into ``edges`` in walk order.
    """

    index = {_edge(int(u), int(v)): position for position, (u, v) in enumerate(edges)}
    vertices = [int(vertex) for vertex in walk]
    if len(vertices) >= 2 and vertices[0] == vertices[-1]:
        vertices = vertices[:-1]
    if len(vertices) < 3:
        raise ValueError("A closed walk needs at least three distinct steps.")
    cycle: list[int] = []
    for u, v in zip(vertices, vertices[1:] + vertices[:1]):
        position = index.get(_edge(u, v))
        if position is None:
            raise ValueError(f"Walk step ({u}, {v}) is not an edge of the graph.")
        if position in cycle:
            raise ValueError(f"Walk uses edge ({u}, {v}) more than once.")
        cycle.append(position)
    return tuple(cycle)


def _validate_cycles(
    num_sites: int,
    edges: Sequence[Edge],
    cycles: Iterable[Sequence[int]],
) -> tuple[Cycle, ...]:
    normalized: list[Cycle] = []
    basis = _GF2Basis()
    for position, raw in enumerate(cycles):
        cycle = tuple(int(index) for index in raw)
        if not cycle:
            raise ValueError(f"Cycle {position} is empty.")
        if any(not 0 <= index < len(edges) for index in cycle):
            raise ValueError(
                f"Cycle {position} = {cycle} contains an edge index outside "
                f"0..{len(edges) - 1}. Cycles are tuples of edge indices; use "
                "edge_cycle_from_walk() to convert a vertex walk."
            )
        if len(set(cycle)) != len(cycle):
            raise ValueError(f"Cycle {position} = {cycle} repeats an edge index.")
        degree = [0] * num_sites
        for index in cycle:
            u, v = edges[index]
            degree[u] += 1
            degree[v] += 1
        odd = [vertex for vertex, value in enumerate(degree) if value % 2]
        if odd:
            raise ValueError(
                f"Cycle {position} = {cycle} is not closed: vertices {odd} have odd degree."
            )
        if not basis.add(_cycle_mask(cycle)):
            raise ValueError(
                f"Cycle {position} = {cycle} is a GF(2) combination of earlier cycles; "
                "the cycle basis must be independent."
            )
        normalized.append(cycle)
    expected = len(edges) - num_sites + 1
    if len(normalized) != expected:
        raise ValueError(
            f"A cycle basis of this graph needs exactly E - V + 1 = {expected} "
            f"independent cycles; received {len(normalized)}."
        )
    return tuple(normalized)


def complete_cycle_basis(
    num_sites: int,
    edges: Sequence[Sequence[int]],
    preferred: Iterable[Sequence[int]] = (),
) -> tuple[Cycle, ...]:
    """Return a cycle basis that starts with the independent ``preferred`` cycles.

    ``preferred`` cycles (edge-index tuples, e.g. hexagons) are kept in order
    when they are closed and independent of the ones already kept; the basis
    is then completed with fundamental cycles of :func:`fundamental_cycle_basis`.
    """

    normalized = _normalize_edge_list(num_sites, edges)
    basis = _GF2Basis()
    output: list[Cycle] = []
    for raw in preferred:
        cycle = tuple(int(index) for index in raw)
        try:
            _validate_cycle_shape(num_sites, normalized, cycle)
        except ValueError:
            continue
        if basis.add(_cycle_mask(cycle)):
            output.append(cycle)
    for cycle in fundamental_cycle_basis(num_sites, normalized):
        if len(output) == len(normalized) - num_sites + 1:
            break
        if basis.add(_cycle_mask(cycle)):
            output.append(cycle)
    return tuple(output)


def _validate_cycle_shape(num_sites: int, edges: Sequence[Edge], cycle: Cycle) -> None:
    if not cycle or len(set(cycle)) != len(cycle):
        raise ValueError("empty or repeated cycle")
    degree = [0] * num_sites
    for index in cycle:
        if not 0 <= index < len(edges):
            raise ValueError("edge index out of range")
        u, v = edges[index]
        degree[u] += 1
        degree[v] += 1
    if any(value % 2 for value in degree):
        raise ValueError("cycle not closed")


@dataclass(frozen=True)
class GraphLattice(_CycleSpaceMixin):
    """Connected simple graph with an explicit :math:`Z_2` cycle basis.

    Parameters
    ----------
    num_sites:
        Number of spins; vertices are ``0 .. num_sites - 1``.
    edge_list:
        Bonds as vertex pairs. Each pair is normalised to ``(min, max)``; the
        given order is kept and fixes the bond-term order of a ``TFIMSpec``.
        Self-loops, duplicate edges and out-of-range vertices are rejected, and
        the graph must be connected.
    cycles:
        ``None`` (default) builds the deterministic fundamental cycle basis of
        :func:`fundamental_cycle_basis`. Otherwise a sequence of cycles, each a
        tuple of *edge indices* into ``edge_list`` (convert a closed vertex walk
        with :func:`edge_cycle_from_walk` or :meth:`cycle_from_walk`). Every
        cycle must be closed (even degree at every vertex), the cycles must be
        GF(2)-independent, and there must be exactly ``E - V + 1`` of them.
        After construction ``cycles`` holds the basis actually used, so
        ``GraphLattice(**description)`` round trips exactly.
    name:
        Short identifier without whitespace or ``/``; ``label`` is
        ``"<name>-<num_sites>"``.

    Cycle labels are ``c0, c1, ...``; ``plaquettes`` equals ``cycle_basis``.
    """

    num_sites: int
    edge_list: tuple[Edge, ...]
    cycles: tuple[Cycle, ...] | None = None
    name: str = "graph"
    vertices: tuple[int, ...] = field(init=False)
    edges: tuple[Edge, ...] = field(init=False)
    plaquettes: tuple[Cycle, ...] = field(init=False)
    cycle_basis: tuple[Cycle, ...] = field(init=False)
    cycle_labels: tuple[str, ...] = field(init=False)

    def __post_init__(self) -> None:
        try:
            num_sites = int(self.num_sites)
        except (TypeError, ValueError) as exc:
            raise ValueError("num_sites must be a positive integer.") from exc
        if num_sites != self.num_sites or num_sites <= 0:
            raise ValueError("num_sites must be a positive integer.")
        if not isinstance(self.name, str) or not self.name:
            raise ValueError("name must be a non-empty string.")
        if any(character.isspace() for character in self.name) or "/" in self.name:
            raise ValueError("name must not contain whitespace or '/'.")

        edges = _normalize_edge_list(num_sites, self.edge_list)
        adjacency = _adjacency(num_sites, edges)
        reached = {0}
        stack = [0]
        while stack:
            u = stack.pop()
            for v, _ in adjacency[u]:
                if v not in reached:
                    reached.add(v)
                    stack.append(v)
        if len(reached) != num_sites:
            missing = sorted(set(range(num_sites)) - reached)
            preview = missing[:10]
            raise ValueError(
                "GraphLattice requires a connected graph; vertices "
                f"{preview}{' ...' if len(missing) > 10 else ''} are not reachable "
                "from vertex 0. Model disconnected components separately."
            )

        if self.cycles is None:
            basis = fundamental_cycle_basis(num_sites, edges)
        else:
            basis = _validate_cycles(num_sites, edges, self.cycles)

        object.__setattr__(self, "num_sites", num_sites)
        object.__setattr__(self, "edge_list", edges)
        object.__setattr__(self, "cycles", basis)
        object.__setattr__(self, "vertices", tuple(range(num_sites)))
        object.__setattr__(self, "edges", edges)
        object.__setattr__(self, "plaquettes", basis)
        object.__setattr__(self, "cycle_basis", basis)
        object.__setattr__(
            self, "cycle_labels", tuple(f"c{index}" for index in range(len(basis)))
        )

    @property
    def boundary(self) -> str:
        """Always ``"graph"``; present for interface compatibility."""

        return "graph"

    @property
    def label(self) -> str:
        """Short human-readable name, ``"<name>-<num_sites>"``, e.g. ``honeycomb-6``."""

        return f"{self.name}-{self.num_sites}"

    def describe(self) -> dict[str, Any]:
        """JSON-serialisable description; see :func:`lattice_from_description`."""

        return {
            "kind": "graph",
            "name": self.name,
            "num_sites": int(self.num_sites),
            "edges": [[int(u), int(v)] for u, v in self.edges],
            "cycles": [[int(index) for index in cycle] for cycle in self.cycle_basis],
        }

    def cycle_from_walk(self, walk: Sequence[int]) -> Cycle:
        """Edge-index cycle of a closed vertex walk on this graph."""

        return edge_cycle_from_walk(self.edges, walk)

    def cycle_vertices(self, cycle_index: int) -> tuple[int, ...]:
        """Sorted vertices touched by basis cycle ``cycle_index``."""

        cycle = self.cycle_basis[cycle_index]
        return tuple(sorted({vertex for index in cycle for vertex in self.edges[index]}))

    def format_fluxes(self, fluxes: Sequence[int]) -> str:
        fluxes = tuple(int(value) for value in fluxes)
        if not fluxes:
            return "no cycles"
        return " ".join(
            f"{label}={'+' if value == 1 else '-'}"
            for label, value in zip(self.cycle_labels, fluxes)
        )


def lattice_from_description(
    description: Mapping[str, Any],
) -> RectangularLattice | GraphLattice:
    """Rebuild a lattice from :meth:`RectangularLattice.describe` or
    :meth:`GraphLattice.describe` output (round trip is exact)."""

    if not isinstance(description, Mapping) or "kind" not in description:
        raise ValueError("A lattice description must be a mapping with a 'kind' key.")
    kind = str(description["kind"]).lower()
    try:
        if kind == "rectangular":
            return RectangularLattice(
                int(description["rows"]),
                int(description["cols"]),
                boundary=str(description.get("boundary", "open")),
            )
        if kind == "graph":
            cycles = description.get("cycles")
            return GraphLattice(
                int(description["num_sites"]),
                tuple(tuple(int(vertex) for vertex in edge) for edge in description["edges"]),
                cycles=(
                    None
                    if cycles is None
                    else tuple(tuple(int(index) for index in cycle) for cycle in cycles)
                ),
                name=str(description.get("name", "graph")),
            )
    except KeyError as exc:
        raise ValueError(
            f"Lattice description of kind {kind!r} is missing key {exc.args[0]!r}."
        ) from exc
    raise ValueError(f"Unknown lattice kind {kind!r}; expected 'rectangular' or 'graph'.")


# Axial hexagon directions in counter-clockwise order; consecutive directions
# are themselves neighbours, so corner k of hexagon h is shared by the three
# hexagons {h, h + d_k, h + d_(k+1)}.
_HEX_DIRECTIONS: tuple[tuple[int, int], ...] = (
    (1, 0),
    (1, -1),
    (0, -1),
    (-1, 0),
    (-1, 1),
    (0, 1),
)

HONEYCOMB_SHAPES: Mapping[str, tuple[tuple[int, int], ...]] = {
    # 6 spins, 6 bonds, 1 cycle
    "hexagon": ((0, 0),),
    # 10 spins, 11 bonds, 2 cycles
    "row2": ((0, 0), (1, 0)),
    # 14 spins, 16 bonds, 3 cycles (three hexagons in a row)
    "row3": ((0, 0), (1, 0), (2, 0)),
    # 13 spins, 15 bonds, 3 cycles (three hexagons around one vertex)
    "triangle3": ((0, 0), (1, 0), (0, 1)),
    # 16 spins, 19 bonds, 4 cycles
    "rhombus4": ((0, 0), (1, 0), (0, 1), (1, 1)),
    # 24 spins, 29 bonds, 6 cycles: two rows of three, offset by 1.5 hexagons
    "staircase6": ((0, 0), (1, 0), (2, 0), (-2, 1), (-1, 1), (0, 1)),
    # 24 spins, 30 bonds, 7 cycles (coronene)
    "flower7": ((0, 0), (1, 0), (1, -1), (0, -1), (-1, 0), (-1, 1), (0, 1)),
}


def honeycomb_patch(
    shape: str | Sequence[tuple[int, int]] = "hexagon",
    *,
    name: str = "honeycomb",
) -> GraphLattice:
    """Hardware-free honeycomb patch with its hexagons as the cycle basis.

    ``shape`` is a key of :data:`HONEYCOMB_SHAPES` (``"hexagon"``: 6 spins /
    6 bonds / 1 cycle; ``"row3"``: 14 / 16 / 3; ``"staircase6"``: 24 / 29 / 6;
    ``"flower7"``: 24 / 30 / 7; ...) or a sequence of axial hexagon
    coordinates ``(q, r)``; neighbouring hexagons differ by one of
    ``(±1, 0), (0, ±1), ±(1, -1)``. The hexagons must form an edge-connected
    patch without holes, otherwise they are not a cycle basis and the
    :class:`GraphLattice` validation fails.

    Vertices are numbered row by row (bottom to top, left to right in the
    standard pointy-top drawing); edges are sorted lexicographically; cycle
    ``k`` is hexagon ``k`` of ``shape`` with its six edges in walk order.
    """

    if isinstance(shape, str):
        try:
            hexagons = HONEYCOMB_SHAPES[shape]
        except KeyError as exc:
            raise ValueError(
                f"Unknown honeycomb shape {shape!r}; choose one of "
                f"{sorted(HONEYCOMB_SHAPES)} or pass axial coordinates."
            ) from exc
    else:
        hexagons = tuple((int(q), int(r)) for q, r in shape)
    if not hexagons:
        raise ValueError("A honeycomb patch needs at least one hexagon.")
    if len(set(hexagons)) != len(hexagons):
        raise ValueError("Hexagon coordinates must be distinct.")

    def corner(hexagon: tuple[int, int], k: int) -> frozenset[tuple[int, int]]:
        q, r = hexagon
        d1 = _HEX_DIRECTIONS[k]
        d2 = _HEX_DIRECTIONS[(k + 1) % 6]
        return frozenset({(q, r), (q + d1[0], r + d1[1]), (q + d2[0], r + d2[1])})

    corners = {corner(h, k) for h in hexagons for k in range(6)}

    def position(key: frozenset[tuple[int, int]]) -> tuple[int, int]:
        # 3 * centroid in skewed coordinates: x = q + r / 2, y = r (times sqrt(3)/2).
        q_sum = sum(q for q, _ in key)
        r_sum = sum(r for _, r in key)
        return (r_sum, 2 * q_sum + r_sum)

    ordered = sorted(corners, key=position)
    vertex_of = {key: index for index, key in enumerate(ordered)}
    edge_set = set()
    for h in hexagons:
        for k in range(6):
            edge_set.add(_edge(vertex_of[corner(h, k)], vertex_of[corner(h, (k + 1) % 6)]))
    edges = tuple(sorted(edge_set))
    edge_index = {edge: index for index, edge in enumerate(edges)}
    cycles = tuple(
        tuple(
            edge_index[_edge(vertex_of[corner(h, k)], vertex_of[corner(h, (k + 1) % 6)])]
            for k in range(6)
        )
        for h in hexagons
    )
    return GraphLattice(len(ordered), edges, cycles=cycles, name=name)


__all__ = [
    "GraphLattice",
    "HONEYCOMB_SHAPES",
    "RectangularLattice",
    "complete_cycle_basis",
    "edge_cycle_from_walk",
    "fundamental_cycle_basis",
    "honeycomb_patch",
    "lattice_from_description",
]
