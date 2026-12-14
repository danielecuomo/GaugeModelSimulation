"""SWAP-free honeycomb patches on IBM heavy-hex devices.

Heavy-hex coupling graphs are honeycomb lattices whose edges carry one extra
qubit. A patch places

* one spin on each chosen degree-3 qubit;
* one bond ancilla on the degree-2 qubit between two chosen spins (the patch
  is the induced subgraph, so every such qubit carries a bond);
* one field ancilla per spin on a free neighbour that the patch does not use
  (distinct per spin). A spin without a free neighbour (all three neighbours
  are its bond ancillas) runs its field term on one of its own bond ancillas
  after that bond has been measured (measure + reset: a dynamic circuit).

Every interaction is then a nearest-neighbour two-qubit gate, so the circuit
needs no SWAPs and exactly ``2|E| + n`` two-qubit gates.

Primitive (same Kraus operators as the repo primitive,
:math:`K_s=(\\cos\\theta+s\\sin\\theta P)/\\sqrt2`, bit 0 <-> :math:`s=+1`):

* bond ``b = (u, v)`` on ancilla ``a``: RY(2θ_b)(a) → CZ(a, u) → CZ(a, v) → H(a)
  → measure(a) into record bit ``b``;
* field ``v`` on ancilla ``f``: RY(2θ_v)(f) → CX(f → v) → H(f) → measure(f) into
  record bit ``num_bonds + v``;

with θ_j = ``ite_angle(beta, 1, c_j, "exact_kraus")`` and ``c_j`` the signed
coefficient of term ``j`` (package term order: bonds in ``lattice.edges``
order, then fields). Bond Kraus factors commute and fields act on distinct
spins, so the circuit equals the spec-ordered product as long as every field of
spin ``v`` follows all bonds incident to ``v``. The CZs are ordered by a proper
colouring of the ancilla-spin CZ pairs (3 colours when some spin has three
bonds, otherwise 2, e.g. for a lone hexagon).

Gate orders (``gate_order``; both give the same gates and the same instrument):

* ``"pinned"`` (default): on every spin the CZs with ancillas that are reused
  for fields come first, and barriers pin each preparation to the qubits it
  acts on next (a bond ancilla's RY to its two spins; a field ancilla's RY and
  CX to its spin). Prepared ancillas then wait at most a few gate times for
  their first two-qubit gate and for their measurement, whether the device
  runs operations as soon or as late as possible.
* ``"compact"``: the CZs in the fewest parallel layers (one per colour), no
  barriers. Scheduled as soon as possible, the RYs run at the start and wait
  through the scratch measurement of ``"measure_plus"``, and the H that turns
  a field's CX into a CZ leaves its spin in the X basis while a reused ancilla
  is measured and reset. Scheduled as late as possible, CZs that precede a
  reused ancilla's CZ on a spin are pulled early, and their bond ancillas wait,
  entangled with the spins, for the final measurement layer.
  (``docs/physics.md``, section 5, has the emulator numbers.)

Inputs (``input_strategy``):

* ``"measure_plus"`` (default): H on every spin and a scratch measurement into
  that spin's field record bit before any bond (the field measurement
  overwrites it later). The spins collapse to a uniformly random basis state,
  i.e. the maximally mixed input of the one-step planted model
  (:mod:`gauge_simulation.ancilla_resolved.planted`) without purification qubits.
* ``"zero"``: the spins start in ``|0...0>``.
* ``"basis"``: X on spin ``v`` when ``basis_bits[v] == 1``.

By gauge covariance all three give the same law for every gauge-invariant
quantity (fluxes, record x readout correlators, class probabilities and class
energies); only raw record means differ. With ``"zero"`` or ``"basis"`` and no
reused ancilla the circuit is static: every measurement is the last operation
on its qubit and there is no reset.

Logical qubits of a bundle: spins ``0 .. n-1`` (spin order), bond ancillas
``n .. n+E-1`` (edge order), then the free field ancillas (spin order);
``bundle.physical_layout[i]`` is the device qubit of logical qubit ``i``.
"""

from __future__ import annotations

from collections import deque
from dataclasses import dataclass
import math
from statistics import median
from typing import Any, Iterable, Mapping, Sequence
import warnings

from qiskit import ClassicalRegister, QuantumCircuit

from .circuits import CircuitBundle, RegisterLayout
from .circuits.primitive import ite_angle
from .models import TFIMSpec
from .protocols import ITEProtocol
from .topology import GraphLattice, complete_cycle_basis, edge_cycle_from_walk


EMBEDDING_FORMAT = "heavy_hex_embedding/v1"
HEAVY_HEX_INPUT_STRATEGIES = ("measure_plus", "zero", "basis")
#: Gate orders of :func:`build_heavy_hex_bundle` (module docstring).
HEAVY_HEX_GATE_ORDERS = ("pinned", "compact")
OBJECTIVES = ("cycles",)
#: Two-qubit gate error at or above which a coupler counts as broken. IBM
#: calibrations report broken couplers with error 1.0 (FakeFez: 7 of 176).
MAX_COUPLER_ERROR = 0.5
#: Readout error at or above which :func:`embed_honeycomb` avoids a qubit.
MAX_READOUT_ERROR = 0.25

PhysicalEdge = tuple[int, int]


# --------------------------------------------------------------------------
# Backend helpers (duck-typed; no provider import)


def _backend_name(backend: Any) -> str | None:
    name = getattr(backend, "name", None)
    if callable(name):
        name = name()
    return None if name is None else str(name)


def _looks_like_backend(value: Any) -> bool:
    return any(hasattr(value, attribute) for attribute in ("coupling_map", "target", "get_edges"))


def coupling_edges_from_backend(backend: Any) -> list[PhysicalEdge]:
    """Undirected, deduplicated coupling edges ``(u, v)``, ``u < v``, sorted.

    Accepts a BackendV2 (``coupling_map`` or ``target.build_coupling_map()``),
    a BackendV1 (``configuration().coupling_map``), a ``CouplingMap`` or an
    iterable of qubit pairs.
    """

    if hasattr(backend, "get_edges"):
        pairs = backend.get_edges()
    else:
        coupling = getattr(backend, "coupling_map", None)
        if coupling is None and getattr(backend, "target", None) is not None:
            coupling = backend.target.build_coupling_map()
        if coupling is None and callable(getattr(backend, "configuration", None)):
            coupling = getattr(backend.configuration(), "coupling_map", None)
        if coupling is None:
            if isinstance(backend, Iterable) and not isinstance(backend, (str, bytes)):
                coupling = backend
            else:
                raise ValueError(
                    f"Cannot read a coupling map from {type(backend).__name__}; pass a "
                    "BackendV2, a CouplingMap or a list of qubit pairs."
                )
        pairs = coupling.get_edges() if hasattr(coupling, "get_edges") else coupling
    edges = set()
    for pair in pairs:
        u, v = (int(pair[0]), int(pair[1]))
        if u != v:
            edges.add((min(u, v), max(u, v)))
    return sorted(edges)


def _finite_error(properties: Any) -> float | None:
    error = getattr(properties, "error", None)
    if error is None:
        return None
    error = float(error)
    return error if math.isfinite(error) else None


def _target_readout_errors(target: Any, names: set[str]) -> dict[int, float]:
    readout: dict[int, float] = {}
    if "measure" not in names:
        return readout
    for qargs, properties in target["measure"].items():
        error = _finite_error(properties)
        if qargs and error is not None:
            readout[int(qargs[0])] = error
    return readout


def _target_two_qubit_errors(target: Any, names: set[str]) -> dict[PhysicalEdge, float]:
    two_qubit: dict[PhysicalEdge, float] = {}
    for name in sorted(names):
        try:
            operation = target.operation_from_name(name)
        except Exception:  # noqa: BLE001 - defensive against exotic targets
            continue
        if getattr(operation, "num_qubits", None) != 2:
            continue
        for qargs, properties in target[name].items():
            error = _finite_error(properties)
            if qargs is None or len(qargs) != 2 or error is None:
                continue
            edge = (min(qargs), max(qargs))
            two_qubit[edge] = min(two_qubit.get(edge, math.inf), error)
    return two_qubit


def _target_error_maps(backend: Any) -> tuple[dict[int, float], dict[PhysicalEdge, float]]:
    """Read finite readout and minimum two-qubit gate errors from ``backend.target``."""

    target = getattr(backend, "target", None)
    if target is None:
        return {}, {}
    names = set(getattr(target, "operation_names", ()) or ())
    return _target_readout_errors(target, names), _target_two_qubit_errors(target, names)


def _properties_faulty(backend: Any) -> tuple[set[int], set[PhysicalEdge]]:
    """Faulty qubits and two-qubit couplers reported by ``backend.properties()``."""

    qubits: set[int] = set()
    couplers: set[PhysicalEdge] = set()
    method = getattr(backend, "properties", None)
    if not callable(method):
        return qubits, couplers
    try:
        properties = method()
    except Exception:  # noqa: BLE001 - provider dependent
        return qubits, couplers
    if properties is None:
        return qubits, couplers
    try:
        qubits.update(int(q) for q in properties.faulty_qubits())
    except Exception:  # noqa: BLE001 - not every properties object has it
        pass
    try:
        for gate in properties.faulty_gates():
            pair = tuple(int(q) for q in getattr(gate, "qubits", ()))
            if len(pair) == 2:
                couplers.add((min(pair), max(pair)))
    except Exception:  # noqa: BLE001 - not every properties object has it
        pass
    return qubits, couplers


def qubit_error_scores(backend: Any) -> dict[int, float]:
    """Heuristic per-qubit cost from ``backend.target`` (lower is better).

    ``score(q) = readout_error(q) + sum of two-qubit gate errors over the
    coupling edges incident to q`` (for each edge the smallest error over its
    directions and over the target's two-qubit operations). Missing or
    non-finite readout (two-qubit) errors are replaced by the median of the
    known readout (two-qubit) errors, or 0 when none is known, so the function
    never fails on incomplete calibration data. A broken coupler (error 1.0 in
    IBM calibrations) adds its full error to both end qubits, so patches avoid
    its neighbourhood where they can: a failed two-qubit calibration often
    points to a defect on one of the two qubits. :func:`embed_honeycomb` in
    any case never places a gate on it (:func:`faulty_components`).
    """

    edges = coupling_edges_from_backend(backend)
    target = getattr(backend, "target", None)
    num_qubits = getattr(backend, "num_qubits", None) or getattr(target, "num_qubits", None)
    if not num_qubits:
        num_qubits = 1 + max((v for _, v in edges), default=-1)

    readout, two_qubit = _target_error_maps(backend)
    default_readout = median(readout.values()) if readout else 0.0
    default_two_qubit = median(two_qubit.values()) if two_qubit else 0.0
    scores = {q: float(readout.get(q, default_readout)) for q in range(int(num_qubits))}
    for edge in edges:
        error = two_qubit.get(edge, default_two_qubit)
        for q in edge:
            scores[q] = scores.get(q, default_readout) + float(error)
    return scores


def faulty_components(
    backend: Any,
    *,
    max_coupler_error: float = MAX_COUPLER_ERROR,
    max_readout_error: float = MAX_READOUT_ERROR,
) -> tuple[frozenset[int], frozenset[PhysicalEdge]]:
    """Qubits and couplers of ``backend`` that a patch must not use.

    A coupler is faulty when its smallest two-qubit error (over directions and
    two-qubit operations) is at least ``max_coupler_error``, or when
    ``backend.properties().faulty_gates()`` lists a two-qubit gate on it.
    A qubit is faulty when its readout error is at least ``max_readout_error``
    or ``backend.properties().faulty_qubits()`` lists it. Couplers are returned
    as sorted pairs. Without calibration data nothing is faulty.
    """

    readout, two_qubit = _target_error_maps(backend)
    qubits = {q for q, error in readout.items() if error >= max_readout_error}
    couplers = {edge for edge, error in two_qubit.items() if error >= max_coupler_error}
    flagged_qubits, flagged_couplers = _properties_faulty(backend)
    qubits |= flagged_qubits
    couplers |= flagged_couplers
    return frozenset(qubits), frozenset(couplers)


# --------------------------------------------------------------------------
# Embedding


def _validate_embedding_edges(
    num_spins: int, edges: tuple[tuple[int, int], ...], bonds: tuple[int, ...]
) -> None:
    if num_spins == 0:
        raise ValueError("An embedding needs at least one spin.")
    if len(bonds) != len(edges):
        raise ValueError("bond_ancillas must contain one qubit per edge.")
    for u, v in edges:
        if not 0 <= u < v < num_spins:
            raise ValueError(f"Edge {(u, v)} must satisfy 0 <= u < v < {num_spins}.")
    if len(set(edges)) != len(edges):
        raise ValueError("edges must be distinct.")


def _validate_embedding_qubits(
    spins: tuple[int, ...],
    edges: tuple[tuple[int, int], ...],
    bonds: tuple[int, ...],
    fields: tuple[int | None, ...],
    reuse: tuple[int | None, ...],
) -> None:
    n = len(spins)
    if len(fields) != n or len(reuse) != n:
        raise ValueError("field_ancillas and field_reuse_bonds need one entry per spin.")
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
        _validate_embedding_edges(len(spins), edges, bonds)
        _validate_embedding_qubits(spins, edges, bonds, fields, reuse)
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

        return check_layout_on_backend(self, backend)

    def _repr_html_(self) -> str:
        from .display import embedding_html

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
            faulty_qubits, faulty_couplers = faulty_components(edges)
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


# --------------------------------------------------------------------------
# Circuit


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
    ``input_strategy`` is ``"measure_plus"``, ``"zero"`` or ``"basis"`` (module
    docstring); ``basis_bits`` (one 0/1 per spin) is required for ``"basis"``
    and refused otherwise. ``gate_order`` is ``"pinned"`` (default) or
    ``"compact"`` (module docstring): it only reorders commuting gates and adds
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


def _layout_targets(
    bundle_or_embedding: CircuitBundle | HoneycombEmbedding,
) -> tuple[list[int], list[tuple[str, int, int]], bool] | None:
    """Extract ``(used_qubits, labelled_pairs, dynamic)``, or ``None`` if no physical layout."""

    if isinstance(bundle_or_embedding, HoneycombEmbedding):
        embedding = bundle_or_embedding
        pairs = [(f"{a}-{b}", a, b) for a, b in embedding.interaction_edges()]
        return list(embedding.physical_qubits), pairs, embedding.is_dynamic
    if isinstance(bundle_or_embedding, CircuitBundle):
        bundle = bundle_or_embedding
        if bundle.physical_layout is None:
            return None
        layout = bundle.physical_layout
        pairs = [
            (f"logical {i}-{j}", layout[i], layout[j]) for i, j in logical_two_qubit_pairs(bundle)
        ]
        return list(layout), pairs, "reset" in bundle.circuit.count_ops()
    raise TypeError("Pass a CircuitBundle or a HoneycombEmbedding.")


def _check_interaction_edges(
    pairs: Sequence[tuple[str, int, int]],
    coupling: set[PhysicalEdge],
    broken: frozenset[PhysicalEdge],
    name: str,
) -> list[str]:
    problems: list[str] = []
    reported: set[PhysicalEdge] = set()
    for label, p, q in pairs:
        edge = (min(p, q), max(p, q))
        if edge in reported:
            continue
        if edge not in coupling:
            reported.add(edge)
            problems.append(
                f"Interaction {label} -> physical ({p}, {q}) is not a coupling edge of {name}."
            )
        elif edge in broken:
            reported.add(edge)
            problems.append(
                f"Interaction {label} -> physical ({p}, {q}) uses a broken coupler of {name} "
                f"(two-qubit error >= {MAX_COUPLER_ERROR} or flagged faulty); re-embed the patch."
            )
    return problems


def _check_target_capabilities(
    target: Any, used: Sequence[int], dynamic: bool, name: str
) -> list[str]:
    if target is None:
        return []
    problems: list[str] = []
    names = set(getattr(target, "operation_names", ()) or ())
    if "measure" not in names:
        problems.append(f"{name} does not support measurement.")
    else:
        measurable = {qargs[0] for qargs in target["measure"] if qargs}
        missing = sorted(q for q in used if q not in measurable)
        if missing:
            problems.append(f"Qubits {missing} cannot be measured on {name}.")
    if dynamic and "reset" not in names:
        problems.append(f"The circuit reuses ancillas (reset) but {name} has no reset.")
    return problems


def check_layout_on_backend(
    bundle_or_embedding: CircuitBundle | HoneycombEmbedding,
    backend: Any,
) -> list[str]:
    """List the reasons a fixed layout cannot run SWAP-free on ``backend``.

    An empty list means every two-qubit interaction maps to a coupling edge
    that is not broken (:func:`faulty_components`), every used qubit exists,
    can be measured and is not flagged faulty by the backend properties, and
    reset is available when the circuit is dynamic. A layout built for one
    device is generally invalid on another (e.g. FakeFez vs FakeTorino), and
    a saved layout can go stale on the same device when a coupler breaks.
    Qubits with a high readout error are not reported (they run, with a
    large readout correction); :func:`embed_honeycomb` avoids them.
    """

    coupling = set(coupling_edges_from_backend(backend))
    name = _backend_name(backend) or type(backend).__name__
    target = getattr(backend, "target", None)
    num_qubits = getattr(backend, "num_qubits", None) or (
        1 + max((v for _, v in coupling), default=-1)
    )
    extracted = _layout_targets(bundle_or_embedding)
    if extracted is None:
        return ["The bundle has no physical_layout; nothing to check."]
    used, pairs, dynamic = extracted

    problems = [
        f"Qubit {qubit} does not exist on {name} ({num_qubits} qubits)."
        for qubit in used
        if not 0 <= qubit < int(num_qubits)
    ]
    flagged, broken = faulty_components(backend, max_readout_error=math.inf)
    problems.extend(_check_interaction_edges(pairs, coupling, broken, name))
    faulty_used = sorted(set(used) & set(flagged))
    if faulty_used:
        problems.append(f"Qubits {faulty_used} are flagged faulty on {name}; re-embed the patch.")
    problems.extend(_check_target_capabilities(target, used, dynamic, name))
    return problems


def heavy_hex_resource_table(
    embeddings: Sequence[HoneycombEmbedding],
) -> list[dict[str, Any]]:
    """Summaries of several embeddings (convenience for plans and notebooks)."""

    return [embedding.summary() for embedding in embeddings]


__all__ = [
    "EMBEDDING_FORMAT",
    "MAX_COUPLER_ERROR",
    "MAX_READOUT_ERROR",
    "HEAVY_HEX_GATE_ORDERS",
    "HEAVY_HEX_INPUT_STRATEGIES",
    "HoneycombEmbedding",
    "build_heavy_hex_bundle",
    "check_layout_on_backend",
    "coupling_edges_from_backend",
    "embed_honeycomb",
    "embedding_from_bundle",
    "faulty_components",
    "heavy_hex_resource_table",
    "logical_two_qubit_pairs",
    "qubit_error_scores",
]
