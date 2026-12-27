"""Physical TFIM model specifications and exact system Hamiltonians.

Term convention (shared by every circuit builder and decoder): bond terms
``Z_u Z_v`` come first, one per ``lattice.edges`` entry and in that order,
then field terms ``X_v`` in vertex order. The signed coefficient of a bond is
``gamma_b * sigma_b`` (``sigma_b`` = compiled bond sign) and of a field
``eta_v``.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from functools import lru_cache
from typing import Any, Mapping, Sequence

import numpy as np

from .topology import GraphLattice, RectangularLattice, lattice_from_description


def _coefficient_tuple(value: float | Sequence[float], length: int, name: str) -> tuple[float, ...]:
    array = np.asarray(value, dtype=float)
    if array.ndim == 0:
        return (float(array),) * length
    if array.shape != (length,):
        raise ValueError(f"{name} must be a scalar or a length-{length} sequence.")
    return tuple(float(item) for item in array)


@dataclass(frozen=True)
class Term:
    index: int
    kind: str
    sites: tuple[int, ...]
    coefficient: float
    compiled_sign: int = 1

    @property
    def signed_coefficient(self) -> float:
        return self.coefficient * self.compiled_sign


@dataclass(frozen=True)
class TFIMSpec:
    """Random-sign TFIM ``H = sum_b gamma_b sigma_b Z_u Z_v + sum_v eta_v X_v``.

    ``lattice`` is a :class:`RectangularLattice` or a :class:`GraphLattice`;
    ``terms`` follows the module-level term convention (bonds in
    ``lattice.edges`` order, then fields in vertex order).
    """

    lattice: RectangularLattice | GraphLattice
    gamma: tuple[float, ...]
    eta: tuple[float, ...]
    compiled_bond_signs: tuple[int, ...]
    terms: tuple[Term, ...] = field(init=False)

    def __post_init__(self) -> None:
        object.__setattr__(self, "gamma", tuple(float(value) for value in self.gamma))
        object.__setattr__(self, "eta", tuple(float(value) for value in self.eta))
        object.__setattr__(
            self,
            "compiled_bond_signs",
            tuple(int(sign) for sign in self.compiled_bond_signs),
        )
        if len(self.gamma) != self.lattice.num_edges:
            raise ValueError("gamma must contain one value per lattice edge.")
        if len(self.eta) != self.lattice.num_vertices:
            raise ValueError("eta must contain one value per lattice vertex.")
        if len(self.compiled_bond_signs) != self.lattice.num_edges:
            raise ValueError("compiled_bond_signs must contain one sign per edge.")
        if any(sign not in (-1, 1) for sign in self.compiled_bond_signs):
            raise ValueError("compiled_bond_signs must contain only +1 and -1.")

        terms: list[Term] = []
        for index, (edge, coefficient, sign) in enumerate(
            zip(self.lattice.edges, self.gamma, self.compiled_bond_signs)
        ):
            terms.append(Term(index, "ZZ", edge, coefficient, sign))
        offset = self.lattice.num_edges
        for vertex, coefficient in enumerate(self.eta):
            terms.append(Term(offset + vertex, "X", (vertex,), coefficient, 1))
        object.__setattr__(self, "terms", tuple(terms))

    @classmethod
    def from_lattice(
        cls,
        lattice: RectangularLattice | GraphLattice,
        gamma: float | Sequence[float] = np.pi / 4,
        eta: float | Sequence[float] = np.pi / 4,
        compiled_bond_signs: Sequence[int] | None = None,
    ) -> "TFIMSpec":
        """Build a spec on an existing lattice.

        ``gamma`` (per edge, in ``lattice.edges`` order) and ``eta`` (per
        vertex) are scalars or sequences; ``compiled_bond_signs`` defaults to
        all ``+1``.
        """

        compiled = (
            (1,) * lattice.num_edges
            if compiled_bond_signs is None
            else tuple(int(sign) for sign in compiled_bond_signs)
        )
        return cls(
            lattice=lattice,
            gamma=_coefficient_tuple(gamma, lattice.num_edges, "gamma"),
            eta=_coefficient_tuple(eta, lattice.num_vertices, "eta"),
            compiled_bond_signs=compiled,
        )

    @classmethod
    def rectangular(
        cls,
        rows: int,
        cols: int,
        gamma: float | Sequence[float] = np.pi / 4,
        eta: float | Sequence[float] = np.pi / 4,
        compiled_bond_signs: Sequence[int] | None = None,
        boundary: str = "open",
    ) -> "TFIMSpec":
        return cls.from_lattice(
            RectangularLattice(rows, cols, boundary=boundary),
            gamma=gamma,
            eta=eta,
            compiled_bond_signs=compiled_bond_signs,
        )

    @classmethod
    def from_graph(
        cls,
        num_sites: int,
        edges: Sequence[Sequence[int]],
        cycles: Sequence[Sequence[int]] | None = None,
        name: str = "graph",
        gamma: float | Sequence[float] = np.pi / 4,
        eta: float | Sequence[float] = np.pi / 4,
        compiled_bond_signs: Sequence[int] | None = None,
    ) -> "TFIMSpec":
        """Build a spec on a :class:`GraphLattice` (``cycles`` are edge-index tuples)."""

        return cls.from_lattice(
            GraphLattice(num_sites, tuple(tuple(edge) for edge in edges), cycles=cycles, name=name),
            gamma=gamma,
            eta=eta,
            compiled_bond_signs=compiled_bond_signs,
        )

    def describe(self) -> dict[str, Any]:
        """JSON-serialisable description; :meth:`from_description` inverts it exactly.

        Floats are stored as Python floats, so ``json.dumps``/``json.loads``
        preserves them bit for bit.
        """

        return {
            "model": "tfim",
            "lattice": self.lattice.describe(),
            "gamma": [float(value) for value in self.gamma],
            "eta": [float(value) for value in self.eta],
            "compiled_bond_signs": [int(sign) for sign in self.compiled_bond_signs],
        }

    @classmethod
    def from_description(cls, description: Mapping[str, Any]) -> "TFIMSpec":
        """Rebuild a spec from :meth:`describe` output."""

        if not isinstance(description, Mapping):
            raise ValueError("A TFIMSpec description must be a mapping.")
        model = description.get("model", "tfim")
        if model != "tfim":
            raise ValueError(f"Unsupported model {model!r}; expected 'tfim'.")
        missing = [
            key
            for key in ("lattice", "gamma", "eta", "compiled_bond_signs")
            if key not in description
        ]
        if missing:
            raise ValueError(f"TFIMSpec description is missing keys {missing}.")
        return cls(
            lattice=lattice_from_description(description["lattice"]),
            gamma=tuple(float(value) for value in description["gamma"]),
            eta=tuple(float(value) for value in description["eta"]),
            compiled_bond_signs=tuple(int(sign) for sign in description["compiled_bond_signs"]),
        )

    @property
    def num_system_qubits(self) -> int:
        return self.lattice.num_vertices

    @property
    def num_terms(self) -> int:
        return len(self.terms)

    @property
    def num_bond_terms(self) -> int:
        return self.lattice.num_edges

    def branch_hamiltonian(
        self,
        bond_signs: Sequence[int],
        field_signs: Sequence[int],
    ) -> np.ndarray:
        bonds = tuple(int(sign) for sign in bond_signs)
        fields = tuple(int(sign) for sign in field_signs)
        if len(bonds) != self.num_bond_terms:
            raise ValueError("bond_signs must contain one sign per bond term.")
        if len(fields) != self.num_system_qubits:
            raise ValueError("field_signs must contain one sign per field term.")
        if any(sign not in (-1, 1) for sign in (*bonds, *fields)):
            raise ValueError("Branch signs must contain only +1 and -1.")

        dimension = 2**self.num_system_qubits
        hamiltonian = np.zeros((dimension, dimension), dtype=complex)
        basis = np.arange(dimension, dtype=np.int64)

        for coefficient, sign, (u, v) in zip(
            self.gamma, bonds, self.lattice.edges
        ):
            z_u = 1 - 2 * ((basis >> u) & 1)
            z_v = 1 - 2 * ((basis >> v) & 1)
            hamiltonian[basis, basis] += coefficient * sign * z_u * z_v

        for vertex, (coefficient, sign) in enumerate(zip(self.eta, fields)):
            flipped = basis ^ (1 << vertex)
            hamiltonian[flipped, basis] += coefficient * sign
        return hamiltonian

    def clean_hamiltonian(self) -> np.ndarray:
        return self.branch_hamiltonian(
            self.compiled_bond_signs,
            (1,) * self.num_system_qubits,
        )


@lru_cache(maxsize=None)
def pauli_term_matrix(kind: str, sites: tuple[int, ...], num_qubits: int) -> np.ndarray:
    """Dense ``ZZ`` or ``X`` term on ``num_qubits`` qubits: a cached, read-only array."""

    dimension = 2**num_qubits
    matrix = np.zeros((dimension, dimension), dtype=complex)
    basis = np.arange(dimension, dtype=np.int64)
    if kind == "ZZ":
        u, v = sites
        values = (1 - 2 * ((basis >> u) & 1)) * (1 - 2 * ((basis >> v) & 1))
        matrix[basis, basis] = values
    elif kind == "X":
        (vertex,) = sites
        matrix[basis ^ (1 << vertex), basis] = 1.0
    else:
        raise ValueError(f"Unsupported term kind: {kind!r}.")
    matrix.flags.writeable = False  # every later call returns this same array
    return matrix


def local_pauli_unitary(
    x_signs: Sequence[int],
    z_signs: Sequence[int],
) -> np.ndarray:
    """Build a system unitary from local X and Z conjugations.

    A sign of ``-1`` means apply that Pauli. Global phases are irrelevant for
    the gauge-covariance comparisons performed by the package.
    """

    x_signs = tuple(int(sign) for sign in x_signs)
    z_signs = tuple(int(sign) for sign in z_signs)
    if len(x_signs) != len(z_signs):
        raise ValueError("x_signs and z_signs must have the same length.")
    identity = np.eye(2, dtype=complex)
    x_matrix = np.array([[0, 1], [1, 0]], dtype=complex)
    z_matrix = np.array([[1, 0], [0, -1]], dtype=complex)
    local = []
    for x_sign, z_sign in zip(x_signs, z_signs):
        operator = identity
        if x_sign == -1:
            operator = x_matrix @ operator
        if z_sign == -1:
            operator = z_matrix @ operator
        local.append(operator)
    result = np.array([[1.0 + 0.0j]])
    for operator in reversed(local):
        result = np.kron(result, operator)
    return result

