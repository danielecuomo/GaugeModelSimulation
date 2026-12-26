"""The ancilla-Pauli circuit primitive: one term of the Hamiltonian and its ancilla."""

from __future__ import annotations

import numpy as np
from qiskit.circuit.library import PauliEvolutionGate
from qiskit.quantum_info import SparsePauliOp

from ..models import Term


def ite_angle(
    beta: float,
    steps: int,
    signed_coefficient: float,
    mapping: str,
) -> float:
    """Return the angle ``theta`` of ``exp(-i theta P Z_ancilla)`` for one term ``c * P``.

    ``c`` is ``signed_coefficient``. ``"linear"`` gives ``-beta * c / (2 * steps)`` and
    ``"exact_kraus"`` the arctan(tanh) of it. With ``"exact_kraus"`` the ancilla outcome
    ``s`` (+1 for bit 0, -1 for bit 1) applies exactly ``exp(-beta * s * c * P / (2 * steps))``
    to the system, up to a factor; with ``"linear"`` it does so to first order in ``beta``.
    """

    value = -float(beta) * float(signed_coefficient) / (2 * int(steps))
    if mapping == "linear":
        return value
    if mapping == "exact_kraus":
        return float(np.arctan(np.tanh(value)))
    raise ValueError("mapping must be 'linear' or 'exact_kraus'.")


def evolution_gate_for_term(term: Term, beta: float, steps: int, mapping: str):
    angle = ite_angle(beta, steps, term.signed_coefficient, mapping)
    if term.kind == "ZZ":
        operator = SparsePauliOp("ZZZ")
    elif term.kind == "X":
        # Qiskit labels are little-endian: appended as [system, ancilla], this is
        # X_system Z_ancilla.
        operator = SparsePauliOp("ZX")
    else:
        raise ValueError(f"Unsupported term kind: {term.kind!r}.")
    return PauliEvolutionGate(operator, time=angle)


def append_term_interaction(
    circuit,
    term: Term,
    ancilla: int,
    beta: float,
    steps: int,
    mapping: str,
) -> None:
    gate = evolution_gate_for_term(term, beta, steps, mapping)
    if term.kind == "ZZ":
        circuit.append(gate, [term.sites[0], term.sites[1], ancilla])
    else:
        circuit.append(gate, [term.sites[0], ancilla])

