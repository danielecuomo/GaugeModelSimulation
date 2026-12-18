# gauge_simulation/thermal_ite/xy.py
"""XY model of the thermal-ITE method: circuit, circuit observables and exact Hamiltonian.

The shared code builds the TFIM circuit (:func:`gauge_simulation.circuits.build_tfim_circuit`);
the XY model, with ZZ and XX bond terms of equal coefficient gamma, exists only here.

Register of ``n`` spins and ``E`` bonds: system qubits ``0..n-1``, one ancilla per ZZ term
(``n..n+E-1``), one per XX term (``n+E..n+2E-1``) and ``n`` purification qubits at the end.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
from qiskit import QuantumCircuit
from qiskit.circuit import Parameter
from qiskit.circuit.library import PauliEvolutionGate
from qiskit.quantum_info import SparsePauliOp


def xy_circuit(
    num_sites: int, edges: Sequence[tuple[int, int]], trotter_steps: int
) -> tuple[QuantumCircuit, Parameter, Parameter]:
    """Return the XY imaginary-time circuit with free parameters ``(circuit, beta, gamma)``.

    Bind ``gamma`` to the coupling and ``beta`` to minus the inverse temperature.
    """
    total = 2 * num_sites + 2 * len(edges)
    gamma = Parameter("γ")
    beta = Parameter("β")
    X = SparsePauliOp("X")
    Z = SparsePauliOp("Z")
    zzz = PauliEvolutionGate(Z ^ Z ^ Z, time=(beta / (2 * trotter_steps)) * gamma)
    zxx = PauliEvolutionGate(Z ^ X ^ X, time=(beta / (2 * trotter_steps)) * gamma)

    circuit = QuantumCircuit(total)
    # Maximally mixed system state through purification
    for site in range(num_sites):
        circuit.h(site)
        circuit.cx(site, total - 1 - site)
    circuit.barrier()
    # Ancillas in |+>
    for qubit in range(num_sites, total - num_sites):
        circuit.h(qubit)
    circuit.barrier()
    for _ in range(trotter_steps):
        for index, (a, b) in enumerate(edges):
            circuit.append(zzz, [a, b, num_sites + index])
            circuit.append(zxx, [a, b, num_sites + index + len(edges)])
        circuit.barrier()
    # Rotate the ancillas to the measurement basis
    for qubit in range(num_sites, total - num_sites):
        circuit.sx(qubit)
    return circuit, beta, gamma


def xy_observable_terms(
    num_sites: int, edges: Sequence[tuple[int, int]]
) -> tuple[list[str], list[str]]:
    """Return the circuit-energy Pauli strings ``(ZZ-with-ancilla, XX-with-ancilla)``.

    Strings are little-endian, as Qiskit expects; each carries the Z of its term's ancilla.
    """
    total = 2 * num_sites + 2 * len(edges)
    zz_terms, xx_terms = [], []
    for index, (a, b) in enumerate(edges):
        term = ["I"] * total
        term[a], term[b], term[num_sites + index] = "Z", "Z", "Z"
        zz_terms.append("".join(term)[::-1])
    for index, (a, b) in enumerate(edges):
        term = ["I"] * total
        term[a], term[b], term[num_sites + len(edges) + index] = "X", "X", "Z"
        xx_terms.append("".join(term)[::-1])
    return zz_terms, xx_terms


def xy_system_hamiltonian(
    num_sites: int, edges: Sequence[tuple[int, int]], gamma: float
) -> np.ndarray:
    """Return the dense XY Hamiltonian ``gamma * sum_bonds (Z Z + X X)`` on the system qubits."""
    terms = []
    for a, b in edges:
        for pauli in ("Z", "X"):
            term = ["I"] * num_sites
            term[a] = term[b] = pauli
            terms.append("".join(term)[::-1])
    operator = SparsePauliOp(terms, coeffs=np.full(len(terms), gamma, dtype=np.complex128))
    return operator.to_matrix()
