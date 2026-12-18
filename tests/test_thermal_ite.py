"""thermal_ite: the TFIM/XY model API of the thermal-ITE method on the shared code.

The reference values come from the implementation that had its own circuit builder and
Kronecker-product Hamiltonians, before thermal_ite used the shared circuits and exact
solvers; these tests pin that the switch changed no number.
"""

from __future__ import annotations

import numpy as np
import pytest
from qiskit.quantum_info import Statevector

from gauge_simulation.thermal_ite import build_hamiltonian

# Statevector builds each PauliEvolutionGate's matrix with scipy.sparse.linalg.expm on a CSR
# matrix, and SciPy warns that it converts it to CSC; the matrix is the same.
pytestmark = pytest.mark.filterwarnings("ignore::scipy.sparse.SparseEfficiencyWarning")

# (model, lattice, Trotter steps): exact ground energy, noise-free (<H>, <H^2>) of the circuit at
# beta = 1.4, circuit width, and the number of Pauli terms in the observables H and H^2.
REFERENCE = {
    ("tfim", (1, 2), 1): (-1.756203682760182, (-1.5438226618798838, 2.829976594829916), 7, 3, 2),
    ("tfim", (2, 2), 2): (-4.104688611908123, (-3.694567661616495, 14.497810729106734), 16, 8, 21),
    ("xy", (1, 3), 2): (-2.2214414690791844, (-2.1778233048006426, 4.838858273738732), 10, 4, 5),
    ("xy", (2, 2), 1): (-4.442882938158367, (-2.958856471493199, 11.67480329576921), 16, 8, 21),
}

# Exact <H>(beta) of the 2x2 TFIM on beta = linspace(0, 1.4, 8).
TFIM_2X2_THERMAL = [
    0.0,
    -0.9744264779490714,
    -1.868420947063213,
    -2.5993575043042267,
    -3.1265196728036515,
    -3.4703598996181433,
    -3.6814644542698054,
    -3.807893989175298,
]


@pytest.mark.parametrize("key", sorted(REFERENCE))
def test_energies_and_circuits_match_the_reference(key: tuple[str, tuple[int, int], int]) -> None:
    model_name, size, steps = key
    ground, (energy, energy_sq), width, h_terms, h_sq_terms = REFERENCE[key]
    model = build_hamiltonian(model_name, list(size), trotter_steps=steps)

    assert model.exact_ground_state() == pytest.approx(ground, rel=1e-12)
    circuit = model.circuit(1.4)
    assert circuit.num_qubits == width
    assert (len(model.H_op), len(model.H_sq_op)) == (h_terms, h_sq_terms)
    state = Statevector(circuit)
    assert float(np.real(state.expectation_value(model.H_op))) == pytest.approx(energy, rel=1e-9)
    assert float(np.real(state.expectation_value(model.H_sq_op))) == pytest.approx(energy_sq, rel=1e-9)


def test_exact_thermal_curve_matches_the_reference() -> None:
    model = build_hamiltonian("tfim", [2, 2], trotter_steps=2)
    curve = model.get_exact_thermal_quantities(np.linspace(0.0, 1.4, 8))["thermal_avgs"]
    assert np.allclose(curve, TFIM_2X2_THERMAL, rtol=1e-12, atol=1e-12)


def test_xy_circuit_energy_splits_into_zz_and_xx_terms() -> None:
    model = build_hamiltonian("xy", [2, 2], trotter_steps=1)
    assert len(model.hamiltonian_terms_0) == len(model.hamiltonian_terms_1) == 4
    assert all(term.count("Z") == 3 for term in model.hamiltonian_terms_0)
    assert all(term.count("X") == 2 and term.count("Z") == 1 for term in model.hamiltonian_terms_1)
