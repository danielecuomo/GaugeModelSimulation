"""Cross-checks between the TFIM/XY API and the ancilla-resolved API."""

from __future__ import annotations

import unittest
import warnings

import numpy as np
from qiskit.quantum_info import Operator
from scipy.sparse import SparseEfficiencyWarning

from gauge_simulation import models
from gauge_simulation.ancilla_resolved import (
    ITEProtocol,
    TFIMSpec,
    clean_ground_energy,
)
from gauge_simulation.ancilla_resolved.circuits import build_tfim_circuit


class IntegrationTests(unittest.TestCase):
    """Both APIs agree on the exact energy and on the circuit operator."""

    def test_uniform_tfim_exact_energy_agrees(self) -> None:
        model = models.build_hamiltonian("tfim", [1, 2], trotter_steps=1)
        extension = TFIMSpec.rectangular(rows=1, cols=2)
        self.assertAlmostEqual(
            model.exact_ground_state(), clean_ground_energy(extension)
        )

    def test_linear_coherent_circuit_matches_the_models_primitive(self) -> None:
        beta = 0.75
        model = models.build_hamiltonian("tfim", [1, 2], trotter_steps=1)
        model_circuit = model.qc.assign_parameters(
            {
                model.params["gamma"]: np.pi / 4,
                model.params["eta"]: np.pi / 4,
                model.params["beta"]: -beta,
            }
        )
        extension_circuit = build_tfim_circuit(
            TFIMSpec.rectangular(rows=1, cols=2),
            ITEProtocol(
                beta=beta,
                steps=1,
                angle_mapping="linear",
                architecture="coherent_reuse",
                input_mode="purification",
            ),
        ).circuit

        # Operator() builds each PauliEvolutionGate's matrix with
        # scipy.sparse.linalg.expm on a CSR matrix; SciPy converts it to CSC and
        # warns twice (Qiskit 2.5.2, unchanged on main). The matrix is the same,
        # so the warning is silenced here only, as in the executors.
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", category=SparseEfficiencyWarning)
            model_operator = Operator(model_circuit).data
            extension_operator = Operator(extension_circuit).data
        self.assertTrue(np.allclose(model_operator, extension_operator))


if __name__ == "__main__":  # pragma: no cover
    unittest.main()
