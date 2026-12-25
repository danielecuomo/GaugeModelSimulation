# gauge_simulation/thermal_ite/hamiltonian.py

from __future__ import annotations

import numpy as np
import math
from numpy import pi
import matplotlib.pyplot as plt
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import curve_fit

from qiskit import QuantumCircuit
from qiskit_aer import AerSimulator
from qiskit.transpiler import generate_preset_pass_manager
from qiskit.quantum_info import SparsePauliOp

from ..circuits import build_tfim_circuit
from ..models import TFIMSpec
from ..protocols import ITEProtocol
from ..simulation import clean_spectrum
from ..topology import RectangularLattice
from .xy import xy_circuit, xy_observable_terms, xy_system_hamiltonian

COUPLING = pi / 4  # gamma = eta = pi/4 for every term


def thermal_average_H_H2(beta: float, lambda_n: np.ndarray) -> tuple[float, float]:
    """Thermal averages ``(<H>, <H^2>)`` at ``beta`` from the eigenvalues ``lambda_n``."""
    w = np.exp(-beta * lambda_n)
    Z_f = np.sum(w)
    H = float(np.sum(w * lambda_n) / Z_f)
    H2 = float(np.sum(w * lambda_n**2) / Z_f)
    return H, H2


def exp_func(beta: np.ndarray | float, a: float, b: float, c: float) -> np.ndarray | float:
    """Exponential decay ``a * exp(-beta * b) + c``, fitted to <H>(beta)."""
    return a * np.exp(-beta * b) + c


def compute_free_energy_and_entropy(beta: np.ndarray, thermal_H: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    r"""Constant-free free energy and entropy from thermal averages.

    .. math::

        \tilde F(\beta) = \frac{1}{\beta} \int_{\beta_0}^{\beta} \langle H \rangle(\beta')\, d\beta', \qquad
        \tilde S(\beta) = \beta\,(\langle H \rangle(\beta) - \tilde F(\beta)).

    Both omit the additive constant :math:`A/\beta` of the true free energy, so simulated and
    exact curves compare without it. ``beta`` must be increasing; its first point (usually
    0) is dropped, so the results correspond to ``beta[1:]``.
    """
    beta_tilde = beta[1:]
    thermal_H_tilde = thermal_H[1:]
    F_tilde = 1/beta_tilde * (cumulative_trapezoid(thermal_H_tilde, beta_tilde, initial=0.0))
    S_tilde = beta_tilde * (thermal_H_tilde - F_tilde)
    return F_tilde, S_tilde


def _tfim_observable_terms(num_sites: int, edges: list[tuple[int, int]]) -> tuple[list[str], list[str]]:
    """Circuit-energy Pauli strings of the TFIM: ``(ZZ-with-ancilla, X-with-ancilla)``, little-endian."""
    total = 2 * num_sites + num_sites + len(edges)
    zz_terms, x_terms = [], []
    for index, (a, b) in enumerate(edges):
        term = ['I'] * total
        term[a], term[b], term[num_sites + index] = 'Z', 'Z', 'Z'
        zz_terms.append(''.join(term)[::-1])
    for site in range(num_sites):
        term = ['I'] * total
        term[site], term[num_sites + len(edges) + site] = 'X', 'Z'
        x_terms.append(''.join(term)[::-1])
    return zz_terms, x_terms


class GaugeModel:
    r"""
    Unified container for a Generalized TFIM or XY model, holding both the 
    exact Hamiltonian and the Qiskit-based simulation circuit.

    Attributes
    ----------
    model : str
        'tfim' or 'xy'.
    lattice_size : list[int]
        [rows, cols] defining the lattice geometry.
    trotter_steps : int
        Number of Trotter steps used in the circuit.
    num_qubits : int
        Number of system qubits (rows * cols).
    H_op : SparsePauliOp
        The Qiskit Hamiltonian observable for $\langle H \rangle$.
    H_sq_op : SparsePauliOp
        The Qiskit Hamiltonian squared observable for $\langle H^2 \rangle$.
    hamiltonian_terms_0, hamiltonian_terms_1 : list[str]
        Pauli strings of the circuit energy: the ZZ terms, then the X (TFIM) or XX (XY)
        terms, each with the Z of its ancilla.

    The circuit at inverse temperature ``beta`` is ``circuit(beta)``. The TFIM circuit comes
    from the shared :func:`~gauge_simulation.circuits.build_tfim_circuit` (linear angles,
    coherent ancilla reuse, purified input); the XY circuit from :mod:`.xy`.
    """

    def __init__(
        self,
        model: str,
        lattice_size: list[int],
        trotter_steps: int,
    ):
        self.model = model.lower()
        self.lattice_size = lattice_size
        self.trotter_steps = trotter_steps
        rows, cols = lattice_size
        self.num_qubits = rows * cols
        self._edges = [tuple(edge) for edge in RectangularLattice(rows, cols).edges]

        if self.model == "tfim":
            self._spec = TFIMSpec.rectangular(rows, cols, gamma=COUPLING, eta=COUPLING)
            self._xy = None
            terms = _tfim_observable_terms(self.num_qubits, self._edges)
        else:
            self._spec = None
            self._xy = xy_circuit(self.num_qubits, self._edges, trotter_steps)
            terms = xy_observable_terms(self.num_qubits, self._edges)
        self.hamiltonian_terms_0, self.hamiltonian_terms_1 = terms

        # Circuit energy and its square, as Qiskit observables
        paulis = self.hamiltonian_terms_0 + self.hamiltonian_terms_1
        self.H_op = SparsePauliOp(paulis, coeffs=np.full(len(paulis), COUPLING, dtype=np.complex128))
        self.H_sq_op = (self.H_op @ self.H_op).simplify()

        self._lambda_n: np.ndarray | None = None

    def circuit(self, beta: float) -> QuantumCircuit:
        r"""The imaginary-time circuit at inverse temperature $\beta$ (couplings $\pi/4$)."""
        if self.model == "tfim":
            protocol = ITEProtocol(
                beta=float(beta),
                steps=self.trotter_steps,
                angle_mapping="linear",
                architecture="coherent_reuse",
                input_mode="purification",
            )
            return build_tfim_circuit(self._spec, protocol).circuit
        circuit, beta_param, gamma_param = self._xy
        return circuit.assign_parameters({gamma_param: COUPLING, beta_param: -float(beta)})

    # ---------- Internal Helpers ----------

    def _compute_spectrum(self):
        """Computes and caches the eigenvalues of the exact Hamiltonian, in ascending order."""
        if self._lambda_n is None:
            if self.model == "tfim":
                self._lambda_n = clean_spectrum(self._spec)
            else:
                H_exact = xy_system_hamiltonian(self.num_qubits, self._edges, COUPLING)
                self._lambda_n = np.linalg.eigvalsh(H_exact)

    # ---------- Exact Calculation API ----------

    def exact_ground_state(self) -> float:
        r"""Ground-state energy $\lambda_0$ (E_min)."""
        self._compute_spectrum()
        return float(self._lambda_n[0])

    def get_exact_thermal_quantities(self, beta_vals: np.ndarray) -> dict:
        r"""
        Calculates the exact thermal average $\langle H \rangle$, variance, 
        free energy, and entropy for a range of inverse temperatures $\beta$.
        
        Parameters
        ----------
        beta_vals : np.ndarray
            Array of inverse temperatures ($\beta$).
        
        Returns
        -------
        dict
            Contains keys: 'betas', 'thermal_avgs', 'variance', 'free_energy', 'entropy', 
            'free_energy_betas', 'entropy_betas'.
        """
        self._compute_spectrum()
        
        # Calculate $\langle H \rangle$ and $\langle H^2 \rangle$ for all beta values
        H_H2_avgs = [thermal_average_H_H2(beta, self._lambda_n) for beta in beta_vals]
        
        exact_thermal_H_avgs = np.array([H for H, H2 in H_H2_avgs])
        exact_H_sq_avgs = np.array([H2 for H, H2 in H_H2_avgs])
        
        # Calculate Variance $\text{Var}(H) = \langle H^2 \rangle - \langle H \rangle^2$
        exact_variance = exact_H_sq_avgs - (exact_thermal_H_avgs**2)
        
        # Calculate Free Energy $F(\beta)$ and Entropy $S(\beta)$
        # Need at least two points to calculate the integral for Free Energy/Entropy
        if len(beta_vals) > 1:
            exact_free_energy, exact_entropy = compute_free_energy_and_entropy(beta_vals, exact_thermal_H_avgs)
        else:
            exact_free_energy = np.array([])
            exact_entropy = np.array([])

        # Get curve fitting for $\langle H \rangle$
        if len(beta_vals) > 0:
            fit_exact_params, _ = curve_fit(exp_func, beta_vals, exact_thermal_H_avgs, p0=[1, 1, 0])
            fitted_exact_avgs = exp_func(beta_vals, *fit_exact_params)
        else:
            fitted_exact_avgs = np.array([])
            
        return {
            'betas': beta_vals,
            'thermal_avgs': exact_thermal_H_avgs,
            'variance': exact_variance,
            'free_energy': exact_free_energy,
            'entropy': exact_entropy,
            'fitted_exact_avgs': fitted_exact_avgs,
            'free_energy_betas': beta_vals[1:], # $\beta$ values for $F(\beta)$ and $S(\beta)$ (starts at second point !=0)
            'entropy_betas': beta_vals[1:],
        }


    # ---------- Simulation API ----------

    def get_approximate_thermal_quantities(self, beta_vals: np.ndarray, backend=None) -> dict:
        """
        Runs the imaginary-time evolution (ITE) simulation using Qiskit's Estimator 
        for a range of inverse temperatures $\beta$.
        
        Parameters
        ----------
        beta_vals : np.ndarray
            Array of inverse temperatures ($\beta$).
        backend : Qiskit backend to run the simulation on; without one, a statevector AerSimulator.
            
        Returns
        -------
        dict
            Contains keys: 'betas', 'thermal_avgs', 'variance', 'free_energy', 'entropy', 
            'fitted_thermal_avgs', 'free_energy_betas', 'entropy_betas'.
        """
        
        if backend is None:
            backend = AerSimulator(method='statevector')

        # 1. Transpile circuits for all beta values
        pm = generate_preset_pass_manager(backend=backend, optimization_level=3)
        transpile_result = []
        
        for val in beta_vals:
            psi = self.circuit(val)
            isa_psi = pm.run(psi)
            
            # Apply layout to observables
            isa_hamiltonian = self.H_op.apply_layout(isa_psi.layout)
            isa_hamiltonian_sq = self.H_sq_op.apply_layout(isa_psi.layout)
            
            transpile_result.append({
                'beta_val': val, 
                'isa_psi': isa_psi, 
                'isa_hamiltonian': isa_hamiltonian, 
                'isa_hamiltonian_sq': isa_hamiltonian_sq
            })

        # 2. Estimate expectation values (EstimatorV2 is imported here so that
        # importing the package does not load qiskit_ibm_runtime).
        from qiskit_ibm_runtime import EstimatorV2 as Estimator

        estimator = Estimator(mode=backend, options={'default_shots': 10000})

        estimated_store = []
        for item in transpile_result:
            job = estimator.run([(item['isa_psi'], item['isa_hamiltonian'])]).result()[0]
            job_sq = estimator.run([(item['isa_psi'], item['isa_hamiltonian_sq'])]).result()[0]
            expectation_val = job.data.evs
            expectation_val_sq = job_sq.data.evs
            expectation_val_std = job.data.stds
            estimated_variance = expectation_val_sq - (expectation_val**2)
            estimated_store.append((item['beta_val'], expectation_val, expectation_val_sq, estimated_variance, expectation_val_std))

        final_betas, estimated_thermal_avgs, estimated_thermal_avgs_sq, estimated_variance, expectation_val_std = zip(*estimated_store)
        final_betas, estimated_thermal_avgs, expectation_val_std = np.array(final_betas), np.array(estimated_thermal_avgs), np.array(expectation_val_std)



        # Calculate Free Energy $F(\beta)$ and Entropy $S(\beta)$     
        if len(final_betas) > 1:
            sim_free_energy, sim_entropy = compute_free_energy_and_entropy(final_betas, estimated_thermal_avgs)
        else:
            sim_free_energy = np.array([])
            sim_entropy = np.array([])
        
        # Get curve fitting for $\langle H \rangle$
        if len(final_betas) > 1:
            fit_sim_params, _ = curve_fit(exp_func, final_betas, estimated_thermal_avgs, p0=[1, 1, 0])
            fitted_estimated_avgs = exp_func(final_betas, *fit_sim_params)
        else:
            fitted_estimated_avgs = np.array([])

        return {
            'betas': final_betas,
            'thermal_avgs': estimated_thermal_avgs,
            'variance': estimated_variance,
            'free_energy': sim_free_energy,
            'entropy': sim_entropy,
            'fitted_estimated_avgs': fitted_estimated_avgs,
            'free_energy_betas': final_betas[1:],
            'entropy_betas': final_betas[1:],
            'quantum_circuit': self.circuit(final_betas[-1]),
        }
    
    # ---------- Get Approximate Average ----------
    def approximate_thermal_average(self, beta: float) -> float:
        """
        Computes the simulated thermal average <H> for a given beta.
        If beta is infinity, it automatically uses the optimal simulation 
        beta value (1.4) to approximate the ground state.
        """

        effective_beta = 1.4 if math.isinf(beta) or beta > 1.4 else beta
        beta_array = np.array([effective_beta])
        results = self.get_approximate_thermal_quantities(beta_array)
        
        return float(results['thermal_avgs'][0])
    
    def approximate_ground_state(self) -> float:
        """
        Calls approximate_thermal_average with beta = infinity
        
        """

        return self.approximate_thermal_average(math.inf)    
        

    # ---------- Plot QuantumCircuit ----------

    def plot_circuit(self, filename: str = "gauge_circuit.png", beta: float = 1.0, **draw_kwargs) -> str:
        """
        Draws the imaginary-time evolution (ITE) quantum circuit at inverse temperature ``beta``.

        Parameters
        ----------
        filename : str, optional
            The file name to save the image to. Defaults to "gauge_circuit.png".
        beta : float, optional
            Inverse temperature of the drawn circuit. Defaults to 1.0.
        **draw_kwargs :
            Keyword arguments passed directly to QuantumCircuit.draw('mpl', ...).
            Common arguments include: scale, fold, cregbundle.

        Returns
        -------
        str
            The filename of the saved circuit diagram.
        """
        # Define default drawing arguments
        default_kwargs = {
            'output': 'mpl',
            'scale': 0.5, 
            'fold': 1000,
        }
        
        # Merge defaults with user-provided arguments
        merged_kwargs = {**default_kwargs, **draw_kwargs}
        
        # Draw the circuit and save it
        self.circuit(beta).draw(**merged_kwargs)
        plt.show()
        
        return None