# gauge_simulation/thermal_ite/hamiltonian.py

from __future__ import annotations

import warnings

import numpy as np
import math
from numpy import pi
import matplotlib.pyplot as plt
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import OptimizeWarning, curve_fit

from qiskit import QuantumCircuit
from qiskit_aer import AerSimulator
from qiskit.transpiler import generate_preset_pass_manager
from qiskit.quantum_info import SparsePauliOp

from ..circuits import build_tfim_circuit
from ..models import TFIMSpec
from ..protocols import ITEProtocol, check_beta, check_steps
from ..simulation import clean_spectrum
from ..thermodynamics import check_beta_values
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


def _fitted_energies(betas: np.ndarray, energies: np.ndarray) -> np.ndarray:
    """``exp_func`` fitted to <H>(beta), at ``betas``.

    Empty for fewer beta values than its three parameters, and if the fit does not converge.
    """
    if len(betas) < 3:
        return np.array([])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", OptimizeWarning)  # only about the covariance, not used here
        try:
            params, _ = curve_fit(exp_func, betas, energies, p0=[1, 1, 0])
        except RuntimeError:  # the points do not follow an exponential
            return np.array([])
    return exp_func(betas, *params)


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
        if self.model not in ("tfim", "xy"):
            raise ValueError(f"model must be 'tfim' or 'xy'; received {model!r}.")
        self.lattice_size = lattice_size
        self.trotter_steps = check_steps(trotter_steps, "trotter_steps")
        rows, cols = lattice_size
        self.num_qubits = rows * cols
        self._edges = [tuple(edge) for edge in RectangularLattice(rows, cols).edges]

        if self.model == "tfim":
            self._spec = TFIMSpec.rectangular(rows, cols, gamma=COUPLING, eta=COUPLING)
            self._xy = None
            terms = _tfim_observable_terms(self.num_qubits, self._edges)
        else:
            self._spec = None
            self._xy = xy_circuit(self.num_qubits, self._edges, self.trotter_steps)
            terms = xy_observable_terms(self.num_qubits, self._edges)
        self.hamiltonian_terms_0, self.hamiltonian_terms_1 = terms

        # Circuit energy and its square, as Qiskit observables
        paulis = self.hamiltonian_terms_0 + self.hamiltonian_terms_1
        self.H_op = SparsePauliOp(paulis, coeffs=np.full(len(paulis), COUPLING, dtype=np.complex128))
        self.H_sq_op = (self.H_op @ self.H_op).simplify()

        self._lambda_n: np.ndarray | None = None

    def circuit(self, beta: float) -> QuantumCircuit:
        r"""The imaginary-time circuit at inverse temperature $\beta$ (couplings $\pi/4$)."""
        beta = check_beta(beta)
        if self.model == "tfim":
            protocol = ITEProtocol(
                beta=beta,
                steps=self.trotter_steps,
                angle_mapping="linear",
                architecture="coherent_reuse",
                input_mode="purification",
            )
            return build_tfim_circuit(self._spec, protocol).circuit
        circuit, beta_param, gamma_param = self._xy
        return circuit.assign_parameters({gamma_param: COUPLING, beta_param: -beta})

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
            'fitted_exact_avgs' (empty without a fit), 'free_energy_betas',
            'entropy_betas'.
        """
        beta_vals = check_beta_values(beta_vals)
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

        return {
            'betas': beta_vals,
            'thermal_avgs': exact_thermal_H_avgs,
            'variance': exact_variance,
            'free_energy': exact_free_energy,
            'entropy': exact_entropy,
            'fitted_exact_avgs': _fitted_energies(beta_vals, exact_thermal_H_avgs),
            'free_energy_betas': beta_vals[1:], # $\beta$ values for $F(\beta)$ and $S(\beta)$ (starts at second point !=0)
            'entropy_betas': beta_vals[1:],
        }


    # ---------- Simulation API ----------

    def get_approximate_thermal_quantities(self, beta_vals: np.ndarray, backend=AerSimulator(method='statevector')) -> dict:
        """
        Runs the imaginary-time evolution (ITE) simulation using Qiskit's Estimator 
        for a range of inverse temperatures $\beta$.
        
        Parameters
        ----------
        beta_vals : np.ndarray
            Array of inverse temperatures ($\beta$).
        backend : AerSimulator | Qiskit backend to run the simulation on.
            
        Returns
        -------
        dict
            Contains keys: 'betas', 'thermal_avgs', 'variance', 'free_energy', 'entropy', 
            'fitted_estimated_avgs' (empty without a fit), 'free_energy_betas',
            'entropy_betas' and 'quantum_circuit' (the circuit at the last beta).
        """
        beta_vals = check_beta_values(beta_vals)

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
        estimated_variance = np.array(estimated_variance)



        # Calculate Free Energy $F(\beta)$ and Entropy $S(\beta)$     
        if len(final_betas) > 1:
            sim_free_energy, sim_entropy = compute_free_energy_and_entropy(final_betas, estimated_thermal_avgs)
        else:
            sim_free_energy = np.array([])
            sim_entropy = np.array([])
        
        return {
            'betas': final_betas,
            'thermal_avgs': estimated_thermal_avgs,
            'variance': estimated_variance,
            'free_energy': sim_free_energy,
            'entropy': sim_entropy,
            'fitted_estimated_avgs': _fitted_energies(final_betas, estimated_thermal_avgs),
            'free_energy_betas': final_betas[1:],
            'entropy_betas': final_betas[1:],
            'quantum_circuit': self.circuit(final_betas[-1]),
        }
    
    # ---------- Get Approximate Average ----------
    def approximate_thermal_average(self, beta: float) -> float:
        """
        Computes the simulated thermal average <H> for a given beta.
        Every beta above 1.4, including infinity, is simulated at 1.4. For the 2x2 TFIM with
        two steps, for example, the circuit energy rises again beyond about 1.3.
        """

        beta_array = np.array([1.4 if beta == math.inf else min(check_beta(beta), 1.4)])
        results = self.get_approximate_thermal_quantities(beta_array)
        
        return float(results['thermal_avgs'][0])
    
    def approximate_ground_state(self) -> float:
        """
        Calls approximate_thermal_average with beta = infinity
        
        """

        return self.approximate_thermal_average(math.inf)    
        

    # ---------- Plot QuantumCircuit ----------

    def plot_circuit(
        self, filename: str | None = None, beta: float = 1.0, **draw_kwargs
    ) -> str | None:
        """
        Draws the imaginary-time evolution (ITE) quantum circuit at inverse temperature ``beta``.

        Parameters
        ----------
        filename : str, optional
            The file name to save the image to. By default the drawing is only shown.
        beta : float, optional
            Inverse temperature of the drawn circuit. Defaults to 1.0.
        **draw_kwargs :
            Keyword arguments passed directly to QuantumCircuit.draw('mpl', ...).
            Common arguments include: scale, fold, cregbundle. With another output, such as
            output='text', the drawing is printed.

        Returns
        -------
        str | None
            ``filename``.
        """
        # Merge the default drawing arguments with user-provided ones
        merged_kwargs = {'output': 'mpl', 'scale': 0.5, 'fold': 1000, **draw_kwargs}
        
        # Draw the circuit and, with a file name, save it
        drawing = self.circuit(beta).draw(filename=filename, **merged_kwargs)
        if merged_kwargs['output'] != 'mpl':
            print(drawing)
        elif drawing is None or plt.fignum_exists(drawing.number):  # None: drawn in given axes
            plt.show()
        else:  # in Jupyter Qiskit has closed the figure, so plt.show() would show nothing
            from IPython.display import display

            display(drawing)

        return filename
