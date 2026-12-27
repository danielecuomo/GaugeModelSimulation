# Thermal ITE

`gauge_simulation.thermal_ite` computes ground-state energies and thermal curves (energy,
variance, free energy and entropy) of the transverse-field Ising (TFIM) and XY models by
ancilla-assisted imaginary-time evolution, as in Cuomo & van Leeuwen,
*Phys. Scr.* **101**, 135106 (2026), [DOI](https://doi.org/10.1088/1402-4896/ae4dce). Its
notebooks are in [`notebooks/paper_1_thermal_ite/`](../notebooks/paper_1_thermal_ite/README.md).

## API

```python
import numpy as np
from gauge_simulation.thermal_ite import build_hamiltonian, plot_simulation_results

model = build_hamiltonian("tfim", [2, 2], trotter_steps=2)  # or "xy"; lattice_size = [rows, cols]
betas = np.linspace(0.0, 1.4, 11)

exact = model.get_exact_thermal_quantities(betas)          # exact diagonalisation
sampled = model.get_approximate_thermal_quantities(betas)  # the circuits, 10,000 shots per beta
plot_simulation_results(
    exact_results=exact,
    sim_results=sampled,
    quantities=["thermal_energy", "free_energy", "entropy", "variance"],
    min_eigenval=model.exact_ground_state(),
    filename="curves.png",  # optional: also save the figure
)
```

| Call | Returns |
|---|---|
| `exact_ground_state()` | Exact ground-state energy |
| `approximate_ground_state()` | Circuit energy at $\beta = 1.4$ |
| `approximate_thermal_average(beta)` | Circuit energy at one $\beta$; larger values than 1.4 are simulated at 1.4 |
| `get_exact_thermal_quantities(betas)` | Exact $\langle H \rangle$, variance, free energy and entropy |
| `get_approximate_thermal_quantities(betas)` | The same from the circuits (Qiskit Estimator) |
| `circuit(beta)` | The circuit at one $\beta$ |
| `plot_circuit(filename=None, beta=1.0)` | Shows a drawing of that circuit, and saves it if a `filename` is given |

The circuit energy can rise again at large $\beta$: for the 2×2 TFIM with two steps it does
beyond $\beta\approx1.3$. The dashed lines in the energy plot are exponential fits with three
parameters; they are left out for fewer than three $\beta$ values, or if the fit does not
converge.

All couplings are $\pi/4$. Free energy and entropy omit the additive constant $A/\beta$, so
exact and simulated curves compare directly. `get_system_qubit_limit()` estimates how many
qubits fit in memory, and `build_hamiltonian` refuses larger circuits.

## How it uses the shared code

- The TFIM circuit is the shared `build_tfim_circuit` with linear angles, coherent ancilla
  reuse and a purified input.
- The exact TFIM spectrum is the shared `clean_spectrum`, on a `RectangularLattice`.
- The XY model, with ZZ and XX bond terms, exists only here, in `xy.py`.
- [`tests/test_thermal_ite.py`](../tests/test_thermal_ite.py) pins exact energies, thermal
  curves and noise-free circuit energies to the values of the earlier stand-alone
  implementation.

## Comparing with the shared API

The same TFIM circuit and exact energy, built with the shared API:

```python
from gauge_simulation.thermal_ite import models
from gauge_simulation import ITEProtocol, TFIMSpec, clean_ground_energy
from gauge_simulation.circuits import build_tfim_circuit

# thermal_ite (Cuomo & van Leeuwen, 2026)
model = models.build_hamiltonian("tfim", [1, 2], trotter_steps=1)
print(f"thermal_ite exact ground energy: {model.exact_ground_state():.8f}")

# Shared API (explicit specification and protocol)
spec = TFIMSpec.rectangular(rows=1, cols=2)
protocol = ITEProtocol(
    beta=0.75,
    steps=1,
    angle_mapping="linear",        # angle convention of thermal_ite
    architecture="coherent_reuse", # ancilla schedule of thermal_ite
    input_mode="purification",     # input preparation of thermal_ite
)
bundle = build_tfim_circuit(spec, protocol)
print(f"Shared API exact ground energy: {clean_ground_energy(spec):.8f}")
print(f"Shared API circuit qubits: {bundle.circuit.num_qubits}")
print(f"Same circuit as thermal_ite: {bundle.circuit == model.circuit(0.75)}")
print(f"Interpretation: {bundle.interpretation}")
```

```text
thermal_ite exact ground energy: -1.75620368
Shared API exact ground energy: -1.75620368
Shared API circuit qubits: 7
Same circuit as thermal_ite: True
Interpretation: one-step sign-configured product formula
```
