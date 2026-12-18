# Cuomo & van Leeuwen (2026) — thermal ITE for the TFIM and XY models

These seven notebooks accompany:

> D. Cuomo and R. van Leeuwen, *"Quantum simulation in imaginary time for
> gauge-invariant models"*, *Physica Scripta* **101**, 135106 (2026).
> DOI: [10.1088/1402-4896/ae4dce](https://doi.org/10.1088/1402-4896/ae4dce).

They use `gauge_simulation.thermal_ite` (`models.build_hamiltonian`, `GaugeModel`,
`plotting.plot_simulation_results`); see [docs/thermal_ite.md](../../docs/thermal_ite.md).

## Notebooks

- [`Notebook_Implementation_v1_1.ipynb`](Notebook_Implementation_v1_1.ipynb) —
  object-oriented TFIM/XY workflow (ground-state energies, thermal averages,
  free energy, entropy, variance, and Trotter-depth sweep).
- [`Notebook_Theory_v1.ipynb`](Notebook_Theory_v1.ipynb) — theoretical
  foundations.
- [`TFIM_XY_generalized.ipynb`](TFIM_XY_generalized.ipynb),
  [`TFImodel.ipynb`](TFImodel.ipynb),
  [`TFImodelExtended.ipynb`](TFImodelExtended.ipynb),
  [`XYmodel.ipynb`](XYmodel.ipynb),
  [`XYmodelExtended.ipynb`](XYmodelExtended.ipynb) — model-specific
  derivations.

For the shared code, see [the guide](../../docs/guide.md),
[comparing with the shared API](../../docs/thermal_ite.md#comparing-with-the-shared-api),
[`../tutorials/`](../tutorials/README.md), and
[`../paper_2_quenched_classes/`](../paper_2_quenched_classes/README.md).
