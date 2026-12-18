# Cuomo & van Leeuwen (2026) — TFIM/XY notebooks

These seven notebooks accompany:

> D. Cuomo and R. van Leeuwen, *"Quantum simulation in imaginary time for
> gauge-invariant models"*, *Physica Scripta* **101**, 135106 (2026).
> DOI: [10.1088/1402-4896/ae4dce](https://doi.org/10.1088/1402-4896/ae4dce).

They use the object-oriented TFIM/XY API (`gauge_simulation.thermal_ite.models`,
`gauge_simulation.thermal_ite.plotting`, `gauge_simulation.thermal_ite.core`).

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

For the ancilla-resolved extension, see
[comparing the two APIs](../../docs/ancilla_resolved.md#comparing-the-two-apis),
[`../tutorials/`](../tutorials/README.md), and
[`../paper_2_adisa_2026_quenched/`](../paper_2_adisa_2026_quenched/README.md).
