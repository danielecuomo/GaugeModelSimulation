# Quenched classes

`gauge_simulation.quenched_classes` holds what only Adisa & Cuomo (2026,
[arXiv:2610.38707](https://arxiv.org/abs/2610.38707)) needs: operator certification
(`operational.py`), the quenched free-energy study (`studies.py`), the paper's tables
(`analysis.py`) and figures (`plotting.py`), and `reproduce_paper_results` (`reproduce.py`).
Its notebooks are in
[`notebooks/paper_2_quenched_classes/`](../notebooks/paper_2_quenched_classes/README.md).

## Paper-to-code map

| Paper result | Calculation | Primary table or figure |
|---|---|---|
| Circuit resource comparison | `gauge_simulation.quenched_classes.analysis.resource_table` | `circuit_resources.csv` |
| Elementary exact-angle identity | `gauge_simulation.quenched_classes.analysis.elementary_identity_report` | `elementary_identity.csv` |
| Full branch/operator certification | `gauge_simulation.quenched_classes.analysis.operator_certification_study` | `operator_certification.csv` |
| Gauge covariance within a class | `gauge_simulation.quenched_classes.operational.operational_gauge_covariance_report` | `gauge_covariance.csv` |
| Exact class Gibbs quantities | `gauge_simulation.thermodynamics.exact_class_thermodynamics` | `exact_class_thermodynamics.csv` |
| Circuit class weights | `gauge_simulation.backends.probability_sweep` | `circuit_class_probabilities.csv` |
| Annealed versus uniform distance | `gauge_simulation.backends.probability_diagnostics` | `probability_diagnostics.csv`, figure `class_weight_diagnostics` |
| Class-conditioned energy | `gauge_simulation.backends.exact_conditioned_energies` | `exact_class_energies.csv`, `sampled_class_energies.csv`, figure `class_energies_beta_*` |
| Energy reconstruction | `gauge_simulation.thermodynamics.reconstruction_table` | `reconstruction.csv`, figure `energy_reconstruction` |

Run `gauge-ite paper --output artifacts/paper` (default config:
[`notebooks/paper_2_quenched_classes/configs/paper_2x3.json`](../notebooks/paper_2_quenched_classes/configs/paper_2x3.json))
to rebuild all 17 CSV tables and 6 principal figures (PNG + PDF) with the fixed
default seed, or open
[`notebooks/paper_2_quenched_classes/paper_reproduction.ipynb`](../notebooks/paper_2_quenched_classes/paper_reproduction.ipynb).
The manuscript source and its LaTeX build products are intentionally not part
of this source-code repository.
