# Paper-to-code map

| Paper result | Calculation | Primary table or figure |
|---|---|---|
| Circuit resource comparison | `gauge_simulation.ancilla_resolved.paper.resource_table` | `circuit_resources.csv` |
| Elementary exact-angle identity | `gauge_simulation.ancilla_resolved.paper.elementary_identity_report` | `elementary_identity.csv` |
| Full branch/operator certification | `gauge_simulation.ancilla_resolved.paper.operator_certification_study` | `operator_certification.csv` |
| Gauge covariance within a class | `gauge_simulation.ancilla_resolved.operational.operational_gauge_covariance_report` | `gauge_covariance.csv` |
| Exact class Gibbs quantities | `gauge_simulation.ancilla_resolved.thermodynamics.exact_class_thermodynamics` | `exact_class_thermodynamics.csv` |
| Circuit class weights | `gauge_simulation.ancilla_resolved.backends.probability_sweep` | `circuit_class_probabilities.csv` |
| Annealed versus uniform distance | `gauge_simulation.ancilla_resolved.backends.probability_diagnostics` | `class_weight_diagnostics` |
| Class-conditioned energy | `gauge_simulation.ancilla_resolved.backends.exact_conditioned_energies` | `class_energies_beta_*` |
| Energy reconstruction | `gauge_simulation.ancilla_resolved.thermodynamics.reconstruction_table` | `energy_reconstruction` |

Run `gauge-ite paper --output artifacts/paper` or
`python scripts/reproduce_paper.py --output artifacts/paper` (default config:
[`notebooks/paper_2_adisa_2026_quenched/configs/paper_2x3.json`](../notebooks/paper_2_adisa_2026_quenched/configs/paper_2x3.json))
to rebuild all 17 CSV tables and 6 principal figures (PNG + PDF) with the fixed
default seed, or open
[`notebooks/paper_2_adisa_2026_quenched/paper_reproduction.ipynb`](../notebooks/paper_2_adisa_2026_quenched/paper_reproduction.ipynb).
The manuscript source and its LaTeX build products are intentionally not part
of this source-code repository.
