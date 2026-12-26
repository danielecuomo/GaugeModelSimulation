# Data dictionary (`gauge-ite run --save` and paper tables)

This dictionary documents the flat CSV tables produced by
`gauge-ite run --save`, `gauge-ite classify`, and `gauge-ite paper`. For the
multi-basis hardware run directory layout (`manifest.json`, job records,
calibration snapshots, and readout-mitigated analysis tables), see
[`hardware.md`](hardware.md).

## `branches.csv`

One row per measured outcome: the record and, in the Z and X bases, the system bits.

| Column | Meaning |
|---|---|
| `displayed_key` | Count key exactly as Qiskit returned it |
| `ancilla_bitstring` | Record bits in the package's term-and-step order |
| `measured_signs_by_step` | All measured term signs at each step |
| `effective_bond_signs_by_step` | Measured bond signs after including compiled bond disorder |
| `field_signs_by_step` | Measured transverse-field signs at each step |
| `cycle_fluxes_by_step` | Complete independent-cycle class label at each step |
| `plaquette_fluxes_by_step` | Local plaquette fluxes at each step |
| `class_ids_by_step` | Integer class label at each step |
| `persistent_signs` | Whether every sign stayed unchanged across the trajectory |
| `count` | Number of observed shots |
| `probability` | `count / total shots` |

For coherent reuse, `persistent_signs` is empty because the earlier signs were
not measured.

## `classes.csv`

| Column | Meaning |
|---|---|
| `class_id` | Integer encoding of the final independent-cycle fluxes |
| `cycle_fluxes` | Complete final gauge-class label |
| `plaquette_fluxes` | Final local plaquette fluxes |
| `flux_label` | Short readable form of the cycle fluxes |
| `observed_records` | Number of distinct measured records in the class |
| `probability` | Sum of probabilities for records in the class |
| `probability_stderr` | Binomial finite-shot standard error |

## Error and distance columns

- `mean_state_trace_distance`: mean trace distance between normalized
  conditional states. Zero means the states agree.
- `total_variation_to_intended_Gibbs`: distance between implemented and target
  branch distributions.
- `total_variation_to_annealed`: distance from ideal annealed class weights.
- `total_variation_to_uniform`: distance from uniform branch-induced class
  weights. In both distances a class without shots has probability 0.
- `absolute_closure_error`: difference between directly averaged circuit
  energy and the energy reconstructed from conditioned classes.
- `classes_in_one_basis` (in `summary.json`): classes with shots in only one of the
  Z and X runs. The other part of their energy is unknown: `energy_estimate` is
  empty, and the reconstructed energy lacks that part.
