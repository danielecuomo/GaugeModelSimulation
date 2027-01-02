# Data dictionary: the CSV tables

This dictionary describes every column of the CSV tables written by
`gauge-ite run --save`, `gauge-ite classify`, `gauge-ite quickstart --output`,
`gauge-ite draw`, and `gauge-ite paper`. The run folders of hardware runs
(`manifest.json`, job records, calibration snapshots, and tables of the analysis)
are described in [`hardware.md`](hardware.md).

An empty cell means that the value is unknown or not defined.

## Shared columns

These columns mean the same in every table that has them.

| Column | Meaning |
|---|---|
| `beta` | Inverse temperature |
| `architecture`, `steps` | Circuit architecture ([overview](circuit_architectures.md)) and number of ITE steps |
| `ancilla_bitstring` | Record bits in the package's term-and-step order; bit 0 is the sign +1 |
| `class_id` | Number of the gauge class: the sum of 2^k over the cycles k = 0, 1, … with flux −1 |
| `cycle_fluxes` | Product of the effective bond signs around each independent cycle; the complete class label |
| `plaquette_fluxes` | The same product around each plaquette |
| `flux_label` | Short readable form of the cycle fluxes |
| `lattice`, `boundary` | Name of the lattice; `open` or `periodic`, or `graph` for a lattice given by its edges |
| `system_qubits`, `bond_terms`, `field_terms` | Number of spins, of ZZ terms, and of X terms |
| `cycle_rank`, `gauge_classes` | Number r of independent cycles, and 2^r |
| `input_mode` | Input state of the protocol: `purification`, `basis`, `zero`, or `measure_plus` (heavy-hex circuits) |
| `record_bits` | Number of ancilla bits per shot |
| `total_circuit_qubits` | Number of qubits of the simulated or measured circuit |
| `dense_statevector_GiB`, `dense_statevector_log2_amplitudes` | Memory of a full state vector of these qubits, and the logarithm (base 2) of its length |

In tables of a circuit with several steps, the class columns belong to the last step.

## `branches.csv`

One row per measured outcome: the record and, in the Z and X bases, the system bits.

| Column | Meaning |
|---|---|
| `displayed_key` | Count key exactly as Qiskit returned it |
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
| `count` | Number of shots in the class |
| `observed_records` | Number of distinct measured records in the class |
| `probability` | Sum of probabilities for records in the class |
| `probability_stderr` | Binomial finite-shot standard error |

## `class_energies.csv`

Written by `gauge-ite run --observable energy --save`: one row per class with shots in the
Z run or in the X run.

| Column | Meaning |
|---|---|
| `shots_zz_energy`, `shots_x_energy` | Shots of the class in the Z run and in the X run |
| `probability_zz_energy`, `probability_x_energy` | The same, divided by all shots of that run |
| `zz_energy`, `x_energy` | Mean bond energy (from the Z run) and mean field energy (from the X run) of the class, with the signs of each record |
| `zz_energy_stderr`, `x_energy_stderr` | Their standard errors; empty for a single shot |
| `probability` | Mean of the two probabilities |
| `energy_estimate`, `energy_stderr` | `zz_energy + x_energy`, and its standard error |

## `z_samples.csv`, `x_samples.csv`

The outcomes behind `class_energies.csv`, one row per count key of the Z run or the X run.

| Column | Meaning |
|---|---|
| `displayed_key` | Count key exactly as Qiskit returned it |
| `record_bits` | Ancilla bits of the outcome, in term-and-step order (here not their number) |
| `system_bits` | Measured bits of the spins, in vertex order |
| `count` | Number of observed shots |
| `energy_sample` | Bond energy (Z run) or field energy (X run) of this outcome, with the signs of its record |

## `resource_summary.csv`

One row for the circuits of the run: `logical` is the circuit before the final measurements
are added, `measured` is the circuit with them, and `transpiled` is the circuit after
compilation for the backend.

| Column | Meaning |
|---|---|
| `bundle_kind` | `generic` or `heavy_hex` |
| `input_strategy` | How the run prepares the input state |
| `basis` | Measured basis of the spins; `ancilla` if only the ancillas are measured |
| `provider`, `backend` | Where the circuit ran |
| `measured_system_bits` | Number of measured spins |
| `logical_qubits`, `measured_qubits`, `transpiled_qubits` | Number of qubits of the circuit |
| `logical_active_qubits`, `measured_active_qubits`, `transpiled_active_qubits` | Number of qubits with at least one operation |
| `logical_clbits`, `measured_clbits`, `transpiled_clbits` | Number of classical bits |
| `logical_depth`, `measured_depth`, `transpiled_depth` | Circuit depth |
| `logical_two_qubit_gates`, `measured_two_qubit_gates`, `transpiled_two_qubit_gates` | Number of two-qubit gates |
| `logical_two_qubit_gate_counts`, `measured_two_qubit_gate_counts`, `transpiled_two_qubit_gate_counts` | The same for each gate name, as JSON |
| `logical_dynamic`, `measured_dynamic`, `transpiled_dynamic` | Whether the circuit measures or resets qubits before its end |

## `architecture_resources.csv`

Written by `gauge-ite draw`: one row per circuit architecture.

| Column | Meaning |
|---|---|
| `logical_depth` | Depth of the circuit before the final measurements are added |
| `transpiled_depth`, `transpiled_two_qubit_gates` | Depth and number of two-qubit gates after compilation for the Aer simulator |
| `artifact_directory` | Folder with the saved circuits |

## `clean_thermodynamics.csv`

Exact results for the Hamiltonian H with the compiled bond signs and without random signs.

| Column | Meaning |
|---|---|
| `ground_energy` | Lowest eigenvalue of H |
| `thermal_energy`, `thermal_variance` | Mean ⟨H⟩ and variance ⟨H²⟩ − ⟨H⟩² in the Gibbs state |
| `heat_capacity` | β² times the variance |
| `partition_function`, `log_partition_function` | Z = Tr exp(−βH), and ln Z |
| `free_energy` | −ln Z / β; empty at β = 0 |

## `class_probabilities.csv`, `circuit_class_probabilities.csv`

Exact class probabilities of the noiseless circuit, from `quickstart` and from `paper`.

| Column | Meaning |
|---|---|
| `probability` | Probability of the class |
| `num_branches` | Number of records in the class with a nonzero probability |
| `persistent_probability` | Probability of the records whose signs are the same at every step; empty for coherent reuse |

## `resources.csv`, `circuit_resources.csv`

The size of one circuit (`quickstart`) and of the circuits compared by `paper`. They have only
shared columns.

## `circuit_branch_probabilities.csv`

Exact probabilities of all records of the noiseless one-step circuit.

| Column | Meaning |
|---|---|
| `persistent_signs` | Always true, because the circuit measures every sign only once |
| `probability` | Probability of the record |

## `exact_class_thermodynamics.csv`

Exact Gibbs results of every class. `H_s` is the Hamiltonian with the signs of a record s.

| Column | Meaning |
|---|---|
| `representative_bond_signs`, `representative_field_signs` | Signs for which the row was computed; all other records of the class give the same results |
| `bond_multiplicity`, `full_sign_multiplicity` | Number of bond-sign patterns in the class, and of patterns of all signs |
| `ground_energy`, `thermal_energy`, `thermal_variance`, `heat_capacity`, `partition_function`, `log_partition_function`, `free_energy` | As in `clean_thermodynamics.csv`, for `H_s` |
| `multiplicity_weight` | Share of the class among all sign patterns |
| `annealed_class_weight` | The same, with every pattern weighted by its partition function |

## `quenched_prior.csv`

| Column | Meaning |
|---|---|
| `quenched_class_weight` | Probability of the class when every bond is −1 with probability 1/2, independently of the others |

## `reconstruction.csv`

| Column | Meaning |
|---|---|
| `estimator_id`, `estimator` | Name of the average in the code and in the figures |
| `energy` | Exact class energies, averaged over the classes: class 0 alone (`ed_clean_sector`), or all classes with the annealed weights (`ed_annealed`), the weights of `quenched_prior.csv` (`ed_uniform_quenched`), or the circuit's probabilities (`ed_circuit_weighted`) |

## `within_class_invariance.csv`

The same exact results for several bond patterns of one class.

| Column | Meaning |
|---|---|
| `tested_branches` | Number of compared patterns |
| `max_spectral_deviation` | Largest difference between their eigenvalues |
| `thermal_energy_spread`, `log_partition_spread` | Largest minus smallest thermal energy, and ln Z |

## `probability_diagnostics.csv`

Distances between the class probabilities of the circuit and two references; see also
[Error and distance columns](#error-and-distance-columns).

| Column | Meaning |
|---|---|
| `max_abs_error_to_annealed`, `max_abs_error_to_uniform` | Largest difference in one class |

## `sampled_class_probabilities.csv`

Random draws from the exact probabilities, as in a run with a finite number of shots.

| Column | Meaning |
|---|---|
| `shots` | Shots drawn in the class |
| `probability`, `probability_stderr` | `shots` divided by all shots at the same `beta`, and its binomial standard error |

## `exact_class_energies.csv`

| Column | Meaning |
|---|---|
| `zz_energy_probability`, `x_energy_probability` | Exact probability of the class in the Z circuit and in the X circuit |
| `zz_energy`, `x_energy` | Exact mean bond energy and field energy of the class in the noiseless circuit |
| `probability`, `energy_estimate` | Mean of the two probabilities, and sum of the two energies |

## `sampled_class_energies.csv`

Random draws from the exact distributions, with columns as in `class_energies.csv`.

| Column | Meaning |
|---|---|
| `shots_zz_energy`, `shots_x_energy` | Shots drawn in the class for the Z circuit and for the X circuit |
| `zz_energy`, `x_energy`, `zz_energy_stderr`, `x_energy_stderr` | Mean energies and their standard errors |
| `energy_estimate`, `energy_stderr` | Their sum, and its standard error |

## `energy_closure.csv`

| Column | Meaning |
|---|---|
| `direct_unconditioned_energy` | Energy of the circuit averaged over all outcomes |
| `class_reconstructed_energy` | The same energy computed from the class energies and class probabilities |

## `elementary_identity.csv`

One ancilla interaction, compared with the Gibbs factor of its single term.

| Column | Meaning |
|---|---|
| `mapping` | Rule for the angle: `exact_kraus` or `linear` |
| `term_index`, `term_kind`, `sites` | Number, type (`ZZ` or `X`) and spins of the term |
| `measured_sign` | Sign of the ancilla outcome |
| `circuit_angle` | Rotation angle of the interaction |
| `relative_error_after_scalar` | Frobenius norm of the difference between the two operators, up to a scalar factor, divided by the norm of the interaction's operator |

## `operator_certification.csv`

One row per circuit on the 2×2 lattice. K_s is the operator that the circuit applies to the
spins when the record is s.

| Column | Meaning |
|---|---|
| `label` | Name of the circuit |
| `num_branches` | Number of records in the comparison |
| `probability_coverage` | Total probability of these records |
| `completeness_error` | Spectral norm of Σ K_s†K_s − 1 |
| `completeness_expected` | Whether the comparison has all records, so that this error must vanish |
| `max_state_trace_distance`, `max_operational_H_relative_error`, `max_kraus_right_unitary_error` | Largest value over the records, see `operator_branches.csv` |
| `relative_alpha_spread` | Standard deviation of `alpha_magnitude` over the records, divided by its mean; 0 for an exact Gibbs instrument |

## `operator_branches.csv`

The records behind `operator_certification.csv`. The target of a record is the Gibbs state
exp(−βH_s)/Z_s.

| Column | Meaning |
|---|---|
| `label` | Name of the circuit |
| `bond_signs`, `field_signs` | Effective bond signs and field signs of the record |
| `persistent_signs` | Always true: the circuits measure every sign once, or the table has only their records with equal signs at every step |
| `branch_probability` | Tr(K_s K_s†)/2ⁿ, the probability of the record for a maximally mixed input |
| `normalized_branch_probability` | `branch_probability` divided by its sum over the rows with the same `label` |
| `partition_function`, `ideal_normalized_probability` | Z_s, and Z_s divided by the sum of Z_s over the rows with the same `label` |
| `gamma_prefactor`, `alpha_magnitude` | γ = Tr(K_s K_s†)/Z_s, and its square root |
| `delta_trace_norm` | Trace norm of K_s K_s† − γ exp(−βH_s) |
| `state_trace_distance` | Trace distance between the normalized state of the record and its target |
| `operational_scalar_shift`, `operational_H_relative_error` | The operator −ln(K_s K_s†)/β equals H_s plus this constant, up to a difference with this Frobenius norm, divided by the norm of H_s |
| `kraus_right_unitary_error` | Frobenius norm of the difference between K_s and √γ exp(−βH_s/2) U, for the best unitary U, divided by the norm of K_s |

## `gauge_covariance.csv`

Every record of the one-step circuit, compared with one record of its class.

| Column | Meaning |
|---|---|
| `representative_bitstring` | Record that represents the class |
| `gauge_corrected_trace_distance` | Trace distance between the two states after the gauge transformation |
| `relative_probability_difference` | Difference between the two probabilities, divided by that of the representative |

## `input_state_check.csv`

| Column | Meaning |
|---|---|
| `input_method` | How the input state of the spins is prepared |
| `extra_reference_qubits` | Additional qubits that this needs |
| `number_of_basis_circuits` | Number of circuits, one per basis state |
| `distance_to_purification` | Total variation distance of the record probabilities to those of the purification |

## Error and distance columns

- `mean_state_trace_distance`: mean of `state_trace_distance` over the records of a
  circuit, each with the same weight. Zero means the states agree.
- `total_variation_to_intended_Gibbs`: distance between `normalized_branch_probability`
  and `ideal_normalized_probability` over the records of a circuit.
- `total_variation_to_annealed`: distance from ideal annealed class weights.
- `total_variation_to_uniform`: distance from uniform branch-induced class
  weights. In both distances a class without shots has probability 0.
- `absolute_closure_error`: difference between directly averaged circuit
  energy and the energy reconstructed from conditioned classes.
- `classes_in_one_basis` (in `summary.json`): classes with shots in only one of the
  Z and X runs. The other part of their energy is unknown: `energy_estimate` is
  empty, and the reconstructed energy lacks that part.
