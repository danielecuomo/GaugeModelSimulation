# Concepts in plain language

For a complete worked explanation with executed calculations and plots, open
[`notebooks/paper_2_quenched_classes/teaching_walkthrough.ipynb`](../notebooks/paper_2_quenched_classes/teaching_walkthrough.ipynb).

## One step

One step applies every Hamiltonian term once. Each term has its own ancilla
interaction. Measuring the ancillas gives signs that label the conditional
system branch.

## Linear and exact angles

The linear angle uses the first small-angle approximation to the desired
imaginary-time factor. The exact Kraus angle makes one isolated Pauli-term
interaction proportional to the desired exponential. It does not remove the
product-formula error caused by ordering noncommuting terms.

## Branch and class

A branch is one complete measured sign record. Several different bond-sign
branches can be related by local spin flips. Those equivalent branches belong
to one gauge class and have the same cycle fluxes.

## Distance

A distance compares two probability distributions or two normalized quantum
states. Zero means agreement. A larger value means a larger discrepancy. The
column name states which distance is used; see [`data_dictionary.md`](data_dictionary.md).

## Exact, annealed, quenched, and circuit-native

- **Exact class Gibbs:** exact thermal quantities calculated from a
  representative Hamiltonian in each gauge class, by exact diagonalization (ED).
- **ED clean-sector reference:** only the class with no frustrated cycle flux.
- **ED annealed reference:** class weights include their thermal partition
  functions; the disorder is averaged as part of equilibrium.
- **ED uniform-quenched reference:** the disorder distribution is fixed first,
  with both signs of every bond equally likely, then thermal observables are
  averaged over that fixed distribution.
- **ED class energies with noiseless-circuit class weights:** class weights are
  circuit-native: the probabilities actually produced by the implemented
  circuit, without noise or shot error.

The last four label the rows of `reconstruction.csv` and the curves of the
`energy_reconstruction` figure (`gauge-ite paper`). They average the same exact
class energies and differ only in the class weights. The v0.2.0 paper release
has the same numbers under other names:

| v0.2.0 release | Label in the table and figure | `estimator_id` |
|---|---|---|
| `clean class` | `ED clean-sector reference` | `ed_clean_sector` |
| `exact annealed` | `ED annealed reference` | `ed_annealed` |
| `exact quenched` | `ED uniform-quenched reference` | `ed_uniform_quenched` |
| `circuit-native class mixture` | `ED class energies with noiseless-circuit class weights` | `ed_circuit_weighted` |

In scripts, select rows by `estimator_id`: it stays the same across releases,
while a label may be reworded. The v0.2.0 table does not have this column; use
the names above to compare with it.
