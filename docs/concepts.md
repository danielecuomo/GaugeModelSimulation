# Concepts in plain language

For a complete worked explanation with executed calculations and plots, open
[`notebooks/paper_2_adisa_2026_quenched/teaching_walkthrough.ipynb`](../notebooks/paper_2_adisa_2026_quenched/teaching_walkthrough.ipynb).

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
  representative Hamiltonian in each gauge class.
- **Clean class:** the class with no frustrated cycle flux.
- **Exact annealed:** class weights include their thermal partition functions;
  the disorder is averaged as part of equilibrium.
- **Exact quenched:** the disorder distribution is fixed first, then thermal
  observables are averaged over that fixed distribution.
- **Circuit-native:** class weights are the probabilities actually produced
  by the implemented circuit.
