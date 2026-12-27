# Conventions: terms, signs, angles, bits

This page fixes the conventions that every circuit builder, decoder, executor
and analysis routine in `gauge_simulation` follows. Read it
before editing a circuit, a decoder or an executor: a silent convention change
produces plausible but wrong physics.

## 1. Model and term order

The transverse-field Ising model on a graph $G=(V,E)$ with $n=|V|$ spins is

$$
H_\sigma=\sum_{b=(u,v)\in E}\gamma_b\,\sigma_b\,Z_uZ_v+\sum_{v\in V}\eta_v X_v ,
$$

where $\sigma_b=\pm1$ are the *compiled* bond signs (`TFIMSpec.compiled_bond_signs`).

`TFIMSpec.terms` lists the $m=|E|+n$ terms in a fixed order:

1. bonds, in `lattice.edges` order;
2. fields, in vertex order.

Each term $j$ has a Pauli operator $P_j\in\{Z_uZ_v, X_v\}$ and a signed
coefficient $c_j$ (`Term.signed_coefficient`): $c_b=\gamma_b\sigma_b$ for a bond
and $c_v=\eta_v$ for a field. One ancilla (record bit) is attached to each term,
and **record bit $j$ belongs to term $j$** in this order.

## 2. Records and signs

A measured ancilla bit $r_j\in\{0,1\}$ is converted to a sign by
$s_j=(-1)^{r_j}$, so **bit 0 means $s_j=+1$**. A full record $s$ defines the
signed Hamiltonian

$$
H_s=\sum_b s_b c_b\,Z_uZ_v+\sum_v s_v\eta_v X_v .
$$

The *effective* bond sign is $s_b\sigma_b$ (measured sign times compiled sign);
the gauge-class analysis uses it, and `spec.branch_hamiltonian(bond_signs,
field_signs)` expects it as `bond_signs` (that method multiplies by $\gamma_b$,
not by $c_b$).

## 3. Angles and Kraus operators

`ite_angle(beta, steps, c, mapping)` returns

- `linear`: $\theta=-\beta c/(2\,\mathrm{steps})$;
- `exact_kraus`: $\theta=\arctan\tanh\!\big(-\beta c/(2\,\mathrm{steps})\big)$.

Every per-term primitive implements the two-outcome instrument

$$
K_{s}=\tfrac{1}{\sqrt2}\left(\cos\theta+s\,\sin\theta\,P\right),\qquad s=\pm1 .
$$

With `exact_kraus` and one step, $K_s\propto e^{-\beta s c P/2}$. Useful
identities: $\sin2\theta=-\tanh(\beta c)$ and $\cos2\theta=1/\cosh(\beta c)$.

## 4. Circuit primitives

Both primitives give the same $K_s$ with bit 0 ↔ $s=+1$.

| primitive | gates on ancilla $a$ | used by |
|---|---|---|
| repo (Pauli evolution) | H → $e^{-i\theta P Z_a}$ → SX → measure | `build_tfim_circuit` (all architectures) |
| heavy-hex bond | RY($2\theta$) → CZ($a,u$) → CZ($a,v$) → H → measure | `heavy_hex.build_heavy_hex_bundle` |
| heavy-hex field | RY($2\theta$) → CX($a\to v$) → H → measure | `heavy_hex.build_heavy_hex_bundle` |

One step applies the terms in spec order: all bonds, then all fields. Terms with
disjoint support commute, so a circuit may reorder them freely as long as every
field term on spin $v$ comes after all bonds that touch $v$.

## 5. Architectures and record layout

| architecture | ancillas | record bits | measured |
|---|---|---|---|
| `coherent_reuse` | $m$, reused for all steps | $m$ | once, at the end |
| `fresh_trajectory` | $m$ per step | $m\cdot\mathrm{steps}$, step-major | at the end |
| `measure_reset_trajectory` | $m$, reset after each step | $m\cdot\mathrm{steps}$, step-major | after every step |

For a multi-step coherent-reuse circuit the final record is an operational
branch label, not a static disorder history.

## 6. Classical bits and count keys

For every circuit the package builds, the classical bits are ordered as

- clbits $0,\dots,R-1$: record bits (term order, step-major);
- clbits $R,\dots,R+n-1$: system readout bits (z or x basis only).

Register names:

| register | content | circuits |
|---|---|---|
| `measurement` | record (+ system) bits in one register | coherent reuse, fresh trajectory |
| `record` | record bits measured in-circuit | measure-reset, heavy-hex |
| `system` | system readout added by `add_final_measurements` | measure-reset, heavy-hex (z/x) |

Qiskit count keys list registers in reverse creation order, separated by
spaces, each register most-significant bit first. A two-register circuit
therefore yields keys `"system record"`. Always decode with
`measurements.displayed_bits_little_endian` (or `decode_counts` /
`conditioned_energy_from_counts`); never slice count strings by hand.

## 7. Mixed input states

The thermal protocol starts from the maximally mixed state $\mathbb 1/2^n$.

| input | how | extra qubits | dynamic? |
|---|---|---|---|
| `purification` | Bell pair with a reference qubit per spin | $n$ | no |
| random basis instances | uniform random $\lvert z\rangle$, one circuit per instance, counts aggregated | 0 | no |
| `measure_plus` (heavy-hex) | H then mid-circuit measure on each spin | 0 | yes |

All three give the same record and readout statistics.

Heavy-hex bundles also accept two static, non-mixed inputs:
`input_strategy="zero"` (all spins $|0\rangle$) and `input_strategy="basis"`
with `basis_bits` (X on spin $v$ when bit $v$ is 1). The choice is stored in
`bundle.protocol.input_mode` and `bundle.protocol.basis_bits`. Without reused
field ancillas these circuits are static. By gauge covariance they give the same
law of every gauge-invariant quantity as a mixed input: fluxes, classes,
$s_bz_uz_v$, $s_vx_v$ and the energies. Raw record means differ:
$\mathbb E[s_b]=-\tanh(\beta c_b)\,z'_uz'_v$ instead of $0$. See
[physics.md](physics.md) §5.

## 8. Gauge classes

Fluxes are products of effective bond signs around the cycles of a fixed cycle
basis: $\phi_C=\prod_{b\in C}s_b\sigma_b$. Rectangular open lattices use the
elementary plaquettes; graph lattices (`GraphLattice`) use the cycles given by
the user or a deterministic fundamental cycle basis. The integer label is
`class_id` $=\sum_i [\phi_{C_i}=-1]\,2^i$.

## 9. Energy estimation

`conditioned_energy_from_counts` combines two circuits with the same record:
the z basis estimates the bond part $\sum_b s_b c_b z_u z_v$ and the x basis
the field part $\sum_v s_v\eta_v x_v$, sample by sample, so each sample is
assigned to the gauge class of its own record. A class without shots in one basis
has probability 0 there, and that part of its energy is unknown:
`classes_in_one_basis` lists such classes.
