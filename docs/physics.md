# Physics of the one-step circuits

This page derives the closed forms in `gauge_simulation.planted`
(the *planted model*), explains the heavy-hex circuits of `heavy_hex/` and the
input options, and records how both were validated. Term order, signs, angles
and bit conventions are fixed in [conventions.md](conventions.md); running on
devices is covered in [hardware.md](hardware.md).

## 1. One step of the instrument

Term $j=1,\dots,m$ (bonds in `lattice.edges` order, then fields in vertex order)
has a Pauli operator $P_j\in\{Z_uZ_v,X_v\}$, a signed coefficient $c_j$
($c_b=\gamma_b\sigma_b$, $c_v=\eta_v$) and an angle
$\theta_j=$ `ite_angle(beta, 1, c_j, mapping)`. Write

$$
t_j=\sin2\theta_j,\qquad \kappa_j=\cos2\theta_j;\qquad
\texttt{exact\_kraus}:\ t_j=-\tanh\beta c_j,\ \ \kappa_j=\operatorname{sech}\beta c_j
$$

(`linear`: $t_j=-\sin\beta c_j$, $\kappa_j=\cos\beta c_j$). Each term is the
two-outcome instrument

$$
K^{(j)}_{s}=\tfrac{1}{\sqrt2}\left(\cos\theta_j+s\sin\theta_j\,P_j\right),\qquad
\sum_{s=\pm1}K^{(j)\dagger}_{s}K^{(j)}_{s}=\mathbb 1\quad(P_j^2=\mathbb 1),
$$

and one step applies $K_s=K^{(m)}_{s_m}\cdots K^{(1)}_{s_1}$ to the input, followed
by a Z or X readout of the spins. All results below are for one step.

## 2. The planted law

Start from a basis state $|z'\rangle$, $z'\in\{\pm1\}^n$ (bit 0 ↔ $z'_v=+1$).

**Bonds.** $Z_uZ_v|z'\rangle=z'_uz'_v|z'\rangle$, so the bond layer keeps
$|z'\rangle$ and only multiplies it by $\prod_b(\cos\theta_b+s_b\sin\theta_b\,z'_uz'_v)/\sqrt2$:

$$
P(s_E\mid z')=\prod_{b=(u,v)\in E}\frac{1+s_b\,z'_uz'_v\,t_b}{2}.
$$

**Fields.** When field $v$ acts, the state is a product state with spin $v$
still in $|z'_v\rangle$, so $\langle\psi|X_v|\psi\rangle=0$ and
$\|K^{(v)}_{s_v}|\psi\rangle\|^2=\tfrac12\langle\psi|\psi\rangle$: each field record
is uniform and independent of everything else. Spin $v$ ends in
$\cos\theta_v|z'_v\rangle+s_v\sin\theta_v|{-z'_v}\rangle$.

**Readout.** Z basis: spin $v$ reads $-z'_v$ with probability $\sin^2\theta_v$,
independently of all records. X basis: $P(x_v\mid s_v)=(1+s_vx_vt_v)/2$,
independently of $z'$.

**Correlators and energy.** The per-sample estimators used by
`planted_comparison` therefore have the means

$$
\mathbb E[s_b z_u z_v]=t_b\,\kappa_u\kappa_v,\qquad \mathbb E[s_v x_v]=t_v ,
$$

independent of $z'$. The direct energy
$\sum_b c_b\,\mathbb E[s_bz_uz_v]+\sum_v\eta_v\,\mathbb E[s_vx_v]$ is, for
`exact_kraus` (`native_energy`, using $c_b\tanh\beta c_b=\gamma_b\tanh\beta\gamma_b$),

$$
E(\beta)=-\sum_{b=(u,v)}\frac{\gamma_b\tanh\beta\gamma_b}{\cosh\beta\eta_u\,\cosh\beta\eta_v}
-\sum_v\eta_v\tanh\beta\eta_v .
$$

**Maximally mixed input.** Average over uniform $z'$. Raw bond records become
unbiased, $\mathbb E[s_b]=0$, while the correlators above are unchanged.

### Effective signs, gauge classes and fluxes

Let $\tau_b=s_b z'_uz'_v$. By the bond law the $\tau_b$ are independent, with
$\mathbb E\tau_b=t_b$, and independent of $z'$. Every vertex of a cycle $C$ meets
two of its bonds, so the flux is
$\phi_C=\prod_{b\in C}s_b\sigma_b=\prod_{b\in C}\tau_b\sigma_b$. Hence **the flux
pattern has the law of independent effective signs** $\varepsilon_b=s_b\sigma_b$
with means

$$
m_b=\sigma_b t_b\overset{\text{exact\_kraus}}{=}-\tanh\beta\gamma_b,\qquad
P(\varepsilon_b=-1)=\frac{1+\tanh\beta\gamma_b}{2}=\frac{e^{\beta\gamma_b}}{2\cosh\beta\gamma_b}.
$$

$\varepsilon_b=-1$ is a ferromagnetic effective bond ($-\gamma_bZ_uZ_v$). For
uniform $\gamma_b=J>0$ this is the $\pm J$ model with $e^{-2\beta J}=(1-p)/p$,
$p=P(\varepsilon_b=-1)$: the disorder lies on the **Nishimori line** at the
circuit's own $\beta$ (`nishimori_probability`, `nishimori_beta`).

For a cycle basis $C_1,\dots,C_r$ and $S\subseteq\{1,\dots,r\}$,
$\mathbb E\prod_{k\in S}\phi_{C_k}=\prod_{b\in\triangle_{k\in S}C_k}m_b$
($\triangle$ is the symmetric difference of edge sets). A Walsh–Hadamard
transform gives the class law (`native_class_probabilities`):

$$
P(\phi=f)=2^{-r}\sum_{S\subseteq\{1,\dots,r\}}\Big(\prod_{k\in S}f_k\Big)
\prod_{b\in\triangle_{k\in S}C_k}m_b .
$$

Single fluxes: $\mathbb E\phi_C=\prod_{b\in C}m_b$ (`cycle_flux_expectations`),
e.g. $\tanh^6\beta\gamma$ for a hexagon with uniform $\gamma$. With the
maximally mixed input on a connected graph, records are uniform within each
class: $P(s_E)=P(\phi(s_E))/2^{\,n-1}$, because the gauge orbit of $s_E$ has
$2^{n-1}$ elements.

## 3. Heavy-hex primitive

On a heavy-hex device the spins sit on degree-3 qubits. Each bond uses the
degree-2 qubit $a$ between its spins. Each field uses a free neighbour of its
spin or, when the patch leaves none, a bond ancilla after that ancilla has been
measured and reset (`field_reuse_bonds`; the circuit is then dynamic).

**Bond.** $\mathrm{RY}(2\theta)|0\rangle_a=\cos\theta|0\rangle+\sin\theta|1\rangle$.
$\mathrm{CZ}(a,u)\,\mathrm{CZ}(a,v)$ gives $\cos\theta|0\rangle+\sin\theta|1\rangle Z_uZ_v$,
and H gives $\tfrac1{\sqrt2}\sum_{r\in\{0,1\}}|r\rangle\big(\cos\theta+(-1)^r\sin\theta\,Z_uZ_v\big)$.
Measuring $r$ applies $K_s$ with $s=(-1)^r$, so bit 0 ↔ $s=+1$.

**Field.** RY$(2\theta)$, CX$(a\to v)$, H, measure: the same algebra with $X_v$
in place of $Z_uZ_v$.

**Order and cost.** The CZs are diagonal and commute. Every field acts after
all CZs on its spin, because $X_v$ does not commute with $Z_uZ_v$; this
reproduces the term order bonds → fields. Within that constraint the order is
free, and it decides where the device leaves prepared states idle (section 5).
`gate_order="compact"` runs the CZs in the fewest parallel layers, a proper
colouring of the (ancilla, spin) pairs into at most 3 layers (König's theorem:
the graph is bipartite with maximum degree 3), without barriers.
`gate_order="pinned"` (the default) runs, on every spin, the CZs of the
ancillas that are reused for fields first, and adds barriers that pin each
preparation to the qubits it acts on next: $\mathrm{RY}_b$ to the two spins of
bond $b$, and the RY and CX of a field to its spin. On the 14-spin FakeFez
patch it needs 5 CZ layers instead of 3, and 6.77 µs instead of 6.72 µs with
`measure_plus`. Both orders apply the same gates, and every qubit and
classical bit sees the same sequence of operations up to the order of
consecutive CZs, so they implement the same instrument
(`tests/test_heavy_hex.py`). A patch with $n$ spins and $|E|$ bonds uses
$2|E|+n$ two-qubit gates and $n+|E|+(\text{free field ancillas})$ qubits: 18
and 18 for the 6-spin hexagon, 46 and 39 for the 14-spin patch, 80 and 65 for
the 24-spin patch on FakeFez.

**Placement.** `embed_honeycomb` seeds a greedy growth from every face of the
device's spin graph and from every edge-connected cluster of faces. A face is
a chordless cycle of at most 10 spins: a hexagon, or the 10-cycle around two
hexagons whose shared bond sits on a broken coupler (`docs/hardware.md`). It
keeps the patch with the largest cycle rank $|E|-n+1$, then the lowest
calibration cost. On FakeFez the 14-spin patch has three hexagons; the 24-spin
patch has four hexagons and one 10-cycle, and its cycle rank, 5, is the
largest an integer program finds over connected 24-spin patches without
broken couplers (section 7).

## 4. Maximally mixed inputs

The thermal protocol starts from $\mathbb 1/2^n$.

| input | how | extra qubits | circuit |
|---|---|---|---|
| `purification` (generic builder) | Bell pair with a reference qubit per spin | $n$ | static |
| random basis instances | uniform random $\lvert z'\rangle$ per circuit, counts aggregated | 0 | static |
| `measure_plus` (heavy-hex) | H, then measure each spin into its field record bit, overwritten later | 0 | dynamic |

All three give the same law of records and readouts. The reference qubits are
never measured, so the spins see $\mathbb 1/2^n$; a measured $|+\rangle$ is a
uniformly random basis state.

## 5. Gauge covariance and input choice

For $g\in\{\pm1\}^n$ let $G=\prod_{v:\,g_v=-1}X_v$. Then
$GZ_uZ_vG^\dagger=g_ug_v\,Z_uZ_v$ and $GX_vG^\dagger=X_v$, so

$$
G K_s G^\dagger = K_{g(s)},\qquad g(s)_b=g_ug_v\,s_b,\quad g(s)_v=s_v .
$$

Take $|z'\rangle=G|0\cdots0\rangle$ with $g=z'$. The joint law of $(s,z,x)$
from $|z'\rangle$ equals the law of $(g(s),\,g\circ z,\,x)$ from $|0\cdots0\rangle$:
$G$ relabels the Z readout and leaves the X readout alone. Call a function
gauge invariant if $f(g(s),g\circ z,x)=f(s,z,x)$ for all $g$. Examples are
fluxes and classes, $s_bz_uz_v$, $s_vx_v$, and the per-sample direct and
class-conditioned energies. Every such function has the same law for every
basis input, and hence for their uniform mixture, the maximally mixed input.

Raw records are not gauge invariant. For a basis input
$\mathbb E[s_b]=t_b\,z'_uz'_v$, which is $-\tanh\beta c_b$ for the zero input,
against $0$ for a mixed input (`per_term_predictions(..., input_bits=...)`).

**Checks.**
- Zero and maximally mixed inputs agree to $9\times10^{-14}$ on all
  gauge-invariant probabilities. This was checked by brute force on 1×2, 2×2,
  disordered 2×2 and the hexagon, at $\beta\in\{0.5,1,1.5\}$.
- The exact output distribution of the static 6-spin heavy-hex bundle matches
  the planted correlators, record means, fluxes, class law and energy to
  $10^{-9}$, for the zero input and for a random basis input
  (`tests/test_heavy_hex.py`).

**Static inputs on hardware.** `build_heavy_hex_bundle(..., input_strategy="zero")`
and `input_strategy="basis", basis_bits=...` therefore give the same physics with
a **static** circuit: no scratch measurement and, when no field ancilla is
reused, no reset. Every measurement is terminal, and the device needs no
dynamic-circuit support. They also drop one mid-circuit measurement layer: on
the FakeFez snapshot a measurement lasts 1.56 µs, against 84 ns for a CZ. The
inputs differ in what they test:

- `zero` tests the least. During the bond layer every spin is $|0\rangle$, so
  each CZ only meets the $|0\rangle$ value of its spin, where it ideally acts
  as the identity, and the conditional phase is never exercised. The Z readout
  is dominated by 0s.
- `basis` with random bits puts both values on the spins. Then $z'_uz'_v=-1$
  on part of the bonds, so the CZ phase and both readout values are exercised.
  Several random instances average out input-dependent errors.
- `measure_plus` draws a fresh random input in every shot, as the true mixed
  state does. The price is a mid-circuit measurement layer: a dynamic circuit,
  a longer run time and extra measurement error.

**Noise breaks the equivalence unless it is gauge covariant.** Pushed through
the circuit, $G$ stays a Pauli string $Q$: $X_v$ on the flipped spins and, on a
bond ancilla with $g_ug_v=-1$, $Z_a$ between its CZs and $X_a$ after its final
$H$ (heavy-hex primitive: $\mathrm{CZ}_{au}X_u=X_uZ_a\mathrm{CZ}_{au}$ and
$HZ_a=X_aH$), which is what flips the record. The argument carries over to a
noisy circuit only if every noise channel commutes with conjugation by the
string at its location, $\mathcal N(Q\rho Q^\dagger)=Q\,\mathcal N(\rho)\,Q^\dagger$.
Pauli channels do, because $QPQ^\dagger=\pm P$, so depolarising and dephasing
noise keep all inputs equivalent. Amplitude damping ($T_1$) and asymmetric
readout, on spins or ancillas, do not: conjugating decay towards $|0\rangle$ by
$X$ gives decay towards $|1\rangle$. With such noise, a fixed basis input biases the gauge-invariant
estimators by an amount that depends on its bits. A uniform mixture of inputs
is the maximally mixed input for any noise, by linearity. `measure_plus`
realises that mixture shot by shot, up to errors of the scratch measurement
itself; a set of random basis instances realises it as an average over
instances. On the FakeFez noise model (6-spin patch, $\beta=1$, 20000 shots
per basis) six runs (`measure_plus`, `zero`, and basis inputs 111111 twice,
100001, 100101) give energies from $-4.432$ to $-4.467$, $\pm0.018$ each,
with $\chi^2=2.26$ on 5 degrees of freedom. That model applies $T_1$
only to gate and measurement operands, never to idle qubits, and makes readout
symmetric: on qubit 21 the snapshot lists $P(0|1)=1.3\%$ and $P(1|0)=0.05\%$,
the model uses $0.68\%$ both ways. `backends.DeviceLikeEmulator` adds both:
the published asymmetric readout errors, and thermal relaxation on every idle
gap of a schedule with the device durations, as late as possible (ALAP, the
default) or as soon as possible (ASAP). How the device places idle time is
not published; the two schedules bracket it.

`tools/device_like_emulator.py` runs the 6-spin patch with 20000 shots per
basis and six inputs (`measure_plus`, `zero`, basis 111111, 100100, 001011,
100001; exact $E=-4.852$), and the 14-spin patch with 10000 shots and four
inputs (`measure_plus`, `zero`, all ones, 00101110000110; exact
$E=-11.908$), at $\beta=1$. Each entry is the inverse-variance mean of the
readout-mitigated energy (section 6) over the inputs, as a fraction of the
exact energy, and the $\chi^2$ of the inputs about that mean:

| gate order, schedule | 6 spins (5 dof) | 14 spins (3 dof) |
|---|---|---|
| compact, no idle relaxation | 0.988, $\chi^2=7.6$ | 0.980, $\chi^2=2.6$ |
| compact, ALAP | 0.984, $\chi^2=3.6$ | 0.960, $\chi^2=19.2$ |
| compact, ASAP | 0.979, $\chi^2=32.5$ | 0.942, $\chi^2=27.3$ |
| pinned, ALAP | 0.985, $\chi^2=3.8$ | 0.977, $\chi^2=10.2$ |
| pinned, ASAP | 0.982, $\chi^2=3.1$ | 0.972, $\chi^2=12.9$ |

The raw energies reach 0.913–0.922 (6 spins) and 0.863–0.897 (14 spins) of
the exact value, with $\chi^2$ from 11.9 to 44.6: asymmetric readout makes the
raw estimators input dependent, and mitigation removes that part. The
per-term ratios show three losses from idle time:

- *Compact, ASAP: early basis changes wait.* With `measure_plus` the RYs run
  at the start and wait 1.7 µs for the scratch measurement of the spins; the
  6-spin `measure_plus` ratio drops to 0.959, against 0.980–0.985 for the
  static inputs. On 14 spins the H that turns a field's CX into a CZ runs
  right after the spin's last CZ, and the five spins whose field reuses a bond
  ancilla then wait 3.1–3.2 µs in the $X$ basis for its measurement and reset.
  Spin 63 ($T_2=10.4$ µs) keeps $e^{-3.1/10.4}=0.74$ of its coherence and
  spin 81 ($T_2=20$ µs) 0.86; the bonds that touch them keep 0.61–0.82 of
  their exact value.
- *Compact, ALAP: bond ancillas wait entangled with the spins.* The CZs that
  precede a reused ancilla's CZ on a spin are pulled early, and 6 of the 16
  bond ancillas wait 3.3–3.4 µs between preparation and measurement. Bond 7,
  whose ancilla (qubit 46) has $T_2=11$ µs, keeps 0.64–0.72 of its exact value.
- *Spins in $|1\rangle$ relax* under both orders and schedules while they
  wait, mostly for the mid-circuit measurement and reset of reused ancillas.
  This orders the inputs by their number of 1s, with `zero` (the $T_1$ fixed
  point) least biased: pinned, 14 spins, `zero` 0.985 and 0.982 against all
  ones 0.969 and 0.962 (ALAP, ASAP). It is the input dependence that remains.

The pinned order removes the first two. Under either schedule a prepared
ancilla idles at most 0.25 µs between preparation and measurement and a
rotated spin 0.02 µs (`tests/test_heavy_hex.py`), and the mean ratio moves by
at most 0.005 between schedules. Both halves of the change are needed: the
reuse-first CZ order alone fixes ALAP (14 spins: 0.976, $\chi^2=13.2$) but not
ASAP (0.942), and a single barrier after the bond measurements instead of the
pins fixes bond 7 under ALAP but makes the spins wait longer (0.959,
$\chi^2=38.7$). The pinned order is therefore the default. The comparison has
to be repeated on the device:
`tools/configs/pilot_heavy_hex_fez_static_control.json` is the static-input
control for the `measure_plus` pilot.

## 6. Readout-error mitigation

`mitigation/`. Every classical bit has an independent assignment error set by the
device qubit $q$ it was read from: $e^0_q=P(1|0)$ (IBM `prob_meas1_prep0`) and
$e^1_q=P(0|1)$ (`prob_meas0_prep1`). For a sign $y=1-2\,\mathrm{bit}$,

$$
\mathbb E[\tilde y\,|\,y]=\alpha_q+\lambda_q y,\qquad
\lambda_q=1-e^0_q-e^1_q,\qquad \alpha_q=e^1_q-e^0_q ,
$$

so $\hat y=(\tilde y-\alpha_q)/\lambda_q$ has $\mathbb E[\hat y\,|\,y]=y$. Given the true
outcomes the errors of distinct bits are independent, hence
$\mathbb E\big[\prod_{i\in S}\hat y_i\big]=\mathbb E\big[\prod_{i\in S}y_i\big]$ for every set
$S$ of distinct bits. All estimators are of this form; with several steps they use the
record bits $s$ of the last one:

- per-term correlators $\hat s_b\hat z_u\hat z_v$ and $\hat s_v\hat x_v$ (3 and 2 bits);
- the direct energy, a sum of them with coefficients $\gamma_b\sigma_b$ and $\eta_v$;
- cycle fluxes $\prod_{b\in C}\sigma_b\hat s_b$;
- class probabilities. With basis cycles $C_1,\dots,C_r$ and class bits $x\in\{0,1\}^r$,
  $P(x)=2^{-r}\sum_{A}(-1)^{|A\cap x|}\,\mathbb E\big[\prod_{k\in A}F_k\big]$, and
  $\prod_{k\in A}F_k=\prod_{b\in\triangle_{k\in A}C_k}\sigma_b s_b$ because $s_b^2=1$:
  a product over the symmetric difference, i.e. over distinct bits.

Every shot gives one mitigated value, so standard errors are sample standard errors. The
variance of a $k$-bit product grows by roughly $\prod_i\lambda_i^{-2}$ (a few per cent per
bit at IBM readout errors). Mitigated class probabilities are unbiased but can be slightly
negative.

Bits measured several times keep the last measurement (the `measure_plus` scratch
measurements are overwritten by the record), and the device qubit of each bit comes from the
executed (transpiled) circuit. Not modelled: crosstalk, readout errors that depend on
earlier measurements, and measurements that disturb the state differently from what they
report. Measurement twirling gives both errors of a qubit their mean
$(e^0_q+e^1_q)/2$, but a snapshot has the published pair, so $\hat y$ is off by
$-\alpha_q/\lambda_q$. With the errors of FakeFez, the energy of the 6-spin patch at
$\beta=1$ is then off by −1.1 to +0.8 %, depending on the input (0.003 % on average over all
64). A same-job calibration measures the right errors, and `ReadoutErrors.symmetrized()`
gives them for a snapshot.
With symmetric errors ($\alpha_q=0$) mitigation only rescales each term by
$\prod_i\lambda_i^{-1}$; with asymmetric errors it also removes input-dependent offsets,
which is what the static-input control needs (section 5).

**Checks.** Readout channel applied analytically to the exact output law of the static
6-spin heavy-hex patch and of a generic 4-cycle: mitigated correlators, fluxes, energy and
class probabilities equal the planted values to $10^{-9}$ (raw ones are off by
$>10^{-2}$). For a trajectory of two steps they equal the estimates without readout errors.
With $e^0=e^1=0$ the mitigated and raw estimates agree for every architecture with one, two
and three steps. Aer with readout-only noise, 20000 shots: raw energy $>8\sigma$ off,
mitigated within $4.5\sigma$ (`tests/test_mitigation.py`).

### Same-job calibration and its uncertainty

Published errors drift. With `readout_calibration` each job also prepares all measured
qubits in $|0\rangle$, then in $|1\rangle$, with the job's $N$ shots (one shot count per
job is a Runtime rule). Then $k^0_q\sim\mathrm{Bin}(N,e^0_q)$ and
$k^1_q\sim\mathrm{Bin}(N,e^1_q)$, independent of the experiment's shots;
$\hat e^{a}_q=k^a_q/N$ is unbiased, with variance estimated as $\tilde e(1-\tilde e)/N$,
$\tilde e=(k+\tfrac12)/(N+1)$, which stays positive when no error was read. These
circuits measure preparation and readout together: residual excitation of $|0\rangle$
and the X gate's error count as readout errors, as in the published `prob_meas*`.

The mitigated estimator $\hat Y(\hat e)$ is a smooth function of the calibration, so to
first order (delta method)

$$
\operatorname{Var}\hat Y\simeq\sigma^2_{\text{shots}}
+\sum_{q,a}\Big(\frac{\partial\hat Y}{\partial e^a_q}\Big)^2\operatorname{Var}\hat e^a_q .
$$

From $\partial\hat y/\partial e^0=(1+\hat y)/\lambda$ and
$\partial\hat y/\partial e^1=-(1-\hat y)/\lambda$, for the mean $m_T$ of a product over a
set $T$ of bits (mitigated signs are never zero),

$$
\frac{\partial m_T}{\partial e^0_q}=\sum_{i\in T:\,q(i)=q}\frac{m_T+m_{T\setminus i}}{\lambda_q},
\qquad
\frac{\partial m_T}{\partial e^1_q}=\sum_{i\in T:\,q(i)=q}\frac{m_T-m_{T\setminus i}}{\lambda_q}.
$$

For example, a bit that is always $+1$ ($m_T=m_{T\setminus i}$) depends on $e^0$ only. The
energy and the class probabilities are linear combinations of such means, so their
gradients are summed before squaring. Each job's calibration is an independent set of
parameters, and one calibration shared by several bases is one set. The bias from the
nonlinearity in $1/\hat\lambda$ is of second order, relative size
$\operatorname{Var}\hat\lambda/\lambda^2\approx10^{-5}$ at $N=4000$.
`ReadoutMitigator` reports the calibration part as `calibration_stderr` and includes it in
`stderr`.

**Checks** (`tests/test_readout_calibration.py`):
- the analytic gradients equal central finite differences to $10^{-6}$ (relative) for the
  energy, every term, flux and class probability, also with a calibration shared by two
  bases;
- over 400 independent calibrations ($N=2000$, 4-cycle with exact output law), the spread
  of the mitigated energy is $0.00973$ against $0.00972$ from the delta method, and the
  mean is $1.0$ standard error from the exact value;
- on the emulator (6 spins, $\beta=1$, 4000 shots, readout errors only), the estimated
  errors match the applied ones, and the energy is $-4.837\pm0.047$ (calibration part
  $0.009$) against $-4.852$.

At these shot counts the calibration adds a few per cent to the energy's error.

### Testing the per-qubit readout model

Mitigation assumes that readout flips are independent between qubits, with fixed rates (a
product of per-qubit confusion matrices). The calibration circuits test this. In each of
them, let $F_{s,q}=1$ when shot $s$ reads qubit $q$ wrong. For a pair $(a,b)$ with $k_a$
and $k_b$ flips and $J_{ab}=\sum_sF_{s,a}F_{s,b}$ joint flips in $N$ shots, independence
makes $J_{ab}$ hypergeometric given the margins,

$$
P(J_{ab}=j\mid k_a,k_b)=\binom{k_a}{j}\binom{N-k_a}{k_b-j}\Big/\binom{N}{k_b},
$$

so $p_{ab}=P(J_{ab}\ge j_{\text{obs}}\mid k_a,k_b)$ (the one-sided Fisher exact test) needs
no large-$N$ approximation; at these error rates $k_ak_b/N$ is often below 1. Holm's
adjustment over all pairs, both preparations and all jobs of a run bounds the family-wise
error rate, and `analyse_run` flags pairs with adjusted $p\le0.01$
(`readout_flip_correlations.csv`; `correlated_flips` in the summary). A pair with a qubit
that never flips is no test ($p=1$ for every outcome) and is left out of the adjustment.
The bound still holds, because the test is conditioned on $k_a$ and $k_b$. A positive result
means correlated readout errors (crosstalk, leakage, bursts) or rates that change between
shots. Errors that depend on a neighbour's state are not tested, because both circuits
prepare every qubit alike; that would need mixed preparations.

Why it matters: if a common event flips both bits with probability $\varepsilon$ on top
of independent flips, the product of the two bits is unchanged by it, but the per-qubit
correction counts it in both rates, so the mitigated two-bit mean is too large by the
factor $(1-2\varepsilon)^{-2}\approx1+4\varepsilon$ for symmetric errors (1.2 % at
$\varepsilon=0.003$), and by $\approx4\varepsilon\,y_ay_b$ to leading order for asymmetric
ones.

**Checks** (`tests/test_readout_calibration.py`; `python tools/readout_model_check.py`):
the $p$-values equal `scipy.stats.fisher_exact(..., alternative="greater")`. Simulated
calibrations at the pilot's size (18 qubits, 3 jobs, 4000 shots, 918 tests per run;
$P(1|0)$ 0.4–2 %, $P(0|1)$ 1–5 %), 300 runs with independent flips: family-wise
false-positive rate 0.003 at $\alpha=0.01$ and 0.013 at $\alpha=0.05$ (exact discrete tests
are conservative). One pair read wrong together in a fraction $\varepsilon$ of the
all-$|1\rangle$ shots of every job, 100 runs per value: flagged in 10 %, 55 %, 91 % and
100 % of the runs at $\varepsilon=0.001$, $0.002$, $0.003$ and $0.005$, almost always that
pair alone. The test therefore catches joint-flip rates from about 0.3 %, where two-bit
means are biased by about 1 %. Nothing is flagged on the emulator test run or on the
FakeFez-model control run (612 tests, smallest unadjusted $p=0.0036$).

## 7. Validation

| check | result |
|---|---|
| planted closed forms vs brute-force simulation, 5 graphs | max deviation $2.5\times10^{-12}$ |
| deferred-measurement simulation, 6-spin heavy-hex bundle: record law, correlators, energy | $2\times10^{-18}$, $4\times10^{-15}$, $10^{-14}$ |
| heavy-hex structure at 6, 14, 24 spins on FakeFez, FakeTorino, FakeSherbrooke | correct; the Fez layout is rejected on Torino |
| placement at 6, 14, 24 spins on eight fake IBM devices | no broken coupler (error $\ge0.5$) or near-dead qubit used; at 14 and 24 spins the cycle rank equals an integer-program optimum on FakeFez, Torino, Sherbrooke, Kingston, Marrakesh |
| MPS sampler on the dynamic circuit, 24 runs | mean $\chi^2$ 12.36 on 12 degrees of freedom |
| zero vs maximally mixed input, gauge-invariant probabilities | $9\times10^{-14}$ |
| static 6-spin bundle (zero and random basis input) vs planted | $<10^{-9}$ |
| `DeviceLikeEmulator` on FakeManila: readout-only and idle-only channels vs the published $P(1\vert0)$, $P(0\vert1)$ and the $T_1$/$T_2$ decay of the scheduled idle time | within $4.5\sigma$ at 20000 shots (`tests/test_emulator.py`) |

**Aer MPS precision.** With Aer's default MPS `chop_threshold` (1e-8), small
amplitudes are discarded and exact probabilities are biased. The resulting
energy errors are $-2.6\times10^{-6}$ (4-cycle, 16 qubits, $\beta=2$),
$-3.5\times10^{-5}$ (5-chain and 5-ring, $\beta=1.5$) and $-1.50\times10^{-3}$
(hexagon, 24 qubits with the purification reference, $\beta=1.5$). `backends.default_simulator` sets
`chop_threshold=1e-30`. All these cases then agree with the closed forms to
about $10^{-12}$ (hexagon: $6\times10^{-13}$, all 262144 outcomes kept), and
the truncation threshold makes no visible difference.
`tests/test_aer_backend.py` guards the 4-cycle case.

**Sampling sweep.** Produced by `python tools/validate_heavy_hex.py`
(FakeFez embeddings, noiseless MPS sampler, ancilla/Z/X bases). Each row has 14,
34 or 58 checked quantities (per-term correlators, fluxes, direct energy).
Columns:
- "aer": circuit sampling; "planted": `PlantedExecutor` on the same bundle;
- max $|z|$: the largest z-score over all checked quantities;
- $p$: chi-square p-values of the class law decoded from the ancilla, Z and X
  runs.

| spins | $\beta$ | shots/basis | max $\lvert z\rvert$ aer | max $\lvert z\rvert$ planted | $E$ exact | $E$ aer | $p$ ancilla / Z / X (aer) |
|---|---|---|---|---|---|---|---|
| 6 | 0.5 | 20000 | 1.49 | 1.33 | −3.276 | −3.254 ± 0.018 | 0.15 / 0.30 / 0.38 |
| 6 | 1.0 | 20000 | 2.03 | 2.32 | −4.852 | −4.845 ± 0.017 | 0.30 / 0.014 / 0.060 |
| 6 | 1.5 | 20000 | 1.86 | 2.73 | −5.129 | −5.133 ± 0.017 | 0.68 / 0.55 / 0.72 |
| 14 | 0.5 | 10000 | 2.47 | 2.34 | −8.149 | −8.137 ± 0.041 | 0.80 / 0.25 / 0.45 |
| 14 | 1.0 | 10000 | 1.82 | 2.77 | −11.91 | −11.93 ± 0.040 | 0.67 / 0.91 / 0.30 |
| 14 | 1.5 | 10000 | 2.28 | 1.63 | −12.38 | −12.41 ± 0.040 | 0.054 / 0.30 / 0.40 |
| 24 | 0.5 | 5000 | 2.33 | 2.53 | −14.11 | −14.12 ± 0.076 | 0.71 / 0.018 / 0.16 |
| 24 | 1.0 | 5000 | 3.06 | 3.16 | −20.58 | −20.54 ± 0.076 | 0.27 / 0.58 / 0.36 |
| 24 | 1.5 | 5000 | 2.99 | 2.01 | −21.34 | −21.27 ± 0.076 | 0.35 / 0.81 / 0.14 |

The 24-spin patch has 28 bonds and five cycles (four hexagons and one
10-cycle, section 3). The largest deviation is one of its 58 quantities at
$\beta=1$ ($|z|=3.06$); over the 318 aer quantities of the table about 0.7
are expected beyond $3.06$ by chance, and the planted sampler, which draws
from the exact law, reaches $3.16$ on the same patch. On the 6-spin patch the
generic logical circuit and the heavy-hex circuit agree on the direct energy,
the class probabilities and the class-resolved energies (largest $|z|=2.61$
among 15 quantities, a class-resolved energy at $\beta=0.5$).

**Noisy rehearsal.** `notebooks/tutorials/08_pilot_rehearsal.ipynb` runs the
same patches with the FakeFez noise model (stored execution: 2000 shots per
basis, seeded, pinned gate order). The noise biases the energy towards zero. At
$\beta=1$, 14 spins give $-10.73\pm0.09$ against $-11.908$, and
$-11.72\pm0.10$ after readout mitigation (section 6). With 20000 shots per
basis (energy $-10.71\pm0.03$) the three hexagon fluxes are $0.067$, $0.065$
and $0.064$ ($\pm0.007$ each) against $0.0795$. The stored execution's $0.140$,
$0.112$ and $0.022$ ($\pm0.022$ each) are a rare draw ($\chi^2=17$ on 3 degrees
of freedom, $p\approx7\times10^{-4}$): 16 repeats with other seeds scatter by
$0.018$–$0.025$ per flux, as their error bars state. For 6 spins a
20000-shot run gives $-4.434\pm0.018$ against $-4.852$, and $-4.752\pm0.019$
after mitigation: readout error is about three quarters of the loss, and the
remaining 2.1 % is gate noise ($5.2\sigma$). The stored execution's 6-spin
values, $-4.41\pm0.06$ and $-4.73\pm0.06$, agree.
