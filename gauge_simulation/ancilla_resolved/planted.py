r"""Exact planted classical model of the one-step ancilla-resolved circuit.

Conventions (package-wide)
--------------------------
Terms ``j = 0 .. m-1``: bonds ``b = (u, v)`` in ``lattice.edges`` order with
:math:`P_b = Z_uZ_v` and signed coefficient :math:`c_b=\gamma_b\sigma_b`
(:math:`\sigma_b` = compiled sign), then fields ``v`` in vertex order with
:math:`P_v = X_v`, :math:`c_v=\eta_v`. Record bit ``j`` holds term ``j``; bit 0
means :math:`s_j=+1`. The effective bond sign is :math:`\varepsilon_b=s_b\sigma_b`
and the branch Hamiltonian is
:math:`H_s=\sum_b\gamma_b\varepsilon_bZ_uZ_v+\sum_v\eta_vs_vX_v`.

Circuit
-------
One step of the generic circuit (any architecture) or of the heavy-hex circuit
applies, for record :math:`s\in\{\pm1\}^m`,

.. math::
    K_s = K^F K^B,\quad K^B=\prod_b k_b(s_b),\quad K^F=\prod_v k_v(s_v),\quad
    k_j(s)=\frac{\cos\theta_j+s\sin\theta_jP_j}{\sqrt2},

with :math:`\theta_j=` ``ite_angle(beta, 1, c_j, mapping)``. Bond factors
commute and fields act on distinct spins, so only "every field after the bonds
of its spin" matters. For ``mapping="exact_kraus"``,
:math:`\tan\theta_j=\tanh(-\beta c_j/2)`, so :math:`k_j(s)\propto e^{-\beta sc_jP_j/2}` and

.. math::
    t_j:=\sin2\theta_j=-\tanh\beta c_j,\qquad \cos2\theta_j=1/\cosh\beta c_j .

The input is maximally mixed, :math:`\rho_0=\mathbb 1/2^n` (``purification``
or ``measure_plus`` input modes).

Record law
----------
:math:`k_j^\dagger k_j=(1+st_jP_j)/2` and :math:`K^B` is diagonal with
:math:`K^B(z)^2=w_s(z):=\prod_b(1+s_bz_uz_vt_b)/2`. Diagonal elements of a
non-empty product of :math:`X_v` vanish, hence

.. math::
    P(s)=2^{-n}\,\mathrm{Tr}\,K_s^\dagger K_s=2^{-n_F}\;2^{-n}\sum_z w_s(z).

Planted form: draw :math:`z'` uniformly; draw every bond record independently
with :math:`P(s_b|z')=\tfrac12(1+s_bz'_uz'_vt_b)`; field records are uniform.
Therefore :math:`E[s_j]=0` for every term. With :math:`t_b=\tanh K_b`,
:math:`P(s_B)=Z(s_B)/(2^n\prod_b2\cosh K_b)`, where
:math:`Z(s_B)=\sum_z e^{\sum_bK_bs_bz_uz_v}` is the zero-field random-bond
Ising partition function; for exact_kraus :math:`K_b=-\beta c_b`.

Readout
-------
* Z basis: :math:`\langle z|K^F|z'\rangle` factorises over spins, so given
  :math:`(z', s)` every spin is flipped independently with probability
  :math:`\sin^2\theta_v` (independently of :math:`s_v`).
* X basis: :math:`K^F` is diagonal in the X basis and
  :math:`|\langle x|z\rangle|^2=2^{-n}`, so :math:`x` is independent of the
  bonds and :math:`P(x_v|s_v)=\tfrac12(1+s_vx_vt_v)`.

Informative per-term quantities (record x readout correlators):

.. math::
    \langle s_bz_uz_v\rangle_Z=t_b\cos2\theta_u\cos2\theta_v,\qquad
    \langle s_vx_v\rangle_X=t_v .

The direct energy of ``measurements.conditioned_energy_from_counts`` is
:math:`E=\sum_b\gamma_b\langle\varepsilon_bz_uz_v\rangle+\sum_v\eta_v\langle s_vx_v\rangle
=\sum_bc_bt_b\cos2\theta_u\cos2\theta_v+\sum_v\eta_vt_v`, i.e. for exact_kraus

.. math::
    E=-\sum_b\frac{\gamma_b\tanh\beta\gamma_b}{\cosh\beta\eta_u\cosh\beta\eta_v}
      -\sum_v\eta_v\tanh\beta\eta_v ,

independent of the compiled signs.

Gauge classes: Bernoulli on the Nishimori line
----------------------------------------------
Let :math:`x_b=s_bz'_uz'_v`. The planted form says that the :math:`x_b` are
independent with :math:`P(x_b=\pm1)=(1\pm t_b)/2` and :math:`s_B` is their
gauge transform by :math:`z'`: :math:`P(s_B)=2^{-n}\sum_z\prod_b
P_{\rm Bern}(x_b=s_bz_uz_v)`. Cycle fluxes are gauge invariant, so the class
law of the effective signs equals that of *independent* effective signs with
mean :math:`m_b=\sigma_bt_b` (:math:`=-\tanh\beta\gamma_b` for exact_kraus,
whatever the compiled signs). The ferromagnetic effective coupling
:math:`J_b=-\gamma_b\varepsilon_b>0` therefore occurs with probability
:math:`(1+\tanh\beta|\gamma_b|)/2` = :func:`nishimori_probability`: in this
:math:`H=\sum\gamma\sigma ZZ+\sum\eta X` convention the favoured effective sign
is :math:`-1` for :math:`\gamma_b>0`. Cycle fluxes have
:math:`E[\prod_{b\in C}\varepsilon_b]=\prod_{b\in C}m_b`, and the joint law of
the :math:`r` basis fluxes is a Walsh-Hadamard transform over the :math:`2^r`
flux patterns, :math:`P(f)=2^{-r}\sum_{A}\chi_A(f)\prod_{b\in\oplus_{k\in A}C_k}m_b`,
which scales to heavy-hex patches (24 spins, 7 cycles: 128 patterns).

Static inputs (gauge covariance)
--------------------------------
For a basis input :math:`|z'\rangle` (``input_mode="zero"``: :math:`z'=+1`;
``"basis"``: :math:`z'_v=1-2\,b_v` with ``basis_bits`` :math:`b`) the same
algebra gives independent bond records with :math:`E[s_b]=t_bz'_uz'_v`,
uniform field records, Z readout :math:`z'` with independent flips
(probability :math:`\sin^2\theta_v`) and the X readout above. Equivalently,
:math:`G=\prod_{v:z'_v=-1}X_v` maps :math:`K_s` to :math:`K_{g(s)}` with
:math:`g` flipping :math:`s_b` by :math:`z'_uz'_v`, and leaves X readout
unchanged: every gauge-invariant quantity (fluxes, :math:`s_bz_uz_v`,
:math:`s_vx_v`, class probabilities and class energies) has the same law as
for the maximally mixed input. Only the raw record means differ
(``per_term_predictions(..., input_bits=...)``).
"""

from __future__ import annotations

from math import inf, sqrt
from typing import TYPE_CHECKING, Mapping, Sequence

import numpy as np
import pandas as pd

from .circuits import CircuitBundle, add_final_measurements
from .circuits.primitive import ite_angle
from .execution import CircuitExecution
from .executors.base import BackendExecutor, ExecutionJob
from .measurements import displayed_bits_little_endian
from .models import TFIMSpec
from .protocols import ANGLE_MAPPINGS, MAXIMALLY_MIXED_INPUT_MODES

if TYPE_CHECKING:
    from qiskit import QuantumCircuit

PLANTED_BACKEND_NAME = "planted"
#: Input modes the planted model covers: maximally mixed, or a basis state.
PLANTED_INPUT_MODES = MAXIMALLY_MIXED_INPUT_MODES | {"zero", "basis"}
_BASIS_STREAM = {"ancilla": 0, "z": 1, "x": 2}
_MAX_CYCLE_RANK = 20


def _term_angles(spec: TFIMSpec, beta: float, angle_mapping: str) -> np.ndarray:
    if beta < 0:
        raise ValueError("beta must be non-negative.")
    if angle_mapping not in ANGLE_MAPPINGS:
        raise ValueError(f"angle_mapping must be one of {sorted(ANGLE_MAPPINGS)}.")
    return np.array(
        [ite_angle(beta, 1, term.signed_coefficient, angle_mapping) for term in spec.terms],
        dtype=float,
    )


def _bond_arrays(spec: TFIMSpec) -> tuple[np.ndarray, np.ndarray]:
    edges = np.asarray(spec.lattice.edges, dtype=np.int64).reshape(-1, 2)
    return edges[:, 0], edges[:, 1]


def _input_bit_array(spec: TFIMSpec, input_bits: Sequence[int]) -> np.ndarray:
    bits = np.asarray(tuple(int(bit) for bit in input_bits), dtype=np.uint8)
    if bits.shape != (spec.num_system_qubits,) or np.any(bits > 1):
        raise ValueError(
            f"input_bits must hold one 0/1 value per spin ({spec.num_system_qubits}); "
            f"received {tuple(input_bits)!r}."
        )
    return bits


def planted_input_bits(bundle: CircuitBundle) -> np.ndarray | None:
    """Input basis state of a bundle as 0/1 bits, or ``None`` for a maximally mixed input."""

    mode = bundle.protocol.input_mode
    if mode in MAXIMALLY_MIXED_INPUT_MODES:
        return None
    if mode == "zero":
        return np.zeros(bundle.spec.num_system_qubits, dtype=np.uint8)
    if mode == "basis":
        return _input_bit_array(bundle.spec, bundle.protocol.basis_bits or ())
    raise ValueError(
        f"input_mode={mode!r} is not a planted input; supported: {sorted(PLANTED_INPUT_MODES)}."
    )


def per_term_predictions(
    spec: TFIMSpec,
    beta: float,
    angle_mapping: str = "exact_kraus",
    input_bits: Sequence[int] | None = None,
) -> pd.DataFrame:
    """Exact per-term predictions of the one-step planted model.

    One row per term (spec order: bonds, then fields). Columns:

    ``beta``, ``term``, ``kind`` (``"ZZ"``/``"X"``), ``sites``,
    ``coefficient`` (:math:`\\gamma_b` or :math:`\\eta_v`), ``compiled_sign``,
    ``signed_coefficient`` (:math:`c_j`), ``theta`` (:math:`\\theta_j`),
    ``sin2theta`` (:math:`t_j`), ``cos2theta``;
    ``record_mean`` = :math:`E[s_j]`: 0 for the maximally mixed input
    (``input_bits=None``); for a basis input ``input_bits`` (bit 1 means
    :math:`z'_v=-1`) :math:`t_bz'_uz'_v` on bonds and 0 on fields;
    ``basis`` = readout basis of the informative correlator (``"z"`` for bonds,
    ``"x"`` for fields); ``correlator`` = its formula with the *measured* sign
    :math:`s_j` (``"s*z_u*z_v"`` or ``"s*x_v"``); ``expected`` = its value,
    :math:`t_b\\cos2\\theta_u\\cos2\\theta_v` or :math:`t_v`; ``variance`` =
    single-shot variance :math:`1-\\text{expected}^2` (the product is
    :math:`\\pm1`); ``energy_contribution`` = :math:`c_j\\times` ``expected``
    (these sum to :func:`native_energy`).
    """

    theta = _term_angles(spec, beta, angle_mapping)
    sin2 = np.sin(2 * theta)
    cos2 = np.cos(2 * theta)
    n_bonds = spec.num_bond_terms
    field_cos2 = cos2[n_bonds:]
    planted = (
        None if input_bits is None else 1 - 2 * _input_bit_array(spec, input_bits).astype(np.int64)
    )
    rows = []
    for term in spec.terms:
        j = term.index
        record_mean = 0.0
        if term.kind == "ZZ":
            u, v = term.sites
            expected = sin2[j] * field_cos2[u] * field_cos2[v]
            basis, formula = "z", "s*z_u*z_v"
            if planted is not None:
                record_mean = float(sin2[j] * planted[u] * planted[v])
        else:
            expected = sin2[j]
            basis, formula = "x", "s*x_v"
        rows.append(
            {
                "beta": float(beta),
                "term": j,
                "kind": term.kind,
                "sites": term.sites,
                "coefficient": term.coefficient,
                "compiled_sign": term.compiled_sign,
                "signed_coefficient": term.signed_coefficient,
                "theta": float(theta[j]),
                "sin2theta": float(sin2[j]),
                "cos2theta": float(cos2[j]),
                "record_mean": record_mean,
                "basis": basis,
                "correlator": formula,
                "expected": float(expected),
                "variance": float(1.0 - expected**2),
                "energy_contribution": float(term.signed_coefficient * expected),
            }
        )
    return pd.DataFrame(rows)


def native_energy(spec: TFIMSpec, beta: float, angle_mapping: str = "exact_kraus") -> float:
    """Exact direct (unconditioned) energy of the one-step circuit.

    :math:`\\sum_bc_b\\sin2\\theta_b\\cos2\\theta_u\\cos2\\theta_v+\\sum_v\\eta_v\\sin2\\theta_v`;
    for exact_kraus angles this equals
    :math:`-\\sum_b\\gamma_b\\tanh\\beta\\gamma_b/(\\cosh\\beta\\eta_u\\cosh\\beta\\eta_v)
    -\\sum_v\\eta_v\\tanh\\beta\\eta_v`.
    """

    theta = _term_angles(spec, beta, angle_mapping)
    sin2 = np.sin(2 * theta)
    cos2 = np.cos(2 * theta)
    n_bonds = spec.num_bond_terms
    u, v = _bond_arrays(spec)
    coefficients = np.array([term.signed_coefficient for term in spec.terms], dtype=float)
    field_cos2 = cos2[n_bonds:]
    bonds = np.sum(coefficients[:n_bonds] * sin2[:n_bonds] * field_cos2[u] * field_cos2[v])
    fields = np.sum(coefficients[n_bonds:] * sin2[n_bonds:])
    return float(bonds + fields)


def effective_sign_means(
    spec: TFIMSpec,
    beta: float,
    angle_mapping: str = "exact_kraus",
) -> np.ndarray:
    """Means :math:`m_b=\\sigma_b\\sin2\\theta_b` of the independent effective signs.

    These are the Bernoulli parameters of the gauge-fixed class law
    (:math:`-\\tanh\\beta\\gamma_b` for exact_kraus); see the module docstring.
    """

    theta = _term_angles(spec, beta, angle_mapping)[: spec.num_bond_terms]
    return np.asarray(spec.compiled_bond_signs, dtype=float) * np.sin(2 * theta)


def cycle_flux_expectations(
    spec: TFIMSpec,
    beta: float,
    angle_mapping: str = "exact_kraus",
) -> np.ndarray:
    """:math:`E[\\prod_{b\\in C}s_b\\sigma_b]=\\prod_{b\\in C}\\sigma_b\\sin2\\theta_b` per basis cycle.

    Ordered as ``spec.lattice.cycle_basis``; for exact_kraus each factor is
    :math:`-\\tanh\\beta\\gamma_b`.
    """

    means = effective_sign_means(spec, beta, angle_mapping)
    return np.array(
        [float(np.prod(means[list(cycle)])) for cycle in spec.lattice.cycle_basis],
        dtype=float,
    )


def _walsh_hadamard(values: np.ndarray) -> np.ndarray:
    """Unnormalised transform ``out[x] = sum_A (-1)^popcount(A & x) values[A]``."""

    array = np.asarray(values, dtype=float).copy()
    size = array.size
    half = 1
    while half < size:
        array = array.reshape(-1, 2, half)
        array = np.stack((array[:, 0] + array[:, 1], array[:, 0] - array[:, 1]), axis=1)
        array = array.reshape(size)
        half *= 2
    return array


def native_class_probabilities(
    spec: TFIMSpec,
    beta: float,
    angle_mapping: str = "exact_kraus",
) -> pd.DataFrame:
    """Exact gauge-class probabilities of the one-step circuit.

    Computed from independent Bernoulli effective signs (module docstring) by a
    Walsh-Hadamard transform over the :math:`2^{r}` cycle-flux patterns.
    Columns match the class table of ``execution.decode_counts``: ``beta``,
    ``class_id``, ``cycle_fluxes``, ``flux_label``, ``probability``
    (``class_id`` bit ``k`` set means flux ``k`` is ``-1``).
    """

    lattice = spec.lattice
    rank = lattice.cycle_rank
    if rank > _MAX_CYCLE_RANK:
        raise ValueError(
            f"native_class_probabilities enumerates 2^cycle_rank flux patterns; "
            f"cycle_rank={rank} exceeds the limit {_MAX_CYCLE_RANK}."
        )
    means = effective_sign_means(spec, beta, angle_mapping)
    incidence = np.zeros((rank, lattice.num_edges), dtype=bool)
    for k, cycle in enumerate(lattice.cycle_basis):
        incidence[k, list(cycle)] = True
    combined = np.zeros((2**rank, lattice.num_edges), dtype=bool)
    for subset in range(1, 2**rank):
        lowest = (subset & -subset).bit_length() - 1
        combined[subset] = combined[subset ^ (1 << lowest)] ^ incidence[lowest]
    characteristic = np.prod(np.where(combined, means[None, :], 1.0), axis=1)
    probabilities = np.clip(_walsh_hadamard(characteristic) / 2**rank, 0.0, None)
    rows = []
    for class_id, probability in enumerate(probabilities):
        fluxes = tuple(-1 if (class_id >> k) & 1 else 1 for k in range(rank))
        rows.append(
            {
                "beta": float(beta),
                "class_id": class_id,
                "cycle_fluxes": fluxes,
                "flux_label": lattice.format_fluxes(fluxes),
                "probability": float(probability),
            }
        )
    return pd.DataFrame(rows)


def nishimori_probability(
    beta: float | np.ndarray,
    coupling: float | np.ndarray = 1.0,
) -> float | np.ndarray:
    """Nishimori-line probability :math:`(1+\\tanh\\beta|J|)/2` of the favoured sign.

    For the one-step circuit this is :math:`P(\\varepsilon_b=-1)` of a bond with
    :math:`\\gamma_b=J>0` (ferromagnetic effective coupling). Broadcasts over
    numpy arrays.
    """

    return 0.5 * (1.0 + np.tanh(np.abs(coupling) * np.asarray(beta, dtype=float)))


def nishimori_beta(p: float, coupling: float = 1.0) -> float:
    """Inverse of :func:`nishimori_probability`: :math:`\\beta=\\mathrm{artanh}(2p-1)/|J|`.

    ``p`` must lie in ``[1/2, 1]``; ``p = 1`` returns ``inf``.
    """

    p = float(p)
    if not 0.5 <= p <= 1.0:
        raise ValueError("p must lie in [0.5, 1]: it is the probability of the favoured sign.")
    if coupling == 0:
        raise ValueError("coupling must be non-zero.")
    if p == 1.0:
        return inf
    return float(np.arctanh(2.0 * p - 1.0) / abs(coupling))


# --------------------------------------------------------------------------
# Sampling


def _check_planted_bundle(bundle: CircuitBundle) -> None:
    protocol = bundle.protocol
    problems = []
    if protocol.steps != 1:
        problems.append(f"steps={protocol.steps} (only one-step circuits are planted models)")
    if protocol.input_mode not in PLANTED_INPUT_MODES:
        problems.append(
            f"input_mode={protocol.input_mode!r} (needs a maximally mixed or basis input: "
            f"{sorted(PLANTED_INPUT_MODES)})"
        )
    elif protocol.input_mode == "basis" and len(protocol.basis_bits or ()) != bundle.spec.num_system_qubits:
        problems.append(
            f"{len(protocol.basis_bits or ())} basis_bits for {bundle.spec.num_system_qubits} spins"
        )
    if protocol.angle_mapping not in ANGLE_MAPPINGS:  # pragma: no cover - ITEProtocol validates
        problems.append(f"angle_mapping={protocol.angle_mapping!r}")
    if bundle.layout.num_record_bits != bundle.spec.num_terms:
        problems.append(
            f"{bundle.layout.num_record_bits} record bits for {bundle.spec.num_terms} terms"
        )
    if problems:
        raise ValueError(
            "PlantedExecutor reproduces one-step circuits with a maximally mixed or "
            "basis-state input only; unsupported bundle: " + "; ".join(problems) + "."
        )


def sample_planted_bits(
    spec: TFIMSpec,
    beta: float,
    basis: str,
    shots: int,
    rng: np.random.Generator,
    angle_mapping: str = "exact_kraus",
    input_bits: Sequence[int] | None = None,
) -> tuple[np.ndarray, np.ndarray | None]:
    """Draw ``shots`` samples of the one-step planted model.

    Returns ``(record_bits, system_bits)`` as ``uint8`` arrays in classical-bit
    order (record bit ``j`` = term ``j``; system bit ``v`` = spin ``v``; bit 0
    means ``+1``). ``system_bits`` is ``None`` for ``basis="ancilla"``.
    ``input_bits=None`` is the maximally mixed input (uniform :math:`z'`); a
    0/1 sequence fixes the input basis state :math:`z'` (bit 1 means -1).
    """

    basis = basis.lower()
    if basis not in _BASIS_STREAM:
        raise ValueError("basis must be 'ancilla', 'z', or 'x'.")
    if shots <= 0:
        raise ValueError("shots must be positive.")
    theta = _term_angles(spec, beta, angle_mapping)
    sin2 = np.sin(2 * theta)
    n = spec.num_system_qubits
    n_bonds = spec.num_bond_terms
    u, v = _bond_arrays(spec)

    if input_bits is None:
        planted = rng.integers(0, 2, size=(shots, n), dtype=np.uint8)
    else:
        planted = np.broadcast_to(_input_bit_array(spec, input_bits), (shots, n))
    # x_b = s_b z'_u z'_v equals -1 with probability (1 - t_b) / 2.
    bond_noise = (rng.random((shots, n_bonds)) < (1.0 - sin2[:n_bonds]) / 2).astype(np.uint8)
    bond_bits = planted[:, u] ^ planted[:, v] ^ bond_noise
    field_bits = rng.integers(0, 2, size=(shots, n), dtype=np.uint8)
    record = np.concatenate((bond_bits, field_bits), axis=1)

    if basis == "ancilla":
        return record, None
    if basis == "z":
        flip_probability = np.sin(theta[n_bonds:]) ** 2
        flips = (rng.random((shots, n)) < flip_probability).astype(np.uint8)
        return record, planted ^ flips
    # X basis: x_v = s_v * (-1 with probability (1 - t_v) / 2), independent of the bonds.
    x_noise = (rng.random((shots, n)) < (1.0 - sin2[n_bonds:]) / 2).astype(np.uint8)
    return record, field_bits ^ x_noise


def _msb_first_chars(bits: np.ndarray) -> np.ndarray:
    return (bits[:, ::-1] + ord("0")).astype(np.uint8)


def _counts_from_char_matrix(chars: np.ndarray) -> dict[str, int]:
    width = chars.shape[1]
    keys = np.ascontiguousarray(chars).view(f"S{width}").ravel()
    unique, counts = np.unique(keys, return_counts=True)
    return {key.decode("ascii"): int(count) for key, count in zip(unique, counts)}


def format_counts_like_circuit(
    measured_circuit: QuantumCircuit,
    record_bits: np.ndarray,
    system_bits: np.ndarray | None,
) -> tuple[dict[str, int], dict[str, dict[str, int]]]:
    """Format per-shot bits exactly as Qiskit/Aer would for ``measured_circuit``.

    Supported registers: ``"measurement"`` (record bits then system bits),
    ``"record"`` and ``"system"``. Keys join the registers in reverse creation
    order, space-separated, each most-significant bit first.
    Returns ``(counts, register_counts)``.
    """

    blocks: list[tuple[str, np.ndarray]] = []
    for register in measured_circuit.cregs:
        if register.name == "measurement":
            bits = record_bits if system_bits is None else np.hstack((record_bits, system_bits))
        elif register.name == "record":
            bits = record_bits
        elif register.name == "system":
            if system_bits is None:
                raise ValueError("The circuit has a 'system' register but no system bits.")
            bits = system_bits
        else:
            raise ValueError(f"Unsupported classical register {register.name!r}.")
        if bits.shape[1] != register.size:
            raise ValueError(
                f"Register {register.name!r} has {register.size} bits; sampled {bits.shape[1]}."
            )
        blocks.append((register.name, _msb_first_chars(bits)))
    if not blocks:
        raise ValueError("The measured circuit has no classical registers.")
    shots = blocks[0][1].shape[0]
    space = np.full((shots, 1), ord(" "), dtype=np.uint8)
    pieces: list[np.ndarray] = []
    for index, (_, chars) in enumerate(reversed(blocks)):
        if index:
            pieces.append(space)
        pieces.append(chars)
    counts = _counts_from_char_matrix(np.hstack(pieces))
    register_counts = {name: _counts_from_char_matrix(chars) for name, chars in blocks}
    return counts, register_counts


class _PlantedJob:
    """Completed in-memory job returned by :class:`PlantedExecutor`."""

    def __init__(self, execution: CircuitExecution, identifier: str) -> None:
        self.execution = execution
        self._identifier = identifier

    def job_id(self) -> str:
        return self._identifier

    def status(self) -> str:
        return "DONE"

    def result(self) -> CircuitExecution:
        return self.execution


class PlantedExecutor(BackendExecutor):
    """Sample the exact planted model instead of simulating the circuit.

    Accepts one-step bundles whose input is maximally mixed (generic
    ``"purification"``, heavy-hex ``"measure_plus"``) or a basis state
    (``"zero"``, ``"basis"`` with ``protocol.basis_bits``), for the
    ``exact_kraus`` or ``linear`` angle mapping, any architecture. Counts use exactly the key format Aer produces
    for ``add_final_measurements(bundle, basis)``: one ``"measurement"``
    register for static circuits; ``"system record"`` keys (z/x) and plain
    record keys (ancilla) when the record is measured in-circuit.

    Sampling is vectorised numpy, no circuit simulation. Each basis uses an
    independent stream derived from ``(seed, basis)``, so repeated calls are
    reproducible and z/x runs are statistically independent.
    """

    provider = "planted"

    def is_local_run(self, plans=None) -> bool:
        return True

    def __init__(self, *, shots: int = 4096, seed: int | None = 2026) -> None:
        if shots <= 0:
            raise ValueError("shots must be positive.")
        self.shots = int(shots)
        self.seed = seed

    def _rng(self, basis: str) -> np.random.Generator:
        if self.seed is None:
            return np.random.default_rng()
        return np.random.default_rng(
            np.random.SeedSequence(int(self.seed), spawn_key=(_BASIS_STREAM[basis],))
        )

    def submit(self, bundle: CircuitBundle, basis: str = "ancilla") -> ExecutionJob:
        basis = basis.lower()
        if basis not in _BASIS_STREAM:
            raise ValueError("basis must be 'ancilla', 'z', or 'x'.")
        _check_planted_bundle(bundle)
        measured = add_final_measurements(bundle, basis=basis)
        record_bits, system_bits = sample_planted_bits(
            bundle.spec,
            bundle.protocol.beta,
            basis,
            self.shots,
            self._rng(basis),
            angle_mapping=bundle.protocol.angle_mapping,
            input_bits=planted_input_bits(bundle),
        )
        counts, register_counts = format_counts_like_circuit(measured, record_bits, system_bits)
        identifier = f"planted-{basis}-seed{self.seed}"
        execution = CircuitExecution(
            bundle=bundle,
            basis=basis,
            shots=self.shots,
            seed=self.seed,
            measured_circuit=measured,
            transpiled_circuit=None,
            counts=counts,
            backend_name=PLANTED_BACKEND_NAME,
            provider=self.provider,
            job_id=identifier,
            register_counts=register_counts,
            metadata={
                "simulator": "planted one-step classical model (no circuit simulation)",
                "beta": float(bundle.protocol.beta),
                "angle_mapping": bundle.protocol.angle_mapping,
                "input_mode": bundle.protocol.input_mode,
                "bundle_kind": bundle.kind,
            },
        )
        return ExecutionJob(
            provider=self.provider,
            backend=PLANTED_BACKEND_NAME,
            raw_job=_PlantedJob(execution, identifier),
            loader=lambda job: job.result(),
            job_id=identifier,
        )


# --------------------------------------------------------------------------
# Comparing measured counts with the planted predictions


def _decoded_signs(
    bundle: CircuitBundle,
    counts: Mapping[str, int],
    with_system: bool,
) -> tuple[np.ndarray, np.ndarray | None, np.ndarray]:
    n_record = bundle.layout.num_record_bits
    n_system = bundle.spec.num_system_qubits
    total = n_record + (n_system if with_system else 0)
    keys = [key for key, value in counts.items() if int(value) > 0]
    if not keys:
        raise ValueError("counts must contain at least one positive count.")
    bits = np.array([displayed_bits_little_endian(key, total) for key in keys], dtype=np.int8)
    weights = np.array([int(counts[key]) for key in keys], dtype=float)
    signs = 1 - 2 * bits
    record = signs[:, :n_record]
    system = signs[:, n_record:] if with_system else None
    return record, system, weights


def _weighted_mean_and_stderr(values: np.ndarray, weights: np.ndarray) -> tuple[float, float]:
    total = weights.sum()
    mean = float(np.sum(weights * values) / total)
    variance = float(np.sum(weights * (values - mean) ** 2) / max(total - 1, 1))
    return mean, sqrt(max(variance, 0.0) / total)


def term_correlators_from_counts(
    bundle: CircuitBundle,
    z_counts: Mapping[str, int],
    x_counts: Mapping[str, int],
) -> pd.DataFrame:
    """Measured record x readout correlators matching :func:`per_term_predictions`.

    Bond ``b``: :math:`\\langle s_bz_uz_v\\rangle` from the z-basis counts; field
    ``v``: :math:`\\langle s_vx_v\\rangle` from the x-basis counts (measured signs
    :math:`s_j`, not effective signs). Columns: ``term``, ``kind``, ``sites``,
    ``basis``, ``shots``, ``measured``, ``stderr``.
    """

    z_record, z_system, z_weights = _decoded_signs(bundle, z_counts, True)
    x_record, x_system, x_weights = _decoded_signs(bundle, x_counts, True)
    rows = []
    for term in bundle.spec.terms:
        j = term.index
        if term.kind == "ZZ":
            u, v = term.sites
            values = z_record[:, j] * z_system[:, u] * z_system[:, v]
            weights, basis = z_weights, "z"
        else:
            (v,) = term.sites
            values = x_record[:, j] * x_system[:, v]
            weights, basis = x_weights, "x"
        mean, stderr = _weighted_mean_and_stderr(values.astype(float), weights)
        rows.append(
            {
                "term": j,
                "kind": term.kind,
                "sites": term.sites,
                "basis": basis,
                "shots": int(weights.sum()),
                "measured": mean,
                "stderr": stderr,
            }
        )
    return pd.DataFrame(rows)


def cycle_fluxes_from_counts(
    bundle: CircuitBundle,
    counts: Mapping[str, int],
    basis: str = "ancilla",
) -> pd.DataFrame:
    """Measured basis-cycle fluxes of the effective signs (any basis' counts).

    Columns: ``cycle``, ``label``, ``shots``, ``measured``, ``stderr``.
    """

    record, _, weights = _decoded_signs(bundle, counts, basis.lower() in {"z", "x"})
    spec = bundle.spec
    effective = record[:, : spec.num_bond_terms] * np.asarray(spec.compiled_bond_signs)[None, :]
    rows = []
    for k, (label, cycle) in enumerate(zip(spec.lattice.cycle_labels, spec.lattice.cycle_basis)):
        values = np.prod(effective[:, list(cycle)], axis=1).astype(float)
        mean, stderr = _weighted_mean_and_stderr(values, weights)
        rows.append(
            {
                "cycle": k,
                "label": label,
                "shots": int(weights.sum()),
                "measured": mean,
                "stderr": stderr,
            }
        )
    return pd.DataFrame(rows)


def direct_energy_from_counts(
    bundle: CircuitBundle,
    z_counts: Mapping[str, int],
    x_counts: Mapping[str, int],
) -> tuple[float, float]:
    """Direct energy :math:`E_Z+E_X` and its standard error from paired runs.

    Same estimator as ``direct_unconditioned_energy`` of
    ``measurements.conditioned_energy_from_counts``.
    """

    spec = bundle.spec
    n_bonds = spec.num_bond_terms
    u, v = _bond_arrays(spec)
    gamma = np.asarray(spec.gamma)
    eta = np.asarray(spec.eta)
    compiled = np.asarray(spec.compiled_bond_signs)
    z_record, z_system, z_weights = _decoded_signs(bundle, z_counts, True)
    x_record, x_system, x_weights = _decoded_signs(bundle, x_counts, True)
    z_values = np.sum(
        gamma * compiled * z_record[:, :n_bonds] * z_system[:, u] * z_system[:, v], axis=1
    )
    x_values = np.sum(eta * x_record[:, n_bonds:] * x_system, axis=1)
    z_mean, z_err = _weighted_mean_and_stderr(z_values.astype(float), z_weights)
    x_mean, x_err = _weighted_mean_and_stderr(x_values.astype(float), x_weights)
    return z_mean + x_mean, sqrt(z_err**2 + x_err**2)


def planted_comparison(
    bundle: CircuitBundle,
    z_counts: Mapping[str, int],
    x_counts: Mapping[str, int],
    ancilla_counts: Mapping[str, int] | None = None,
) -> pd.DataFrame:
    """Compare measured counts of a one-step bundle with the exact planted values.

    Rows: every per-term correlator, every basis-cycle flux (from
    ``ancilla_counts`` when given, otherwise from the z-basis counts) and the
    direct energy. Columns: ``quantity``, ``expected``, ``measured``,
    ``stderr``, ``z_score`` = (measured - expected) / stderr. Every row is
    gauge invariant, so the expectations hold for every input in
    :data:`PLANTED_INPUT_MODES` (raw record means, which are not, are left out).
    """

    _check_planted_bundle(bundle)
    beta = bundle.protocol.beta
    mapping = bundle.protocol.angle_mapping
    predictions = per_term_predictions(bundle.spec, beta, mapping)
    measured = term_correlators_from_counts(bundle, z_counts, x_counts)
    rows = []
    for prediction, observation in zip(
        predictions.itertuples(index=False), measured.itertuples(index=False)
    ):
        rows.append(
            {
                "quantity": f"term {prediction.term} {prediction.kind}{prediction.sites} "
                f"<{prediction.correlator}>",
                "expected": prediction.expected,
                "measured": observation.measured,
                "stderr": observation.stderr,
            }
        )
    if ancilla_counts is not None:
        fluxes = cycle_fluxes_from_counts(bundle, ancilla_counts, "ancilla")
    else:
        fluxes = cycle_fluxes_from_counts(bundle, z_counts, "z")
    for expected, observation in zip(
        cycle_flux_expectations(bundle.spec, beta, mapping), fluxes.itertuples(index=False)
    ):
        rows.append(
            {
                "quantity": f"flux {observation.label}",
                "expected": float(expected),
                "measured": observation.measured,
                "stderr": observation.stderr,
            }
        )
    energy, energy_err = direct_energy_from_counts(bundle, z_counts, x_counts)
    rows.append(
        {
            "quantity": "direct energy",
            "expected": native_energy(bundle.spec, beta, mapping),
            "measured": energy,
            "stderr": energy_err,
        }
    )
    table = pd.DataFrame(rows)
    with np.errstate(divide="ignore", invalid="ignore"):
        table["z_score"] = (table["measured"] - table["expected"]) / table["stderr"]
    return table


__all__ = [
    "PLANTED_INPUT_MODES",
    "PlantedExecutor",
    "cycle_flux_expectations",
    "cycle_fluxes_from_counts",
    "direct_energy_from_counts",
    "effective_sign_means",
    "format_counts_like_circuit",
    "native_class_probabilities",
    "native_energy",
    "nishimori_beta",
    "nishimori_probability",
    "per_term_predictions",
    "planted_comparison",
    "planted_input_bits",
    "sample_planted_bits",
    "term_correlators_from_counts",
]
