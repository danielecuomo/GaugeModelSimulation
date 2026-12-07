r"""Readout-error mitigation for the one-step estimators.

Model
-----
Every measured classical bit has an independent assignment error, set by the
physical qubit it was read from: :math:`e^{0}_q=P(1\,|\,0)` (IBM property
``prob_meas1_prep0``) and :math:`e^{1}_q=P(0\,|\,1)` (``prob_meas0_prep1``).
In signs :math:`y=1-2\,\mathrm{bit}`,

.. math::

   \mathbb E[\tilde y\,|\,y]=\alpha_q+\lambda_q y,\qquad
   \lambda_q=1-e^{0}_q-e^{1}_q,\qquad \alpha_q=e^{1}_q-e^{0}_q .

The mitigated sign :math:`\hat y=(\tilde y-\alpha_q)/\lambda_q` satisfies
:math:`\mathbb E[\hat y\,|\,y]=y`. For distinct bits the errors are
independent given the true outcomes, so every product of distinct bits is
estimated without bias: :math:`\mathbb E[\prod_{i\in S}\hat y_i]=\mathbb
E[\prod_{i\in S}y_i]`. All one-step estimators are such products, or sums of
them: the per-term correlators :math:`s_bz_uz_v` and :math:`s_vx_v`, the
cycle fluxes, the direct energy, and the class probabilities through their
flux moments (a product of fluxes reduces to one product over the symmetric
difference of the cycles, because :math:`s_b^2=1`). Each shot gives one
mitigated value, so the standard errors are the usual sample standard errors.
The price is variance: a product of :math:`k` bits is inflated by about
:math:`\prod_i\lambda_i^{-1}`.

Limits: errors that depend on the state of other qubits (crosstalk), on
earlier measurements, or that change the state instead of the report are not
in this model. Mid-circuit and terminal readout of one qubit share its
parameters.
"""

from __future__ import annotations

import warnings
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from math import sqrt
from types import MappingProxyType
from typing import Any

import numpy as np
import pandas as pd
from qiskit import QuantumCircuit

from .circuits import CircuitBundle, add_final_measurements
from .measurements import displayed_bits_little_endian

#: Readout-error sources accepted by :meth:`ReadoutErrors.from_calibration_snapshot`.
SNAPSHOT_FIELDS = ("prob_meas1_prep0", "prob_meas0_prep1", "readout_error")
_SIMULATED_MARKERS = ("fake", "aer", "simulator")


def _probability(value: Any, label: str) -> float:
    try:
        number = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{label} must be a number; received {value!r}.") from exc
    if not 0.0 <= number < 0.5:
        raise ValueError(f"{label} must lie in [0, 0.5); received {number!r}.")
    return number


@dataclass(frozen=True)
class ReadoutErrors:
    """Assignment errors :math:`P(1|0)` and :math:`P(0|1)` per physical qubit.

    ``p1_given_0[q]`` is the probability of reading 1 after preparing 0 on
    qubit ``q``; ``p0_given_1[q]`` of reading 0 after preparing 1. Both
    mappings must have the same qubits and values in ``[0, 0.5)``.
    ``source`` records where the numbers came from.
    """

    p1_given_0: Mapping[int, float]
    p0_given_1: Mapping[int, float]
    source: str = "unspecified"
    _scale: Mapping[int, float] = field(init=False, repr=False, compare=False)
    _offset: Mapping[int, float] = field(init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        zero = {int(q): _probability(v, f"P(1|0) of qubit {q}") for q, v in self.p1_given_0.items()}
        one = {int(q): _probability(v, f"P(0|1) of qubit {q}") for q, v in self.p0_given_1.items()}
        if set(zero) != set(one):
            raise ValueError(
                "p1_given_0 and p0_given_1 must cover the same qubits; "
                f"only in one of them: {sorted(set(zero) ^ set(one))}."
            )
        if not zero:
            raise ValueError("ReadoutErrors needs at least one qubit.")
        object.__setattr__(self, "p1_given_0", MappingProxyType(dict(sorted(zero.items()))))
        object.__setattr__(self, "p0_given_1", MappingProxyType(dict(sorted(one.items()))))
        object.__setattr__(self, "source", str(self.source))
        object.__setattr__(
            self, "_scale", MappingProxyType({q: 1.0 - zero[q] - one[q] for q in zero})
        )
        object.__setattr__(self, "_offset", MappingProxyType({q: one[q] - zero[q] for q in zero}))

    # Immutable value object: copies are the object itself, pickles go through the plain dicts
    # (MappingProxyType can be neither deep-copied nor pickled).
    def __copy__(self) -> ReadoutErrors:
        return self

    def __deepcopy__(self, memo: dict[int, Any]) -> ReadoutErrors:
        return self

    def __reduce__(self):
        return (
            ReadoutErrors,
            (dict(self.p1_given_0), dict(self.p0_given_1), self.source),
        )

    # ------------------------------------------------------------ accessors
    @property
    def qubits(self) -> tuple[int, ...]:
        return tuple(self.p1_given_0)

    def scale(self, qubit: int) -> float:
        """:math:`\\lambda_q=1-P(1|0)-P(0|1)`."""

        return self._scale[self._known(qubit)]

    def offset(self, qubit: int) -> float:
        """:math:`\\alpha_q=P(0|1)-P(1|0)`."""

        return self._offset[self._known(qubit)]

    def _known(self, qubit: int) -> int:
        qubit = int(qubit)
        if qubit not in self._scale:
            raise KeyError(
                f"No readout errors for physical qubit {qubit}; known qubits: {list(self.qubits)}."
            )
        return qubit

    def symmetrized(self) -> ReadoutErrors:
        """Same mean error :math:`(P(1|0)+P(0|1))/2` both ways (what Aer's device models use)."""

        mean = {q: (self.p1_given_0[q] + self.p0_given_1[q]) / 2 for q in self.qubits}
        return ReadoutErrors(mean, mean, source=f"{self.source} (symmetrized)")

    def restricted(self, qubits: Iterable[int]) -> ReadoutErrors:
        chosen = sorted({self._known(q) for q in qubits})
        return ReadoutErrors(
            {q: self.p1_given_0[q] for q in chosen},
            {q: self.p0_given_1[q] for q in chosen},
            source=self.source,
        )

    # -------------------------------------------------------- serialisation
    def to_dict(self) -> dict[str, Any]:
        return {
            "source": self.source,
            "qubits": [
                {"qubit": q, "p1_given_0": self.p1_given_0[q], "p0_given_1": self.p0_given_1[q]}
                for q in self.qubits
            ],
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> ReadoutErrors:
        rows = data.get("qubits")
        if not isinstance(rows, Sequence) or not rows:
            raise ValueError("ReadoutErrors data needs a non-empty 'qubits' list.")
        return cls(
            {int(row["qubit"]): row["p1_given_0"] for row in rows},
            {int(row["qubit"]): row["p0_given_1"] for row in rows},
            source=str(data.get("source", "unspecified")),
        )

    # --------------------------------------------------------- constructors
    @classmethod
    def symmetric(cls, errors: Mapping[int, float], source: str = "symmetric") -> ReadoutErrors:
        values = {int(q): float(v) for q, v in errors.items()}
        return cls(values, values, source=source)

    @classmethod
    def from_backend(
        cls,
        backend: Any,
        qubits: Iterable[int] | None = None,
        *,
        asymmetric: bool = True,
    ) -> ReadoutErrors:
        """Read the errors a backend publishes (works offline for fake backends).

        With ``asymmetric`` the IBM properties ``prob_meas1_prep0`` and
        ``prob_meas0_prep1`` are used where published; otherwise, and as a
        fallback, the symmetric ``measure`` error of the backend ``Target``.
        """

        target = getattr(backend, "target", None)
        if qubits is None:
            count = int(getattr(backend, "num_qubits", 0) or 0)
            qubits = range(count)
        properties = None
        method = getattr(backend, "properties", None)
        if asymmetric and callable(method):
            try:
                properties = method()
            except Exception:  # noqa: BLE001 - provider dependent
                properties = None
        zero: dict[int, float] = {}
        one: dict[int, float] = {}
        missing = []
        kinds = set()
        for qubit in qubits:
            qubit = int(qubit)
            pair = _property_pair(properties, qubit) if properties is not None else None
            if pair is not None:
                zero[qubit], one[qubit] = pair
                kinds.add("prob_meas")
                continue
            error = _target_measure_error(target, qubit)
            if error is None:
                missing.append(qubit)
                continue
            zero[qubit] = one[qubit] = error
            kinds.add("target measure error")
        if missing:
            raise ValueError(
                f"Backend {getattr(backend, 'name', backend)!r} publishes no readout error "
                f"for qubits {missing}."
            )
        name = getattr(backend, "name", "backend")
        name = name() if callable(name) else name
        return cls(zero, one, source=f"{name}: {', '.join(sorted(kinds))}")

    @classmethod
    def from_calibration_snapshot(
        cls,
        snapshot: Mapping[str, Any],
        *,
        asymmetric: bool | None = None,
    ) -> ReadoutErrors:
        """Errors stored by ``executors.ibm.calibration_snapshot`` in a run manifest.

        ``asymmetric=None`` uses ``prob_meas1_prep0``/``prob_meas0_prep1``
        when every qubit has them and the snapshot's backend is a device or
        an emulator that applied exactly those values (``readout_model =
        "emulated"``, ``backends.emulator.DeviceLikeEmulator``); for fake or
        Aer backends it uses the symmetric ``readout_error``, because their
        local noisy simulation makes readout symmetric.
        """

        rows = snapshot.get("qubits") if isinstance(snapshot, Mapping) else None
        if not rows:
            raise ValueError("The calibration snapshot has no per-qubit rows.")
        backend = str(snapshot.get("backend", ""))
        has_pairs = all(
            row.get("prob_meas1_prep0") is not None and row.get("prob_meas0_prep1") is not None
            for row in rows
        )
        emulated = snapshot.get("readout_model") == "emulated"
        if asymmetric is None:
            asymmetric = has_pairs and (emulated or not is_simulated_backend_name(backend))
        elif asymmetric and not has_pairs:
            raise ValueError(
                "asymmetric=True needs prob_meas1_prep0 and prob_meas0_prep1 for every qubit."
            )
        zero: dict[int, float] = {}
        one: dict[int, float] = {}
        for row in rows:
            qubit = int(row["qubit"])
            if asymmetric:
                zero[qubit] = row["prob_meas1_prep0"]
                one[qubit] = row["prob_meas0_prep1"]
            else:
                error = row.get("readout_error")
                if error is None:
                    raise ValueError(f"Snapshot row of qubit {qubit} has no readout_error.")
                zero[qubit] = one[qubit] = error
        kind = ("emulated " if emulated else "") + ("prob_meas" if asymmetric else "readout_error")
        stamp = snapshot.get("properties_timestamp")
        suffix = f", properties {stamp}" if stamp else ""
        return cls(zero, one, source=f"calibration snapshot of {backend or 'backend'}: {kind}{suffix}")

    @classmethod
    def from_noise_model(cls, noise_model: Any, qubits: Iterable[int] | None = None) -> ReadoutErrors:
        """The readout errors of an Aer ``NoiseModel`` (one-qubit ``roerror`` entries)."""

        zero: dict[int, float] = {}
        one: dict[int, float] = {}
        default = None
        for error in noise_model.to_dict().get("errors", []):
            if error.get("type") != "roerror":
                continue
            matrix = np.asarray(error["probabilities"], dtype=float)
            if matrix.shape != (2, 2):
                raise ValueError("Only one-qubit readout errors are supported.")
            pair = (float(matrix[0, 1]), float(matrix[1, 0]))
            targets = error.get("gate_qubits")
            if not targets:
                default = pair
                continue
            for qubit_tuple in targets:
                if len(qubit_tuple) != 1:
                    raise ValueError("Only one-qubit readout errors are supported.")
                zero[int(qubit_tuple[0])], one[int(qubit_tuple[0])] = pair
        if qubits is not None:
            chosen = [int(q) for q in qubits]
            for qubit in chosen:
                if qubit not in zero:
                    if default is None:
                        raise ValueError(f"The noise model has no readout error for qubit {qubit}.")
                    zero[qubit], one[qubit] = default
            zero = {q: zero[q] for q in chosen}
            one = {q: one[q] for q in chosen}
        if not zero:
            raise ValueError("The noise model has no one-qubit readout errors.")
        return cls(zero, one, source="Aer noise model")


def _property_pair(properties: Any, qubit: int) -> tuple[float, float] | None:
    getter = getattr(properties, "qubit_property", None)
    if not callable(getter):
        return None
    try:
        p10 = getter(qubit, "prob_meas1_prep0")
        p01 = getter(qubit, "prob_meas0_prep1")
    except Exception:  # noqa: BLE001 - BackendPropertyError and friends
        return None
    try:
        return float(p10[0]), float(p01[0])
    except (TypeError, IndexError, ValueError):
        return None


def _target_measure_error(target: Any, qubit: int) -> float | None:
    if target is None or "measure" not in getattr(target, "operation_names", ()):
        return None
    instruction = target["measure"].get((qubit,))
    error = getattr(instruction, "error", None)
    return None if error is None else float(error)


def is_simulated_backend_name(name: str) -> bool:
    """True for fake backends and Aer simulators (symmetric readout in their noise models)."""

    lowered = str(name).lower()
    return any(marker in lowered for marker in _SIMULATED_MARKERS)


#: Preparations of a readout calibration, in the order of its circuits (all |0>, all |1>).
CALIBRATION_PREPARATIONS = ("0", "1")


def _binomial_variance(failures: int, shots: int) -> float:
    r"""Variance of :math:`\hat e=k/n` for :math:`k\sim\mathrm{Bin}(n,e)`.

    Uses :math:`\tilde e=(k+\tfrac12)/(n+1)` in :math:`\tilde e(1-\tilde e)/n`:
    the plug-in :math:`\hat e(1-\hat e)/n` would vanish for a qubit that read
    no error in the calibration shots.
    """

    estimate = (failures + 0.5) / (shots + 1.0)
    return estimate * (1.0 - estimate) / shots


@dataclass(frozen=True)
class ReadoutCalibration:
    r"""Readout errors measured by calibration circuits, with their binomial uncertainty.

    ``counts[q] = (n0, k0, n1, k1)``: of ``n0`` shots that prepared qubit
    ``q`` in :math:`|0\rangle`, ``k0`` read 1; of ``n1`` shots that prepared
    :math:`|1\rangle`, ``k1`` read 0. :attr:`errors` holds the unbiased
    estimates :math:`\hat e^0_q=k_0/n_0` and :math:`\hat e^1_q=k_1/n_1`;
    :attr:`variances` their binomial variances (see :func:`_binomial_variance`).
    :class:`ReadoutMitigator` propagates these into the standard errors of the
    mitigated estimates. The circuits measure preparation and readout
    together, so errors of the :math:`|1\rangle` preparation (one X gate) and
    residual excitation of :math:`|0\rangle` count as readout errors, as in
    the published ``prob_meas*`` properties.
    """

    counts: Mapping[int, tuple[int, int, int, int]]
    source: str = "readout calibration"
    _errors: ReadoutErrors = field(init=False, repr=False, compare=False)
    _variances: Mapping[int, tuple[float, float]] = field(init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        rows: dict[int, tuple[int, int, int, int]] = {}
        for qubit, row in self.counts.items():
            try:
                values = tuple(int(value) for value in row)
            except (TypeError, ValueError) as exc:
                raise ValueError(f"Calibration counts of qubit {qubit} must be integers.") from exc
            if len(values) != 4 or any(
                float(value) != float(given) for value, given in zip(values, row)
            ):
                raise ValueError(
                    f"Calibration counts of qubit {qubit} must be four integers "
                    f"(n0, k0, n1, k1); received {tuple(row)!r}."
                )
            n0, k0, n1, k1 = values
            if n0 <= 0 or n1 <= 0 or not 0 <= k0 <= n0 or not 0 <= k1 <= n1:
                raise ValueError(
                    f"Calibration counts of qubit {qubit} need n0, n1 > 0, 0 <= k0 <= n0 and "
                    f"0 <= k1 <= n1; received {values!r}."
                )
            rows[int(qubit)] = values
        if not rows:
            raise ValueError("ReadoutCalibration needs at least one qubit.")
        rows = dict(sorted(rows.items()))
        source = str(self.source)
        try:
            errors = ReadoutErrors(
                {q: k0 / n0 for q, (n0, k0, _, _) in rows.items()},
                {q: k1 / n1 for q, (_, _, n1, k1) in rows.items()},
                source=source,
            )
        except ValueError as exc:
            raise ValueError(
                f"{source}: a qubit misread its prepared state in at least half of the "
                f"shots, so its readout cannot be mitigated ({exc})"
            ) from exc
        object.__setattr__(self, "counts", MappingProxyType(rows))
        object.__setattr__(self, "source", source)
        object.__setattr__(self, "_errors", errors)
        object.__setattr__(
            self,
            "_variances",
            MappingProxyType(
                {
                    q: (_binomial_variance(k0, n0), _binomial_variance(k1, n1))
                    for q, (n0, k0, n1, k1) in rows.items()
                }
            ),
        )

    def __copy__(self) -> ReadoutCalibration:
        return self

    def __deepcopy__(self, memo: dict[int, Any]) -> ReadoutCalibration:
        return self

    def __reduce__(self):
        return (ReadoutCalibration, (dict(self.counts), self.source))

    @property
    def qubits(self) -> tuple[int, ...]:
        return tuple(self.counts)

    @property
    def errors(self) -> ReadoutErrors:
        """Point estimates :math:`\\hat e^0_q`, :math:`\\hat e^1_q` as :class:`ReadoutErrors`."""

        return self._errors

    @property
    def variances(self) -> Mapping[int, tuple[float, float]]:
        """``{qubit: (Var ê0, Var ê1)}``."""

        return self._variances

    @classmethod
    def from_counts(
        cls,
        zero_counts: Mapping[str, int],
        one_counts: Mapping[str, int],
        qubits: Sequence[int],
        *,
        source: str = "readout calibration",
    ) -> ReadoutCalibration:
        """Tally the counts of the all-|0> and all-|1> circuits.

        Classical bit ``k`` of both circuits (Qiskit keys, most significant
        bit first) is the readout of device qubit ``qubits[k]``.
        """

        qubits = tuple(int(q) for q in qubits)
        if not qubits:
            raise ValueError("qubits must name at least one device qubit.")
        if len(set(qubits)) != len(qubits):
            raise ValueError(f"qubits must be distinct; received {list(qubits)}.")

        def tally(counts: Mapping[str, int], prepared: int, label: str) -> tuple[int, np.ndarray]:
            keys = [key for key, value in counts.items() if float(value) > 0]
            if not keys:
                raise ValueError(f"The all-|{label}> calibration circuit has no counts.")
            weights = np.array([float(counts[key]) for key in keys])
            if np.any(weights != np.round(weights)):
                raise ValueError("Calibration counts must be integers (shot counts).")
            bits = _little_endian_bit_matrix(keys, len(qubits)).astype(np.int64)
            total = int(weights.sum())
            ones = np.rint(weights @ bits).astype(np.int64)
            return total, (ones if prepared == 0 else total - ones)

        n0, wrong0 = tally(zero_counts, 0, "0")
        n1, wrong1 = tally(one_counts, 1, "1")
        return cls(
            {q: (n0, int(wrong0[k]), n1, int(wrong1[k])) for k, q in enumerate(qubits)},
            source=source,
        )

    def table(self) -> pd.DataFrame:
        """One row per qubit: counts, estimates and their standard errors."""

        return pd.DataFrame(self.to_dict()["qubits"])

    def to_dict(self) -> dict[str, Any]:
        rows = []
        for q, (n0, k0, n1, k1) in self.counts.items():
            var0, var1 = self._variances[q]
            rows.append(
                {
                    "qubit": q,
                    "shots_prepared_0": n0,
                    "read_1_prepared_0": k0,
                    "shots_prepared_1": n1,
                    "read_0_prepared_1": k1,
                    "p1_given_0": self._errors.p1_given_0[q],
                    "p1_given_0_stderr": sqrt(var0),
                    "p0_given_1": self._errors.p0_given_1[q],
                    "p0_given_1_stderr": sqrt(var1),
                }
            )
        return {"source": self.source, "qubits": rows}

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> ReadoutCalibration:
        rows = data.get("qubits")
        if not isinstance(rows, Sequence) or not rows:
            raise ValueError("ReadoutCalibration data needs a non-empty 'qubits' list.")
        return cls(
            {
                int(row["qubit"]): (
                    row["shots_prepared_0"],
                    row["read_1_prepared_0"],
                    row["shots_prepared_1"],
                    row["read_0_prepared_1"],
                )
                for row in rows
            },
            source=str(data.get("source", "readout calibration")),
        )


#: Columns of :func:`calibration_flip_correlations`.
FLIP_CORRELATION_COLUMNS = (
    "preparation",
    "qubit_a",
    "qubit_b",
    "shots",
    "flips_a",
    "flips_b",
    "joint_flips",
    "expected_joint_flips",
    "phi",
    "p_value",
    "p_value_holm",
)


def holm_adjusted(p_values: Sequence[float] | np.ndarray) -> np.ndarray:
    """Holm's step-down adjustment of ``p_values``.

    ``adjusted[i] <= alpha`` rejects test ``i`` with a family-wise error rate
    of at most ``alpha``, whatever the dependence between the tests. NaN
    entries stay NaN and are not counted as tests.
    """

    values = np.asarray(p_values, dtype=float)
    if values.ndim != 1:
        raise ValueError("p_values must be a one-dimensional sequence.")
    if np.any((values < 0) | (values > 1)):
        raise ValueError("p-values must lie in [0, 1].")
    adjusted = np.full(values.shape, np.nan)
    tested = np.flatnonzero(~np.isnan(values))
    if tested.size == 0:
        return adjusted
    order = tested[np.argsort(values[tested], kind="stable")]
    scaled = (order.size - np.arange(order.size)) * values[order]
    adjusted[order] = np.minimum(np.maximum.accumulate(scaled), 1.0)
    return adjusted


def _flip_matrix(
    counts: Mapping[str, int], prepared: str, width: int
) -> tuple[np.ndarray, np.ndarray]:
    """``(flips, weights)``: one row per count key, 1 where the read bit is not ``prepared``."""

    keys = [key for key, value in counts.items() if float(value) > 0]
    if not keys:
        raise ValueError(f"The all-|{prepared}> calibration circuit has no counts.")
    weights = np.array([float(counts[key]) for key in keys])
    if np.any(weights != np.round(weights)):
        raise ValueError("Calibration counts must be integers (shot counts).")
    bits = _little_endian_bit_matrix(keys, width).astype(np.int64)
    return (bits if prepared == "0" else 1 - bits), weights


def calibration_flip_correlations(
    zero_counts: Mapping[str, int],
    one_counts: Mapping[str, int],
    qubits: Sequence[int],
) -> pd.DataFrame:
    """Test the per-qubit readout model on the counts of the calibration circuits.

    For each preparation (all |0>, all |1>) and each pair of qubits ``(a, b)``:
    ``joint_flips``, the number of shots in which both read the wrong value,
    against ``expected_joint_flips = flips_a * flips_b / shots`` for
    independent flips. ``p_value`` is the exact probability of at least that
    many joint flips given the two margins (hypergeometric, i.e. the one-sided
    Fisher exact test), so it holds however few flips there are.
    ``p_value_holm`` is Holm-adjusted over all rows: ``p_value_holm <= alpha``
    flags a pair at family-wise error rate ``alpha``. ``phi`` is the
    correlation of the two flip indicators (NaN when one never or always flips).

    Excess joint flips mean that the per-qubit model of
    :class:`ReadoutMitigator` misses correlated readout errors (crosstalk,
    leakage, bursts) or error rates that change between shots. Errors that
    depend on a neighbour's state are not tested: both circuits prepare every
    qubit in the same state. Classical bit ``k`` reads ``qubits[k]``, as in
    :meth:`ReadoutCalibration.from_counts`.
    """

    from scipy.stats import hypergeom

    qubits = tuple(int(q) for q in qubits)
    if not qubits:
        raise ValueError("qubits must name at least one device qubit.")
    if len(set(qubits)) != len(qubits):
        raise ValueError(f"qubits must be distinct; received {list(qubits)}.")
    first, second = np.triu_indices(len(qubits), k=1)
    frames = []
    for prepared, counts in zip(CALIBRATION_PREPARATIONS, (zero_counts, one_counts)):
        flips, weights = _flip_matrix(counts, prepared, len(qubits))
        shots = int(weights.sum())
        margins = np.rint(weights @ flips).astype(np.int64)
        joint = np.rint(flips.T @ (weights[:, None] * flips)).astype(np.int64)
        flips_a, flips_b = margins[first], margins[second]
        joint_ab = joint[first, second]
        spread = np.sqrt(
            flips_a.astype(float) * (shots - flips_a) * flips_b.astype(float) * (shots - flips_b)
        )
        excess = shots * joint_ab.astype(float) - flips_a.astype(float) * flips_b
        frames.append(
            pd.DataFrame(
                {
                    "preparation": prepared,
                    "qubit_a": np.asarray(qubits)[first],
                    "qubit_b": np.asarray(qubits)[second],
                    "shots": shots,
                    "flips_a": flips_a,
                    "flips_b": flips_b,
                    "joint_flips": joint_ab,
                    "expected_joint_flips": flips_a * flips_b / shots,
                    "phi": np.divide(
                        excess, spread, out=np.full(excess.shape, np.nan), where=spread > 0
                    ),
                    "p_value": np.clip(hypergeom.sf(joint_ab - 1, shots, flips_a, flips_b), 0, 1),
                }
            )
        )
    table = pd.concat(frames, ignore_index=True)
    table["p_value_holm"] = holm_adjusted(table["p_value"].to_numpy())
    return table.loc[:, list(FLIP_CORRELATION_COLUMNS)]


def measured_qubits(
    circuit: QuantumCircuit,
    physical_layout: Sequence[int] | None = None,
) -> tuple[int, ...]:
    """Qubit read into each classical bit: the last measurement that writes it.

    Earlier writes (e.g. the scratch measurements of the ``measure_plus``
    input, overwritten by the record) do not count. ``physical_layout`` maps
    circuit qubit ``i`` to device qubit ``physical_layout[i]``; leave it out
    for transpiled circuits, whose qubits already are device qubits.
    """

    writes: dict[int, int] = {}
    for instruction in circuit.data:
        if instruction.operation.name != "measure":
            continue
        clbit = circuit.find_bit(instruction.clbits[0]).index
        writes[clbit] = circuit.find_bit(instruction.qubits[0]).index
    missing = [clbit for clbit in range(circuit.num_clbits) if clbit not in writes]
    if missing:
        raise ValueError(f"Classical bits {missing} are never measured.")
    qubits = [writes[clbit] for clbit in range(circuit.num_clbits)]
    if physical_layout is not None:
        layout = tuple(int(q) for q in physical_layout)
        if max(qubits, default=-1) >= len(layout):
            raise ValueError("physical_layout is shorter than the circuit.")
        qubits = [layout[q] for q in qubits]
    return tuple(qubits)


def _little_endian_bit_matrix(keys: Sequence[str], total_bits: int) -> np.ndarray:
    """Bits of count keys in classical-bit order (column ``i`` = clbit ``i``).

    Vectorised for plain binary keys of full width (spaces between registers
    allowed); any other key format goes through ``displayed_bits_little_endian``.
    """

    compact = [str(key).replace(" ", "") for key in keys]
    if all(len(key) == total_bits for key in compact):
        raw = np.frombuffer("".join(compact).encode("ascii"), dtype=np.uint8)
        if raw.size and set(np.unique(raw).tolist()) <= {48, 49}:
            return (raw.reshape(len(compact), total_bits)[:, ::-1] - 48).astype(np.int8)
    return np.array(
        [displayed_bits_little_endian(key, total_bits) for key in keys], dtype=np.int8
    ).reshape(len(keys), total_bits)


def _weighted_mean_and_stderr(values: np.ndarray, weights: np.ndarray) -> tuple[float, float]:
    total = float(weights.sum())
    mean = float(np.sum(weights * values) / total)
    variance = float(np.sum(weights * (values - mean) ** 2) / max(total - 1.0, 1.0))
    return mean, sqrt(max(variance, 0.0) / total)


ReadoutSource = ReadoutErrors | ReadoutCalibration
_BASES = ("ancilla", "z", "x")


def _errors_of(source: ReadoutSource) -> ReadoutErrors:
    return source.errors if isinstance(source, ReadoutCalibration) else source


class ReadoutMitigator:
    r"""Readout-mitigated estimators for the runs of one bundle.

    ``readout`` is one source of errors for every run, or a mapping
    ``{basis: source}`` (e.g. the calibration measured inside each run's own
    job). A :class:`ReadoutErrors` source is taken as exact. The binomial
    uncertainty of a :class:`ReadoutCalibration` source is propagated to first
    order (delta method) into every standard error: ``stderr`` is then the
    total and ``calibration_stderr`` the calibration part (zero for exact
    sources and for raw estimates). One calibration object shared by several
    bases counts as one set of parameters; distinct objects as independent.

    ``circuits`` optionally maps a basis to the circuit that was executed
    (e.g. a transpiled circuit from a run directory, on device qubits). By
    default the bundle's measured circuit is used, mapped through
    ``bundle.physical_layout`` (heavy-hex bundles) or taken as is (logical
    qubit ``i`` = device qubit ``i``, e.g. Aer). The methods mirror the raw
    estimators of :mod:`.planted` and return the same columns, plus
    ``calibration_stderr``.
    """

    def __init__(
        self,
        bundle: CircuitBundle,
        readout: ReadoutSource | Mapping[str, ReadoutSource],
        circuits: Mapping[str, QuantumCircuit] | None = None,
    ) -> None:
        self.bundle = bundle
        self.readout = readout
        self._default: ReadoutSource | None
        self._by_basis: dict[str, ReadoutSource] = {}
        if isinstance(readout, (ReadoutErrors, ReadoutCalibration)):
            self._default = readout
        elif isinstance(readout, Mapping):
            self._default = None
            for basis, source in readout.items():
                name = str(basis).lower()
                if name not in _BASES:
                    raise ValueError(f"Unknown basis {basis!r} in readout; use {list(_BASES)}.")
                if not isinstance(source, (ReadoutErrors, ReadoutCalibration)):
                    raise TypeError(
                        f"readout[{basis!r}] must be a ReadoutErrors or a ReadoutCalibration."
                    )
                self._by_basis[name] = source
            if not self._by_basis:
                raise ValueError("readout must name the errors of at least one basis.")
        else:
            raise TypeError(
                "readout must be a ReadoutErrors, a ReadoutCalibration or a mapping "
                "{basis: ReadoutErrors | ReadoutCalibration}."
            )
        self._circuits = dict(circuits or {})
        self._qubits: dict[str, tuple[int, ...]] = {}
        sources = ([self._default] if self._default is not None else []) + list(
            self._by_basis.values()
        )
        # Calibration parameters: e0 of (calibration, qubit) at an even index, e1 right after.
        self._parameters: dict[tuple[int, int], int] = {}
        variances: list[float] = []
        for source in sources:
            if not isinstance(source, ReadoutCalibration):
                continue
            for qubit, pair in source.variances.items():
                if (id(source), qubit) not in self._parameters:
                    self._parameters[(id(source), qubit)] = len(variances)
                    variances.extend(pair)
        self._parameter_variances = np.array(variances, dtype=float)
        small = sorted(
            {
                q
                for source in sources
                for q in _errors_of(source).qubits
                if _errors_of(source).scale(q) < 0.5
            }
        )
        if small:
            warnings.warn(
                f"Readout scale factors below 0.5 on qubits {small}: mitigation "
                "inflates the variance strongly.",
                stacklevel=2,
            )

    # ---------------------------------------------------------------- sources
    def source(self, basis: str) -> ReadoutSource:
        """The errors (or calibration) used for the ``basis`` run."""

        name = str(basis).lower()
        source = self._by_basis.get(name, self._default)
        if source is None:
            raise KeyError(
                f"No readout errors for the {name!r} run; given for {sorted(self._by_basis)}."
            )
        return source

    def errors(self, basis: str) -> ReadoutErrors:
        """Point estimates of the errors used for the ``basis`` run."""

        return _errors_of(self.source(basis))

    def bit_qubits(self, basis: str) -> tuple[int, ...]:
        """Device qubit read into each classical bit of the ``basis`` circuit."""

        basis = basis.lower()
        if basis not in self._qubits:
            if basis in self._circuits:
                qubits = measured_qubits(self._circuits[basis])
            else:
                circuit = add_final_measurements(self.bundle, basis=basis)
                qubits = measured_qubits(circuit, getattr(self.bundle, "physical_layout", None))
            missing = sorted(set(qubits) - set(self.errors(basis).qubits))
            if missing:
                raise ValueError(
                    f"No readout errors for device qubits {missing} read in the {basis!r} circuit."
                )
            self._qubits[basis] = qubits
        return self._qubits[basis]

    def signs(
        self, counts: Mapping[str, float], basis: str, *, mitigate: bool = True
    ) -> tuple[np.ndarray, np.ndarray]:
        """Per-outcome signs (mitigated by default) and weights.

        Rows follow the positive entries of ``counts`` (weights may be
        probabilities); columns are classical bits ``0..C-1`` (record bits,
        then system bits for z/x).
        """

        qubits = self.bit_qubits(basis)
        keys = [key for key, value in counts.items() if float(value) > 0]
        if not keys:
            raise ValueError("counts must contain at least one positive entry.")
        bits = _little_endian_bit_matrix(keys, len(qubits))
        weights = np.array([float(counts[key]) for key in keys], dtype=float)
        signs = (1 - 2 * bits).astype(float)
        if mitigate:
            errors = self.errors(basis)
            scale = np.array([errors.scale(q) for q in qubits])
            offset = np.array([errors.offset(q) for q in qubits])
            signs = (signs - offset[None, :]) / scale[None, :]
        return signs, weights

    # ------------------------------------------------- calibration uncertainty
    def _gradient(
        self, signs: np.ndarray, weights: np.ndarray, columns: Sequence[int], basis: str
    ) -> np.ndarray | None:
        r"""Gradient of the mean of :math:`\prod_{i\in T}\hat y_i` in the calibration parameters.

        With :math:`\partial\hat y/\partial e^0=(1+\hat y)/\lambda` and
        :math:`\partial\hat y/\partial e^1=-(1-\hat y)/\lambda`,

        .. math::

           \frac{\partial m_T}{\partial e^{0}_q}=\sum_{i\in T:\,q(i)=q}
           \frac{m_T+m_{T\setminus i}}{\lambda_q},\qquad
           \frac{\partial m_T}{\partial e^{1}_q}=\sum_{i\in T:\,q(i)=q}
           \frac{m_T-m_{T\setminus i}}{\lambda_q},

        where :math:`m_S` is the weighted mean of :math:`\prod_{i\in S}\hat y_i`
        (mitigated signs are never zero). ``None`` when the basis has no
        calibration source.
        """

        source = self.source(basis)
        if not isinstance(source, ReadoutCalibration) or len(columns) == 0:
            return None
        columns = [int(column) for column in columns]
        qubits = self.bit_qubits(basis)
        product = np.prod(signs[:, columns], axis=1)
        total = float(weights.sum())
        mean = float(np.sum(weights * product) / total)
        gradient = np.zeros(len(self._parameter_variances))
        for column in columns:
            rest = float(np.sum(weights * product / signs[:, column]) / total)
            qubit = qubits[column]
            index = self._parameters[(id(source), qubit)]
            scale = source.errors.scale(qubit)
            gradient[index] += (mean + rest) / scale
            gradient[index + 1] += (mean - rest) / scale
        return gradient

    def _calibration_stderr(self, gradient: np.ndarray | None) -> float:
        if gradient is None:
            return 0.0
        return sqrt(float(np.sum(gradient**2 * self._parameter_variances)))

    # -------------------------------------------------------------- estimators
    def term_correlators(
        self, z_counts: Mapping[str, float], x_counts: Mapping[str, float], *, mitigate: bool = True
    ) -> pd.DataFrame:
        """:math:`\\langle s_bz_uz_v\\rangle` (z run) and :math:`\\langle s_vx_v\\rangle` (x run)."""

        n_record = self.bundle.layout.num_record_bits
        z_signs, z_weights = self.signs(z_counts, "z", mitigate=mitigate)
        x_signs, x_weights = self.signs(x_counts, "x", mitigate=mitigate)
        rows = []
        for term in self.bundle.spec.terms:
            j = term.index
            if term.kind == "ZZ":
                u, v = term.sites
                columns = [j, n_record + u, n_record + v]
                signs, weights, basis = z_signs, z_weights, "z"
            else:
                (v,) = term.sites
                columns = [j, n_record + v]
                signs, weights, basis = x_signs, x_weights, "x"
            mean, stderr = _weighted_mean_and_stderr(np.prod(signs[:, columns], axis=1), weights)
            calibration = (
                self._calibration_stderr(self._gradient(signs, weights, columns, basis))
                if mitigate
                else 0.0
            )
            rows.append(
                {
                    "term": j,
                    "kind": term.kind,
                    "sites": term.sites,
                    "basis": basis,
                    "shots": float(weights.sum()),
                    "measured": mean,
                    "stderr": sqrt(stderr**2 + calibration**2),
                    "calibration_stderr": calibration,
                }
            )
        return pd.DataFrame(rows)

    def direct_energy_report(
        self, z_counts: Mapping[str, float], x_counts: Mapping[str, float], *, mitigate: bool = True
    ) -> dict[str, float]:
        """Direct energy :math:`E_Z+E_X` with its shot, calibration and total standard errors."""

        spec = self.bundle.spec
        n_record = self.bundle.layout.num_record_bits
        n_bonds = spec.num_bond_terms
        z_signs, z_weights = self.signs(z_counts, "z", mitigate=mitigate)
        x_signs, x_weights = self.signs(x_counts, "x", mitigate=mitigate)
        z_values = np.zeros(len(z_weights))
        x_values = np.zeros(len(x_weights))
        gradient = np.zeros(len(self._parameter_variances))
        compiled = spec.compiled_bond_signs
        for term in spec.terms:
            j = term.index
            if term.kind == "ZZ":
                u, v = term.sites
                coefficient = spec.gamma[j] * compiled[j]
                columns = [j, n_record + u, n_record + v]
                signs, weights, basis = z_signs, z_weights, "z"
                z_values += coefficient * np.prod(signs[:, columns], axis=1)
            else:
                (v,) = term.sites
                coefficient = spec.eta[j - n_bonds]
                columns = [j, n_record + v]
                signs, weights, basis = x_signs, x_weights, "x"
                x_values += coefficient * np.prod(signs[:, columns], axis=1)
            if mitigate:
                term_gradient = self._gradient(signs, weights, columns, basis)
                if term_gradient is not None:
                    gradient += coefficient * term_gradient
        z_mean, z_err = _weighted_mean_and_stderr(z_values, z_weights)
        x_mean, x_err = _weighted_mean_and_stderr(x_values, x_weights)
        shot = sqrt(z_err**2 + x_err**2)
        calibration = self._calibration_stderr(gradient)
        return {
            "energy": z_mean + x_mean,
            "stderr": sqrt(shot**2 + calibration**2),
            "shot_stderr": shot,
            "calibration_stderr": calibration,
        }

    def direct_energy(
        self, z_counts: Mapping[str, float], x_counts: Mapping[str, float], *, mitigate: bool = True
    ) -> tuple[float, float]:
        """Direct energy :math:`E_Z+E_X` and its (total) standard error."""

        report = self.direct_energy_report(z_counts, x_counts, mitigate=mitigate)
        return report["energy"], report["stderr"]

    def _flux_monomials(
        self, counts: Mapping[str, float], basis: str, mitigate: bool
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Per-outcome products over every subset of basis cycles.

        Returns the monomials (column ``s``: subset ``s`` of basis cycles, of
        the effective signs), the weights, the signs and, per subset, the
        bonds in the product (symmetric difference of the cycles).
        """

        spec = self.bundle.spec
        lattice = spec.lattice
        rank = lattice.cycle_rank
        if rank > 12:
            raise ValueError(f"cycle_rank={rank} is too large for the 2^rank flux moments.")
        signs, weights = self.signs(counts, basis, mitigate=mitigate)
        effective = signs[:, : spec.num_bond_terms] * np.asarray(spec.compiled_bond_signs)[None, :]
        incidence = np.zeros((rank, lattice.num_edges), dtype=bool)
        for k, cycle in enumerate(lattice.cycle_basis):
            incidence[k, list(cycle)] = True
        monomials = np.ones((len(weights), 2**rank))
        combined = np.zeros((2**rank, lattice.num_edges), dtype=bool)
        for subset in range(1, 2**rank):
            lowest = (subset & -subset).bit_length() - 1
            combined[subset] = combined[subset ^ (1 << lowest)] ^ incidence[lowest]
            monomials[:, subset] = np.prod(effective[:, combined[subset]], axis=1)
        return monomials, weights, signs, combined

    def _monomial_gradients(
        self, signs: np.ndarray, weights: np.ndarray, combined: np.ndarray, basis: str
    ) -> np.ndarray | None:
        """Gradient of every flux monomial (rows) in the calibration parameters (columns)."""

        if not isinstance(self.source(basis), ReadoutCalibration):
            return None
        compiled = np.asarray(self.bundle.spec.compiled_bond_signs)
        gradients = np.zeros((len(combined), len(self._parameter_variances)))
        for subset in range(1, len(combined)):
            bonds = np.flatnonzero(combined[subset])
            gradient = self._gradient(signs, weights, bonds, basis)
            if gradient is not None:
                gradients[subset] = np.prod(compiled[bonds]) * gradient
        return gradients

    def cycle_fluxes(
        self, counts: Mapping[str, float], basis: str = "ancilla", *, mitigate: bool = True
    ) -> pd.DataFrame:
        """Basis-cycle fluxes of the effective signs (columns as ``planted.cycle_fluxes_from_counts``)."""

        lattice = self.bundle.spec.lattice
        monomials, weights, signs, combined = self._flux_monomials(counts, basis, mitigate)
        compiled = np.asarray(self.bundle.spec.compiled_bond_signs)
        rows = []
        for k, label in enumerate(lattice.cycle_labels):
            mean, stderr = _weighted_mean_and_stderr(monomials[:, 1 << k], weights)
            calibration = 0.0
            if mitigate:
                bonds = np.flatnonzero(combined[1 << k])
                gradient = self._gradient(signs, weights, bonds, basis)
                if gradient is not None:
                    calibration = self._calibration_stderr(np.prod(compiled[bonds]) * gradient)
            rows.append(
                {
                    "cycle": k,
                    "label": label,
                    "shots": float(weights.sum()),
                    "measured": mean,
                    "stderr": sqrt(stderr**2 + calibration**2),
                    "calibration_stderr": calibration,
                }
            )
        return pd.DataFrame(rows)

    def class_probabilities(
        self, counts: Mapping[str, float], basis: str = "ancilla", *, mitigate: bool = True
    ) -> pd.DataFrame:
        """Gauge-class probabilities from mitigated flux moments (Walsh-Hadamard transform).

        Columns: ``class_id`` (bit ``k`` set: flux ``k`` is −1), ``cycle_fluxes``,
        ``flux_label``, ``probability``, ``stderr``, ``calibration_stderr``.
        Mitigated probabilities are unbiased and may be slightly negative; they
        are not clipped.
        """

        lattice = self.bundle.spec.lattice
        rank = lattice.cycle_rank
        monomials, weights, signs, combined = self._flux_monomials(counts, basis, mitigate)
        characters = np.array(
            [
                [(-1) ** bin(subset & class_id).count("1") for subset in range(2**rank)]
                for class_id in range(2**rank)
            ],
            dtype=float,
        )
        per_shot = monomials @ characters.T / 2**rank
        calibration = np.zeros(2**rank)
        gradients = self._monomial_gradients(signs, weights, combined, basis) if mitigate else None
        if gradients is not None:
            class_gradients = characters @ gradients / 2**rank
            calibration = np.sqrt(class_gradients**2 @ self._parameter_variances)
        rows = []
        for class_id in range(2**rank):
            probability, stderr = _weighted_mean_and_stderr(per_shot[:, class_id], weights)
            fluxes = tuple(-1 if (class_id >> k) & 1 else 1 for k in range(rank))
            rows.append(
                {
                    "class_id": class_id,
                    "cycle_fluxes": fluxes,
                    "flux_label": lattice.format_fluxes(fluxes),
                    "probability": probability,
                    "stderr": sqrt(stderr**2 + float(calibration[class_id]) ** 2),
                    "calibration_stderr": float(calibration[class_id]),
                }
            )
        return pd.DataFrame(rows)

    def comparison(
        self,
        z_counts: Mapping[str, float],
        x_counts: Mapping[str, float],
        ancilla_counts: Mapping[str, float] | None = None,
    ) -> pd.DataFrame:
        """Raw and mitigated estimates next to the exact planted values.

        Rows as :func:`planted.planted_comparison` (per-term correlators,
        basis-cycle fluxes, direct energy). Columns: ``quantity``,
        ``expected``, ``raw``, ``raw_stderr``, ``mitigated``, ``stderr``
        (total), ``calibration_stderr``, ``z_score`` (mitigated − expected) /
        stderr.
        """

        from . import planted

        planted._check_planted_bundle(self.bundle)
        spec = self.bundle.spec
        beta = self.bundle.protocol.beta
        mapping = self.bundle.protocol.angle_mapping
        predictions = planted.per_term_predictions(spec, beta, mapping)
        raw_terms = self.term_correlators(z_counts, x_counts, mitigate=False)
        terms = self.term_correlators(z_counts, x_counts)
        rows = []
        for prediction, raw, mitigated in zip(
            predictions.itertuples(index=False),
            raw_terms.itertuples(index=False),
            terms.itertuples(index=False),
        ):
            rows.append(
                (
                    f"term {prediction.term} {prediction.kind}{prediction.sites} "
                    f"<{prediction.correlator}>",
                    prediction.expected,
                    raw,
                    mitigated,
                )
            )
        flux_counts, flux_basis = (
            (ancilla_counts, "ancilla") if ancilla_counts is not None else (z_counts, "z")
        )
        raw_fluxes = self.cycle_fluxes(flux_counts, flux_basis, mitigate=False)
        fluxes = self.cycle_fluxes(flux_counts, flux_basis)
        for expected, raw, mitigated in zip(
            planted.cycle_flux_expectations(spec, beta, mapping),
            raw_fluxes.itertuples(index=False),
            fluxes.itertuples(index=False),
        ):
            rows.append((f"flux {mitigated.label}", float(expected), raw, mitigated))
        table = [
            {
                "quantity": label,
                "expected": float(expected),
                "raw": raw.measured,
                "raw_stderr": raw.stderr,
                "mitigated": mitigated.measured,
                "stderr": mitigated.stderr,
                "calibration_stderr": mitigated.calibration_stderr,
            }
            for label, expected, raw, mitigated in rows
        ]
        raw_energy = self.direct_energy_report(z_counts, x_counts, mitigate=False)
        energy = self.direct_energy_report(z_counts, x_counts)
        table.append(
            {
                "quantity": "direct energy",
                "expected": planted.native_energy(spec, beta, mapping),
                "raw": raw_energy["energy"],
                "raw_stderr": raw_energy["stderr"],
                "mitigated": energy["energy"],
                "stderr": energy["stderr"],
                "calibration_stderr": energy["calibration_stderr"],
            }
        )
        frame = pd.DataFrame(table)
        with np.errstate(divide="ignore", invalid="ignore"):
            frame["z_score"] = (frame["mitigated"] - frame["expected"]) / frame["stderr"]
        return frame


__all__ = [
    "CALIBRATION_PREPARATIONS",
    "FLIP_CORRELATION_COLUMNS",
    "SNAPSHOT_FIELDS",
    "ReadoutCalibration",
    "ReadoutErrors",
    "ReadoutMitigator",
    "calibration_flip_correlations",
    "holm_adjusted",
    "is_simulated_backend_name",
    "measured_qubits",
]
