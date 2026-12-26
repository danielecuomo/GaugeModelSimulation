"""Per-qubit readout error models and same-job calibration data."""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from math import isfinite, sqrt
from types import MappingProxyType
from typing import Any

import numpy as np
import pandas as pd

from ..measurements import displayed_bits_little_endian

#: Readout-error sources accepted by :meth:`ReadoutErrors.from_calibration_snapshot`.
SNAPSHOT_FIELDS = ("prob_meas1_prep0", "prob_meas0_prep1", "readout_error")
_SIMULATED_MARKERS = ("fake", "aer", "simulator")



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
        A device can have qubits without a usable value (none, or 0.5 or more):
        without ``qubits`` they are left out, and in ``qubits`` they are an error.
        """

        target = getattr(backend, "target", None)
        every_qubit = qubits is None
        if every_qubit:
            qubits = range(int(getattr(backend, "num_qubits", 0) or 0))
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
            kind = "prob_meas"
            pair = _property_pair(properties, qubit) if properties is not None else None
            if pair is None:
                kind = "target measure error"
                error = _target_measure_error(target, qubit)
                pair = None if error is None else (error, error)
            if pair is None or (every_qubit and not all(0.0 <= error < 0.5 for error in pair)):
                missing.append(qubit)
                continue
            zero[qubit], one[qubit] = pair
            kinds.add(kind)
        if missing and not (every_qubit and zero):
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
        pair = float(p10[0]), float(p01[0])
    except (TypeError, IndexError, ValueError):
        return None
    return pair if all(map(isfinite, pair)) else None


def _target_measure_error(target: Any, qubit: int) -> float | None:
    if target is None or "measure" not in getattr(target, "operation_names", ()):
        return None
    instruction = target["measure"].get((qubit,))
    error = getattr(instruction, "error", None)
    return None if error is None or not isfinite(error) else float(error)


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
