"""Exact conditional test for correlated readout flips in calibration counts."""

from __future__ import annotations

from collections.abc import Mapping, Sequence

import numpy as np
import pandas as pd

from .models import CALIBRATION_PREPARATIONS, _little_endian_bit_matrix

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
    ``p_value_holm`` is Holm-adjusted over all tests: ``p_value_holm <= alpha``
    flags a pair at family-wise error rate ``alpha``. ``phi`` is the
    correlation of the two flip indicators. A pair with a qubit that never or
    always flips has nothing to test: its ``phi`` and p-values are NaN.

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
        p_values = np.clip(hypergeom.sf(joint_ab - 1, shots, flips_a, flips_b), 0, 1)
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
                    "p_value": np.where(spread > 0, p_values, np.nan),
                }
            )
        )
    table = pd.concat(frames, ignore_index=True)
    table["p_value_holm"] = holm_adjusted(table["p_value"].to_numpy())
    return table.loc[:, list(FLIP_CORRELATION_COLUMNS)]
