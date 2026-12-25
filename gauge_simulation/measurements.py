"""Provider-neutral reduction of finite-shot measurement counts."""

from __future__ import annotations

from math import nan, sqrt
from typing import Mapping

import numpy as np
import pandas as pd

from .branches import record_from_bits
from .circuits import CircuitBundle


def displayed_bits_little_endian(displayed_key: str, total_bits: int) -> tuple[int, ...]:
    """Decode a Qiskit count key into classical-bit order ``c[0], c[1], ...``."""

    compact = str(displayed_key).replace(" ", "").replace("_", "")
    if compact.startswith(("0x", "0X")):
        compact = format(int(compact, 16), f"0{total_bits}b")
    elif not compact or set(compact) - {"0", "1"}:
        raise ValueError(f"Unsupported count key: {displayed_key!r}.")
    if len(compact) < total_bits:
        compact = compact.zfill(total_bits)
    if len(compact) > total_bits:
        raise ValueError(
            f"Count key {displayed_key!r} contains more than {total_bits} bits."
        )
    return tuple(int(bit) for bit in reversed(compact))


def joint_count_table(
    bundle: CircuitBundle,
    counts: Mapping[str, int],
    basis: str,
) -> pd.DataFrame:
    """Convert joint system-record counts into per-outcome energy samples."""

    basis = basis.lower()
    if basis not in {"z", "x"}:
        raise ValueError("basis must be 'z' or 'x'.")
    n_record = bundle.layout.num_record_bits
    n_system = bundle.spec.num_system_qubits
    total_bits = n_record + n_system
    rows = []
    for displayed_key, raw_count in counts.items():
        count = int(raw_count)
        if count <= 0:
            continue
        bits = displayed_bits_little_endian(displayed_key, total_bits)
        record_bits = bits[:n_record]
        system_bits = bits[n_record:]
        record = record_from_bits(
            bundle.spec,
            record_bits,
            steps=bundle.protocol.steps,
            architecture=bundle.protocol.architecture,
        )
        eigenvalues = tuple(1 if bit == 0 else -1 for bit in system_bits)
        if basis == "z":
            value = sum(
                coupling * sign * eigenvalues[u] * eigenvalues[v]
                for coupling, sign, (u, v) in zip(
                    bundle.spec.gamma,
                    record.bond_signs,
                    bundle.spec.lattice.edges,
                )
            )
        else:
            value = sum(
                coupling * sign * eigenvalues[vertex]
                for vertex, (coupling, sign) in enumerate(
                    zip(bundle.spec.eta, record.field_signs)
                )
            )
        rows.append(
            {
                "class_id": record.class_id,
                "cycle_fluxes": record.cycle_fluxes,
                "flux_label": bundle.spec.lattice.format_fluxes(record.cycle_fluxes),
                "displayed_key": str(displayed_key),
                "record_bits": record_bits,
                "system_bits": system_bits,
                "count": count,
                "energy_sample": float(value),
            }
        )
    if not rows:
        raise ValueError("counts must contain at least one positive count.")
    return pd.DataFrame(rows)


def _summarize_basis(table: pd.DataFrame, value_name: str) -> pd.DataFrame:
    rows = []
    total_shots = int(table["count"].sum())
    for keys, group in table.groupby(
        ["class_id", "cycle_fluxes", "flux_label"], sort=True
    ):
        values = group["energy_sample"].to_numpy(dtype=float)
        weights = group["count"].to_numpy(dtype=float)
        n = int(weights.sum())
        mean = float(np.average(values, weights=weights))
        variance = (
            float(np.sum(weights * (values - mean) ** 2) / (n - 1))
            if n > 1
            else np.nan
        )
        rows.append(
            {
                "class_id": int(keys[0]),
                "cycle_fluxes": keys[1],
                "flux_label": keys[2],
                f"shots_{value_name}": n,
                f"probability_{value_name}": n / total_shots,
                value_name: mean,
                f"{value_name}_stderr": (
                    sqrt(max(variance, 0.0) / n) if n > 1 else np.nan
                ),
            }
        )
    return pd.DataFrame(rows)


def conditioned_energy_from_counts(
    bundle: CircuitBundle,
    z_counts: Mapping[str, int],
    x_counts: Mapping[str, int],
) -> dict[str, object]:
    """Estimate class-resolved energy from paired Z- and X-basis runs.

    For a multi-step coherent-reuse circuit, this is explicitly an
    operational energy conditioned on the final record; it is not assigned to
    a static Hamiltonian repeated at every step.
    """

    z_rows = joint_count_table(bundle, z_counts, "z")
    x_rows = joint_count_table(bundle, x_counts, "x")
    z_summary = _summarize_basis(z_rows, "zz_energy")
    x_summary = _summarize_basis(x_rows, "x_energy")
    classes = z_summary.merge(
        x_summary,
        on=["class_id", "cycle_fluxes", "flux_label"],
        how="outer",
    ).sort_values("class_id").reset_index(drop=True)
    classes["probability"] = (
        classes["probability_zz_energy"] + classes["probability_x_energy"]
    ) / 2
    classes["energy_estimate"] = classes["zz_energy"] + classes["x_energy"]
    classes["energy_stderr"] = np.sqrt(
        classes["zz_energy_stderr"] ** 2 + classes["x_energy_stderr"] ** 2
    )

    z_total = int(z_rows["count"].sum())
    x_total = int(x_rows["count"].sum())
    direct = float(
        np.sum(z_rows["count"] * z_rows["energy_sample"]) / z_total
        + np.sum(x_rows["count"] * x_rows["energy_sample"]) / x_total
    )
    valid = classes.dropna(subset=["energy_estimate", "probability"])
    reconstructed = float(np.sum(valid["probability"] * valid["energy_estimate"]))
    return {
        "class_energies": classes,
        "z_samples": z_rows,
        "x_samples": x_rows,
        "direct_unconditioned_energy": direct,
        "class_reconstructed_energy": reconstructed,
        "absolute_closure_error": abs(direct - reconstructed),
        "interpretation": bundle.protocol.interpretation,
    }


def final_record_start(bundle: CircuitBundle) -> int:
    """First record bit of the last step: term ``j`` of that step is bit ``start + j``.

    The estimators use the record of the last step only.
    """

    n_record = bundle.layout.num_record_bits
    n_terms = bundle.spec.num_terms
    expected_rows = (
        1 if bundle.protocol.architecture == "coherent_reuse" else int(bundle.protocol.steps)
    )
    if n_record != expected_rows * n_terms:
        raise ValueError(
            f"Expected {expected_rows * n_terms} record bits, received {n_record}."
        )
    return n_record - n_terms


def _decoded_signs(
    bundle: CircuitBundle,
    counts: Mapping[str, int],
    with_system: bool,
) -> tuple[np.ndarray, np.ndarray | None, np.ndarray]:
    """Return final-step record signs, optional system signs, and shot weights."""

    start = final_record_start(bundle)
    n_record = bundle.layout.num_record_bits
    n_system = bundle.spec.num_system_qubits
    total = n_record + (n_system if with_system else 0)
    keys = [key for key, value in counts.items() if int(value) > 0]
    if not keys:
        raise ValueError("counts must contain at least one positive count.")
    bits = np.array([displayed_bits_little_endian(key, total) for key in keys], dtype=np.int8)
    weights = np.array([int(counts[key]) for key in keys], dtype=float)
    signs = 1 - 2 * bits
    record = signs[:, start:n_record]
    system = signs[:, n_record:] if with_system else None
    return record, system, weights


def _weighted_mean_and_stderr(values: np.ndarray, weights: np.ndarray) -> tuple[float, float]:
    """Mean over the shots, and its standard error.

    The error is NaN for a single shot, and for probabilities in place of counts: they do
    not tell the number of shots.
    """

    total = float(weights.sum())
    mean = float(np.sum(weights * values) / total)
    if total < 2:
        return mean, nan
    variance = float(np.sum(weights * (values - mean) ** 2)) / (total - 1)
    return mean, sqrt(variance / total)


def term_correlators_from_counts(
    bundle: CircuitBundle,
    z_counts: Mapping[str, int],
    x_counts: Mapping[str, int],
) -> pd.DataFrame:
    """Measured record x readout correlators matching :func:`planted.per_term_predictions`.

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
    :func:`conditioned_energy_from_counts`.
    """

    spec = bundle.spec
    n_bonds = spec.num_bond_terms
    edges = np.asarray(spec.lattice.edges, dtype=np.int64).reshape(-1, 2)
    u, v = edges[:, 0], edges[:, 1]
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


__all__ = [
    "conditioned_energy_from_counts",
    "cycle_fluxes_from_counts",
    "direct_energy_from_counts",
    "displayed_bits_little_endian",
    "final_record_start",
    "joint_count_table",
    "term_correlators_from_counts",
]
