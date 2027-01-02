"""Run analysis: count decoding, energy estimation and readout-error mitigation."""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from qiskit import QuantumCircuit

from ..circuits import CircuitBundle
from ..execution import decode_counts
from ..measurements import conditioned_energy_from_counts
from ._json import _write_json, json_safe
from .manifest import Run, _as_run, rebuild_bundle

#: String choices of ``analyse_run(readout=...)``.
READOUT_CHOICES = ("auto", "calibration", "snapshot")

#: Tables of :func:`analyse_run`, each saved as ``analysis/<name>.csv``.
ANALYSIS_TABLES = (
    "ancilla_classes",
    "z_classes",
    "x_classes",
    "class_energies",
    "planted_comparison",
    "readout_mitigated_comparison",
    "readout_mitigated_classes",
    "readout_calibration",
    "readout_flip_correlations",
)

#: Family-wise error rate at which ``analyse_run`` flags correlated calibration flips.
FLIP_CORRELATION_ALPHA = 0.01

#: Most independent cycles for a table of mitigated class probabilities (2^cycles classes).
MAX_MITIGATED_CYCLES = 12


def _check_readout(readout: Any) -> None:
    """Refuse an unknown ``readout`` of :func:`analyse_run`, even with nothing to mitigate."""

    from ..mitigation import ReadoutCalibration, ReadoutErrors

    if isinstance(readout, str):
        if readout in READOUT_CHOICES:
            return
        error, received = ValueError, repr(readout)
    elif readout is None or isinstance(readout, (ReadoutErrors, ReadoutCalibration, Mapping)):
        return
    else:
        error, received = TypeError, type(readout).__name__
    raise error(
        f"readout must be one of {list(READOUT_CHOICES)}, None, a ReadoutErrors, "
        f"a ReadoutCalibration or a mapping {{basis: either}}; received {received}."
    )


def _load_same_job_calibrations(
    run: Run,
    available: Mapping[str, Mapping[str, int]],
    *,
    strict: bool,
) -> tuple[dict[str, Any], str | None]:
    """Load same-job readout calibrations for every available basis."""

    try:
        loaded = {basis: run.load_readout_calibration(basis) for basis in available}
    except (ValueError, KeyError, TypeError) as exc:
        return {}, f"same-job readout calibration: {type(exc).__name__}: {exc}"
    missing = sorted(basis for basis, value in loaded.items() if value is None)
    if not missing:
        return loaded, None
    if strict:
        return {}, f"No same-job readout calibration for the {missing} run(s)."
    return {}, None


def _load_snapshot_readout(
    run: Run, available: Mapping[str, Mapping[str, int]]
) -> tuple[dict[str, Any] | None, str | None]:
    """:class:`ReadoutErrors` per basis from the calibration snapshots, if any, or a message.

    The snapshot of the basis's job when it has its own (it ran other circuits than the
    run was created with, or its backend had other values), else the manifest's. One that
    could not be read is not replaced by an earlier one, whose values may be out of date.
    """

    from ..mitigation import ReadoutErrors

    errors: dict[str, Any] = {}
    for basis in available:
        record = run.manifest.job(basis)
        own = record.metadata.get("calibration_snapshot") if record is not None else None
        stored = own or run.manifest.calibration or {}
        if "error" in stored:
            when = f"job {basis!r} was sent" if own else "the run was created"
            return None, f"The calibration could not be read when {when}: {stored['error']}"
        if not stored.get("qubits"):
            return None, None
        try:
            errors[basis] = ReadoutErrors.from_calibration_snapshot(stored)
        except (ValueError, KeyError, TypeError) as exc:
            return None, f"{type(exc).__name__}: {exc}"
    return errors, None


def _resolve_readout_mode(
    run: Run,
    available: Mapping[str, Mapping[str, int]],
    readout: str,
) -> tuple[Any, dict[str, Any], Any, str | None]:
    """Resolve string ``readout`` choice into ``(primary, calibrations, snapshot, error)``.

    With same-job ``calibrations``, ``error`` only says why there is no ``snapshot``.
    """

    calibrations: dict[str, Any] = {}
    if readout in ("auto", "calibration"):
        calibrations, cal_error = _load_same_job_calibrations(
            run, available, strict=(readout == "calibration")
        )
        if cal_error is not None:
            return None, {}, None, cal_error
    snapshot, snapshot_error = (
        _load_snapshot_readout(run, available) if readout in ("auto", "snapshot") else (None, None)
    )
    if calibrations:
        return calibrations, calibrations, snapshot, snapshot_error
    if snapshot is not None:
        return snapshot, {}, snapshot, None
    if snapshot_error is None and readout == "snapshot":
        snapshot_error = "This run has no calibration snapshot."
    return None, {}, None, snapshot_error


def _attach_calibration_reports(
    run: Run,
    bundle: CircuitBundle,
    circuits: Mapping[str, QuantumCircuit],
    available: Mapping[str, Mapping[str, int]],
    calibrations: Mapping[str, Any],
    snapshot: Any,
    result: dict[str, Any],
) -> None:
    """Attach per-qubit calibration table, flip correlations and snapshot comparison."""

    table = _calibration_table(calibrations, snapshot)
    result["tables"]["readout_calibration"] = table
    result["summary"]["calibration"] = _calibration_summary(table)
    correlations = _flip_correlations(run, calibrations)
    if isinstance(correlations, pd.DataFrame):
        result["tables"]["readout_flip_correlations"] = correlations
        correlated = _flip_correlation_summary(correlations)
    else:
        correlated = {"error": correlations}
    result["summary"]["calibration"]["correlated_flips"] = correlated
    if snapshot is not None:
        result["summary"]["snapshot"] = _mitigated_estimates(
            bundle, snapshot, circuits, available
        )["summary"]


def _missing_for_mitigation(
    bundle: CircuitBundle, available: Mapping[str, Mapping[str, int]]
) -> str | None:
    """Why the available counts allow no mitigated estimate, or ``None`` if they allow one."""

    if "z" in available and "x" in available:
        return None
    cycles = bundle.spec.lattice.cycle_rank
    if "ancilla" not in available:
        return (
            "Readout mitigation needs the counts of the Z and X runs (energy) or of the "
            f"ancilla run (class probabilities). Stored counts: {sorted(available) or 'none'}."
        )
    if cycles > MAX_MITIGATED_CYCLES:
        return (
            f"Class probabilities are mitigated for up to {MAX_MITIGATED_CYCLES} independent "
            f"cycles, and this lattice has {cycles}. The energy needs the counts of the Z and "
            "X runs."
        )
    return None


def _readout_mitigation(
    run: Run,
    bundle: CircuitBundle,
    available: Mapping[str, Mapping[str, int]],
    readout: Any,
) -> dict[str, Any] | None:
    """Readout-mitigated estimates for :func:`analyse_run` (never fatal).

    ``None`` without mitigation: ``readout=None``, or ``"auto"`` when the run has no calibration
    or lacks the counts for an estimate. A source that was asked for gives a message instead,
    and so does ``"auto"`` for a calibration that could not be read or used.
    """

    if readout is None:
        return None
    missing = _missing_for_mitigation(bundle, available)
    if missing is not None:
        return None if readout == "auto" else {"summary": {"error": missing}, "tables": {}}
    primary, calibrations, snapshot, error = readout, {}, None, None
    if isinstance(readout, str):
        primary, calibrations, snapshot, error = _resolve_readout_mode(run, available, readout)
        if primary is None:
            return None if error is None else {"summary": {"error": error}, "tables": {}}
    circuits = {
        basis: transpiled[0]
        for basis in available
        if len(transpiled := run.load_circuits(basis, "transpiled")) == 1
    }
    result = _mitigated_estimates(bundle, primary, circuits, available)
    if calibrations and "error" not in result["summary"]:
        _attach_calibration_reports(
            run, bundle, circuits, available, calibrations, snapshot, result
        )
        if error is not None:
            result["summary"]["snapshot"] = {"error": error}
    return result


def analyse_run(
    run: Run | str | Path,
    *,
    bundle: CircuitBundle | None = None,
    write: bool = True,
    readout: Any = "auto",
) -> dict[str, Any]:
    """Decode stored counts; with Z and X counts also estimate class energies.

    Returns ``{"summary": dict, "tables": {name: DataFrame}}`` and, with
    ``write``, stores ``analysis/summary.json`` and one CSV per table, and
    removes the tables of an earlier analysis that this one does not have.

    ``readout`` adds readout-error mitigation (:mod:`..mitigation`); the raw
    analysis is unchanged. It needs Z and X counts for the correlators, fluxes
    and energy, or ancilla counts for the class probabilities.

    * ``"auto"``: the same-job readout calibration when every analysed job
      has one (IBM ``readout_calibration``; its binomial uncertainty enters
      the standard errors), otherwise the manifest's calibration snapshot, or
      the job's own if it ran other circuits or its backend had other values
      (IBM runs; symmetric errors for fake/Aer backends, ``prob_meas*`` for
      devices and the device-like emulator). If the values could not be read
      when a job was sent, there is no estimate: earlier ones may be out of date;
    * ``"calibration"`` / ``"snapshot"``: only that source;
    * ``None``: no mitigation;
    * a :class:`..mitigation.ReadoutErrors`, a
      :class:`..mitigation.ReadoutCalibration` or a mapping ``{basis: either}``:
      used as given.

    Results: ``tables["readout_mitigated_comparison"]`` (and
    ``"readout_mitigated_classes"`` with ancilla counts) and
    ``summary["readout_mitigation"]``, which has an ``"error"`` instead of the
    estimates if the requested mitigation is not possible, e.g. because the
    values could not be read when a job was sent. Exact values to compare with
    are known for one step only. With a same-job calibration also
    ``tables["readout_calibration"]`` (per job and qubit, with the
    snapshot's values and drift z-scores), ``summary["readout_mitigation"]
    ["calibration"]`` and, when there is a snapshot, the snapshot-mitigated
    energy in ``summary["readout_mitigation"]["snapshot"]`` (an ``"error"`` if
    the snapshot could not be read). The calibration
    counts also test the per-qubit readout model:
    ``tables["readout_flip_correlations"]`` (per job, preparation and qubit
    pair; :func:`..mitigation.calibration_flip_correlations`, Holm-adjusted
    over the run) and ``summary["readout_mitigation"]["calibration"]
    ["correlated_flips"]`` (pairs flagged at ``FLIP_CORRELATION_ALPHA``).
    """

    _check_readout(readout)
    run = _as_run(run)
    bundle = bundle or rebuild_bundle(run)
    available = {
        basis: counts
        for basis in run.manifest.bases
        if (counts := run.load_counts(basis)) is not None
    }
    summary: dict[str, Any] = {
        "run_id": run.run_id,
        "provider": run.manifest.provider,
        "backend": run.manifest.backend,
        "bases_available": sorted(available),
        "shots": {basis: int(sum(counts.values())) for basis, counts in available.items()},
        "records": {},
    }
    tables: dict[str, pd.DataFrame] = {}
    for basis, counts in available.items():
        decoded = decode_counts(bundle, counts)
        tables[f"{basis}_classes"] = decoded["classes"]
        summary["records"][basis] = decoded["summary"]
    if "z" in available and "x" in available:
        energies = conditioned_energy_from_counts(bundle, available["z"], available["x"])
        tables["class_energies"] = energies["class_energies"]
        for key in (
            "direct_unconditioned_energy",
            "class_reconstructed_energy",
            "absolute_closure_error",
            "classes_in_one_basis",
        ):
            summary[key] = energies[key]
        summary["interpretation"] = energies["interpretation"]
    predictions = run.load_predictions()
    if predictions is not None:
        summary["predictions"] = predictions
        if "z" in available and "x" in available:
            from ..planted import planted_comparison

            try:
                comparison = planted_comparison(
                    bundle, available["z"], available["x"], available.get("ancilla")
                )
            except (ValueError, KeyError, IndexError):
                comparison = None  # not a one-step planted-model bundle
            if comparison is not None:
                tables["planted_comparison"] = comparison
                scores = comparison["z_score"].abs().replace(np.inf, np.nan)
                summary["planted_max_abs_z_score"] = float(scores.max())
    mitigation = _readout_mitigation(run, bundle, available, readout)
    if mitigation is not None:
        summary["readout_mitigation"] = mitigation["summary"]
        tables.update(mitigation["tables"])
    summary = json_safe(summary)
    if write:
        directory = run.path / "analysis"
        directory.mkdir(parents=True, exist_ok=True)
        _write_json(directory / "summary.json", summary)
        for name, table in tables.items():
            table.to_csv(directory / f"{name}.csv", index=False)
        for name in set(ANALYSIS_TABLES) - set(tables):
            (directory / f"{name}.csv").unlink(missing_ok=True)
    return {"summary": summary, "tables": tables}


def _readout_label(readout: Any) -> str:
    if isinstance(readout, Mapping):
        names = ", ".join(sorted(readout))
        kinds = {type(source).__name__ for source in readout.values()}
        if kinds == {"ReadoutCalibration"}:
            return f"same-job readout calibration ({names} jobs)"
        labels = {basis: _readout_label(source) for basis, source in sorted(readout.items())}
        if len(set(labels.values())) == 1:
            return next(iter(labels.values()))
        return "; ".join(f"{basis}: {label}" for basis, label in labels.items())
    return str(getattr(readout, "source", readout))


def _mitigated_estimates(
    bundle: CircuitBundle,
    readout: Any,
    circuits: Mapping[str, QuantumCircuit],
    available: Mapping[str, Mapping[str, int]],
) -> dict[str, Any]:
    """Every mitigated estimate that the available counts allow (at least one)."""

    from ..mitigation import ReadoutMitigator

    summary: dict[str, Any] = {"source": _readout_label(readout)}
    tables: dict[str, pd.DataFrame] = {}
    try:
        mitigator = ReadoutMitigator(bundle, readout, circuits)
        if "z" in available and "x" in available:
            table = mitigator.comparison(available["z"], available["x"], available.get("ancilla"))
            tables["readout_mitigated_comparison"] = table
            energy = table[table["quantity"] == "direct energy"].iloc[0]
            scores = table["z_score"].abs().replace(np.inf, np.nan)
            summary |= {
                "direct_energy": float(energy["mitigated"]),
                "direct_energy_stderr": float(energy["stderr"]),
                "direct_energy_calibration_stderr": float(energy["calibration_stderr"]),
                "raw_direct_energy": float(energy["raw"]),
                "max_abs_z_score": float(scores.max()),
            }
        if "ancilla" in available and bundle.spec.lattice.cycle_rank <= MAX_MITIGATED_CYCLES:
            tables["readout_mitigated_classes"] = mitigator.class_probabilities(
                available["ancilla"]
            )
    except (ValueError, KeyError) as exc:
        error = f"{type(exc).__name__}: {exc}"
        return {"summary": {"source": summary["source"], "error": error}, "tables": {}}
    return {"summary": summary, "tables": tables}


def _calibration_table(
    calibrations: Mapping[str, Any], snapshot: Mapping[str, Any] | None
) -> pd.DataFrame:
    """Per job and qubit: same-job estimates, their errors and the snapshot's values."""

    frames = []
    for basis in sorted(calibrations):
        frame = calibrations[basis].table()
        frame.insert(0, "basis", basis)
        if snapshot is not None:
            for name in ("p1_given_0", "p0_given_1"):
                published = getattr(snapshot[basis], name)
                frame[f"snapshot_{name}"] = [published.get(int(q), np.nan) for q in frame["qubit"]]
                frame[f"drift_z_{name}"] = (
                    frame[name] - frame[f"snapshot_{name}"]
                ) / frame[f"{name}_stderr"]
        frames.append(frame)
    return pd.concat(frames, ignore_index=True)


def _flip_correlations(run: Run, bases: Iterable[str]) -> pd.DataFrame | str:
    """Flip-correlation tests of each job's calibration, Holm-adjusted over the run.

    Returns the table, or the reason there is none (never fatal).
    """

    from ..mitigation import calibration_flip_correlations, holm_adjusted

    frames = []
    try:
        for basis in sorted(bases):
            data = run.load_readout_calibration_counts(basis)
            if data is None:
                continue
            counts = data["counts"]
            frame = calibration_flip_correlations(counts["0"], counts["1"], data["qubits"])
            frame.insert(0, "basis", basis)
            frames.append(frame)
    except (ValueError, KeyError, TypeError) as exc:
        return f"{type(exc).__name__}: {exc}"
    if not frames:
        return "no readout-calibration counts stored"
    table = pd.concat(frames, ignore_index=True)
    table["p_value_holm"] = holm_adjusted(table["p_value"].to_numpy())
    return table


def _flip_correlation_summary(
    table: pd.DataFrame, alpha: float = FLIP_CORRELATION_ALPHA, listed: int = 10
) -> dict[str, Any]:
    flagged = table[table["p_value_holm"] <= alpha].sort_values("p_value_holm", kind="stable")
    return {
        "tests": int(table["p_value"].notna().sum()),
        "alpha": float(alpha),
        "min_p_value_holm": None if table.empty else float(table["p_value_holm"].min()),
        "flagged_count": len(flagged),
        "flagged": [
            {
                "basis": str(row.basis),
                "preparation": str(row.preparation),
                "qubits": [int(row.qubit_a), int(row.qubit_b)],
                "joint_flips": int(row.joint_flips),
                "expected_joint_flips": float(row.expected_joint_flips),
                "p_value_holm": float(row.p_value_holm),
            }
            for row in flagged.head(listed).itertuples(index=False)
        ],
    }


def _calibration_summary(table: pd.DataFrame) -> dict[str, Any]:
    summary: dict[str, Any] = {
        "jobs": sorted(table["basis"].unique().tolist()),
        "qubits": int(table["qubit"].nunique()),
        "shots_per_circuit": int(table["shots_prepared_0"].min()),
        "mean_p1_given_0": float(table["p1_given_0"].mean()),
        "mean_p0_given_1": float(table["p0_given_1"].mean()),
    }
    if "drift_z_p1_given_0" in table:
        drift = table[["drift_z_p1_given_0", "drift_z_p0_given_1"]].abs()
        if drift.notna().any().any():
            row = int(drift.max(axis=1).idxmax())
            summary["max_abs_drift_z"] = float(drift.max().max())
            summary["max_drift_at"] = {
                "basis": str(table.loc[row, "basis"]),
                "qubit": int(table.loc[row, "qubit"]),
            }
    return summary
