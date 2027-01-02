"""Declarative experiment-file runner and preflight summaries."""

from __future__ import annotations

from collections.abc import Mapping
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from ..circuits import build_tfim_circuit
from ..models import TFIMSpec
from ._json import _safe_name
from .analysis import analyse_run
from .lifecycle import (
    check_submission,
    create_run,
    fetch_results,
    note_sent_jobs,
    submit_run,
)
from .manifest import protocol_from_dict


def _beta_label(beta: float) -> str:
    return f"beta{beta:g}".replace(".", "p")


def _patch_label(patch: Mapping[str, Any]) -> str:
    if patch["type"] == "heavy_hex":
        return f"hh{patch['spins']}"
    return f"{patch['rows']}x{patch['cols']}"


def _planned_run_ids(config: Mapping[str, Any], stamp: str, output_root: Path) -> list[str]:
    entries = [(patch, beta) for patch in config["patches"] for beta in config["betas"]]
    width = max(2, len(str(len(entries))))
    run_ids = [
        _safe_name(
            f"{stamp}-{config['name']}-{index:0{width}d}-{_patch_label(patch)}-{_beta_label(beta)}"
        )
        for index, (patch, beta) in enumerate(entries, start=1)
    ]
    seen: set[Path] = set()
    for run_id in run_ids:
        target = output_root / run_id
        if target in seen:
            raise FileExistsError(f"Duplicate run directory {target} in experiment file.")
        if target.exists():
            raise FileExistsError(f"Run directory {target} already exists; choose another run_id.")
        seen.add(target)
    return run_ids


def _experiment_executor(config: Mapping[str, Any], submit: bool) -> Any:
    from ..config import ExecutionConfig
    from ..executors import create_executor

    return create_executor(
        ExecutionConfig(
            provider=config["provider"],
            backend=config["backend"] or "auto",
            shots=config["shots"],
            seed=config["seed"],
            optimization_level=config["optimization_level"],
            profile=config["profile"],
            instance=config["instance"],
            submit=submit,
            provider_options=config["provider_options"],
        )
    )


def _embedding_backend(config: Mapping[str, Any], executor: Any) -> Any:
    """Device whose coupling map (and calibration) hosts heavy-hex patches."""

    from ..executors.ibm import IBMRuntimeExecutor

    if not isinstance(executor, IBMRuntimeExecutor):
        executor = IBMRuntimeExecutor(
            backend=config["backend"], profile=config["profile"], instance=config["instance"]
        )
    return executor.resolve_backend()


def _experiment_bundles(config: Mapping[str, Any], executor: Any):
    """Yield ``(patch_label, beta, bundle, predictions)`` for every (patch, beta)."""

    from ..workflows import heavy_hex_bundle, heavy_hex_patch, planted_predictions

    backend = None
    for patch in config["patches"]:
        if patch["type"] == "heavy_hex":
            if backend is None:
                backend = _embedding_backend(config, executor)
            embedding, spec = heavy_hex_patch(
                backend,
                patch["spins"],
                calibration=config["calibration"],
                exclude=sorted({*config["exclude"], *patch["exclude"]}),
                gamma=config["gamma"],
                eta=config["eta"],
            )
            for beta in config["betas"]:
                bundle = heavy_hex_bundle(
                    embedding,
                    spec,
                    beta,
                    config["input"],
                    patch["basis_bits"],
                    gate_order=config["gate_order"],
                )
                yield _patch_label(patch), beta, bundle, planted_predictions(spec, beta)
            continue
        spec = TFIMSpec.rectangular(
            patch["rows"],
            patch["cols"],
            gamma=config["gamma"],
            eta=config["eta"],
            boundary=patch["boundary"],
        )
        for beta in config["betas"]:
            bundle = build_tfim_circuit(
                spec, protocol_from_dict({**config["protocol"], "beta": beta})
            )
            protocol = bundle.protocol
            predictions = None
            if protocol.steps == 1:  # exact for every input mode
                try:
                    predictions = planted_predictions(spec, beta, protocol.angle_mapping)
                except ValueError:
                    predictions = None
            yield _patch_label(patch), beta, bundle, predictions


def run_preflight(compile_stats: Mapping[str, Mapping[str, Any]]) -> dict[str, Any]:
    """What a run would send, from its manifest's ``compile_stats``.

    ``jobs``: provider jobs (one per basis; IonQ plans may group instances
    into several). ``swap_count``: SWAPs inserted over all bases (``None``
    when no basis was transpiled). ``problems``: ``{basis: [...]}`` for the
    bases that have any. ``qpu_time_estimate_seconds``: the rough IBM
    estimate summed over bases, same-job readout calibration included
    (:func:`executors.ibm.plan_qpu_seconds`); ``None`` when a basis has none
    (other providers, missing durations). Per-job overhead is not included.
    """

    from ..executors.ibm import plan_qpu_seconds

    jobs = 0
    swaps: list[int] = []
    problems: dict[str, list[str]] = {}
    seconds: float | None = 0.0
    for basis, stats in compile_stats.items():
        jobs += int(stats.get("num_jobs", 1))
        if stats.get("swap_count") is not None:
            swaps.append(int(stats["swap_count"]))
        if stats.get("problems"):
            problems[str(basis)] = [str(problem) for problem in stats["problems"]]
        metadata = stats.get("metadata")
        estimate = plan_qpu_seconds(metadata) if isinstance(metadata, Mapping) else None
        seconds = None if seconds is None or estimate is None else seconds + estimate
    return {
        "jobs": jobs,
        "swap_count": sum(swaps) if swaps else None,
        "problems": problems,
        "qpu_time_estimate_seconds": (
            None if seconds is None or not compile_stats else round(seconds, 3)
        ),
    }


def run_experiment_file(
    experiment: Mapping[str, Any] | str | Path,
    *,
    submit: bool = False,
    output_root: str | Path = "runs",
    stamp: str | None = None,
) -> list[dict[str, Any]]:
    """Create one run directory per (patch, beta) of an experiment file.

    ``experiment`` is a path or a mapping in the format of
    :func:`config.validate_experiment_file`.  By default this is a dry run:
    every run is compiled offline and written by :func:`create_run` (with
    planted predictions where they apply); nothing is submitted.  With
    ``submit=True`` the executor is built with ``submit=True`` and, once every
    run is written and checked, each one goes through :func:`submit_run`: a
    patch that does not fit on the device stops the call before the first job.
    Runs on local backends (fake IBM devices, planted, Aer) are then fetched
    and analysed in this session.  Remote jobs are only recorded; fetch them
    later with ``gauge-ite jobs fetch <run_dir>``.  An exception after the
    first remote job lists the run directories and the jobs that were sent.
    Returns one summary row per run, with the :func:`run_preflight` fields
    (jobs, SWAPs, problems, rough QPU time) to check before submitting.
    """

    from ..config import load_experiment_file, validate_experiment_file

    if isinstance(experiment, (str, Path)):
        config = load_experiment_file(experiment)
    else:
        config = validate_experiment_file(experiment)
    stamp = stamp or datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    run_ids = _planned_run_ids(config, stamp, Path(output_root))
    executor = _experiment_executor(config, submit)
    notes = "\n".join(text for text in (config["description"], config["notes"]) if text) or None
    rows: list[dict[str, Any]] = []
    prepared = []  # what to submit once every run is written and checked
    for run_id, (label, beta, bundle, predictions) in zip(
        run_ids, _experiment_bundles(config, executor), strict=True
    ):
        run = create_run(
            bundle,
            executor,
            bases=config["bases"],
            root=output_root,
            run_id=run_id,
            predictions=predictions,
            notes=notes,
        )
        row: dict[str, Any] = {
            "run_dir": str(run.path),
            "patch": label,
            "beta": beta,
            "provider": run.manifest.provider,
            "backend": run.manifest.backend,
            "submitted": False,
            "dynamic": any(
                bool(stats.get("dynamic", stats.get("measured_dynamic", False)))
                for stats in run.manifest.compile_stats.values()
            ),
            "predicted_energy": None if predictions is None else predictions["energy"],
            **run_preflight(run.manifest.compile_stats),
        }
        rows.append(row)
        if submit:
            check_submission(run, executor, bundle)
            prepared.append((run, bundle, row))
    with note_sent_jobs([run for run, _, _ in prepared]):
        for run, bundle, row in prepared:
            jobs = submit_run(run, executor, bundle)
            row["submitted"] = True
            if run.manifest.local_backend:
                fetch_results(run, jobs=jobs, bundle=bundle)
                summary = analyse_run(run, bundle=bundle)["summary"]
                row["measured_energy"] = summary.get("direct_unconditioned_energy")
            row["status"] = {record.basis: record.status for record in run.manifest.jobs}
    return rows
