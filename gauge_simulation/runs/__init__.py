"""Reproducible run directories for hardware (and stand-in) executions.

A run directory ``<root>/<run_id>/`` keeps everything needed to check,
re-fetch and re-analyse an experiment without the Python session that
submitted it::

    manifest.json                    RunManifest (schema_version 1)
    circuits/<basis>_measured.qpy    measured circuit(s), plus a .txt drawing
    circuits/<basis>_transpiled.qpy  compiled circuit(s), plus a .txt drawing
    circuits/<basis>_2_*.qpy         circuits of a later job, if they differ
    predictions.json                 optional reference predictions
    counts/<basis>.json              canonical counts, written by fetch_results
    analysis/                        written by analyse_run

Submodules: :mod:`.manifest` (records, manifests, bundle rebuilding),
:mod:`.lifecycle` (create, load, submit, refresh, fetch), :mod:`.analysis`
(decoding and readout-mitigated comparison) and :mod:`.batch` (declarative
experiment files and preflight summaries). All public symbols are re-exported
from this package.
"""

from __future__ import annotations

from ._json import REDACTED, json_safe, redact_secrets
from .analysis import FLIP_CORRELATION_ALPHA, READOUT_CHOICES, analyse_run
from .batch import run_experiment_file, run_preflight
from .lifecycle import (
    bases_to_submit,
    create_run,
    executor_for_run,
    executor_options,
    fetch_results,
    load_run,
    record_jobs,
    refresh_status,
    stats_to_submit,
    submit_run,
    write_counts,
)
from .manifest import (
    BUNDLE_REBUILDERS,
    CIRCUIT_STAGES,
    DONE,
    INCOMPLETE,
    MANIFEST_NAME,
    RETRIEVE_FAILED,
    SCHEMA_VERSION,
    SUBMITTING,
    JobRecord,
    Run,
    RunManifest,
    git_info,
    model_description,
    protocol_from_dict,
    rebuild_bundle,
    spec_from_model,
)

__all__ = [
    "BUNDLE_REBUILDERS",
    "CIRCUIT_STAGES",
    "DONE",
    "FLIP_CORRELATION_ALPHA",
    "INCOMPLETE",
    "JobRecord",
    "MANIFEST_NAME",
    "READOUT_CHOICES",
    "REDACTED",
    "RETRIEVE_FAILED",
    "Run",
    "RunManifest",
    "SCHEMA_VERSION",
    "SUBMITTING",
    "analyse_run",
    "bases_to_submit",
    "create_run",
    "executor_for_run",
    "executor_options",
    "fetch_results",
    "git_info",
    "json_safe",
    "load_run",
    "model_description",
    "protocol_from_dict",
    "rebuild_bundle",
    "record_jobs",
    "redact_secrets",
    "refresh_status",
    "run_experiment_file",
    "run_preflight",
    "spec_from_model",
    "stats_to_submit",
    "submit_run",
    "write_counts",
]
