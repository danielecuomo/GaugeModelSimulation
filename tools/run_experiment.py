"""Run a declarative experiment file: one run directory per (patch, beta).

Dry run by default: every run is compiled offline and written under
``--output-root`` (manifest, circuits, planted predictions); nothing is
submitted.  ``--submit`` submits through the executors' own locks: local
backends (fake IBM devices, planted, Aer) are fetched and analysed at once,
remote jobs are recorded for ``gauge-ite jobs fetch <run_dir>``.  Never pass
``--submit`` for a real device without the explicit go-ahead.

Example::

    python tools/run_experiment.py tools/configs/pilot_heavy_hex_fez.json --output-root runs

The file format is documented in ``config.validate_experiment_file`` and in
``docs/hardware.md``.
"""

from __future__ import annotations

import argparse
from collections.abc import Mapping, Sequence
import json
from pathlib import Path
import sys
from typing import Any

from gauge_simulation.runs import run_experiment_file


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("config", type=Path, help="Experiment JSON file (tools/configs/*.json).")
    parser.add_argument("--submit", action="store_true", help="Submit through executor locks.")
    parser.add_argument("--output-root", type=Path, default=Path("runs"))
    args = parser.parse_args(argv)
    try:
        rows = run_experiment_file(args.config, submit=args.submit, output_root=args.output_root)
    except (ValueError, FileNotFoundError, FileExistsError, PermissionError, RuntimeError) as exc:
        print("\n".join([f"error: {exc}", *getattr(exc, "__notes__", ())]), file=sys.stderr)
        return 2
    print(json.dumps(rows, indent=2, sort_keys=True, default=str))
    print(preflight_line(rows), file=sys.stderr)
    return 0


def preflight_line(rows: Sequence[Mapping[str, Any]]) -> str:
    """One line for the terminal: runs, jobs, SWAPs, problems and rough QPU time."""

    jobs = sum(int(row.get("jobs") or 0) for row in rows)
    swaps = sum(int(row.get("swap_count") or 0) for row in rows)
    flagged = [str(row.get("patch")) + f"@{row.get('beta')}" for row in rows if row.get("problems")]
    seconds = [row.get("qpu_time_estimate_seconds") for row in rows]
    qpu = (
        "unknown"
        if not rows or any(value is None for value in seconds)
        else f"~{sum(seconds):.1f} s plus per-job overhead"
    )
    problems = ", ".join(flagged) if flagged else "none"
    return (
        f"preflight: {len(rows)} run(s), {jobs} job(s), {swaps} SWAP(s), "
        f"QPU time {qpu}; runs with problems: {problems}"
    )


if __name__ == "__main__":
    raise SystemExit(main())
