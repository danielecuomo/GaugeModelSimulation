"""Run a declarative experiment file: one run directory per (patch, beta).

Dry run by default: every run is compiled offline and written under
``--output-root`` (manifest, circuits, planted predictions); nothing is
submitted.  ``--submit`` submits through the executors' own locks: local
backends (fake IBM devices, planted, Aer) are fetched and analysed at once,
remote jobs are recorded for ``gauge-ite jobs fetch <run_dir>``.  Never pass
``--submit`` for a real device without the explicit go-ahead.

Example::

    python scripts/run_experiment.py experiments/pilot_heavy_hex_fez.json --output-root runs

The file format is documented in ``config.validate_experiment_file`` and in
``docs/hardware.md``.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
from typing import Sequence

from gauge_simulation.ancilla_resolved.runs import run_experiment_file


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("config", type=Path, help="Experiment JSON file (experiments/*.json).")
    parser.add_argument("--submit", action="store_true", help="Submit through executor locks.")
    parser.add_argument("--output-root", type=Path, default=Path("runs"))
    args = parser.parse_args(argv)
    try:
        rows = run_experiment_file(args.config, submit=args.submit, output_root=args.output_root)
    except (ValueError, FileNotFoundError, FileExistsError, PermissionError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(rows, indent=2, sort_keys=True, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
