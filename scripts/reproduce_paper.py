"""Compatibility script for the `gauge-ite paper` command."""

from __future__ import annotations

import sys

from gauge_simulation.ancilla_resolved.cli import main


if __name__ == "__main__":
    raise SystemExit(main(["paper", *sys.argv[1:]]))
