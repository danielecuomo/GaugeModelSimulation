"""Regenerate the paper-2 numerical tables and principal figures."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from gauge_simulation.ancilla_resolved.workflows import reproduce_paper_results


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--config",
        default=Path(__file__).parent / "configs" / "paper_2x3.json",
        type=Path,
    )
    parser.add_argument("--output", default="artifacts/paper", type=Path)
    args = parser.parse_args()

    config = json.loads(args.config.read_text(encoding="utf-8"))
    reproduce_paper_results(
        args.output,
        beta_values=config["beta_values"],
        selected_beta=config["selected_beta"],
        shots=config["shots"],
        seed=config["seed"],
    )
    print(f"Saved tables and figures to {args.output.resolve()}")


if __name__ == "__main__":
    main()
