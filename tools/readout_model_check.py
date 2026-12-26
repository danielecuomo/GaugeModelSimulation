"""False-positive rate and power of the test of the per-qubit readout model.

Usage (from the repository root)::

    python tools/readout_model_check.py            # 300 null runs, 100 per rate; about 1 min
    python tools/readout_model_check.py --quick    # 60 null runs, 20 per rate
    python tools/readout_model_check.py --qubits 18 --jobs 3 --shots 4000 --seed 2026

Simulates the counts of the same-job readout-calibration circuits (all |0>,
all |1>) of a run with ``--jobs`` jobs, ``--qubits`` measured qubits and
``--shots`` shots per circuit, and applies
:func:`~gauge_simulation.mitigation.calibration_flip_correlations`
to every job with Holm's adjustment over the run, as ``analyse_run`` does.
Flip rates are drawn per job and qubit: P(1|0) uniform in [0.4 %, 2 %], P(0|1)
uniform in [1 %, 5 %]. In null runs every qubit flips independently, so the
fraction of runs with any pair flagged is the family-wise false-positive rate.
In power runs a common event also makes one pair read wrong together, in a
fraction epsilon of the shots of the all-|1> circuit of every job. The defaults
are the pilot's size (6-spin patch: 18 measured qubits, 3 jobs, 4000 shots).
Results are in ``docs/physics.md``, section 6. Nothing is submitted anywhere.
Exit status 0 on completion.
"""

from __future__ import annotations

import argparse
import sys
import time
from collections import Counter
from collections.abc import Sequence

import numpy as np

from gauge_simulation.mitigation import (
    calibration_flip_correlations,
    holm_adjusted,
)

P1_GIVEN_0 = (0.004, 0.02)
P0_GIVEN_1 = (0.01, 0.05)
CORRELATED_PAIR = (4, 9)


def counts_from_flips(flips: np.ndarray, prepared: str) -> dict[str, int]:
    """Qiskit-style counts of flip patterns (bit k reads qubit k, most significant first)."""

    bits = flips if prepared == "0" else 1 - flips
    return dict(Counter("".join(map(str, row[::-1])) for row in bits))


def simulate_run(
    rng: np.random.Generator,
    *,
    jobs: int,
    qubits: int,
    shots: int,
    epsilon: float = 0.0,
    pair: tuple[int, int] = CORRELATED_PAIR,
) -> tuple[np.ndarray, np.ndarray]:
    """Holm-adjusted p-values of one simulated run and the (qubit_a, qubit_b) of each test."""

    p_values, pairs = [], []
    for _ in range(jobs):
        flips = {}
        for prepared, (low, high) in (("0", P1_GIVEN_0), ("1", P0_GIVEN_1)):
            rates = rng.uniform(low, high, qubits)
            flips[prepared] = (rng.random((shots, qubits)) < rates).astype(np.int8)
        if epsilon > 0:
            together = rng.random(shots) < epsilon
            flips["1"][together, pair[0]] = 1
            flips["1"][together, pair[1]] = 1
        table = calibration_flip_correlations(
            counts_from_flips(flips["0"], "0"), counts_from_flips(flips["1"], "1"), range(qubits)
        )
        p_values.append(table["p_value"].to_numpy())
        pairs.append(table[["qubit_a", "qubit_b"]].to_numpy())
    return holm_adjusted(np.concatenate(p_values)), np.concatenate(pairs)


def _positive_int(text: str) -> int:
    value = int(text)
    if value < 1:
        raise argparse.ArgumentTypeError(f"expected a positive integer, got {text!r}")
    return value


def _rate(text: str) -> float:
    value = float(text)
    if not 0 < value < 1:
        raise argparse.ArgumentTypeError(f"expected a rate in (0, 1), got {text!r}")
    return value


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--qubits", type=_positive_int, default=18)
    parser.add_argument("--jobs", type=_positive_int, default=3)
    parser.add_argument("--shots", type=_positive_int, default=4000)
    parser.add_argument("--null-runs", type=_positive_int, help="Default 300.")
    parser.add_argument("--power-runs", type=_positive_int, help="Per rate; default 100.")
    parser.add_argument(
        "--epsilons", type=_rate, nargs="+", default=[0.001, 0.002, 0.003, 0.005]
    )
    parser.add_argument("--alpha", type=_rate, default=0.01, help="Flagging level (power).")
    parser.add_argument("--seed", type=int, default=2026)
    parser.add_argument(
        "--quick", action="store_true", help="Default to 60 null runs and 20 per rate."
    )
    args = parser.parse_args(argv)
    if args.qubits < max(CORRELATED_PAIR) + 1:
        parser.error(f"--qubits must be at least {max(CORRELATED_PAIR) + 1}.")
    args.null_runs = args.null_runs or (60 if args.quick else 300)
    args.power_runs = args.power_runs or (20 if args.quick else 100)
    return args


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    rng = np.random.default_rng(args.seed)
    size = {"jobs": args.jobs, "qubits": args.qubits, "shots": args.shots}
    tests = args.jobs * args.qubits * (args.qubits - 1)
    print(
        f"{args.jobs} jobs x {args.qubits} qubits x {args.shots} shots: {tests} tests per run "
        f"(2 preparations x pairs), seed {args.seed}"
    )

    start = time.perf_counter()
    minima = np.array([simulate_run(rng, **size)[0].min() for _ in range(args.null_runs)])
    per_run = (time.perf_counter() - start) / args.null_runs
    print(f"\nIndependent flips, {args.null_runs} runs ({per_run * 1e3:.0f} ms per run):")
    for alpha in (0.01, 0.05, 0.2):
        rate = float(np.mean(minima <= alpha))
        print(f"  family-wise false-positive rate at alpha = {alpha:<4}: {rate:.3f}")

    print(
        f"\nPair {CORRELATED_PAIR} read wrong together in a fraction epsilon of the all-|1> "
        f"shots of every job, {args.power_runs} runs per epsilon, flagged at {args.alpha}:"
    )
    for epsilon in args.epsilons:
        flagged_runs = only_pair = 0
        for _ in range(args.power_runs):
            adjusted, pairs = simulate_run(rng, epsilon=epsilon, **size)
            flagged = np.flatnonzero(adjusted <= args.alpha)
            if flagged.size:
                flagged_runs += 1
                only_pair += all(tuple(pairs[i]) == CORRELATED_PAIR for i in flagged)
        print(
            f"  epsilon = {epsilon:.4f}: flagged in {flagged_runs / args.power_runs:.0%} of runs, "
            f"that pair alone in {only_pair / args.power_runs:.0%}"
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
