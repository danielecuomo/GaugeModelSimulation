"""Validate heavy-hex one-step circuits against the planted closed forms (offline).

Usage (from the repository root)::

    python tools/validate_heavy_hex.py
    python tools/validate_heavy_hex.py --quick
    python tools/validate_heavy_hex.py --spins 6 14 --betas 1.0 --shots 4000
    python tools/validate_heavy_hex.py --output heavy_hex_validation.csv

For every (spins, beta) the script embeds a honeycomb patch on a fake IBM
device (FakeFez by default), builds the native heavy-hex bundle and samples
the ancilla, Z and X bases on Aer's matrix-product-state simulator
(``backends.default_simulator``: noiseless, chop_threshold 1e-30, qubit cap
raised for the 24-spin patches of about 65 qubits). It compares

* every per-term correlator, every cycle flux and the direct energy with
  ``planted.planted_comparison`` (z-scores);
* the gauge-class law decoded from each basis with
  ``planted.native_class_probabilities`` (chi-square p-value, sparse bins
  pooled, and the total-variation distance);
* the same quantities for counts drawn by ``PlantedExecutor`` (sampler check);

and, on the 6-spin patch, the generic logical circuit with the heavy-hex
circuit (direct energy and class-resolved energies). Nothing is submitted
anywhere. Exit status 1 if any |z| exceeds ``--z-max``, any chi-square
p-value is below ``--p-min``, or any of them is missing.
"""

from __future__ import annotations

import argparse
import sys
import time
import warnings

import numpy as np
import pandas as pd
from qiskit_aer import AerSimulator
from scipy.stats import chi2

from gauge_simulation import ITEProtocol, PlantedExecutor
from gauge_simulation.backends import default_simulator, sampled_counts
from gauge_simulation.circuits import build_tfim_circuit
from gauge_simulation.execution import decode_counts
from gauge_simulation.heavy_hex import (
    build_heavy_hex_bundle,
    embed_honeycomb,
    qubit_error_scores,
)
from gauge_simulation.measurements import (
    conditioned_energy_from_counts,
    direct_energy_from_counts,
)
from gauge_simulation.planted import (
    native_class_probabilities,
    planted_comparison,
)

BASES = ("ancilla", "z", "x")
DEFAULT_SHOTS = {6: 20000, 14: 10000, 24: 5000}
# Aer seeds shot k with seed_simulator + k: runs whose seeds differ by less than
# the shot count share samples, so every run gets its own block of seeds.
SEED_STRIDE = 1_000_000


def _fake_backend(name: str):
    from qiskit_ibm_runtime import fake_provider

    classes = {"fake_fez": "FakeFez", "fake_torino": "FakeTorino", "fake_sherbrooke": "FakeSherbrooke"}
    if name not in classes:
        raise ValueError(f"--backend must be one of {sorted(classes)}.")
    return getattr(fake_provider, classes[name])()


def class_law_check(bundle, counts, expected: pd.DataFrame) -> dict[str, float]:
    """Chi-square test (bins with expected count < 5 pooled) and TVD of the class law."""

    shots = sum(counts.values())
    measured = decode_counts(bundle, counts)["classes"].set_index("class_id")["probability"]
    probabilities = expected.set_index("class_id")["probability"]
    observed = np.array([measured.get(c, 0.0) for c in probabilities.index]) * shots
    predicted = probabilities.to_numpy() * shots
    dense = predicted >= 5
    obs = list(observed[dense])
    exp = list(predicted[dense])
    if (~dense).any():
        obs.append(observed[~dense].sum())
        exp.append(predicted[~dense].sum())
    obs_array, exp_array = np.array(obs), np.array(exp)
    statistic = float(np.sum((obs_array - exp_array) ** 2 / exp_array))
    dof = max(len(obs) - 1, 1)
    tvd = 0.5 * float(np.abs(observed - predicted).sum()) / shots
    return {"chi2": statistic, "dof": dof, "p_value": float(chi2.sf(statistic, dof)), "tvd": tvd}


def validate_patch(backend, num_spins: int, beta: float, shots: int, seed: int) -> list[dict]:
    embedding = embed_honeycomb(backend, num_spins, qubit_error=qubit_error_scores(backend))
    spec = embedding.spec()
    bundle = build_heavy_hex_bundle(embedding, spec, beta)
    simulator = default_simulator(bundle.circuit.num_qubits)
    expected_classes = native_class_probabilities(spec, beta)
    rows: list[dict] = []
    sources = {}
    start = time.time()
    sources["aer"] = {
        basis: sampled_counts(
            bundle, basis, shots=shots, seed=seed + SEED_STRIDE * i, backend=simulator
        )
        for i, basis in enumerate(BASES)
    }
    aer_seconds = time.time() - start
    executor = PlantedExecutor(shots=shots, seed=seed)
    sources["planted"] = {basis: executor.run(bundle, basis).counts for basis in BASES}
    for source, counts in sources.items():
        table = planted_comparison(bundle, counts["z"], counts["x"], counts["ancilla"])
        energy = table[table["quantity"] == "direct energy"].iloc[0]
        row = {
            "spins": num_spins,
            "beta": beta,
            "source": source,
            "shots": shots,
            "quantities": len(table),
            "max_abs_z": float(np.max(np.abs(table["z_score"].to_numpy()))),  # keeps NaN
            "E_expected": float(energy["expected"]),
            "E_measured": float(energy["measured"]),
            "E_stderr": float(energy["stderr"]),
        }
        for basis in BASES:
            check = class_law_check(bundle, counts[basis], expected_classes)
            row[f"p_{basis}"] = check["p_value"]
            row[f"tvd_{basis}"] = check["tvd"]
        row["seconds"] = aer_seconds if source == "aer" else 0.0
        rows.append(row)
    return rows


def compare_generic(backend, beta: float, shots: int, seed: int) -> dict:
    """Generic logical circuit vs heavy-hex circuit on the 6-spin patch (Z and X runs)."""

    embedding = embed_honeycomb(backend, 6, qubit_error=qubit_error_scores(backend))
    spec = embedding.spec()
    bundles = {
        "heavy": build_heavy_hex_bundle(embedding, spec, beta),
        "generic": build_tfim_circuit(spec, ITEProtocol(beta=beta)),
    }
    # The static generic circuit (24 qubits) is sampled from the statevector:
    # one evolution, then sampling, at least as fast as MPS for it.
    simulators = {"heavy": default_simulator(), "generic": AerSimulator(method="statevector")}
    runs = [(label, basis) for label in bundles for basis in ("z", "x")]
    counts = {
        (label, basis): sampled_counts(
            bundles[label], basis, shots=shots, seed=seed + SEED_STRIDE * k, backend=simulators[label]
        )
        for k, (label, basis) in enumerate(runs)
    }
    energies = {
        label: direct_energy_from_counts(bundle, counts[label, "z"], counts[label, "x"])
        for label, bundle in bundles.items()
    }
    (e_h, s_h), (e_g, s_g) = energies["heavy"], energies["generic"]
    classes = {
        label: conditioned_energy_from_counts(bundle, counts[label, "z"], counts[label, "x"])[
            "class_energies"
        ]
        for label, bundle in bundles.items()
    }
    merged = classes["heavy"].merge(
        classes["generic"], on="class_id", how="outer", suffixes=("_h", "_g")
    )
    z_scores = [(e_h - e_g) / np.hypot(s_h, s_g)]
    for row in merged.itertuples():
        # Each probability averages a Z and an X run, so it has 2 * shots samples.
        sigma_p = np.sqrt(row.probability_h * (1 - row.probability_h) / shots)
        z_scores.append((row.probability_h - row.probability_g) / sigma_p)
        z_scores.append(
            (row.energy_estimate_h - row.energy_estimate_g)
            / np.hypot(row.energy_stderr_h, row.energy_stderr_g)
        )
    return {
        "beta": beta,
        "E_heavy": e_h,
        "E_generic": e_g,
        "E_stderr": float(np.hypot(s_h, s_g)),
        "classes": len(merged),
        "max_abs_z": float(np.max(np.abs(z_scores))),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument("--backend", default="fake_fez")
    parser.add_argument(
        "--quick",
        action="store_true",
        help="smoke test: 6 spins, beta 1, 4000 shots per basis, 2000 generic shots",
    )
    parser.add_argument("--spins", type=int, nargs="+", default=None, help="default 6 14 24")
    parser.add_argument("--betas", type=float, nargs="+", default=None, help="default 0.5 1 1.5")
    parser.add_argument("--shots", type=int, default=None, help="shots per basis (default by size)")
    parser.add_argument("--generic-shots", type=int, default=None, help="default 5000")
    parser.add_argument("--seed", type=int, default=2026)
    parser.add_argument("--z-max", type=float, default=4.5)
    parser.add_argument("--p-min", type=float, default=1e-4)
    parser.add_argument("--output", default=None, help="optional CSV path for the patch table")
    args = parser.parse_args(argv)
    if any(shots is not None and shots < 1 for shots in (args.shots, args.generic_shots)):
        parser.error("--shots and --generic-shots must be positive.")
    args.spins = args.spins or ([6] if args.quick else [6, 14, 24])
    args.betas = args.betas or ([1.0] if args.quick else [0.5, 1.0, 1.5])
    args.generic_shots = args.generic_shots or (2000 if args.quick else 5000)
    if args.quick and args.shots is None:
        args.shots = 4000
    warnings.filterwarnings("ignore", category=DeprecationWarning)
    backend = _fake_backend(args.backend)
    pd.set_option("display.width", 200)

    # Every patch run and generic comparison gets its own block of seeds
    # (at most four Aer runs each), so no two samples share a shot seed.
    blocks = iter(range(10**6))

    def block_seed() -> int:
        return args.seed + 4 * SEED_STRIDE * next(blocks)

    rows = []
    for num_spins in args.spins:
        shots = args.shots or DEFAULT_SHOTS.get(num_spins, 5000)
        for beta in args.betas:
            aer, planted = validate_patch(backend, num_spins, beta, shots, block_seed())
            rows.extend((aer, planted))
            print(
                f"{num_spins:3d} spins, beta={beta:g}, {shots} shots/basis: max|z| aer "
                f"{aer['max_abs_z']:.2f} ({aer['seconds']:.0f} s), planted {planted['max_abs_z']:.2f}",
                flush=True,
            )
    patches = pd.DataFrame(rows)
    print("\nPatch checks against the planted closed forms:")
    print(patches.to_string(index=False, float_format=lambda v: f"{v:.4g}"), flush=True)

    generic = pd.DataFrame(
        [compare_generic(backend, beta, args.generic_shots, block_seed()) for beta in args.betas]
    )
    print("\nGeneric vs heavy-hex circuit (6-spin patch):")
    print(generic.to_string(index=False, float_format=lambda v: f"{v:.4g}"), flush=True)
    if args.output:
        patches.to_csv(args.output, index=False)

    p_columns = [f"p_{basis}" for basis in BASES]
    # A missing value (NaN) stays in np.max and np.min, and fails both comparisons.
    worst_z = np.max([*patches["max_abs_z"], *generic["max_abs_z"]])
    worst_p = np.min(patches[p_columns].to_numpy())
    ok = worst_z <= args.z_max and worst_p >= args.p_min
    print(
        f"\n{'PASS' if ok else 'FAIL'}: worst |z| = {worst_z:.2f} (limit {args.z_max}), "
        f"smallest chi-square p = {worst_p:.3g} (limit {args.p_min})."
    )
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
