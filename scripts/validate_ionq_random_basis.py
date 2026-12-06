"""Validate IonQ random-basis inputs against the purification input, offline.

Runs the IonQ executor with Aer standing in for the backend (no network, no
credentials) and compares the random-basis estimate with

* the exact purification reference (``exact_conditioned_energies``, Aer MPS), and
* a sampled purification run (``AerExecutor``).

PROJECT_CONTEXT section 4.3 quotes, for 2x3 open, gamma = eta = pi/4:
"energy -4.9812 (random basis) vs -4.9750 (purification), 19 qubits instead
of 25".  The exact one-step purification energy is -4.9754 at beta = 0.9,
which identifies the setting.  The exact reference takes ~40 s for 2x3.

Example (log the output; takes a few minutes)::

    python scripts/validate_ionq_random_basis.py --rows 2 --cols 3 --beta 0.9 \
        --shots 20000 --instances 32 --output validation.json
"""

from __future__ import annotations

import argparse
import json
from math import sqrt
from pathlib import Path
import time

import numpy as np
from qiskit_aer import AerSimulator

from gauge_simulation.ancilla_resolved import ITEProtocol, TFIMSpec
from gauge_simulation.ancilla_resolved.backends import exact_conditioned_energies
from gauge_simulation.ancilla_resolved.circuits import build_tfim_circuit
from gauge_simulation.ancilla_resolved.executors import AerExecutor, IonQExecutor
from gauge_simulation.ancilla_resolved.measurements import (
    conditioned_energy_from_counts,
    joint_count_table,
)


def direct_energy(bundle, z_counts, x_counts) -> tuple[float, float]:
    """Direct energy estimate and its standard error from paired Z/X counts."""

    total, variance = 0.0, 0.0
    for basis, counts in (("z", z_counts), ("x", x_counts)):
        table = joint_count_table(bundle, counts, basis)
        weights = table["count"].to_numpy(dtype=float)
        values = table["energy_sample"].to_numpy(dtype=float)
        n = weights.sum()
        mean = float(np.sum(weights * values) / n)
        total += mean
        variance += float(np.sum(weights * (values - mean) ** 2) / (n - 1)) / n
    return total, sqrt(variance)


def class_rows(result) -> list[dict[str, object]]:
    table = result["class_energies"]
    columns = [
        name
        for name in ("class_id", "flux_label", "probability", "energy_estimate", "energy_stderr")
        if name in table
    ]
    return json.loads(table[columns].to_json(orient="records"))


def main(argv: list[str] | None = None) -> dict[str, object]:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--rows", type=int, default=2)
    parser.add_argument("--cols", type=int, default=3)
    parser.add_argument("--beta", type=float, default=0.9)
    parser.add_argument("--shots", type=int, default=20000, help="Shots per basis for each method.")
    parser.add_argument("--instances", type=int, default=32)
    parser.add_argument("--seed", type=int, default=2026)
    parser.add_argument("--skip-exact", action="store_true", help="Skip the exact MPS reference.")
    parser.add_argument("--skip-purification-sampling", action="store_true")
    parser.add_argument("--output", type=Path, default=None, help="Write the summary as JSON.")
    args = parser.parse_args(argv)

    spec = TFIMSpec.rectangular(args.rows, args.cols)
    bundle = build_tfim_circuit(spec, ITEProtocol(beta=args.beta))
    summary: dict[str, object] = {
        "lattice": f"{args.rows}x{args.cols}",
        "beta": args.beta,
        "shots_per_basis": args.shots,
        "instances": args.instances,
        "seed": args.seed,
    }
    print(f"2x3-style validation: {summary}", flush=True)

    plan_random = IonQExecutor(
        "simulator", shots=args.shots, input_instances=args.instances, seed=args.seed
    ).compile(bundle, "z")
    plan_purification = IonQExecutor(
        "simulator", shots=args.shots, mixed_input="purification"
    ).compile(bundle, "z")
    summary["resources"] = {
        "random_basis": {
            "qubits": plan_random.num_qubits,
            "two_qubit_gates": max(plan_random.two_qubit_gates_per_instance),
        },
        "purification": {
            "qubits": plan_purification.num_qubits,
            "two_qubit_gates": plan_purification.two_qubit_gates_per_instance[0],
        },
    }
    print(f"resources (generic all-to-all CNOT count): {summary['resources']}", flush=True)

    if not args.skip_exact:
        start = time.time()
        exact = exact_conditioned_energies(bundle)
        summary["exact_purification"] = {
            "direct_energy": exact["direct_unconditioned_energy"],
            "classes": class_rows(exact),
            "seconds": round(time.time() - start, 1),
        }
        print(
            f"exact purification energy: {exact['direct_unconditioned_energy']:.4f} "
            f"({time.time() - start:.1f}s)",
            flush=True,
        )

    start = time.time()
    executor = IonQExecutor(
        AerSimulator(), shots=args.shots, input_instances=args.instances, seed=args.seed
    )
    z_run, x_run = executor.run(bundle, "z"), executor.run(bundle, "x")
    energy, sigma = direct_energy(bundle, z_run.counts, x_run.counts)
    summary["random_basis"] = {
        "direct_energy": energy,
        "stderr": sigma,
        "qubits": z_run.measured_circuit.num_qubits,
        "classes": class_rows(conditioned_energy_from_counts(bundle, z_run.counts, x_run.counts)),
        "seconds": round(time.time() - start, 1),
    }
    print(
        f"random-basis ({args.instances} instances, Aer stand-in): {energy:.4f} +- {sigma:.4f} "
        f"({time.time() - start:.1f}s)",
        flush=True,
    )

    if not args.skip_purification_sampling:
        start = time.time()
        reference = AerExecutor(shots=args.shots, seed=args.seed + 1)
        z_ref, x_ref = reference.run(bundle, "z"), reference.run(bundle, "x")
        ref_energy, ref_sigma = direct_energy(bundle, z_ref.counts, x_ref.counts)
        summary["sampled_purification"] = {
            "direct_energy": ref_energy,
            "stderr": ref_sigma,
            "qubits": bundle.circuit.num_qubits,
            "seconds": round(time.time() - start, 1),
        }
        print(
            f"sampled purification (Aer): {ref_energy:.4f} +- {ref_sigma:.4f} "
            f"({time.time() - start:.1f}s)",
            flush=True,
        )
        combined = sqrt(sigma**2 + ref_sigma**2)
        summary["random_vs_sampled_purification_sigma"] = (energy - ref_energy) / combined
        print(
            f"random-basis - sampled purification = {energy - ref_energy:+.4f} "
            f"({(energy - ref_energy) / combined:+.2f} combined sigma)",
            flush=True,
        )

    if "exact_purification" in summary:
        exact_energy = summary["exact_purification"]["direct_energy"]
        summary["random_vs_exact_sigma"] = (energy - exact_energy) / sigma
        deviation = energy - exact_energy
        print(
            f"random-basis - exact = {deviation:+.4f} ({deviation / sigma:+.2f} sigma)",
            flush=True,
        )

    print("section 4.3 quoted: random basis -4.9812 vs purification -4.9750 (2x3)", flush=True)
    if args.output is not None:
        args.output.write_text(
            json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
        )
        print(f"wrote {args.output}", flush=True)
    return summary


if __name__ == "__main__":
    main()
