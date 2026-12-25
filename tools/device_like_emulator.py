"""Input dependence of the one-step estimators on a device-like emulator, raw and readout-mitigated.

Usage (from the repository root)::

    python tools/device_like_emulator.py                    # 20000 shots/basis, ~3 min
    python tools/device_like_emulator.py --quick            # 4000 shots, 4 inputs, ~1 min
    python tools/device_like_emulator.py --no-idle-noise    # Aer gate errors + asymmetric readout only
    python tools/device_like_emulator.py --scheduling asap  # idle time as soon as possible
    python tools/device_like_emulator.py --gate-order compact  # no barriers, fewest CZ layers
    python tools/device_like_emulator.py --terms --output emulator.csv

A honeycomb patch is placed on a fake IBM device (FakeFez by default) with the
calibration-aware embedding of the pilot, and the pilot circuit (pinned gate
order; ``--gate-order compact`` for the other) is run for every input of the
list below in the z and x bases on
:class:`~gauge_simulation.backends.DeviceLikeEmulator`: Aer's
``NoiseModel.from_backend`` gate errors, the asymmetric readout errors the
device publishes, and thermal relaxation of idle qubits in an ALAP schedule
(ASAP with ``--scheduling asap``).
Inputs: ``measure_plus`` (fresh random input per shot), ``zero``, basis input
all ones, the control file's ``100100`` and ``--random-inputs`` random basis
strings. For each input the direct energy is computed raw and readout-mitigated
(:class:`~gauge_simulation.mitigation.ReadoutMitigator`, with
the errors the emulator applies), and a chi-square across inputs tests whether
the energies agree. By gauge covariance an ideal or Pauli-noise circuit gives
every input the same gauge-invariant statistics; asymmetric readout and
amplitude damping do not (``docs/physics.md``, section 5). Nothing is
submitted anywhere. Exit status 0 on completion.
"""

from __future__ import annotations

import argparse
import sys
import time
import warnings
from dataclasses import dataclass
from math import inf

import numpy as np
import pandas as pd
from scipy.stats import chi2

from gauge_simulation.backends import DeviceLikeEmulator
from gauge_simulation.executors.base import basis_seed
from gauge_simulation.executors.ibm import IBMRuntimeExecutor, fake_backend
from gauge_simulation.heavy_hex import (
    build_heavy_hex_bundle,
    embed_honeycomb,
    qubit_error_scores,
)
from gauge_simulation.mitigation import ReadoutMitigator
from gauge_simulation.planted import native_energy

BASES = ("z", "x")
CONTROL_BITS = (1, 0, 0, 1, 0, 0)  # tools/configs/pilot_heavy_hex_fez_static_control.json


@dataclass(frozen=True)
class InputResult:
    """Raw and mitigated direct energy of one input, with the per-term table."""

    label: str
    raw: tuple[float, float]
    mitigated: tuple[float, float]
    table: pd.DataFrame


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--backend", default="fake_fez", help="fake IBM device (default fake_fez)")
    parser.add_argument("--spins", type=int, default=6, help="honeycomb patch size (default 6)")
    parser.add_argument("--beta", type=float, default=1.0, help="inverse temperature (default 1.0)")
    parser.add_argument("--shots", type=int, help="shots per basis and input (default 20000)")
    parser.add_argument("--random-inputs", type=int, help="random basis strings (default 2)")
    parser.add_argument("--seed", type=int, default=5000, help="simulator seed of the first input")
    parser.add_argument("--input-seed", type=int, default=11, help="seed of the random basis strings")
    parser.add_argument("--no-idle-noise", action="store_true", help="no idle relaxation")
    parser.add_argument(
        "--scheduling",
        choices=("alap", "asap"),
        default="alap",
        help="placement of idle time: as late (default) or as soon as possible",
    )
    parser.add_argument(
        "--gate-order",
        choices=("pinned", "compact"),
        default="pinned",
        help="heavy-hex gate order (default pinned; compact: fewest CZ layers, no barriers)",
    )
    parser.add_argument(
        "--quick", action="store_true", help="default to 4000 shots and no random inputs"
    )
    parser.add_argument("--terms", action="store_true", help="print per-term ratios")
    parser.add_argument("--output", help="write one CSV row per input and estimator")
    args = parser.parse_args(argv)
    if args.shots is None:
        args.shots = 4000 if args.quick else 20000
    if args.random_inputs is None:
        args.random_inputs = 0 if args.quick else 2
    if args.shots <= 0 or args.random_inputs < 0 or args.spins <= 0 or not 0 < args.beta < inf:
        parser.error(
            "--shots, --spins and --beta must be positive and finite, --random-inputs non-negative."
        )
    return args


def input_list(num_spins: int, random_inputs: int, seed: int) -> list[tuple[str, tuple[int, ...] | None]]:
    inputs: list[tuple[str, tuple[int, ...] | None]] = [
        ("measure_plus", None),
        ("zero", None),
        ("basis", (1,) * num_spins),
    ]
    if num_spins == len(CONTROL_BITS):
        inputs.append(("basis", CONTROL_BITS))
    rng = np.random.default_rng(seed)
    inputs += [
        ("basis", tuple(int(bit) for bit in rng.integers(0, 2, num_spins)))
        for _ in range(random_inputs)
    ]
    return inputs


def weighted_chi2(values: np.ndarray, errors: np.ndarray) -> tuple[float, float, float]:
    """Inverse-variance mean, chi-square about it, and its p-value (len - 1 dof)."""

    weights = 1.0 / errors**2
    mean = float((weights * values).sum() / weights.sum())
    statistic = float((((values - mean) / errors) ** 2).sum())
    dof = len(values) - 1
    return mean, statistic, float(chi2.sf(statistic, dof)) if dof > 0 else float("nan")


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    warnings.filterwarnings("ignore", category=DeprecationWarning)
    started = time.time()
    device = fake_backend(args.backend)
    embedding = embed_honeycomb(device, args.spins, qubit_error=qubit_error_scores(device))
    spec = embedding.spec()
    emulator = DeviceLikeEmulator(
        device, idle_noise=not args.no_idle_noise, scheduling=args.scheduling
    )
    readout = emulator.readout_errors.restricted(embedding.physical_qubits)
    compiler = IBMRuntimeExecutor(
        backend=device, shots=args.shots, optimization_level=1, seed_transpiler=2026
    )
    exact = native_energy(spec, args.beta)
    print(
        f"{emulator.name}: idle noise {emulator.idle_noise} ({emulator.scheduling.upper()}); "
        f"{args.gate_order} gate order; {args.spins}-spin patch on "
        f"{embedding.spin_qubits}; beta {args.beta}; exact E {exact:+.4f}; "
        f"{args.shots} shots per basis"
    )
    target = device.target
    for qubit in embedding.spin_qubits:
        t1 = target.qubit_properties[qubit].t1
        t1_text = "unknown" if t1 is None else f"{t1 * 1e6:.0f} us"
        print(
            f"  spin qubit {qubit:3d}: P(1|0) {readout.p1_given_0[qubit]:.4f}  "
            f"P(0|1) {readout.p0_given_1[qubit]:.4f}  T1 {t1_text}"
        )

    results: list[InputResult] = []
    for index, (mode, bits) in enumerate(input_list(args.spins, args.random_inputs, args.input_seed)):
        bundle = build_heavy_hex_bundle(
            embedding, spec, args.beta, input_strategy=mode, basis_bits=bits,
            gate_order=args.gate_order,
        )
        counts: dict[str, dict[str, int]] = {}
        circuits = {}
        for basis in BASES:
            plan = compiler.compile(bundle, basis)
            if plan.problems:
                raise RuntimeError(f"Layout problems for {mode} {basis}: {plan.problems}")
            circuits[basis] = plan.transpiled_circuit
            job = emulator.run(
                plan.transpiled_circuit,
                shots=args.shots,
                seed_simulator=basis_seed(args.seed + index, basis),
            )
            counts[basis] = {str(key): int(value) for key, value in job.result().get_counts(0).items()}
        mitigator = ReadoutMitigator(bundle, readout, circuits)
        raw = mitigator.direct_energy(counts["z"], counts["x"], mitigate=False)
        mitigated = mitigator.direct_energy(counts["z"], counts["x"])
        label = mode if bits is None else f"basis {''.join(map(str, bits))}"
        results.append(
            InputResult(label, raw, mitigated, mitigator.comparison(counts["z"], counts["x"]))
        )
        print(
            f"[{time.time() - started:5.0f} s] {label:16s} raw E = {raw[0]:+.4f} ± {raw[1]:.4f} "
            f"(ratio {raw[0] / exact:.4f})   mitigated E = {mitigated[0]:+.4f} ± "
            f"{mitigated[1]:.4f} (ratio {mitigated[0] / exact:.4f})",
            flush=True,
        )

    rows = []
    for name in ("raw", "mitigated"):
        values = np.array([getattr(result, name)[0] for result in results])
        errors = np.array([getattr(result, name)[1] for result in results])
        mean, statistic, p_value = weighted_chi2(values, errors)
        print(
            f"{name:9s}: weighted mean {mean:+.4f} (ratio {mean / exact:.4f}); spread "
            f"{values.min():+.4f} .. {values.max():+.4f}; chi2 {statistic:.1f} on "
            f"{len(values) - 1} dof, p = {p_value:.3g}"
        )
        for result in results:
            value, error = getattr(result, name)
            rows.append(
                {"input": result.label, "estimator": name, "energy": value, "stderr": error,
                 "exact": exact, "ratio": value / exact, "idle_noise": emulator.idle_noise,
                 "shots": args.shots, "backend": emulator.name, "beta": args.beta}
            )
    if args.terms:
        print("\nper-term ratios measured / exact (raw, then mitigated):")
        for result in results:
            terms = result.table[result.table["quantity"].str.startswith("term")]
            raw_ratio = (terms["raw"] / terms["expected"]).round(3).tolist()
            mitigated_ratio = (terms["mitigated"] / terms["expected"]).round(3).tolist()
            print(f"  {result.label:16s} raw {raw_ratio}")
            print(f"  {'':16s} mit {mitigated_ratio}")
    if args.output:
        pd.DataFrame(rows).to_csv(args.output, index=False)
        print(f"wrote {args.output}")
    print(f"total {time.time() - started:.0f} s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
