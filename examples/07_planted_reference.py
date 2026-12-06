"""Planted one-step reference: closed forms, class law and the offline PlantedExecutor.

One ITE step from the maximally mixed input has closed-form statistics (the
derivation is in ``gauge_simulation/ancilla_resolved/planted.py``): every
effective bond sign is an independent +-1 with mean -tanh(beta*gamma_b), so the
gauge classes follow the Nishimori-line random-bond law, and every per-term
correlator is a product of tanh and sech factors. ``PlantedExecutor`` samples
counts from that law in the same register and key format as Qiskit, which lets
the analysis pipeline be dry-run with no simulator, account or device.
"""

from __future__ import annotations

import math

from gauge_simulation.ancilla_resolved import ITEProtocol, PlantedExecutor, TFIMSpec
from gauge_simulation.ancilla_resolved.circuits import build_tfim_circuit
from gauge_simulation.ancilla_resolved.planted import (
    native_class_probabilities,
    native_energy,
    nishimori_probability,
    per_term_predictions,
    planted_comparison,
)
from gauge_simulation.ancilla_resolved.topology import honeycomb_patch

BETA = 1.0
GAMMA = ETA = math.pi / 4


def main() -> None:
    lattice = honeycomb_patch("row2")  # 10 spins, 11 bonds, 2 hexagons
    spec = TFIMSpec.from_lattice(lattice, gamma=GAMMA, eta=ETA)
    terms = per_term_predictions(spec, BETA)
    print(f"{lattice.label}: per-term predictions at beta = {BETA}")
    print(terms[["term", "kind", "sites", "theta", "correlator", "expected"]].to_string(index=False))
    print(f"\nexact energy {native_energy(spec, BETA):.6f}")
    print(
        f"P(effective bond sign = -1) = {nishimori_probability(BETA, GAMMA):.4f} on every bond "
        "(Nishimori line)"
    )
    print(native_class_probabilities(spec, BETA)[["flux_label", "probability"]].to_string(index=False))

    bundle = build_tfim_circuit(spec, ITEProtocol(beta=BETA))
    executor = PlantedExecutor(shots=20000, seed=2026)
    counts = {basis: executor.run(bundle, basis).counts for basis in ("ancilla", "z", "x")}
    comparison = planted_comparison(bundle, counts["z"], counts["x"], counts["ancilla"])
    print("\nPlantedExecutor counts decoded by the analysis helpers (20000 shots per basis):")
    print(comparison.tail(4).to_string(index=False))
    print(f"largest |z| over {len(comparison)} quantities: {comparison['z_score'].abs().max():.2f}")


if __name__ == "__main__":
    main()
