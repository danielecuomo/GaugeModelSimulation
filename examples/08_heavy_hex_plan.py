"""Offline heavy-hex plan: honeycomb patches on the FakeFez snapshot.

Nothing here needs an account or the network, and nothing is submitted:
``FakeFez`` is a local snapshot of an IBM Heron device (coupling map and
calibration data). For 6 and 14 spins the script

1. places a honeycomb patch on the heavy-hex coupling graph, ranked by cycle
   rank and then by the snapshot's readout and two-qubit errors (spins on
   degree-3 qubits, bond ancillas on the bridges between them, field ancillas
   on free neighbours or on reused bond ancillas);
2. builds the native one-step circuit (measure_plus input, two CZ per bond,
   one CX per field) and checks the layout against the device;
3. transpiles it at optimisation level 1 with that layout and checks that no
   SWAP was inserted and that the layout was kept;
4. prints the planted one-step predictions at beta = 1 (closed forms from
   ``planted.py``): the energy and the cycle fluxes.

Couplings are gamma = eta = pi/4 with compiled bond signs +1, so every
effective bond sign is an independent +-1 with mean -tanh(beta*gamma) and a
hexagon flux has mean tanh(beta*gamma)**6. Runs in a few seconds.
"""

from __future__ import annotations

import math

import pandas as pd
from qiskit import transpile
from qiskit_ibm_runtime.fake_provider import FakeFez

from gauge_simulation.ancilla_resolved.circuits import add_final_measurements
from gauge_simulation.ancilla_resolved.heavy_hex import (
    HoneycombEmbedding,
    build_heavy_hex_bundle,
    check_layout_on_backend,
    embed_honeycomb,
    qubit_error_scores,
)
from gauge_simulation.ancilla_resolved.planted import cycle_flux_expectations, native_energy

BETA = 1.0
SPIN_COUNTS = (6, 14)
OPTIMIZATION_LEVEL = 1
SEED_TRANSPILER = 2026


def plan(backend, num_spins: int) -> tuple[HoneycombEmbedding, dict[str, object]]:
    """Embed, build, check and transpile one patch; return the table row."""

    embedding = embed_honeycomb(backend, num_spins, qubit_error=qubit_error_scores(backend))
    spec = embedding.spec()
    bundle = build_heavy_hex_bundle(embedding, spec, BETA)
    problems = check_layout_on_backend(bundle, backend)
    if problems:
        raise RuntimeError("The layout does not fit the device:\n" + "\n".join(problems))
    layout = list(bundle.physical_layout)
    compiled = transpile(
        add_final_measurements(bundle, "z"),
        backend=backend,
        initial_layout=layout,
        optimization_level=OPTIMIZATION_LEVEL,
        seed_transpiler=SEED_TRANSPILER,
    )
    ops = compiled.count_ops()
    if "swap" in ops or compiled.layout.final_index_layout(filter_ancillas=True) != layout:
        raise RuntimeError("The transpiler moved qubits: the patch is not SWAP-free.")
    two_qubit = compiled.num_nonlocal_gates()
    if two_qubit != embedding.num_two_qubit_gates:
        raise RuntimeError(
            f"Expected {embedding.num_two_qubit_gates} native two-qubit gates, got {two_qubit}."
        )
    fluxes = cycle_flux_expectations(spec, BETA)
    row = {
        "spins": embedding.num_spins,
        "bonds": embedding.num_bonds,
        "cycles": embedding.cycle_rank,
        "qubits": embedding.num_qubits,
        "reused": sum(bond is not None for bond in embedding.field_reuse_bonds),
        "native_2q": two_qubit,
        "depth": compiled.depth(),
        "depth_2q": compiled.depth(
            lambda item: len(item.qubits) == 2 and item.operation.name != "barrier"
        ),
        "resets": ops.get("reset", 0),
        "error_score": round(embedding.error_score, 3),
        "E_planted": round(native_energy(spec, BETA), 4),
        "flux_mean": round(float(fluxes.mean()), 4),
    }
    return embedding, row


def main() -> None:
    backend = FakeFez()
    rows = []
    hexagons_only = True
    for num_spins in SPIN_COUNTS:
        embedding, row = plan(backend, num_spins)
        rows.append(row)
        hexagons_only &= all(len(cycle) == 6 for cycle in embedding.cycles)
        print(f"{num_spins} spins on {backend.name}: spin qubits {list(embedding.spin_qubits)}")
        print(f"  bond ancillas  {list(embedding.bond_ancillas)}")
        print(
            f"  field qubits   {list(embedding.field_qubits)} "
            f"(logical {list(embedding.logical_field_qubits())})"
        )
    print()
    print(f"beta = {BETA}, transpiled at optimization_level={OPTIMIZATION_LEVEL}, no SWAPs:")
    print(pd.DataFrame(rows).to_string(index=False))
    if hexagons_only:
        print(
            f"\nEvery basis cycle is a hexagon, so each flux mean equals "
            f"tanh(beta*pi/4)**6 = {math.tanh(BETA * math.pi / 4) ** 6:.4f}."
        )


if __name__ == "__main__":
    main()
