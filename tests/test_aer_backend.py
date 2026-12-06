"""Exact Aer helpers: precision of the default simulator and the dynamic-bundle guard."""

from __future__ import annotations

import numpy as np
import pytest

from gauge_simulation.ancilla_resolved import ITEProtocol, TFIMSpec
from gauge_simulation.ancilla_resolved.backends import (
    default_simulator,
    exact_conditioned_energies,
    exact_probability_dict,
    probability_sweep,
)
from gauge_simulation.ancilla_resolved.circuits import build_tfim_circuit
from gauge_simulation.ancilla_resolved.heavy_hex import HoneycombEmbedding, build_heavy_hex_bundle
from gauge_simulation.ancilla_resolved.planted import native_class_probabilities, native_energy

RING4 = TFIMSpec.from_graph(4, [(0, 1), (1, 2), (2, 3), (0, 3)], name="ring")


def test_default_simulator_options() -> None:
    simulator = default_simulator()
    assert simulator.options.method == "matrix_product_state"
    assert simulator.options.chop_threshold == 1e-30
    assert default_simulator(10).num_qubits == simulator.num_qubits == 63
    assert default_simulator(66).num_qubits == 66


def test_exact_paths_match_closed_forms_where_aer_default_mps_does_not() -> None:
    """16-qubit generic 4-cycle circuit at beta = 2.

    With Aer's default MPS ``chop_threshold`` (1e-8) this energy is off by
    -2.6e-6; with :func:`default_simulator` it agrees to ~1e-12.
    """

    beta = 2.0
    bundle = build_tfim_circuit(RING4, ITEProtocol(beta=beta))
    energy = exact_conditioned_energies(bundle)["direct_unconditioned_energy"]
    assert energy == pytest.approx(native_energy(RING4, beta), abs=1e-9)
    classes = probability_sweep(RING4, [beta])["classes"].set_index("class_id")["probability"]
    expected = native_class_probabilities(RING4, beta).set_index("class_id")["probability"]
    np.testing.assert_allclose(classes.reindex(expected.index).to_numpy(), expected.to_numpy(), atol=1e-9)


def test_exact_probabilities_reject_mid_circuit_records() -> None:
    trajectory = build_tfim_circuit(
        TFIMSpec.rectangular(1, 2),
        ITEProtocol(beta=1.0, steps=2, architecture="measure_reset_trajectory"),
    )
    with pytest.raises(ValueError, match="mid-circuit measurement"):
        exact_probability_dict(trajectory)
    embedding = HoneycombEmbedding(
        spin_qubits=(0, 2),
        edges=((0, 1),),
        bond_ancillas=(1,),
        field_ancillas=(3, 4),
        field_reuse_bonds=(None, None),
        cycles=(),
    )
    heavy = build_heavy_hex_bundle(embedding, embedding.spec(), 1.0)
    with pytest.raises(ValueError, match="kind='heavy_hex'"):
        exact_conditioned_energies(heavy)
