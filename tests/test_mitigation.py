"""Readout-error mitigation: data sources, bit-to-qubit maps and exact unbiasedness."""

from __future__ import annotations

import copy
from itertools import combinations
import json
import pickle
from types import SimpleNamespace
import warnings

import numpy as np
import pytest
from qiskit import QuantumCircuit
from qiskit.transpiler import InstructionProperties

from gauge_simulation import ITEProtocol, TFIMSpec, planted
from gauge_simulation.backends import exact_probability_dict
from gauge_simulation.circuits import add_final_measurements, build_tfim_circuit
from gauge_simulation.execution import decode_counts
from gauge_simulation.executors.ibm import calibration_snapshot, fake_backend
from gauge_simulation.heavy_hex import build_heavy_hex_bundle, embed_honeycomb
from gauge_simulation.measurements import (
    _weighted_mean_and_stderr,
    cycle_fluxes_from_counts,
    direct_energy_from_counts,
    term_correlators_from_counts,
)
from gauge_simulation.mitigation import (
    ReadoutErrors,
    ReadoutMitigator,
    is_simulated_backend_name,
    measured_qubits,
)
from gauge_simulation.protocols import ARCHITECTURES

FEZ = fake_backend("fake_fez")
EMBEDDING = embed_honeycomb(FEZ, 6)
# FakeFez snapshot, qubit 21: prob_meas1_prep0 = 0.00048828125, prob_meas0_prep1 = 0.01318359375.
Q21 = (0.00048828125, 0.01318359375)


def _noisy_counts(
    probabilities: dict[int, float],
    bit_qubits: tuple[int, ...],
    readout: ReadoutErrors,
) -> dict[str, float]:
    """Apply independent per-bit assignment errors exactly to an outcome distribution."""

    size = len(bit_qubits)
    vector = np.zeros(2**size)
    for index, probability in probabilities.items():
        vector[int(index)] = probability
    tensor = vector.reshape((2,) * size)  # axis 0 = most significant bit
    for clbit, qubit in enumerate(bit_qubits):
        e0, e1 = readout.p1_given_0[qubit], readout.p0_given_1[qubit]
        confusion = np.array([[1 - e0, e1], [e0, 1 - e1]])  # rows: read, columns: true
        axis = size - 1 - clbit
        tensor = np.moveaxis(np.tensordot(confusion, tensor, axes=([1], [axis])), 0, axis)
    vector = tensor.reshape(-1)
    return {format(i, f"0{size}b"): float(p) for i, p in enumerate(vector) if p > 0}


def _asymmetric_errors(qubits) -> ReadoutErrors:
    qubits = sorted(set(qubits))
    return ReadoutErrors(
        {q: 0.004 + 0.003 * (k % 5) for k, q in enumerate(qubits)},
        {q: 0.02 + 0.01 * (k % 4) for k, q in enumerate(qubits)},
        source="test",
    )


def test_readout_errors_validation_round_trip_and_symmetrisation() -> None:
    errors = ReadoutErrors({3: 0.01, 5: 0.02}, {3: 0.03, 5: 0.04}, source="unit")
    assert errors.qubits == (3, 5)
    assert errors.scale(3) == pytest.approx(0.96) and errors.offset(3) == pytest.approx(0.02)
    assert ReadoutErrors.from_dict(json.loads(json.dumps(errors.to_dict()))) == errors
    assert errors.symmetrized().p1_given_0[5] == pytest.approx(0.03)
    assert errors.restricted([5]).qubits == (5,)
    assert copy.deepcopy(errors) is errors and copy.copy(errors) is errors  # immutable
    assert pickle.loads(pickle.dumps(errors)) == errors
    with pytest.raises(KeyError, match="qubit 4"):
        errors.scale(4)
    with pytest.raises(ValueError, match="same qubits"):
        ReadoutErrors({1: 0.01}, {2: 0.01})
    with pytest.raises(ValueError, match=r"\[0, 0.5\)"):
        ReadoutErrors({1: 0.6}, {1: 0.01})


def test_errors_from_fake_backend_noise_model_and_snapshot() -> None:
    from qiskit_aer.noise import NoiseModel

    asymmetric = ReadoutErrors.from_backend(FEZ, [21, 23])
    assert (asymmetric.p1_given_0[21], asymmetric.p0_given_1[21]) == pytest.approx(Q21)
    symmetric = ReadoutErrors.from_backend(FEZ, [21], asymmetric=False)
    assert symmetric.p1_given_0[21] == symmetric.p0_given_1[21] == pytest.approx(0.0068359375)
    # Aer's device noise models use the symmetric target error (FakeFez: ~5 s to build,
    # so a 7-qubit device stands in).
    small = fake_backend("fake_jakarta")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        model = NoiseModel.from_backend(small)
    from_model = ReadoutErrors.from_noise_model(model)
    assert from_model == ReadoutErrors(
        ReadoutErrors.from_backend(small, asymmetric=False).p1_given_0,
        ReadoutErrors.from_backend(small, asymmetric=False).p0_given_1,
        source="Aer noise model",
    )
    published = ReadoutErrors.from_backend(small)
    assert any(published.p1_given_0[q] != published.p0_given_1[q] for q in published.qubits)

    snapshot = calibration_snapshot(FEZ, [21, 23])
    row = next(r for r in snapshot["qubits"] if r["qubit"] == 21)
    assert (row["prob_meas1_prep0"], row["prob_meas0_prep1"]) == pytest.approx(Q21)
    # Fake backend: its local simulation is symmetric, so auto mode uses readout_error.
    auto = ReadoutErrors.from_calibration_snapshot(snapshot)
    assert auto.p1_given_0[21] == auto.p0_given_1[21] == pytest.approx(row["readout_error"])
    device = ReadoutErrors.from_calibration_snapshot({**snapshot, "backend": "ibm_fez"})
    assert (device.p1_given_0[21], device.p0_given_1[21]) == pytest.approx(Q21)
    assert is_simulated_backend_name("aer_simulator_from(fake_fez)")
    assert not is_simulated_backend_name("ibm_fez")


def test_a_published_nan_is_not_a_readout_error() -> None:
    backend = fake_backend("fake_manila")
    published = {"prob_meas1_prep0": (float("nan"), None), "prob_meas0_prep1": (0.03, None)}
    backend.properties = lambda: SimpleNamespace(qubit_property=lambda qubit, name: published[name])
    symmetric = ReadoutErrors.from_backend(backend, asymmetric=False)
    assert ReadoutErrors.from_backend(backend).p0_given_1 == symmetric.p0_given_1
    backend.target.update_instruction_properties(
        "measure", (2,), InstructionProperties(error=float("nan"))
    )
    assert ReadoutErrors.from_backend(backend).qubits == (0, 1, 3, 4)
    with pytest.raises(ValueError, match=r"publishes no readout error for qubits \[2\]"):
        ReadoutErrors.from_backend(backend, [1, 2])


def test_the_standard_error_needs_two_shots() -> None:
    """Weights that are probabilities do not tell the number of shots either."""

    values = np.array([1.0, -1.0, 1.0])
    counts = np.array([5, 3, 2])
    mean, stderr = _weighted_mean_and_stderr(values, counts)
    assert mean == pytest.approx(0.4)
    assert stderr == pytest.approx(np.std(np.repeat(values, counts), ddof=1) / np.sqrt(10))
    for weights in (np.array([0, 1, 0]), counts / 10, counts / 10 * (1 + 1e-15)):
        mean, stderr = _weighted_mean_and_stderr(values, weights)
        assert mean == pytest.approx(np.average(values, weights=weights)) and np.isnan(stderr)


def test_measured_qubits_follow_the_last_write() -> None:
    spec = EMBEDDING.spec()
    bundle = build_heavy_hex_bundle(EMBEDDING, spec, 1.0)  # measure_plus: scratch writes first
    measured = add_final_measurements(bundle, "z")
    logical = measured_qubits(measured)
    record = bundle.layout.record_qubits
    assert logical[: len(record)] == record
    assert logical[len(record) :] == bundle.layout.system_qubits
    physical = measured_qubits(measured, bundle.physical_layout)
    assert physical[len(record) :] == EMBEDDING.spin_qubits
    with pytest.raises(ValueError, match="never measured"):
        measured_qubits(QuantumCircuit(1, 1))


def test_mitigation_is_exact_on_the_static_heavy_hex_patch() -> None:
    beta = 1.3
    spec = EMBEDDING.spec()
    bundle = build_heavy_hex_bundle(
        EMBEDDING, spec, beta, input_strategy="basis", basis_bits=(1, 0, 0, 1, 0, 0)
    )
    readout = _asymmetric_errors(bundle.physical_layout)
    mitigator = ReadoutMitigator(bundle, readout)
    noisy = {
        basis: _noisy_counts(
            exact_probability_dict(bundle, basis), mitigator.bit_qubits(basis), readout
        )
        for basis in ("ancilla", "z", "x")
    }
    table = mitigator.comparison(noisy["z"], noisy["x"], noisy["ancilla"])
    np.testing.assert_allclose(table["mitigated"], table["expected"], atol=1e-9)
    assert (table["raw"] - table["expected"]).abs().max() > 1e-2  # the errors do bias raw data
    classes = mitigator.class_probabilities(noisy["ancilla"])
    expected = planted.native_class_probabilities(spec, beta)
    np.testing.assert_allclose(classes["probability"], expected["probability"], atol=1e-9)
    raw = mitigator.class_probabilities(noisy["ancilla"], mitigate=False)
    assert np.abs(raw["probability"] - expected["probability"]).max() > 1e-3


def test_mitigation_is_exact_on_a_generic_bundle_without_layout() -> None:
    spec = TFIMSpec.from_graph(4, [(0, 1), (1, 2), (2, 3), (0, 3)], name="ring")
    bundle = build_tfim_circuit(spec, ITEProtocol(beta=1.1))
    readout = _asymmetric_errors(range(bundle.circuit.num_qubits))
    mitigator = ReadoutMitigator(bundle, readout)
    noisy = {
        basis: _noisy_counts(
            exact_probability_dict(bundle, basis), mitigator.bit_qubits(basis), readout
        )
        for basis in ("z", "x")
    }
    energy, _ = mitigator.direct_energy(noisy["z"], noisy["x"])
    assert energy == pytest.approx(planted.native_energy(spec, 1.1), abs=1e-9)
    raw_energy, _ = mitigator.direct_energy(noisy["z"], noisy["x"], mitigate=False)
    assert abs(raw_energy - energy) > 1e-2
    fluxes = mitigator.cycle_fluxes(noisy["z"], "z")["measured"].to_numpy()
    np.testing.assert_allclose(fluxes, planted.cycle_flux_expectations(spec, 1.1), atol=1e-9)


def _random_counts(bundle, basis: str) -> dict[str, int]:
    """Some outcomes of the ``basis`` run with random counts (they need not be physical)."""

    rng = np.random.default_rng(["ancilla", "z", "x"].index(basis))
    bits = add_final_measurements(bundle, basis).num_clbits
    keys = {format(int(value), f"0{bits}b") for value in rng.integers(2**bits, size=40)}
    return {key: int(rng.integers(1, 30)) for key in sorted(keys)}


def _assert_estimates_match_the_raw_ones(mitigator, noisy, counts) -> None:
    """Every mitigated estimate of ``noisy`` is the raw estimate of ``counts``."""

    bundle = mitigator.bundle
    energy, _ = mitigator.direct_energy(noisy["z"], noisy["x"])
    assert energy == pytest.approx(direct_energy_from_counts(bundle, counts["z"], counts["x"])[0])
    np.testing.assert_allclose(
        mitigator.term_correlators(noisy["z"], noisy["x"])["measured"],
        term_correlators_from_counts(bundle, counts["z"], counts["x"])["measured"],
        atol=1e-9,
    )
    for basis in ("ancilla", "z"):
        np.testing.assert_allclose(
            mitigator.cycle_fluxes(noisy[basis], basis)["measured"],
            cycle_fluxes_from_counts(bundle, counts[basis], basis)["measured"],
            atol=1e-9,
        )


# A triangle has one cycle, so it has every kind of estimate.
TRIANGLE = TFIMSpec.from_graph(
    3,
    [(0, 1), (1, 2), (0, 2)],
    gamma=(0.5, 0.8, 1.1),
    eta=(0.3, 0.7, 0.9),
    compiled_bond_signs=(1, -1, 1),
)


@pytest.mark.parametrize("steps", [1, 2, 3])
@pytest.mark.parametrize("architecture", sorted(ARCHITECTURES))
def test_without_readout_errors_mitigated_and_raw_estimates_agree(architecture, steps) -> None:
    """Both use the record of the last step, for every architecture and number of steps."""

    bundle = build_tfim_circuit(
        TRIANGLE, ITEProtocol(beta=1.5, steps=steps, architecture=architecture)
    )
    perfect = ReadoutErrors.symmetric({q: 0.0 for q in range(bundle.circuit.num_qubits)})
    mitigator = ReadoutMitigator(bundle, perfect)
    counts = {basis: _random_counts(bundle, basis) for basis in ("ancilla", "z", "x")}
    _assert_estimates_match_the_raw_ones(mitigator, counts, counts)
    classes = decode_counts(bundle, counts["ancilla"])["classes"]
    assert len(classes) == 2
    np.testing.assert_allclose(
        mitigator.class_probabilities(counts["ancilla"])["probability"], classes["probability"]
    )
    table = mitigator.comparison(counts["z"], counts["x"], counts["ancilla"])
    np.testing.assert_allclose(table["mitigated"], table["raw"])
    # The exact values are known for one step only.
    assert table["expected"].notna().all() if steps == 1 else table["expected"].isna().all()
    assert table["z_score"].isna().all() or steps == 1


def test_mitigation_is_exact_for_a_trajectory_of_two_steps() -> None:
    bundle = build_tfim_circuit(
        TRIANGLE, ITEProtocol(beta=1.5, steps=2, architecture="fresh_trajectory")
    )
    readout = _asymmetric_errors(range(bundle.circuit.num_qubits))
    mitigator = ReadoutMitigator(bundle, readout)
    counts = {basis: _random_counts(bundle, basis) for basis in ("ancilla", "z", "x")}
    noisy = {
        basis: _noisy_counts(
            {int(key, 2): count for key, count in table.items()},
            mitigator.bit_qubits(basis),
            readout,
        )
        for basis, table in counts.items()
    }
    _assert_estimates_match_the_raw_ones(mitigator, noisy, counts)
    raw, _ = mitigator.direct_energy(noisy["z"], noisy["x"], mitigate=False)
    assert abs(raw - direct_energy_from_counts(bundle, counts["z"], counts["x"])[0]) > 1e-2


def test_fluxes_are_mitigated_on_patches_with_many_cycles() -> None:
    """15 independent cycles: one average per cycle, not one per set of cycles."""

    spec = TFIMSpec.from_graph(7, list(combinations(range(7), 2)))
    assert spec.lattice.cycle_rank == 15
    bundle = build_tfim_circuit(spec, ITEProtocol(beta=0.5))
    perfect = ReadoutErrors.symmetric({q: 0.0 for q in range(bundle.circuit.num_qubits)})
    mitigator = ReadoutMitigator(bundle, perfect)
    counts = {basis: _random_counts(bundle, basis) for basis in ("ancilla", "z", "x")}
    _assert_estimates_match_the_raw_ones(mitigator, counts, counts)
    with pytest.raises(ValueError, match="cycle_rank=15 is too large"):
        mitigator.class_probabilities(counts["ancilla"])


def test_circuits_are_found_under_any_spelling_of_their_basis() -> None:
    bundle = build_tfim_circuit(TRIANGLE, ITEProtocol(beta=1.0))
    measured = add_final_measurements(bundle, "z")
    size = measured.num_qubits
    executed = QuantumCircuit(size + 1, measured.num_clbits)  # qubit q ran on device qubit q + 1
    executed.compose(measured, range(1, size + 1), range(measured.num_clbits), inplace=True)
    readout = ReadoutErrors.symmetric({q: 0.01 for q in range(size + 1)})
    logical = ReadoutMitigator(bundle, readout).bit_qubits("z")
    for name in ("z", "Z"):
        mitigator = ReadoutMitigator(bundle, readout, {name: executed})
        assert mitigator.bit_qubits("z") == tuple(qubit + 1 for qubit in logical)
    with pytest.raises(ValueError, match="Unknown basis 'y' in circuits"):
        ReadoutMitigator(bundle, readout, {"y": executed})


def test_sampled_readout_noise_is_removed() -> None:
    """Aer with asymmetric readout errors only: raw energy biased, mitigated energy not."""

    from qiskit_aer import AerSimulator
    from qiskit_aer.noise import NoiseModel, ReadoutError

    from gauge_simulation.executors import AerExecutor

    spec = EMBEDDING.spec()
    bundle = build_heavy_hex_bundle(EMBEDDING, spec, 1.0, input_strategy="zero")
    readout = _asymmetric_errors(range(bundle.circuit.num_qubits))
    model = NoiseModel()
    for qubit in readout.qubits:
        e0, e1 = readout.p1_given_0[qubit], readout.p0_given_1[qubit]
        model.add_readout_error(ReadoutError([[1 - e0, e0], [e1, 1 - e1]]), [qubit])
    assert ReadoutErrors.from_noise_model(model) == ReadoutErrors(
        readout.p1_given_0, readout.p0_given_1, source="Aer noise model"
    )
    simulator = AerSimulator(method="matrix_product_state", noise_model=model)
    executor = AerExecutor(shots=20000, seed=17, backend=simulator)
    counts = {basis: executor.run(bundle, basis).counts for basis in ("z", "x")}
    # The logical circuit ran without a layout: logical qubit = simulator qubit.
    circuits = {basis: add_final_measurements(bundle, basis) for basis in ("z", "x")}
    mitigator = ReadoutMitigator(bundle, readout, circuits)
    exact = planted.native_energy(spec, 1.0)
    energy, stderr = mitigator.direct_energy(counts["z"], counts["x"])
    raw, raw_stderr = mitigator.direct_energy(counts["z"], counts["x"], mitigate=False)
    assert abs(energy - exact) < 4.5 * stderr
    assert abs(raw - exact) > 8 * raw_stderr
    assert stderr > raw_stderr  # the price of mitigation


def test_count_keys_decode_in_classical_bit_order() -> None:
    from gauge_simulation.mitigation import _little_endian_bit_matrix

    np.testing.assert_array_equal(
        _little_endian_bit_matrix(["10 011", "00 001"], 5), [[1, 1, 0, 0, 1], [1, 0, 0, 0, 0]]
    )
    np.testing.assert_array_equal(  # hex keys fall back to the general decoder
        _little_endian_bit_matrix(["0x3", "0x10"], 5), [[1, 1, 0, 0, 0], [0, 0, 0, 0, 1]]
    )


def test_mitigation_keeps_the_public_names_of_the_single_module() -> None:
    """``mitigation`` was one module before the December refactor; its names still import."""

    import typing

    from gauge_simulation import mitigation
    from gauge_simulation.mitigation import ReadoutSource

    for name in (
        "CALIBRATION_PREPARATIONS",
        "FLIP_CORRELATION_COLUMNS",
        "SNAPSHOT_FIELDS",
        "ReadoutCalibration",
        "ReadoutErrors",
        "ReadoutMitigator",
        "ReadoutSource",
        "calibration_flip_correlations",
        "holm_adjusted",
        "is_simulated_backend_name",
        "measured_qubits",
    ):
        assert hasattr(mitigation, name), name
    assert typing.get_args(ReadoutSource) == (mitigation.ReadoutErrors, mitigation.ReadoutCalibration)
