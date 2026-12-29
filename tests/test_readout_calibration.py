"""Same-job readout calibration: tallies, uncertainty propagation, IBM jobs and run analysis.

Everything runs offline: the IBM jobs go to the local device-like emulator
through Runtime's local mode, and re-fetching by job id uses a stub executor.
"""

from __future__ import annotations

import copy
import json
import pickle
from dataclasses import replace
from math import sqrt
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.stats import fisher_exact

from gauge_simulation import ITEProtocol, TFIMSpec, planted
from gauge_simulation.backends import exact_probability_dict
from gauge_simulation.backends.emulator import DeviceLikeEmulator
from gauge_simulation.circuits import build_tfim_circuit
from gauge_simulation.cli import main
from gauge_simulation.executors.ibm import (
    CALIBRATION_REGISTER,
    IBMRuntimeExecutor,
    fake_backend,
    measured_device_qubits,
    readout_calibration_circuits,
)
from gauge_simulation.heavy_hex import build_heavy_hex_bundle, embed_honeycomb
from gauge_simulation.mitigation import (
    FLIP_CORRELATION_COLUMNS,
    ReadoutCalibration,
    ReadoutErrors,
    ReadoutMitigator,
    calibration_flip_correlations,
    holm_adjusted,
    measured_qubits,
)
from gauge_simulation.runs import (
    analyse_run,
    create_run,
    fetch_results,
    load_run,
    submit_run,
)
from gauge_simulation.workflows import planted_predictions

FEZ = fake_backend("fake_fez")
EMBEDDING = embed_honeycomb(FEZ, 6)
BASES = ("ancilla", "z", "x")


def _noisy_counts(probabilities, bit_qubits, readout: ReadoutErrors) -> dict[str, float]:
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
    return {format(i, f"0{size}b"): float(p) for i, p in enumerate(tensor.reshape(-1)) if p > 0}


def _errors(qubits, low: float = 0.004, high: float = 0.02) -> ReadoutErrors:
    qubits = sorted({int(q) for q in qubits})
    return ReadoutErrors(
        {q: low + 0.003 * (k % 5) for k, q in enumerate(qubits)},
        {q: high + 0.01 * (k % 4) for k, q in enumerate(qubits)},
        source="test",
    )


def _expected_calibration(errors: ReadoutErrors, shots: int) -> ReadoutCalibration:
    """Calibration whose counts are the expected ones (estimates = truth up to rounding)."""

    return ReadoutCalibration(
        {
            q: (
                shots,
                round(shots * errors.p1_given_0[q]),
                shots,
                round(shots * errors.p0_given_1[q]),
            )
            for q in errors.qubits
        },
        source="expected",
    )


def _ring():
    spec = TFIMSpec.from_graph(4, [(0, 1), (1, 2), (2, 3), (0, 3)], name="ring")
    return build_tfim_circuit(spec, ITEProtocol(beta=1.1))


def test_calibration_counts_estimates_and_round_trip() -> None:
    # Keys are most significant bit first: bit k (from the right) reads qubits[k].
    zero = {"000": 90, "001": 6, "100": 4}
    one = {"111": 80, "110": 15, "011": 5}
    calibration = ReadoutCalibration.from_counts(zero, one, (7, 3, 9), source="unit")
    assert calibration.qubits == (3, 7, 9)
    assert dict(calibration.counts) == {
        3: (100, 0, 100, 0),
        7: (100, 6, 100, 15),
        9: (100, 4, 100, 5),
    }
    errors = calibration.errors
    assert (errors.p1_given_0[7], errors.p0_given_1[7]) == pytest.approx((0.06, 0.15))
    assert (errors.p1_given_0[9], errors.p0_given_1[9]) == pytest.approx((0.04, 0.05))
    smoothed = 0.5 / 101  # no error read: the variance does not vanish
    assert calibration.variances[3] == pytest.approx((smoothed * (1 - smoothed) / 100,) * 2)
    tilde = 6.5 / 101
    assert calibration.variances[7][0] == pytest.approx(tilde * (1 - tilde) / 100)
    table = calibration.table()
    assert list(table["qubit"]) == [3, 7, 9]
    assert table.loc[1, "p1_given_0_stderr"] == pytest.approx(sqrt(tilde * (1 - tilde) / 100))
    restored = ReadoutCalibration.from_dict(json.loads(json.dumps(calibration.to_dict())))
    assert restored == calibration and restored.errors == calibration.errors
    assert pickle.loads(pickle.dumps(calibration)) == calibration
    assert copy.deepcopy(calibration) is calibration

    with pytest.raises(ValueError, match="distinct"):
        ReadoutCalibration.from_counts(zero, one, (7, 7, 9))
    with pytest.raises(ValueError, match="has 3 bits; expected 2"):
        ReadoutCalibration.from_counts(zero, one, (7, 3))
    with pytest.raises(ValueError, match="integers"):
        ReadoutCalibration.from_counts({"0": 0.5, "1": 0.5}, {"1": 1}, (0,))
    with pytest.raises(ValueError, match="cannot be mitigated"):
        ReadoutCalibration.from_counts({"0": 40, "1": 60}, {"1": 100}, (0,))
    with pytest.raises(ValueError, match="n0, n1 > 0"):
        ReadoutCalibration({0: (10, 11, 10, 0)})


def test_calibration_uncertainty_is_the_delta_method() -> None:
    """Analytic gradients equal finite differences; a shared calibration counts once."""

    bundle = _ring()
    truth = _errors(range(bundle.circuit.num_qubits))
    probe = ReadoutMitigator(bundle, truth)
    noisy = {
        basis: _noisy_counts(exact_probability_dict(bundle, basis), probe.bit_qubits(basis), truth)
        for basis in ("z", "x")
    }
    assert np.isnan(probe.direct_energy(noisy["z"], noisy["x"])[1])  # probabilities: no shots
    noisy = {basis: {key: 4000 * p for key, p in table.items()} for basis, table in noisy.items()}
    calibrations = {
        "z": _expected_calibration(truth, 3000),
        "x": _expected_calibration(_errors(truth.qubits, 0.006, 0.025), 5000),
    }

    def estimates(errors_by_basis):
        mitigator = ReadoutMitigator(bundle, errors_by_basis)
        energy = mitigator.direct_energy(noisy["z"], noisy["x"])[0]
        terms = mitigator.term_correlators(noisy["z"], noisy["x"])["measured"].to_numpy()
        fluxes = mitigator.cycle_fluxes(noisy["z"], "z")["measured"].to_numpy()
        classes = mitigator.class_probabilities(noisy["z"], "z")["probability"].to_numpy()
        return np.concatenate([[energy], terms, fluxes, classes])

    def finite_difference_variance(groups):
        """``groups``: lists of bases whose errors move together (one calibration each)."""

        step = 1e-6
        variance = 0.0
        for bases in groups:
            calibration = calibrations[bases[0]]
            for qubit in calibration.qubits:
                for which in (0, 1):
                    shifted = []
                    for sign in (1, -1):
                        e0 = dict(calibration.errors.p1_given_0)
                        e1 = dict(calibration.errors.p0_given_1)
                        (e0, e1)[which][qubit] += sign * step
                        moved = ReadoutErrors(e0, e1)
                        shifted.append(
                            estimates(
                                {
                                    basis: moved if basis in bases else calibrations[basis].errors
                                    for basis in ("z", "x")
                                }
                            )
                        )
                    gradient = (shifted[0] - shifted[1]) / (2 * step)
                    variance = variance + gradient**2 * calibration.variances[qubit][which]
        return variance

    mitigator = ReadoutMitigator(bundle, calibrations)
    report = mitigator.direct_energy_report(noisy["z"], noisy["x"])
    analytic = np.concatenate(
        [
            [report["calibration_stderr"]],
            mitigator.term_correlators(noisy["z"], noisy["x"])["calibration_stderr"],
            mitigator.cycle_fluxes(noisy["z"], "z")["calibration_stderr"],
            mitigator.class_probabilities(noisy["z"], "z")["calibration_stderr"],
        ]
    )
    np.testing.assert_allclose(
        analytic, np.sqrt(finite_difference_variance([["z"], ["x"]])), rtol=1e-6, atol=1e-12
    )
    assert report["calibration_stderr"] > 0.003
    assert report["stderr"] == pytest.approx(
        sqrt(report["shot_stderr"] ** 2 + report["calibration_stderr"] ** 2)
    )

    # One calibration object for both bases: one set of parameters, gradients add.
    calibrations["x"] = calibrations["z"]
    shared = ReadoutMitigator(bundle, {"z": calibrations["z"], "x": calibrations["z"]})
    shared_report = shared.direct_energy_report(noisy["z"], noisy["x"])
    assert shared_report["calibration_stderr"] == pytest.approx(
        sqrt(finite_difference_variance([["z", "x"]])[0]), rel=1e-6
    )

    # Exact sources and raw estimates carry no calibration error.
    exact = probe.direct_energy_report(noisy["z"], noisy["x"])
    assert exact["calibration_stderr"] == 0.0 and exact["stderr"] == exact["shot_stderr"]
    raw = mitigator.direct_energy_report(noisy["z"], noisy["x"], mitigate=False)
    assert raw["calibration_stderr"] == 0.0


def test_calibration_uncertainty_matches_repeated_calibrations() -> None:
    """The delta-method error is the spread of the estimate over independent calibrations."""

    bundle = _ring()
    truth = _errors(range(bundle.circuit.num_qubits))
    probe = ReadoutMitigator(bundle, truth)
    noisy = {
        basis: _noisy_counts(exact_probability_dict(bundle, basis), probe.bit_qubits(basis), truth)
        for basis in ("z", "x")
    }
    shots = 2000
    # Two calibration objects: independent parameters for the z and x jobs, as drawn below.
    predicted = ReadoutMitigator(
        bundle,
        {"z": _expected_calibration(truth, shots), "x": _expected_calibration(truth, shots)},
    ).direct_energy_report(noisy["z"], noisy["x"])["calibration_stderr"]
    rng = np.random.default_rng(2026)
    energies = []
    for _ in range(400):
        draws = {
            basis: ReadoutCalibration(
                {
                    q: (
                        shots,
                        int(rng.binomial(shots, truth.p1_given_0[q])),
                        shots,
                        int(rng.binomial(shots, truth.p0_given_1[q])),
                    )
                    for q in truth.qubits
                }
            )
            for basis in ("z", "x")
        }
        energies.append(ReadoutMitigator(bundle, draws).direct_energy(noisy["z"], noisy["x"])[0])
    spread = float(np.std(energies, ddof=1))
    assert spread == pytest.approx(predicted, rel=0.12)  # 400 draws: ~3.5 % noise on the spread
    exact_energy = planted.native_energy(bundle.spec, 1.1)
    assert abs(np.mean(energies) - exact_energy) < 4 * spread / sqrt(len(energies))


def _calibration_counts(flips: np.ndarray, prepared: str) -> dict[str, int]:
    """Qiskit-style counts (bit k = qubits[k], most significant first) of flip patterns."""

    bits = flips if prepared == "0" else 1 - flips
    keys, counts = np.unique(bits[:, ::-1].astype(np.int8), axis=0, return_counts=True)
    return {"".join(map(str, key)): int(count) for key, count in zip(keys, counts)}


def test_flip_correlations_are_exact_and_find_correlated_pairs() -> None:
    zero = {"000": 900, "001": 30, "010": 20, "011": 25, "100": 15, "101": 4, "110": 3, "111": 3}
    one = {"111": 950, "110": 20, "101": 15, "011": 10, "100": 2, "001": 1, "010": 1, "000": 1}
    table = calibration_flip_correlations(zero, one, [10, 11, 12])
    assert tuple(table.columns) == FLIP_CORRELATION_COLUMNS and len(table) == 6
    first = table.iloc[0]  # all |0>, qubits 10 and 11 (bits 0 and 1)
    assert (first.flips_a, first.flips_b, first.joint_flips) == (62, 51, 28)
    assert first.expected_joint_flips == pytest.approx(62 * 51 / 1000)
    for row in table.itertuples(index=False):
        cells = [
            [row.joint_flips, row.flips_a - row.joint_flips],
            [row.flips_b - row.joint_flips, row.shots - row.flips_a - row.flips_b + row.joint_flips],
        ]
        exact = fisher_exact(cells, alternative="greater").pvalue
        assert row.p_value == pytest.approx(exact, rel=1e-9)
    assert np.allclose(table["p_value_holm"], holm_adjusted(table["p_value"]))
    assert np.allclose(
        holm_adjusted([0.01, 0.04, 0.03, np.nan, 0.5]),
        [0.04, 0.09, 0.09, np.nan, 0.5],
        equal_nan=True,
    )
    with pytest.raises(ValueError, match=r"\[0, 1\]"):
        holm_adjusted([0.5, 1.5])
    with pytest.raises(ValueError, match="one-dimensional"):
        holm_adjusted([[0.1, 0.2]])

    # Independent flips: nothing flagged; joint flips of one pair: only that pair.
    rng = np.random.default_rng(11)
    shots, qubits = 4000, 10
    rates = {"0": rng.uniform(0.004, 0.02, qubits), "1": rng.uniform(0.01, 0.05, qubits)}
    flips = {label: (rng.random((shots, qubits)) < rates[label]).astype(np.int8) for label in rates}
    counts = {label: _calibration_counts(flips[label], label) for label in flips}
    independent = calibration_flip_correlations(counts["0"], counts["1"], range(qubits))
    assert len(independent) == 2 * 45 and independent["p_value_holm"].min() > 0.01
    both = rng.random(shots) < 0.01  # joint flips in 1 % of the shots
    flips["1"][both, 2] = flips["1"][both, 7] = 1
    counts["1"] = _calibration_counts(flips["1"], "1")
    correlated = calibration_flip_correlations(counts["0"], counts["1"], range(qubits))
    flagged = correlated[correlated["p_value_holm"] <= 0.01]
    assert [tuple(row) for row in flagged[["preparation", "qubit_a", "qubit_b"]].values] == [
        ("1", 2, 7)
    ]
    assert flagged["phi"].iloc[0] > 0.1

    # Edge cases: one qubit has no pairs; a qubit that never flips gives nothing to test.
    assert calibration_flip_correlations({"0": 5}, {"1": 5}, [3]).empty
    counts = {"000": 90, "001": 4, "010": 3, "011": 3}
    quiet = calibration_flip_correlations(counts, {"111": 100}, [0, 1, 2]).set_index(
        ["preparation", "qubit_a", "qubit_b"]
    )[["phi", "p_value", "p_value_holm"]]
    tested = quiet.loc[("0", 0, 1)]
    assert tested["phi"] > 0 and tested["p_value"] == tested["p_value_holm"] < 0.05
    assert quiet.drop(index=("0", 0, 1)).isna().all(axis=None)
    with pytest.raises(ValueError, match="distinct"):
        calibration_flip_correlations({"00": 1}, {"11": 1}, [4, 4])
    with pytest.raises(ValueError, match="at least one shot"):
        calibration_flip_correlations({}, {"11": 1}, [4, 5])


def test_calibration_circuits_measure_the_requested_device_qubits() -> None:
    zero, one = readout_calibration_circuits(3)
    assert [register.name for register in zero.cregs] == [CALIBRATION_REGISTER]
    assert zero.count_ops() == {"barrier": 1, "measure": 3}
    assert one.count_ops() == {"x": 3, "barrier": 1, "measure": 3}
    assert one.metadata == {"readout_calibration": "1"}
    with pytest.raises(ValueError, match="positive"):
        readout_calibration_circuits(0)

    bundle = build_heavy_hex_bundle(EMBEDDING, EMBEDDING.spec(), 1.0, "measure_plus")
    plan = IBMRuntimeExecutor(
        backend="fake_fez", shots=4000, optimization_level=1, readout_calibration=True
    ).compile(bundle, "z")
    info = plan.metadata["readout_calibration"]
    qubits = measured_device_qubits(plan.transpiled_circuit)
    assert info["qubits"] == list(qubits) and set(qubits) == set(bundle.physical_layout)
    assert info["pubs"] == [1, 2] and info["preparations"] == ["0", "1"]
    assert info["shots_per_circuit"] == 4000
    # Two short circuits of 4000 shots: about twice the experiment's QPU time.
    ratio = info["qpu_time_estimate_seconds"] / plan.metadata["qpu_time_estimate"]["seconds"]
    assert 1.5 < ratio < 2.5
    assert len(plan.calibration_circuits) == 2
    for prepared, circuit in zip("01", plan.calibration_circuits):
        assert measured_qubits(circuit) == qubits
        assert circuit.count_ops().get("x", 0) == (len(qubits) if prepared == "1" else 0)
    assert "readout_calibration" not in IBMRuntimeExecutor(
        backend="fake_fez", optimization_level=1
    ).compile(bundle, "z").metadata
    with pytest.raises(ValueError, match="true or false"):
        IBMRuntimeExecutor(backend="fake_fez", readout_calibration="yes")


def test_same_job_calibration_runs_is_stored_and_drives_the_analysis(tmp_path) -> None:
    spec = EMBEDDING.spec()
    bundle = build_heavy_hex_bundle(EMBEDDING, spec, 1.0, input_strategy="measure_plus")
    truth = _errors(bundle.physical_layout, 0.008, 0.03)
    emulator = DeviceLikeEmulator(FEZ, readout=truth, idle_noise=False, gate_noise=False)

    def executor(calibrate: bool) -> IBMRuntimeExecutor:
        return IBMRuntimeExecutor(
            backend=emulator,
            shots=2000,
            submit=True,
            optimization_level=1,
            readout_calibration=calibrate,
            sampler_options={"simulator": {"seed_simulator": 5}},
        )

    calibrated = executor(True)
    plans = {basis: calibrated.compile(bundle, basis) for basis in BASES}
    run = create_run(
        bundle,
        calibrated,
        bases=BASES,
        root=tmp_path,
        run_id="calibrated",
        plans=plans,
        predictions=planted_predictions(spec, 1.0),
    )
    assert run.manifest.provider_options["readout_calibration"] is True
    assert len(run.load_circuits("z", "readout_calibration")) == 2
    jobs = submit_run(run, calibrated, bundle)
    assert run.manifest.job("z").metadata["readout_calibration"]["pubs"] == [1, 2]
    fetched = fetch_results(run, jobs=jobs, bundle=bundle)

    # The experiment pub is unchanged by the calibration pubs after it (same seed).
    plain = executor(False)
    unchanged = plain.submit_plan(bundle, plain.compile(bundle, "z")).result()
    assert unchanged.counts == fetched["z"].counts

    for basis in BASES:
        calibration = run.load_readout_calibration(basis)
        planned = plans[basis].metadata["readout_calibration"]["qubits"]
        assert set(calibration.qubits) == set(planned)
        assert {row[0] for row in calibration.counts.values()} == {2000}
        for q in calibration.qubits:
            for name, which in (("p1_given_0", 0), ("p0_given_1", 1)):
                estimate = getattr(calibration.errors, name)[q]
                stderr = sqrt(calibration.variances[q][which])
                assert abs(estimate - getattr(truth, name)[q]) < 5 * stderr

    result = analyse_run(run, bundle=bundle)
    mitigation = result["summary"]["readout_mitigation"]
    assert mitigation["source"] == "same-job readout calibration (ancilla, x, z jobs)"
    exact = planted.native_energy(spec, 1.0)
    assert 0 < mitigation["direct_energy_calibration_stderr"] < mitigation["direct_energy_stderr"]
    assert abs(mitigation["direct_energy"] - exact) < 4 * mitigation["direct_energy_stderr"]
    assert abs(mitigation["raw_direct_energy"] - exact) > 5 * mitigation["direct_energy_stderr"]
    assert mitigation["calibration"]["jobs"] == ["ancilla", "x", "z"]
    assert mitigation["calibration"]["max_abs_drift_z"] < 5  # the emulator's snapshot is the truth
    snapshot = mitigation["snapshot"]
    assert snapshot["direct_energy_calibration_stderr"] == 0.0
    assert abs(snapshot["direct_energy"] - exact) < 4 * snapshot["direct_energy_stderr"]
    table = result["tables"]["readout_calibration"]
    assert set(table["basis"]) == set(BASES) and "drift_z_p0_given_1" in table
    assert (tmp_path / "calibrated" / "analysis" / "readout_calibration.csv").exists()
    assert "calibration_stderr" in result["tables"]["readout_mitigated_comparison"]
    # The emulator's readout errors are independent per qubit: no pair is flagged.
    correlations = result["tables"]["readout_flip_correlations"]
    widths = [len(run.load_readout_calibration(basis).qubits) for basis in BASES]
    assert len(correlations) == sum(m * (m - 1) for m in widths)  # 2 preparations x pairs
    correlated = mitigation["calibration"]["correlated_flips"]
    assert correlated["tests"] == len(correlations) and correlated["flagged"] == []
    assert correlated["min_p_value_holm"] > correlated["alpha"] == 0.01
    assert (tmp_path / "calibrated" / "analysis" / "readout_flip_correlations.csv").exists()

    # Errors that drifted since the snapshot (here: a third of the true ones) bias the
    # energy; the same-job calibration does not.
    stale = ReadoutErrors(
        {q: e / 3 for q, e in truth.p1_given_0.items()},
        {q: e / 3 for q, e in truth.p0_given_1.items()},
        source="stale",
    )
    biased = analyse_run(run, bundle=bundle, readout=stale, write=False)
    biased = biased["summary"]["readout_mitigation"]
    assert abs(biased["direct_energy"] - exact) > 4 * biased["direct_energy_stderr"]
    only_snapshot = analyse_run(run, bundle=bundle, readout="snapshot", write=False)
    assert "calibration" not in only_snapshot["summary"]["readout_mitigation"]

    # A later session re-fetches by job id and decodes the calibration pubs again.
    raw_jobs = {job.job_ids[0]: job.raw_job for job in jobs.values()}
    stub = SimpleNamespace(
        retrieve_job=lambda job_id: SimpleNamespace(
            status=lambda: "DONE", result=raw_jobs[job_id].result
        )
    )
    later = load_run(run.path)
    later.manifest = replace(later.manifest, local_backend=False)
    later.save()
    refetched = fetch_results(later, executor=stub, bundle=bundle, refetch=True)
    assert set(refetched) == set(BASES)
    again = load_run(run.path).load_readout_calibration("x")
    assert again == run.load_readout_calibration("x")
    assert refetched["x"].metadata["readout_calibration"]["counts"]["1"]


def test_analysis_without_same_job_calibration_falls_back_or_reports(tmp_path) -> None:
    spec = EMBEDDING.spec()
    bundle = build_heavy_hex_bundle(EMBEDDING, spec, 1.0, input_strategy="zero")
    emulator = DeviceLikeEmulator(FEZ, idle_noise=False, gate_noise=False)
    executor = IBMRuntimeExecutor(
        backend=emulator,
        shots=500,
        submit=True,
        optimization_level=1,
        sampler_options={"simulator": {"seed_simulator": 3}},
    )
    run = create_run(
        bundle,
        executor,
        bases=("z", "x"),
        root=tmp_path,
        run_id="plain",
        predictions=planted_predictions(spec, 1.0),
    )
    fetch_results(run, jobs=submit_run(run, executor, bundle), bundle=bundle)
    assert run.load_readout_calibration("z") is None
    summary = analyse_run(run, bundle=bundle, write=False)["summary"]["readout_mitigation"]
    assert summary["source"].startswith("calibration snapshot of emulator_fake_fez")
    missing = analyse_run(run, bundle=bundle, readout="calibration", write=False)
    assert "No same-job readout calibration" in missing["summary"]["readout_mitigation"]["error"]
    with pytest.raises(ValueError, match="readout must be one of"):
        analyse_run(run, bundle=bundle, readout="published", write=False)


def test_cli_readout_calibration_dry_run_and_analysis(tmp_path, capsys) -> None:
    assert (
        main(
            [
                "heavy-hex",
                "--backend",
                "fake_fez",
                "--spins",
                "6",
                "--bases",
                "z,x",
                "--readout-calibration",
            ]
        )
        == 0
    )
    report = json.loads(capsys.readouterr().out)
    assert report["readout_calibration"] is True and report["submitted"] is False
    experiment = sum(
        plan["metadata"]["qpu_time_estimate"]["seconds"] for plan in report["plans"].values()
    )
    calibration = sum(
        plan["metadata"]["readout_calibration"]["qpu_time_estimate_seconds"]
        for plan in report["plans"].values()
    )
    assert report["qpu_time_estimate_seconds"] == pytest.approx(experiment + calibration, abs=2e-3)

    # A run with same-job calibration (fast emulator: readout errors only), analysed by the CLI.
    spec = EMBEDDING.spec()
    bundle = build_heavy_hex_bundle(EMBEDDING, spec, 1.0, input_strategy="zero")
    executor = IBMRuntimeExecutor(
        backend=DeviceLikeEmulator(FEZ, idle_noise=False, gate_noise=False),
        shots=300,
        submit=True,
        optimization_level=1,
        readout_calibration=True,
        sampler_options={"simulator": {"seed_simulator": 9}},
    )
    run = create_run(
        bundle,
        executor,
        bases=("z", "x"),
        root=tmp_path,
        run_id="cli",
        predictions=planted_predictions(spec, 1.0),
    )
    fetch_results(run, jobs=submit_run(run, executor, bundle), bundle=bundle)
    assert main(["jobs", "analyse", str(tmp_path / "cli")]) == 0
    summary = json.loads(capsys.readouterr().out)
    assert summary["readout_mitigation"]["source"] == "same-job readout calibration (x, z jobs)"
    assert main(["jobs", "analyse", str(tmp_path / "cli"), "--readout", "snapshot"]) == 0
    summary = json.loads(capsys.readouterr().out)
    assert summary["readout_mitigation"]["source"].startswith("calibration snapshot")
    assert main(["jobs", "analyse", str(tmp_path / "cli"), "--readout", "none"]) == 0
    assert "readout_mitigation" not in json.loads(capsys.readouterr().out)
