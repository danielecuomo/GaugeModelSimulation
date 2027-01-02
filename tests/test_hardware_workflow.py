"""Heavy-hex CLI, jobs commands, experiment files and the planted provider (offline).

Nothing here contacts a provider: IBM uses the FakeFez snapshot, IBM device
names are refused before any service is created, submissions are either
patched to fail (dry runs) or served by the planted model.
"""

from __future__ import annotations

from dataclasses import replace
import importlib.util
import json
import math
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace
from unittest import mock

import pytest
from qiskit.primitives.containers import BitArray, DataBin, SamplerPubResult

from gauge_simulation import (
    ExecutionConfig,
    IBMRuntimeExecutor,
    PlantedExecutor,
    create_executor,
    load_run,
    rebuild_bundle,
    run_experiment_file,
    run_preflight,
)
from gauge_simulation import runs
from gauge_simulation.circuits import add_final_measurements
from gauge_simulation.cli import main
from gauge_simulation.config import (
    load_experiment_file,
    validate_experiment_file,
)
from gauge_simulation.executors import ExecutionJob
from gauge_simulation.executors.ibm import qpu_time_estimate
from gauge_simulation.runs import record_jobs

ROOT = Path(__file__).resolve().parents[1]
GAMMA = math.pi / 4
FEZ_HEXAGON = [21, 23, 25, 41, 43, 45]  # calibration-aware 6-spin patch on FakeFez


def _hexagon_energy(beta: float) -> float:
    """Planted one-step energy of a 6-spin ring, gamma = eta = pi/4 (closed form)."""

    t = math.tanh(beta * GAMMA)
    return -6 * GAMMA * t / math.cosh(beta * GAMMA) ** 2 - 6 * GAMMA * t


def _cli_json(argv, capsys) -> dict:
    explode = AssertionError("a dry run must not submit")
    with mock.patch.object(IBMRuntimeExecutor, "submit_plan", side_effect=explode):
        assert main(argv) == 0
    return json.loads(capsys.readouterr().out)


# ---------------------------------------------------------------- heavy-hex
def test_heavy_hex_dry_run_reports_embedding_plans_and_predictions(capsys) -> None:
    report = _cli_json(["heavy-hex", "--backend", "fake_fez", "--spins", "6"], capsys)
    assert (report["dry_run"], report["submitted"], report["backend"]) == (True, False, "fake_fez")
    embedding = report["embedding"]
    assert embedding["spin_qubits"] == FEZ_HEXAGON and embedding["calibration_aware"]
    assert (embedding["qubits"], embedding["bonds"], embedding["two_qubit_gates"]) == (18, 6, 18)
    assert len(embedding["physical_layout"]) == 18
    assert report["dynamic"] is True  # measure_plus input: mid-circuit measurements
    assert report["gate_order"] == "pinned"
    assert set(report["plans"]) == {"ancilla", "z", "x"}
    for plan in report["plans"].values():
        assert (plan["swap_count"], plan["problems"], plan["two_qubit_gate_count"]) == (0, [], 18)
        assert plan["initial_layout"] == embedding["physical_layout"] and plan["dynamic"]
        estimate = plan["metadata"]["qpu_time_estimate"]
        expected = 4000 * (estimate["circuit_duration_s"] + estimate["rep_delay_s"])
        assert estimate["rep_delay_s"] == 250e-6 and estimate["seconds"] == round(expected, 3)
        assert "rough" in estimate["note"]
    predictions = report["predictions"]
    assert predictions["energy"] == pytest.approx(_hexagon_energy(1.0), abs=1e-12)
    (flux,) = predictions["cycle_fluxes"]
    assert flux["expected"] == pytest.approx(math.tanh(GAMMA) ** 6, abs=1e-12)
    assert len(predictions["per_term"]) == 12
    assert sum(row["energy_contribution"] for row in predictions["per_term"]) == pytest.approx(
        predictions["energy"]
    )

    avoided = _cli_json(
        ["heavy-hex", "--spins", "6", "--exclude", "21", "--no-calibration", "--bases", "z"],
        capsys,
    )
    assert 21 not in avoided["embedding"]["physical_layout"]
    assert not avoided["embedding"]["calibration_aware"] and set(avoided["plans"]) == {"z"}

    compact = _cli_json(
        ["heavy-hex", "--spins", "6", "--bases", "z", "--gate-order", "compact"], capsys
    )
    assert compact["gate_order"] == "compact"
    assert compact["plans"]["z"]["two_qubit_gate_count"] == 18


def test_heavy_hex_inputs_and_device_backends_are_checked(capsys) -> None:
    with pytest.raises(SystemExit):
        main(["heavy-hex", "--input", "basis", "--spins", "6"])
    assert "basis_bits" in capsys.readouterr().err
    with (
        mock.patch("qiskit_ibm_runtime.QiskitRuntimeService.saved_accounts", return_value={}),
        mock.patch("qiskit_ibm_runtime.QiskitRuntimeService.__init__", side_effect=AssertionError),
    ):
        with pytest.raises(SystemExit):
            main(["heavy-hex", "--backend", "ibm_fez", "--profile", "lab"])
        assert "No saved profile 'lab' found" in capsys.readouterr().err
        with pytest.raises(ValueError, match="default IBM account"):
            IBMRuntimeExecutor(backend="ibm_fez").resolve_backend()
    with pytest.raises(ValueError, match="name the device"):
        IBMRuntimeExecutor(backend="auto").resolve_backend()


def test_heavy_hex_server_dry_run_needs_a_device_and_sums_estimates(capsys) -> None:
    base = ["heavy-hex", "--spins", "6", "--bases", "z,x", "--server-dry-run"]
    for extra, message in (
        ([], "needs an IBM device backend; 'fake_fez' runs locally"),
        (["--backend", "emulator:fake_fez"], "'emulator:fake_fez' runs locally"),
        (["--submit"], "--server-dry-run (no QPU time) or --submit, not both"),
        (["--server-dry-run-timeout", "-1"], "--server-dry-run-timeout must be zero or"),
    ):
        with pytest.raises(SystemExit):
            main([*base, *extra])
        assert message in capsys.readouterr().err

    estimates: dict[str, float | None] = {"z": 1.25, "x": 2.5}

    def dry_run(bundle, plan, *, timeout):
        assert bundle.kind == "heavy_hex" and timeout == 30.0
        return {"basis": plan.basis, "quantum_seconds_estimate": estimates[plan.basis]}

    # As if fake_fez were a device: the per-basis checks are stubbed, nothing reaches IBM.
    with (
        mock.patch(
            "gauge_simulation.executors.ibm.is_local_backend",
            return_value=False,
        ),
        mock.patch.object(IBMRuntimeExecutor, "server_dry_run", side_effect=dry_run) as check,
    ):
        report = _cli_json([*base, "--server-dry-run-timeout", "30"], capsys)
        assert check.call_count == 2
        assert report["server_dry_run"] == {
            "z": {"basis": "z", "quantum_seconds_estimate": 1.25},
            "x": {"basis": "x", "quantum_seconds_estimate": 2.5},
        }
        assert report["server_quantum_seconds_estimate"] == 3.75
        assert report["dry_run"] is True and report["submitted"] is False
        assert "run_dir" not in report
        estimates["x"] = None  # one estimate missing: no total
        report = _cli_json([*base, "--server-dry-run-timeout", "30"], capsys)
        assert report["server_quantum_seconds_estimate"] is None
        check.side_effect = lambda bundle, plan, *, timeout: {
            "quantum_seconds_estimate": None,
            **({"error": "QiskitBackendNotFoundError: no mock_fez"} if plan.basis == "x" else {}),
        }
        assert main([*base, "--server-dry-run-timeout", "30"]) == 1  # full report, then status 1
        report = json.loads(capsys.readouterr().out)
        assert report["server_dry_run"]["x"]["error"].startswith("QiskitBackendNotFoundError")
        assert "error" not in report["server_dry_run"]["z"]

        sent = {"job_id": "job-1", "status": "DONE", "quantum_seconds_estimate": 1.25}
        check.side_effect = [sent, ValueError("Backend 'ibm_fez' is not operational.")]
        assert main([*base, "--server-dry-run-timeout", "30"]) == 1  # refused in between
        report = json.loads(capsys.readouterr().out)
        assert report["server_dry_run"]["z"] == sent
        refused = report["server_dry_run"]["x"]
        assert refused["error"] == "ValueError: Backend 'ibm_fez' is not operational."
        assert refused["job_id"] is None and report["server_quantum_seconds_estimate"] is None
        assert refused["local_estimate_seconds"] > 0


@pytest.mark.parametrize(
    ("local", "option", "noted"),
    [(False, [], True), (False, ["--readout-calibration"], False), (True, [], False)],
)
def test_a_device_run_that_does_not_measure_its_readout_errors_says_so(
    local, option, noted, capsys
) -> None:
    with mock.patch("gauge_simulation.executors.ibm.is_local_backend", return_value=local):
        assert main(["heavy-hex", "--spins", "6", "--bases", "z", *option]) == 0
    printed = capsys.readouterr()
    assert json.loads(printed.out)["readout_calibration"] is bool(option)  # only the report
    assert ("--readout-calibration" in printed.err) is noted


def test_heavy_hex_save_rebuild_and_local_submission(tmp_path, capsys) -> None:
    common = ["heavy-hex", "--spins", "6", "--bases", "z,x", "--output-root", str(tmp_path)]
    report = _cli_json([*common, "--save", "--run-name", "dry"], capsys)
    run = load_run(report["run_dir"])
    assert run.manifest.bundle["kind"] == "heavy_hex" and not run.manifest.jobs
    assert run.manifest.bundle["heavy_hex_embedding"]["spin_qubits"] == FEZ_HEXAGON
    assert run.manifest.bundle["heavy_hex_gate_order"] == "pinned"
    assert run.load_predictions()["energy"] == pytest.approx(_hexagon_energy(1.0))
    rebuilt = rebuild_bundle(load_run(run.path))
    assert rebuilt.kind == "heavy_hex" and rebuilt.circuit.metadata["gate_order"] == "pinned"
    assert list(rebuilt.physical_layout) == run.manifest.bundle["physical_layout"]
    for basis in ("z", "x"):
        assert add_final_measurements(rebuilt, basis) == run.load_circuits(basis)[0]
    incomplete = {k: v for k, v in run.manifest.bundle.items() if k != "heavy_hex_gate_order"}
    with pytest.raises(ValueError, match="heavy_hex_gate_order"):
        runs.BUNDLE_REBUILDERS["heavy_hex"](rebuilt.spec, rebuilt.protocol, incomplete)
    with pytest.raises(SystemExit):
        main(["jobs", "status", str(run.path)])
    assert "dry run" in capsys.readouterr().err

    # --submit opens the executor lock; FakeFez noisy simulation is slow, so the
    # planted model serves the jobs (same count-key format as Aer).
    planted = PlantedExecutor(shots=4000, seed=11)

    def serve(self, bundle, plan, *, on_job=None):
        assert self.hardware_submission_enabled
        return planted.submit(bundle, plan.basis)

    with mock.patch.object(IBMRuntimeExecutor, "submit_plan", serve):
        assert main([*common, "--submit", "--run-name", "sub"]) == 0
    submitted = json.loads(capsys.readouterr().out)
    assert submitted["submitted"] and set(submitted["jobs"]) == {"z", "x"}
    analysis = submitted["analysis"]
    assert analysis["direct_unconditioned_energy"] == pytest.approx(_hexagon_energy(1.0), abs=0.2)
    assert analysis["planted_max_abs_z_score"] < 4.0

    run_dir = submitted["run_dir"]
    assert main(["jobs", "fetch", run_dir]) == 0  # counts already stored in-session
    capsys.readouterr()
    assert main(["jobs", "analyse", run_dir]) == 0
    summary = json.loads(capsys.readouterr().out)
    assert summary["direct_unconditioned_energy"] == analysis["direct_unconditioned_energy"]

    lost = load_run(run_dir)
    lost.manifest = replace(
        lost.manifest, jobs=tuple(replace(r, status="SUBMITTED") for r in lost.manifest.jobs)
    )
    lost.save()
    for path in (lost.path / "counts").iterdir():
        path.unlink()
    assert main(["jobs", "fetch", run_dir]) == 1
    assert "must be fetched in that session" in capsys.readouterr().err


class _RuntimeJob:
    def __init__(self, status: str, record: str = "", system: str = "") -> None:
        self._status, self._record, self._system = status, record, system

    def status(self) -> str:
        return self._status

    def result(self):
        data = DataBin(
            record=BitArray.from_samples([self._record] * 4, num_bits=len(self._record)),
            system=BitArray.from_samples([self._system] * 4, num_bits=len(self._system)),
        )
        return [SamplerPubResult(data, metadata={"shots": 4})]

    def metrics(self):
        return {"usage": {"qpu_charge_time_seconds": 1.5}}


def test_jobs_status_and_fetch_by_id_for_remote_runs(tmp_path, capsys) -> None:
    report = _cli_json(
        ["heavy-hex", "--spins", "6", "--bases", "z,x", "--save", "--output-root", str(tmp_path)],
        capsys,
    )
    run = load_run(report["run_dir"])
    run.manifest = replace(run.manifest, local_backend=False)  # as if sent to ibm_fez
    run.save()
    handles = {
        basis: ExecutionJob(
            provider="ibm",
            backend="fake_fez",
            raw_job=SimpleNamespace(job_id=lambda b=basis: f"job-{b}", status=lambda: "QUEUED"),
            loader=lambda raw: raw,
            metadata={"basis": basis, "shots": 4},
        )
        for basis in ("z", "x")
    }
    record_jobs(run, handles)
    queue = {"job-z": _RuntimeJob("RUNNING"), "job-x": _RuntimeJob("QUEUED")}
    stub = SimpleNamespace(retrieve_job=lambda job_id: queue[job_id])
    with mock.patch.object(runs, "executor_for_run", return_value=stub) as factory:
        assert main(["jobs", "status", str(run.path), "--profile", "lab"]) == 0
        status = json.loads(capsys.readouterr().out)
        assert {b: row["status"] for b, row in status["jobs"].items()} == {
            "z": "RUNNING",
            "x": "QUEUED",
        }
        assert factory.call_args.kwargs == {"profile": "lab", "instance": None}

        queue["job-z"] = _RuntimeJob("DONE", "0" * 12, "0" * 6)
        del queue["job-x"]
        assert main(["jobs", "fetch", str(run.path)]) == 1  # x could not be asked for
        partial = json.loads(capsys.readouterr().out)
        assert partial["fetched"] == ["z"] and "error" not in partial["jobs"]["z"]
        assert (partial["jobs"]["x"]["status"], partial["jobs"]["x"]["error"]) == (
            "QUEUED",
            "job-x: KeyError: 'job-x'",
        )
        assert main(["jobs", "status", str(run.path)]) == 0
        assert json.loads(capsys.readouterr().out)["jobs"]["x"]["status"] == "QUEUED"

        queue["job-x"] = _RuntimeJob("DONE", "0" * 12, "0" * 6)
        assert main(["jobs", "fetch", str(run.path)]) == 0
        fetched = json.loads(capsys.readouterr().out)

        # The exit status tells what failed in this command, not in an earlier one.
        queue.clear()
        assert main(["jobs", "fetch", str(run.path), "--refetch"]) == 1
        assert main(["jobs", "fetch", str(run.path)]) == 0  # all the counts are here
        capsys.readouterr()
    assert fetched["fetched"] == ["x"] and "error" not in fetched["jobs"]["x"]
    reloaded = load_run(run.path)
    assert [r.status for r in reloaded.manifest.jobs] == ["DONE", "DONE"]
    assert reloaded.load_counts("z") == {"000000 000000000000": 4}
    assert reloaded.manifest.job("z").usage_seconds == 1.5


# ----------------------------------------------------------- experiment files
def test_experiment_files_are_validated_strictly() -> None:
    pilot = load_experiment_file(ROOT / "tools" / "configs" / "pilot_heavy_hex_fez.json")
    assert [p["spins"] for p in pilot["patches"]] == [6, 14]
    assert (pilot["betas"], pilot["bases"], pilot["input"]) == (
        [0.5, 1.0, 1.5],
        ["ancilla", "z", "x"],
        "measure_plus",
    )
    ionq = load_experiment_file(ROOT / "tools" / "configs" / "ionq_2x2_random_basis.json")
    assert ionq["provider_options"]["noise_model"] == "aria-1" and ionq["bases"] == ["z", "x"]
    control = load_experiment_file(
        ROOT / "tools" / "configs" / "pilot_heavy_hex_fez_static_control.json"
    )
    assert (control["input"], control["betas"], control["bases"]) == ("basis", [1.0], ["z", "x"])
    assert control["patches"][0]["basis_bits"] == [1, 0, 0, 1, 0, 0]
    for path in sorted((ROOT / "tools" / "configs").glob("*.json")):
        load_experiment_file(path)  # every shipped file validates

    base = {
        "schema": "gauge-ite-experiment/1",
        "name": "t",
        "provider": "planted",
        "backend": "fake_fez",
        "shots": 10,
        "betas": [1.0],
        "patches": [{"type": "heavy_hex", "spins": 6}],
    }
    assert validate_experiment_file(base)["calibration"] is True
    assert validate_experiment_file(base)["gate_order"] == "pinned"
    assert validate_experiment_file({**base, "gate_order": "compact"})["gate_order"] == "compact"
    bad = [
        ({"shot": 5}, r"Unknown experiment key\(s\) \['shot'\]"),
        ({"profile_token": "x"}, "looks like a credential"),
        ({"provider_options": {"api_key": "x"}}, "looks like a credential"),
        ({"patches": [{"type": "heavy_hex", "spins": 6, "qubits": 3}]}, r"unknown key\(s\)"),
        ({"input": "basis"}, "basis_bits is required"),
        ({"gate_order": "layered"}, "gate_order must be one of"),
        ({"provider": "ionq"}, "heavy_hex patches run with provider"),
        ({"backend": "auto"}, "need backend"),
        ({"schema": "v0"}, "schema must be"),
        ({"betas": [0.0]}, "positive"),
        ({"provider_options": {"noise_model": "a"}}, "Unknown provider option"),
    ]
    for change, message in bad:
        with pytest.raises(ValueError, match=message):
            validate_experiment_file({**base, **change})


def test_experiment_runner_dry_run_and_planted_rehearsal(tmp_path) -> None:
    experiment = {
        "schema": "gauge-ite-experiment/1",
        "name": "mini",
        "provider": "ibm",
        "backend": "fake_fez",
        "shots": 1000,
        "betas": [1.0],
        "bases": ["z"],
        "patches": [{"type": "heavy_hex", "spins": 6}],
        "optimization_level": 1,
    }
    explode = AssertionError("dry run must not submit")
    with mock.patch.object(IBMRuntimeExecutor, "submit_plan", side_effect=explode):
        (row,) = run_experiment_file(experiment, output_root=tmp_path, stamp="T")
    assert row["run_dir"].endswith("T-mini-01-hh6-beta1") and row["dynamic"] and not row["submitted"]
    run = load_run(row["run_dir"])
    assert run.manifest.compile_stats["z"]["swap_count"] == 0 and not run.manifest.jobs
    estimate = run.manifest.compile_stats["z"]["metadata"]["qpu_time_estimate"]["seconds"]
    assert (row["jobs"], row["swap_count"], row["problems"]) == (1, 0, {})
    assert row["qpu_time_estimate_seconds"] == pytest.approx(estimate) and 0.2 < estimate < 0.3
    assert run.manifest.bundle["heavy_hex_gate_order"] == "pinned"
    assert row["predicted_energy"] == pytest.approx(_hexagon_energy(1.0))

    rehearsal = {**experiment, "provider": "planted", "bases": ["ancilla", "z", "x"]}
    rehearsal.update(shots=4000, betas=[0.5, 1.5], optimization_level=None)
    rows = run_experiment_file(rehearsal, submit=True, output_root=tmp_path / "planted")
    assert [r["beta"] for r in rows] == [0.5, 1.5]
    for row in rows:
        assert row["submitted"] and row["status"] == {"ancilla": "DONE", "z": "DONE", "x": "DONE"}
        assert (row["jobs"], row["swap_count"], row["qpu_time_estimate_seconds"]) == (3, None, None)
        assert row["measured_energy"] == pytest.approx(_hexagon_energy(row["beta"]), abs=0.2)
        summary = json.loads((Path(row["run_dir"]) / "analysis" / "summary.json").read_text())
        assert summary["planted_max_abs_z_score"] < 4.0
        assert summary["predictions"]["energy"] == pytest.approx(row["predicted_energy"])


def test_experiment_runner_avoids_directory_collisions_and_prechecks_paths(tmp_path) -> None:
    experiment = {
        "schema": "gauge-ite-experiment/1",
        "name": "grid",
        "provider": "planted",
        "shots": 40,
        "betas": [1.0000001, 1.0000002],
        "bases": ["z"],
        "patches": [
            {"type": "rectangular", "rows": 3, "cols": 3, "boundary": "open"},
            {"type": "rectangular", "rows": 3, "cols": 3, "boundary": "periodic"},
        ],
    }
    fresh = tmp_path / "fresh"
    rows = run_experiment_file(experiment, submit=True, output_root=fresh, stamp="T")
    names = [Path(row["run_dir"]).name for row in rows]
    assert names == [
        "T-grid-01-3x3-beta1",
        "T-grid-02-3x3-beta1",
        "T-grid-03-3x3-beta1",
        "T-grid-04-3x3-beta1",
    ]
    assert len(set(names)) == 4
    assert [row["beta"] for row in rows] == [1.0000001, 1.0000002, 1.0000001, 1.0000002]
    assert rebuild_bundle(rows[0]["run_dir"]).spec.lattice.boundary == "open"
    assert rebuild_bundle(rows[2]["run_dir"]).spec.lattice.boundary == "periodic"

    existing_root = tmp_path / "existing"
    existing = existing_root / "T-grid-02-3x3-beta1"
    existing.mkdir(parents=True)
    explode = AssertionError("must not submit when a later target directory exists")
    with mock.patch.object(PlantedExecutor, "submit", side_effect=explode):
        with pytest.raises(FileExistsError, match="T-grid-02-3x3-beta1"):
            run_experiment_file(experiment, submit=True, output_root=existing_root, stamp="T")
    assert list(existing_root.iterdir()) == [existing]


@pytest.mark.parametrize("refused", ["too-large", "locked"])
def test_experiment_runner_checks_every_run_before_the_first_job(tmp_path, refused) -> None:
    """The first run is fine, but the second one cannot be sent, so nothing is."""

    experiment = {
        "schema": "gauge-ite-experiment/1",
        "name": "two",
        "provider": "planted",
        "backend": "fake_fez",
        "shots": 40,
        "betas": [1.0],
        "bases": ["z"],
        "patches": [
            {"type": "heavy_hex", "spins": 6},
            {"type": "heavy_hex", "spins": 90 if refused == "too-large" else 10},
        ],
    }
    answers = [None, PermissionError("locked")] if refused == "locked" else [None]
    with (
        mock.patch.object(PlantedExecutor, "check_for_run", side_effect=answers) as check,
        mock.patch.object(PlantedExecutor, "submit") as submit,
        pytest.raises((ValueError, PermissionError), match="90 spins|locked"),
    ):
        run_experiment_file(experiment, submit=True, output_root=tmp_path, stamp="T")
    submit.assert_not_called()
    assert check.call_count == len(answers)
    assert all(load_run(path).manifest.jobs == () for path in tmp_path.iterdir())


def test_experiment_runner_checks_the_size_of_every_ionq_circuit_first(tmp_path) -> None:
    """IonQ circuits are compiled when they are sent, so their size is checked before."""

    pytest.importorskip("qiskit_ionq")
    experiment = {
        "schema": "gauge-ite-experiment/1",
        "name": "sizes",
        "provider": "ionq",
        "backend": "qpu.aria-1",
        "shots": 40,
        "betas": [1.0],
        "bases": ["z"],
        "patches": [{"type": "rectangular", "rows": 2, "cols": cols} for cols in (2, 3)],
        "provider_options": {"input_instances": 2},
    }
    device = mock.Mock(num_qubits=12)  # enough for 4 spins and 8 ancillas, not for 6 and 13
    provider = SimpleNamespace(get_backend=lambda name: device)
    with (
        mock.patch("qiskit_ionq.IonQProvider", return_value=provider),
        pytest.raises(ValueError, match="need 19 qubits, but 'qpu.aria-1' has 12"),
    ):
        run_experiment_file(experiment, submit=True, output_root=tmp_path, stamp="T")
    device.run.assert_not_called()
    assert [load_run(path).manifest.jobs for path in tmp_path.iterdir()] == [(), ()]


def test_experiment_runner_saves_notes_and_predictions_for_zero_input(tmp_path) -> None:
    experiment = {
        "schema": "gauge-ite-experiment/1",
        "name": "zero",
        "description": "What it measures.",
        "notes": "How to run it.",
        "provider": "aer",
        "shots": 4000,
        "betas": [1.0],
        "patches": [{"type": "rectangular", "rows": 1, "cols": 3}],
        "protocol": {"input_mode": "zero"},
    }
    (row,) = run_experiment_file(experiment, submit=True, output_root=tmp_path, stamp="T")
    run = load_run(row["run_dir"])
    assert run.manifest.notes == "What it measures.\nHow to run it."
    assert run.load_predictions()["energy"] == row["predicted_energy"]
    summary = json.loads((run.path / "analysis" / "summary.json").read_text())
    assert summary["planted_max_abs_z_score"] < 4.0


def test_run_preflight_sums_jobs_swaps_and_qpu_estimates() -> None:
    metadata = {
        "qpu_time_estimate": {"seconds": 1.0},
        "readout_calibration": {"qpu_time_estimate_seconds": 2.0},
    }
    ibm = {"swap_count": 0, "problems": [], "metadata": metadata}
    routed = {**ibm, "swap_count": 2, "problems": ["routing inserted 2 SWAP gate(s)"]}
    assert run_preflight({"z": ibm, "x": routed}) == {
        "jobs": 2,
        "swap_count": 2,
        "problems": {"x": ["routing inserted 2 SWAP gate(s)"]},
        "qpu_time_estimate_seconds": 6.0,
    }
    no_estimate = {**ibm, "metadata": {**metadata, "readout_calibration": {"qubits": [0]}}}
    assert run_preflight({"z": ibm, "x": no_estimate})["qpu_time_estimate_seconds"] is None
    ionq = {"num_jobs": 4, "num_instances": 32, "problems": [], "metadata": {}}
    assert run_preflight({"z": ionq}) == {
        "jobs": 4,
        "swap_count": None,
        "problems": {},
        "qpu_time_estimate_seconds": None,
    }
    assert run_preflight({})["jobs"] == 0 and run_preflight({})["qpu_time_estimate_seconds"] is None


def test_run_experiment_script_prints_rows_and_a_preflight_line(tmp_path, capsys) -> None:
    spec = importlib.util.spec_from_file_location(
        "run_experiment", ROOT / "tools" / "run_experiment.py"
    )
    script = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(script)
    experiment = tmp_path / "mini.json"
    experiment.write_text(
        json.dumps(
            {
                "schema": "gauge-ite-experiment/1",
                "name": "mini",
                "provider": "ibm",
                "backend": "fake_fez",
                "shots": 1000,
                "betas": [0.5, 1.0],
                "bases": ["z", "x"],
                "patches": [{"type": "heavy_hex", "spins": 6}],
                "optimization_level": 1,
                "provider_options": {"readout_calibration": True},
            }
        )
    )
    explode = AssertionError("dry run must not submit")
    with mock.patch.object(IBMRuntimeExecutor, "submit_plan", side_effect=explode):
        assert script.main([str(experiment), "--output-root", str(tmp_path / "runs")]) == 0
    captured = capsys.readouterr()
    rows = json.loads(captured.out)
    assert [row["jobs"] for row in rows] == [2, 2] and all(row["problems"] == {} for row in rows)
    total = sum(row["qpu_time_estimate_seconds"] for row in rows)
    assert 2.8 < total < 3.3  # 4 jobs x (~0.25 s experiment + ~0.50 s calibration pair)
    assert captured.err.strip() == (
        f"preflight: 2 run(s), 4 job(s), 0 SWAP(s), QPU time ~{total:.1f} s plus per-job "
        "overhead; runs with problems: none"
    )
    rows[1]["problems"] = {"z": ["routing inserted 1 SWAP gate(s)"]}
    rows[1]["qpu_time_estimate_seconds"] = None
    assert script.preflight_line(rows).endswith("QPU time unknown; runs with problems: hh6@1.0")


@pytest.mark.slow
def test_shipped_experiment_files_dry_run_offline(tmp_path) -> None:
    explode = AssertionError("dry run must not submit")
    with mock.patch.object(IBMRuntimeExecutor, "submit_plan", side_effect=explode):
        pilot = run_experiment_file(
            ROOT / "tools" / "configs" / "pilot_heavy_hex_fez.json", output_root=tmp_path
        )
    assert [(r["patch"], r["beta"]) for r in pilot] == [
        (patch, beta) for patch in ("hh6", "hh14") for beta in (0.5, 1.0, 1.5)
    ]
    for row in pilot:
        stats = load_run(row["run_dir"]).manifest.compile_stats
        assert all(s["swap_count"] == 0 and not s["problems"] for s in stats.values())
        assert (row["jobs"], row["swap_count"], row["problems"]) == (3, 0, {})
    # 18 jobs x (~1.0 s experiment + ~2.0 s same-job calibration) at 4000 shots on FakeFez
    assert 50.0 < sum(row["qpu_time_estimate_seconds"] for row in pilot) < 60.0
    with mock.patch("qiskit_ionq.IonQProvider", side_effect=AssertionError("no IonQ provider")):
        (ionq,) = run_experiment_file(
            ROOT / "tools" / "configs" / "ionq_2x2_random_basis.json", output_root=tmp_path
        )
    all_stats = load_run(ionq["run_dir"]).manifest.compile_stats
    stats = all_stats["z"]
    assert (stats["num_qubits"], stats["num_instances"]) == (12, 32)
    assert ionq["jobs"] == sum(s["num_jobs"] for s in all_stats.values())
    assert ionq["qpu_time_estimate_seconds"] is None


# ------------------------------------------------------------ planted, misc
def test_planted_provider_and_rough_qpu_estimates(capsys) -> None:
    executor = create_executor(ExecutionConfig(provider="planted", shots=100, seed=3))
    assert isinstance(executor, PlantedExecutor) and (executor.shots, executor.seed) == (100, 3)
    with pytest.raises(ValueError, match="accepted options: none"):
        ExecutionConfig(provider="planted", provider_options={"noise_model": "aria-1"})
    with pytest.raises(ValueError, match="runs offline"):
        create_executor(ExecutionConfig(provider="planted", profile="lab"))
    argv = ["run", "--provider", "planted", "--rows", "1", "--cols", "2", "--steps", "1"]
    assert main([*argv, "--shots", "200"]) == 0
    assert "provider=planted, backend=planted, job_id=planted-ancilla-" in (
        capsys.readouterr().out
    )

    circuit = SimpleNamespace(estimate_duration=lambda target, unit: 2e-6)
    backend = SimpleNamespace(target=object(), default_rep_delay=250e-6)
    assert qpu_time_estimate(circuit, backend, 1000)["seconds"] == 0.252
    assert qpu_time_estimate(circuit, SimpleNamespace(target=object()), 1000) is None

    def broken(target, unit):
        raise RuntimeError("no durations")

    assert qpu_time_estimate(SimpleNamespace(estimate_duration=broken), backend, 10) is None


def test_package_import_loads_no_provider_sdk() -> None:
    code = (
        "import sys\n"
        "import gauge_simulation as package\n"
        "assert package.create_run and package.IonQExecutor and package.IBMRuntimeExecutor\n"
        "print(sorted(m for m in ('qiskit_ibm_runtime', 'qiskit_ionq') if m in sys.modules))\n"
    )
    result = subprocess.run(
        [sys.executable, "-c", code], cwd=ROOT, capture_output=True, text=True, timeout=120
    )
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == "[]"
