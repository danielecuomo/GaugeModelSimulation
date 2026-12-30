"""``gauge-ite jobs submit`` and ``jobs list``: continue a saved run from the command line.

The provider stand-ins record every job they are given. Nothing contacts a provider or
runs a circuit.
"""

from __future__ import annotations

from dataclasses import replace
import json
import shutil
from types import SimpleNamespace

import pytest
from qiskit.providers.fake_provider import GenericBackendV2
from qiskit.transpiler import CouplingMap, generate_preset_pass_manager
from qiskit_aer import AerSimulator
from qiskit_ibm_runtime.fake_provider import FakeFez

from gauge_simulation import ITEProtocol, TFIMSpec
from gauge_simulation.backends import DeviceLikeEmulator
from gauge_simulation.circuits import build_tfim_circuit
from gauge_simulation.cli import main
from gauge_simulation.executors import AerExecutor, IBMRuntimeExecutor, IonQExecutor
from gauge_simulation.executors.base import ExecutionJob
from gauge_simulation.executors.ibm import parse_emulator_name, plan_qpu_seconds
from gauge_simulation.planted import PlantedExecutor
from gauge_simulation.runs import (
    bases_to_submit,
    create_run,
    executor_for_run,
    load_run,
    stats_to_submit,
)

SETTINGS = {"shots": 60, "optimization_level": 2}
IBM_SETTINGS = {
    **SETTINGS,
    "seed_transpiler": 7,
    "initial_layout": (0, 1, 2, 3, 4),
    "sampler_options": {"twirling": {"enable_measure": True}},
}
IONQ_SETTINGS = {**SETTINGS, "seed": 11, "input_instances": 2, "noise_model": "aria-1"}


class _Provider:
    """Accepts every job; ``outcomes`` are the statuses of the first ones (then QUEUED)."""

    def __init__(self) -> None:
        self.outcomes: list[str] = []
        self.sent: list[dict] = []

    def accept(self, **job) -> SimpleNamespace:
        self.sent.append(job)
        number = len(self.sent)
        outcome = self.outcomes.pop(0) if self.outcomes else "QUEUED"
        if outcome == "TIMEOUT":
            raise RuntimeError("The provider did not answer.")
        return SimpleNamespace(job_id=lambda: f"job-{number}", status=lambda: outcome)


class _IBMDevice(GenericBackendV2):
    def __init__(self, name: str) -> None:
        super().__init__(8, coupling_map=CouplingMap.from_line(8), seed=5)
        self.name = name


_IBMDevice.__module__ = "qiskit_ibm_runtime.ibm_backend"  # counts as a real device


@pytest.fixture
def provider(monkeypatch) -> _Provider:
    log = _Provider()

    class Sampler:
        def __init__(self, mode=None, options=None) -> None:
            self.mode, self.options = mode, options

        def run(self, pubs, *, shots=None):
            return log.accept(device=self.mode.name, shots=shots, options=self.options)

    class IonQDevice(AerSimulator):
        def run(self, run_input, **options):
            circuits = len(run_input) if isinstance(run_input, list) else 1
            return log.accept(device="simulator", circuits=circuits, **options)

    service = SimpleNamespace(backend=lambda name, **_: _IBMDevice(name))
    monkeypatch.setattr(IBMRuntimeExecutor, "service", service)
    monkeypatch.setattr(
        IBMRuntimeExecutor,
        "_runtime_classes",
        lambda self: (None, Sampler, generate_preset_pass_manager),
    )
    monkeypatch.setattr(IonQExecutor, "_resolve_backend", lambda self: IonQDevice())
    return log


def _saved_run(tmp_path, name: str):
    """A dry run, as reviewed before the submission."""

    if name == "ibm":
        protocol = ITEProtocol(beta=0.75, input_mode="basis", basis_bits=(0, 1))
        executor = IBMRuntimeExecutor(backend="ibm_alpha", **IBM_SETTINGS)
    else:
        protocol = ITEProtocol(beta=0.75)
        executor = IonQExecutor("simulator", **IONQ_SETTINGS)
    bundle = build_tfim_circuit(TFIMSpec.rectangular(1, 2), protocol)
    return create_run(bundle, executor, root=tmp_path, run_id=name, include_calibration=False)


def _submit(run, capsys, *options: str) -> dict:
    assert main(["jobs", "submit", str(run.path), *options]) == 0
    return json.loads(capsys.readouterr().out)


@pytest.mark.parametrize("name", ["ibm", "ionq"])
def test_submit_sends_the_reviewed_run_once_and_only_with_the_flag(
    name, tmp_path, capsys, provider
) -> None:
    run = _saved_run(tmp_path, name)
    report = _submit(run, capsys)
    assert provider.sent == [] and not load_run(run.path).manifest.jobs
    assert report["to_submit"]["bases"] == ["z", "x"] and not report["submitted"]
    assert report["to_submit"]["shots"] == {"z": 60, "x": 60} and "--submit" in report["next_step"]

    report = _submit(run, capsys, "--submit")
    assert report["submitted"] and set(report["jobs"]) == {"z", "x"}
    assert report["next_step"] == f"gauge-ite jobs fetch {run.path}"
    assert len(provider.sent) == report["to_submit"]["jobs"] == sum(
        len(row["job_ids"]) for row in report["jobs"].values()
    )
    created = run.manifest
    for record in load_run(run.path).manifest.jobs:
        settings = record.metadata["run_settings"]
        assert settings["shots"] == 60 and settings["optimization_level"] == 2
        assert {key: settings[key] for key in created.provider_options} == created.provider_options

    report = _submit(run, capsys, "--submit")  # both bases have live jobs
    assert report["to_submit"]["bases"] == [] and not report["submitted"]
    assert len(provider.sent) == sum(len(row["job_ids"]) for row in report["jobs"].values())


def test_submit_repeats_only_what_is_asked(tmp_path, capsys, provider) -> None:
    run = _saved_run(tmp_path, "ibm")
    provider.outcomes = ["QUEUED", "TIMEOUT"]
    with pytest.raises(SystemExit):
        main(["jobs", "submit", str(run.path), "--submit"])
    with pytest.raises(SystemExit):  # x may have arrived: ask before it is paid twice
        main(["jobs", "submit", str(run.path), "--submit"])
    assert "may already have accepted the job" in capsys.readouterr().err
    assert len(provider.sent) == 2

    assert _submit(run, capsys, "--resubmit", "x")["to_submit"]["bases"] == ["x"]
    report = _submit(run, capsys, "--resubmit", "x", "--submit")
    assert report["jobs"]["x"]["job_ids"] == ["job-3"] and len(provider.sent) == 3
    assert _submit(run, capsys, "--resubmit", "x", "--submit")["to_submit"]["bases"] == []

    report = _submit(run, capsys, "--rerun", "z", "--submit")
    assert report["to_submit"]["bases"] == ["z"] and report["to_submit"]["jobs"] == 1
    assert report["jobs"]["z"]["job_ids"] == ["job-4"]
    assert [job["options"] for job in provider.sent] == [provider.sent[0]["options"]] * 4
    with pytest.raises(SystemExit):
        main(["jobs", "submit", str(run.path), "--rerun", "ancilla"])
    assert "does not have the bases ['ancilla']" in capsys.readouterr().err


def test_submit_repeats_only_the_missing_jobs_of_a_basis(tmp_path, capsys, provider) -> None:
    # The seeded ideal IonQ simulator gets one job per input instance: four for this basis.
    executor = IonQExecutor("simulator", shots=60, input_instances=4, seed=11)
    bundle = build_tfim_circuit(TFIMSpec.rectangular(1, 2), ITEProtocol(beta=0.75))
    run = create_run(bundle, executor, bases=["z"], root=tmp_path, run_id="groups")
    assert _submit(run, capsys)["to_submit"]["jobs"] == 4
    provider.outcomes = ["QUEUED", "QUEUED", "TIMEOUT"]
    with pytest.raises(SystemExit):
        main(["jobs", "submit", str(run.path), "--submit"])
    capsys.readouterr()
    assert len(provider.sent) == 3
    assert _submit(run, capsys, "--resubmit", "z")["to_submit"]["jobs"] == 2
    report = _submit(run, capsys, "--resubmit", "z", "--submit")
    assert report["jobs"]["z"]["job_ids"] == ["job-1", "job-2", "job-4", "job-5"]


def test_a_local_run_is_analysed_at_once_and_not_repeated(tmp_path, capsys, monkeypatch) -> None:
    common = ["heavy-hex", "--spins", "6", "--bases", "z,x", "--output-root", str(tmp_path)]
    assert main([*common, "--save", "--run-name", "local"]) == 0
    run_dir = json.loads(capsys.readouterr().out)["run_dir"]
    planted = PlantedExecutor(shots=4000, seed=11)  # stands in for the slow noisy simulation
    monkeypatch.setattr(
        IBMRuntimeExecutor,
        "submit_plan",
        lambda self, bundle, plan: planted.submit(bundle, plan.basis),
    )
    assert main(["jobs", "submit", run_dir, "--submit", "--format", "text"]) == 0
    text = capsys.readouterr().out
    assert "Submitted: z, x (2 job(s), 4000 shots per basis" in text and "Raw energy" in text
    counts = load_run(run_dir).load_counts("z")
    assert main(["jobs", "submit", run_dir, "--submit", "--format", "text"]) == 0
    assert "Nothing to submit" in capsys.readouterr().out
    assert load_run(run_dir).load_counts("z") == counts

    # Only the named basis is repeated, and only a basis without counts is needed.
    job_x = load_run(run_dir).manifest.job("x")
    assert main(["jobs", "submit", run_dir, "--rerun", "z", "--submit"]) == 0
    assert json.loads(capsys.readouterr().out)["to_submit"]["bases"] == ["z"]
    repeated = load_run(run_dir)
    assert repeated.manifest.job("x") == job_x and repeated.has_counts("x")
    repeated.counts_path("x").unlink()
    assert main(["jobs", "submit", run_dir, "--submit"]) == 0
    assert json.loads(capsys.readouterr().out)["to_submit"]["bases"] == ["x"]
    assert load_run(run_dir).has_counts("x")


def _local_backend(name: str) -> GenericBackendV2:
    backend = GenericBackendV2(8, coupling_map=CouplingMap.from_line(8), seed=5)
    backend.name = name
    return backend


@pytest.mark.parametrize(
    "executor",
    [
        lambda: AerExecutor(shots=60, seed=1),
        lambda: PlantedExecutor(shots=60, seed=1),
        lambda: IBMRuntimeExecutor(backend=_local_backend("ibm_alpha"), shots=60),
        lambda: IBMRuntimeExecutor(backend=_local_backend("fake_mine"), shots=60),
        lambda: IBMRuntimeExecutor(backend=_local_backend("emulator_fake_fez_no_idle"), shots=60),
        lambda: IBMRuntimeExecutor(
            backend=DeviceLikeEmulator(FakeFez(), idle_noise=False), shots=60
        ),
        lambda: IonQExecutor(AerSimulator(), shots=60),
    ],
    ids=["aer", "planted", "name of a device", "own name", "own emulator", "own noise", "ionq"],
)
def test_a_run_that_cannot_be_submitted_is_refused_in_the_preview(
    executor, tmp_path, capsys, provider
) -> None:
    bundle = build_tfim_circuit(TFIMSpec.rectangular(1, 2), ITEProtocol(beta=0.75))
    run = create_run(
        bundle, executor(), root=tmp_path, run_id="simulated", include_calibration=False
    )
    for options in ([], ["--submit"]):
        with pytest.raises(SystemExit):
            main(["jobs", "submit", str(run.path), *options])
        assert "cannot be submitted from its folder alone" in capsys.readouterr().err
    assert provider.sent == []


def test_the_preview_refuses_a_failed_job_without_its_settings(tmp_path, capsys, provider) -> None:
    run = _saved_run(tmp_path, "ibm")
    provider.outcomes = ["ERROR"]
    _submit(run, capsys, "--submit")
    old = load_run(run.path)  # as an earlier version saved it
    jobs = [
        replace(job, metadata={**job.metadata, "run_settings": None}) for job in old.manifest.jobs
    ]
    old.manifest = replace(old.manifest, jobs=tuple(jobs))
    old.save()
    for options in ([], ["--submit"]):
        with pytest.raises(SystemExit):
            main(["jobs", "submit", str(run.path), *options])
        assert "does not store the settings" in capsys.readouterr().err
    assert _submit(run, capsys, "--rerun", "z")["to_submit"]["bases"] == ["z"]
    assert len(provider.sent) == 2


def test_the_text_report_of_a_submission_names_its_jobs(
    tmp_path, capsys, monkeypatch, provider
) -> None:
    device = type("IBMFez", (FakeFez,), {"__module__": _IBMDevice.__module__})()
    device.name = "ibm_fez"
    service = SimpleNamespace(backend=lambda name, **_: device)
    monkeypatch.setattr(IBMRuntimeExecutor, "service", service)
    command = ["heavy-hex", "--backend", "ibm_fez", "--spins", "6", "--bases", "z,x", "--submit"]
    assert main([*command, "--format", "text", "--output-root", str(tmp_path)]) == 0
    text = capsys.readouterr().out
    assert "Submitted z: job-1" in text and "Submitted x: job-2" in text
    assert len(provider.sent) == 2


def test_the_preview_shows_the_shots_and_the_time_of_the_jobs_it_would_send(
    tmp_path, capsys, monkeypatch, provider
) -> None:
    device = type("IBMFez", (FakeFez,), {"__module__": _IBMDevice.__module__})()
    device.name = "ibm_fez"
    service = SimpleNamespace(backend=lambda name, **_: device)
    monkeypatch.setattr(IBMRuntimeExecutor, "service", service)
    command = ["heavy-hex", "--backend", "ibm_fez", "--spins", "6", "--bases", "z,x", "--save"]
    assert main([*command, "--shots", "200", "--seed", "7", "--output-root", str(tmp_path)]) == 0
    dry_run = json.loads(capsys.readouterr().out)
    run = load_run(dry_run["run_dir"])
    plan = _submit(run, capsys)["to_submit"]
    assert plan["shots"] == {"z": 200, "x": 200}
    assert plan["qpu_time_estimate_seconds"] == dry_run["qpu_time_estimate_seconds"]
    _submit(run, capsys, "--submit")

    # A repetition in Python with 100 times the shots fails: a retry keeps its settings.
    settings = {"backend": "ibm_fez", "submit": True, "seed_transpiler": 7}
    more_shots = IBMRuntimeExecutor(shots=20_000, optimization_level=1, **settings)
    provider.outcomes = ["ERROR"]
    load_run(run.path).submit(more_shots, rerun=["z"])
    plan = _submit(run, capsys)["to_submit"]
    seconds = plan_qpu_seconds(more_shots.compile(run.rebuild_bundle(), "z").metadata)
    assert plan["bases"] == ["z"] and plan["shots"] == {"z": 20_000}
    assert plan["qpu_time_estimate_seconds"] == pytest.approx(seconds, rel=0.02) and seconds > 1
    assert main(["jobs", "submit", str(run.path), "--rerun", "x", "--format", "text"]) == 0
    assert "2 job(s), 20000 shots for z and 200 shots for x, about 5." in capsys.readouterr().out
    _submit(run, capsys, "--submit")
    assert provider.sent[-1]["shots"] == 20_000

    # Another optimization level gives other circuits, which the dry run did not measure.
    provider.outcomes = ["ERROR"]
    other = IBMRuntimeExecutor(shots=200, optimization_level=2, **settings)
    load_run(run.path).submit(other, rerun=["z"])
    plan = _submit(run, capsys)["to_submit"]
    assert plan["shots"] == {"z": 200} and plan["jobs"] == 1
    assert plan["qpu_time_estimate_seconds"] is None and plan["swap_count"] is None


@pytest.mark.parametrize("name", ["ibm", "ionq"])
def test_the_preview_of_a_retry_keeps_the_numbers_of_the_dry_run(
    name, tmp_path, capsys, provider
) -> None:
    run = _saved_run(tmp_path, name)
    before = _submit(run, capsys)["to_submit"]
    provider.outcomes = ["ERROR"] * 20
    _submit(run, capsys, "--submit")
    assert _submit(run, capsys)["to_submit"] == before


@pytest.mark.parametrize(
    ("shots", "rerun_shots", "inputs", "noise_model", "outcomes", "sent"),
    [
        (61, None, 2, "ideal", ["DONE", "ERROR"], [(1, 30)]),
        (63, None, 4, "aria-1", ["ERROR", "DONE"], [(3, 16)]),  # the other job: 1 input, 15 shots
        (3, 10, 4, "ideal", ["DONE"] * 4 + ["ERROR"], [(1, 3)]),
        (3, 10, 4, "ideal", ["DONE"] * 3 + ["ERROR"] * 4, [(1, 3), (1, 3), (1, 2), (1, 2)]),
    ],
)
def test_the_preview_of_an_ionq_retry_counts_what_the_provider_receives(
    shots, rerun_shots, inputs, noise_model, outcomes, sent, tmp_path, capsys, provider
) -> None:
    settings = {"input_instances": inputs, "seed": 11, "noise_model": noise_model, "submit": True}
    bundle = build_tfim_circuit(TFIMSpec.rectangular(1, 2), ITEProtocol(beta=0.75))
    executor = IonQExecutor("simulator", shots=shots, **settings)
    run = create_run(bundle, executor, bases=["z"], root=tmp_path, run_id="part")
    provider.outcomes = list(outcomes)
    _submit(run, capsys, "--submit")
    if rerun_shots is not None:
        load_run(run.path).submit(IonQExecutor(shots=rerun_shots, **settings), rerun=["z"])
    provider.sent.clear()

    plan = _submit(run, capsys)["to_submit"]
    run = load_run(run.path)
    stats = stats_to_submit(run, bases_to_submit(run))["z"]
    assert provider.sent == []
    _submit(run, capsys, "--submit")
    assert [(job["circuits"], job["shots"]) for job in provider.sent] == sent
    circuits, total = sum(row[0] for row in sent), sum(row[0] * row[1] for row in sent)
    assert (plan["jobs"], plan["shots"]) == (len(sent), {"z": total})
    assert (stats["num_jobs"], stats["shots"]) == (len(sent), total)
    assert stats["num_instances"] == sum(map(len, stats["job_groups"])) == circuits
    if "instances" in stats:  # else a circuit that the dry run did not contain
        assert sum(row["shots"] for row in stats["instances"]) == total
        assert stats["two_qubit_gates_total"] == 8 * circuits
    assert ("instances" in stats) == (circuits < 4)


def test_a_failed_simulation_ends_with_exit_code_1(tmp_path, capsys, monkeypatch) -> None:
    command = ["heavy-hex", "--spins", "6", "--bases", "z", "--output-root", str(tmp_path)]
    assert main([*command, "--save", "--run-name", "local"]) == 0
    capsys.readouterr()

    def out_of_memory(_job):
        raise RuntimeError("Insufficient memory")

    job = ExecutionJob(
        provider="ibm",
        backend="fake_fez",
        loader=out_of_memory,
        job_ids=("local-1",),
        metadata={"basis": "z", "shots": 4000},
    )
    monkeypatch.setattr(IBMRuntimeExecutor, "submit_plan", lambda *_: job)
    assert main(["jobs", "submit", str(tmp_path / "local"), "--submit"]) == 1
    assert "Insufficient memory" in json.loads(capsys.readouterr().out)["jobs"]["z"]["error"]


def test_the_executor_of_a_saved_run_is_locked_unless_asked(tmp_path) -> None:
    run = _saved_run(tmp_path, "ionq")
    assert not executor_for_run(run.manifest).hardware_submission_enabled
    executor = executor_for_run(run.manifest, submit=True)
    assert executor.hardware_submission_enabled
    assert (executor.shots, executor.seed, executor.input_instances) == (60, 11, 2)


@pytest.mark.parametrize(
    "name, expected",
    [("emulator_fake_fez", ("fake_fez", "alap")), ("emulator_ibm_fez_asap", ("ibm_fez", "asap"))],
)
def test_the_emulator_name_of_a_saved_run_is_understood(name, expected) -> None:
    assert parse_emulator_name(name) == expected


@pytest.mark.parametrize("name", ["emulator_", "emulator__asap", "Emulator_auto"])
def test_an_emulator_name_without_a_device_is_refused(name) -> None:
    with pytest.raises(ValueError, match="Name the emulated device"):
        parse_emulator_name(name)


def test_list_shows_every_run_of_a_folder(tmp_path, capsys, provider) -> None:
    first, second = _saved_run(tmp_path, "ibm"), _saved_run(tmp_path, "ionq")
    for run, day in ((first, 1), (second, 2)):
        run.manifest = replace(run.manifest, created_utc=f"2026-12-0{day}T10:00:00Z")
        run.save()
    _submit(first, capsys, "--submit")
    (tmp_path / "broken").mkdir()
    (tmp_path / "broken" / "manifest.json").write_text("{")
    (tmp_path / "no-run").mkdir()
    for name, text in (("cut", '{"counts": {'), ("empty", "[]")):
        shutil.copytree(second.path, tmp_path / name)
        (tmp_path / name / "counts").mkdir(exist_ok=True)
        (tmp_path / name / "counts" / "z.json").write_text(text)
    manifest = json.loads(second.manifest_path.read_text())
    damaged = {
        "null": json.dumps({**manifest, "protocol": None}),
        "list": json.dumps({**manifest, "protocol": ["beta", 0.75]}),
        "text": json.dumps({**manifest, "calibration": "text"}),
        "job": json.dumps({**manifest, "jobs": [{"basis": "z", "metadata": None}]}),
        "nested": "[" * 100_000 + "]" * 100_000,
    }
    for name, content in damaged.items():
        (tmp_path / name).mkdir()
        (tmp_path / name / "manifest.json").write_text(content)

    assert main(["jobs", "list", str(tmp_path)]) == 0
    rows = json.loads(capsys.readouterr().out)["runs"]
    assert [row["run_id"] for row in rows[:2]] == ["ionq", "ibm"]
    unreadable = {row["run_id"]: row["error"] for row in rows[2:]}
    assert set(unreadable) == {"broken", "cut", "empty", *damaged}
    assert unreadable["broken"].startswith("manifest.json: JSONDecodeError")
    assert unreadable["null"].startswith("manifest.json: ValueError: 'protocol' of a run manifest")
    assert unreadable["list"].startswith("manifest.json: ValueError: 'protocol' of a run manifest")
    assert unreadable["text"].startswith("manifest.json: ValueError: 'calibration' of a run mani")
    assert unreadable["job"].startswith("manifest.json: ValueError: 'metadata' of a job record")
    assert unreadable["nested"].startswith("manifest.json: RecursionError")
    assert unreadable["cut"].startswith("counts/z.json: JSONDecodeError")
    assert unreadable["empty"].startswith("counts/z.json: AttributeError")
    assert rows[0]["jobs"] == {"z": "NOT_SUBMITTED", "x": "NOT_SUBMITTED"}
    assert rows[1]["jobs"] == {"z": "QUEUED", "x": "QUEUED"} and rows[1]["counts"] == []
    assert (rows[1]["backend"], rows[1]["beta"], rows[1]["shots"]) == ("ibm_alpha", 0.75, 60)

    assert main(["jobs", "list", str(tmp_path), "--format", "text"]) == 0
    text = capsys.readouterr().out
    assert "z QUEUED, x QUEUED" in text and "z NOT_SUBMITTED, x NOT_SUBMITTED" in text
    assert text.count("\nUnreadable: ") == 8 and "Unreadable: null (manifest.json: " in text
    with pytest.raises(SystemExit):
        main(["jobs", "list", str(tmp_path / "nowhere")])
    assert "is not a folder" in capsys.readouterr().err
