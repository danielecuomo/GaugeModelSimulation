"""The jobs of a saved run keep their own settings and circuits.

A retry usually comes from a later session, whose executor can have other defaults.
The provider stand-ins record every job they are given, so a test can compare the
retried job with the original one, or a result with the job that gave it. Nothing
contacts a provider or runs a circuit.
"""

from __future__ import annotations

from dataclasses import replace
import inspect
import json
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from qiskit.primitives import BitArray, DataBin, SamplerPubResult
from qiskit.providers.fake_provider import GenericBackendV2
from qiskit.transpiler import (
    CouplingMap,
    InstructionProperties,
    Target,
    generate_preset_pass_manager,
)
from qiskit_aer import AerSimulator
from qiskit_ibm_runtime.fake_provider import FakeFez

from gauge_simulation import GaugeITEExperiment, ITEProtocol, TFIMSpec
from gauge_simulation.circuits import build_tfim_circuit
from gauge_simulation.cli import main
from gauge_simulation.executors import (
    BackendExecutor,
    ExecutionJob,
    IBMRuntimeExecutor,
    IonQExecutor,
)
from gauge_simulation.executors.base import active_qubits
from gauge_simulation.executors.ibm import backends as ibm_backends
from gauge_simulation.mitigation import ReadoutErrors, ReadoutMitigator, measured_qubits
from gauge_simulation.runs import (
    SUBMITTING,
    analyse_run,
    create_run,
    fetch_results,
    load_run,
    record_jobs,
    submit_run,
)
from gauge_simulation.workflows import heavy_hex_bundle, heavy_hex_patch, planted_predictions


class _Results(list):
    """Pseudo-random results of a job, always the same: SamplerV2 pubs, or counts (IonQ)."""

    def __init__(self, job: dict, seed: int) -> None:
        super().__init__()
        rng = np.random.default_rng(seed)
        ones = {"readout_calibration_0": 0.05, "readout_calibration_1": 0.95}
        for circuit in job["circuits"]:
            data = {
                register.name: BitArray.from_bool_array(
                    rng.random((job["shots"], register.size)) < ones.get(circuit.name, 0.3)
                )
                for register in circuit.cregs
            }
            self.append(SamplerPubResult(DataBin(**data)))

    def get_counts(self, position: int) -> dict[str, int]:
        return self[position].join_data().get_counts()


class _JobLog:
    """Records every job; ``outcomes`` are the statuses of the first ones (then QUEUED).

    It is also the executor that retrieves them, finished, in a later session.
    """

    def __init__(self, *outcomes: str) -> None:
        self.outcomes = list(outcomes)
        self.sent: list[dict] = []

    def accept(self, **job) -> SimpleNamespace:
        self.sent.append(job)
        identifier = f"job-{len(self.sent)}"
        outcome = self.outcomes.pop(0) if self.outcomes else "QUEUED"
        if outcome == "TIMEOUT":
            raise TimeoutError("The provider did not answer.")
        finished = self.retrieve_job(identifier)
        return SimpleNamespace(
            job_id=lambda: identifier, status=lambda: outcome, result=finished.result
        )

    def retrieve_job(self, identifier: str) -> SimpleNamespace:
        number = int(identifier.removeprefix("job-"))
        return SimpleNamespace(
            status=lambda: "DONE", result=lambda: _Results(self.sent[number - 1], seed=number)
        )


class _IonQDevice(AerSimulator):
    def __init__(self, log: _JobLog, name: str) -> None:
        super().__init__()
        self.log, self.device = log, name

    def run(self, run_input, **options):
        circuits = run_input if isinstance(run_input, list) else [run_input]
        return self.log.accept(device=self.device, circuits=circuits, **options)


class _IBMDevice(GenericBackendV2):
    """A line of 8 qubits; ``calibration`` seeds its error rates."""

    def __init__(self, log: _JobLog, name: str, calibration: int = 5) -> None:
        super().__init__(8, coupling_map=CouplingMap.from_line(8), seed=calibration)
        self.log, self.name = log, name


_IBMDevice.__module__ = "qiskit_ibm_runtime.ibm_backend"  # counts as a real device


class _Sampler:
    def __init__(self, mode=None, options=None) -> None:
        self.mode, self.options = mode, options

    def run(self, pubs, *, shots=None):
        return self.mode.log.accept(
            device=self.mode.name, circuits=pubs, shots=shots, options=self.options
        )


@pytest.fixture(autouse=True)
def _offline_runtime(monkeypatch) -> None:
    classes = (None, _Sampler, generate_preset_pass_manager)
    monkeypatch.setattr(IBMRuntimeExecutor, "_runtime_classes", lambda self: classes)


class _Service:
    """A Runtime service that names another least busy device every time."""

    def __init__(self, log: _JobLog, *names: str) -> None:
        self.devices = [_IBMDevice(log, name) for name in names]
        self.questions = 0

    def least_busy(self, **_) -> _IBMDevice:
        self.questions += 1
        return self.devices[(self.questions - 1) % len(self.devices)]

    def backend(self, name: str, **_) -> _IBMDevice:
        return next(device for device in self.devices if device.name == name)


def _ionq(log: _JobLog, backend: str = "simulator", **settings) -> IonQExecutor:
    provider = SimpleNamespace(get_backend=lambda name: _IonQDevice(log, name))
    return IonQExecutor(backend, submit=True, provider=provider, **settings)


def _ibm(log: _JobLog, backend: str = "ibm_alpha", **settings) -> IBMRuntimeExecutor:
    return IBMRuntimeExecutor(backend=_IBMDevice(log, backend), submit=True, **settings)


IONQ_BUNDLE = build_tfim_circuit(TFIMSpec.rectangular(1, 2), ITEProtocol(beta=0.75))
IONQ_SAVED = {"shots": 60, "input_instances": 1, "seed": 11, "noise_model": "ideal"}
IONQ_OTHER = {
    "shots": 90,
    "input_instances": 2,
    "mixed_input": "purification",
    "seed": None,
    "noise_model": "aria-1",
    "optimization_level": 0,
}
IBM_BUNDLE = build_tfim_circuit(
    TFIMSpec.rectangular(1, 2), ITEProtocol(beta=0.75, input_mode="basis", basis_bits=(0, 1))
)
IBM_SAVED = {
    "shots": 60,
    "optimization_level": 3,
    "seed_transpiler": 1,
    "initial_layout": (0, 1, 2, 3, 4),
    "sampler_options": {"twirling": {"enable_measure": True}},
    "require_swap_free": False,
}
IBM_OTHER = {
    "shots": 90,
    "optimization_level": 0,
    "seed_transpiler": 9,
    "initial_layout": (3, 4, 5, 6, 7),
    "readout_calibration": True,
}
both_providers = pytest.mark.parametrize(
    "executor, bundle, saved, other",
    [
        pytest.param(_ionq, IONQ_BUNDLE, IONQ_SAVED, IONQ_OTHER, id="ionq"),
        pytest.param(_ibm, IBM_BUNDLE, IBM_SAVED, IBM_OTHER, id="ibm"),
    ],
)
retry_options = pytest.mark.parametrize(
    "options", [{}, {"resubmit": ["x"]}], ids=["automatic", "resubmit"]
)


def _create(root, executor, bundle):
    return create_run(bundle, executor, root=root, run_id="run", include_calibration=False)


def _submit(root, executor, bundle):
    """Create a run, submit its Z and X bases with ``executor``, and return its directory."""

    run = _create(root, executor, bundle)
    submit_run(run, executor, bundle)
    return run.path


def _manifest_text(path) -> str:
    return (path / "manifest.json").read_text(encoding="utf-8")


def _kept(warnings) -> list[str]:
    """The messages about kept settings (Qiskit may add deprecation warnings of its own)."""

    messages = [str(item.message) for item in warnings]
    return [message for message in messages if "keeps its saved settings" in message]


@pytest.mark.parametrize(
    "executor, backend, saved, other, unused",
    [
        pytest.param(
            _ionq, "simulator", IONQ_SAVED, IONQ_OTHER, {"error_mitigation"}, id="ionq-simulator"
        ),
        pytest.param(
            _ionq,
            "qpu.forte-1",
            {**IONQ_SAVED, "noise_model": None, "error_mitigation": "debiasing"},
            {**IONQ_OTHER, "noise_model": None},
            {"noise_model"},
            id="ionq-qpu",
        ),
        pytest.param(_ibm, "ibm_alpha", IBM_SAVED, IBM_OTHER, set(), id="ibm"),
    ],
)
def test_every_option_of_an_executor_is_saved_and_restored(
    executor, backend, saved, other, unused
) -> None:
    """A new executor option belongs in ``run_options``."""

    original, fresh = (executor(_JobLog(), backend, **values) for values in (saved, other))
    settings, different = original.run_settings(), fresh.run_settings()
    account = {"backend", "profile", "instance", "service", "provider", "submit"}
    options = set(inspect.signature(type(original)).parameters) - account
    assert options <= set(settings)
    assert {name for name in options if settings[name] == different[name]} == unused
    assert fresh.with_run_settings(settings).run_settings() == settings


@pytest.mark.parametrize(
    "executor, broken, reason",
    [
        (_ionq, {"seed": -1}, "seed must be"),
        (_ionq, {"shots": -5}, "shots must be"),
        (_ionq, {"mixed_input": "other"}, "mixed_input must be"),
        (_ibm, {"seed_transpiler": 1.5}, "seed_transpiler must be"),
        (_ibm, {"shots": -5}, "shots must be"),
        (_ibm, {"optimization_level": 1.9}, "optimization_level must be"),
        (_ibm, {"readout_calibration": "false"}, "readout_calibration must be"),
        (_ibm, {"sampler_options": {"simulator": {"seed_simulator": "x"}}}, "seed_simulator must"),
    ],
)
def test_saved_settings_are_checked_like_new_ones(executor, broken, reason) -> None:
    fresh = executor(_JobLog())
    with pytest.raises(ValueError, match=reason):
        fresh.with_run_settings(broken)


# ------------------------------------------------- automatic retries and resubmit
@retry_options
@pytest.mark.parametrize(
    "instances, outcomes, failed",
    [(1, ["DONE", "ERROR"], 1), (3, ["DONE"] * 4 + ["ERROR", "DONE"], 4)],
    ids=["one-job", "job-groups"],
)
def test_ionq_retry_repeats_the_failed_job(tmp_path, instances, outcomes, failed, options) -> None:
    log = _JobLog(*outcomes)
    settings = {**IONQ_SAVED, "input_instances": instances}
    path = _submit(tmp_path, _ionq(log, **settings), IONQ_BUNDLE)
    before = load_run(path).manifest
    assert [before.job(basis).status for basis in ("z", "x")] == ["DONE", "ERROR"]

    with pytest.warns(UserWarning, match="Basis 'x' of run 'run' keeps its saved settings") as seen:
        submit_run(load_run(path), _ionq(log, **IONQ_OTHER), IONQ_BUNDLE, **options)
    (message,) = _kept(seen)
    for difference in ("shots=60", "seed=11", "noise_model='ideal'", "optimization_level=1"):
        assert difference in message

    assert len(log.sent) == len(outcomes) + 1  # only the failed job is sent again
    assert log.sent[-1] == log.sent[failed]
    assert log.sent[-1]["noise_model"] == "ideal" and "sampler_seed" in log.sent[-1]
    after = load_run(path).manifest
    assert after.job("z") == before.job("z")
    saved_settings = before.job("x").metadata["run_settings"]
    assert saved_settings["input_instances"] == instances and saved_settings["shots"] == 60
    assert after.job("x").metadata["run_settings"] == saved_settings
    assert after.job("x").metadata["replaced_job_ids"] == [f"job-{failed + 1}"]


@retry_options
@pytest.mark.parametrize("name", [*IBM_OTHER, "sampler_options"])
def test_ibm_retry_repeats_the_failed_job(tmp_path, name, options) -> None:
    log = _JobLog("DONE", "ERROR")
    path = _submit(tmp_path, _ibm(log, **IBM_SAVED), IBM_BUNDLE)
    before = load_run(path).manifest

    fresh = _ibm(log, **{**IBM_SAVED, name: IBM_OTHER.get(name)})
    with pytest.warns(UserWarning, match=f"Basis 'x' of run 'run' keeps its saved .*{name}="):
        submit_run(load_run(path), fresh, IBM_BUNDLE, **options)
    assert len(log.sent) == 3 and log.sent[2] == log.sent[1]
    after = load_run(path).manifest
    assert after.job("z") == before.job("z")
    assert after.job("x").status == "QUEUED"
    assert after.job("x").metadata["run_settings"] == before.job("x").metadata["run_settings"]


@retry_options
@pytest.mark.parametrize("shots, jobs", [(60, 1), (61, 2)], ids=["one-job", "job-groups"])
def test_ionq_qpu_retry_repeats_the_failed_job(tmp_path, shots, jobs, options) -> None:
    """61 shots over 2 input instances are 31 + 30, which IonQ takes as two jobs."""

    log = _JobLog(*["DONE"] * (2 * jobs - 1), "ERROR")
    saved = {"shots": shots, "input_instances": 2, "seed": 11, "error_mitigation": "debiasing"}
    path = _submit(tmp_path, _ionq(log, "qpu.forte-1", **saved), IONQ_BUNDLE)
    before = load_run(path).manifest
    assert len(log.sent) == 2 * jobs

    with pytest.warns(UserWarning, match="error_mitigation='debiasing'"):
        submit_run(load_run(path), _ionq(log, "qpu.forte-1", shots=90), IONQ_BUNDLE, **options)
    assert len(log.sent) == 2 * jobs + 1 and log.sent[-1] == log.sent[-2]
    assert log.sent[-1]["error_mitigation"] is not None
    assert load_run(path).manifest.job("z") == before.job("z")


@pytest.mark.parametrize(
    "executor, bundle, settings, device, other_device",
    [
        pytest.param(_ionq, IONQ_BUNDLE, {"seed": 11}, "qpu.forte-1", "qpu.aria-1", id="ionq"),
        pytest.param(_ibm, IBM_BUNDLE, {}, "ibm_alpha", "ibm_beta", id="ibm"),
    ],
)
def test_no_job_is_sent_to_another_device(
    tmp_path, executor, bundle, settings, device, other_device
) -> None:
    log = _JobLog("DONE", "ERROR")
    path = _submit(tmp_path, executor(log, device, **settings), bundle)
    manifest = _manifest_text(path)
    for options in ({}, {"resubmit": ["x"]}, {"rerun": ["x"]}):
        with pytest.raises(ValueError, match=f"created on backend '{device}'.*'{other_device}'"):
            submit_run(load_run(path), executor(log, other_device, **settings), bundle, **options)
    assert len(log.sent) == 2 and _manifest_text(path) == manifest


def test_a_dry_run_compiles_all_bases_for_one_device(monkeypatch, capsys) -> None:
    log = _JobLog()
    monkeypatch.setattr(IBMRuntimeExecutor, "service", _Service(log, "ibm_alpha", "ibm_beta"))
    options = "--provider ibm --rows 1 --cols 2 --input-mode zero --observable energy --dry-run"
    assert main(["run", *options.split()]) == 0
    plans = json.loads(capsys.readouterr().out)["plans"]
    assert {basis: plan["backend"] for basis, plan in plans.items()} == dict.fromkeys(
        ("z", "x"), "ibm_alpha"
    )
    assert log.sent == []


def test_an_experiment_measures_all_its_bases_on_one_device() -> None:
    log = _JobLog()
    executor = IBMRuntimeExecutor(service=_Service(log, "ibm_alpha", "ibm_beta"), submit=True)
    experiment = GaugeITEExperiment.from_bundle(IBM_BUNDLE, executor=executor)
    result = experiment.run("energy")
    assert {execution.backend_name for execution in result.executions.values()} == {"ibm_alpha"}
    experiment.submit("ancilla")
    assert [job["device"] for job in log.sent] == ["ibm_alpha"] * 3

    # The next experiment asks again, and the lock stays that of the executor.
    other = GaugeITEExperiment.from_bundle(IBM_BUNDLE, executor=executor)
    other.submit("z")
    other.submit("x")
    assert [job["device"] for job in log.sent[3:]] == ["ibm_beta"] * 2
    executor.hardware_submission_enabled = False
    with pytest.raises(PermissionError, match="locked"):
        other.submit("z")
    assert len(log.sent) == 5


def test_an_experiment_can_continue_with_another_executor() -> None:
    log = _JobLog()
    service = _Service(log, "ibm_alpha", "ibm_beta")

    def executor(backend: str, **settings) -> IBMRuntimeExecutor:
        return IBMRuntimeExecutor(backend=backend, service=service, submit=True, **settings)

    experiment = GaugeITEExperiment.from_bundle(IBM_BUNDLE, executor=executor("auto", shots=60))
    experiment.submit("z")
    experiment.executor = executor("auto", shots=90)  # it keeps to the device of the first job
    experiment.submit("z")
    experiment.executor = executor("ibm_beta", shots=90)  # another device, on purpose
    experiment.submit("z")
    experiment.submit("x")
    assert [(job["device"], job["shots"]) for job in log.sent] == [
        ("ibm_alpha", 60),
        ("ibm_alpha", 90),
        ("ibm_beta", 90),
        ("ibm_beta", 90),
    ]


@pytest.mark.parametrize("base", [IBMRuntimeExecutor, IonQExecutor])
def test_a_subclass_can_record_one_more_setting(base) -> None:
    class Labelled(base):
        def run_options(self) -> dict:
            return {**super().run_options(), "campaign": "december"}

    executor = Labelled(shots=60)
    restored = executor.with_run_settings({**executor.run_settings(), "shots": 90})
    assert isinstance(restored, Labelled)
    assert restored.run_settings() == {**executor.run_settings(), "shots": 90}


@pytest.mark.parametrize("session", ["same", "later"])
@pytest.mark.parametrize("backend", ["auto", "ibm_alpha"])
def test_a_retry_checks_the_device_like_the_first_submission(tmp_path, backend, session) -> None:
    log = _JobLog("DONE", "ERROR")
    service = _Service(log, "ibm_alpha")
    settings = {"backend": backend, "service": service, "shots": 60, "submit": True}
    run = _create(tmp_path, IBMRuntimeExecutor(**settings), IBM_BUNDLE)
    submit_run(run, IBMRuntimeExecutor(**settings), IBM_BUNDLE)
    manifest = _manifest_text(run.path)

    device = service.devices[0]
    device.status = lambda: SimpleNamespace(operational=False)
    run = run if session == "same" else load_run(run.path)
    for options in ({}, {"resubmit": ["x"]}, {"rerun": ["x"]}):
        with pytest.raises(ValueError, match="'ibm_alpha' is not operational"):
            submit_run(run, IBMRuntimeExecutor(**settings), IBM_BUNDLE, **options)
    assert len(log.sent) == 2 and _manifest_text(run.path) == manifest

    device.status = lambda: SimpleNamespace(operational=True)
    submit_run(run, IBMRuntimeExecutor(**settings), IBM_BUNDLE)
    assert len(log.sent) == 3 and log.sent[2] == log.sent[1]


class _Fez(FakeFez):
    """A device whose object shows what broke only after ``refresh()``, as Runtime's does."""

    def __init__(self, log: _JobLog) -> None:
        super().__init__()
        self.log, self.name, self.broken, self.refreshed = log, "ibm_fez", [], 0

    def refresh(self) -> None:
        self.refreshed += 1
        for gate, qubits in self.broken:
            self.target.update_instruction_properties(
                gate, qubits, InstructionProperties(error=1.0)
            )


_Fez.__module__ = "qiskit_ibm_runtime.ibm_backend"  # counts as a real device


@pytest.mark.parametrize("session", ["same", "later"])
@pytest.mark.parametrize("gate", ["sx", "cz"])
def test_a_layout_is_checked_on_the_calibration_of_now_before_a_job(
    tmp_path, monkeypatch, gate, session
) -> None:
    monkeypatch.setattr(ibm_backends, "CALIBRATION_MAX_AGE", 0.0)
    log = _JobLog("DONE", "ERROR")
    device = _Fez(log)
    patch, spec = heavy_hex_patch(device, 6)
    bundle = heavy_hex_bundle(patch, spec, 1.0, input_strategy="zero")
    executor = IBMRuntimeExecutor(backend=device, shots=60, optimization_level=1, submit=True)
    run = _create(tmp_path, executor, bundle)
    submit_run(run, executor, bundle)
    plan, manifest = run.plans["x"], _manifest_text(run.path)

    spin, ancilla = patch.spin_qubits[patch.edges[0][0]], patch.bond_ancillas[0]
    broken = [(spin,)] if gate == "sx" else [(spin, ancilla), (ancilla, spin)]
    device.broken = [(gate, qubits) for qubits in broken]
    run = run if session == "same" else load_run(run.path)
    for options in ({}, {"resubmit": ["x"]}, {"rerun": ["x"]}):
        with pytest.raises(ValueError, match="'ibm_fez' is not SWAP-free on working couplers"):
            submit_run(run, executor, bundle, **options)
    for send in (executor.submit_plan, executor.server_dry_run):
        with pytest.raises(ValueError, match="current calibration of 'ibm_fez': .*(broken|faulty)"):
            send(bundle, plan)
    assert len(log.sent) == 2 and _manifest_text(run.path) == manifest


def _break_coupler(device, a: int, b: int) -> None:
    for pair in [(a, b), (b, a)]:
        device.target.update_instruction_properties("cx", pair, InstructionProperties(error=1.0))


def test_circuits_that_can_move_avoid_a_coupler_that_broke_since(tmp_path) -> None:
    log = _JobLog("DONE", "ERROR")
    device = _IBMDevice(log, "ibm_alpha")
    executor = IBMRuntimeExecutor(backend=device, shots=60, seed_transpiler=1, submit=True)
    run = _create(tmp_path, executor, IBM_BUNDLE)
    submit_run(run, executor, IBM_BUNDLE)

    first = min(run.plans["x"].physical_qubits)
    _break_coupler(device, first, first + 1)
    with pytest.raises(ValueError, match="broken couplers .* Compile the circuit again"):
        executor.submit_plan(IBM_BUNDLE, run.plans["x"])
    submit_run(run, executor, IBM_BUNDLE)
    used = [active_qubits(job["circuits"][0]) for job in log.sent]
    assert len(used) == 3 and first in used[1] and first not in used[2]
    assert load_run(run.path).manifest.job("x").metadata["circuit_files"] == "x_2"


@pytest.mark.parametrize("session", ["same", "later"])
@pytest.mark.parametrize(
    "layout, broken",
    [pytest.param((0, 1, 2, 3, 4), (1, 2), id="fixed"), pytest.param(None, (3, 4), id="no-room")],
)
def test_a_circuit_that_still_uses_what_broke_since_is_not_sent(
    tmp_path, layout, broken, session
) -> None:
    """The circuit needs 5 qubits in a row; without (3, 4), the line of 8 has only 4."""

    log = _JobLog("DONE", "ERROR")
    device = _IBMDevice(log, "ibm_alpha")
    settings = {"shots": 60, "seed_transpiler": 1, "initial_layout": layout, "submit": True}
    executor = IBMRuntimeExecutor(backend=device, **settings)
    run, unsent = (_create(tmp_path / name, executor, IBM_BUNDLE) for name in ("run", "unsent"))
    submit_run(run, executor, IBM_BUNDLE)
    manifests = [_manifest_text(path) for path in (run.path, unsent.path)]

    _break_coupler(device, *broken)
    if session == "later":
        run, unsent = load_run(run.path), load_run(unsent.path)
    refused = pytest.raises(ValueError, match=rf"still uses .*'ibm_alpha'.*cx on \({broken[0]}, ")
    for options in ({}, {"resubmit": ["x"]}, {"rerun": ["x"]}):
        with refused:
            submit_run(run, executor, IBM_BUNDLE, **options)
    with refused:
        submit_run(unsent, executor, IBM_BUNDLE)
    assert len(log.sent) == 2
    assert [_manifest_text(path) for path in (run.path, unsent.path)] == manifests


@pytest.mark.parametrize("session", ["same", "later"])
def test_a_problem_that_the_run_listed_when_it_was_created_does_not_stop_it(
    tmp_path, session
) -> None:
    log = _JobLog("DONE", "ERROR", "ERROR")
    device = _IBMDevice(log, "ibm_alpha")
    _break_coupler(device, 1, 2)
    settings = {"shots": 60, "seed_transpiler": 1, "initial_layout": (0, 1, 2, 3, 4)}
    executor = IBMRuntimeExecutor(backend=device, submit=True, **settings)
    run = _create(tmp_path, executor, IBM_BUNDLE)
    assert "cx on (1, 2)" in str(run.manifest.compile_stats["x"]["problems"])
    submit_run(run, executor, IBM_BUNDLE)

    run = run if session == "same" else load_run(run.path)
    submit_run(run, executor, IBM_BUNDLE)
    assert len(log.sent) == 3 and log.sent[2] == log.sent[1]
    _break_coupler(device, 2, 3)  # one more: this one is new
    with pytest.raises(ValueError, match=r"still uses .*cx on \(2, 3\)"):
        submit_run(run, executor, IBM_BUNDLE)
    assert len(log.sent) == 3


def test_a_broken_coupler_does_not_stop_a_local_run(tmp_path) -> None:
    """It costs nothing, and an emulator can show what the coupler does to the result."""

    class Local(_IBMDevice):
        pass

    log = _JobLog()
    device = Local(log, "local")
    settings = {"shots": 60, "initial_layout": (0, 1, 2, 3, 4), "submit": True}
    executor = IBMRuntimeExecutor(backend=device, **settings)
    run = _create(tmp_path, executor, IBM_BUNDLE)
    assert run.manifest.local_backend
    _break_coupler(device, 1, 2)
    submit_run(load_run(run.path), executor, IBM_BUNDLE)
    assert len(log.sent) == 2


def test_the_calibration_of_a_device_is_read_at_most_once_a_minute(monkeypatch) -> None:
    device = _Fez(_JobLog())
    for now, refreshed in [(100.0, 1), (159.0, 1), (160.0, 2)]:
        clock = SimpleNamespace(monotonic=lambda now=now: now)
        monkeypatch.setattr(ibm_backends, "time", clock)
        ibm_backends.refresh_calibration(device)
        assert device.refreshed == refreshed
    ibm_backends.refresh_calibration(FakeFez())  # a local one: its refresh() needs a service


def test_a_layout_on_a_qubit_without_operations_is_refused_with_its_name() -> None:
    class Device(_IBMDevice):
        properties = staticmethod(
            lambda: SimpleNamespace(faulty_qubits=lambda: [0], faulty_gates=lambda: [])
        )

        @property
        def target(self) -> Target:
            full, rest = super().target, Target(num_qubits=8)
            for name in full.operation_names:
                values = {q: v for q, v in full[name].items() if q is None or 0 not in q}
                rest.add_instruction(full.operation_from_name(name), values, name=name)
            return rest

    device = Device(_JobLog(), "ibm_alpha")
    executor = IBMRuntimeExecutor(backend=device, initial_layout=(0, 1, 2, 3, 4))
    with pytest.raises(ValueError, match=r"qubits \[0\] of the requested layout are faulty"):
        executor.compile(IBM_BUNDLE, "z")
    executor = IBMRuntimeExecutor(backend=device, initial_layout=(1, 2, 3, 4, 5))
    assert 0 not in executor.compile(IBM_BUNDLE, "z").physical_qubits


@pytest.mark.parametrize("instances", [1, 2], ids=["one-job", "job-groups"])
def test_ionq_dynamic_circuits_are_checked_with_the_noise_model_they_run_with(
    tmp_path, instances
) -> None:
    protocol = ITEProtocol(beta=0.75, steps=2, architecture="measure_reset_trajectory")
    bundle = build_tfim_circuit(TFIMSpec.rectangular(1, 2), protocol)
    log = _JobLog(*["ERROR"] * 2 * instances)
    settings = {"shots": 20, "input_instances": instances, "seed": 11}
    path = _submit(tmp_path, _ionq(log, noise_model="aria-1", **settings), bundle)
    original, manifest = list(log.sent), _manifest_text(path)
    failed = load_run(path).manifest.job("x")

    # IonQ's ideal simulator cannot return dynamic circuits, so a rerun of x with it is
    # refused, before the valid retry of z is sent.
    ideal = _ionq(log, noise_model="ideal", **settings)
    with (
        pytest.warns(UserWarning, match="Basis 'z'"),
        pytest.raises(ValueError, match="only with a noise model"),
    ):
        submit_run(load_run(path), ideal, bundle, rerun=["x"])
    assert log.sent == original and _manifest_text(path) == manifest

    # Retries keep 'aria-1' whatever the new executor's default, also when the executor
    # itself is asked.
    with pytest.warns(UserWarning, match="noise_model='aria-1'"):
        submit_run(load_run(path), ideal, bundle)
    assert log.sent == original * 2
    ideal.resume_for_run(bundle, "x", failed, range(instances))
    assert log.sent == original * 2 + original[instances:]


def test_ionq_retry_sends_a_heavy_hex_circuit_unchanged(tmp_path) -> None:
    """Heavy-hex circuits have their own builder: a retry must not rebuild a generic one."""

    embedding, spec = heavy_hex_patch(FakeFez(), 6)
    bundle = heavy_hex_bundle(embedding, spec, 1.0, "basis", (0, 1, 0, 1, 0, 1))
    log = _JobLog("DONE", "ERROR")
    executor = _ionq(log, shots=20, noise_model="aria-1")
    path = _submit(tmp_path, executor, bundle)
    submit_run(load_run(path), executor, bundle)
    assert len(log.sent) == 3 and log.sent[2] == log.sent[1]


# ------------------------------------------------------- bases without a job yet
@both_providers
def test_an_interrupted_run_is_completed_with_its_own_settings(
    tmp_path, executor, bundle, saved, other
) -> None:
    uninterrupted = _JobLog()
    _submit(tmp_path / "reference", executor(uninterrupted, **saved), bundle)

    log = _JobLog("TIMEOUT")
    run = _create(tmp_path, executor(log, **saved), bundle)
    with pytest.raises(TimeoutError):
        submit_run(run, executor(log, **saved), bundle)
    manifest = load_run(run.path).manifest
    assert manifest.job("z").metadata["run_settings"]["shots"] == 60  # saved before the call
    assert manifest.job("x") is None

    with pytest.warns(UserWarning, match="keeps its saved settings") as seen:
        submit_run(load_run(run.path), executor(log, **other), bundle, resubmit=["z"])
    assert [message[:9] for message in _kept(seen)] == ["Basis 'z'", "Basis 'x'"]
    assert log.sent[1:] == uninterrupted.sent


@both_providers
def test_a_run_without_jobs_refuses_other_settings(
    tmp_path, executor, bundle, saved, other
) -> None:
    """The first submission sends the run that was reviewed, or nothing."""

    log = _JobLog()
    path = _create(tmp_path, executor(log, **saved), bundle).path
    manifest = _manifest_text(path)
    with pytest.raises(ValueError, match=r"shots=60 \(this executor: 90\).*rerun=\['z', 'x'\]"):
        submit_run(load_run(path), executor(log, **other), bundle)
    assert log.sent == [] and _manifest_text(path) == manifest

    submit_run(load_run(path), executor(log, **other), bundle, rerun=["z", "x"])
    assert len(log.sent) == 2


# ------------------------------------------------------------------------- rerun
@both_providers
def test_only_rerun_uses_the_settings_of_the_new_executor(
    tmp_path, executor, bundle, saved, other
) -> None:
    log = _JobLog("DONE", "ERROR")
    path = _submit(tmp_path, executor(log, **saved), bundle)

    # In one call, z runs again with the new settings and the failed x keeps its own.
    with pytest.warns(UserWarning, match="Basis 'x'.*keeps its saved settings") as seen:
        submit_run(load_run(path), executor(log, **other), bundle, rerun=["z"])
    assert len(_kept(seen)) == 1
    rerun, retried = log.sent[2:]
    assert rerun["shots"] != log.sent[0]["shots"] and retried == log.sent[1]
    manifest = load_run(path).manifest
    shots = {basis: manifest.job(basis).metadata["run_settings"]["shots"] for basis in ("z", "x")}
    assert shots == {"z": 90, "x": 60}


def test_a_retry_after_a_rerun_repeats_the_rerun(tmp_path) -> None:
    log = _JobLog("DONE", "DONE", "ERROR")
    saved, other = _ibm(log, **IBM_SAVED), _ibm(log, **IBM_OTHER)
    path = _submit(tmp_path, saved, IBM_BUNDLE)
    submit_run(load_run(path), other, IBM_BUNDLE, rerun=["z"])
    with pytest.warns(UserWarning, match=r"Basis 'z'.*shots=90 \(this executor: 60\)"):
        submit_run(load_run(path), saved, IBM_BUNDLE)
    assert len(log.sent) == 4 and log.sent[3] == log.sent[2] != log.sent[0]


def test_a_rerun_in_the_same_session_is_compiled_with_its_own_settings(tmp_path) -> None:
    log = _JobLog()
    saved = _ibm(log, **IBM_SAVED)
    run = _create(tmp_path, saved, IBM_BUNDLE)
    submit_run(run, saved, IBM_BUNDLE)
    assert log.sent[1]["circuits"][0] is run.plans["x"].transpiled_circuit  # sent as reviewed

    submit_run(run, _ibm(log, **IBM_OTHER), IBM_BUNDLE, rerun=["x"])
    circuit = log.sent[2]["circuits"][0]
    assert active_qubits(circuit) == IBM_OTHER["initial_layout"]
    settings = load_run(run.path).manifest.job("x").metadata["run_settings"]
    assert settings["initial_layout"] == list(IBM_OTHER["initial_layout"])
    # The plans of the run itself stay those it was created with.
    assert active_qubits(run.plans["x"].transpiled_circuit) == IBM_SAVED["initial_layout"]


# -------------------------------------------------------- settings that cannot be kept
@both_providers
def test_a_record_without_settings_is_refused_before_any_job(
    tmp_path, executor, bundle, saved, other
) -> None:
    """Even the retry of the other basis, which has its settings, is not sent."""

    log = _JobLog("ERROR", "ERROR")
    path = _submit(tmp_path, executor(log, **saved), bundle)
    run = load_run(path)
    record = run.manifest.job("x")
    metadata = {key: value for key, value in record.metadata.items() if key != "run_settings"}
    old = replace(record, metadata=metadata)
    run.manifest = replace(run.manifest, jobs=(run.manifest.job("z"), old))
    run.save()
    with pytest.raises(ValueError, match=r"does not store the settings.*rerun=\['x'\]"):
        submit_run(load_run(path), executor(log, **saved), bundle)
    assert len(log.sent) == 2
    submit_run(load_run(path), executor(log, **saved), bundle, rerun=["x"])
    assert len(log.sent) == 4


def test_an_executor_of_another_provider_is_refused(tmp_path) -> None:
    log = _JobLog("DONE", "ERROR")
    path = _submit(tmp_path, _ibm(log, **IBM_SAVED), IBM_BUNDLE)
    for options in ({}, {"rerun": ["x"]}):
        with pytest.raises(ValueError, match="created for provider 'ibm'.*'ionq'"):
            submit_run(load_run(path), _ionq(log, **IONQ_SAVED), IBM_BUNDLE, **options)
    assert len(log.sent) == 2


class _LabExecutor(BackendExecutor):
    """An executor that cannot restore saved settings (no ``with_run_settings``)."""

    provider = "lab"
    backend = "lab-1"

    def __init__(self, log: _JobLog, shots: int) -> None:
        self.log, self.shots = log, shots

    def submit(self, bundle, basis: str = "ancilla") -> ExecutionJob:
        return ExecutionJob(
            provider=self.provider,
            backend=self.backend,
            raw_job=self.log.accept(basis=basis, shots=self.shots),
            loader=lambda raw: raw,
            metadata={"basis": basis, "shots": self.shots},
        )


def test_an_executor_that_cannot_restore_settings_must_already_match(tmp_path) -> None:
    log = _JobLog("DONE", "ERROR", "ERROR", "ERROR")
    path = _submit(tmp_path, _LabExecutor(log, shots=60), IBM_BUNDLE)
    manifest = _manifest_text(path)
    for options in ({}, {"resubmit": ["x"]}):
        with pytest.raises(ValueError, match=r"shots=60 \(this executor: 90\).*rerun=\['x'\]"):
            submit_run(load_run(path), _LabExecutor(log, shots=90), IBM_BUNDLE, **options)
    assert len(log.sent) == 2 and _manifest_text(path) == manifest
    submit_run(load_run(path), _LabExecutor(log, shots=60), IBM_BUNDLE)
    assert log.sent[2] == log.sent[1]

    # After a rerun, a retry must match the job it replaces.
    submit_run(load_run(path), _LabExecutor(log, shots=90), IBM_BUNDLE, rerun=["x"])
    with pytest.raises(ValueError, match=r"shots=90 \(this executor: 60\)"):
        submit_run(load_run(path), _LabExecutor(log, shots=60), IBM_BUNDLE)
    assert len(log.sent) == 4


def test_the_attempt_is_saved_with_its_settings_before_the_call(tmp_path) -> None:
    """After a timeout the record says what may be running at the provider."""

    log = _JobLog("DONE", "TIMEOUT")
    run = _create(tmp_path, _ibm(log, **IBM_SAVED), IBM_BUNDLE)
    with pytest.raises(TimeoutError):
        submit_run(run, _ibm(log, **IBM_SAVED), IBM_BUNDLE)
    z, x = (load_run(run.path).manifest.job(basis) for basis in ("z", "x"))
    assert x.status == SUBMITTING and x.metadata["run_settings"] == z.metadata["run_settings"]
    assert x.metadata["run_settings"]["backend"] == "ibm_alpha"


# ------------------------------------------------- results are read with what their job ran
@pytest.mark.parametrize("calibrated", [False, True], ids=["snapshot", "same-job-calibration"])
@pytest.mark.parametrize(
    "layouts, calibrations, options",
    [
        pytest.param(((0, 1, 2, 3, 4), (3, 4, 5, 6, 7)), (5, 5), {"rerun": ["x"]}, id="rerun"),
        pytest.param(
            ((0, 1, 2, 3, 4), (4, 3, 2, 1, 0)), (5, 5), {"rerun": ["x"]}, id="rerun-same-qubits"
        ),
        pytest.param((None, None), (5, 6), {}, id="retry-moved-by-a-new-calibration"),
    ],
)
def test_ibm_results_use_the_circuit_their_job_ran(
    tmp_path, layouts, calibrations, options, calibrated
) -> None:
    """X is sent again and lands on other qubits than the circuit the run was created with."""

    log = _JobLog("DONE", "ERROR")
    devices = [_IBMDevice(log, "ibm_alpha", calibration) for calibration in calibrations]
    first, later = (
        IBMRuntimeExecutor(
            backend=device,
            submit=True,
            shots=60,
            optimization_level=1,
            seed_transpiler=1,
            initial_layout=layout,
            readout_calibration=calibrated,
        )
        for device, layout in zip(devices, layouts)
    )
    predictions = planted_predictions(IBM_BUNDLE.spec, IBM_BUNDLE.protocol.beta)
    run = create_run(IBM_BUNDLE, first, root=tmp_path, run_id="run", predictions=predictions)
    submit_run(run, first, IBM_BUNDLE)
    submit_run(load_run(run.path), later, IBM_BUNDLE, **options)
    z, failed, x = (job["circuits"][0] for job in log.sent)
    assert measured_qubits(x) != measured_qubits(failed) == measured_qubits(z)

    # From here on there is only the run directory, as in a later session.
    load_run(run.path).refresh(executor=log)
    fetched = fetch_results(load_run(run.path), executor=log)
    saved = load_run(run.path)
    for basis, circuit in (("z", z), ("x", x)):
        assert saved.load_circuits(basis, "transpiled") == [circuit]
        assert fetched[basis].transpiled_circuit == circuit

    # Every bit is corrected with the errors of the qubit it was read from.
    if calibrated:
        errors = {basis: saved.load_readout_calibration(basis) for basis in ("z", "x")}
    else:
        errors = {
            basis: ReadoutErrors.from_backend(device, measured_qubits(circuit))
            for basis, device, circuit in (("z", devices[0], z), ("x", devices[1], x))
        }
    expected = ReadoutMitigator(IBM_BUNDLE, errors, {"z": z, "x": x}).comparison(
        fetched["z"].counts, fetched["x"].counts
    )
    result = analyse_run(saved)
    pd.testing.assert_frame_equal(result["tables"]["readout_mitigated_comparison"], expected)
    if calibrated:  # compared with a snapshot of the same qubits
        table = result["tables"]["readout_calibration"]
        assert table["snapshot_p1_given_0"].notna().all()


def test_every_circuit_a_job_ran_is_kept(tmp_path) -> None:
    log = _JobLog("DONE", "ERROR", "ERROR", "TIMEOUT")
    saved, other = _ibm(log, **IBM_SAVED), _ibm(log, **IBM_OTHER)
    path = _submit(tmp_path, saved, IBM_BUNDLE)

    def stored() -> list[str]:
        return sorted(file.name for file in (path / "circuits").glob("*.qpy"))

    def circuits() -> list:
        run = load_run(path)
        return run.load_circuits("x", "transpiled") + run.load_circuits("x", "readout_calibration")

    created = stored()
    assert created == ["x_measured.qpy", "x_transpiled.qpy", "z_measured.qpy", "z_transpiled.qpy"]
    submit_run(load_run(path), saved, IBM_BUNDLE)  # a retry with the same circuit
    assert stored() == created and circuits() == log.sent[2]["circuits"]

    # Other circuits are saved before the call: this job may be running at the provider.
    with pytest.raises(TimeoutError):
        submit_run(load_run(path), other, IBM_BUNDLE, rerun=["x"])
    assert load_run(path).manifest.job("x").metadata["circuit_files"] == "x_2"
    assert len(log.sent[3]["circuits"]) == 3 and circuits() == log.sent[3]["circuits"]
    new = ["x_2_measured.qpy", "x_2_readout_calibration.qpy", "x_2_transpiled.qpy"]
    assert stored() == new + created

    # Back to the first circuit, then to the second: nothing is stored twice or overwritten.
    for executor, sent in ((saved, 4), (other, 5)):
        handles = submit_run(load_run(path), executor, IBM_BUNDLE, rerun=["x"])
        assert circuits() == log.sent[sent]["circuits"]
        record_jobs(load_run(path), handles)  # the returned jobs name their circuits too
        assert circuits() == log.sent[sent]["circuits"]
    assert stored() == new + created and len(log.sent) == 6


def test_a_locked_rerun_keeps_the_job_and_its_circuit(tmp_path) -> None:
    log = _JobLog()
    path = _submit(tmp_path, _ibm(log, **IBM_SAVED), IBM_BUNDLE)
    manifest = _manifest_text(path)
    locked = IBMRuntimeExecutor(backend=_IBMDevice(log, "ibm_alpha"), **IBM_OTHER)
    with pytest.raises(PermissionError):
        submit_run(load_run(path), locked, IBM_BUNDLE, rerun=["x"])
    assert len(log.sent) == 2 and _manifest_text(path) == manifest
    assert load_run(path).load_circuits("x", "transpiled") == log.sent[1]["circuits"]


def test_a_local_run_submitted_again_keeps_its_new_circuits(tmp_path, monkeypatch) -> None:
    """Local runs submit every basis again, with the executor they are given."""

    monkeypatch.setattr(_IBMDevice, "__module__", "fake_provider")
    log = _JobLog()
    path = _submit(tmp_path, _ibm(log, **IBM_SAVED), IBM_BUNDLE)
    jobs = submit_run(load_run(path), _ibm(log, **IBM_OTHER), IBM_BUNDLE)
    fetched = fetch_results(load_run(path), jobs=jobs)
    for basis, job in zip(("z", "x"), log.sent[2:], strict=True):
        assert load_run(path).load_circuits(basis, "transpiled") == job["circuits"][:1]
        assert fetched[basis].transpiled_circuit == job["circuits"][0]


@pytest.mark.parametrize("seed", [42, None])
def test_ionq_results_have_the_seed_and_the_input_of_their_job(tmp_path, seed) -> None:
    log = _JobLog()
    settings = {"shots": 60, "input_instances": 2, "noise_model": "aria-1"}
    path = _submit(tmp_path, _ionq(log, seed=11, **settings), IONQ_BUNDLE)
    executor = _ionq(log, seed=seed, **settings)
    jobs = submit_run(load_run(path), executor, IONQ_BUNDLE, rerun=["x"])

    fetched = fetch_results(load_run(path), executor=log)
    assert (fetched["z"].seed, fetched["x"].seed) == (11, seed)
    collected = jobs["x"].result()  # in the session that sent the job
    assert fetched["x"].measured_circuit == collected.measured_circuit
    assert fetched["x"].counts == collected.counts
    assert fetched["x"].metadata == collected.metadata
    assert fetched["x"].metadata["noise_model"] == "aria-1"

    # A record that names no seed (saved by an earlier version) has that of the run.
    run = load_run(path)
    record = run.manifest.job("x")
    names = {key: value for key, value in record.metadata["run_settings"].items() if key != "seed"}
    old = replace(record, metadata={**record.metadata, "run_settings": names})
    run.manifest = replace(run.manifest, jobs=(run.manifest.job("z"), old))
    run.save()
    assert fetch_results(load_run(path), executor=log, refetch=True)["x"].seed == 11
