"""DeviceLikeEmulator: published asymmetric readout, idle T1/T2 decay, and the IBM run path.

Small checks on FakeManilaV2 (5 qubits) with exact expectations: readout-only
and idle-only emulators against the published numbers. Then one local Runtime
run on an emulated FakeGuadalupeV2 through ``IBMRuntimeExecutor`` and a run
directory. Nothing is submitted anywhere.
"""

from __future__ import annotations

from math import exp, sqrt
from unittest import mock

import numpy as np
import pytest
from qiskit import QuantumCircuit
from qiskit.circuit import Delay
from qiskit.transpiler import InstructionProperties
from qiskit_ibm_runtime.fake_provider import FakeGuadalupeV2, FakeManilaV2

from gauge_simulation import ITEProtocol, TFIMSpec, planted
from gauge_simulation.backends import DeviceLikeEmulator
from gauge_simulation.circuits import build_tfim_circuit
from gauge_simulation.executors import IBMRuntimeExecutor
from gauge_simulation.executors.ibm import (
    calibration_snapshot,
    parse_emulator_name,
)
from gauge_simulation.executors.ibm.backends import local_backend_selection
from gauge_simulation.mitigation import ReadoutErrors
from gauge_simulation.runs import (
    analyse_run,
    create_run,
    fetch_results,
    load_run,
    submit_run,
)

SHOTS = 20000


@pytest.fixture(scope="module")
def device() -> FakeManilaV2:
    return FakeManilaV2()


def _marginal_one(counts: dict[str, int], clbit: int) -> float:
    total = sum(counts.values())
    return sum(value for key, value in counts.items() if key[::-1][clbit] == "1") / total


def _within(estimate: float, expected: float, shots: int, sigmas: float = 4.5) -> bool:
    spread = sqrt(max(expected * (1 - expected), 1 / shots) / shots)
    return abs(estimate - expected) <= sigmas * spread


def test_emulator_applies_the_published_asymmetric_readout(device) -> None:
    emulator = DeviceLikeEmulator(device, gate_noise=False, idle_noise=False)
    readout = emulator.readout_errors
    properties = device.properties()
    for qubit in range(device.num_qubits):
        assert readout.p1_given_0[qubit] == pytest.approx(
            properties.qubit_property(qubit, "prob_meas1_prep0")[0]
        )
        assert readout.p0_given_1[qubit] == pytest.approx(
            properties.qubit_property(qubit, "prob_meas0_prep1")[0]
        )
    assert any(readout.offset(qubit) != 0 for qubit in readout.qubits)

    circuit = QuantumCircuit(5, 5)
    circuit.x([0, 1])
    circuit.measure(range(5), range(5))
    counts = emulator.run(circuit, shots=SHOTS, seed_simulator=11).result().get_counts()
    for qubit in range(5):
        prepared_one = qubit in (0, 1)
        read_one = _marginal_one(counts, qubit)
        if prepared_one:
            assert _within(1 - read_one, readout.p0_given_1[qubit], SHOTS), qubit
        else:
            assert _within(read_one, readout.p1_given_0[qubit], SHOTS), qubit

    perfect = DeviceLikeEmulator(device, readout="none", gate_noise=False, idle_noise=False)
    assert perfect.run(circuit, shots=500).result().get_counts() == {"00011": 500}
    symmetric = DeviceLikeEmulator(device, readout="symmetric", gate_noise=False, idle_noise=False)
    assert all(symmetric.readout_errors.offset(q) == 0 for q in symmetric.readout_errors.qubits)


def _idle_seconds_after_first_gate(circuit: QuantumCircuit, qubit: int, dt: float) -> float:
    """Delay time on ``qubit`` after its first gate (earlier delays act on |0>)."""

    started = False
    total = 0.0
    for item in circuit.data:
        if circuit.find_bit(item.qubits[0]).index != qubit or len(item.qubits) != 1:
            continue
        if isinstance(item.operation, Delay):
            if started:
                assert item.operation.unit == "dt"
                total += item.operation.duration * dt
        elif item.operation.name not in ("barrier", "measure"):
            started = True
    return total


def test_emulator_idle_relaxation_matches_t1_and_t2_decay(device) -> None:
    emulator = DeviceLikeEmulator(device, readout="none", gate_noise=False)
    # q0 excited and q2 on the equator wait while q1 runs 300 sx gates.
    circuit = QuantumCircuit(5, 2)
    circuit.x(0)
    circuit.sx(2)
    circuit.barrier([0, 1, 2])
    for _ in range(300):
        circuit.sx(1)
    for _ in range(3):  # sx^3 = sx^dagger: back to |0> without decoherence
        circuit.sx(2)
    circuit.barrier([0, 1, 2])  # measurements only after the sx chain
    circuit.measure(0, 0)
    circuit.measure(2, 1)

    scheduled = emulator.schedule(circuit)
    idle_qubits = {
        scheduled.find_bit(item.qubits[0]).index
        for item in scheduled.data
        if isinstance(item.operation, Delay)
    }
    assert idle_qubits <= {0, 1, 2}  # unused qubits 3 and 4 get no delays
    wait_0 = _idle_seconds_after_first_gate(scheduled, 0, device.dt)
    wait_2 = _idle_seconds_after_first_gate(scheduled, 2, device.dt)
    sx_seconds = device.target["sx"][(1,)].duration
    assert wait_0 == pytest.approx(300 * sx_seconds, rel=0.05)
    assert wait_2 == pytest.approx(297 * sx_seconds, rel=0.05)

    properties = device.target.qubit_properties
    t1_0 = properties[0].t1
    t2_2 = min(properties[2].t2, 2 * properties[2].t1)
    expected_one_0 = exp(-wait_0 / t1_0)
    expected_zero_2 = (1 + exp(-wait_2 / t2_2)) / 2
    assert 1 - expected_one_0 > 0.01 and 1 - expected_zero_2 > 0.01  # resolvable decay

    counts = emulator.run(circuit, shots=SHOTS, seed_simulator=5).result().get_counts()
    assert _within(_marginal_one(counts, 0), expected_one_0, SHOTS)
    assert _within(1 - _marginal_one(counts, 1), expected_zero_2, SHOTS)

    quiet = DeviceLikeEmulator(device, readout="none", gate_noise=False, idle_noise=False)
    assert quiet.run(circuit, shots=500).result().get_counts() == {"01": 500}


def test_emulator_applies_idle_relaxation_once_with_gate_noise(device) -> None:
    """Aer's ``from_backend`` model relaxes delays itself; the emulator must not add a second pass."""

    circuit = QuantumCircuit(5, 1)
    circuit.x(0)
    circuit.barrier([0, 1])
    for _ in range(300):
        circuit.sx(1)
    circuit.barrier([0, 1])
    circuit.measure(0, 0)
    wait = 300 * device.target["sx"][(1,)].duration
    single = exp(-wait / device.target.qubit_properties[0].t1)
    assert single - single**2 > 0.05  # a second pass would be far outside the tolerance

    excited = {}
    for idle_noise in (False, True):
        emulator = DeviceLikeEmulator(device, readout="none", idle_noise=idle_noise)
        counts = emulator.run(circuit, shots=SHOTS, seed_simulator=21).result().get_counts()
        excited[idle_noise] = _marginal_one(counts, 0)
    # Gate and measurement noise are the same in both runs and cancel in the ratio.
    ratio = excited[True] / excited[False]
    assert ratio == pytest.approx(single, abs=4.5 * sqrt(single * (1 - single) / SHOTS))


def test_emulator_asap_schedule_lets_prepared_states_idle(device) -> None:
    # q0 is excited, then waits for the 300 sx gates on q1 before it is measured.
    circuit = QuantumCircuit(5, 1)
    circuit.x(0)
    for _ in range(300):
        circuit.sx(1)
    circuit.barrier([0, 1])
    circuit.measure(0, 0)
    wait = 300 * device.target["sx"][(1,)].duration
    expected_one = {"alap": 1.0, "asap": exp(-wait / device.target.qubit_properties[0].t1)}
    assert 1 - expected_one["asap"] > 0.01  # resolvable decay

    for scheduling, probability in expected_one.items():
        emulator = DeviceLikeEmulator(device, readout="none", gate_noise=False, scheduling=scheduling)
        assert emulator.scheduling == scheduling
        idle = _idle_seconds_after_first_gate(emulator.schedule(circuit), 0, device.dt)
        assert idle == pytest.approx(wait if scheduling == "asap" else 0.0, rel=0.05, abs=1e-9)
        counts = emulator.run(circuit, shots=SHOTS, seed_simulator=7).result().get_counts()
        assert _within(_marginal_one(counts, 0), probability, SHOTS), scheduling
    with pytest.raises(ValueError, match="scheduling must be one of"):
        DeviceLikeEmulator(device, scheduling="late")


def test_emulator_rejects_circuits_it_cannot_schedule(device) -> None:
    emulator = DeviceLikeEmulator(device, readout="none", gate_noise=False)
    logical = QuantumCircuit(2, 1)
    logical.h(0)  # not a Manila basis gate: needs transpiling first
    logical.measure(0, 0)
    with pytest.raises(ValueError, match="Transpile it for the device first"):
        emulator.run(logical)
    branching = QuantumCircuit(2, 1)
    branching.measure(0, 0)
    with branching.if_test((branching.clbits[0], 1)):
        branching.x(1)
    with pytest.raises(ValueError, match="idle_noise=False"):
        emulator.prepare(branching)
    with pytest.raises(ValueError, match="readout must be one of"):
        DeviceLikeEmulator(device, readout="custom")
    too_wide = QuantumCircuit(6, 1)
    with pytest.raises(ValueError, match="emulated device has 5"):
        emulator.run(too_wide)


@pytest.mark.parametrize("error", [None, 1.0, float("nan")])
def test_emulator_refuses_only_circuits_on_unusable_qubits(error) -> None:
    """Real devices have qubits without a usable readout; most circuits do not touch them."""

    device = FakeManilaV2()
    device.properties = lambda: None  # so the readout errors are those of the Target
    device.target.update_instruction_properties(
        "measure", (4,), InstructionProperties(error=error)
    )
    emulator = DeviceLikeEmulator(device, idle_noise=False)
    assert emulator.readout_errors.qubits == (0, 1, 2, 3)
    circuit = QuantumCircuit(5, 2, name="on four qubits")
    circuit.measure(3, 0)
    circuit.barrier()
    assert emulator.run(circuit, shots=10).result().get_counts().shots() == 10
    circuit.measure(4, 1)
    with pytest.raises(ValueError, match=r"'on four qubits' uses qubits \[4\].*fake_manila"):
        emulator.run(circuit)
    # The user can choose the errors instead of the device.
    for readout in ("none", ReadoutErrors.symmetric({0: 0.01})):
        chosen = DeviceLikeEmulator(device, readout=readout, gate_noise=False, idle_noise=False)
        assert chosen.run(circuit, shots=10).result().get_counts() == {"00": 10}


def test_snapshot_stores_the_simulated_errors(device) -> None:
    """Qubits without an entry read out perfectly, so there is nothing to correct for them."""

    given = ReadoutErrors({0: 0.02}, {0: 0.05})
    emulator = DeviceLikeEmulator(device, readout=given, gate_noise=False, idle_noise=False)
    snapshot = calibration_snapshot(emulator, [0, 1])
    assert [row["readout_error"] for row in snapshot["qubits"]] == pytest.approx([0.035, 0.0])
    stored = ReadoutErrors.from_calibration_snapshot(snapshot)
    assert dict(stored.p1_given_0) == {0: 0.02, 1: 0.0}
    assert dict(stored.p0_given_1) == {0: 0.05, 1: 0.0}
    published = ReadoutErrors.from_backend(device, [1])
    assert published.p1_given_0[1] > 0 and published.p0_given_1[1] > 0
    circuit = QuantumCircuit(5, 1)
    circuit.x(1)
    circuit.measure(1, 0)
    assert emulator.run(circuit, shots=1000).result().get_counts() == {"1": 1000}


@pytest.mark.parametrize(
    "selection",
    ["fake_manila", "emulator:fake_manila", "emulator:fake_manila:asap", "own name", "own noise"],
)
def test_a_local_run_says_how_to_continue_it(tmp_path, device, selection) -> None:
    bundle = build_tfim_circuit(
        TFIMSpec.rectangular(1, 2), ITEProtocol(beta=0.8, input_mode="zero")
    )
    backend, advice = selection, repr(selection)
    if selection.startswith("own"):
        options = {"name": "emulator_mine"} if selection == "own name" else {"idle_noise": False}
        backend, advice = DeviceLikeEmulator(device, **options), "<the same backend object>"

    def executor(backend) -> IBMRuntimeExecutor:
        return IBMRuntimeExecutor(backend=backend, shots=20, optimization_level=1, submit=True)

    run = create_run(bundle, executor(backend), bases=("z",), root=tmp_path, run_id="run")
    with pytest.raises(ValueError, match="picks IBM devices") as refused:
        submit_run(run, executor("auto"), bundle)
    assert f"IBMRuntimeExecutor(backend={advice})" in str(refused.value)
    assert set(submit_run(run, executor(backend), bundle)) == {"z"}


@pytest.mark.parametrize("new_session", [True, False])
def test_mitigation_uses_the_errors_of_the_emulator_that_ran_the_job(
    tmp_path, device, new_session
) -> None:
    """Emulators with other readout errors share a name, and here also the circuits."""

    ran = []

    class Emulator(DeviceLikeEmulator):
        def prepare(self, circuit):
            ran.append(self.readout_errors)
            return super().prepare(circuit)

    bundle = build_tfim_circuit(
        TFIMSpec.rectangular(1, 2), ITEProtocol(beta=1.0, input_mode="basis", basis_bits=(0, 1))
    )

    def symmetric(error: float) -> ReadoutErrors:
        return ReadoutErrors.symmetric(dict.fromkeys(range(5), error), source="chosen")

    def executor(error: float) -> IBMRuntimeExecutor:
        readout = symmetric(error)
        backend = Emulator(device, readout=readout, gate_noise=False, idle_noise=False)
        assert backend.name == "emulator_fake_manila_custom"
        return IBMRuntimeExecutor(backend=backend, shots=2000, seed_transpiler=15, submit=True)

    run = create_run(bundle, executor(0.15), root=tmp_path, run_id="run")
    created = load_run(run.path).manifest.calibration
    for error in (0.0, 0.15):
        run = load_run(run.path) if new_session else run
        fetch_results(run, jobs=submit_run(run, executor(error), bundle), bundle=bundle)
        assert [errors.p1_given_0[0] for errors in ran] == [error, error]
        ran.clear()

        saved = load_run(run.path)
        assert saved.manifest.calibration == created
        for record in saved.manifest.jobs:
            assert "circuit_files" not in record.metadata
            own = record.metadata.get("calibration_snapshot")
            stored = created if own is None else own
            assert (own is None) == (error == 0.15)  # the values of the run are not repeated
            assert {row["readout_error"] for row in stored["qubits"]} == {error}
        mitigated, expected = (
            analyse_run(saved, write=False, readout=readout)["summary"]["readout_mitigation"]
            for readout in ("auto", symmetric(error))
        )
        assert mitigated["direct_energy"] == pytest.approx(expected["direct_energy"], abs=1e-12)
        unchanged = mitigated["direct_energy"] == pytest.approx(mitigated["raw_direct_energy"])
        assert unchanged == (error == 0.0)


@pytest.mark.parametrize("calibrated", [False, True], ids=["snapshot", "same-job-calibration"])
@pytest.mark.parametrize("failure", ["timeout", "nothing"])
def test_mitigation_does_not_use_old_errors_when_the_new_ones_could_not_be_read(
    tmp_path, device, monkeypatch, failure, calibrated
) -> None:
    """The run was created with 15 % readout errors; the jobs run the same circuits with none."""

    bundle = build_tfim_circuit(
        TFIMSpec.rectangular(1, 2), ITEProtocol(beta=1.0, input_mode="basis", basis_bits=(0, 1))
    )

    def executor(error: float) -> IBMRuntimeExecutor:
        readout = ReadoutErrors.symmetric(dict.fromkeys(range(5), error))
        backend = DeviceLikeEmulator(device, readout=readout, gate_noise=False, idle_noise=False)
        return IBMRuntimeExecutor(
            backend=backend,
            shots=2000,
            seed_transpiler=15,
            readout_calibration=calibrated,
            submit=True,
        )

    def answers() -> dict:
        return {
            readout: analyse_run(run.path, write=False, readout=readout)["summary"].get(
                "readout_mitigation", {}
            )
            for readout in ("auto", "snapshot")
        }

    run = create_run(bundle, executor(0.15), root=tmp_path, run_id="run")
    if failure == "timeout":
        monkeypatch.setattr(
            "gauge_simulation.executors.ibm.executor.calibration_snapshot",
            mock.Mock(side_effect=TimeoutError("no answer")),
        )
        reason = "TimeoutError: no answer"
    else:
        monkeypatch.setattr(IBMRuntimeExecutor, "run_calibration", lambda self, plans: None)
        reason = "The executor gave no calibration."
    fetch_results(run, jobs=submit_run(run, executor(0.0), bundle), bundle=bundle)
    for record in load_run(run.path).manifest.jobs:
        assert "circuit_files" not in record.metadata  # the same circuits
        assert record.metadata["calibration_snapshot"] == {"error": reason}
    found = answers()
    told = f"The calibration could not be read when job 'z' was sent: {reason}"
    assert found["snapshot"] == {"error": told}
    if calibrated:  # its own calibration circuits have the errors of the job
        assert "same-job" in found["auto"]["source"]
        assert found["auto"]["direct_energy"] == pytest.approx(found["auto"]["raw_direct_energy"])
        assert found["auto"]["snapshot"] == {"error": told}  # no published values to compare with
    else:
        assert found["auto"] == {"error": told}

    monkeypatch.undo()  # the values can be read again
    fetch_results(run, jobs=submit_run(run, executor(0.0), bundle), bundle=bundle)
    found = answers()
    for answer in found.values():
        assert answer["direct_energy"] == pytest.approx(answer["raw_direct_energy"])
    assert ("direct_energy" in found["auto"].get("snapshot", {})) == calibrated


def test_emulator_runs_through_the_ibm_path_and_mitigation_uses_its_readout(
    tmp_path, monkeypatch
) -> None:
    device = FakeGuadalupeV2()  # 16 qubits: room for the 7-qubit 1x2 circuit
    emulator = DeviceLikeEmulator(device)
    assert emulator.properties() is not None and emulator.target is device.target
    # Runtime's local mode replaces any backend that is not an AerSimulator by
    # AerSimulator.from_backend (Aer's plain model): the emulator must really run.
    prepared = []
    original_prepare = DeviceLikeEmulator.prepare
    monkeypatch.setattr(
        DeviceLikeEmulator,
        "prepare",
        lambda self, circuit: prepared.append(circuit.name) or original_prepare(self, circuit),
    )
    beta = 0.8
    bundle = build_tfim_circuit(TFIMSpec.rectangular(1, 2), ITEProtocol(beta=beta))
    executor = IBMRuntimeExecutor(
        backend=emulator,
        shots=400,
        optimization_level=1,
        submit=True,
        sampler_options={"simulator": {"seed_simulator": 3}},
    )
    run = create_run(
        bundle,
        executor,
        bases=("z", "x"),
        root=tmp_path,
        run_id="emulated",
        predictions=planted.per_term_predictions(bundle.spec, beta),
    )
    snapshot = run.manifest.calibration
    assert snapshot["backend"] == "emulator_fake_guadalupe"
    assert snapshot["readout_model"] == "emulated"
    stored = ReadoutErrors.from_calibration_snapshot(snapshot)
    assert "emulated prob_meas" in stored.source
    for qubit in stored.qubits:
        assert stored.p1_given_0[qubit] == emulator.readout_errors.p1_given_0[qubit]
        assert stored.p0_given_1[qubit] == emulator.readout_errors.p0_given_1[qubit]

    fetch_results(run, jobs=submit_run(run, executor, bundle), bundle=bundle)
    assert len(prepared) == 2  # z and x, each through DeviceLikeEmulator.run
    result = analyse_run(load_run(run.path), bundle=bundle)
    summary = result["summary"]["readout_mitigation"]
    assert "emulated prob_meas" in summary["source"] and "error" not in summary
    assert np.isfinite(summary["direct_energy"]) and summary["direct_energy_stderr"] > 0
    assert all(record.shots == 400 for record in load_run(run.path).manifest.jobs)

    # Without the emulator's own values, a fake-named backend would get symmetric errors.
    plain = calibration_snapshot(device, stored.qubits)
    assert "readout_model" not in plain
    assert ": readout_error" in ReadoutErrors.from_calibration_snapshot(plain).source


def test_ibm_executor_resolves_emulator_names() -> None:
    executor = IBMRuntimeExecutor(backend="emulator:fake_manila")
    backend = executor.resolve_backend()
    assert isinstance(backend, DeviceLikeEmulator)
    assert backend.name == "emulator_fake_manila" and backend.idle_noise
    assert backend.scheduling == "alap"
    assert executor.resolve_backend() is backend  # built once per executor
    for name in ("emulator:", "emulator:auto", "emulator::asap", "emulator:auto:asap"):
        with pytest.raises(ValueError, match="Name the emulated device"):
            IBMRuntimeExecutor(backend=name).resolve_backend()


@pytest.mark.parametrize(
    ("selection", "device_name", "scheduling", "backend_name"),
    [
        ("emulator:fake_manila:alap", "fake_manila", "alap", "emulator_fake_manila"),
        ("emulator:fake_manila:asap", "fake_manila", "asap", "emulator_fake_manila_asap"),
        (" Emulator: FAKE_MANILA : ASAP ", "FAKE_MANILA", "asap", "emulator_fake_manila_asap"),
    ],
)
def test_emulator_names_choose_the_idle_time_schedule(
    selection: str, device_name: str, scheduling: str, backend_name: str
) -> None:
    assert parse_emulator_name(selection) == (device_name, scheduling)
    backend = IBMRuntimeExecutor(backend=selection).resolve_backend()
    assert isinstance(backend, DeviceLikeEmulator)
    assert (backend.scheduling, backend.name, backend.idle_noise) == (scheduling, backend_name, True)
    # The backend name that a run saves leads back to the emulator, in any case.
    for name in (backend_name, backend_name.upper()):
        assert parse_emulator_name(local_backend_selection(name)) == ("fake_manila", scheduling)


@pytest.mark.parametrize(
    ("name", "selection"),
    [
        ("fake_manila", "fake_manila"),
        ("emulator_ibm_fez", "emulator:ibm_fez"),
        ("emulator_ibm_fez_custom", None),
        ("emulator_fake_manila_custom", None),
        ("emulator_fake_manila_no_idle", None),  # the name that tutorial 6 gives, as any other
        ("emulator_mine", None),
        ("emulator_generic_backend_5q", None),
        ("fake_mine", None),
        ("generic_backend_5q", None),
        ("ibm_fez", None),
    ],
)
def test_only_the_name_of_a_known_device_selects_a_local_backend(name, selection) -> None:
    assert local_backend_selection(name) == selection


def test_emulator_names_reject_unknown_schedules() -> None:
    assert parse_emulator_name("fake_manila") is None
    assert parse_emulator_name("ibm_fez") is None
    for selection in ("emulator:fake_manila:late", "emulator:fake_manila:", "emulator:a:asap:b"):
        with pytest.raises(ValueError, match="Unknown emulator scheduling"):
            IBMRuntimeExecutor(backend=selection).resolve_backend()
    # The Python constructor names its ASAP bracket the same way.
    assert DeviceLikeEmulator(FakeManilaV2(), scheduling="asap").name == "emulator_fake_manila_asap"
    assert DeviceLikeEmulator(FakeManilaV2(), scheduling="asap", name="mine").name == "mine"
