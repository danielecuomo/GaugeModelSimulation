"""Offline tests of the IBM Runtime executor: dry runs, layout checks, locks, decoding.

No test contacts IBM Quantum.  Fake backends come from
``qiskit_ibm_runtime.fake_provider``; ``submit=True`` with a fake backend runs
the Runtime SamplerV2 in local mode (noisy Aer).  Noisy runs assert key format,
decoding and agreement with the ideal reference within a noise-aware tolerance;
exact conversions are tested on synthetic SamplerV2 results.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
import json
from types import SimpleNamespace
from unittest import mock

import numpy as np
import pytest
from qiskit import QuantumCircuit
from qiskit.circuit.library import CXGate, Measure, RZGate, SXGate, XGate
from qiskit.circuit import Parameter
from qiskit.primitives.containers import BitArray, DataBin, SamplerPubResult
from qiskit.providers import BackendV2, Options
from qiskit.transpiler import InstructionProperties, Target
from qiskit_ibm_runtime.fake_provider import FakeLagosV2

from gauge_simulation import ITEProtocol, TFIMSpec
from gauge_simulation.backends import exact_conditioned_energies
from gauge_simulation.circuits import (
    CircuitBundle,
    add_final_measurements,
    build_tfim_circuit,
)
from gauge_simulation.execution import decode_counts
from gauge_simulation.executors import AerExecutor, IBMRuntimeExecutor
from gauge_simulation.executors.ibm import (
    FAKE_BACKENDS,
    calibration_snapshot,
    check_native_layout,
    execution_from_sampler_result,
    fake_backend,
    supports_dynamic_circuits,
    two_qubit_gate_count,
    two_qubit_gate_counts,
    usage_seconds,
)
from gauge_simulation.measurements import (
    conditioned_energy_from_counts,
    joint_count_table,
)

# Logical pairs of the 1x2 basis-input circuit are (0,1),(0,3),(1,2),(1,4); this
# layout puts them on FakeFez edges 16-3, 16-23, 3-2, 3-4.  Edge 3-16 does not
# exist on FakeTorino, so the same layout must be rejected there.
FEZ_NATIVE_LAYOUT = (16, 3, 2, 23, 4)


@dataclass(frozen=True)
class HeavyHexLikeBundle(CircuitBundle):
    """Stand-in for the merged CircuitBundle that carries layout fields."""

    kind: str = "heavy_hex"
    physical_layout: tuple[int, ...] | None = None
    layout_backend: str | None = None


class ExplodingService:
    """Any use of the Runtime service fails the test."""

    def __getattr__(self, name):
        raise AssertionError(f"the Runtime service must not be used (accessed {name!r})")


class NoResetBackend(BackendV2):
    """Line-coupled backend that measures but cannot reset qubits."""

    def __init__(self, num_qubits: int = 8) -> None:
        super().__init__(name="no_reset_line")
        target = Target(num_qubits=num_qubits)
        theta = Parameter("theta")
        for gate in (RZGate(theta), SXGate(), XGate(), Measure()):
            target.add_instruction(gate, {(qubit,): None for qubit in range(num_qubits)})
        edges = [(q, q + 1) for q in range(num_qubits - 1)]
        edges += [(q + 1, q) for q in range(num_qubits - 1)]
        target.add_instruction(CXGate(), {edge: None for edge in edges})
        self._target = target

    @property
    def target(self):
        return self._target

    @property
    def max_circuits(self):
        return None

    @classmethod
    def _default_options(cls):
        return Options(shots=1024)

    def run(self, run_input, **options):  # pragma: no cover - never executed
        raise AssertionError("NoResetBackend never runs circuits")


def _basis_bundle() -> CircuitBundle:
    return build_tfim_circuit(
        TFIMSpec.rectangular(1, 2),
        ITEProtocol(beta=0.75, input_mode="basis", basis_bits=(0, 1)),
    )


def _heavy_hex_like(layout) -> HeavyHexLikeBundle:
    bundle = _basis_bundle()
    return HeavyHexLikeBundle(
        circuit=bundle.circuit,
        spec=bundle.spec,
        protocol=bundle.protocol,
        layout=bundle.layout,
        physical_layout=tuple(layout),
        layout_backend="fake_fez",
    )


def test_two_qubit_gate_counts_skip_directives_and_measurements() -> None:
    circuit = QuantumCircuit(3, 1)
    circuit.cx(0, 1)
    circuit.cz(1, 2)
    circuit.cz(0, 2)
    circuit.barrier(0, 1)
    circuit.ccx(0, 1, 2)
    circuit.measure(0, 0)
    assert two_qubit_gate_counts(circuit) == {"cx": 1, "cz": 2}
    assert two_qubit_gate_count(circuit) == 3


def test_fake_backend_names_resolve_without_any_service() -> None:
    from qiskit_ibm_runtime import fake_provider

    for name, device in FAKE_BACKENDS.items():
        if hasattr(fake_provider, device):
            assert fake_backend(name).name == name
        else:  # FakeKingston is newer than the oldest supported qiskit-ibm-runtime
            with pytest.raises(ValueError, match=f"has no fake backend '{name}'"):
                fake_backend(name)
    assert fake_backend("fake_lagos").name == "fake_lagos"  # generic Fake<Name>V2 lookup
    with pytest.raises(ValueError, match="has no fake backend 'fake_atlantis'"):
        fake_backend("fake_atlantis")
    executor = IBMRuntimeExecutor(
        backend="fake_fez", optimization_level=1, service=ExplodingService()
    )
    plan = executor.compile(_basis_bundle(), "z")
    assert plan.backend_name == "fake_fez"


def test_compile_reports_stats_and_never_submits() -> None:
    bundle = build_tfim_circuit(TFIMSpec.rectangular(1, 2), ITEProtocol(beta=0.75))
    executor = IBMRuntimeExecutor(backend="fake_fez", optimization_level=1)
    with mock.patch(
        "qiskit_ibm_runtime.SamplerV2.run", side_effect=AssertionError("compile submitted")
    ):
        plan = executor.compile(bundle, "z")
    assert plan.num_qubits == 7 and plan.measured_circuit.num_clbits == 5
    assert plan.two_qubit_gate_count == sum(plan.two_qubit_gate_counts.values())
    assert plan.two_qubit_gate_counts == {"cz": plan.transpiled_circuit.count_ops()["cz"]}
    assert plan.dynamic is False
    assert len(plan.initial_layout) == len(plan.final_layout) == 7
    assert set(plan.initial_layout) <= set(plan.physical_qubits)
    # Generic bundles may be routed: problems are reported, not raised.
    assert plan.swap_count > 0 and plan.problems[0].startswith("routing inserted")
    assert plan.metadata["require_swap_free"] is False
    edges = {frozenset(edge) for edge in plan.backend.coupling_map.get_edges()}
    for instruction in plan.transpiled_circuit.data:
        if len(instruction.qubits) == 2 and instruction.operation.name != "barrier":
            pair = {plan.transpiled_circuit.find_bit(q).index for q in instruction.qubits}
            assert frozenset(pair) in edges
    json.dumps(plan.to_dict())


def test_native_layout_is_swap_free_on_fez_and_rejected_on_torino() -> None:
    bundle = _basis_bundle()
    plan = IBMRuntimeExecutor(
        backend="fake_fez",
        optimization_level=1,
        initial_layout=FEZ_NATIVE_LAYOUT,
        require_swap_free=True,
    ).compile(bundle, "z")
    assert plan.problems == ()
    assert plan.swap_count == 0
    assert plan.initial_layout == plan.final_layout == FEZ_NATIVE_LAYOUT
    assert set(plan.physical_qubits) == set(FEZ_NATIVE_LAYOUT)
    assert plan.two_qubit_gate_count == 8  # 4 CZ for the ZZZ bond + 2 per field
    with pytest.raises(ValueError, match="not SWAP-free"):
        IBMRuntimeExecutor(
            backend="fake_torino",
            optimization_level=1,
            initial_layout=FEZ_NATIVE_LAYOUT,
            require_swap_free=True,
        ).compile(bundle, "z")


def test_heavy_hex_bundles_default_to_their_layout_and_swap_free_checks() -> None:
    bundle = _heavy_hex_like(FEZ_NATIVE_LAYOUT)
    plan = IBMRuntimeExecutor(backend="fake_fez", optimization_level=1).compile(bundle, "ancilla")
    assert plan.initial_layout == FEZ_NATIVE_LAYOUT
    assert plan.metadata["require_swap_free"] is True
    assert plan.metadata["layout_backend"] == "fake_fez"
    with pytest.raises(ValueError, match="not SWAP-free"):
        IBMRuntimeExecutor(backend="fake_torino", optimization_level=1).compile(bundle, "ancilla")
    # An explicit opt-out reports the problems instead of raising.
    plan = IBMRuntimeExecutor(
        backend="fake_torino", optimization_level=1, require_swap_free=False
    ).compile(bundle, "ancilla")
    assert plan.problems and plan.swap_count > 0


def test_check_native_layout_flags_each_problem_kind() -> None:
    circuit = QuantumCircuit(5)
    circuit.cz(0, 1)
    circuit.cz(0, 4)
    circuit.x(3)
    problems = check_native_layout(circuit, [0, 1], [(0, 1), (1, 2)], swap_count=2)
    assert problems[0] == "routing inserted 2 SWAP gate(s)"
    assert "uncoupled physical pairs: cz on (0, 4) x1" in problems[1]
    assert problems[2] == "active physical qubits outside the layout image: [3, 4]"
    clean = QuantumCircuit(3)
    clean.cz(1, 0)
    assert check_native_layout(clean, [0, 1], [(0, 1)]) == []


def test_invalid_layouts_and_options_are_rejected_early() -> None:
    bundle = _basis_bundle()
    with pytest.raises(ValueError, match="repeat"):
        IBMRuntimeExecutor(initial_layout=[1, 1, 2, 3, 4])
    with pytest.raises(ValueError, match="non-negative"):
        IBMRuntimeExecutor(initial_layout=[0, -1])
    with pytest.raises(ValueError, match="mapping"):
        IBMRuntimeExecutor(sampler_options=["twirling"])
    with pytest.raises(ValueError, match="5 qubits"):
        IBMRuntimeExecutor(backend="fake_fez", initial_layout=[0, 1, 2]).compile(bundle)
    with pytest.raises(ValueError, match="has 156 qubits"):
        IBMRuntimeExecutor(backend="fake_fez", initial_layout=[0, 1, 2, 3, 400]).compile(bundle)
    with pytest.raises(ValueError, match="Invalid sampler_options"):
        IBMRuntimeExecutor(
            backend="fake_lagos", optimization_level=1, sampler_options={"bogus_option": 1}
        ).compile(bundle)


def test_dynamic_circuits_need_measure_and_reset_support() -> None:
    dynamic = build_tfim_circuit(
        TFIMSpec.rectangular(1, 2),
        ITEProtocol(
            beta=0.5,
            steps=2,
            architecture="measure_reset_trajectory",
            input_mode="basis",
            basis_bits=(0, 0),
        ),
    )
    backend = NoResetBackend()
    assert not supports_dynamic_circuits(backend)
    assert supports_dynamic_circuits(fake_backend("fake_fez"))
    with pytest.raises(ValueError, match="measure/reset"):
        IBMRuntimeExecutor(backend=backend, optimization_level=1).compile(dynamic, "z")
    plan = IBMRuntimeExecutor(backend=backend, optimization_level=1).compile(_basis_bundle(), "z")
    assert plan.dynamic is False
    dynamic_plan = IBMRuntimeExecutor(backend="fake_lagos", optimization_level=1).compile(
        dynamic, "z"
    )
    assert dynamic_plan.dynamic is True


def test_submission_lock_holds_before_anything_is_built() -> None:
    executor = IBMRuntimeExecutor(backend="fake_fez")
    assert executor.hardware_submission_enabled is False
    with mock.patch.object(
        IBMRuntimeExecutor, "_runtime_classes", side_effect=AssertionError("built a sampler")
    ):
        with pytest.raises(PermissionError, match="locked"):
            executor.submit(_basis_bundle(), "z")
        plan = SimpleNamespace(problems=(), backend=None)
        with pytest.raises(PermissionError, match="locked"):
            executor.submit_plan(_basis_bundle(), plan)


def _bit_array(rows: list[str]) -> BitArray:
    return BitArray.from_samples(rows, num_bits=len(rows[0]))


def test_sampler_results_are_joined_shot_by_shot_into_canonical_keys() -> None:
    bundle = build_tfim_circuit(
        TFIMSpec.rectangular(1, 2),
        ITEProtocol(beta=0.5, steps=2, architecture="measure_reset_trajectory"),
    )
    measured = add_final_measurements(bundle, "z")
    record = ["000001", "000001", "110000", "000001"]
    system = ["10", "01", "10", "10"]
    pub = SamplerPubResult(
        DataBin(record=_bit_array(record), system=_bit_array(system)),
        metadata={"shots": 4},
    )
    execution = execution_from_sampler_result(
        pub,
        bundle=bundle,
        basis="z",
        measured=measured,
        compiled=None,
        backend_name="fake",
        job_id="job-1",
        metadata={"usage_seconds": 1.5},
    )
    assert execution.counts == {"10 000001": 2, "01 000001": 1, "10 110000": 1}
    assert execution.register_counts == {
        "record": {"000001": 3, "110000": 1},
        "system": {"10": 3, "01": 1},
    }
    assert execution.shots == 4 and execution.job_id == "job-1"
    assert execution.metadata == {"shots": 4, "usage_seconds": 1.5}
    # Record bit 0 is the rightmost character; system bits follow at clbits R..R+n-1.
    table = joint_count_table(bundle, execution.counts, "z").set_index("displayed_key")
    assert table.loc["10 000001", "record_bits"] == (1, 0, 0, 0, 0, 0)
    assert table.loc["10 000001", "system_bits"] == (0, 1)

    coherent = build_tfim_circuit(TFIMSpec.rectangular(1, 2), ITEProtocol(beta=0.5))
    pub = SamplerPubResult(DataBin(measurement=_bit_array(["00101", "00101", "11000"])))
    execution = execution_from_sampler_result(
        pub,
        bundle=coherent,
        basis="ancilla",
        measured=add_final_measurements(coherent, "ancilla"),
        compiled=None,
        backend_name="fake",
        job_id=None,
    )
    assert execution.counts == {"00101": 2, "11000": 1}
    with pytest.raises(RuntimeError, match="lacks classical register"):
        execution_from_sampler_result(
            SamplerPubResult(DataBin(record=_bit_array(record))),
            bundle=bundle,
            basis="z",
            measured=measured,
            compiled=None,
            backend_name="fake",
            job_id=None,
        )


def test_usage_seconds_reads_runtime_metrics_defensively() -> None:
    def job(**methods):
        return SimpleNamespace(**methods)

    complete = {"usage": {"qpu_charge_time_seconds": 4.2, "status": "complete"}}
    assert usage_seconds(job(metrics=lambda: complete)) == 4.2
    pending = {"usage": {"qpu_charge_time_seconds": 0, "status": "pending"}}
    assert usage_seconds(job(metrics=lambda: pending, usage=lambda: 0)) is None
    assert usage_seconds(job(metrics=lambda: {"usage": {"quantum_seconds": 5}})) == 5.0

    def broken():
        raise RuntimeError("network down")

    assert usage_seconds(job(metrics=broken, usage=lambda: 3)) == 3.0
    assert usage_seconds(job(usage=lambda: 0)) is None
    assert usage_seconds(job(usage=broken)) is None
    assert usage_seconds(object()) is None


def test_retrieve_job_uses_the_lazy_service() -> None:
    service = mock.Mock()
    service.job.return_value = SimpleNamespace(status=lambda: "QUEUED")
    executor = IBMRuntimeExecutor(backend="ibm_fez", service=service)
    assert executor.job_status("d1abc") == "QUEUED"
    service.job.assert_called_once_with("d1abc")


def test_a_calibration_value_that_is_not_finite_is_missing() -> None:
    backend = FakeLagosV2()  # a fresh device: its calibration is changed here
    backend.target.update_instruction_properties(
        "measure", (0,), InstructionProperties(error=float("nan"), duration=float("inf"))
    )
    (row,) = calibration_snapshot(backend, [0])["qubits"]
    assert row["t1_s"] > 0 and (row["readout_error"], row["readout_duration_s"]) == (None, None)


def test_calibration_snapshot_on_fake_fez() -> None:
    backend = fake_backend("fake_fez")
    snapshot = calibration_snapshot(backend, FEZ_NATIVE_LAYOUT)
    json.dumps(snapshot)
    assert snapshot["backend"] == "fake_fez" and snapshot["num_qubits"] == 156
    assert snapshot["physical_qubits"] == sorted(FEZ_NATIVE_LAYOUT)
    assert {"cz", "measure", "reset"} <= set(snapshot["operation_names"])
    rows = {row["qubit"]: row for row in snapshot["qubits"]}
    assert set(rows) == set(FEZ_NATIVE_LAYOUT)
    assert all(0 < rows[q]["readout_error"] < 0.5 for q in rows)
    assert all(rows[q]["t1_s"] > 1e-6 and rows[q]["t2_s"] > 1e-6 for q in rows)
    pairs = {tuple(sorted(row["qubits"])) for row in snapshot["two_qubit_gates"]}
    assert pairs == {(2, 3), (3, 4), (3, 16), (16, 23)}
    assert all(0 < row["error"] < 0.5 for row in snapshot["two_qubit_gates"])
    assert snapshot["properties_timestamp"].startswith("20")


class _StubIBMDevice:
    """Stands in for an IBM device backend (``is_local_backend`` is False for it)."""

    name = "ibm_stub"


_StubIBMDevice.__module__ = "qiskit_ibm_runtime.ibm_backend"


def _mock_pub_result(circuit: QuantumCircuit, shots: int, rng) -> SamplerPubResult:
    """Random bits for every classical register of ``circuit``, like IBM's mock results."""

    registers = {
        register.name: _bit_array(
            ["".join(rng.choice(("0", "1"), size=register.size)) for _ in range(shots)]
        )
        for register in circuit.cregs
    }
    return SamplerPubResult(DataBin(**registers), metadata={"shots": shots})


def _stub_sampler_class(
    calls: list, *, run_error=None, dry_run_kwarg=True, drop_register=None, result_shots=None
):
    """A SamplerV2 stand-in recording ``run`` calls; its jobs return random results."""

    rng = np.random.default_rng(5)

    class StubJob:
        def __init__(self, pubs, shots):
            self._pubs, self._shots = pubs, shots

        def job_id(self):
            return "dry-run-1"

        def status(self):
            return "DONE"

        def result(self, timeout=None):
            calls.append(("result", timeout))
            shots = self._shots if result_shots is None else result_shots
            results = [_mock_pub_result(pub, shots, rng) for pub in self._pubs]
            if drop_register is not None:  # a result format this package cannot read
                data = {k: v for k, v in results[0].data.items() if k != drop_register}
                results[0] = SamplerPubResult(DataBin(**data))
            return results

        @property
        def usage_estimation(self):
            if drop_register is not None:
                raise RuntimeError("no estimate yet")
            return {"quantum_seconds": 3.5}

    class StubSampler:
        def __init__(self, mode=None, options=None):
            assert isinstance(mode, _StubIBMDevice) and options is None

        def _run(self, pubs, shots, dry_run):
            calls.append(("run", len(pubs), shots, dry_run))
            if run_error is not None:
                raise run_error
            return StubJob(pubs, shots)

        if dry_run_kwarg:

            def run(self, pubs, *, shots=None, dry_run=False):
                return self._run(pubs, shots, dry_run)

        else:  # qiskit-ibm-runtime before 0.52

            def run(self, pubs, *, shots=None):
                return self._run(pubs, shots, None)

    return StubSampler


def _device_plan(executor: IBMRuntimeExecutor, bundle, basis: str = "z"):
    """Compile on FakeFez, then pretend the plan targets an IBM device."""

    plan = executor.compile(bundle, basis)
    return replace(plan, backend=_StubIBMDevice())


def test_server_dry_run_sends_the_submission_pubs_with_dry_run_and_reports() -> None:
    bundle = _heavy_hex_like(FEZ_NATIVE_LAYOUT)
    compiler = IBMRuntimeExecutor(
        backend="fake_fez", shots=64, optimization_level=1, readout_calibration=True
    )
    plan = _device_plan(compiler, bundle)
    assert plan.problems == () and len(plan.calibration_circuits) == 2
    executor = IBMRuntimeExecutor(
        backend="ibm_stub", shots=64, optimization_level=1, readout_calibration=True
    )
    calls: list = []
    stub = (None, _stub_sampler_class(calls), None)
    with mock.patch.object(executor, "_runtime_classes", return_value=stub):
        report = executor.server_dry_run(bundle, plan)
    assert executor.hardware_submission_enabled is False  # the lock does not apply
    assert calls == [("run", 3, 64, True), ("result", 600.0)]
    local = (
        plan.metadata["qpu_time_estimate"]["seconds"]
        + plan.metadata["readout_calibration"]["qpu_time_estimate_seconds"]
    )
    assert report == {
        "basis": "z",
        "backend": "ibm_stub",
        "pubs": 3,
        "shots": 64,
        "job_id": "dry-run-1",
        "status": "DONE",
        "quantum_seconds_estimate": 3.5,
        "local_estimate_seconds": round(local, 3),
        "decoded": True,
        "note": report["note"],
    }
    assert "no QPU time" in report["note"]
    json.dumps(report)

    calls.clear()  # timeout 0: submit and return; the job keeps running on IBM's side
    with mock.patch.object(executor, "_runtime_classes", return_value=stub):
        report = executor.server_dry_run(bundle, plan, timeout=0)
    assert calls == [("run", 3, 64, True)]
    assert report["job_id"] == "dry-run-1" and report["decoded"] is False
    assert "error" not in report


def test_server_dry_run_reports_failures_instead_of_raising() -> None:
    bundle = _basis_bundle()
    compiler = IBMRuntimeExecutor(backend="fake_fez", shots=32, optimization_level=1)
    plan = _device_plan(compiler, bundle)
    executor = IBMRuntimeExecutor(backend="ibm_stub", shots=32, optimization_level=1)
    assert plan.calibration_circuits == ()

    def dry_run(**stub_options):
        calls: list = []
        sampler = _stub_sampler_class(calls, **stub_options)
        with mock.patch.object(executor, "_runtime_classes", return_value=(None, sampler, None)):
            return executor.server_dry_run(bundle, plan, timeout=None), calls

    report, calls = dry_run()
    assert calls == [("run", 1, 32, True), ("result", None)]
    assert report["decoded"] is True and report["pubs"] == 1 and "error" not in report

    report, _ = dry_run(result_shots=31)  # a short result is flagged, not trusted
    assert report["decoded"] is False
    assert report["error"] == "The result decoded to 31 shots; 32 were sent."

    report, _ = dry_run(run_error=RuntimeError("dry runs are not enabled for this instance"))
    assert report["error"] == "RuntimeError: dry runs are not enabled for this instance"
    assert report["job_id"] is None and report["status"] is None and not report["decoded"]

    report, calls = dry_run(dry_run_kwarg=False)
    assert report["error"].startswith("TypeError:") and calls == []
    assert "unexpected keyword argument 'dry_run'" in report["error"]
    assert report["error"].endswith("need qiskit-ibm-runtime 0.52 or later)")

    register = plan.measured_circuit.cregs[0].name
    report, _ = dry_run(drop_register=register)
    assert report["job_id"] == "dry-run-1" and report["status"] == "DONE"
    assert "lacks classical register" in report["error"] and not report["decoded"]
    assert report["quantum_seconds_estimate"] is None


def test_server_dry_run_refuses_local_backends_and_bad_plans() -> None:
    bundle = _heavy_hex_like(FEZ_NATIVE_LAYOUT)
    executor = IBMRuntimeExecutor(backend="fake_fez", optimization_level=1)
    local_plan = executor.compile(bundle, "z")
    refuse = AssertionError("a refused dry run must not build a sampler")
    with mock.patch.object(executor, "_runtime_classes", side_effect=refuse):
        with pytest.raises(ValueError, match="need an IBM device backend; 'fake_fez'"):
            executor.server_dry_run(bundle, local_plan)
        device_plan = replace(local_plan, backend=_StubIBMDevice())
        with pytest.raises(ValueError, match="configured for 'fake_fez'"):
            executor.server_dry_run(bundle, device_plan)
        with pytest.raises(ValueError, match="layout problems: routing inserted"):
            executor.server_dry_run(
                bundle, replace(device_plan, problems=("routing inserted 1 SWAP",))
            )
        for timeout in (-1.0, float("nan")):
            with pytest.raises(ValueError, match="non-negative"):
                executor.server_dry_run(bundle, device_plan, timeout=timeout)


# Fast end-to-end runs use FakeGuadalupe (16 qubits, readout errors <= 2%): building
# a noise model for FakeFez costs ~5 s per run, so the FakeFez variant is marked slow.
# (FakeLagos is unsuitable: one qubit has a 46% readout error.)
def _local_executor(backend: str = "fake_guadalupe") -> IBMRuntimeExecutor:
    return IBMRuntimeExecutor(
        backend=backend,
        shots=1000,
        optimization_level=1,
        submit=True,
        sampler_options={"simulator": {"seed_simulator": 7}},
    )


def _check_coherent_reuse_z_run(backend: str) -> None:
    bundle = build_tfim_circuit(TFIMSpec.rectangular(1, 2), ITEProtocol(beta=0.75))
    job = _local_executor(backend).submit(bundle, "z")
    execution = job.result()
    assert execution.provider == "ibm" and execution.backend_name == backend
    assert execution.shots == 1000 and sum(execution.counts.values()) == 1000
    assert all(len(key) == 5 and set(key) <= {"0", "1"} for key in execution.counts)
    assert execution.metadata["usage_seconds"] == 0.0  # local jobs are never charged
    decoded = decode_counts(bundle, execution.counts)
    assert decoded["summary"]["probability_sum"] == pytest.approx(1.0)
    assert list(decoded["classes"]["class_id"]) == [0]  # an open chain has one class
    # ZZ energy against the exact noiseless value: 4 sigma of shot noise plus device noise.
    zz = joint_count_table(bundle, execution.counts, "z")
    estimate = float(np.average(zz["energy_sample"], weights=zz["count"]))
    exact = float(exact_conditioned_energies(bundle)["class_energies"]["zz_energy"].iloc[0])
    assert abs(estimate - exact) < 0.15


def test_local_sampler_coherent_reuse_round_trip_on_small_fake_backend() -> None:
    _check_coherent_reuse_z_run("fake_guadalupe")


@pytest.mark.slow
def test_local_sampler_coherent_reuse_round_trip_on_fake_fez() -> None:
    _check_coherent_reuse_z_run("fake_fez")


def test_local_sampler_measure_reset_uses_joint_system_record_keys() -> None:
    bundle = build_tfim_circuit(
        TFIMSpec.rectangular(1, 2),
        ITEProtocol(beta=0.75, steps=2, architecture="measure_reset_trajectory"),
    )
    executor = _local_executor()
    executions = {basis: executor.run(bundle, basis) for basis in ("z", "x")}
    for execution in executions.values():
        assert execution.shots == 1000
        assert set(execution.register_counts) == {"record", "system"}
        for key in execution.counts:
            system_bits, record_bits = key.split(" ")
            assert len(system_bits) == 2 and len(record_bits) == 6
    analysis = conditioned_energy_from_counts(
        bundle, executions["z"].counts, executions["x"].counts
    )
    reference = (
        AerExecutor(shots=4000, seed=11).run(bundle, "z"),
        AerExecutor(shots=4000, seed=12).run(bundle, "x"),
    )
    ideal = conditioned_energy_from_counts(bundle, reference[0].counts, reference[1].counts)
    assert np.isfinite(analysis["direct_unconditioned_energy"])
    assert (
        abs(analysis["direct_unconditioned_energy"] - ideal["direct_unconditioned_energy"]) < 0.25
    )
    assert analysis["class_energies"]["probability"].sum() == pytest.approx(1.0)


def test_submit_plan_rejects_explicit_backend_mismatch() -> None:
    bundle = _basis_bundle()
    plan = IBMRuntimeExecutor(backend="fake_fez", shots=16, optimization_level=0).compile(
        bundle, "z"
    )
    real_a = _StubIBMDevice()

    class _OtherIBMDevice:
        name = "ibm_other"

    _OtherIBMDevice.__module__ = "qiskit_ibm_runtime.ibm_backend"
    other_a = _OtherIBMDevice()

    class _SpoofedRemote:
        name = "fake_fez"

    _SpoofedRemote.__module__ = "qiskit_ibm_runtime.ibm_backend"
    spoofed = _SpoofedRemote()

    refuse = AssertionError("mismatched plan must be rejected before creating a sampler")
    with mock.patch.object(IBMRuntimeExecutor, "_runtime_classes", side_effect=refuse):
        rehearsal = IBMRuntimeExecutor(
            backend="fake_fez", shots=16, submit=True, service=ExplodingService()
        )
        with pytest.raises(ValueError, match="ibm_stub.*fake_fez"):
            rehearsal.submit_plan(bundle, replace(plan, backend=real_a, backend_name="ibm_stub"))
        with pytest.raises(ValueError, match="remote backend.*fake_fez"):
            rehearsal.submit_plan(bundle, replace(plan, backend=spoofed, backend_name="fake_fez"))
        with pytest.raises(ValueError, match="ibm_stub.*fake_fez"):
            rehearsal.submit_plan(bundle, replace(plan, backend=None, backend_name="ibm_stub"))

        by_object = IBMRuntimeExecutor(
            backend=real_a, shots=16, submit=True, service=ExplodingService()
        )
        with pytest.raises(ValueError, match="ibm_other.*ibm_stub"):
            by_object.submit_plan(bundle, replace(plan, backend=other_a, backend_name="ibm_other"))

        emulator = IBMRuntimeExecutor(
            backend="emulator:fake_fez", shots=16, submit=True, service=ExplodingService()
        )
        with pytest.raises(ValueError, match="fake_fez.*emulator:fake_fez"):
            emulator.submit_plan(bundle, plan)
        with pytest.raises(ValueError, match="emulator_fake_fez_asap.*emulator:fake_fez"):
            emulator.submit_plan(
                bundle, replace(plan, backend=SimpleNamespace(name="emulator_fake_fez_asap"))
            )

    seen_modes: list = []

    class _RecordingSampler:
        def __init__(self, mode=None, options=None) -> None:
            seen_modes.append(mode)

        def run(self, pubs, *, shots=None):
            return SimpleNamespace(job_id=lambda: "ok-1", status=lambda: "QUEUED")

    with mock.patch.object(
        IBMRuntimeExecutor, "_runtime_classes", return_value=(None, _RecordingSampler, None)
    ):
        for selection, target in [
            ("ibm_stub", real_a),
            ("auto", real_a),
            ("emulator:fake_fez", SimpleNamespace(name="emulator_fake_fez")),
        ]:
            runner = IBMRuntimeExecutor(
                backend=selection, shots=16, submit=True, service=ExplodingService()
            )
            job = runner.submit_plan(bundle, replace(plan, backend=target))
            assert job.job_id == "ok-1"
            assert seen_modes[-1] is target


def test_loaded_run_is_submitted_on_its_own_backend(tmp_path) -> None:
    """A run loaded from disk has no plans: resubmission must not pick a new device."""

    from qiskit.transpiler import InstructionProperties

    from gauge_simulation.runs import create_run, load_run, submit_run

    class _RemoteLineBackend(NoResetBackend):
        def __init__(self, name: str) -> None:
            super().__init__(num_qubits=8)
            self.name = name
            measure = self._target["measure"]
            for qubit in range(8):
                measure[(qubit,)] = InstructionProperties(duration=1e-6, error=0.02)

    _RemoteLineBackend.__module__ = "qiskit_ibm_runtime.ibm_backend"
    devices = {name: _RemoteLineBackend(name) for name in ("ibm_alpha", "ibm_beta", "ibm_gamma")}

    class _RotatingService:
        """least_busy names a different device on every call."""

        def __init__(self) -> None:
            self.least_busy_calls = 0

        def least_busy(self, **kwargs):
            chosen = list(devices.values())[self.least_busy_calls % 3]
            self.least_busy_calls += 1
            return chosen

        def backend(self, name, **kwargs):
            return devices[name]

    service = _RotatingService()
    bundle = _basis_bundle()
    creator = IBMRuntimeExecutor(backend="auto", shots=32, optimization_level=0, service=service)
    run = create_run(bundle, creator, bases=("z", "x"), root=tmp_path, run_id="alpha")
    assert run.manifest.backend == "ibm_alpha" and not run.manifest.local_backend
    assert service.least_busy_calls == 1

    submitted_on: list = []

    class _RecordingSampler:
        def __init__(self, mode=None, options=None) -> None:
            self.mode = mode

        def run(self, pubs, *, shots=None):
            submitted_on.append(self.mode)
            identifier = f"job-{len(submitted_on)}"
            return SimpleNamespace(job_id=lambda: identifier, status=lambda: "QUEUED")

    resumer = IBMRuntimeExecutor(
        backend="auto", shots=32, optimization_level=0, submit=True, service=service
    )
    from qiskit.transpiler import generate_preset_pass_manager

    with mock.patch.object(
        IBMRuntimeExecutor,
        "_runtime_classes",
        return_value=(None, _RecordingSampler, generate_preset_pass_manager),
    ):
        jobs = submit_run(load_run(run.path), resumer, bundle)
    assert set(jobs) == {"z", "x"}
    assert submitted_on == [devices["ibm_alpha"], devices["ibm_alpha"]]
    assert service.least_busy_calls == 1  # no device was picked again
    statuses = {record.basis: record.status for record in load_run(run.path).manifest.jobs}
    assert statuses == {"z": "QUEUED", "x": "QUEUED"}

    # Local and remote never mix: a saved fake_fez run is not sent to IBM devices by
    # 'auto', and a run on an IBM device is not sent to a local backend. Both are refused
    # before a sampler exists, and nothing is recorded.
    local = create_run(
        bundle,
        IBMRuntimeExecutor(backend="fake_fez", shots=32, optimization_level=0),
        bases=("z", "x"),
        root=tmp_path,
        run_id="local",
    )
    remote = create_run(bundle, creator, bases=("z", "x"), root=tmp_path, run_id="beta")
    assert remote.manifest.backend == "ibm_beta"
    refuse = AssertionError("a mismatched executor must be refused before creating a sampler")
    with mock.patch.object(IBMRuntimeExecutor, "_runtime_classes", side_effect=refuse):
        to_devices = IBMRuntimeExecutor(
            backend="auto", shots=32, submit=True, service=ExplodingService()
        )
        with pytest.raises(ValueError, match="local backend 'fake_fez'.*auto"):
            submit_run(load_run(local.path), to_devices, bundle)
        to_fake = IBMRuntimeExecutor(
            backend="fake_fez", shots=32, submit=True, service=ExplodingService()
        )
        with pytest.raises(ValueError, match="'ibm_beta'.*'fake_fez'"):
            submit_run(load_run(remote.path), to_fake, bundle)
    assert load_run(local.path).manifest.jobs == () and load_run(remote.path).manifest.jobs == ()


def test_auto_backend_pins_one_device_and_calibration_per_run(tmp_path) -> None:
    from qiskit.transpiler import InstructionProperties

    from gauge_simulation.runs import create_run

    class _CalibratedLineBackend(NoResetBackend):
        def __init__(self, name: str, readout_error: float) -> None:
            super().__init__(num_qubits=8)
            self.name = name
            measure = self._target["measure"]
            for qubit in range(8):
                measure[(qubit,)] = InstructionProperties(duration=1e-6, error=readout_error)

    alpha = _CalibratedLineBackend("ibm_alpha", 0.01)
    beta = _CalibratedLineBackend("ibm_beta", 0.09)

    class _AlternatingService:
        def __init__(self) -> None:
            self.calls = 0

        def least_busy(self, **kwargs):
            chosen = alpha if self.calls % 2 == 0 else beta
            self.calls += 1
            return chosen

    service = _AlternatingService()
    bundle = _basis_bundle()
    executor = IBMRuntimeExecutor(
        backend="auto", shots=32, optimization_level=0, service=service
    )
    run = create_run(bundle, executor, bases=("z", "x"), root=tmp_path, run_id="auto")
    assert service.calls == 1
    assert run.plans["z"].backend is alpha and run.plans["x"].backend is alpha
    assert run.manifest.backend == "ibm_alpha"
    assert run.manifest.calibration["backend"] == "ibm_alpha"
    assert all(
        row["readout_error"] == pytest.approx(0.01) for row in run.manifest.calibration["qubits"]
    )

    plan_beta = executor.compile(bundle, "z", backend=beta)
    assert service.calls == 1
    pinned_run = create_run(
        bundle, executor, bases=("z", "x"), plans={"z": plan_beta}, root=tmp_path, run_id="beta"
    )
    assert service.calls == 1
    assert pinned_run.plans["x"].backend is beta
    assert pinned_run.manifest.calibration["backend"] == "ibm_beta"
    assert all(
        row["readout_error"] == pytest.approx(0.09)
        for row in pinned_run.manifest.calibration["qubits"]
    )

    with pytest.raises(ValueError, match="one IBM backend"):
        executor.compile_for_run(bundle, ("z", "x"), {"z": run.plans["z"], "x": plan_beta})
    with pytest.raises(ValueError, match="multiple IBM backends"):
        executor.run_calibration({"z": run.plans["z"], "x": plan_beta})
