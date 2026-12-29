"""Offline tests of the IonQ executor, random-basis inputs and count conversion.

Nothing here contacts IonQ.  ``qiskit_ionq.IonQProvider`` is patched to fail
whenever a test must prove that no provider is built; remote submissions use
an injected recording provider whose backend runs Aer locally.  Statistical
checks compare against exact references within 4 standard errors.
"""

from __future__ import annotations

from dataclasses import dataclass
from math import sqrt
from types import SimpleNamespace
from unittest import mock

import numpy as np
import pytest
from qiskit import QuantumCircuit
from qiskit.providers import JobStatus
from qiskit.result import Result
from qiskit_aer import AerSimulator

from gauge_simulation import ITEProtocol, TFIMSpec
from gauge_simulation.backends import exact_conditioned_energies
from gauge_simulation.circuits import (
    CircuitBundle,
    add_final_measurements,
    build_tfim_circuit,
)
from gauge_simulation.execution import decode_counts
from gauge_simulation.executors import (
    AerExecutor,
    ExecutionJob,
    IonQExecutor,
    aggregate_counts,
    random_basis_instances,
)
from gauge_simulation.executors.base import canonical_counts, job_status_name, look_up_jobs
from gauge_simulation.executors.inputs import split_shots
from gauge_simulation.executors.ionq import (
    execution_from_ionq_results,
    job_groups_for,
    normalize_backend_name,
    supported_noise_models,
)
from gauge_simulation.measurements import (
    conditioned_energy_from_counts,
    joint_count_table,
)
from gauge_simulation.runs import JobRecord

qiskit_ionq = pytest.importorskip("qiskit_ionq")


def _bundle(rows: int, cols: int, beta: float = 0.75, **protocol) -> CircuitBundle:
    return build_tfim_circuit(TFIMSpec.rectangular(rows, cols), ITEProtocol(beta=beta, **protocol))


@dataclass(frozen=True)
class HeavyHexLikeBundle(CircuitBundle):
    kind: str = "heavy_hex"
    physical_layout: tuple[int, ...] | None = None
    layout_backend: str | None = None


def _no_provider():
    """Patch qiskit_ionq.IonQProvider so any construction fails the test."""

    return mock.patch(
        "qiskit_ionq.IonQProvider",
        side_effect=AssertionError("IonQProvider must not be constructed"),
    )


# ----------------------------------------------------------------- validation
def test_backend_names_noise_models_and_error_mitigation_are_validated() -> None:
    assert normalize_backend_name("ionq_simulator") == "simulator"
    assert normalize_backend_name("ionq_qpu.aria-1") == "qpu.aria-1"
    assert normalize_backend_name("QPU.Forte-1") == "qpu.forte-1"
    with pytest.raises(ValueError, match="Unknown IonQ backend"):
        normalize_backend_name("aria")

    allowed = supported_noise_models()
    assert allowed[0] == "ideal" and {"aria-1", "forte-1"} <= set(allowed)
    assert IonQExecutor("simulator", noise_model="FORTE-1").noise_model == "forte-1"
    assert IonQExecutor("simulator").effective_noise_model == "ideal"
    with pytest.raises(ValueError, match="allowed values: \\['ideal', 'aria-1'"):
        IonQExecutor("simulator", noise_model="harmony")
    with pytest.raises(ValueError, match="cloud simulator only"):
        IonQExecutor("qpu.aria-1", noise_model="aria-1")
    with pytest.raises(ValueError, match="cloud simulator only"):
        IonQExecutor(AerSimulator(), noise_model="aria-1")

    qpu = IonQExecutor("qpu.aria-1", error_mitigation=qiskit_ionq.ErrorMitigation.DEBIASING)
    assert qpu.error_mitigation == "debiasing" and qpu.effective_noise_model is None
    assert IonQExecutor("qpu.forte-1", error_mitigation="no_debiasing").error_mitigation == (
        "no_debiasing"
    )
    with pytest.raises(ValueError, match="QPUs only"):
        IonQExecutor("simulator", error_mitigation="debiasing")
    with pytest.raises(ValueError, match="error_mitigation must be one of"):
        IonQExecutor("qpu.aria-1", error_mitigation="zne")
    for kwargs in (
        {"shots": 0},
        {"input_instances": 0},
        {"mixed_input": "zero"},
        {"optimization_level": 4},
    ):
        with pytest.raises(ValueError):
            IonQExecutor("simulator", **kwargs)


def test_remote_submission_is_locked_and_never_builds_a_provider() -> None:
    bundle = _bundle(1, 2)
    with _no_provider() as provider_class:
        for backend in ("simulator", "qpu.aria-1"):
            executor = IonQExecutor(backend, shots=100)
            with pytest.raises(PermissionError, match="IonQ submission is locked"):
                executor.submit(bundle, "z")
        provider_class.assert_not_called()

    injected = mock.Mock()
    with pytest.raises(PermissionError):
        IonQExecutor("simulator", provider=injected).submit(bundle, "z")
    injected.get_backend.assert_not_called()


# ---------------------------------------------------------------- dry runs
def test_offline_compile_reproduces_all_to_all_resource_estimates() -> None:
    with _no_provider() as provider_class:
        two_by_two = IonQExecutor("simulator").compile(_bundle(2, 2), "z")
        one_by_six = IonQExecutor("qpu.forte-1").compile(_bundle(1, 6), "z")
        purification = IonQExecutor("simulator", mixed_input="purification").compile(
            _bundle(2, 2), "z"
        )
        provider_class.assert_not_called()

    # PROJECT_CONTEXT section 3.6: 2x2 -> 12 qubits / 24 two-qubit gates, 1x6 -> 17 / 32.
    assert two_by_two.input_strategy == "random_basis"
    assert two_by_two.num_qubits == 12
    assert set(two_by_two.two_qubit_gates_per_instance) == {24}
    assert len(two_by_two.instances) == 32 and sum(two_by_two.instance_shots) == 1024
    assert all(len(bits) == 4 for bits in two_by_two.instance_basis_bits)
    # Seeded (default seed) ideal simulator: one job per instance, see
    # test_seeded_ideal_simulator_gives_every_instance_its_own_job_and_seed.
    assert two_by_two.num_jobs == 32 and two_by_two.noise_model == "ideal"
    assert one_by_six.num_qubits == 17 and set(one_by_six.two_qubit_gates_per_instance) == {32}
    assert one_by_six.noise_model is None and one_by_six.backend_name == "qpu.forte-1"
    assert purification.input_strategy == "bundle" and len(purification.instances) == 1
    assert purification.num_qubits == 16 and purification.two_qubit_gates_per_instance == (28,)

    summary = two_by_two.to_dict()
    assert summary["two_qubit_gates_per_instance"] == 24
    assert summary["two_qubit_gates_total"] == 24 * 32
    assert summary["instances"][0]["basis_bits"] == "".join(
        str(bit) for bit in two_by_two.instance_basis_bits[0]
    )
    assert "generic all-to-all" in summary["target"]


def test_job_grouping_for_static_and_dynamic_circuits() -> None:
    shots = split_shots(1000, 32)
    assert shots[:8] == (32,) * 8 and shots[8:] == (31,) * 24 and sum(shots) == 1000
    assert job_groups_for(shots, one_per_instance=False) == (
        tuple(range(8)),
        tuple(range(8, 32)),
    )
    assert job_groups_for(shots, one_per_instance=True) == tuple((index,) for index in range(32))
    assert split_shots(5, 32) == (1, 1, 1, 1, 1)

    # Static instances share one job per shot count (QPU, noisy or unseeded simulator) ...
    static = IonQExecutor("simulator", shots=1000, seed=None).compile(_bundle(1, 2), "x")
    assert static.num_jobs == 2 and not static.dynamic
    assert IonQExecutor("qpu.aria-1", shots=1000).compile(_bundle(1, 2), "x").num_jobs == 2
    # ... except on the seeded ideal simulator, where they would share random numbers.
    assert IonQExecutor("simulator", shots=1000).compile(_bundle(1, 2), "x").num_jobs == 32

    dynamic_bundle = _bundle(1, 2, architecture="measure_reset_trajectory", steps=2)
    with pytest.raises(ValueError, match="noise model"):
        IonQExecutor("simulator", shots=1000).compile(dynamic_bundle, "z")
    dynamic = IonQExecutor("simulator", shots=1000, noise_model="aria-1").compile(
        dynamic_bundle, "z"
    )
    assert dynamic.dynamic and dynamic.num_jobs == 32
    assert IonQExecutor("qpu.aria-1", shots=1000).compile(dynamic_bundle, "z").num_jobs == 32


# ------------------------------------------------------------ random inputs
def test_random_basis_instances_are_seeded_and_validated() -> None:
    bundle = _bundle(2, 2)
    first = random_basis_instances(bundle, 32, 1000, seed=11)
    again = random_basis_instances(bundle, 32, 1000, seed=11)
    other = random_basis_instances(bundle, 32, 1000, seed=12)
    bits = [variant.protocol.basis_bits for variant, _ in first]
    assert bits == [variant.protocol.basis_bits for variant, _ in again]
    assert bits != [variant.protocol.basis_bits for variant, _ in other]
    assert [shots for _, shots in first] == list(split_shots(1000, 32))
    assert all(variant.protocol.input_mode == "basis" for variant, _ in first)
    assert all(variant.circuit.num_qubits == 12 for variant, _ in first)
    assert len(set(bits)) > 8  # 32 draws from 16 states cover many of them
    assert len(random_basis_instances(bundle, 32, 5, seed=1)) == 5

    with pytest.raises(ValueError, match="purification"):
        random_basis_instances(first[0][0], 4, 100, seed=1)
    heavy = HeavyHexLikeBundle(
        circuit=bundle.circuit, spec=bundle.spec, protocol=bundle.protocol, layout=bundle.layout
    )
    with pytest.raises(ValueError, match="kind 'heavy_hex'"):
        random_basis_instances(heavy, 4, 100, seed=1)
    with pytest.raises(ValueError, match="shots must be a positive integer"):
        random_basis_instances(bundle, 4, 0, seed=1)


def test_aggregate_counts_requires_identical_register_structure() -> None:
    assert aggregate_counts([{"01 101": 2, "00 000": 1}, {"01 101": 3}, {"11 000": 0}]) == {
        "00 000": 1,
        "01 101": 5,
    }
    with pytest.raises(ValueError, match="register widths"):
        aggregate_counts([{"01 101": 1}, {"01101": 1}])
    with pytest.raises(ValueError, match="non-negative integers"):
        aggregate_counts([{"01 101": -1}])
    with pytest.raises(ValueError, match="at least one"):
        aggregate_counts([])


def test_basis_inputs_reproduce_purification_class_statistics_exactly() -> None:
    """Gauge covariance: every basis input has the purification's class probabilities
    and class-conditioned energies (exact statevector probabilities, 2x2, one cycle)."""

    statevector = AerSimulator(method="statevector")  # MPS truncation is ~1e-8
    purification = _bundle(2, 2)
    reference = exact_conditioned_energies(purification, backend=statevector)["class_energies"]
    reference = reference.set_index("class_id")
    assert len(reference) == 2
    assert reference.loc[0, "zz_energy_probability"] == pytest.approx(0.539218, abs=1e-6)
    for variant, _ in random_basis_instances(purification, 3, 3, seed=4):
        table = exact_conditioned_energies(variant, backend=statevector)["class_energies"]
        table = table.set_index("class_id")
        for column in ("zz_energy_probability", "x_energy_probability", "zz_energy", "x_energy"):
            np.testing.assert_allclose(table[column], reference[column], atol=1e-12, rtol=0)


# ----------------------------------------------------------- count conversion
def _private_ionq(module_name: str, attribute: str):
    """Import a qiskit-ionq internal used to mimic its result formatting."""

    import importlib

    try:
        return getattr(importlib.import_module(module_name), attribute)
    except (ImportError, AttributeError):  # pragma: no cover - depends on qiskit-ionq
        pytest.skip(f"qiskit-ionq internals changed ({module_name}.{attribute} not found)")


def _result(counts_list, header=None) -> Result:
    return Result.from_dict(
        {
            "results": [
                {
                    "shots": int(sum(counts.values())),
                    "success": True,
                    "header": dict(header or {}),
                    "data": {"counts": counts},
                }
                for counts in counts_list
            ],
            "backend_name": "ionq_simulator",
            "backend_version": "0.4",
            "job_id": "synthetic",
            "qobj_id": None,
            "success": True,
        }
    )


def _measurement_map(measured) -> list[int]:
    """clbit index -> measured qubit index (qiskit-ionq's ``meas_mapped``)."""

    mapping = [None] * measured.num_clbits
    for instruction in measured.data:
        if instruction.operation.name == "measure":
            clbit = measured.find_bit(instruction.clbits[0]).index
            mapping[clbit] = measured.find_bit(instruction.qubits[0]).index
    return mapping


def test_canonical_counts_accepts_compact_spaced_hex_and_integer_keys() -> None:
    dynamic = _bundle(
        1, 2, input_mode="basis", basis_bits=(0, 1), architecture="measure_reset_trajectory"
    )
    measured = add_final_measurements(dynamic, "z")
    assert [(r.name, r.size) for r in measured.cregs] == [("record", 3), ("system", 2)]
    # clbits 0..2 record, 3..4 system; clbits {0, 2, 3} set -> 0b01101 = 13.
    for key in ("01 101", "01101", "0xd", 13):
        assert canonical_counts({key: 2}, measured) == {"01 101": 2}
    assert canonical_counts({"01101": 1, "0xd": 2, "00000": 0}, measured) == {"01 101": 3}
    with pytest.raises(ValueError, match="non-negative integers"):
        canonical_counts({"01101": -1}, measured)
    with pytest.raises(ValueError, match="does not fit"):
        canonical_counts({32: 1}, measured)

    coherent = add_final_measurements(_bundle(1, 2, input_mode="basis", basis_bits=(0, 1)), "z")
    assert [(r.name, r.size) for r in coherent.cregs] == [("measurement", 5)]
    assert canonical_counts({"0xd": 1, "01 101": 1}, coherent) == {"01101": 2}


def test_ionq_histograms_convert_to_canonical_keys() -> None:
    """Static circuits: IonQ histogram (bit q = qubit q) -> qiskit-ionq counts ->
    canonical keys, with and without the qiskit header."""

    build_counts = _private_ionq("qiskit_ionq.ionq_job", "_build_counts")
    bundle = _bundle(1, 2, input_mode="basis", basis_bits=(0, 1))
    measured = add_final_measurements(bundle, "z")
    meas_map = _measurement_map(measured)

    def outcome(clbits: set[int]) -> int:
        return sum(2 ** meas_map[clbit] for clbit in clbits)

    # clbits 0..2 = record (bond, field 0, field 1); clbits 3..4 = system (z0, z1).
    outcomes = {outcome({0, 2, 3}): 30, outcome(set()): 50, outcome({1, 4}): 20}
    expected = {"00000": 50, "01101": 30, "10010": 20}
    histogram = {str(value): count / 100 for value, count in outcomes.items()}
    counts, _ = build_counts(histogram, measured.num_qubits, meas_map, 100)
    with_header = _result([counts], {"memory_slots": 5, "creg_sizes": [["measurement", 5]]})
    for result in (_result([counts]), with_header):
        assert canonical_counts(result.get_counts(0), measured) == expected

    execution = execution_from_ionq_results(
        [_result([counts])],
        bundle=bundle,
        basis="z",
        measured_circuits=[measured],
        transpiled_circuits=None,
        job_groups=[(0,)],
        instance_shots=[100],
        instance_basis_bits=[(0, 1)],
        backend_name="simulator",
        job_ids=["job-a"],
    )
    assert execution.counts == expected
    assert execution.register_counts == {"measurement": expected}
    assert execution.job_id == "job-a" and execution.provider == "ionq"
    assert execution.metadata["instances"][0]["basis_bits"] == "01"
    # Record bit j <-> term j (bond first, then fields); bit 0 <-> s = +1.
    table = joint_count_table(bundle, execution.counts, "z").set_index("displayed_key")
    assert table.loc["01101", "record_bits"] == (1, 0, 1)
    assert table.loc["01101", "system_bits"] == (1, 0)
    gamma = bundle.spec.gamma[0]
    assert table.loc["01101", "energy_sample"] == pytest.approx(gamma)  # s=-1, z0 z1=-1
    assert table.loc["10010", "energy_sample"] == pytest.approx(-gamma)  # s=+1, z0 z1=-1
    decoded = decode_counts(bundle, execution.counts)
    assert decoded["summary"]["shots"] == 100 and decoded["summary"]["unique_records"] == 3


def test_ionq_per_shot_register_results_convert_to_record_system_keys() -> None:
    """Dynamic circuits: qiskit-ionq folds per-shot register values (OpenQASM 3
    jobs) into compact keys; they decode as "system record"."""

    job_class = _private_ionq("qiskit_ionq.ionq_job", "IonQJob")
    compress = _private_ionq("qiskit_ionq.helpers", "compress_to_metadata_string")
    sizes_and_labels = _private_ionq("qiskit_ionq.helpers", "get_register_sizes_and_labels")
    bundle = _bundle(
        1, 2, input_mode="basis", basis_bits=(0, 1), architecture="measure_reset_trajectory"
    )
    measured = add_final_measurements(bundle, "z")
    sizes, labels = sizes_and_labels(measured.cregs)
    backend = SimpleNamespace(name="ionq_simulator", backend_version="0.4")
    job = job_class(backend, client=object(), circuit=measured)
    job._status = JobStatus.DONE
    job._execution_time = 0.0
    job._metadata = {
        "metadata": {
            "qiskit_header": compress(
                {"memory_slots": measured.num_clbits, "creg_sizes": sizes, "clbit_labels": labels}
            )
        }
    }
    shots = (
        [{"registers": {"record": [1, 0, 1], "system": [1, 0]}}] * 30
        + [{"registers": {"record": [0, 0, 0], "system": [0, 0]}}] * 50
        + [{"registers": {"record": [0, 1, 0], "system": [0, 1]}}] * 20
    )
    result = job._format_result_qasm3(shots)
    counts = canonical_counts(result.get_counts(0), measured)
    assert counts == {"00 000": 50, "01 101": 30, "10 010": 20}
    table = joint_count_table(bundle, counts, "z").set_index("displayed_key")
    assert table.loc["01 101", "record_bits"] == (1, 0, 1)
    assert table.loc["01 101", "system_bits"] == (1, 0)


def test_a_failed_job_is_told_apart_from_one_that_cannot_be_reached() -> None:
    """qiskit-ionq raises for a failed job, on its handle and when it is looked up by id."""

    job_class = _private_ionq("qiskit_ionq.ionq_job", "IonQJob")
    failed = {"id": "job-1", "status": "failed", "failure": {"code": "Stop", "error": "no beam"}}
    client = SimpleNamespace(retrieve_job=lambda identifier: failed)
    backend = SimpleNamespace(name="ionq_qpu", backend_version="0.4", client=client)
    handle = job_class(backend, circuit=QuantumCircuit(1))
    handle._job_id = "job-1"
    assert job_status_name(handle) == job_status_name(handle) == "ERROR"

    record = JobRecord(basis="z", job_ids=("job-1",), status="RUNNING")
    provider = SimpleNamespace(retrieve_job=lambda identifier: job_class(backend, identifier))
    assert look_up_jobs(provider, record) == ([None], ["ERROR"])
    assert "no beam" in record.error and "error" not in record.metadata

    client.retrieve_job = mock.Mock(side_effect=ConnectionError("offline"))
    record = JobRecord(basis="z", job_ids=("job-1",), status="RUNNING")
    assert look_up_jobs(provider, record) == ([None], ["RUNNING"])
    assert record.metadata == {"error": "job-1: ConnectionError: offline"}


def test_multi_job_results_map_experiments_back_to_instances() -> None:
    bundle = _bundle(1, 2, input_mode="basis", basis_bits=(0, 0))
    measured = add_final_measurements(bundle, "x")
    common = dict(
        bundle=bundle,
        basis="x",
        measured_circuits=[measured] * 3,
        transpiled_circuits=None,
        job_groups=[(0, 2), (1,)],
        backend_name="stand-in",
    )
    execution = execution_from_ionq_results(
        [_result([{"00000": 2, "11000": 1}, {"0x1": 3}]), _result([{"00000": 4}])],
        instance_shots=[3, 4, 3],
        instance_basis_bits=[(0, 0), (1, 0), (0, 1)],
        job_ids=["j0", "j1"],
        **common,
    )
    assert execution.counts == {"00000": 6, "00001": 3, "11000": 1}
    assert execution.shots == 10 and execution.job_id == "j0,j1"
    rows = {row["instance"]: row for row in execution.metadata["instances"]}
    assert rows[2]["counts"] == {"00001": 3} and rows[2]["job_index"] == 0
    assert rows[2]["experiment_index"] == 1
    assert rows[1]["counts"] == {"00000": 4} and rows[1]["basis_bits"] == "10"
    with pytest.raises(ValueError, match="Expected 2 job results"):
        execution_from_ionq_results(
            [_result([{"00000": 1}])],
            instance_shots=[1, 1, 1],
            instance_basis_bits=[None] * 3,
            job_ids=[],
            **common,
        )


def test_execution_job_combines_statuses_and_identifiers() -> None:
    class Job:
        def __init__(self, identifier, status):
            self._identifier, self._status = identifier, status

        def job_id(self):
            return self._identifier

        def status(self):
            return self._status

    def combined(*statuses):
        jobs = [Job(f"id{index}", status) for index, status in enumerate(statuses)]
        return ExecutionJob(provider="ionq", backend="b", raw_jobs=jobs, loader=lambda raw: raw)

    assert combined(JobStatus.DONE, "DONE").status() == "DONE"
    assert combined("DONE", JobStatus.QUEUED, "RUNNING").status() == "QUEUED"
    assert combined("DONE", "SUBMITTED").status() == "SUBMITTED"
    assert combined("DONE", "UNKNOWN").status() == "UNKNOWN"
    assert combined("DONE", "ERROR", "QUEUED").status() == "ERROR"
    job = combined("DONE", "DONE")
    assert job.job_ids == ("id0", "id1") and job.job_id == "id0,id1"
    assert isinstance(job.raw_job, tuple) and len(job.raw_jobs) == 2
    with pytest.raises(ValueError, match="either raw_job or raw_jobs"):
        ExecutionJob(provider="p", backend="b", raw_job=1, raw_jobs=[2], loader=lambda raw: raw)


# ---------------------------------------------------- recording remote provider
class _RecordedJob:
    def __init__(self, identifier: str, counts_list: list[dict[str, int]], shots: int) -> None:
        self._identifier, self._counts_list, self._shots = identifier, counts_list, shots

    def job_id(self) -> str:
        return self._identifier

    def status(self):
        return JobStatus.DONE

    def result(self) -> Result:
        return Result.from_dict(
            {
                "results": [
                    {
                        "shots": self._shots,
                        "success": True,
                        "header": {},
                        "data": {"counts": counts},
                    }
                    for counts in self._counts_list
                ],
                "backend_name": "ionq_simulator",
                "backend_version": "0.4",
                "job_id": self._identifier,
                "qobj_id": None,
                "success": True,
            }
        )


class RecordingIonQBackend(AerSimulator):
    """Stand-in for a remote qiskit-ionq backend: records each run call and
    returns raw hexadecimal count keys, which the executor must canonicalise."""

    def __init__(self) -> None:
        super().__init__()
        self.calls: list[dict[str, object]] = []

    def run(self, run_input, **options):
        circuits = run_input if isinstance(run_input, list) else [run_input]
        self.calls.append({"circuits": circuits, "options": dict(options)})
        shots = options["shots"]
        local = super().run(circuits, shots=shots, seed_simulator=options.get("sampler_seed", 0))
        result = local.result()
        raw = [
            {
                hex(int(key.replace(" ", ""), 2)): value
                for key, value in result.get_counts(index).items()
            }
            for index in range(len(circuits))
        ]
        return _RecordedJob(f"ionq-{len(self.calls)}", raw, shots)

    def retrieve_job(self, job_id):
        return f"retrieved:{job_id}"


class RecordingProvider:
    def __init__(self) -> None:
        self.backend = RecordingIonQBackend()
        self.requested: list[str] = []

    def get_backend(self, name):
        self.requested.append(name)
        return self.backend


def test_remote_simulator_submission_with_injected_provider() -> None:
    provider = RecordingProvider()
    bundle = _bundle(1, 2)
    executor = IonQExecutor(
        "simulator",
        shots=100,
        input_instances=8,
        noise_model="aria-1",
        submit=True,
        seed=40,
        provider=provider,
    )
    with _no_provider() as provider_class:
        job = executor.submit(bundle, "z")
        provider_class.assert_not_called()

    assert provider.requested == ["simulator"]
    calls = provider.backend.calls
    # 100 shots over 8 instances: four of 13 and four of 12 -> two multi-circuit jobs.
    assert [len(call["circuits"]) for call in calls] == [4, 4]
    assert [call["options"] for call in calls] == [
        {"shots": 13, "noise_model": "aria-1", "sampler_seed": executor.job_seed(0, "z")},
        {"shots": 12, "noise_model": "aria-1", "sampler_seed": executor.job_seed(1, "z")},
    ]
    for call in calls:
        for circuit in call["circuits"]:
            assert all(item.operation.name != "PauliEvolution" for item in circuit.data)
    assert job.job_ids == ("ionq-1", "ionq-2") and job.job_id == "ionq-1,ionq-2"
    assert job.status() == "DONE"
    assert job.metadata["job_groups"] == [[0, 1, 2, 3], [4, 5, 6, 7]]

    execution = job.result()
    assert execution.shots == 100 and sum(execution.counts.values()) == 100
    assert all(len(key) == 5 and set(key) <= {"0", "1"} for key in execution.counts)
    assert execution.metadata["noise_model"] == "aria-1"
    assert execution.metadata["input_strategy"] == "random_basis"
    assert [row["requested_shots"] for row in execution.metadata["instances"]] == [13] * 4 + [
        12
    ] * 4
    assert executor.retrieve_job("abc") == "retrieved:abc"


def test_seeded_ideal_simulator_gives_every_instance_its_own_job_and_seed() -> None:
    """qiskit-ionq draws the counts of every circuit of an ideal-simulator job
    from ``RandomState(sampler_seed)``: a seeded run therefore uses one job per
    instance, and the job seeds of the z and x runs differ.  Without a seed the
    instances share multi-circuit jobs and no ``sampler_seed`` is sent."""

    bundle = _bundle(1, 2)
    provider = RecordingProvider()
    seeded = IonQExecutor(
        "simulator", shots=100, input_instances=8, submit=True, seed=40, provider=provider
    )
    assert seeded.one_job_per_instance(dynamic=False)
    assert seeded.compile(bundle, "z").job_groups == tuple((index,) for index in range(8))
    with _no_provider():
        z_job = seeded.submit(bundle, "z")
        x_job = seeded.submit(bundle, "x")
    calls = provider.backend.calls
    assert [len(call["circuits"]) for call in calls] == [1] * 16
    assert [call["options"]["noise_model"] for call in calls] == ["ideal"] * 16
    sent = [call["options"]["sampler_seed"] for call in calls]
    assert sent == [seeded.job_seed(index, "z") for index in range(8)] + [
        seeded.job_seed(index, "x") for index in range(8)
    ]
    assert len(set(sent)) == 16
    assert z_job.metadata["job_groups"] == [[index] for index in range(8)]
    assert z_job.result().shots == 100 and x_job.result().shots == 100

    provider = RecordingProvider()
    unseeded = IonQExecutor(
        "simulator", shots=100, input_instances=8, submit=True, seed=None, provider=provider
    )
    assert not unseeded.one_job_per_instance(dynamic=False)
    with _no_provider():
        unseeded.submit(bundle, "z")
    assert [len(call["circuits"]) for call in provider.backend.calls] == [4, 4]
    assert all("sampler_seed" not in call["options"] for call in provider.backend.calls)


def test_remote_qpu_submission_passes_error_mitigation_only() -> None:
    provider = RecordingProvider()
    executor = IonQExecutor(
        "qpu.aria-1",
        shots=64,
        input_instances=2,
        error_mitigation="debiasing",
        submit=True,
        provider=provider,
    )
    executor.submit(_bundle(1, 2), "x").result()
    assert provider.requested == ["qpu.aria-1"]
    (call,) = provider.backend.calls
    assert call["options"] == {
        "shots": 32,
        "error_mitigation": qiskit_ionq.ErrorMitigation.DEBIASING,
    }


# ------------------------------------------------------- Aer stand-in physics
def _direct_energy(bundle, z_counts, x_counts) -> tuple[float, float]:
    total, variance = 0.0, 0.0
    for basis, counts in (("z", z_counts), ("x", x_counts)):
        table = joint_count_table(bundle, counts, basis)
        weights = table["count"].to_numpy(dtype=float)
        values = table["energy_sample"].to_numpy(dtype=float)
        n = weights.sum()
        mean = float(np.sum(weights * values) / n)
        total += mean
        variance += float(np.sum(weights * (values - mean) ** 2) / (n - 1)) / n
    return total, sqrt(variance)


def test_aer_stand_in_random_basis_matches_purification_within_four_sigma() -> None:
    """2x2, beta = 0.75, one step: 32 random basis inputs (12 qubits) reproduce the
    exact purification (16 qubits) energies and class probabilities."""

    purification = _bundle(2, 2)
    exact = exact_conditioned_energies(purification)
    executor = IonQExecutor(AerSimulator(), shots=4000, input_instances=32, seed=7)
    z_run = executor.run(purification, "z")
    x_run = executor.run(purification, "x")
    assert (
        z_run.measured_circuit.num_qubits == 12
        and z_run.metadata["input_strategy"] == "random_basis"
    )
    assert len(z_run.metadata["instances"]) == 32 and z_run.shots == 4000

    energy, sigma = _direct_energy(purification, z_run.counts, x_run.counts)
    assert abs(energy - exact["direct_unconditioned_energy"]) < 4 * sigma

    sampled = conditioned_energy_from_counts(purification, z_run.counts, x_run.counts)
    classes = sampled["class_energies"].set_index("class_id")
    reference = exact["class_energies"].set_index("class_id")
    for class_id, row in reference.iterrows():
        estimate = classes.loc[class_id]
        assert (
            abs(estimate["energy_estimate"] - row["energy_estimate"])
            < 4 * estimate["energy_stderr"]
        )
        p = row["probability"]
        assert abs(estimate["probability"] - p) < 4 * sqrt(p * (1 - p) / 8000)


def test_job_seeds_never_share_aer_random_streams() -> None:
    """Aer seeds shot i with seed + i: job seeds must be spaced by >= shots, and
    runs with neighbouring seeds must not replay each other's streams."""

    executor = IonQExecutor(AerSimulator(), shots=1000, seed=3)
    seeds = [executor.job_seed(index) for index in range(32)]
    assert all((later - earlier) % 2**32 == 1000 for earlier, later in zip(seeds, seeds[1:]))
    assert all(0 <= seed < 2**32 for seed in seeds)
    neighbour = IonQExecutor(AerSimulator(), shots=1000, seed=4)
    others = [neighbour.job_seed(index) for index in range(32)]
    assert min(abs(a - b) for a in seeds for b in others) >= 1000
    # submit() hashes the basis in as well: the z and x jobs of one run never share a stream.
    z_seeds = [executor.job_seed(index, "z") for index in range(32)]
    x_seeds = [executor.job_seed(index, "x") for index in range(32)]
    assert all((later - earlier) % 2**32 == 1000 for earlier, later in zip(x_seeds, x_seeds[1:]))
    assert min(abs(a - b) for a in z_seeds for b in x_seeds + seeds) >= 1000
    assert IonQExecutor(AerSimulator(), seed=None).job_seed(0) is None
    assert IonQExecutor(AerSimulator(), seed=None).job_seed(0, "x") is None


def test_aer_stand_in_dynamic_circuits_use_one_job_per_instance() -> None:
    """Two-step measure/reset trajectories (1x2) reuse ancillas, so they are
    dynamic: one job per instance, "system record" keys, and the purification
    energy (sampled Aer reference) within 4 combined standard errors."""

    dynamic = _bundle(1, 2, architecture="measure_reset_trajectory", steps=2)
    reference = AerExecutor(shots=4000, seed=1, method="statevector")
    reference_energy, reference_sigma = _direct_energy(
        dynamic, reference.run(dynamic, "z").counts, reference.run(dynamic, "x").counts
    )
    executor = IonQExecutor(AerSimulator(), shots=4000, input_instances=8, seed=3)
    z_job = executor.submit(dynamic, "z")
    x_job = executor.submit(dynamic, "x")
    assert z_job.metadata["dynamic"] and len(z_job.raw_jobs) == 8
    assert z_job.metadata["job_groups"] == [[index] for index in range(8)]
    z_run, x_run = z_job.result(), x_job.result()
    assert z_run.shots == 4000 and x_run.shots == 4000
    assert [register.name for register in z_run.measured_circuit.cregs] == ["record", "system"]
    assert all(len(key) == 9 and key[2] == " " for key in z_run.counts)  # "ss rrrrrr"
    energy, sigma = _direct_energy(dynamic, z_run.counts, x_run.counts)
    assert abs(energy - reference_energy) < 4 * sqrt(sigma**2 + reference_sigma**2)
