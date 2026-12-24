"""The method-style API returns exactly what the module functions return."""

from __future__ import annotations

from collections.abc import Callable
from typing import Any

import numpy as np
import pandas as pd
import pytest

from gauge_simulation.circuits import add_final_measurements, build_tfim_circuit
from gauge_simulation.execution import CircuitExecution, decode_counts
from gauge_simulation.executors import AerExecutor, BackendExecutor, ExecutionJob
from gauge_simulation.experiments import GaugeITEExperiment
from gauge_simulation.measurements import (
    conditioned_energy_from_counts,
    direct_energy_from_counts,
    joint_count_table,
    term_correlators_from_counts,
)
from gauge_simulation.models import TFIMSpec
from gauge_simulation.protocols import ITEProtocol
from gauge_simulation.runs import Run, analyse_run, load_run, refresh_status


def _assert_same(actual: Any, expected: Any) -> None:
    if isinstance(expected, pd.DataFrame):
        pd.testing.assert_frame_equal(actual, expected)
    elif isinstance(expected, dict):
        assert set(actual) == set(expected)
        for key, value in expected.items():
            _assert_same(actual[key], value)
    elif isinstance(expected, (list, tuple)):
        assert len(actual) == len(expected)
        for left, right in zip(actual, expected):
            _assert_same(left, right)
    else:
        np.testing.assert_equal(actual, expected)


def _check(method: Callable[[], Any], function: Callable[[], Any]) -> None:
    """The method returns what the function returns, or fails the same way."""
    try:
        expected = function()
    except Exception as error:  # noqa: BLE001 - the method must raise the same type
        with pytest.raises(type(error)):
            method()
        return
    _assert_same(method(), expected)


def test_run_lifecycle_methods_match_the_module_functions(tmp_path) -> None:
    bundle = build_tfim_circuit(TFIMSpec.rectangular(2, 2), ITEProtocol(beta=0.75))
    executor = AerExecutor(shots=2000, seed=5)
    run = Run.create(bundle, executor, root=tmp_path, run_id="methods")
    jobs = run.submit(executor)  # bundle rebuilt from the manifest
    assert [record.basis for record in run.manifest.jobs] == ["z", "x"]
    assert set(run.fetch(jobs=jobs)) == {"z", "x"}

    reloaded = Run.load(run.path)
    assert reloaded.rebuild_bundle().circuit == bundle.circuit
    assert reloaded.fetch() == {}  # nothing left to fetch
    _check(lambda: reloaded.refresh(), lambda: refresh_status(load_run(run.path)))
    _check(lambda: reloaded.analyse(write=False), lambda: analyse_run(load_run(run.path), write=False))


def test_result_analysis_methods_match_the_module_functions() -> None:
    result = GaugeITEExperiment(TFIMSpec.rectangular(2, 2), ITEProtocol(beta=0.75)).run("energy")
    bundle, z, x = result.bundle, result.counts("z"), result.counts("x")
    _check(result.conditioned_energy, lambda: conditioned_energy_from_counts(bundle, z, x))
    _check(result.direct_energy, lambda: direct_energy_from_counts(bundle, z, x))
    _check(result.term_correlators, lambda: term_correlators_from_counts(bundle, z, x))
    _check(lambda: result.decoded("z"), lambda: decode_counts(bundle, z))
    _check(lambda: result.joint_counts("x"), lambda: joint_count_table(bundle, x, "x"))
    with pytest.raises(KeyError, match="no 'ancilla' execution"):
        result.counts("ancilla")


def test_custom_executor_hooks_drive_run_lifecycle_without_provider_branches(tmp_path) -> None:
    """A custom BackendExecutor subclass works with Run.create/submit/fetch via its hooks."""

    class CustomExecutor(BackendExecutor):
        provider = "custom_qpu"

        def __init__(self, shots: int = 16) -> None:
            self.shots = shots
            self.backend = "custom_sim"
            self.seed = 7
            self.submitted_with_plan: list[str] = []

        def run_options(self) -> dict[str, Any]:
            return {"mode": "demo"}

        def is_local_run(self, plans=None) -> bool:
            return False

        def run_calibration(self, plans) -> dict[str, Any]:
            return {"backend": self.backend, "source": "custom"}

        def submit(self, bundle, basis: str = "ancilla") -> ExecutionJob:
            return ExecutionJob(
                provider=self.provider,
                backend=self.backend,
                job_id=f"custom-{basis}",
                loader=lambda raw: raw,
            )

        def submit_for_run(self, bundle, basis: str, plan=None, *, on_job=None) -> ExecutionJob:
            self.submitted_with_plan.append(basis)
            return self.submit(bundle, basis)

        def fetch_job_record(self, run, record, bundle):
            measured = add_final_measurements(bundle, record.basis)
            key = "0" * bundle.spec.num_system_qubits + " " + "0" * bundle.spec.num_terms
            execution = CircuitExecution(
                bundle=bundle,
                basis=record.basis,
                shots=self.shots,
                seed=self.seed,
                measured_circuit=measured,
                transpiled_circuit=None,
                counts={key: self.shots},
                backend_name=self.backend,
                provider=self.provider,
                job_id=record.job_ids[0],
            )
            return "DONE", execution, 0.25

    bundle = build_tfim_circuit(TFIMSpec.rectangular(2, 2), ITEProtocol(beta=0.5))
    executor = CustomExecutor(shots=16)
    run = Run.create(bundle, executor, bases=("z", "x"), root=tmp_path, run_id="custom")
    assert run.manifest.provider_options == {"mode": "demo"}
    assert run.manifest.calibration == {"backend": "custom_sim", "source": "custom"}
    assert run.manifest.local_backend is False

    run.submit(executor, bundle)
    assert executor.submitted_with_plan == ["z", "x"]
    fetched = Run.load(run.path).fetch(executor=executor, bundle=bundle)
    assert set(fetched) == {"z", "x"}
    reloaded = Run.load(run.path)
    assert all(record.status == "DONE" and record.usage_seconds == 0.25 for record in reloaded.manifest.jobs)


def test_honeycomb_embedding_bundle_and_experiment_methods_match_functions() -> None:
    from qiskit_ibm_runtime.fake_provider import FakeFez, FakeTorino

    from gauge_simulation import (
        CircuitBundle,
        HoneycombEmbedding,
        PlantedExecutor,
    )
    from gauge_simulation.circuits import bundle_resource_row
    from gauge_simulation.heavy_hex import (
        build_heavy_hex_bundle,
        check_layout_on_backend,
        embed_honeycomb,
        qubit_error_scores,
    )

    fez, torino = FakeFez(), FakeTorino()
    embedding = HoneycombEmbedding.from_backend(fez, 6)
    expected_embedding = embed_honeycomb(fez, 6, qubit_error=qubit_error_scores(fez))
    assert embedding == expected_embedding
    assert HoneycombEmbedding.from_backend(fez, 6, calibration=False) == embed_honeycomb(fez, 6)

    bundle = embedding.bundle(1.0, input_strategy="zero", gate_order="compact")
    assert isinstance(bundle, CircuitBundle)
    expected_bundle = build_heavy_hex_bundle(
        embedding, embedding.spec(), 1.0, input_strategy="zero", gate_order="compact"
    )
    assert bundle.circuit == expected_bundle.circuit
    assert bundle.measure("z") == add_final_measurements(bundle, "z")
    assert bundle.resources() == bundle_resource_row(bundle)
    assert embedding.check_on(fez) == []
    assert bundle.check_on(fez) == []
    assert embedding.check_on(torino) == check_layout_on_backend(embedding, torino)
    assert bundle.check_on(torino) == check_layout_on_backend(bundle, torino)

    experiment = GaugeITEExperiment.from_bundle(
        embedding.bundle(1.0), executor=PlantedExecutor(shots=4000, seed=11)
    )
    assert experiment.bundle.kind == "heavy_hex"
    result = experiment.run("energy")
    energy, stderr = result.direct_energy()
    assert stderr > 0 and energy < -4.0
    assert not result.planted_comparison().empty

    higher_beta = experiment.with_protocol(beta=1.5)
    assert higher_beta.bundle.kind == "heavy_hex"
    assert higher_beta.protocol.beta == 1.5
    assert higher_beta.bundle.physical_layout == embedding.physical_qubits

    with pytest.raises(ValueError, match="bundle must match"):
        GaugeITEExperiment(TFIMSpec.rectangular(2, 2), bundle.protocol, bundle=bundle)


def test_an_experiment_with_its_own_executor_records_no_other_settings() -> None:
    experiment = GaugeITEExperiment(
        TFIMSpec.rectangular(1, 2), ITEProtocol(beta=0.5), executor=AerExecutor(shots=50, seed=1)
    )
    assert experiment.execution_config is None
    assert experiment.with_protocol(beta=1.0).execution_config is None
    result = experiment.run()
    assert result.config.execution is None
    assert result.executions["ancilla"].shots == 50


@pytest.mark.parametrize("change", [{"input_mode": "zero"}, {"input_mode": "ZERO", "beta": 0.5}])
def test_with_protocol_drops_the_bits_of_a_basis_input(change) -> None:
    protocol = ITEProtocol(beta=1.0, input_mode="basis", basis_bits=(0, 1))
    fixed = GaugeITEExperiment(TFIMSpec.rectangular(1, 2), protocol)
    zero = fixed.with_protocol(**change).protocol
    assert (zero.input_mode, zero.basis_bits) == ("zero", None)
    assert fixed.with_protocol(beta=0.5).protocol.basis_bits == (0, 1)


def test_with_protocol_keeps_execution_settings_and_heavy_hex_limits() -> None:
    from dataclasses import replace

    from qiskit_ibm_runtime.fake_provider import FakeFez

    from gauge_simulation import HoneycombEmbedding
    from gauge_simulation.config import ExecutionConfig

    execution = ExecutionConfig(shots=777, seed=5)
    generic = GaugeITEExperiment(
        TFIMSpec.rectangular(2, 2), ITEProtocol(beta=1.0), execution=execution
    )
    derived = generic.with_protocol(beta=0.5, steps=2)
    assert derived.protocol == ITEProtocol(beta=0.5, steps=2)
    assert derived.execution_config == execution
    assert derived.executor is generic.executor

    embedding = HoneycombEmbedding.from_backend(FakeFez(), 6, calibration=False)
    heavy = GaugeITEExperiment.from_bundle(
        embedding.bundle(1.0, gate_order="compact"), execution=execution
    )
    zero = heavy.with_protocol(beta=0.5, input_mode="zero")
    assert zero.bundle.kind == "heavy_hex"
    assert zero.protocol == replace(heavy.protocol, beta=0.5, input_mode="zero")
    assert zero.bundle.circuit.metadata["gate_order"] == "compact"
    assert zero.execution_config == execution
    assert heavy.with_protocol(steps=1).bundle.circuit == heavy.bundle.circuit
    fixed = heavy.with_protocol(beta=0.5, input_mode="basis", basis_bits=(0, 1, 0, 1, 1, 0))
    assert fixed.with_protocol(input_mode="zero").bundle.circuit == zero.bundle.circuit
    with pytest.raises(ValueError, match="basis_bits"):
        fixed.with_protocol(input_mode="zero", basis_bits=(0, 1, 0, 1, 1, 0))
    for change in (
        {"steps": 2},
        {"angle_mapping": "linear"},
        {"architecture": "fresh_trajectory"},
    ):
        with pytest.raises(ValueError, match=f"not {next(iter(change))}"):
            heavy.with_protocol(**change)
