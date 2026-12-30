"""Quantinuum is experimental: the factory refuses it, and its executor sends nothing by default.

pytket is not needed: the converter and the backend are stand-ins that record their calls.
"""

from __future__ import annotations

import sys
from types import ModuleType
from unittest import mock

import pytest

from gauge_simulation import ExecutionConfig, GaugeITEExperiment, ITEProtocol, TFIMSpec
from gauge_simulation.circuits import build_tfim_circuit
from gauge_simulation.executors import create_executor
from gauge_simulation.executors.quantinuum import QuantinuumExecutor
from gauge_simulation.runs import create_run, load_run, submit_run

SPEC, PROTOCOL = TFIMSpec.rectangular(1, 2), ITEProtocol(beta=0.5)
BUNDLE = build_tfim_circuit(SPEC, PROTOCOL)


@pytest.fixture
def converter(monkeypatch) -> mock.Mock:
    module = ModuleType("pytket.extensions.qiskit")
    module.qiskit_to_tk = mock.Mock()
    for name in ("pytket", "pytket.extensions"):
        monkeypatch.setitem(sys.modules, name, ModuleType(name))
    monkeypatch.setitem(sys.modules, module.__name__, module)
    return module.qiskit_to_tk


@pytest.mark.parametrize("submit", [False, True])
def test_the_factory_refuses_the_experimental_provider(submit) -> None:
    backend = mock.Mock()
    config = ExecutionConfig(provider="quantinuum", backend=backend, submit=submit)
    with pytest.raises(ValueError, match="experimental and disabled in create_executor"):
        create_executor(config)
    with pytest.raises(ValueError, match="experimental and disabled in create_executor"):
        GaugeITEExperiment(SPEC, PROTOCOL, execution=config)
    assert not backend.mock_calls


class _OwnCheck(QuantinuumExecutor):
    def check_for_run(self, bundle, basis, plan=None, *, record=None) -> None:
        """Replaces the check of a saved run, and with it the first look at the lock."""


@pytest.mark.parametrize("executor_type", [QuantinuumExecutor, _OwnCheck])
def test_a_direct_executor_sends_nothing_by_default(tmp_path, converter, executor_type) -> None:
    backend = mock.Mock()
    executor = executor_type(backend, shots=8)
    run = create_run(BUNDLE, executor, root=tmp_path, run_id="run")
    for send in (
        lambda: executor.submit(BUNDLE, "z"),
        lambda: executor.run(BUNDLE, "z"),
        lambda: submit_run(run, executor, BUNDLE),
    ):
        with pytest.raises(PermissionError, match="Quantinuum submission is locked"):
            send()
    assert not converter.called and not backend.get_compiled_circuit.called
    assert not backend.process_circuit.called and load_run(run.path).manifest.jobs == ()


def test_the_executor_sends_a_circuit_if_asked(converter) -> None:
    backend = mock.Mock()
    QuantinuumExecutor(backend, shots=8, submit=True).submit(BUNDLE, "z")
    compiled = backend.get_compiled_circuit.return_value
    backend.process_circuit.assert_called_once_with(compiled, n_shots=8)
