"""The method-style API returns exactly what the module functions return."""

from __future__ import annotations

from collections.abc import Callable
from typing import Any

import numpy as np
import pandas as pd
import pytest

from gauge_simulation.ancilla_resolved.circuits import build_tfim_circuit
from gauge_simulation.ancilla_resolved.execution import decode_counts
from gauge_simulation.ancilla_resolved.executors import AerExecutor
from gauge_simulation.ancilla_resolved.experiments import GaugeITEExperiment
from gauge_simulation.ancilla_resolved.measurements import (
    conditioned_energy_from_counts,
    joint_count_table,
)
from gauge_simulation.ancilla_resolved.models import TFIMSpec
from gauge_simulation.ancilla_resolved.planted import (
    direct_energy_from_counts,
    term_correlators_from_counts,
)
from gauge_simulation.ancilla_resolved.protocols import ITEProtocol
from gauge_simulation.ancilla_resolved.runs import Run, analyse_run, load_run, refresh_status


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
