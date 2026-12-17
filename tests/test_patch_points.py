"""Patch targets from before the December refactor still reach the internal callers.

``runs``, ``executors.ibm`` and ``heavy_hex`` were single modules before they
became packages, so ``mock.patch.object(runs, "executor_for_run", ...)``
replaced the function that ``fetch_results`` calls.  ``_compat.PatchPoints``
keeps that working.  Each test replaces one function at its old path (the
package) and at its new one (the module that calls it) and checks that the
internal caller uses the replacement.  Everything runs offline.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import replace
import importlib
import math
from pathlib import Path
import shutil
import sys
from types import ModuleType, SimpleNamespace
from typing import Any
from unittest import mock

import pytest

from gauge_simulation.ancilla_resolved import IBMRuntimeExecutor, heavy_hex, runs
from gauge_simulation.ancilla_resolved._compat import PatchPoints
from gauge_simulation.ancilla_resolved.circuits import build_tfim_circuit
from gauge_simulation.ancilla_resolved.executors import AerExecutor, ExecutionJob
from gauge_simulation.ancilla_resolved.models import TFIMSpec
from gauge_simulation.ancilla_resolved.protocols import ITEProtocol
from gauge_simulation.ancilla_resolved.runs import RETRIEVE_FAILED, Run, load_run, record_jobs

_PACKAGE = "gauge_simulation.ancilla_resolved"
lifecycle = importlib.import_module(f"{_PACKAGE}.runs.lifecycle")
analysis = importlib.import_module(f"{_PACKAGE}.runs.analysis")
ibm_package = importlib.import_module(f"{_PACKAGE}.executors.ibm")
ibm_executor = importlib.import_module(f"{_PACKAGE}.executors.ibm.executor")
embedding_module = importlib.import_module(f"{_PACKAGE}.heavy_hex.embedding")
layout_module = importlib.import_module(f"{_PACKAGE}.heavy_hex.layout")

OLD_OR_NEW = pytest.mark.parametrize("old_path", [True, False], ids=["package", "module"])


# ------------------------------------------------------------- the helper itself
@pytest.fixture
def toy() -> SimpleNamespace:
    """Package ``toy`` and its module ``toy.impl``; both bind ``helper``."""

    package, module = ModuleType("toy"), ModuleType("toy.impl")
    package.__path__ = []
    module.__package__ = "toy"

    def helper() -> str:
        return "original"

    package.helper = module.helper = helper
    with mock.patch.dict(sys.modules, {"toy": package, "toy.impl": module}):
        yield SimpleNamespace(package=package, module=module, helper=helper)


def test_patch_points_follow_a_replacement_on_the_package_or_the_module(toy) -> None:
    points = PatchPoints("toy.impl", toy.helper)
    assert points("helper") is toy.helper
    with mock.patch.object(toy.module, "helper", return_value="module"):
        assert points("helper")() == "module"
    with mock.patch.object(toy.package, "helper", return_value="package"):
        assert points("helper")() == "package"
        with mock.patch.object(toy.module, "helper", return_value="module"):
            assert points("helper")() == "package"  # the old path wins if both are replaced
    assert points("helper") is toy.helper
    del toy.package.helper  # a package that does not export the function
    with mock.patch.object(toy.module, "helper", return_value="module"):
        assert points("helper")() == "module"


def test_patch_points_refuse_a_function_the_module_does_not_bind(toy) -> None:
    def stray() -> str:
        return "stray"

    with pytest.raises(ValueError, match=r"toy\.impl\.stray is not bound"):
        PatchPoints("toy.impl", stray)


def test_every_patch_point_starts_at_the_package_export() -> None:
    """Unpatched, each internal caller uses the function its package exports."""

    points = [
        (runs, lifecycle, ("create_run", "executor_for_run", "fetch_results")),
        (runs, lifecycle, ("load_run", "refresh_status", "submit_run")),
        (runs, analysis, ("analyse_run",)),
        (ibm_package, ibm_executor, ("calibration_snapshot", "fake_backend", "is_local_backend")),
        (heavy_hex, embedding_module, ("faulty_components",)),
        (heavy_hex, layout_module, ("faulty_components",)),
    ]
    for package, module, names in points:
        for name in names:
            assert module._patch_points(name) is getattr(package, name), (module.__name__, name)


# ------------------------------------------------------------------- runs
@pytest.fixture(scope="module")
def saved_run(tmp_path_factory: pytest.TempPathFactory) -> Run:
    """A small Aer run directory (compiled offline, never submitted)."""

    bundle = build_tfim_circuit(TFIMSpec.rectangular(2, 2), ITEProtocol(beta=0.75))
    root = tmp_path_factory.mktemp("runs")
    return Run.create(bundle, AerExecutor(shots=16, seed=5), root=root, run_id="patched")


Expected = Callable[[Run], tuple[tuple[Any, ...], dict[str, Any]]]
_RUN_METHODS: list[tuple[str, ModuleType, Callable[[Run], Any], Expected]] = [
    (
        "create_run",
        lifecycle,
        lambda run: Run.create("bundle", "executor", root="root"),
        lambda run: (("bundle", "executor"), {"root": "root"}),
    ),
    ("load_run", lifecycle, lambda run: Run.load("path"), lambda run: (("path",), {})),
    (
        "submit_run",
        lifecycle,
        lambda run: run.submit("executor", "bundle"),
        lambda run: ((run, "executor", "bundle"), {}),
    ),
    (
        "refresh_status",
        lifecycle,
        lambda run: run.refresh(executor="executor"),
        lambda run: ((run,), {"executor": "executor"}),
    ),
    (
        "fetch_results",
        lifecycle,
        lambda run: run.fetch(refetch=True),
        lambda run: ((run,), {"refetch": True}),
    ),
    (
        "analyse_run",
        analysis,
        lambda run: run.analyse(readout="raw"),
        lambda run: ((run,), {"readout": "raw"}),
    ),
]


@OLD_OR_NEW
@pytest.mark.parametrize(
    ("name", "module", "call", "expected"), _RUN_METHODS, ids=[row[0] for row in _RUN_METHODS]
)
def test_run_methods_use_a_replaced_lifecycle_function(
    saved_run: Run,
    old_path: bool,
    name: str,
    module: ModuleType,
    call: Callable[[Run], Any],
    expected: Expected,
) -> None:
    sentinel = object()
    with mock.patch.object(runs if old_path else module, name, return_value=sentinel) as stub:
        assert call(saved_run) is sentinel
    args, kwargs = expected(saved_run)
    stub.assert_called_once_with(*args, **kwargs)


@pytest.fixture
def pending_run(saved_run: Run, tmp_path: Path) -> Run:
    """A copy of ``saved_run`` whose jobs wait at a (pretend) remote provider."""

    run = load_run(shutil.copytree(saved_run.path, tmp_path / saved_run.path.name))
    run.manifest = replace(run.manifest, local_backend=False)
    jobs = {
        basis: ExecutionJob(
            provider=run.manifest.provider,
            backend=run.manifest.backend,
            raw_job=SimpleNamespace(job_id=lambda b=basis: f"job-{b}", status=lambda: "QUEUED"),
            loader=lambda raw: raw,
            metadata={"basis": basis, "shots": 16},
        )
        for basis in run.manifest.bases
    }
    return record_jobs(run, jobs)


@OLD_OR_NEW
def test_refresh_and_fetch_build_their_executor_with_a_replaced_executor_for_run(
    pending_run: Run, old_path: bool
) -> None:
    def unreachable(*_args: Any) -> Any:
        raise RuntimeError("stub provider is unreachable")

    stub = SimpleNamespace(retrieve_job=unreachable, fetch_job_record=unreachable)
    target = runs if old_path else lifecycle
    with mock.patch.object(target, "executor_for_run", return_value=stub) as factory:
        assert pending_run.refresh() == {"z": "QUEUED", "x": "QUEUED"}
        assert pending_run.fetch() == {}
    assert [call.args[0].run_id for call in factory.call_args_list] == [pending_run.run_id] * 2
    records = load_run(pending_run.path).manifest.jobs
    assert {record.status for record in records} == {RETRIEVE_FAILED}
    assert {record.metadata["error"] for record in records} == {
        "RuntimeError: stub provider is unreachable"
    }


# ------------------------------------------------------------ executors.ibm
@OLD_OR_NEW
@pytest.mark.parametrize("selection", ["fake_fez", "emulator:fake_fez"])
def test_ibm_backend_resolution_uses_a_replaced_fake_backend(old_path: bool, selection: str) -> None:
    target = ibm_package if old_path else ibm_executor
    with mock.patch.object(target, "fake_backend", wraps=ibm_executor.fake_backend) as stub:
        IBMRuntimeExecutor(backend=selection).resolve_backend()
    stub.assert_called_once_with("fake_fez")


@OLD_OR_NEW
def test_ibm_compile_uses_a_replaced_is_local_backend(old_path: bool) -> None:
    bundle = build_tfim_circuit(TFIMSpec.rectangular(1, 2), ITEProtocol(beta=0.5))
    executor = IBMRuntimeExecutor(backend="fake_fez", optimization_level=1)
    assert executor.compile(bundle, "z").metadata["local_backend"] is True
    target = ibm_package if old_path else ibm_executor
    with mock.patch.object(target, "is_local_backend", return_value=False) as stub:
        plan = executor.compile(bundle, "z")
    assert stub.called
    assert plan.metadata["local_backend"] is False
    assert executor.is_local_run({"z": plan}) is False


@OLD_OR_NEW
def test_ibm_run_calibration_uses_a_replaced_calibration_snapshot(old_path: bool) -> None:
    backend = object()
    plans = {
        "z": SimpleNamespace(backend=backend, physical_qubits=(3, 1)),
        "x": SimpleNamespace(backend=backend, physical_qubits=(1, 2)),
    }
    target = ibm_package if old_path else ibm_executor
    with mock.patch.object(target, "calibration_snapshot", return_value={"from": "stub"}) as stub:
        assert IBMRuntimeExecutor(backend="fake_fez").run_calibration(plans) == {"from": "stub"}
    stub.assert_called_once_with(backend, [1, 2, 3])


# ---------------------------------------------------------------- heavy_hex
@pytest.fixture(scope="module")
def fez() -> Any:
    from qiskit_ibm_runtime.fake_provider import FakeFez

    return FakeFez()


@OLD_OR_NEW
def test_embed_honeycomb_uses_a_replaced_faulty_components(fez: Any, old_path: bool) -> None:
    target = heavy_hex if old_path else embedding_module
    real = embedding_module.faulty_components
    with mock.patch.object(target, "faulty_components", wraps=real) as stub:
        embedding = heavy_hex.embed_honeycomb(fez, 6)
    stub.assert_called_once_with(fez)
    spin = embedding.spin_qubits[0]
    with mock.patch.object(target, "faulty_components", return_value=((spin,), ())):
        assert spin not in heavy_hex.embed_honeycomb(fez, 6).spin_qubits


@OLD_OR_NEW
def test_check_layout_on_backend_uses_a_replaced_faulty_components(
    fez: Any, old_path: bool
) -> None:
    embedding = heavy_hex.embed_honeycomb(fez, 6)
    assert heavy_hex.check_layout_on_backend(embedding, fez) == []
    spin = embedding.spin_qubits[0]
    target = heavy_hex if old_path else layout_module
    with mock.patch.object(target, "faulty_components", return_value=((spin,), ())) as stub:
        problems = heavy_hex.check_layout_on_backend(embedding, fez)
    stub.assert_called_once_with(fez, max_readout_error=math.inf)
    assert problems == [f"Qubits [{spin}] are flagged faulty on fake_fez; re-embed the patch."]
