"""Offline tests of run directories: manifest, circuits, counts, re-fetching, analysis.

IBM retrieval by job id uses a stub executor whose ``retrieve_job`` returns
synthetic Runtime jobs; IonQ retrieval uses an injected provider whose
backend runs Aer locally and keeps jobs by id.  Nothing contacts a provider.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
import json
import re
import threading
import time
from types import SimpleNamespace
from unittest import mock

import numpy as np
import pandas as pd
import pytest
from qiskit.primitives.containers import BitArray, DataBin, SamplerPubResult
from qiskit.providers import JobStatus
from qiskit_aer import AerSimulator

from gauge_simulation import ITEProtocol, TFIMSpec, runs
from gauge_simulation.circuits import build_tfim_circuit
from gauge_simulation.cli import main
from gauge_simulation.display import format_jobs_report
from gauge_simulation.executors import (
    AerExecutor,
    BackendExecutor,
    ExecutionJob,
    IBMRuntimeExecutor,
    IonQExecutor,
)
from gauge_simulation.executors.factory import (
    executor_class_for_provider,
    executor_for_manifest,
)
from gauge_simulation.measurements import conditioned_energy_from_counts
from gauge_simulation.mitigation import ReadoutErrors
from gauge_simulation.runs import (
    BUNDLE_REBUILDERS,
    INCOMPLETE,
    SUBMITTING,
    RunManifest,
    analyse_run,
    create_run,
    fetch_results,
    git_info,
    json_safe,
    load_run,
    rebuild_bundle,
    record_jobs,
    refresh_status,
    submit_run,
)
from gauge_simulation.workflows import planted_predictions

FEZ_NATIVE_LAYOUT = (16, 3, 2, 23, 4)  # SWAP-free for the 1x2 basis-input circuit


def _basis_bundle():
    return build_tfim_circuit(
        TFIMSpec.rectangular(1, 2), ITEProtocol(beta=0.75, input_mode="basis", basis_bits=(0, 1))
    )


def test_create_run_writes_the_layout_and_round_trips_the_manifest(tmp_path) -> None:
    bundle = _basis_bundle()
    executor = IBMRuntimeExecutor(
        backend="fake_fez",
        shots=100,
        optimization_level=1,
        initial_layout=FEZ_NATIVE_LAYOUT,
        sampler_options={"simulator": {"seed_simulator": 7}},
    )
    run = create_run(
        bundle,
        executor,
        bases=("z", "x", "z"),
        root=tmp_path,
        run_id="demo run",
        predictions={"exact_zz": -0.3},
    )
    assert run.path == tmp_path / "demo_run"
    files = sorted(
        path.relative_to(run.path).as_posix() for path in run.path.rglob("*") if path.is_file()
    )
    assert files == [
        f"circuits/{basis}_{stage}.{suffix}"
        for basis in ("x", "z")
        for stage in ("measured", "transpiled")
        for suffix in ("qpy", "txt")
    ] + ["manifest.json", "predictions.json"]

    manifest = run.manifest
    assert manifest.schema_version == 1 and manifest.bases == ("z", "x")
    assert (manifest.provider, manifest.backend, manifest.shots) == ("ibm", "fake_fez", 100)
    assert manifest.local_backend and manifest.optimization_level == 1
    assert manifest.account == {"profile": None, "instance": None}
    assert manifest.provider_options == {
        "initial_layout": list(FEZ_NATIVE_LAYOUT),
        "require_swap_free": None,
        "seed_transpiler": 2026,
        "readout_calibration": False,
    }
    assert manifest.sampler_options == {"simulator": {"seed_simulator": 7}}
    assert manifest.input_strategy == "basis" and manifest.protocol["basis_bits"] == [0, 1]
    assert manifest.model["lattice"]["edges"] == [[0, 1]]
    assert manifest.model["gamma"] == [pytest.approx(np.pi / 4)]
    assert manifest.bundle == {"kind": "generic", "physical_layout": None, "layout_backend": None}
    plan = run.plans["z"]
    assert manifest.compile_stats["z"]["two_qubit_gate_count"] == plan.two_qubit_gate_count
    assert manifest.compile_stats["z"]["swap_count"] == 0
    assert manifest.compile_stats["z"]["initial_layout"] == list(FEZ_NATIVE_LAYOUT)
    assert manifest.calibration["physical_qubits"] == sorted(FEZ_NATIVE_LAYOUT)
    assert {"qiskit", "qiskit-ibm-runtime", "qiskit-ionq"} <= set(manifest.environment["packages"])
    assert set(manifest.git) == {"commit", "dirty"}

    text = run.manifest_path.read_text(encoding="utf-8")
    assert text == json.dumps(manifest.to_dict(), indent=2, sort_keys=True) + "\n"
    reloaded = load_run(run.path)
    assert reloaded.manifest == manifest
    assert load_run(run.manifest_path).manifest == manifest
    assert reloaded.load_circuits("z", "transpiled") == [plan.transpiled_circuit]
    assert reloaded.load_circuits("z") == [plan.measured_circuit]
    assert reloaded.load_predictions() == {"exact_zz": -0.3}
    assert reloaded.load_counts("z") is None
    with pytest.raises(FileExistsError):
        create_run(bundle, executor, root=tmp_path, run_id="demo run")


def test_manifest_redacts_credentials_and_rejects_unknown_fields() -> None:
    manifest = RunManifest(
        run_id="r",
        created_utc="2026-12-06T00:00:00Z",
        provider="ibm",
        backend="ibm_fez",
        shots=1,
        bases=("z",),
        provider_options={"api_token": "abc", "nested": {"Password": "x", "keep": [1, (2, 3)]}},
        sampler_options={"environment": {"secret_key": "y", "job_tags": ["a"]}},
    )
    assert manifest.provider_options == {
        "api_token": "<redacted>",
        "nested": {"Password": "<redacted>", "keep": [1, [2, 3]]},
    }
    assert manifest.sampler_options == {
        "environment": {"secret_key": "<redacted>", "job_tags": ["a"]}
    }
    assert "abc" not in json.dumps(manifest.to_dict())
    assert RunManifest.from_dict(manifest.to_dict()) == manifest
    with pytest.raises(ValueError, match="Unknown run manifest field"):
        RunManifest.from_dict({**manifest.to_dict(), "surprise": 1})
    with pytest.raises(ValueError, match="schema_version"):
        RunManifest.from_dict({**manifest.to_dict(), "schema_version": 2})
    assert json_safe({"nan": float("nan"), "n": np.int64(3), "s": {2, 1}, "t": (1, 2)}) == {
        "nan": None,
        "n": 3,
        "s": [1, 2],
        "t": [1, 2],
    }


def test_aer_round_trip_reproduces_the_in_memory_numbers(tmp_path) -> None:
    bundle = build_tfim_circuit(TFIMSpec.rectangular(2, 2), ITEProtocol(beta=0.75))
    executor = AerExecutor(shots=2000, seed=5)
    run = create_run(bundle, executor, root=tmp_path, run_id="aer", predictions={"note": "none"})
    assert run.manifest.local_backend and run.manifest.provider == "aer"
    assert run.manifest.input_strategy == "purification"
    assert not run.circuit_path("z", "transpiled").exists()

    jobs = submit_run(run, executor, bundle)
    assert [record.basis for record in run.manifest.jobs] == ["z", "x"]
    assert all(record.shots == 2000 for record in run.manifest.jobs)
    with pytest.raises(ValueError, match="local backend"):
        fetch_results(load_run(run.path))
    fetched = fetch_results(run, jobs=jobs)
    assert set(fetched) == {"z", "x"}

    reloaded = load_run(run.path)
    for record in reloaded.manifest.jobs:
        assert record.status == "DONE" and record.counts_path == f"counts/{record.basis}.json"
    z_counts, x_counts = jobs["z"].result().counts, jobs["x"].result().counts
    assert reloaded.load_counts("z") == z_counts and reloaded.load_counts("x") == x_counts
    rebuilt = rebuild_bundle(reloaded)
    assert rebuilt.circuit == bundle.circuit and rebuilt.protocol == bundle.protocol
    assert rebuilt.spec.lattice.edges == bundle.spec.lattice.edges

    analysis = analyse_run(reloaded)
    expected = conditioned_energy_from_counts(bundle, z_counts, x_counts)
    summary = analysis["summary"]
    assert summary["direct_unconditioned_energy"] == expected["direct_unconditioned_energy"]
    assert summary["class_reconstructed_energy"] == expected["class_reconstructed_energy"]
    assert summary["classes_in_one_basis"] == []
    pd.testing.assert_frame_equal(analysis["tables"]["class_energies"], expected["class_energies"])
    assert summary["shots"] == {"z": 2000, "x": 2000} and summary["predictions"] == {"note": "none"}
    stored = json.loads((reloaded.path / "analysis" / "summary.json").read_text(encoding="utf-8"))
    assert stored["direct_unconditioned_energy"] == expected["direct_unconditioned_energy"]
    assert (reloaded.path / "analysis" / "class_energies.csv").exists()
    assert fetch_results(reloaded) == {}  # nothing left to fetch


def test_counts_keep_the_saved_key_order_so_estimates_ignore_the_provider_order() -> None:
    # Aer lists count keys in an order that depends on its thread count, and the
    # estimators add floating-point terms in key order. CircuitExecution sorts the
    # keys as run directories save them, so any listing order gives the same bits.
    bundle = build_tfim_circuit(TFIMSpec.rectangular(2, 2), ITEProtocol(beta=0.75))
    executor = AerExecutor(shots=2000, seed=5)
    z, x = executor.run(bundle, "z"), executor.run(bundle, "x")
    assert list(z.counts) == sorted(z.counts) and list(x.counts) == sorted(x.counts)
    reference = conditioned_energy_from_counts(bundle, z.counts, x.counts)
    rng = np.random.default_rng(3)
    for _ in range(10):
        z_any, x_any = (
            replace(execution, counts=dict(sorted(execution.counts.items(), key=lambda _: rng.random())))
            for execution in (z, x)
        )
        estimate = conditioned_energy_from_counts(bundle, z_any.counts, x_any.counts)
        assert estimate["direct_unconditioned_energy"] == reference["direct_unconditioned_energy"]
        assert estimate["class_reconstructed_energy"] == reference["class_reconstructed_energy"]


class _RuntimeJob:
    """Synthetic qiskit-ibm-runtime job: status, SamplerV2 result, usage metrics."""

    def __init__(
        self, status: str, rows: list[str] | None = None, usage: float | None = 0.0
    ) -> None:
        self._status, self._rows, self._usage = status, rows, usage

    def status(self) -> str:
        return self._status

    def result(self):
        data = DataBin(measurement=BitArray.from_samples(self._rows, num_bits=len(self._rows[0])))
        return [SamplerPubResult(data, metadata={"shots": len(self._rows)})]

    def metrics(self):
        return {"usage": {"qpu_charge_time_seconds": self._usage, "status": "complete"}}


def test_ibm_results_are_fetched_by_job_id_in_a_later_session(tmp_path) -> None:
    bundle = _basis_bundle()
    executor = IBMRuntimeExecutor(backend="fake_fez", shots=4, optimization_level=1)
    run = create_run(bundle, executor, root=tmp_path, run_id="ibm", include_calibration=False)
    assert run.manifest.calibration is None
    run.manifest = replace(run.manifest, local_backend=False)  # as if sent to a real QPU
    run.save()
    handles = {
        basis: ExecutionJob(
            provider="ibm",
            backend="fake_fez",
            raw_job=SimpleNamespace(
                job_id=lambda basis=basis: f"job-{basis}", status=lambda: "QUEUED"
            ),
            loader=lambda raw: raw,
            metadata={"basis": basis, "shots": 4},
        )
        for basis in ("z", "x")
    }
    record_jobs(run, handles, submitted_utc="2026-12-06T00:00:00Z")
    assert [(r.basis, r.job_ids, r.status) for r in run.manifest.jobs] == [
        ("z", ("job-z",), "QUEUED"),
        ("x", ("job-x",), "QUEUED"),
    ]

    queue = {"job-z": _RuntimeJob("RUNNING"), "job-x": _RuntimeJob("QUEUED")}
    stub = SimpleNamespace(retrieve_job=lambda job_id: queue[job_id])
    assert fetch_results(load_run(run.path), executor=stub) == {}
    assert [r.status for r in load_run(run.path).manifest.jobs] == ["RUNNING", "QUEUED"]

    queue["job-z"] = _RuntimeJob("DONE", ["01101", "01101", "00000", "10010"], usage=2.5)

    def flaky(job_id):
        if job_id == "job-x":
            raise RuntimeError("service unavailable")
        return queue[job_id]

    fetched = fetch_results(load_run(run.path), executor=SimpleNamespace(retrieve_job=flaky))
    assert set(fetched) == {"z"} and fetched["z"].job_id == "job-z"
    reloaded = load_run(run.path)
    z_record, x_record = reloaded.manifest.job("z"), reloaded.manifest.job("x")
    assert (z_record.status, z_record.usage_seconds, z_record.counts_path) == (
        "DONE",
        2.5,
        "counts/z.json",
    )
    assert reloaded.load_counts("z") == {"00000": 1, "01101": 2, "10010": 1}
    assert x_record.status == "QUEUED" and "service unavailable" in x_record.metadata["error"]

    queue["job-x"] = _RuntimeJob("RUNNING")  # a later answer clears the old error message
    assert fetch_results(load_run(run.path), executor=stub) == {}
    x_record = load_run(run.path).manifest.job("x")
    assert x_record.status == "RUNNING" and "error" not in x_record.metadata

    queue["job-x"] = _RuntimeJob("DONE", ["00000"] * 4, usage=1.0)
    fetched = fetch_results(reloaded, executor=stub)
    assert set(fetched) == {"x"}
    x_record = load_run(run.path).manifest.job("x")
    assert x_record.status == "DONE" and "error" not in x_record.metadata
    assert analyse_run(load_run(run.path))["summary"]["shots"] == {"z": 4, "x": 4}

    queue["job-x"] = _RuntimeJob("DONE", ["11111"] * 4, usage=3.0)  # collected: read only on demand
    assert fetch_results(load_run(run.path), executor=stub) == {}
    assert set(fetch_results(load_run(run.path), executor=stub, refetch=True)) == {"z", "x"}
    again = load_run(run.path)
    assert again.load_counts("x") == {"11111": 4} and again.manifest.job("x").usage_seconds == 3.0

    queue["job-x"] = _RuntimeJob("DONE", ["11111"] * 4, usage=None)  # this answer lacks the usage
    assert set(fetch_results(again, executor=stub, refetch=True)) == {"z", "x"}
    assert load_run(run.path).manifest.job("x").usage_seconds == 3.0


class _StoredJob:
    def __init__(self, identifier: str, result) -> None:
        self._identifier, self._result = identifier, result

    def job_id(self) -> str:
        return self._identifier

    def status(self):
        return JobStatus.DONE

    def result(self):
        return self._result


class _KeepingIonQBackend(AerSimulator):
    """Stand-in for a remote IonQ backend that keeps jobs for retrieval by id."""

    def __init__(self) -> None:
        super().__init__()
        self.stored: dict[str, _StoredJob] = {}
        self.options_log: list[dict] = []

    def run(self, run_input, **options):
        self.options_log.append(dict(options))
        circuits = run_input if isinstance(run_input, list) else [run_input]
        run_kwargs = {"shots": options["shots"]}
        if "sampler_seed" in options:
            run_kwargs["seed_simulator"] = options["sampler_seed"]
        result = super().run(circuits, **run_kwargs).result()
        job = _StoredJob(f"ionq-{len(self.stored) + 1}", result)
        self.stored[job.job_id()] = job
        return job

    def retrieve_job(self, job_id):
        return self.stored[job_id]


def test_ionq_results_are_fetched_by_job_id_in_a_later_session(tmp_path) -> None:
    backend = _KeepingIonQBackend()
    provider = SimpleNamespace(get_backend=lambda name: backend)
    bundle = build_tfim_circuit(TFIMSpec.rectangular(1, 2), ITEProtocol(beta=0.75))
    executor = IonQExecutor(
        "simulator",
        shots=200,
        input_instances=4,
        noise_model="aria-1",
        submit=True,
        seed=11,
        provider=provider,
    )
    with mock.patch("qiskit_ionq.IonQProvider", side_effect=AssertionError("no provider")):
        run = create_run(bundle, executor, root=tmp_path, run_id="ionq")
    assert run.manifest.provider_options == {
        "error_mitigation": None,
        "input_instances": 4,
        "mixed_input": "random_basis",
        "noise_model": "aria-1",
    }
    assert run.manifest.input_strategy == "random_basis" and not run.manifest.local_backend
    assert run.manifest.compile_stats["z"]["num_instances"] == 4
    assert len(run.load_circuits("z")) == 4 and len(run.load_circuits("x", "transpiled")) == 4

    jobs = submit_run(run, executor, bundle)
    z_record = run.manifest.job("z")
    assert z_record.metadata["job_groups"] == [[0, 1, 2, 3]] and z_record.shots == 200
    planned = [row["basis_bits"] for row in run.manifest.compile_stats["z"]["instances"]]
    assert (
        z_record.metadata["instance_basis_bits"] == planned
    )  # same seeded instances as the dry run

    later = IonQExecutor("simulator", shots=200, noise_model="aria-1", provider=provider)
    fetched = fetch_results(load_run(run.path), executor=later)
    assert fetched["z"].counts == jobs["z"].result().counts
    assert fetched["x"].counts == jobs["x"].result().counts
    summary = analyse_run(load_run(run.path))["summary"]
    expected = conditioned_energy_from_counts(
        bundle, jobs["z"].result().counts, jobs["x"].result().counts
    )
    assert summary["direct_unconditioned_energy"] == expected["direct_unconditioned_energy"]


def test_rebuild_bundle_uses_the_registry_and_checks_registers(tmp_path, monkeypatch) -> None:
    bundle = _basis_bundle()
    run = create_run(bundle, AerExecutor(shots=10), bases=("z",), root=tmp_path, run_id="kind")
    run.manifest = replace(run.manifest, bundle={**run.manifest.bundle, "kind": "custom_kind"})
    run.save()
    with pytest.raises(ValueError, match="No bundle rebuilder registered for kind 'custom_kind'"):
        rebuild_bundle(run.path)

    seen = []

    def rebuild(spec, protocol, info):
        seen.append(info["kind"])
        return build_tfim_circuit(spec, protocol)

    monkeypatch.setitem(BUNDLE_REBUILDERS, "custom_kind", rebuild)
    assert rebuild_bundle(run.path).protocol == bundle.protocol and seen == ["custom_kind"]

    def wrong(spec, protocol, info):
        return build_tfim_circuit(
            spec, replace(protocol, architecture="measure_reset_trajectory", steps=2)
        )

    monkeypatch.setitem(BUNDLE_REBUILDERS, "custom_kind", wrong)
    with pytest.raises(ValueError, match="does not describe these circuits"):
        rebuild_bundle(run.path)


def test_git_info_tolerates_missing_git(tmp_path, monkeypatch) -> None:
    assert git_info(tmp_path) == {"commit": None, "dirty": None}  # not a checkout
    info = git_info()
    assert info["commit"] is None or len(info["commit"]) == 40
    monkeypatch.setattr(
        runs.manifest.subprocess, "run", mock.Mock(side_effect=FileNotFoundError("git"))
    )
    assert git_info() == {"commit": None, "dirty": None}


def test_analyse_run_adds_readout_mitigation_from_the_calibration(tmp_path) -> None:
    """Local FakeGuadalupe run: the snapshot's (symmetric) readout errors rescale each term."""

    from gauge_simulation import planted
    from gauge_simulation.mitigation import ReadoutErrors, measured_qubits

    beta = 0.8
    bundle = build_tfim_circuit(TFIMSpec.rectangular(1, 2), ITEProtocol(beta=beta))
    executor = IBMRuntimeExecutor(
        backend="fake_guadalupe",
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
        run_id="mitigated",
        predictions=planted.per_term_predictions(bundle.spec, beta),
    )
    fetch_results(run, jobs=submit_run(run, executor, bundle), bundle=bundle)
    result = analyse_run(load_run(run.path), bundle=bundle)
    summary = result["summary"]["readout_mitigation"]
    assert "readout_error" in summary["source"] and "error" not in summary
    table = result["tables"]["readout_mitigated_comparison"]
    assert (run.path / "analysis" / "readout_mitigated_comparison.csv").exists()
    # Symmetric errors: every mitigated term is the raw term divided by its readout scales.
    readout = ReadoutErrors.from_calibration_snapshot(run.manifest.calibration)
    qubits = {basis: measured_qubits(run.load_circuits(basis, "transpiled")[0]) for basis in "zx"}
    n_record = bundle.layout.num_record_bits
    for term, row in zip(bundle.spec.terms, table.itertuples(index=False)):
        basis = "z" if term.kind == "ZZ" else "x"
        bits = [term.index] + [n_record + site for site in term.sites]
        scale = np.prod([readout.scale(qubits[basis][bit]) for bit in bits])
        assert row.mitigated == pytest.approx(row.raw / scale, rel=1e-12)
    assert summary["raw_direct_energy"] == pytest.approx(
        result["summary"]["direct_unconditioned_energy"], abs=1e-12
    )
    assert analyse_run(load_run(run.path), bundle=bundle, readout=None, write=False)[
        "summary"
    ].get("readout_mitigation") is None


def _local_run(root, bases=("z", "x"), shots=400, rows=1, fetched=True, **protocol):
    """A finished run on FakeGuadalupe, saved without predictions, or one not sent yet."""

    bundle = build_tfim_circuit(TFIMSpec.rectangular(rows, 2), ITEProtocol(beta=0.8, **protocol))
    executor = IBMRuntimeExecutor(
        backend="fake_guadalupe",
        shots=shots,
        optimization_level=1,
        submit=True,
        sampler_options={"simulator": {"seed_simulator": 3}},
    )
    run = create_run(bundle, executor, bases=bases, root=root, run_id="run")
    if fetched:
        fetch_results(run, jobs=submit_run(run, executor, bundle), bundle=bundle)
    return load_run(run.path)


@pytest.mark.parametrize("steps", [1, 2])
def test_mitigation_does_not_need_saved_predictions(tmp_path, capsys, steps) -> None:
    """The calibration is enough. Exact values to compare with exist for one step only."""

    run = _local_run(tmp_path, steps=steps, architecture="fresh_trajectory", input_mode="zero")
    result = analyse_run(run)
    summary = result["summary"]
    mitigation = summary["readout_mitigation"]
    assert "readout_error" in mitigation["source"] and "error" not in mitigation
    raw = summary["direct_unconditioned_energy"]
    assert mitigation["raw_direct_energy"] == pytest.approx(raw, abs=1e-12)
    assert mitigation["direct_energy"] < raw < 0  # symmetric errors only shrink each term
    table = result["tables"]["readout_mitigated_comparison"].set_index("quantity")
    assert table.loc["direct energy", "mitigated"] == mitigation["direct_energy"]
    assert table["expected"].notna().all() if steps == 1 else table["expected"].isna().all()
    assert (mitigation["max_abs_z_score"] is None) == (steps == 2)
    assert "planted_comparison" not in result["tables"]

    capsys.readouterr()
    assert main(["jobs", "analyse", str(run.path), "--format", "text"]) == 0
    text = capsys.readouterr().out
    assert f"{mitigation['direct_energy']:.6f}" in text and ("max |z|" in text) == (steps == 1)


def test_mitigated_classes_need_the_ancilla_counts_only(tmp_path) -> None:
    result = analyse_run(_local_run(tmp_path, bases=("ancilla",)))
    assert set(result["tables"]) == {"ancilla_classes", "readout_mitigated_classes"}
    mitigation = result["summary"]["readout_mitigation"]
    assert "readout_error" in mitigation["source"] and "direct_energy" not in mitigation


@pytest.mark.parametrize(
    ("bases", "options", "reason"),
    [
        (("z", "x"), {"fetched": False}, "Z and X runs.*Stored counts: none"),
        (("z",), {}, "Z and X runs.*Stored counts: .'z'"),  # these alone give no energy
        (("ancilla",), {"rows": 2}, "up to 0 independent cycles, and this lattice has 1"),
    ],
    ids=["not-sent", "z-only", "too-many-cycles"],
)
def test_missing_counts_are_named_only_to_those_who_ask_for_mitigation(
    tmp_path, monkeypatch, capsys, bases, options, reason
) -> None:
    monkeypatch.setattr("gauge_simulation.runs.analysis.MAX_MITIGATED_CYCLES", 0)
    run = _local_run(tmp_path, bases, **options)
    assert "readout_mitigation" not in analyse_run(run)["summary"]
    capsys.readouterr()
    assert main(["jobs", "analyse", str(run.path), "--format", "text"]) == 0
    assert "mitigation" not in capsys.readouterr().out.lower()

    given = ReadoutErrors.symmetric({q: 0.01 for q in range(16)})
    for readout in ("snapshot", "calibration", given, {basis: given for basis in bases}):
        answer = analyse_run(run, readout=readout)["summary"]["readout_mitigation"]
        assert re.search(reason, answer["error"])


def test_a_run_without_a_calibration_says_so_only_when_asked(tmp_path) -> None:
    executor = AerExecutor(shots=50, seed=1)
    bundle = _basis_bundle()
    aer = create_run(bundle, executor, bases=("z", "x"), root=tmp_path / "aer", run_id="run")
    fetch_results(aer, jobs=submit_run(aer, executor, bundle), bundle=bundle)
    assert "readout_mitigation" not in analyse_run(aer)["summary"]
    answer = analyse_run(aer, readout="snapshot")["summary"]["readout_mitigation"]
    assert "no calibration snapshot" in answer["error"]
    # A calibration that could not be read is named in any case.
    aer.manifest = replace(aer.manifest, calibration={"error": "TimeoutError: no answer"})
    for readout in ("auto", "snapshot"):
        answer = analyse_run(aer, readout=readout)["summary"]["readout_mitigation"]
        assert answer["error"].endswith("when the run was created: TimeoutError: no answer")
    # A misspelled choice is an error in every run, also where there is nothing to mitigate.
    with pytest.raises(ValueError, match="readout must be one of .* received 'snapshots'"):
        analyse_run(aer, readout="snapshots")
    with pytest.raises(TypeError, match="readout must be one of .* received float"):
        analyse_run(aer, readout=0.01)


def test_a_new_analysis_removes_the_tables_of_the_last_one(tmp_path) -> None:
    run = _local_run(tmp_path)
    folder = run.path / "analysis"
    raw = {"summary.json", "z_classes.csv", "x_classes.csv", "class_energies.csv"}
    analyse_run(run)
    assert {path.name for path in folder.iterdir()} == raw | {"readout_mitigated_comparison.csv"}
    (folder / "my_fit.csv").write_text("not a table of analyse_run", encoding="utf-8")
    analyse_run(run, readout=None, write=False)
    assert (folder / "readout_mitigated_comparison.csv").exists()
    analyse_run(run, readout=None)
    assert {path.name for path in folder.iterdir()} == raw | {"my_fit.csv"}


def test_one_shot_runs_can_be_reported(tmp_path, capsys) -> None:
    """With one shot no quantity has a standard error, so there is no largest z-score."""

    executor = AerExecutor(shots=1, seed=1)
    bundle = _basis_bundle()
    run = create_run(
        bundle,
        executor,
        bases=("z", "x"),
        root=tmp_path,
        run_id="run",
        predictions=planted_predictions(bundle.spec, 0.75),
    )
    fetch_results(run, jobs=submit_run(run, executor, bundle), bundle=bundle)
    readout = ReadoutErrors.symmetric({q: 0.0 for q in range(bundle.circuit.num_qubits)})
    result = analyse_run(run, readout=readout)
    summary, mitigated = result["summary"], result["summary"]["readout_mitigation"]
    assert summary["planted_max_abs_z_score"] is None
    assert (mitigated["max_abs_z_score"], mitigated["direct_energy_stderr"]) == (None, None)
    for table in ("planted_comparison", "readout_mitigated_comparison"):
        assert result["tables"][table][["stderr", "z_score"]].isna().all(axis=None)
    text = format_jobs_report(summary, "analyse")
    assert "Raw energy" in text and "+/- unknown" in text and "|z|" not in text


# ------------------------------------------- executors of another provider, or without hooks
def _pending_ibm_run(tmp_path):
    """An IBM run on fake_fez whose two jobs are pending as if on a real QPU."""

    executor = IBMRuntimeExecutor(backend="fake_fez", shots=4, optimization_level=1)
    run = create_run(_basis_bundle(), executor, root=tmp_path, run_id="ibm", include_calibration=False)
    run.manifest = replace(run.manifest, local_backend=False)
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
    return record_jobs(run, handles)


def test_fetch_and_refresh_refuse_an_executor_of_another_provider(tmp_path) -> None:
    run = _pending_ibm_run(tmp_path)
    message = (
        "ValueError: Run 'ibm' holds 'ibm' jobs; the executor is for 'aer'. "
        "Pass an executor for 'ibm', or none to build one from the manifest."
    )
    spy = SimpleNamespace(provider="aer", retrieve_job=mock.Mock(), fetch_job_record=mock.Mock())
    assert refresh_status(load_run(run.path), executor=spy) == {"z": "QUEUED", "x": "QUEUED"}
    assert {r.metadata["error"] for r in load_run(run.path).manifest.jobs} == {message}
    assert fetch_results(load_run(run.path), executor=spy) == {}
    spy.retrieve_job.assert_not_called()
    spy.fetch_job_record.assert_not_called()
    records = load_run(run.path).manifest.jobs
    assert [(r.status, r.metadata["error"]) for r in records] == [("QUEUED", message)] * 2

    # AerExecutor has fetch_job_record (it raised "Provider 'ibm' has no job retrieval").
    assert fetch_results(load_run(run.path), executor=AerExecutor(shots=4)) == {}
    assert {r.metadata["error"] for r in load_run(run.path).manifest.jobs} == {message}

    # An object without ``provider`` is decoded by the run's provider; the errors clear.
    queue = {"job-z": _RuntimeJob("DONE", ["00000"] * 4), "job-x": _RuntimeJob("DONE", ["00000"] * 4)}
    fetched = fetch_results(load_run(run.path), executor=SimpleNamespace(retrieve_job=queue.get))
    assert set(fetched) == {"z", "x"}
    records = load_run(run.path).manifest.jobs
    assert all(r.status == "DONE" and "error" not in r.metadata for r in records)


def test_executor_class_for_provider_matches_the_recorded_name_exactly() -> None:
    assert executor_class_for_provider("ibm") is IBMRuntimeExecutor
    assert executor_class_for_provider("ionq") is IonQExecutor
    for name in ("IBM", " ibm", "Aer", "unknown"):
        assert executor_class_for_provider(name) is None
    manifest = SimpleNamespace(provider="IBM", backend="ibm_fez", shots=4, account={})
    with pytest.raises(ValueError, match="provider 'IBM' cannot be retrieved by job id"):
        executor_for_manifest(manifest)


def test_backend_executors_with_submit_plan_submit_saved_plans_as_compiled() -> None:
    class PlanExecutor(BackendExecutor):
        provider = "custom"

        def __init__(self) -> None:
            self.calls: list[tuple[str, str]] = []

        def submit(self, bundle, basis: str = "ancilla"):
            self.calls.append(("submit", basis))

        def submit_plan(self, bundle, plan):
            self.calls.append(("submit_plan", plan.basis))

    executor = PlanExecutor()
    executor.submit_for_run(None, "z", SimpleNamespace(basis="z"))
    executor.submit_for_run(None, "x", None)
    executor.submit_for_run(None, "x", SimpleNamespace(basis="x", instances=()))
    assert executor.calls == [("submit_plan", "z"), ("submit", "x"), ("submit", "x")]


# ------------------------------------------------- job recovery (PR #8 review)
class _SecondSubmissionFails:
    """IBM-like executor: accepts the Z job, then the connection drops on X."""

    provider = "ibm"

    def __init__(self, prefix: str = "job", fail: bool = True) -> None:
        self.prefix, self.fail, self.submitted = prefix, fail, []

    def submit_for_run(self, bundle, basis, plan=None, *, on_job=None) -> ExecutionJob:
        self.submitted.append(basis)
        if self.fail and basis == "x":
            raise ConnectionError("connection dropped while submitting x")
        return ExecutionJob(
            provider="ibm",
            backend="fake_fez",
            raw_job=SimpleNamespace(job_id=lambda: f"{self.prefix}-{basis}", status=lambda: "QUEUED"),
            loader=lambda raw: raw,
            metadata={"basis": basis, "shots": 4},
        )


def test_a_failed_second_submission_keeps_the_first_job_retrievable_by_id(tmp_path) -> None:
    bundle = _basis_bundle()
    executor = IBMRuntimeExecutor(backend="fake_fez", shots=4, optimization_level=1)
    run = create_run(bundle, executor, root=tmp_path, run_id="ibm", include_calibration=False)
    run.manifest = replace(run.manifest, local_backend=False)  # as if sent to a real QPU
    run.save()
    with pytest.raises(ConnectionError, match="while submitting x"):
        submit_run(run, _SecondSubmissionFails(), bundle)

    reloaded = load_run(run.path)
    assert [(r.basis, r.job_ids, r.status) for r in reloaded.manifest.jobs] == [
        ("z", ("job-z",), "QUEUED"),
        ("x", (), SUBMITTING),
    ]
    queue = {"job-z": _RuntimeJob("DONE", ["01101", "00000", "01101", "10010"])}
    fetched = fetch_results(reloaded, executor=SimpleNamespace(retrieve_job=queue.get))
    assert set(fetched) == {"z"} and fetched["z"].job_id == "job-z"

    retry = _SecondSubmissionFails(fail=False)
    with pytest.raises(ValueError, match="uncertain submission status.*SUBMITTING"):
        submit_run(load_run(run.path), retry, bundle)
    assert retry.submitted == []
    assert set(submit_run(load_run(run.path), retry, bundle, resubmit=["x"])) == {"x"}
    assert retry.submitted == ["x"]  # the accepted Z job is not paid for twice
    assert [(r.basis, r.job_ids, r.status) for r in load_run(run.path).manifest.jobs] == [
        ("z", ("job-z",), "DONE"),
        ("x", ("job-x",), "QUEUED"),
    ]

    failed = load_run(run.path)  # a job that failed at the provider is submitted again
    failed.manifest = replace(
        failed.manifest,
        jobs=tuple(replace(r, status="ERROR") if r.basis == "x" else r for r in failed.manifest.jobs),
    )
    failed.save()
    again = _SecondSubmissionFails(prefix="job2", fail=False)
    submit_run(load_run(run.path), again, bundle)
    x_record = load_run(run.path).manifest.job("x")
    assert again.submitted == ["x"] and x_record.job_ids == ("job2-x",)
    assert x_record.metadata["replaced_job_ids"] == ["job-x"]


class _FailingIonQBackend(_KeepingIonQBackend):
    """Keeps jobs by id like the remote backend, but the n-th submission times out."""

    def __init__(self, fail_on_call: int) -> None:
        super().__init__()
        self.fail_on_call, self.calls = fail_on_call, 0

    def run(self, run_input, **options):
        self.calls += 1
        if self.calls == self.fail_on_call:
            raise TimeoutError("IonQ API timed out")
        return super().run(run_input, **options)


def test_ionq_jobs_of_a_basis_are_saved_one_by_one(tmp_path) -> None:
    backend = _FailingIonQBackend(fail_on_call=2)
    provider = SimpleNamespace(get_backend=lambda name: backend)
    bundle = build_tfim_circuit(TFIMSpec.rectangular(1, 2), ITEProtocol(beta=0.75))
    executor = IonQExecutor(
        "simulator",
        shots=50,
        input_instances=4,
        noise_model="ideal",
        submit=True,
        seed=11,
        provider=provider,
    )
    assert executor.one_job_per_instance(dynamic=False)  # four provider jobs per basis
    with mock.patch("qiskit_ionq.IonQProvider", side_effect=AssertionError("no provider")):
        run = create_run(bundle, executor, root=tmp_path, run_id="ionq")
    with pytest.raises(TimeoutError, match="timed out"):
        submit_run(run, executor, bundle)

    record = load_run(run.path).manifest.job("z")
    assert record.status == "INCOMPLETE" and record.job_ids == ("ionq-1", "", "", "")
    assert record.metadata["job_statuses"] == ["DONE", "SUBMITTING", "NOT_SUBMITTED", "NOT_SUBMITTED"]
    assert record.metadata["job_groups"] == [[0], [1], [2], [3]]
    original_bits = list(record.metadata["instance_basis_bits"])
    assert len(original_bits) == 4
    later = IonQExecutor("simulator", noise_model="ideal", provider=provider)
    assert later.retrieve_job(record.job_ids[0]) is backend.stored["ionq-1"]

    # A part-submitted basis is neither decoded nor submitted again by accident.
    assert fetch_results(load_run(run.path), executor=later) == {}
    assert refresh_status(load_run(run.path), executor=later) == {"z": "INCOMPLETE"}
    calls = backend.calls
    with pytest.raises(ValueError, match=r"uncertain status.*\[1\].*ionq-1"):
        submit_run(load_run(run.path), executor, bundle)
    assert backend.calls == calls

    jobs = submit_run(load_run(run.path), executor, bundle, resubmit=["z"])
    # 3 resumed jobs for z (keeping ionq-1) + 4 jobs for x, with original per-group seeds.
    assert backend.calls == calls + 3 + 4
    resumed_z_seeds = [entry["sampler_seed"] for entry in backend.options_log[1:4]]
    assert resumed_z_seeds == [executor.job_seed(index, "z") for index in (1, 2, 3)]
    z_record = load_run(run.path).manifest.job("z")
    assert z_record.job_ids == jobs["z"].job_ids and len(z_record.job_ids) == 4
    assert z_record.job_ids[0] == "ionq-1"
    assert z_record.metadata["instance_basis_bits"] == original_bits
    assert z_record.status == "DONE" and "replaced_job_ids" not in z_record.metadata
    fetched = fetch_results(load_run(run.path), executor=later)
    assert fetched["z"].counts == jobs["z"].result().counts


def test_counts_of_a_replaced_job_are_not_reused(tmp_path) -> None:
    run = _pending_ibm_run(tmp_path)
    first = {"job-z": _RuntimeJob("DONE", ["00000"] * 4), "job-x": _RuntimeJob("DONE", ["00000"] * 4)}
    fetch_results(load_run(run.path), executor=SimpleNamespace(retrieve_job=first.get))
    assert load_run(run.path).load_counts("z") == {"00000": 4}

    replacement = ExecutionJob(
        provider="ibm",
        backend="fake_fez",
        raw_job=SimpleNamespace(job_id=lambda: "job-z2", status=lambda: "DONE"),
        loader=lambda raw: raw,
        metadata={"basis": "z", "shots": 4},
    )
    record_jobs(load_run(run.path), {"z": replacement})  # already DONE when recorded
    stale = load_run(run.path)
    assert stale.manifest.job("z").status == "DONE"
    assert stale.manifest.job("z").metadata["replaced_job_ids"] == ["job-z"]
    assert stale.load_counts("z") is None and not stale.has_counts("z")
    assert not stale.status_table().set_index("basis").loc["z", "counts_stored"]
    assert analyse_run(stale, write=False)["summary"]["bases_available"] == ["x"]

    second = {"job-z2": _RuntimeJob("DONE", ["10010"] * 4)}
    fetched = fetch_results(load_run(run.path), executor=SimpleNamespace(retrieve_job=second.get))
    assert set(fetched) == {"z"} and fetched["z"].job_id == "job-z2"
    current = load_run(run.path)
    assert current.load_counts("z") == {"10010": 4}
    summary = analyse_run(current, write=False)["summary"]
    expected = conditioned_energy_from_counts(_basis_bundle(), {"10010": 4}, {"00000": 4})
    old = conditioned_energy_from_counts(_basis_bundle(), {"00000": 4}, {"00000": 4})
    assert summary["direct_unconditioned_energy"] == expected["direct_unconditioned_energy"]
    assert expected["direct_unconditioned_energy"] != old["direct_unconditioned_energy"]


def test_empty_job_ids_incomplete_counts_and_local_cli_fetch(tmp_path, capsys, monkeypatch) -> None:
    from gauge_simulation import cli
    from gauge_simulation.runs import _json

    run = _pending_ibm_run(tmp_path)
    first = {"job-z": _RuntimeJob("DONE", ["00000"] * 4), "job-x": _RuntimeJob("DONE", ["00000"] * 4)}
    fetch_results(load_run(run.path), executor=SimpleNamespace(retrieve_job=first.get))

    # Counts without a job_id are not reused for a recorded job with an id.
    z_path = run.counts_path("z")
    payload = json.loads(z_path.read_text(encoding="utf-8"))
    z_path.write_text(json.dumps({**payload, "job_id": None}), encoding="utf-8")
    assert load_run(run.path).load_counts("z") is None

    # Restore job_id; an INCOMPLETE or empty-id record also ignores old counts,
    # and empty ids are not appended to replaced_job_ids.
    z_path.write_text(json.dumps(payload), encoding="utf-8")
    blank = ExecutionJob(
        provider="ionq",
        backend="simulator",
        raw_job=SimpleNamespace(job_id=lambda: None, status=lambda: "DONE"),
        job_ids=("",),
        loader=lambda raw: raw,
        metadata={"basis": "z", "shots": 4},
    )
    record_jobs(load_run(run.path), {"z": blank}, status=INCOMPLETE)
    reloaded = load_run(run.path)
    assert reloaded.load_counts("z") is None
    assert reloaded.manifest.job("z").metadata["replaced_job_ids"] == ["job-z"]
    z_path.write_text(json.dumps({**payload, "job_id": None}), encoding="utf-8")
    assert reloaded.load_counts("z") is None

    # Local run whose DONE job was replaced while old counts remain on disk: CLI flags pending.
    local_run = load_run(run.path)
    local_run.manifest = replace(local_run.manifest, local_backend=True)
    local_run.save()
    z_path.write_text(json.dumps(payload), encoding="utf-8")
    replacement = ExecutionJob(
        provider="ibm",
        backend="fake_fez",
        raw_job=SimpleNamespace(job_id=lambda: "job-z2", status=lambda: "DONE"),
        loader=lambda raw: raw,
        metadata={"basis": "z", "shots": 4},
    )
    record_jobs(load_run(run.path), {"z": replacement})
    assert load_run(run.path).manifest.job("z").metadata["replaced_job_ids"] == ["job-z"]
    assert cli.main(["jobs", "fetch", str(run.path)]) == 1
    assert "local backend" in capsys.readouterr().err

    # Atomic JSON write keeps the old file and removes its temp file if replace fails.
    target = tmp_path / "manifest.json"
    _json._write_json(target, {"keep": True})
    monkeypatch.setattr(_json.os, "replace", mock.Mock(side_effect=OSError("disk full")))
    with pytest.raises(OSError, match="disk full"):
        _json._write_json(target, {"keep": False})
    assert json.loads(target.read_text(encoding="utf-8")) == {"keep": True}
    assert list(tmp_path.glob(".manifest.json.*.tmp")) == []


def test_timeout_after_provider_accepts_blocks_duplicate_retry(tmp_path) -> None:
    bundle = _basis_bundle()
    compiler = IBMRuntimeExecutor(backend="fake_fez", shots=4, optimization_level=0)
    run = create_run(
        bundle, compiler, bases=("z",), root=tmp_path, run_id="timeout", include_calibration=False
    )
    run.manifest = replace(run.manifest, local_backend=False)
    run.save()

    accepted: list[str] = []
    seen_on_disk: list[str | None] = []

    class _AcceptThenTimeout:
        provider = "ibm"

        def __init__(self, should_timeout: bool) -> None:
            self.should_timeout = should_timeout

        def submit_for_run(self, bundle, basis, plan=None, *, on_job=None) -> ExecutionJob:
            on_disk = load_run(run.path).manifest.job(basis)
            seen_on_disk.append(None if on_disk is None else on_disk.status)
            accepted.append(f"srv-{basis}-{len(accepted) + 1}")
            if self.should_timeout:
                raise TimeoutError("response containing job id timed out")
            return ExecutionJob(
                provider="ibm",
                backend="fake_fez",
                job_id=accepted[-1],
                raw_job=SimpleNamespace(job_id=lambda: accepted[-1], status=lambda: "QUEUED"),
                loader=lambda raw: raw,
            )

    with pytest.raises(TimeoutError, match="timed out"):
        submit_run(run, _AcceptThenTimeout(True), bundle)

    assert seen_on_disk == [SUBMITTING]
    assert accepted == ["srv-z-1"]
    record = load_run(run.path).manifest.job("z")
    assert record.status == SUBMITTING and record.job_ids == ()
    assert fetch_results(load_run(run.path), executor=SimpleNamespace(retrieve_job=mock.Mock())) == {}
    assert refresh_status(load_run(run.path), executor=SimpleNamespace(retrieve_job=mock.Mock())) == {
        "z": SUBMITTING
    }
    with pytest.raises(ValueError, match="uncertain submission status.*SUBMITTING"):
        submit_run(load_run(run.path), _AcceptThenTimeout(False), bundle)
    assert accepted == ["srv-z-1"]

    jobs = submit_run(load_run(run.path), _AcceptThenTimeout(False), bundle, resubmit=["z"])
    assert set(jobs) == {"z"} and load_run(run.path).manifest.job("z").job_ids == ("srv-z-2",)


def test_concurrent_and_stale_runs_submit_each_basis_only_once(tmp_path) -> None:
    bundle = _basis_bundle()
    compiler = IBMRuntimeExecutor(backend="fake_fez", shots=4, optimization_level=0)

    def _remote_run(name: str):
        run = create_run(
            bundle, compiler, bases=("z",), root=tmp_path, run_id=name, include_calibration=False
        )
        run.manifest = replace(run.manifest, local_backend=False)
        run.save()
        return run

    # A local submission lock (PermissionError) does not leave a stray SUBMITTING record.
    locked_run = _remote_run("locked")
    with pytest.raises(PermissionError, match="locked"):
        submit_run(locked_run, compiler, bundle)
    assert load_run(locked_run.path).manifest.jobs == ()

    # Two independently loaded Run objects calling submit_run sequentially.
    seq_run = _remote_run("seq")
    first_view = load_run(seq_run.path)
    second_view = load_run(seq_run.path)
    seq_exec = _SecondSubmissionFails(prefix="first", fail=False)
    assert set(submit_run(first_view, seq_exec, bundle)) == {"z"}
    assert submit_run(second_view, _SecondSubmissionFails(prefix="second", fail=False), bundle) == {}
    assert seq_exec.submitted == ["z"]
    assert load_run(seq_run.path).manifest.job("z").job_ids == ("first-z",)

    # Two independently loaded Run objects racing concurrently.
    conc_run = _remote_run("conc")
    run_a, run_b = load_run(conc_run.path), load_run(conc_run.path)
    entered = threading.Event()
    release = threading.Event()
    calls: list[str] = []

    class _SlowOnce:
        provider = "ibm"

        def submit_for_run(self, bundle, basis, plan=None, *, on_job=None) -> ExecutionJob:
            calls.append(basis)
            entered.set()
            assert release.wait(timeout=5.0)
            identifier = f"job-{basis}-{len(calls)}"
            return ExecutionJob(
                provider="ibm",
                backend="fake_fez",
                raw_job=SimpleNamespace(job_id=lambda: identifier, status=lambda: "QUEUED"),
                loader=lambda raw: raw,
            )

    with ThreadPoolExecutor(max_workers=2) as pool:
        fut_a = pool.submit(submit_run, run_a, _SlowOnce(), bundle)
        assert entered.wait(timeout=5.0)
        fut_b = pool.submit(submit_run, run_b, _SlowOnce(), bundle)
        time.sleep(0.05)
        assert not fut_b.done()
        release.set()
        res_a, res_b = fut_a.result(timeout=5.0), fut_b.result(timeout=5.0)

    assert calls == ["z"]
    assert set(res_a) == {"z"} and res_b == {}
    assert load_run(conc_run.path).manifest.job("z").job_ids == ("job-z-1",)


def test_stale_in_memory_handle_leaves_replacement_status_and_counts_untouched(tmp_path) -> None:
    run = _pending_ibm_run(tmp_path)
    first = {"job-z": _RuntimeJob("DONE", ["00000"] * 4)}
    assert set(fetch_results(load_run(run.path), executor=SimpleNamespace(retrieve_job=first.get))) == {
        "z"
    }

    replacement = ExecutionJob(
        provider="ibm",
        backend="fake_fez",
        raw_job=SimpleNamespace(job_id=lambda: "job-z2", status=lambda: "RUNNING"),
        loader=lambda raw: raw,
        metadata={"basis": "z", "shots": 4},
    )
    record_jobs(load_run(run.path), {"z": replacement})
    counts_before = (run.path / "counts" / "z.json").read_text(encoding="utf-8")

    stale_handle = SimpleNamespace(
        job_ids=("job-z",),
        job_id="job-z",
        status=mock.Mock(return_value="ERROR"),
        result=mock.Mock(side_effect=AssertionError("stale handle result must not be read")),
    )
    # Only touch z: omit x by supplying a running handle for x or check z specifically.
    x_queue = {"job-x": _RuntimeJob("QUEUED")}
    assert (
        fetch_results(
            load_run(run.path),
            jobs={"z": stale_handle},
            executor=SimpleNamespace(retrieve_job=x_queue.get),
        )
        == {}
    )
    stale_handle.status.assert_not_called()
    stale_handle.result.assert_not_called()
    z_record = load_run(run.path).manifest.job("z")
    assert z_record.job_ids == ("job-z2",) and z_record.status == "RUNNING"
    assert (run.path / "counts" / "z.json").read_text(encoding="utf-8") == counts_before

    # Concurrent replacement while retrieving job-z2 by id also leaves job-z3 untouched.
    def _replace_during_retrieve(job_id: str):
        if job_id == "job-z2":
            newer = ExecutionJob(
                provider="ibm",
                backend="fake_fez",
                raw_job=SimpleNamespace(job_id=lambda: "job-z3", status=lambda: "RUNNING"),
                loader=lambda raw: raw,
                metadata={"basis": "z", "shots": 4},
            )
            record_jobs(load_run(run.path), {"z": newer})
            return _RuntimeJob("DONE", ["11111"] * 4)
        return _RuntimeJob("QUEUED")

    assert (
        fetch_results(
            load_run(run.path),
            executor=SimpleNamespace(retrieve_job=_replace_during_retrieve),
        )
        == {}
    )
    z_after = load_run(run.path).manifest.job("z")
    assert z_after.job_ids == ("job-z3",) and z_after.status == "RUNNING"
    assert (run.path / "counts" / "z.json").read_text(encoding="utf-8") == counts_before


# ---------------------- two sessions: an answer that arrives after the other one saved (#22)
ROWS = ["01101", "01101", "00000", "10010"]


def _running_ionq_run(tmp_path):
    """An IonQ run whose basis has two jobs, recorded as running (the backend has their results)."""

    backend = _KeepingIonQBackend()
    bundle = build_tfim_circuit(TFIMSpec.rectangular(1, 2), ITEProtocol(beta=0.75))
    executor = IonQExecutor(
        "simulator",
        shots=20,
        input_instances=2,
        noise_model="ideal",
        submit=True,
        seed=11,
        provider=SimpleNamespace(get_backend=lambda name: backend),
    )
    run = create_run(bundle, executor, bases=("z",), root=tmp_path, run_id="ionq")
    with mock.patch.object(_StoredJob, "status", lambda self: JobStatus.RUNNING):
        submit_run(run, executor, bundle)
    record = run.manifest.job("z")
    assert record.status == "RUNNING" and record.job_ids == ("ionq-1", "ionq-2")
    return run, executor, bundle, backend


def _provider(jobs, meanwhile=None):
    """Stub provider of the ``jobs`` by id; ``None`` stands for a lost connection.

    ``meanwhile`` runs once, before the first answer gets back: the caller is paused with its
    old copy of the record while another session works on the same run directory.
    """

    pending = [meanwhile] if meanwhile is not None else []

    def retrieve_job(job_id):
        if pending:
            pending.pop()()
        if jobs[job_id] is None:
            raise ConnectionError("provider unreachable")
        return jobs[job_id]

    return SimpleNamespace(retrieve_job=retrieve_job)


def _saved_files(run) -> dict[str, bytes]:
    paths = [run.manifest_path, *sorted((run.path / "counts").glob("*.json"))]
    return {path.name: path.read_bytes() for path in paths}


@pytest.mark.parametrize("provider", ["ibm", "ionq"])
@pytest.mark.parametrize("answer", ["RUNNING", "unreachable", "DONE"])
@pytest.mark.parametrize("ask", [refresh_status, fetch_results])
def test_a_delayed_answer_never_reverts_a_completed_job(tmp_path, ask, answer, provider) -> None:
    if provider == "ibm":
        run = _pending_ibm_run(tmp_path)
        finished = {f"job-{basis}": _RuntimeJob("DONE", ROWS, usage=2.5) for basis in "zx"}
        jobs = {"RUNNING": _RuntimeJob("RUNNING"), "DONE": _RuntimeJob("DONE", ROWS)}  # no usage yet
        late = dict.fromkeys(finished, jobs.get(answer))
    else:
        run, _, _, backend = _running_ionq_run(tmp_path)
        finished = backend.stored
        late = dict(finished) if answer == "DONE" else dict.fromkeys(finished)
        if answer == "RUNNING":  # one of the two jobs is done
            running = SimpleNamespace(status=lambda: JobStatus.RUNNING)
            late = {"ionq-1": finished["ionq-1"], "ionq-2": running}
    bases = run.manifest.bases
    saved_by_b: dict[str, bytes] = {}

    def session_b() -> None:
        assert set(fetch_results(load_run(run.path), executor=_provider(finished))) == set(bases)
        saved_by_b.update(_saved_files(run))

    view_a = load_run(run.path)
    result = ask(view_a, executor=_provider(late, meanwhile=session_b))

    assert saved_by_b and _saved_files(run) == saved_by_b  # status, metadata, counts: every byte
    after = load_run(run.path)
    assert view_a.manifest == after.manifest  # session A goes on with what B saved
    for record in after.manifest.jobs:
        assert record.status == "DONE" and "error" not in record.metadata
        assert after.has_counts(record.basis)
    if ask is refresh_status:
        assert result == dict.fromkeys(bases, "DONE")
    else:  # A still gets the results it has fetched itself
        assert {basis: execution.counts for basis, execution in result.items()} == (
            {basis: after.load_counts(basis) for basis in bases} if answer == "DONE" else {}
        )


@pytest.mark.parametrize("status", ["RUNNING", "DONE"])
def test_a_delayed_fetch_adds_only_the_counts_that_are_missing(tmp_path, status) -> None:
    run = _pending_ibm_run(tmp_path)

    def session_b() -> None:  # only refreshes the status, so it saves no counts
        seen = _provider(dict.fromkeys(("job-z", "job-x"), _RuntimeJob(status)))
        assert refresh_status(load_run(run.path), executor=seen) == {"z": status, "x": status}

    late = {"job-z": _RuntimeJob("QUEUED"), "job-x": _RuntimeJob("DONE", ROWS, usage=2.5)}
    fetched = fetch_results(load_run(run.path), executor=_provider(late, meanwhile=session_b))
    after = load_run(run.path)
    assert set(fetched) == {"x"}
    assert after.manifest.job("z").status == status and not after.has_counts("z")
    assert after.manifest.job("x").status == "DONE"
    assert after.manifest.job("x").usage_seconds == 2.5
    assert after.load_counts("x") == fetched["x"].counts


def test_a_delayed_refresh_keeps_a_timed_out_submission_uncertain(tmp_path) -> None:
    run, executor, bundle, backend = _running_ionq_run(tmp_path)
    record = run.manifest.job("z")  # as if the submission had stopped after the first job
    slots = {**record.metadata, "job_statuses": ["RUNNING", "NOT_SUBMITTED"]}
    interrupted = replace(record, status=INCOMPLETE, job_ids=("ionq-1", ""), metadata=slots)
    run.manifest = replace(run.manifest, jobs=(interrupted,))
    run.save()

    def session_b() -> None:  # sends the second job, but gets no answer
        with mock.patch.object(backend, "run", side_effect=TimeoutError("no answer")):
            with pytest.raises(TimeoutError):
                submit_run(load_run(run.path), executor, bundle)

    late = _provider(backend.stored, meanwhile=session_b)
    assert refresh_status(load_run(run.path), executor=late) == {"z": INCOMPLETE}
    slots = load_run(run.path).manifest.job("z").metadata["job_statuses"]
    assert slots == ["RUNNING", SUBMITTING]
    # Back at NOT_SUBMITTED, the job would be sent, and paid for, a second time.
    with pytest.raises(ValueError, match="uncertain status"):
        submit_run(load_run(run.path), executor, bundle)


def test_ionq_partial_resume_mixed_statuses_and_unseeded_instances(tmp_path) -> None:
    backend = _KeepingIonQBackend()
    provider = SimpleNamespace(get_backend=lambda name: backend)
    bundle = build_tfim_circuit(TFIMSpec.rectangular(1, 2), ITEProtocol(beta=0.75))
    executor = IonQExecutor(
        "simulator",
        shots=30,
        input_instances=3,
        noise_model="ideal",
        submit=True,
        seed=11,
        provider=provider,
    )
    with mock.patch("qiskit_ionq.IonQProvider", side_effect=AssertionError("no provider")):
        run = create_run(bundle, executor, bases=("z",), root=tmp_path, run_id="mixed")
    submit_run(run, executor, bundle)
    assert load_run(run.path).manifest.job("z").job_ids == ("ionq-1", "ionq-2", "ionq-3")

    # Simulate DONE / ERROR / RUNNING; refresh_status writes per-slot job_statuses.
    live_states = {"ionq-1": JobStatus.DONE, "ionq-2": JobStatus.ERROR, "ionq-3": JobStatus.RUNNING}
    for job_id, state in live_states.items():
        backend.stored[job_id].status = lambda s=state: s
    current = load_run(run.path)
    current.manifest = replace(
        current.manifest,
        jobs=(replace(current.manifest.job("z"), status="RUNNING"),),
    )
    current.save()

    later = IonQExecutor("simulator", noise_model="ideal", provider=provider)
    assert refresh_status(load_run(run.path), executor=later) == {"z": "ERROR"}
    refreshed = load_run(run.path).manifest.job("z")
    assert refreshed.metadata["job_statuses"] == ["DONE", "ERROR", "RUNNING"]

    # Automatic submit_run retries ONLY group 1 (ERROR), preserving ionq-1, ionq-3 and seed 1.
    before = len(backend.options_log)
    submit_run(load_run(run.path), executor, bundle)
    assert len(backend.options_log) == before + 1
    assert backend.options_log[-1]["sampler_seed"] == executor.job_seed(1, "z")
    resumed = load_run(run.path).manifest.job("z")
    assert resumed.job_ids == ("ionq-1", "ionq-4", "ionq-3")
    assert resumed.metadata["job_statuses"] == ["DONE", "DONE", "RUNNING"]
    assert resumed.metadata["replaced_job_ids"] == ["ionq-2"]
    assert resumed.status == "RUNNING"

    # Now ionq-4 is ERROR and ionq-3 cannot be reached: it keeps its last known status.
    backend.stored["ionq-4"].status = lambda: JobStatus.ERROR
    orig_retrieve = backend.retrieve_job

    def _flaky_retrieve(job_id: str):
        if job_id == "ionq-3":
            raise RuntimeError("network blip")
        return orig_retrieve(job_id)

    assert (
        fetch_results(
            load_run(run.path), executor=SimpleNamespace(retrieve_job=_flaky_retrieve), bundle=bundle
        )
        == {}
    )
    seen = load_run(run.path)
    record = seen.manifest.job("z")
    assert record.metadata["job_statuses"] == ["DONE", "ERROR", "RUNNING"]
    assert "ionq-3" in record.metadata["error"]

    # Earlier versions saved UNKNOWN for such a job. The provider accepted it, since its id
    # is saved, so resubmit=["z"] repeats only the failed group 1.
    slots = {**record.metadata, "job_statuses": ["DONE", "ERROR", "UNKNOWN"]}
    seen.manifest = replace(seen.manifest, jobs=(replace(record, metadata=slots),))
    seen.save()
    before_uncertain = len(backend.options_log)
    submit_run(load_run(run.path), executor, bundle, resubmit=["z"])
    assert len(backend.options_log) == before_uncertain + 1
    assert backend.options_log[-1]["sampler_seed"] == executor.job_seed(1, "z")

    # A group that was sent without an answer blocks the automatic retry.
    unanswered = load_run(run.path)
    record = unanswered.manifest.job("z")
    assert record.job_ids == ("ionq-1", "ionq-5", "ionq-3")
    slots = {**record.metadata, "job_statuses": ["DONE", "DONE", "SUBMITTING"]}
    slots["replaced_job_ids"] = [*slots["replaced_job_ids"], "ionq-3"]
    lost = replace(
        record, job_ids=("ionq-1", "ionq-5", ""), status="INCOMPLETE", metadata=slots
    )
    unanswered.manifest = replace(unanswered.manifest, jobs=(lost,))
    unanswered.save()
    with pytest.raises(ValueError, match=r"uncertain status.*\[2\].*ionq-1"):
        submit_run(load_run(run.path), executor, bundle)
    assert len(backend.options_log) == before_uncertain + 1

    # resubmit=["z"] repeats only group 2, still keeping ionq-1 and ionq-5.
    submit_run(load_run(run.path), executor, bundle, resubmit=["z"])
    assert len(backend.options_log) == before_uncertain + 2
    assert backend.options_log[-1]["sampler_seed"] == executor.job_seed(2, "z")
    final = load_run(run.path).manifest.job("z")
    assert final.job_ids == ("ionq-1", "ionq-5", "ionq-6") and final.status == "DONE"
    assert final.metadata["replaced_job_ids"] == ["ionq-2", "ionq-4", "ionq-3"]
    fetched = fetch_results(load_run(run.path), executor=later, bundle=bundle)
    assert sum(fetched["z"].counts.values()) == 30

    # Unseeded (seed=None) dynamic IonQ run preserves exact sampled instance_basis_bits on resume.
    dyn_bundle = build_tfim_circuit(
        TFIMSpec.rectangular(1, 2),
        ITEProtocol(beta=0.5, steps=2, architecture="measure_reset_trajectory"),
    )
    dyn_backend = _FailingIonQBackend(fail_on_call=2)
    dyn_provider = SimpleNamespace(get_backend=lambda name: dyn_backend)
    unseeded_exec = IonQExecutor(
        "simulator",
        shots=15,
        input_instances=3,
        noise_model="aria-1",
        submit=True,
        seed=None,
        provider=dyn_provider,
    )
    with mock.patch("qiskit_ionq.IonQProvider", side_effect=AssertionError("no provider")):
        dyn_run = create_run(
            dyn_bundle, unseeded_exec, bases=("z",), root=tmp_path, run_id="unseeded-dyn"
        )
    with pytest.raises(TimeoutError, match="timed out"):
        submit_run(dyn_run, unseeded_exec, dyn_bundle)
    partial = load_run(dyn_run.path).manifest.job("z")
    saved_bits = list(partial.metadata["instance_basis_bits"])
    saved_groups = list(partial.metadata["job_groups"])
    assert partial.job_ids == ("ionq-1", "", "") and len(saved_bits) == 3

    submit_run(load_run(dyn_run.path), unseeded_exec, dyn_bundle, resubmit=["z"])
    completed = load_run(dyn_run.path).manifest.job("z")
    assert completed.job_ids[0] == "ionq-1" and len(completed.job_ids) == 3
    assert completed.metadata["instance_basis_bits"] == saved_bits
    assert completed.metadata["job_groups"] == saved_groups
    assert dyn_backend.calls == 2 + 2
    assert "replaced_job_ids" not in completed.metadata


# ------------------------------------------- safe recovery (PR #18 review follow-ups)
class _Interrupted(BaseException):
    """Stands in for Ctrl-C or a killed kernel in the middle of a provider call."""


class _InterruptedStatusJob(_StoredJob):
    def status(self):
        raise _Interrupted("status lookup interrupted")


class _InterruptingIonQBackend(_KeepingIonQBackend):
    """Accepts every job, but the n-th job's status lookup is interrupted."""

    def __init__(self, interrupt_on_call: int) -> None:
        super().__init__()
        self.interrupt_on_call, self.calls = interrupt_on_call, 0

    def run(self, run_input, **options):
        self.calls += 1
        job = super().run(run_input, **options)
        if self.calls == self.interrupt_on_call:
            return _InterruptedStatusJob(job.job_id(), job.result())
        return job


def _ionq_executor(provider, **overrides) -> IonQExecutor:
    settings = dict(
        shots=50, input_instances=2, noise_model="ideal", submit=True, seed=11, provider=provider
    )
    settings.update(overrides)
    return IonQExecutor("simulator", **settings)


def _ionq_run(tmp_path, executor, run_id: str = "ionq"):
    bundle = build_tfim_circuit(TFIMSpec.rectangular(1, 2), ITEProtocol(beta=0.75))
    with mock.patch("qiskit_ionq.IonQProvider", side_effect=AssertionError("no provider")):
        run = create_run(bundle, executor, bases=("z",), root=tmp_path, run_id=run_id)
    return run, bundle


@pytest.mark.parametrize(
    "groups, interrupted", [(3, 2), (2, 2)], ids=["middle-group", "final-group"]
)
def test_ionq_job_id_is_saved_before_its_status_is_queried(tmp_path, groups, interrupted) -> None:
    backend = _InterruptingIonQBackend(interrupt_on_call=interrupted)
    provider = SimpleNamespace(get_backend=lambda name: backend)
    executor = _ionq_executor(provider, input_instances=groups)
    run, bundle = _ionq_run(tmp_path, executor)
    with pytest.raises(_Interrupted):
        submit_run(run, executor, bundle)

    record = load_run(run.path).manifest.job("z")
    assert record.job_ids[interrupted - 1] == f"ionq-{interrupted}"
    assert record.metadata["job_statuses"][interrupted - 1] == "SUBMITTED"

    # A later session keeps the accepted job and sends only the groups never sent.
    later = _ionq_executor(provider, input_instances=groups)
    submit_run(load_run(run.path), later, bundle)
    assert backend.calls == groups
    assert refresh_status(load_run(run.path), executor=later) == {"z": "DONE"}
    fetched = fetch_results(load_run(run.path), executor=later)
    assert sum(fetched["z"].counts.values()) == 50  # shots split across the groups


def test_single_job_id_is_saved_before_its_status_is_queried(tmp_path) -> None:
    bundle = _basis_bundle()
    compiler = IBMRuntimeExecutor(backend="fake_fez", shots=4, optimization_level=0)
    run = create_run(
        bundle, compiler, bases=("z",), root=tmp_path, run_id="ibm", include_calibration=False
    )
    run.manifest = replace(run.manifest, local_backend=False)  # as if on a real QPU
    run.save()

    class _AcceptsThenInterrupts:
        provider = "ibm"

        def submit_for_run(self, bundle, basis, plan=None, *, on_job=None) -> ExecutionJob:
            def status():
                raise _Interrupted("status lookup interrupted")

            return ExecutionJob(
                provider="ibm",
                backend="fake_fez",
                raw_job=SimpleNamespace(job_id=lambda: "job-z", status=status),
                loader=lambda raw: raw,
                metadata={"basis": basis, "shots": 4},
            )

    with pytest.raises(_Interrupted):
        submit_run(load_run(run.path), _AcceptsThenInterrupts(), bundle)
    record = load_run(run.path).manifest.job("z")
    assert record.job_ids == ("job-z",) and record.status == "SUBMITTED"
    # The accepted job is kept: nothing is sent again.
    assert submit_run(load_run(run.path), _AcceptsThenInterrupts(), bundle) == {}


def test_repeating_a_recovery_request_sends_no_second_job(tmp_path) -> None:
    backend = _FailingIonQBackend(fail_on_call=2)
    executor = _ionq_executor(SimpleNamespace(get_backend=lambda name: backend))
    run, bundle = _ionq_run(tmp_path, executor)
    with pytest.raises(TimeoutError):
        submit_run(run, executor, bundle)
    assert load_run(run.path).manifest.job("z").metadata["job_statuses"] == ["DONE", "SUBMITTING"]

    calls = backend.calls
    first = submit_run(load_run(run.path), executor, bundle, resubmit=["z"])
    # The same request again, e.g. from a second notebook: the retried job is live.
    assert submit_run(load_run(run.path), executor, bundle, resubmit=["z"]) == {}
    assert backend.calls == calls + 1
    record = load_run(run.path).manifest.job("z")
    assert record.job_ids == first["z"].job_ids and "replaced_job_ids" not in record.metadata

    # rerun replaces the whole basis on purpose; the old ids stay as replaced.
    submit_run(load_run(run.path), executor, bundle, rerun=["z"])
    assert backend.calls == calls + 1 + 2
    assert load_run(run.path).manifest.job("z").metadata["replaced_job_ids"] == list(record.job_ids)

    # A single-job basis: one retry, then the repeated request is a no-op.
    single = _FailingIonQBackend(fail_on_call=1)
    one_group = _ionq_executor(SimpleNamespace(get_backend=lambda name: single), input_instances=1)
    single_run, bundle = _ionq_run(tmp_path, one_group, run_id="single")
    with pytest.raises(TimeoutError):
        submit_run(single_run, one_group, bundle)
    assert load_run(single_run.path).manifest.job("z").status == SUBMITTING
    for _ in range(2):
        submit_run(load_run(single_run.path), one_group, bundle, resubmit=["z"])
    assert single.calls == 2  # the failed call and one retry


def test_ionq_resume_reuses_the_saved_seed_and_noise_model(tmp_path) -> None:
    backend = _FailingIonQBackend(fail_on_call=2)
    provider = SimpleNamespace(get_backend=lambda name: backend)
    original = _ionq_executor(provider)
    run, bundle = _ionq_run(tmp_path, original)
    with pytest.raises(TimeoutError):
        submit_run(run, original, bundle)

    # A fresh executor with other defaults: no seed and another noise model.
    fresh = _ionq_executor(provider, seed=None, noise_model="aria-1")
    with pytest.warns(UserWarning, match="Basis 'z'.*keeps its saved settings: seed=11"):
        submit_run(load_run(run.path), fresh, bundle, resubmit=["z"])
    retried = backend.options_log[-1]
    assert retried["sampler_seed"] == original.job_seed(1, "z")
    assert retried["noise_model"] == original.effective_noise_model != fresh.effective_noise_model
    assert load_run(run.path).manifest.job("z").metadata["run_settings"]["seed"] == 11

    # A record that does not store its settings cannot be resumed: refused before sending.
    stale_backend = _FailingIonQBackend(fail_on_call=2)
    stale_exec = _ionq_executor(SimpleNamespace(get_backend=lambda name: stale_backend))
    stale_run, bundle = _ionq_run(tmp_path, stale_exec, run_id="stale")
    with pytest.raises(TimeoutError):
        submit_run(stale_run, stale_exec, bundle)
    stale = load_run(stale_run.path)
    record = stale.manifest.job("z")
    metadata = {key: value for key, value in record.metadata.items() if key != "run_settings"}
    stale.manifest = replace(stale.manifest, jobs=(replace(record, metadata=metadata),))
    stale.save()
    calls = stale_backend.calls
    with pytest.raises(ValueError, match=r"does not store the settings.*rerun=\['z'\]"):
        submit_run(load_run(stale_run.path), stale_exec, bundle, resubmit=["z"])
    assert stale_backend.calls == calls
