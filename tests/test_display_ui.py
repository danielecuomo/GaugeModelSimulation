"""Notebook HTML cards, Run.status_table() and human-readable CLI summaries."""

from __future__ import annotations

from dataclasses import replace
from unittest import mock

import pandas as pd
from qiskit_ibm_runtime.fake_provider import FakeFez

from gauge_simulation import (
    GaugeITEExperiment,
    HoneycombEmbedding,
    IBMRuntimeExecutor,
    ITEProtocol,
    PlantedExecutor,
    Run,
    TFIMSpec,
)
from gauge_simulation.cli import main
from gauge_simulation.executors import AerExecutor


def test_notebook_html_cards_and_escaping(tmp_path, capsys) -> None:
    fez = FakeFez()
    embedding = HoneycombEmbedding.from_backend(fez, 6)
    emb_html = embedding._repr_html_()
    assert "HoneycombEmbedding (6 spins)" in emb_html
    assert "fake_fez" in emb_html and "static" in emb_html

    # HTML special characters in backend names are escaped.
    unsafe = replace(embedding, backend_name="<script>bad</script>")
    escaped_html = unsafe._repr_html_()
    assert "<script>" not in escaped_html and "&lt;script&gt;bad&lt;/script&gt;" in escaped_html

    bundle = embedding.bundle(1.0)
    plan = IBMRuntimeExecutor(backend=fez, shots=1000, optimization_level=1).compile(bundle, "z")
    plan_html = plan._repr_html_()
    assert "CompiledPlan (ibm / fake_fez)" in plan_html and ">OK<" in plan_html and "Est. QPU" in plan_html

    broken_plan = replace(plan, problems=("SWAP inserted",))
    broken_html = broken_plan._repr_html_()
    assert "1 problem(s)" in broken_html and "SWAP inserted" in broken_html

    # Dry-run Run + RunManifest cards and status_table().
    executor = AerExecutor(shots=200, seed=5)
    small = GaugeITEExperiment(TFIMSpec.rectangular(2, 2), ITEProtocol(beta=0.75), executor=executor)
    run = Run.create(small.bundle, executor, bases=("z", "x"), root=tmp_path, run_id="ui_demo")
    assert "Dry run" in run._repr_html_()
    assert "RunManifest: ui_demo" in run.manifest._repr_html_()

    table_before = run.status_table()
    assert isinstance(table_before, pd.DataFrame)
    assert list(table_before["basis"]) == ["z", "x"]
    assert list(table_before["status"]) == ["NOT_SUBMITTED", "NOT_SUBMITTED"]
    assert list(table_before["counts_stored"]) == [False, False]

    jobs = run.submit(executor)
    run.fetch(jobs=jobs)
    assert ">DONE<" in run._repr_html_()
    table_after = run.status_table()
    assert list(table_after["status"]) == ["DONE", "DONE"]
    assert list(table_after["counts_stored"]) == [True, True]

    # A job whose download failed is still DONE, so each view has to say what is missing.
    assert ">error<" not in run._repr_html_()
    failed = replace(run.manifest.jobs[0], metadata={"error": "TimeoutError: <no answer>"})
    run.manifest = replace(run.manifest, jobs=(failed, run.manifest.jobs[1]))
    run.save()
    html = run._repr_html_()
    assert ">error<" in html and "TimeoutError: &lt;no answer&gt;" in html
    errors = run.status_table()["error"]
    assert errors[0] == "TimeoutError: <no answer>" and errors.isna().tolist() == [False, True]
    capsys.readouterr()
    assert main(["jobs", "status", str(run.path), "--format", "text"]) == 0
    assert "TimeoutError: <no answer>" in capsys.readouterr().out

    # ExperimentResult card (energy + class_probabilities).
    energy_result = GaugeITEExperiment.from_bundle(
        bundle, executor=PlantedExecutor(shots=1000, seed=7)
    ).run("energy")
    res_html = energy_result._repr_html_()
    assert "ExperimentResult" in res_html and "Direct E" in res_html and "heavy_hex" in res_html

    cls_result = small.run("class_probabilities")
    assert "class_probabilities" in cls_result._repr_html_()


def test_cli_text_format_for_dry_run_heavy_hex_and_jobs(tmp_path, capsys) -> None:
    explode = AssertionError("dry run must not submit")
    with mock.patch.object(IBMRuntimeExecutor, "submit_plan", side_effect=explode):
        assert main(["heavy-hex", "--backend", "fake_fez", "--spins", "6", "--format", "text"]) == 0
    heavy_out = capsys.readouterr().out
    assert "Heavy-hex DRY RUN — fake_fez (6 spins" in heavy_out
    assert "Planted exact: E =" in heavy_out
    assert "ancilla" in heavy_out and "OK" in heavy_out

    with mock.patch.object(IBMRuntimeExecutor, "submit_plan", side_effect=explode):
        assert (
            main(
                [
                    "run",
                    "--provider",
                    "ibm",
                    "--backend",
                    "fake_fez",
                    "--rows",
                    "1",
                    "--cols",
                    "2",
                    "--dry-run",
                    "--format",
                    "text",
                ]
            )
            == 0
        )
    ibm_dry = capsys.readouterr().out
    assert "Dry run — ibm / fake_fez (1x2" in ibm_dry and "swaps" in ibm_dry

    assert (
        main(["run", "--provider", "ionq", "--rows", "2", "--cols", "2", "--dry-run", "--format", "text"])
        == 0
    )
    ionq_dry = capsys.readouterr().out
    assert "Dry run — ionq / auto -> simulator (2x2" in ionq_dry and "instances" in ionq_dry

    # Save + submit on planted (fast local run) and inspect jobs status & analyse in text mode.
    bundle = HoneycombEmbedding.from_backend(FakeFez(), 6).bundle(1.0)
    planted = PlantedExecutor(shots=1000, seed=9)
    run = Run.create(
        bundle,
        planted,
        bases=("ancilla", "z", "x"),
        root=tmp_path,
        run_id="text_jobs",
        predictions={"energy": -4.8517},
    )
    jobs = run.submit(planted, bundle)
    run.fetch(jobs=jobs, bundle=bundle)

    assert main(["jobs", "status", str(run.path), "--format", "text"]) == 0
    status_out = capsys.readouterr().out
    assert "Jobs (status) — text_jobs" in status_out and "DONE" in status_out

    assert main(["jobs", "analyse", str(run.path), "--format", "text"]) == 0
    analyse_out = capsys.readouterr().out
    assert "Analysis — text_jobs" in analyse_out and "Raw energy: direct =" in analyse_out
