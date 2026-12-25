"""The scripts in ``tools/`` run from start to end on small problems, as a user starts them."""

from __future__ import annotations

import json
from pathlib import Path
import subprocess
import sys

import nbformat
import pandas as pd
import pytest

from gauge_simulation import TFIMSpec
from gauge_simulation.planted import native_energy

TOOLS = Path(__file__).resolve().parents[1] / "tools"


def run_tool(name: str, *options: object) -> subprocess.CompletedProcess[str]:
    command = [sys.executable, str(TOOLS / f"{name}.py"), *map(str, options)]
    return subprocess.run(command, capture_output=True, text=True, encoding="utf-8", timeout=600)


def write_notebook(path: Path, *cells: str) -> bytes:
    path.parent.mkdir(exist_ok=True)
    code = [nbformat.v4.new_code_cell(source) for source in cells]
    nbformat.write(nbformat.v4.new_notebook(cells=code), path)
    return path.read_bytes()


def test_execute_notebooks_changes_a_file_only_if_every_cell_ran(tmp_path) -> None:
    good, bad = tmp_path / "good.ipynb", tmp_path / "bad.ipynb"
    copy = tmp_path / ".ipynb_checkpoints" / "good-checkpoint.ipynb"
    write_notebook(good, "x = 20", "print(x + 1)")
    before = write_notebook(bad, "print('first cell')", "raise ValueError('second cell')")
    untouched = write_notebook(copy, "print('a copy of Jupyter')")

    result = run_tool("execute_notebooks", tmp_path)
    assert result.returncode == 1  # one of them failed
    lines = result.stdout.splitlines()
    assert [line.split()[0] for line in lines] == ["FAILED", "ok"]  # bad.ipynb, then good.ipynb
    assert "bad.ipynb" in lines[0] and "good.ipynb" in lines[1]
    assert "second cell" in result.stderr
    assert bad.read_bytes() == before and copy.read_bytes() == untouched

    cells = nbformat.read(good, as_version=4).cells
    assert [cell.execution_count for cell in cells] == [1, 2]
    assert cells[1].outputs[0].text == "21\n"


def test_execute_notebooks_refuses_a_path_without_notebooks(tmp_path) -> None:
    result = run_tool("execute_notebooks", tmp_path / "missing.ipynb")
    assert result.returncode == 2 and "neither a notebook nor a folder" in result.stderr


def test_validate_ionq_random_basis_agrees_with_the_closed_form(tmp_path) -> None:
    output = tmp_path / "summary.json"
    options = ["--rows", 1, "--cols", 2, "--beta", 0.9, "--shots", 400, "--instances", 4]
    result = run_tool("validate_ionq_random_basis", *options, "--output", output)
    assert result.returncode == 0, result.stderr
    summary = json.loads(output.read_text(encoding="utf-8"))
    energy = native_energy(TFIMSpec.rectangular(1, 2), 0.9)
    assert summary["exact_purification"]["direct_energy"] == pytest.approx(energy, abs=1e-9)
    for method in ("random_basis", "sampled_purification"):
        assert abs(summary[method]["direct_energy"] - energy) < 5 * summary[method]["stderr"]
    qubits = {name: row["qubits"] for name, row in summary["resources"].items()}
    assert qubits == {"random_basis": 5, "purification": 7}  # no partners for the two spins


def test_readout_model_check_finds_a_strong_correlation() -> None:
    options = ["--qubits", 10, "--jobs", 1, "--shots", 400, "--epsilons", 0.1]
    result = run_tool("readout_model_check", *options, "--null-runs", 5, "--power-runs", 3)
    assert result.returncode == 0, result.stderr
    assert "false-positive rate at alpha = 0.01: 0.000" in result.stdout
    assert "flagged in 100% of runs, that pair alone in 100%" in result.stdout


@pytest.mark.slow
def test_validate_heavy_hex_passes_on_the_smallest_patch(tmp_path) -> None:
    options = ["--spins", 6, "--betas", 1.0, "--shots", 300, "--generic-shots", 200]
    options += ["--z-max", 6, "--p-min", 1e-6, "--output", tmp_path / "patches.csv"]
    result = run_tool("validate_heavy_hex", *options)
    assert result.returncode == 0 and "\nPASS: worst |z|" in result.stdout, result.stderr
    table = pd.read_csv(tmp_path / "patches.csv").set_index("source")
    assert table["shots"].to_dict() == {"aer": 300, "planted": 300}
    assert (table["max_abs_z"] < 6).all() and table["E_expected"].nunique() == 1


@pytest.mark.slow
def test_device_like_emulator_compares_the_inputs(tmp_path) -> None:
    options = ["--shots", 60, "--random-inputs", 0, "--output", tmp_path / "inputs.csv"]
    result = run_tool("device_like_emulator", *options)
    assert result.returncode == 0, result.stderr
    table = pd.read_csv(tmp_path / "inputs.csv")
    inputs = ["measure_plus", "zero", "basis 111111", "basis 100100"]
    for estimator, rows in table.groupby("estimator"):
        assert rows["input"].tolist() == inputs, estimator
    assert set(table["estimator"]) == {"raw", "mitigated"}
    # A noisy device, but far from an energy without order (0).
    assert table["ratio"].between(0.6, 1.4).all()
