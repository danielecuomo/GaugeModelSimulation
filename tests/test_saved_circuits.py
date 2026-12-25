"""Circuits on disk: ``save_circuit``, ``run_and_save`` and ``gauge-ite draw``."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest
from qiskit import QuantumCircuit, qpy

from gauge_simulation import ITEProtocol, TFIMSpec
from gauge_simulation.circuit_io import circuit_statistics, save_circuit
from gauge_simulation.circuits import add_final_measurements, build_tfim_circuit
from gauge_simulation.cli import main
from gauge_simulation.protocols import ARCHITECTURES
from gauge_simulation.workflows import run_and_save


def _load(path: Path) -> QuantumCircuit:
    with path.open("rb") as handle:
        (circuit,) = qpy.load(handle)
    return circuit


@pytest.fixture
def bell_pair() -> QuantumCircuit:
    circuit = QuantumCircuit(2)
    circuit.h(0)
    circuit.cx(0, 1)
    return circuit


def test_save_circuit_writes_a_text_a_qpy_and_a_png_file(bell_pair, tmp_path) -> None:
    files = save_circuit(bell_pair, tmp_path / "new" / "bell")
    assert files == {kind: tmp_path / "new" / name for kind, name in
                     (("text", "bell.txt"), ("qpy", "bell.qpy"), ("png", "bell.png"))}
    assert "┤ H ├" in files["text"].read_text(encoding="utf-8")
    assert _load(files["qpy"]) == bell_pair
    assert files["png"].read_bytes().startswith(b"\x89PNG")
    assert circuit_statistics(bell_pair) == {
        "num_qubits": 2, "num_clbits": 0, "depth": 2, "size": 2, "operations": {"h": 1, "cx": 1}
    }


def test_a_failed_drawing_does_not_lose_the_circuit(bell_pair, tmp_path, monkeypatch) -> None:
    draw = QuantumCircuit.draw

    def without_images(self, output=None, **options):
        if output == "mpl":
            raise RuntimeError("no renderer")
        return draw(self, output=output, **options)

    monkeypatch.setattr(QuantumCircuit, "draw", without_images)
    files = save_circuit(bell_pair, tmp_path / "bell")
    assert files.pop("png_warning") == "RuntimeError: no renderer"
    assert set(files) == {"text", "qpy"} and _load(files["qpy"]) == bell_pair


def test_draw_saves_the_circuits_of_every_architecture(tmp_path, capsys) -> None:
    options = ["--rows", "1", "--cols", "3", "--compiled-bond-signs=-1,1", "--steps", "2"]
    options += ["--beta", "0.8", "--input-mode", "basis", "--basis-bits", "011", "--no-png"]
    assert main(["draw", *options, "--output", str(tmp_path)]) == 0
    assert str(tmp_path) in capsys.readouterr().out

    table = pd.read_csv(tmp_path / "architecture_resources.csv").set_index("architecture")
    assert set(table.index) == set(ARCHITECTURES)
    spec = TFIMSpec.rectangular(1, 3, compiled_bond_signs=(-1, 1))
    for architecture, row in table.iterrows():
        folder = tmp_path / architecture
        protocol = ITEProtocol(
            beta=0.8, steps=2, architecture=architecture, input_mode="basis", basis_bits=(0, 1, 1)
        )
        bundle = build_tfim_circuit(spec, protocol)
        assert _load(folder / "logical_circuit.qpy") == bundle.circuit
        assert _load(folder / "measured_circuit.qpy") == add_final_measurements(bundle, "ancilla")
        compiled = _load(folder / "transpiled_for_aer.qpy")
        assert compiled.depth() == row["transpiled_depth"]
        assert compiled.num_nonlocal_gates() == row["transpiled_two_qubit_gates"]
        assert len(list(folder.glob("*.txt"))) == 3 and not list(folder.glob("*.png"))


def test_draw_compares_architectures_that_differ(tmp_path) -> None:
    """One step gives the same compiled circuit for all of them."""

    options = ["--rows", "1", "--cols", "2", "--no-png", "--output", str(tmp_path)]
    assert main(["draw", *options]) == 0
    table = pd.read_csv(tmp_path / "architecture_resources.csv")
    assert set(table["steps"]) == {2}
    assert table["transpiled_depth"].is_unique


def test_draw_has_no_limit_of_63_qubits(tmp_path) -> None:
    options = ["--rows", "1", "--cols", "12", "--no-png", "--output", str(tmp_path)]
    assert main(["draw", *options]) == 0
    compiled = _load(tmp_path / "fresh_trajectory" / "transpiled_for_aer.qpy")
    assert compiled.num_qubits == 2 * 12 + 2 * (11 + 12)


@pytest.mark.parametrize("signs, message", [("1,0", "only +1 and -1"), ("1,x", "invalid literal")])
def test_wrong_signs_are_refused(signs, message, tmp_path, capsys) -> None:
    options = [f"--compiled-bond-signs={signs}", "--output", str(tmp_path / "circuits")]
    with pytest.raises(SystemExit) as raised:
        main(["draw", *options])
    assert raised.value.code == 2 and message in capsys.readouterr().err
    assert not (tmp_path / "circuits").exists()


def test_run_and_save_keeps_the_circuits_and_the_counts_of_a_run(tmp_path) -> None:
    spec, protocol = TFIMSpec.rectangular(1, 2), ITEProtocol(beta=0.8)
    run = run_and_save(
        spec, protocol, shots=60, seed=7, output_root=tmp_path, run_name="pair", save_mpl=False
    )
    assert run.output_dir == tmp_path / "pair"
    assert sum(json.loads((run.output_dir / "counts.json").read_text()).values()) == 60
    report = json.loads((run.output_dir / "circuits.json").read_text())
    assert set(report) == {"logical_circuit", "measured_circuit", "transpiled_circuit"}
    for name, circuit in (
        ("logical_circuit", build_tfim_circuit(spec, protocol).circuit),
        ("transpiled_circuit", run.execution.transpiled_circuit),
    ):
        assert _load(Path(report[name]["files"]["qpy"])) == circuit
        assert report[name]["statistics"] == circuit_statistics(circuit)
    with pytest.raises(FileExistsError):  # a run is never overwritten
        run_and_save(spec, protocol, shots=60, output_root=tmp_path, run_name="pair")
