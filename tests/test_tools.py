"""The scripts in ``tools/``: values given explicitly win, and a missing result is a failure."""

from __future__ import annotations

import importlib.util
from pathlib import Path
import sys

import pytest

TOOLS = Path(__file__).resolve().parents[1] / "tools"


@pytest.fixture
def load_tool(monkeypatch):
    def load(name: str):
        spec = importlib.util.spec_from_file_location(name, TOOLS / f"{name}.py")
        module = importlib.util.module_from_spec(spec)
        monkeypatch.setitem(sys.modules, name, module)  # its dataclasses look it up there
        spec.loader.exec_module(module)
        return module

    return load


@pytest.mark.parametrize(
    "tool, argv, expected",
    [
        ("readout_model_check", [], {"null_runs": 300, "power_runs": 100}),
        ("readout_model_check", ["--quick"], {"null_runs": 60, "power_runs": 20}),
        ("readout_model_check", ["--quick", "--null-runs", "7"], {"null_runs": 7, "power_runs": 20}),
        ("device_like_emulator", [], {"shots": 20000, "random_inputs": 2}),
        ("device_like_emulator", ["--quick"], {"shots": 4000, "random_inputs": 0}),
        ("device_like_emulator", ["--quick", "--shots", "500"], {"shots": 500, "random_inputs": 0}),
        ("device_like_emulator", ["--random-inputs", "0"], {"shots": 20000, "random_inputs": 0}),
    ],
)
def test_quick_changes_only_the_defaults(tool, argv, expected, load_tool) -> None:
    args = vars(load_tool(tool).parse_args(argv))
    assert {key: args[key] for key in expected} == expected


@pytest.mark.parametrize(
    "argv", [["--beta", "0"], ["--beta", "nan"], ["--beta", "inf"], ["--shots", "0"]]
)
def test_device_like_emulator_refuses_values_without_a_result(argv, load_tool, capsys) -> None:
    with pytest.raises(SystemExit) as raised:
        load_tool("device_like_emulator").parse_args(argv)
    assert raised.value.code == 2 and "must be positive" in capsys.readouterr().err


def test_validate_ionq_random_basis_needs_shots_for_a_standard_error(load_tool, capsys) -> None:
    with pytest.raises(SystemExit) as raised:
        load_tool("validate_ionq_random_basis").main(["--shots", "1"])
    assert raised.value.code == 2 and "must be at least 2" in capsys.readouterr().err


@pytest.mark.parametrize("option", ["--shots", "--generic-shots"])
def test_validate_heavy_hex_refuses_zero_shots(option, load_tool, monkeypatch, capsys) -> None:
    tool = load_tool("validate_heavy_hex")
    monkeypatch.setattr(tool, "_fake_backend", lambda name: pytest.fail("the checks started"))
    with pytest.raises(SystemExit) as raised:
        tool.main([option, "0"])
    assert raised.value.code == 2 and "must be positive" in capsys.readouterr().err


@pytest.mark.parametrize(
    "missing, status",
    [(None, 0), ("max_abs_z", 1), ("p_ancilla", 1), ("p_x", 1), ("generic", 1)],
)
def test_validate_heavy_hex_fails_when_a_result_is_missing(
    missing, status, load_tool, monkeypatch
) -> None:
    tool = load_tool("validate_heavy_hex")
    row = {"max_abs_z": 1.0, "seconds": 0.0, "p_ancilla": 0.5, "p_z": 0.5, "p_x": 0.5}
    incomplete = {**row, missing: float("nan")} if missing in row else row
    generic = float("nan") if missing == "generic" else 1.0
    monkeypatch.setattr(tool, "_fake_backend", lambda name: None)
    monkeypatch.setattr(tool, "validate_patch", lambda *args: [incomplete, row])
    monkeypatch.setattr(tool, "compare_generic", lambda *args: {"max_abs_z": generic})
    assert tool.main(["--quick"]) == status
