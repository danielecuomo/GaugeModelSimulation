"""Configuration, executor factory, CLI dry runs and resource summaries (offline).

CLI tests call ``cli.main`` in-process; submission entry points are patched
to fail, so a passing dry run proves nothing was submitted.
"""

from __future__ import annotations

import argparse
from dataclasses import FrozenInstanceError, dataclass
import json
import sys
from unittest import mock

import pandas as pd
import pytest
from qiskit.exceptions import QiskitError
from qiskit_aer import AerSimulator

from gauge_simulation import ITEProtocol, TFIMSpec, workflows
from gauge_simulation.circuits import CircuitBundle, build_tfim_circuit
from gauge_simulation.cli import _provider_option, main
from gauge_simulation.config import ExecutionConfig, thaw
from gauge_simulation.executors import (
    AerExecutor,
    IBMRuntimeExecutor,
    IonQExecutor,
    create_executor,
)
from gauge_simulation.workflows import (
    execution_resource_row,
    experiment_config,
    save_experiment,
)

FEZ_NATIVE_LAYOUT = [16, 3, 2, 23, 4]


# ------------------------------------------------------------------- config
def test_provider_options_are_frozen_sorted_hashable_and_thawable() -> None:
    options = {
        "sampler_options": {"simulator": {"seed_simulator": 7}},
        "initial_layout": [16, 3, 2],
    }
    config = ExecutionConfig(provider="ibm", backend="fake_fez", provider_options=options)
    assert [key for key, _ in config.provider_options] == ["initial_layout", "sampler_options"]
    assert config.options["initial_layout"] == (16, 3, 2)
    assert config.options["sampler_options"] == {"simulator": {"seed_simulator": 7}}
    with pytest.raises(TypeError):
        config.options["initial_layout"] = (1,)
    with pytest.raises(TypeError):
        config.options["sampler_options"]["simulator"] = {}
    with pytest.raises(FrozenInstanceError):
        config.provider_options = ()
    same = ExecutionConfig(
        provider="IBM",
        backend="fake_fez",
        provider_options=[
            ("initial_layout", (16, 3, 2)),
            ("sampler_options", options["sampler_options"]),
        ],
    )
    assert same == config and hash(same) == hash(config)
    assert thaw(config.options) == options
    options["initial_layout"].append(99)  # the configuration kept its own frozen copy
    assert config.options["initial_layout"] == (16, 3, 2)

    default = ExecutionConfig()
    assert default.provider_options == () and dict(default.options) == {}
    assert default.resolved_optimization_level == 0
    assert ExecutionConfig(provider="ibm").resolved_optimization_level == 3
    assert ExecutionConfig(provider="ionq").resolved_optimization_level == 1


def test_provider_options_are_validated_per_provider() -> None:
    with pytest.raises(
        ValueError, match=r"Unknown provider option\(s\) \['noise_model'\] for provider 'ibm'"
    ):
        ExecutionConfig(provider="ibm", provider_options={"noise_model": "aria-1"})
    with pytest.raises(ValueError, match="accepted options: none"):
        ExecutionConfig(provider="aer", provider_options={"initial_layout": [0]})
    with pytest.raises(ValueError, match="looks like a credential"):
        ExecutionConfig(provider="ibm", provider_options={"sampler_options": {"api_token": "x"}})
    with pytest.raises(ValueError, match="more than once"):
        ExecutionConfig(
            provider="ionq", provider_options=[("noise_model", "a"), ("noise_model", "b")]
        )
    with pytest.raises(ValueError, match="provider must be one of"):
        ExecutionConfig(provider="braket")


def test_factory_forwards_provider_options_and_keeps_submission_locked() -> None:
    ibm = create_executor(
        ExecutionConfig(
            provider="ibm",
            backend="fake_fez",
            shots=10,
            seed=5,
            provider_options={
                "initial_layout": FEZ_NATIVE_LAYOUT,
                "sampler_options": {"simulator": {"seed_simulator": 7}},
                "require_swap_free": False,
            },
        )
    )
    assert isinstance(ibm, IBMRuntimeExecutor) and not ibm.hardware_submission_enabled
    assert ibm.initial_layout == tuple(FEZ_NATIVE_LAYOUT) and ibm.require_swap_free is False
    assert ibm.sampler_options == {"simulator": {"seed_simulator": 7}}
    assert (ibm.seed_transpiler, ibm.optimization_level, ibm.shots) == (5, 3, 10)

    ionq = create_executor(
        ExecutionConfig(
            provider="ionq",
            shots=100,
            provider_options={
                "noise_model": "aria-1",
                "input_instances": 8,
                "mixed_input": "random_basis",
            },
        )
    )
    assert isinstance(ionq, IonQExecutor) and not ionq.hardware_submission_enabled
    assert (ionq.backend_label, ionq.noise_model, ionq.input_instances) == (
        "simulator",
        "aria-1",
        8,
    )
    assert (ionq.optimization_level, ionq.seed, ionq.shots) == (1, 2026, 100)
    with pytest.raises(ValueError, match="IONQ_API_KEY"):
        create_executor(ExecutionConfig(provider="ionq", profile="saved"))
    assert isinstance(create_executor(provider="aer", shots=5), AerExecutor)


# ---------------------------------------------------------------------- CLI
def test_provider_option_values_parse_as_json_or_strings() -> None:
    assert _provider_option("initial_layout=[16, 3, 2]") == ("initial_layout", [16, 3, 2])
    assert _provider_option("require_swap_free=false") == ("require_swap_free", False)
    assert _provider_option("input_instances=16") == ("input_instances", 16)
    assert _provider_option("noise_model=aria-1") == ("noise_model", "aria-1")
    assert _provider_option('sampler_options={"simulator": {"seed_simulator": 1}}') == (
        "sampler_options",
        {"simulator": {"seed_simulator": 1}},
    )
    for bad in ("noise_model", "=aria-1"):
        with pytest.raises(argparse.ArgumentTypeError, match="KEY=VALUE"):
            _provider_option(bad)


def _never_submit():
    explode = AssertionError("dry run must not submit")
    return (
        mock.patch.object(IBMRuntimeExecutor, "submit", side_effect=explode),
        mock.patch.object(IBMRuntimeExecutor, "submit_plan", side_effect=explode),
        mock.patch.object(IonQExecutor, "submit", side_effect=explode),
        mock.patch("qiskit_ionq.IonQProvider", side_effect=AssertionError("no IonQ provider")),
    )


def _run_cli(argv, capsys) -> dict:
    patches = _never_submit()
    with patches[0], patches[1], patches[2], patches[3]:
        assert main(argv) == 0
    return json.loads(capsys.readouterr().out)


def test_cli_dry_run_for_ibm_fake_backend_prints_both_energy_plans(capsys) -> None:
    report = _run_cli(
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
            "--input-mode",
            "basis",
            "--basis-bits",
            "01",
            "--observable",
            "energy",
            "--provider-option",
            f"initial_layout={json.dumps(FEZ_NATIVE_LAYOUT)}",
            "--provider-option",
            "require_swap_free=true",
            "--submit",
            "--dry-run",
        ],
        capsys,
    )
    assert report["dry_run"] is True and report["submitted"] is False
    assert (report["provider"], report["backend"], report["optimization_level"]) == (
        "ibm",
        "fake_fez",
        3,
    )
    assert report["provider_options"] == {
        "initial_layout": FEZ_NATIVE_LAYOUT,
        "require_swap_free": True,
    }
    assert set(report["plans"]) == {"z", "x"}
    for plan in report["plans"].values():
        assert plan["swap_count"] == 0 and plan["problems"] == []
        assert plan["initial_layout"] == FEZ_NATIVE_LAYOUT and plan["backend"] == "fake_fez"
        assert plan["two_qubit_gate_counts"].keys() == {"cz"}


def test_cli_dry_run_for_ionq_is_offline(capsys) -> None:
    report = _run_cli(
        [
            "run",
            "--provider",
            "ionq",
            "--rows",
            "2",
            "--cols",
            "2",
            "--shots",
            "1000",
            "--provider-option",
            "noise_model=aria-1",
            "--dry-run",
        ],
        capsys,
    )
    assert (report["provider"], report["optimization_level"]) == ("ionq", 1)
    plan = report["plans"]["ancilla"]
    assert (plan["backend"], plan["noise_model"], plan["input_strategy"]) == (
        "simulator",
        "aria-1",
        "random_basis",
    )
    assert (plan["num_qubits"], plan["num_instances"], plan["num_jobs"]) == (12, 32, 2)
    assert plan["two_qubit_gates_per_instance"] == 24


def test_cli_rejects_unsupported_dry_runs_options_and_locked_submissions(capsys) -> None:
    with pytest.raises(SystemExit) as exit_info:
        main(["run", "--provider", "aer", "--dry-run"])
    assert exit_info.value.code == 2
    assert "--dry-run is available for --provider ibm or ionq" in capsys.readouterr().err

    with pytest.raises(SystemExit):
        main(
            [
                "run",
                "--provider",
                "ibm",
                "--backend",
                "fake_fez",
                "--provider-option",
                "noise_model=aria-1",
                "--dry-run",
            ]
        )
    assert (
        "Unknown provider option(s) ['noise_model'] for provider 'ibm'" in capsys.readouterr().err
    )

    with mock.patch("qiskit_ionq.IonQProvider", side_effect=AssertionError("no IonQ provider")):
        with pytest.raises(SystemExit):
            main(["run", "--provider", "ionq", "--rows", "1", "--cols", "2", "--shots", "10"])
    assert "IonQ submission is locked" in capsys.readouterr().err


@pytest.mark.parametrize("beta", ["nan", "inf"])
def test_cli_rejects_a_beta_that_is_not_finite(beta: str, capsys) -> None:
    with pytest.raises(SystemExit) as exit_info:
        main(["run", "--rows", "1", "--cols", "2", "--beta", beta, "--shots", "10"])
    assert exit_info.value.code == 2
    assert "beta must be finite and non-negative" in capsys.readouterr().err


@pytest.mark.parametrize("steps", ["1", "2"])
@pytest.mark.parametrize(
    "architecture", ["coherent_reuse", "fresh_trajectory", "measure_reset_trajectory"]
)
def test_cli_quickstart_names_the_values_it_leaves_out(
    architecture: str, steps: str, tmp_path, capsys
) -> None:
    arguments = ["--rows", "1", "--cols", "2", "--beta", "0.5", "--steps", steps]
    options = ["--architecture", architecture, "--output", str(tmp_path)]
    assert main(["quickstart", *arguments, *options]) == 0
    output = capsys.readouterr().out
    assert ("Circuit energy at beta=0.5" in output) == (steps == "1")
    assert ("No circuit energy" in output) == (steps == "2")
    sampled_only = architecture == "measure_reset_trajectory" and steps == "2"
    assert ("No class probabilities" in output) == sampled_only
    assert (tmp_path / "class_probabilities.csv").exists() != sampled_only
    table = pd.read_csv(tmp_path / "clean_thermodynamics.csv")
    assert table["beta"].tolist() == [0.0, 0.25, 0.5]  # beta is already in the default list


def test_quickstart_leaves_out_what_does_not_fit_into_the_memory(monkeypatch, capsys) -> None:
    def simulate(message: str) -> None:
        error = mock.Mock(side_effect=QiskitError(message))
        monkeypatch.setattr(workflows, "exact_class_probabilities", error)

    command = ["quickstart", "--rows", "1", "--cols", "2", "--steps", "3"]
    simulate("ERROR: Insufficient memory to run circuit circuit-1")
    assert main(command) == 0
    output = capsys.readouterr().out
    assert "Exact clean thermodynamics" in output
    assert "No class probabilities: exact results for 7 qubits need more memory" in output
    simulate("ERROR: something else")
    with pytest.raises(QiskitError, match="something else"):
        main(command)


# ---------------------------------------------------------------- workflows
@dataclass(frozen=True)
class HeavyHexLikeBundle(CircuitBundle):
    kind: str = "heavy_hex"
    physical_layout: tuple[int, ...] | None = None
    layout_backend: str | None = None


def test_resource_summary_uses_the_executions_own_circuits(tmp_path) -> None:
    purification = build_tfim_circuit(TFIMSpec.rectangular(2, 2), ITEProtocol(beta=0.75))
    execution = IonQExecutor(AerSimulator(), shots=64, input_instances=4, seed=1).run(
        purification, "z"
    )
    row = execution_resource_row(execution)
    assert (row["logical_qubits"], row["measured_qubits"], row["transpiled_qubits"]) == (16, 12, 12)
    assert row["total_circuit_qubits"] == 12 and row["input_strategy"] == "random_basis"
    assert row["bundle_kind"] == "generic" and row["provider"] == "ionq" and row["lattice"] == "2x2"
    assert row["measured_clbits"] == 12 and row["cycle_rank"] == 1

    basis = build_tfim_circuit(
        TFIMSpec.rectangular(1, 2), ITEProtocol(beta=0.75, input_mode="basis", basis_bits=(0, 1))
    )
    heavy = HeavyHexLikeBundle(
        circuit=basis.circuit,
        spec=basis.spec,
        protocol=basis.protocol,
        layout=basis.layout,
        physical_layout=(16, 3, 2, 23, 4),
        layout_backend="fake_fez",
    )
    heavy_execution = AerExecutor(shots=32, seed=3).run(heavy, "z")
    artifacts = save_experiment(heavy_execution, output_root=tmp_path, save_mpl=False)
    saved = pd.read_csv(artifacts.output_dir / "resource_summary.csv").iloc[0]
    assert (
        saved["bundle_kind"] == "heavy_hex" and saved["logical_qubits"] == heavy.circuit.num_qubits
    )
    assert (
        saved["measured_two_qubit_gates"]
        == execution_resource_row(heavy_execution)["measured_two_qubit_gates"]
    )
    assert "1x2" in artifacts.output_dir.name
    config = experiment_config(heavy_execution)
    assert config["lattice"]["label"] == "1x2" and config["lattice"]["edges"] == [[0, 1]]
    assert config["bundle"] == {
        "kind": "heavy_hex",
        "physical_layout": [16, 3, 2, 23, 4],
        "layout_backend": "fake_fez",
    }


def test_ibm_account_setup_names_the_package_to_install() -> None:
    from gauge_simulation.accounts import _runtime_service_class

    with mock.patch.dict(sys.modules, {"qiskit_ibm_runtime": None}):
        with pytest.raises(ImportError, match=r'pip install "qiskit-ibm-runtime>=0\.41"'):
            _runtime_service_class()
