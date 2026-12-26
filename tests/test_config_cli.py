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

import numpy as np
import pandas as pd
import pytest
from qiskit_aer import AerSimulator
from qiskit_ibm_runtime.fake_provider import FakeFez

from gauge_simulation import ITEProtocol, TFIMSpec
from gauge_simulation.circuits import CircuitBundle, build_tfim_circuit
from gauge_simulation.circuit_io import save_circuit
from gauge_simulation.cli import _provider_option, main
from gauge_simulation.config import ExecutionConfig, thaw
from gauge_simulation.execution import decode_counts
from gauge_simulation.executors import (
    AerExecutor,
    IBMRuntimeExecutor,
    IonQExecutor,
    create_executor,
)
from gauge_simulation.executors.inputs import split_shots
from gauge_simulation.executors.quantinuum import QuantinuumExecutor
from gauge_simulation.heavy_hex import build_heavy_hex_bundle, embed_honeycomb
from gauge_simulation.planted import PlantedExecutor
from gauge_simulation.runs import create_run, fetch_results, submit_run
from gauge_simulation.workflows import (
    _write_json,
    execution_resource_row,
    experiment_config,
    save_experiment,
)

pytestmark = pytest.mark.usefixtures("no_ionq_provider")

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


SETTINGS = {
    "config": ExecutionConfig,
    "aer": AerExecutor,
    "ibm": lambda **settings: IBMRuntimeExecutor(backend="fake_fez", **settings),
    "ionq": IonQExecutor,
    "planted": PlantedExecutor,
    "quantinuum": lambda **settings: QuantinuumExecutor(None, **settings),
}


NO_POSITIVE_INTEGER = [0, -1, True, np.True_, np.False_, 10.5, float("nan"), float("inf"), "100"]


@pytest.mark.parametrize("shots", [*NO_POSITIVE_INTEGER, None])
@pytest.mark.parametrize("name", SETTINGS)
def test_shots_must_be_a_positive_integer(name, shots) -> None:
    with pytest.raises(ValueError, match="shots must be a positive integer"):
        SETTINGS[name](shots=shots)


@pytest.mark.parametrize("number", [*NO_POSITIVE_INTEGER, None])
def test_the_number_of_inputs_must_be_a_positive_integer(number) -> None:
    with pytest.raises(ValueError, match="input_instances must be a positive integer"):
        IonQExecutor(input_instances=number)
    with pytest.raises(ValueError, match="instances must be a positive integer"):
        split_shots(100, number)


def test_a_qubit_of_the_layout_must_not_be_a_boolean() -> None:
    for layout in ([False, True], [np.False_, np.True_]):
        with pytest.raises(ValueError, match="initial_layout entries must be non-negative int"):
            IBMRuntimeExecutor(initial_layout=layout)
    assert IBMRuntimeExecutor(initial_layout=np.arange(3)).initial_layout == (0, 1, 2)


@pytest.mark.parametrize("name", SETTINGS)
def test_a_whole_number_of_shots_is_stored_as_an_integer(name) -> None:
    shots = SETTINGS[name](shots=1e4).shots
    assert (shots, type(shots)) == (10000, int)


@pytest.mark.parametrize("level", [-1, 4, 1.0, True, "1", [1]])
@pytest.mark.parametrize("name", ["config", "aer", "ibm", "ionq", "quantinuum"])
def test_the_optimization_level_must_be_an_integer_up_to_3(name, level) -> None:
    with pytest.raises(ValueError, match="optimization_level must be 0, 1, 2, or 3"):
        SETTINGS[name](optimization_level=level)
    assert type(SETTINGS[name](optimization_level=np.int64(1)).optimization_level) is int


@pytest.mark.parametrize("seed", [-1, 1.5, True, "7"])
def test_the_seed_of_the_settings_must_be_a_non_negative_integer(seed) -> None:
    with pytest.raises(ValueError, match="seed must be a non-negative integer or None"):
        ExecutionConfig(seed=seed)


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
    )


def _run_cli(argv, capsys) -> dict:
    patches = _never_submit()
    with patches[0], patches[1], patches[2]:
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

    with pytest.raises(SystemExit):
        main(["run", "--provider", "ionq", "--rows", "1", "--cols", "2", "--shots", "10"])
    assert "IonQ submission is locked" in capsys.readouterr().err


def test_cli_classify_reads_the_counts_of_a_run(tmp_path, capsys) -> None:
    bundle = build_tfim_circuit(TFIMSpec.rectangular(2, 2), ITEProtocol(beta=0.75))
    executor = AerExecutor(shots=200, seed=3)
    run = create_run(bundle, executor, bases=("ancilla",), root=tmp_path, run_id="local")
    fetch_results(run, jobs=submit_run(run, executor, bundle))
    saved = json.loads(run.counts_path("ancilla").read_text(encoding="utf-8"))
    plain = tmp_path / "plain.json"
    plain.write_text(json.dumps(saved["counts"]), encoding="utf-8")

    model = ["--rows", "2", "--cols", "2", "--beta", "0.75"]
    tables = []
    for number, counts in enumerate((run.counts_path("ancilla"), plain)):
        output = tmp_path / f"classes{number}"
        assert main(["classify", str(counts), *model, "--output", str(output)]) == 0
        tables.append({path.name: path.read_text() for path in output.iterdir()})
    assert tables[0] == tables[1] and '"shots": 200' in tables[0]["summary.json"]

    plain.write_text("[1, 2]", encoding="utf-8")
    capsys.readouterr()
    with pytest.raises(SystemExit):
        main(["classify", str(plain), *model])
    assert "must contain a JSON object of counts" in capsys.readouterr().err


@pytest.mark.parametrize("patch", ["2x3", "heavy-hex"])
@pytest.mark.parametrize("options", [[], ["--rows", "2", "--cols", "2", "--beta", "0.3"]])
def test_cli_classify_uses_the_model_of_the_run(tmp_path, capsys, patch, options) -> None:
    if patch == "2x3":
        bundle = build_tfim_circuit(TFIMSpec.rectangular(2, 3), ITEProtocol(beta=1.0))
    else:
        embedding = embed_honeycomb(FakeFez(), 6)
        bundle = build_heavy_hex_bundle(embedding, embedding.spec(), 1.0)
    executor = PlantedExecutor(shots=200, seed=3)
    run = create_run(bundle, executor, bases=("z",), root=tmp_path, run_id="saved")
    fetch_results(run, jobs=submit_run(run, executor, bundle))

    output = tmp_path / "classes"
    counts = str(run.counts_path("z"))
    assert main(["classify", counts, *options, "--output", str(output)]) == 0
    assert "Model of run 'saved'" in capsys.readouterr().out
    expected = decode_counts(bundle, run.load_counts("z"))["classes"]
    saved = pd.read_csv(output / "classes.csv")
    for column in ("beta", "class_id", "count", "flux_label"):
        assert saved[column].tolist() == expected[column].tolist()


# ---------------------------------------------------------------- workflows
@pytest.mark.parametrize("ending", ["", ".qpy", ".txt", ".png"])
def test_circuits_saved_under_names_with_dots_keep_their_own_files(tmp_path, ending) -> None:
    for beta in (0.25, 0.75):
        bundle = build_tfim_circuit(TFIMSpec.rectangular(1, 2), ITEProtocol(beta=beta))
        paths = save_circuit(bundle.circuit, tmp_path / f"beta_{beta}{ending}", save_mpl=False)
        assert paths["qpy"] == tmp_path / f"beta_{beta}.qpy"
    names = sorted(path.name for path in tmp_path.iterdir())
    assert names == ["beta_0.25.qpy", "beta_0.25.txt", "beta_0.75.qpy", "beta_0.75.txt"]


def test_saved_json_has_no_infinity_or_nan(tmp_path) -> None:
    path = tmp_path / "values.json"
    _write_json(path, {"inf": float("inf"), "nan": float("nan"), "one": 1.0, "path": path})
    text = path.read_text(encoding="utf-8")
    values = json.loads(text, parse_constant=lambda name: pytest.fail(f"{name} is not JSON"))
    assert values == {"inf": None, "nan": None, "one": 1.0, "path": str(path)}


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


@pytest.mark.parametrize("login", ["http://user:", "HTTP://user:", "//user:", "user:", "user: "])
def test_ibm_account_status_shows_no_credentials(login) -> None:
    from gauge_simulation.accounts import ibm_account_status

    saved = {
        "lab": {
            "token": "hidden-1",
            "instance": "crn:v1:bluemix:public:quantum-computing:us-east::",
            "proxies": {
                "urls": {"https": f"{login}hidden-2@hidden-3@proxy.example.com:8080"},
                "username_ntlm": "user",
                "password_ntlm": "hidden-4",
            },
        }
    }
    service = "qiskit_ibm_runtime.QiskitRuntimeService.saved_accounts"
    with mock.patch(service, return_value=saved):
        status = ibm_account_status()
    assert status["configured"] and "hidden-" not in json.dumps(status)
    (account,) = status["saved_accounts"].values()
    assert account["instance"] == saved["lab"]["instance"]
    assert account["proxies"]["urls"]["https"].endswith("@proxy.example.com:8080")
    assert saved["lab"]["token"] == "hidden-1"  # the account itself is not changed
