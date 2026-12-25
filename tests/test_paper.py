"""Unit and regression tests for Adisa & Cuomo (2026) reproduction (17 tables and 6 figures)."""

from __future__ import annotations

import json
import re
import warnings
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
import pytest
from matplotlib.figure import Figure
from scipy.sparse import SparseEfficiencyWarning

from gauge_simulation import cli, quenched_classes
from gauge_simulation.models import TFIMSpec
from gauge_simulation.quenched_classes.analysis import (
    elementary_identity_report,
    input_state_report,
    operator_certification_study,
    resource_table,
)
from gauge_simulation.quenched_classes.plotting import (
    plot_certification_summary,
    plot_class_energies,
    plot_class_probabilities,
    plot_flux_lattice,
    plot_probability_diagnostics,
    plot_reconstruction,
)
from gauge_simulation.quenched_classes import reproduce_paper_results
from gauge_simulation.thermodynamics import reconstruction_table
from gauge_simulation.topology import honeycomb_patch

ROOT = Path(__file__).resolve().parents[1]
PAPER = ROOT / "notebooks" / "paper_2_quenched_classes"
PAPER_CONFIG = PAPER / "configs" / "paper_2x3.json"

EXPECTED_TABLE_SHAPES = {
    "circuit_branch_probabilities.csv": (40960, 8),
    "circuit_class_probabilities.csv": (20, 8),
    "circuit_resources.csv": (10, 14),
    "elementary_identity.csv": (32, 7),
    "energy_closure.csv": (1, 4),
    "exact_class_energies.csv": (4, 9),
    "exact_class_thermodynamics.csv": (20, 18),
    "gauge_covariance.csv": (256, 6),
    "input_state_check.csv": (3, 4),
    "operator_branches.csv": (1024, 19),
    "operator_certification.csv": (4, 11),
    "probability_diagnostics.csv": (5, 5),
    "quenched_prior.csv": (4, 4),
    "reconstruction.csv": (20, 4),
    "sampled_class_energies.csv": (4, 11),
    "sampled_class_probabilities.csv": (20, 7),
    "within_class_invariance.csv": (4, 7),
}

EXPECTED_FIGURE_STEMS = (
    "class_energies_beta_0.75",
    "class_probabilities_beta_0.75",
    "class_weight_diagnostics",
    "energy_reconstruction",
    "flux_class_representatives",
    "operator_certification",
)


def test_paper_config_file_matches_defaults() -> None:
    config = json.loads(PAPER_CONFIG.read_text(encoding="utf-8"))
    assert config["beta_values"] == [0.0, 0.25, 0.5, 0.75, 1.0]
    assert config["selected_beta"] == 0.75
    assert config["shots"] == 4096
    assert config["seed"] == 2026
    assert config["operator_lattice"] == [2, 2]
    assert config["class_lattice"] == [2, 3]
    assert config["boundary"] == "open"


def test_resource_table_and_elementary_identity() -> None:
    resources = resource_table()
    assert resources.shape == (10, 14)
    assert set(resources["architecture"]) == {
        "coherent_reuse",
        "fresh_trajectory",
        "measure_reset_trajectory",
    }

    spec = TFIMSpec.rectangular(2, 2)
    elementary = elementary_identity_report(spec, beta=0.75)
    assert elementary.shape == (32, 7)
    exact_max = elementary.loc[
        elementary["mapping"] == "exact_kraus", "relative_error_after_scalar"
    ].max()
    linear_max = elementary.loc[
        elementary["mapping"] == "linear", "relative_error_after_scalar"
    ].max()
    assert exact_max < 1e-14
    assert linear_max > 1e-3


def test_reconstruction_ids_are_stable_and_their_labels_documented() -> None:
    """Scripts compare releases by ``estimator_id``, so the four ids must never change."""

    classes = pd.DataFrame(
        {
            "beta": [0.5, 0.5],
            "class_id": [0, 1],
            "annealed_class_weight": [0.6, 0.4],
            "thermal_energy": [-2.0, -1.0],
        }
    )
    circuit = pd.DataFrame({"beta": [0.5, 0.5], "class_id": [0, 1], "probability": [0.7, 0.3]})
    prior = pd.DataFrame({"class_id": [0, 1], "quenched_class_weight": [0.5, 0.5]})
    table = reconstruction_table(classes, circuit, prior).set_index("estimator_id")
    assert table["energy"].to_dict() == pytest.approx(
        {
            "ed_clean_sector": -2.0,
            "ed_annealed": -1.6,
            "ed_uniform_quenched": -1.5,
            "ed_circuit_weighted": -1.7,
        }
    )

    # The docs map each id and label to the name of the v0.2.0 paper release.
    concepts = (ROOT / "docs" / "concepts.md").read_text(encoding="utf-8")
    rows = re.findall(r"^\| `(.+)` \| `(.+)` \| `(.+)` \|$", concepts, flags=re.MULTILINE)
    assert {key: label for _, label, key in rows} == table["estimator"].to_dict()
    walkthrough = json.loads((PAPER / "teaching_walkthrough.ipynb").read_text(encoding="utf-8"))
    section = next(
        "".join(cell["source"])
        for cell in walkthrough["cells"]
        if cell["source"] and cell["source"][0].startswith("## 11.")
    )
    assert all(f"**{label}:**" in section for label in table["estimator"])


def test_operator_certification_and_input_state_report() -> None:
    # Qiskit's PauliEvolutionGate.to_matrix passes CSR into scipy.sparse.linalg.expm;
    # the package silences that warning where it calls Qiskit, so none may escape.
    with warnings.catch_warnings():
        warnings.simplefilter("error", SparseEfficiencyWarning)
        study = operator_certification_study(beta=0.75)

    summary = study["summary"].set_index("label")
    assert summary.loc["one step, exact angle", "mean_state_trace_distance"] == pytest.approx(
        0.109008, abs=1e-5
    )
    assert summary.loc[
        "one step, exact angle", "total_variation_to_intended_Gibbs"
    ] == pytest.approx(0.010900, abs=1e-5)
    assert summary.loc["one step, exact angle", "relative_alpha_spread"] == pytest.approx(
        0.010950, abs=1e-5
    )
    assert summary.loc["one step, exact angle", "completeness_error"] < 1e-13
    assert summary.loc["one step, linear angle", "mean_state_trace_distance"] == pytest.approx(
        0.133688, abs=1e-5
    )
    assert summary.loc["two steps, coherent reuse", "mean_state_trace_distance"] == pytest.approx(
        0.091784, abs=1e-5
    )
    assert summary.loc[
        "two steps, persistent fresh records", "mean_state_trace_distance"
    ] == pytest.approx(0.051006, abs=1e-5)

    covariance = study["gauge_covariance"]
    assert covariance["gauge_corrected_trace_distance"].max() < 1e-13
    assert covariance["relative_probability_difference"].max() < 1e-13

    inputs = input_state_report(TFIMSpec.rectangular(2, 2), beta=0.75).set_index("input_method")
    assert inputs.loc["purification", "distance_to_purification"] == 0.0
    assert inputs.loc["complete basis average", "distance_to_purification"] < 1e-10
    assert inputs.loc["single all-zero state", "distance_to_purification"] == pytest.approx(
        0.4648791, abs=1e-5
    )


def test_plotting_helpers_render_to_agg_axes() -> None:
    matplotlib.use("Agg", force=False)
    exact = pd.DataFrame(
        [
            {
                "beta": 0.75,
                "class_id": 0,
                "flux_label": "+",
                "multiplicity_weight": 0.5,
                "annealed_class_weight": 0.6,
                "thermal_energy": -2.5,
            },
            {
                "beta": 0.75,
                "class_id": 1,
                "flux_label": "-",
                "multiplicity_weight": 0.5,
                "annealed_class_weight": 0.4,
                "thermal_energy": -2.0,
            },
        ]
    )
    circuit = pd.DataFrame(
        [
            {"beta": 0.75, "class_id": 0, "probability": 0.58, "energy_estimate": -2.45},
            {"beta": 0.75, "class_id": 1, "probability": 0.42, "energy_estimate": -1.95},
        ]
    )
    sampled = pd.DataFrame(
        [
            {
                "class_id": 0,
                "probability": 0.57,
                "probability_stderr": 0.01,
                "energy_estimate": -2.44,
                "energy_stderr": 0.04,
            },
            {
                "class_id": 1,
                "probability": 0.43,
                "probability_stderr": 0.01,
                "energy_estimate": -1.96,
                "energy_stderr": 0.04,
            },
        ]
    )
    diagnostics = pd.DataFrame(
        [
            {
                "beta": 0.0,
                "total_variation_to_annealed": 0.0,
                "total_variation_to_uniform": 0.0,
            },
            {
                "beta": 0.75,
                "total_variation_to_annealed": 0.01,
                "total_variation_to_uniform": 0.04,
            },
        ]
    )
    cert = pd.DataFrame(
        [
            {
                "label": "one step",
                "mean_state_trace_distance": 0.1,
                "total_variation_to_intended_Gibbs": 0.01,
                "relative_alpha_spread": 0.01,
            }
        ]
    )
    reconstruction = pd.DataFrame(
        [
            {"beta": 0.0, "estimator": "clean", "energy": 0.0},
            {"beta": 0.75, "estimator": "clean", "energy": -2.5},
        ]
    )

    spec = TFIMSpec.rectangular(2, 2)
    fig = Figure()
    for fn, args, kwargs in (
        (plot_class_probabilities, (exact, circuit, 0.75), {"sampled_classes": sampled}),
        (plot_probability_diagnostics, (diagnostics,), {}),
        (plot_class_energies, (exact, circuit, 0.75), {"sampled": sampled}),
        (plot_certification_summary, (cert,), {}),
        (plot_reconstruction, (reconstruction,), {}),
        (plot_flux_lattice, (spec, (1, 1, 1, 1)), {}),
    ):
        ax = fig.add_subplot(111)
        returned = fn(*args, ax=ax, **kwargs)
        assert returned is ax
        fig.clf()


def test_class_plots_show_classes_without_shots() -> None:
    exact = pd.DataFrame(
        {
            "beta": [0.5, 0.5, 0.75, 0.75],
            "class_id": [0, 1, 0, 1],
            "flux_label": ["+", "-", "+", "-"],
            "multiplicity_weight": 0.5,
            "annealed_class_weight": [0.55, 0.45, 0.6, 0.4],
            "thermal_energy": [-2.0, -1.5, -2.5, -2.0],
        }
    )
    # At beta = 0.75 only class 0 has shots; the row at beta = 0.5 must not be drawn there.
    measured = pd.DataFrame(
        {
            "beta": [0.5, 0.75],
            "class_id": [1, 0],
            "probability": [0.3, 1.0],
            "probability_stderr": [0.1, 0.0],
            "energy_estimate": [-1.2, -2.4],
            "energy_stderr": [0.1, 0.2],
        }
    )
    ax = plot_class_probabilities(
        exact, measured, 0.75, sampled_classes=measured, ax=Figure().add_subplot()
    )
    assert [bar.get_height() for bar in ax.patches[-2:]] == [1.0, 0.0]
    assert ax.containers[-1].lines[0].get_ydata().tolist() == [1.0, 0.0]
    assert [label.get_text() for label in ax.get_xticklabels()] == ["C0: +", "C1: -"]

    ax = plot_class_energies(exact, measured, 0.75, sampled=measured, ax=Figure().add_subplot())
    points = ax.containers[-1].lines[0].get_ydata()
    assert points[0] == -2.4 and np.isnan(points[1])  # an unknown energy is not drawn as 0
    with pytest.raises(ValueError, match="no rows at beta=0.6"):
        plot_class_probabilities(exact, measured, 0.6, ax=Figure().add_subplot())


@pytest.mark.parametrize("shape", ["hexagon", "row3", "staircase6", "flower7"])
def test_flux_plot_draws_graph_lattices(shape: str) -> None:
    lattice = honeycomb_patch(shape)
    spec = TFIMSpec.from_lattice(lattice)
    ax = plot_flux_lattice(spec, (1,) * lattice.num_edges, ax=Figure().add_subplot())
    ends = [line.get_xydata() for line in ax.lines]
    lengths = [np.linalg.norm(end - start) for start, end in ends]
    assert len(lengths) == lattice.num_edges and 1.0 < min(lengths) <= max(lengths) < 1.3
    points = {}
    for edge, line in zip(lattice.edges, ends):
        points.update(zip(edge, line))
    gaps = [np.linalg.norm(points[a] - points[b]) for a in points for b in range(a)]
    assert len(points) == lattice.num_vertices and min(gaps) > 1.0  # no vertex on another


@pytest.mark.parametrize("beta_values", [(0.5, 0.5), (-0.5, 0.75), (0.5, float("nan"))])
def test_paper_analysis_refuses_wrong_beta_values_at_once(beta_values, monkeypatch) -> None:
    from gauge_simulation.quenched_classes import analysis

    monkeypatch.setattr(analysis, "operator_certification_study", lambda beta: pytest.fail("ran"))
    with pytest.raises(ValueError, match="beta_values must"):
        analysis.run_paper_analysis(beta_values)


def test_cli_paper_parses_defaults_and_config(monkeypatch, tmp_path: Path, capsys) -> None:
    calls: list[dict[str, object]] = []

    def fake_reproduce(output_dir, *, beta_values, selected_beta, shots, seed):
        calls.append(
            {
                "output_dir": str(output_dir),
                "beta_values": tuple(beta_values),
                "selected_beta": selected_beta,
                "shots": shots,
                "seed": seed,
            }
        )
        return {}

    monkeypatch.setattr(quenched_classes, "reproduce_paper_results", fake_reproduce)

    exit_code = cli.main(["paper", "--output", str(tmp_path / "default_out")])
    assert exit_code == 0
    assert calls[-1] == {
        "output_dir": str(tmp_path / "default_out"),
        "beta_values": (0.0, 0.25, 0.5, 0.75, 1.0),
        "selected_beta": 0.75,
        "shots": 4096,
        "seed": 2026,
    }
    assert "Saved paper tables and figures" in capsys.readouterr().out

    exit_code = cli.main(
        [
            "paper",
            "--config",
            str(PAPER_CONFIG),
            "--output",
            str(tmp_path / "cfg_out"),
            "--shots",
            "1024",
        ]
    )
    assert exit_code == 0
    assert calls[-1] == {
        "output_dir": str(tmp_path / "cfg_out"),
        "beta_values": (0.0, 0.25, 0.5, 0.75, 1.0),
        "selected_beta": 0.75,
        "shots": 1024,
        "seed": 2026,
    }


def test_cli_paper_config_keeps_defaults_and_rejects_unsupported_keys(
    monkeypatch, tmp_path: Path, capsys
) -> None:
    import inspect

    signature = inspect.signature(quenched_classes.reproduce_paper_results)
    assert cli._PAPER_DEFAULTS == {
        key: signature.parameters[key].default for key in cli._PAPER_DEFAULTS
    }
    calls: list[dict[str, object]] = []
    monkeypatch.setattr(
        quenched_classes,
        "reproduce_paper_results",
        lambda output_dir, **settings: calls.append(settings),
    )
    partial = tmp_path / "partial.json"
    partial.write_text(json.dumps({"shots": 128, "class_lattice": [2, 3]}), encoding="utf-8")
    command = ["paper", "--config", str(partial), "--output", str(tmp_path / "out")]
    assert cli.main([*command, "--seed", "7"]) == 0
    assert calls[-1] == {
        "beta_values": (0.0, 0.25, 0.5, 0.75, 1.0),
        "selected_beta": 0.75,
        "shots": 128,
        "seed": 7,
    }
    capsys.readouterr()

    for config, message in (
        ({"shot": 10}, "unknown key(s) shot"),
        ({"class_lattice": [3, 3]}, "class_lattice must be [2, 3]"),
        ({"boundary": "periodic"}, 'boundary must be "open"'),
        ({"beta_values": 0.5}, "invalid beta_values 0.5"),
        ({"beta_values": "0.5"}, "invalid beta_values '0.5'"),
        ({"beta_values": []}, "invalid beta_values []"),
        ({"beta_values": [0, True]}, "invalid beta_values [0, True]"),
        ({"selected_beta": True}, "invalid selected_beta True"),
        ({"shots": "many"}, "invalid shots 'many'"),
        ([0.5, 1.0], "must be a JSON object"),
    ):
        partial.write_text(json.dumps(config), encoding="utf-8")
        with pytest.raises(SystemExit) as raised:
            cli.main(command)
        assert raised.value.code == 2
        assert message in capsys.readouterr().err
    assert len(calls) == 1


@pytest.mark.slow
def test_reproduce_paper_results_writes_17_tables_and_pins_headline_values(tmp_path: Path) -> None:
    matplotlib.use("Agg", force=True)
    config = json.loads(PAPER_CONFIG.read_text(encoding="utf-8"))
    with warnings.catch_warnings():
        warnings.simplefilter("error", SparseEfficiencyWarning)  # gauge-ite paper prints none
        reproduce_paper_results(
            tmp_path,
            beta_values=config["beta_values"],
            selected_beta=config["selected_beta"],
            shots=config["shots"],
            seed=config["seed"],
        )

    tables_dir = tmp_path / "tables"
    found_csvs = sorted(path.name for path in tables_dir.glob("*.csv"))
    assert found_csvs == sorted(EXPECTED_TABLE_SHAPES)
    tables = {name: pd.read_csv(tables_dir / name) for name in found_csvs}
    for name, expected_shape in EXPECTED_TABLE_SHAPES.items():
        assert tables[name].shape == expected_shape, f"{name}: {tables[name].shape}"

    figures_dir = tmp_path / "figures"
    expected_figures = sorted(
        f"{stem}.{ext}" for stem in EXPECTED_FIGURE_STEMS for ext in ("png", "pdf")
    )
    found_figures = sorted(path.name for path in figures_dir.iterdir())
    assert found_figures == expected_figures
    for filename in expected_figures:
        assert (figures_dir / filename).stat().st_size > 1000

    # Pin headline Adisa & Cuomo (2026) invariants across the saved tables.
    diag = tables["probability_diagnostics.csv"].set_index("beta")
    assert diag.loc[0.75, "total_variation_to_annealed"] == pytest.approx(0.012476, abs=1e-6)
    assert diag.loc[0.75, "total_variation_to_uniform"] == pytest.approx(0.044710, abs=1e-6)
    assert diag.loc[1.0, "total_variation_to_annealed"] == pytest.approx(0.041687, abs=1e-6)
    assert diag.loc[1.0, "total_variation_to_uniform"] == pytest.approx(0.112364, abs=1e-6)

    closure = tables["energy_closure.csv"].iloc[0]
    assert closure["direct_unconditioned_energy"] == pytest.approx(-4.588493568538, abs=1e-9)
    assert closure["class_reconstructed_energy"] == pytest.approx(-4.588493568538, abs=1e-9)
    assert closure["absolute_closure_error"] < 1e-13

    exact_energies = tables["exact_class_energies.csv"].set_index("class_id")
    np.testing.assert_allclose(
        exact_energies.loc[[0, 1, 2, 3], "probability"],
        [0.294710, 0.244508, 0.244508, 0.216274],
        atol=1e-5,
    )
    np.testing.assert_allclose(
        exact_energies.loc[[0, 1, 2, 3], "energy_estimate"],
        [-5.083946, -4.484832, -4.484832, -4.147745],
        atol=1e-5,
    )

    assert tables["within_class_invariance.csv"]["max_spectral_deviation"].max() < 1e-13
    np.testing.assert_allclose(
        tables["quenched_prior.csv"]["quenched_class_weight"], [0.25, 0.25, 0.25, 0.25], atol=1e-12
    )

    rec = tables["reconstruction.csv"].set_index(["beta", "estimator_id"])
    assert rec.loc[(0.75, "ed_clean_sector"), "energy"] == pytest.approx(-4.987479, abs=1e-5)
    assert rec.loc[(0.75, "ed_annealed"), "energy"] == pytest.approx(-4.537948, abs=1e-5)
    assert rec.loc[(0.75, "ed_uniform_quenched"), "energy"] == pytest.approx(-4.512919, abs=1e-5)

    sampled_probs = tables["sampled_class_probabilities.csv"]
    assert np.all(sampled_probs["probability_stderr"] >= 0.0)
    sampled_energies = tables["sampled_class_energies.csv"]
    assert np.all(np.isfinite(sampled_energies["energy_estimate"]))
    assert np.all(sampled_energies["energy_stderr"] > 0.0)
