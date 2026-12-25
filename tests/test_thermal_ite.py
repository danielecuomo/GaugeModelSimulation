"""thermal_ite: the TFIM/XY model API of the thermal-ITE method on the shared code.

The reference values come from the implementation that had its own circuit builder and
Kronecker-product Hamiltonians, before thermal_ite used the shared circuits and exact
solvers; these tests pin that the switch changed no number.
"""

from __future__ import annotations

import math

import matplotlib.pyplot as plt
import numpy as np
import pytest
from qiskit.quantum_info import Statevector

from gauge_simulation.thermal_ite import GaugeModel, build_hamiltonian, plot_simulation_results
from gauge_simulation.thermal_ite.plotting import PLOT_DATA_MAP

# Statevector builds each PauliEvolutionGate's matrix with scipy.sparse.linalg.expm on a CSR
# matrix, and SciPy warns that it converts it to CSC; the matrix is the same.
pytestmark = pytest.mark.filterwarnings("ignore::scipy.sparse.SparseEfficiencyWarning")

# (model, lattice, Trotter steps): exact ground energy, noise-free (<H>, <H^2>) of the circuit at
# beta = 1.4, circuit width, and the number of Pauli terms in the observables H and H^2.
REFERENCE = {
    ("tfim", (1, 2), 1): (-1.756203682760182, (-1.5438226618798838, 2.829976594829916), 7, 3, 2),
    ("tfim", (2, 2), 2): (-4.104688611908123, (-3.694567661616495, 14.497810729106734), 16, 8, 21),
    ("xy", (1, 3), 2): (-2.2214414690791844, (-2.1778233048006426, 4.838858273738732), 10, 4, 5),
    ("xy", (2, 2), 1): (-4.442882938158367, (-2.958856471493199, 11.67480329576921), 16, 8, 21),
}

# Exact <H>(beta) of the 2x2 TFIM on beta = linspace(0, 1.4, 8).
TFIM_2X2_THERMAL = [
    0.0,
    -0.9744264779490714,
    -1.868420947063213,
    -2.5993575043042267,
    -3.1265196728036515,
    -3.4703598996181433,
    -3.6814644542698054,
    -3.807893989175298,
]


@pytest.mark.parametrize("key", sorted(REFERENCE))
def test_energies_and_circuits_match_the_reference(key: tuple[str, tuple[int, int], int]) -> None:
    model_name, size, steps = key
    ground, (energy, energy_sq), width, h_terms, h_sq_terms = REFERENCE[key]
    model = build_hamiltonian(model_name, list(size), trotter_steps=steps)

    assert model.exact_ground_state() == pytest.approx(ground, rel=1e-12)
    circuit = model.circuit(1.4)
    assert circuit.num_qubits == width
    assert (len(model.H_op), len(model.H_sq_op)) == (h_terms, h_sq_terms)
    state = Statevector(circuit)
    assert float(np.real(state.expectation_value(model.H_op))) == pytest.approx(energy, rel=1e-9)
    assert float(np.real(state.expectation_value(model.H_sq_op))) == pytest.approx(energy_sq, rel=1e-9)


def test_exact_thermal_curve_matches_the_reference() -> None:
    model = build_hamiltonian("tfim", [2, 2], trotter_steps=2)
    curve = model.get_exact_thermal_quantities(np.linspace(0.0, 1.4, 8))["thermal_avgs"]
    assert np.allclose(curve, TFIM_2X2_THERMAL, rtol=1e-12, atol=1e-12)


def test_xy_circuit_energy_splits_into_zz_and_xx_terms() -> None:
    model = build_hamiltonian("xy", [2, 2], trotter_steps=1)
    assert len(model.hamiltonian_terms_0) == len(model.hamiltonian_terms_1) == 4
    assert all(term.count("Z") == 3 for term in model.hamiltonian_terms_0)
    assert all(term.count("X") == 2 and term.count("Z") == 1 for term in model.hamiltonian_terms_1)


@pytest.fixture
def screen(monkeypatch) -> list[plt.Figure]:
    """The figures that ``plt.show()`` would show."""

    shown: list[plt.Figure] = []
    monkeypatch.setattr(plt, "show", lambda: shown.append(plt.gcf()))
    yield shown
    plt.close("all")


@pytest.mark.parametrize("count", [1, 2, 3])
def test_short_beta_lists_give_curves_and_plots(count: int, screen: list[plt.Figure]) -> None:
    # The fitted line has three parameters: with fewer beta values it is left out.
    model = GaugeModel("tfim", [1, 2], 1)
    betas = [0.0, 0.5, 1.0][:count]
    exact = model.get_exact_thermal_quantities(betas)
    simulated = model.get_approximate_thermal_quantities(betas)
    fitted = count if count == 3 else 0
    assert len(exact["fitted_exact_avgs"]) == len(simulated["fitted_estimated_avgs"]) == fitted
    for curve in (exact, simulated):
        assert curve["thermal_avgs"].shape == curve["variance"].shape == (count,)
        assert curve["free_energy"].shape == curve["entropy"].shape == (count - 1,)
    plot_simulation_results(exact, simulated, quantities=list(PLOT_DATA_MAP))
    assert len(screen[0].axes[0].lines) == (2 if fitted else 0)


def test_a_fit_that_does_not_converge_leaves_out_only_the_fitted_line(screen) -> None:
    curve = GaugeModel("tfim", [1, 2], 1).get_exact_thermal_quantities([0.0, 0.1, 0.2])
    assert curve["fitted_exact_avgs"].size == 0
    assert curve["thermal_avgs"].shape == (3,) and curve["free_energy"].shape == (2,)
    plot_simulation_results(curve, {**curve, "fitted_estimated_avgs": np.array([])})
    assert len(screen[0].axes[0].lines) == 0


@pytest.mark.parametrize("wrong", [-0.5, math.inf, math.nan, True, None, "hot"])
def test_wrong_betas_are_refused(wrong: object) -> None:
    model = GaugeModel("tfim", [1, 2], 1)
    calls = [(model.circuit, wrong)]
    if wrong != math.inf:  # the approximate average stops at beta = 1.4
        calls.append((model.approximate_thermal_average, wrong))
    for curve in (model.get_exact_thermal_quantities, model.get_approximate_thermal_quantities):
        calls.append((curve, [0.0, wrong]))
        with pytest.raises(ValueError, match="beta_values must be a non-empty"):
            curve([])
    for function, value in calls:
        with pytest.raises(ValueError, match=r"beta(_values)? must be finite and non-negative"):
            function(value)


def test_fits_have_the_colour_of_their_data_and_the_figure_is_saved(
    tmp_path, screen: list[plt.Figure]
) -> None:
    model = GaugeModel("tfim", [1, 2], 1)
    exact = model.get_exact_thermal_quantities(np.linspace(0.0, 1.0, 4))
    simulated = {**exact, "fitted_estimated_avgs": exact["fitted_exact_avgs"]}
    path = str(tmp_path / "curves.png")
    assert plot_simulation_results(exact, simulated, filename=path) == path
    assert (tmp_path / "curves.png").stat().st_size > 0
    colours = PLOT_DATA_MAP["thermal_energy"]
    fits = screen[0].axes[0].lines
    assert [line.get_color() for line in fits] == [colours["exact_color"], colours["sim_color"]]
    assert plot_simulation_results(exact, simulated) is None


def test_all_invalid_quantities_are_named() -> None:
    with pytest.raises(ValueError, match=r"\['heat', 'mass'\]"):
        plot_simulation_results({}, {}, quantities=["heat", "mass", "entropy"])


@pytest.mark.parametrize("closed_by_qiskit", [False, True])
def test_circuit_drawing_is_shown_and_saved(
    closed_by_qiskit: bool, tmp_path, monkeypatch, screen: list[plt.Figure]
) -> None:
    if closed_by_qiskit:  # as in Jupyter, to avoid showing the drawing twice
        import qiskit.visualization.circuit.matplotlib as drawer

        monkeypatch.setattr(drawer, "matplotlib_close_if_inline", plt.close)
        monkeypatch.setattr("IPython.display.display", screen.append)
    model = GaugeModel("tfim", [1, 2], 1)
    path = str(tmp_path / "circuit.png")
    assert model.plot_circuit(path, scale=0.4) == path
    assert (tmp_path / "circuit.png").stat().st_size > 0
    assert model.plot_circuit(output="mpl") is None
    assert len(screen) == 2 and all(figure.axes for figure in screen)


def test_circuit_can_be_drawn_in_given_axes() -> None:
    axes = plt.figure().add_subplot()
    assert GaugeModel("tfim", [1, 2], 1).plot_circuit(ax=axes) is None
    assert axes.patches


def test_circuit_drawing_as_text_is_printed(capsys, screen: list[plt.Figure]) -> None:
    assert GaugeModel("tfim", [1, 2], 1).plot_circuit(output="text") is None
    assert "q_0:" in capsys.readouterr().out and not screen


def test_a_single_average_is_simulated_at_beta_1_4_at_most(monkeypatch) -> None:
    model = GaugeModel("tfim", [2, 2], 2)
    energy = [
        float(np.real(Statevector(model.circuit(beta)).expectation_value(model.H_op)))
        for beta in (1.0, 1.4, 1.8)
    ]
    assert energy[1] < energy[0] < energy[2]  # beyond 1.4 the circuit energy rises again
    simulated = []

    def record(betas: np.ndarray) -> dict[str, np.ndarray]:
        simulated.extend(betas)
        return {"thermal_avgs": np.array([-1.0])}

    monkeypatch.setattr(model, "get_approximate_thermal_quantities", record)
    model.approximate_thermal_average(1.0)
    model.approximate_thermal_average(1.8)
    model.approximate_ground_state()
    assert simulated == [1.0, 1.4, 1.4]


@pytest.mark.parametrize("model", ["tfim", "xy"])
def test_invalid_models_steps_and_betas_are_refused(model: str) -> None:
    with pytest.raises(ValueError, match="model must be 'tfim' or 'xy'; received 'ising'"):
        GaugeModel("ising", [1, 2], 1)
    for steps in (0, 1.5):
        with pytest.raises(ValueError, match="trotter_steps must be a positive integer"):
            build_hamiltonian(model, [1, 2], trotter_steps=steps)
    for beta in (math.nan, math.inf, -1.0):
        with pytest.raises(ValueError, match="finite and non-negative"):
            build_hamiltonian(model, [1, 2]).circuit(beta)
