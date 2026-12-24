"""``QuenchedFreeEnergyStudy`` against free energies computed here, bond pattern by bond pattern."""

from __future__ import annotations

from functools import reduce
from itertools import product

import numpy as np
import pytest

from gauge_simulation import TFIMSpec
from gauge_simulation.quenched_classes import QuenchedFreeEnergyStudy

GAMMA, ETA = 0.7, 0.4
SPEC = TFIMSpec.rectangular(2, 2, gamma=GAMMA, eta=ETA)
X, Z = np.array([[0.0, 1.0], [1.0, 0.0]]), np.diag([1.0, -1.0])


def _energies(bond_signs: tuple[int, ...]) -> np.ndarray:
    """Eigenvalues of gamma sum_b s_b Z_u Z_v + eta sum_v X_v."""

    def on_sites(operator, sites):
        return reduce(np.kron, [operator if site in sites else np.eye(2) for site in range(4)])

    bonds = zip(bond_signs, SPEC.lattice.edges, strict=True)
    hamiltonian = sum(GAMMA * sign * on_sites(Z, edge) for sign, edge in bonds)
    return np.linalg.eigvalsh(hamiltonian + ETA * sum(on_sites(X, (site,)) for site in range(4)))


def test_free_energies_agree_with_all_bond_patterns() -> None:
    study = QuenchedFreeEnergyStudy(SPEC, np.linspace(0.0, 1.2, 25), shots_per_basis=1000)
    summary = study.run()["summary"].set_index("beta")
    spectra = np.array([_energies(signs) for signs in product((1, -1), repeat=4)])
    for beta, row in summary[summary.index > 0].iterrows():
        partition = np.exp(-beta * spectra).sum(axis=1)  # one value for each bond pattern
        quenched, annealed = -np.log(partition).mean() / beta, -np.log(partition.mean()) / beta
        assert row["ed_uniform_quenched_free_energy"] == pytest.approx(quenched, abs=1e-10)
        assert row["ed_annealed_free_energy"] == pytest.approx(annealed, abs=1e-10)
        # Integrating the exact energies over this grid gives the same up to its spacing.
        assert row["ed_grid_ti_uniform_quenched_free_energy"] == pytest.approx(quenched, abs=5e-5)

    # The energy of the one-step circuit is exact up to order beta^3.
    error = summary["operational_uniform_quenched_energy"] - summary["ed_uniform_quenched_energy"]
    values = error.to_numpy()
    assert values[0] == pytest.approx(0.0, abs=1e-12)
    assert values[4] / values[2] == pytest.approx(8.0, rel=0.05)  # beta = 0.2 and 0.1


@pytest.mark.parametrize("method, factor", [("simpson", 16.0), ("trapezoid", 4.0)])
def test_half_the_spacing_gives_the_expected_smaller_error(method, factor) -> None:
    study = QuenchedFreeEnergyStudy(SPEC, [0.0, 1.2], integration_method=method)
    table = study.convergence(point_counts=(9, 17, 33))
    assert table["beta_spacing"].tolist() == pytest.approx([0.15, 0.075, 0.0375])
    errors = table["max_abs_log_partition_error_at_beta_max"].to_numpy()
    assert errors[:-1] / errors[1:] == pytest.approx([factor, factor], rel=0.05)
    assert (table["max_abs_log_partition_error_all_beta"] >= errors).all()


@pytest.mark.parametrize(
    "betas, points, message",
    [([0.0], (5,), "beta_max must be positive"), ([0.0, 1.0], (5, 1), "at least two")],
)
def test_a_grid_without_an_interval_is_refused(betas, points, message) -> None:
    with pytest.raises(ValueError, match=message):
        QuenchedFreeEnergyStudy(SPEC, betas).convergence(point_counts=points)
