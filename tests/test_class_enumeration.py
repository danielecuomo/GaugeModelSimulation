"""Class tables that are built directly from the lattice, against a full list of bond patterns."""

from __future__ import annotations

from collections import Counter, defaultdict
from functools import partial
from itertools import product
from math import cosh, log, prod
from pathlib import Path
import warnings

import numpy as np
import pandas as pd
import pytest

from gauge_simulation import TFIMSpec, clean_spectrum
from gauge_simulation.quenched_classes import operational_class_energy_sweep
from gauge_simulation.thermodynamics import (
    branch_spectrum,
    class_prior_from_random_bonds,
    class_representatives,
    exact_class_thermodynamics,
    within_class_invariance_report,
)
from gauge_simulation.topology import GraphLattice, RectangularLattice, honeycomb_patch

LATTICES = {
    "chain": RectangularLattice(1, 5),
    "2x3": RectangularLattice(2, 3),
    "3x3": RectangularLattice(3, 3),
    "two hexagons": honeycomb_patch("row2"),
    # Bonds in an order in which the first ones do not form a tree.
    "graph": GraphLattice(5, [(3, 4), (0, 1), (2, 1), (0, 2), (1, 3), (0, 4), (2, 4)]),
}


def _spec(lattice, seed: int = 3) -> TFIMSpec:
    rng = np.random.default_rng(seed)
    return TFIMSpec(
        lattice=lattice,
        gamma=tuple(rng.uniform(0.3, 1.5, lattice.num_edges)),
        eta=tuple(rng.uniform(0.3, 1.5, lattice.num_vertices)),
        compiled_bond_signs=tuple(rng.choice([1, -1], lattice.num_edges).tolist()),
    )


@pytest.mark.parametrize("name", LATTICES)
def test_representatives_are_the_first_pattern_of_every_class(name) -> None:
    lattice = LATTICES[name]
    first: dict[int, tuple[int, ...]] = {}
    size: Counter[int] = Counter()
    for bonds in product((1, -1), repeat=lattice.num_edges):
        class_id = lattice.class_id(bonds)
        first.setdefault(class_id, bonds)
        size[class_id] += 1

    table = class_representatives(_spec(lattice))
    assert table["class_id"].tolist() == list(range(lattice.num_classes)) == sorted(first)
    for row in table.itertuples():
        assert row.representative_bond_signs == first[row.class_id]
        assert row.bond_multiplicity == size[row.class_id]
        assert row.full_sign_multiplicity == size[row.class_id] * 2**lattice.num_vertices
        assert row.cycle_fluxes == lattice.class_fluxes(row.class_id)
        assert lattice.class_id(row.representative_bond_signs) == row.class_id


@pytest.mark.parametrize("p_negative", [0.0, 0.13, 0.5, 1.0])
@pytest.mark.parametrize("name", LATTICES)
def test_prior_of_random_bonds_is_the_sum_over_all_patterns(name, p_negative) -> None:
    lattice = LATTICES[name]
    expected: defaultdict[int, float] = defaultdict(float)
    for bonds in product((1, -1), repeat=lattice.num_edges):
        expected[lattice.class_id(bonds)] += prod(
            p_negative if sign == -1 else 1 - p_negative for sign in bonds
        )
    table = class_prior_from_random_bonds(_spec(lattice), p_negative)
    assert table["class_id"].tolist() == sorted(expected)
    assert table["quenched_class_weight"].to_numpy() == pytest.approx(
        [expected[class_id] for class_id in table["class_id"]], abs=1e-14
    )


def test_class_probabilities_check_their_input() -> None:
    lattice = LATTICES["2x3"]
    with pytest.raises(ValueError, match="Expected 7 average signs"):
        lattice.class_probabilities([0.5] * 6)
    for class_id in (-1, 4):
        with pytest.raises(ValueError, match=f"The 4 classes start at 0; received {class_id}"):
            lattice.class_fluxes(class_id)
    with pytest.raises(ValueError, match=r"2\^25 classes exceed the limit"):
        RectangularLattice(6, 6).class_probabilities([0.5] * 60)


@pytest.mark.parametrize("wrong", [2.0, -1.0 - 1e-15, float("nan"), float("inf"), None])
def test_an_average_sign_must_lie_between_minus_one_and_one(wrong) -> None:
    ring = RectangularLattice(2, 2)
    with pytest.raises(ValueError, match=r"Average signs must lie in \[-1, 1\]; got \[[^,]+\]"):
        ring.class_probabilities([1, wrong, 1, 1])
    assert ring.class_probabilities([1, 1, 1, 1]).tolist() == [1.0, 0.0]
    assert ring.class_probabilities([1, -1, 1, 1]).tolist() == [0.0, 1.0]
    assert ring.class_probabilities([-1, -1, 1, 0]).tolist() == [0.5, 0.5]


@pytest.mark.parametrize("name", ["chain", "2x3", "graph"])
def test_spectrum_in_two_blocks_is_the_spectrum_of_the_full_matrix(name) -> None:
    spec = _spec(LATTICES[name])
    rng = np.random.default_rng(5)
    bonds = rng.choice([1, -1], spec.num_bond_terms).tolist()
    fields = rng.choice([1, -1], spec.num_system_qubits).tolist()
    full = np.linalg.eigvalsh(spec.branch_hamiltonian(bonds, fields))
    assert branch_spectrum(spec, bonds, fields) == pytest.approx(full, abs=1e-12)
    clean = np.linalg.eigvalsh(spec.clean_hamiltonian())
    assert clean_spectrum(spec) == pytest.approx(clean, abs=1e-12)


def test_exact_thermodynamics_beyond_16_bonds() -> None:
    # A ring of 8 spins with next-nearest neighbours and one diagonal: 17 bonds, 2**10 classes.
    # Without fields, the sum of exp(-beta H) over all signs is 4**8 * prod_b 2 cosh(beta gamma_b).
    ring = [(k, (k + step) % 8) for step in (1, 2) for k in range(8)] + [(0, 4)]
    gamma = tuple(np.linspace(0.4, 1.2, 17))
    spec = TFIMSpec(
        GraphLattice(8, ring), gamma=gamma, eta=(0.0,) * 8, compiled_bond_signs=(1,) * 17
    )
    table = exact_class_thermodynamics(spec, [0.9])
    assert len(table) == 2**10
    assert table["bond_multiplicity"].sum() == 2**17
    log_terms = np.log(table["full_sign_multiplicity"]) + table["log_partition_function"]
    expected = 16 * log(2) + sum(log(2 * cosh(0.9 * value)) for value in gamma)
    assert np.logaddexp.reduce(log_terms) == pytest.approx(expected, abs=1e-10)
    assert class_prior_from_random_bonds(spec)["quenched_class_weight"].tolist() == [2**-10] * 2**10


def test_the_number_of_sign_patterns_is_exact_for_long_chains() -> None:
    for spins in (31, 32, 33, 80):
        table = class_representatives(TFIMSpec.rectangular(1, spins))
        assert table["bond_multiplicity"].tolist() == [2 ** (spins - 1)]
        assert table["full_sign_multiplicity"].tolist() == [2 ** (2 * spins - 1)]


def test_dense_spectra_have_a_limit_on_the_spins() -> None:
    spec = TFIMSpec.rectangular(1, 13)
    for table, beta in (
        (within_class_invariance_report, 1.0),
        (exact_class_thermodynamics, [1.0]),
        (operational_class_energy_sweep, [1.0]),
    ):
        with pytest.raises(ValueError, match="limited to 12 system qubits; received 13"):
            table(spec, beta)


def test_class_enumeration_has_a_limit_on_the_classes() -> None:
    spec = _spec(LATTICES["3x3"])
    for table in (class_representatives, partial(exact_class_thermodynamics, beta_values=[1.0])):
        with pytest.raises(ValueError, match="limited to 8 classes; this lattice has 16"):
            table(spec, max_classes=8)


@pytest.mark.parametrize(
    "former",
    [class_representatives, lambda spec, limit: class_representatives(spec, max_bonds=limit)],
    ids=["positional", "keyword"],
)
def test_the_former_limit_on_the_bonds_still_works_with_a_warning(former) -> None:
    spec = _spec(LATTICES["3x3"])  # 12 bonds, 16 classes
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # nothing in the package uses the old limit
        table = class_representatives(spec)
        exact_class_thermodynamics(spec, [1.0])
    with pytest.warns(DeprecationWarning, match="use max_classes") as caught:
        pd.testing.assert_frame_equal(former(spec, 12), table)
    assert [Path(warning.filename).name for warning in caught] == [Path(__file__).name]
    with pytest.warns(DeprecationWarning), pytest.raises(ValueError, match="to 11 bonds; .* 12"):
        former(spec, 11)

    large = TFIMSpec.rectangular(3, 4, boundary="periodic")  # 24 bonds, 8192 classes
    with pytest.raises(ValueError, match="limited to 4096 classes; this lattice has 8192"):
        class_representatives(large)
    with pytest.warns(DeprecationWarning):
        assert len(former(large, 24)) == 8192


def test_both_limits_on_the_class_enumeration_count_if_both_are_given() -> None:
    with pytest.warns(DeprecationWarning), pytest.raises(ValueError, match="limited to 8 classes"):
        class_representatives(_spec(LATTICES["3x3"]), 12, max_classes=8)
