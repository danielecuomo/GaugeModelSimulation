"""Class tables, free energies and protocol values in special cases: few shots, bad input."""

from __future__ import annotations

import math
import warnings

import numpy as np
import pandas as pd
import pytest

from gauge_simulation import ITEProtocol, TFIMSpec
from gauge_simulation.backends import (
    probability_diagnostics,
    probability_sweep,
    sampled_conditioned_energies,
)
from gauge_simulation.circuits import (
    CircuitBundle,
    add_final_measurements,
    build_tfim_circuit,
)
from gauge_simulation.execution import decode_counts
from gauge_simulation.executors import aggregate_counts
from gauge_simulation.executors.base import canonical_counts
from gauge_simulation.measurements import conditioned_energy_from_counts
from gauge_simulation.mitigation import (
    ReadoutCalibration,
    ReadoutErrors,
    ReadoutMitigator,
    calibration_flip_correlations,
)
from gauge_simulation.models import pauli_term_matrix
from gauge_simulation.planted import native_energy
from gauge_simulation.quenched_classes.analysis import class_study
from gauge_simulation.quenched_classes.operational import (
    all_one_step_kraus,
    certify_kraus_map,
    operational_class_energy_sweep,
)
from gauge_simulation.quenched_classes.studies import QuenchedFreeEnergyStudy
from gauge_simulation.simulation import clean_thermodynamics
from gauge_simulation.thermodynamics import (
    branch_thermodynamics,
    class_prior_from_random_bonds,
    exact_class_thermodynamics,
    quenched_free_energy_summary,
    reconstruction_table,
)

SPEC = TFIMSpec.rectangular(2, 2)  # 8 terms, so 8 record bits; classes 0 (+) and 1 (-)
PLUS, MINUS = "00000000", "00000001"  # records: all signs +1; the first bond negative


@pytest.fixture(scope="module")
def bundle() -> CircuitBundle:
    return build_tfim_circuit(SPEC, ITEProtocol(beta=0.75))


# ------------------------------------------------------------------- counts
def test_record_columns_count_records_and_not_system_outcomes(bundle: CircuitBundle) -> None:
    decoded = decode_counts(bundle, {"0000" + PLUS: 3, "1111" + PLUS: 5, "0000" + MINUS: 2})
    assert decoded["summary"]["unique_records"] == 2
    assert decoded["classes"]["observed_records"].tolist() == [1, 1]
    assert decoded["classes"]["count"].tolist() == [8, 2]
    assert len(decoded["branches"]) == 3  # one row per outcome, as before


@pytest.mark.parametrize(
    ("counts", "message"),
    [
        ({PLUS: -1, MINUS: 3}, "non-negative integers"),
        ({PLUS: 1.5}, "non-negative integers"),
        ({PLUS: 3, MINUS: True}, "non-negative integers"),
        ({PLUS: 3, MINUS: None}, "non-negative integers"),
        ({PLUS: math.inf}, "non-negative integers"),
        ({PLUS: math.nan}, "non-negative integers"),
        ({PLUS[1:]: 4}, "has 7 bits"),
        ({"0" + PLUS: 4}, "has 9 bits"),
        ({"00000" + PLUS: 4}, "has 13 bits"),
        ({"0x1000": 4}, "has 13 bits"),
    ],
)
def test_invalid_counts_are_refused(bundle: CircuitBundle, counts: dict, message: str) -> None:
    with pytest.raises(ValueError, match=message):
        decode_counts(bundle, counts)


@pytest.mark.parametrize("wrong", [-1, 1.5, True, None, math.nan, "3"])
def test_every_reader_of_counts_refuses_what_is_no_number_of_shots(bundle, wrong) -> None:
    counts, right, qubits = {PLUS: 5, MINUS: wrong}, {PLUS: 5}, range(len(PLUS))
    measured = add_final_measurements(bundle, "ancilla")
    for read in (
        lambda: canonical_counts(counts, measured),
        lambda: aggregate_counts([right, counts]),
        lambda: ReadoutCalibration.from_counts(right, counts, qubits),
        lambda: ReadoutCalibration.from_counts(counts, right, qubits),
        lambda: calibration_flip_correlations(right, counts, qubits),
    ):
        with pytest.raises(ValueError, match="must be non-negative integers"):
            read()


def test_mitigation_takes_probabilities_but_no_negative_ones(bundle: CircuitBundle) -> None:
    qubits = range(bundle.circuit.num_qubits)
    errors = ReadoutErrors({q: 0.01 for q in qubits}, {q: 0.02 for q in qubits})
    mitigator = ReadoutMitigator(bundle, errors)
    signs, weights = mitigator.signs({PLUS: 0.75, MINUS: 0.25, "1" * 8: 0.0}, "ancilla")
    assert weights.tolist() == [0.75, 0.25] and len(signs) == 2
    for wrong in (-0.25, math.nan, math.inf):
        with pytest.raises(ValueError, match="finite and non-negative"):
            mitigator.signs({PLUS: 1.0, MINUS: wrong}, "ancilla")


def test_hexadecimal_keys_can_leave_out_leading_zeros(bundle: CircuitBundle) -> None:
    decoded = decode_counts(bundle, {"0x0": 3, "0x1": 2, "0xf01": 1})
    assert decoded["classes"]["count"].tolist() == [3, 3]
    assert decoded["summary"]["unique_records"] == 2


# ------------------------------------------------------------------ classes
def test_a_class_measured_in_one_basis_only_is_named(bundle: CircuitBundle) -> None:
    z_counts = {"0000" + PLUS: 6, "0000" + MINUS: 2}
    with pytest.warns(RuntimeWarning, match=r"one of the two bases for the classes \[1\]"):
        result = conditioned_energy_from_counts(bundle, z_counts, {"0000" + PLUS: 8})
    assert result["classes_in_one_basis"] == [1]
    table = result["class_energies"]
    assert table["shots_x_energy"].tolist() == [8, 0]
    assert table["probability"].tolist() == [0.875, 0.125]
    assert math.isnan(table["energy_estimate"][1]) and table["zz_energy"][1] == math.pi / 2
    # class 0 has energy 2 pi; of class 1 only the ZZ part, pi / 2, was measured
    expected = 0.875 * 2 * math.pi + 0.125 * math.pi / 2
    assert result["class_reconstructed_energy"] == pytest.approx(expected, rel=1e-14)

    complete = conditioned_energy_from_counts(bundle, z_counts, z_counts)
    assert complete["classes_in_one_basis"] == []


def test_ideal_samples_give_zero_shots_and_not_a_missing_number() -> None:
    joint = pd.DataFrame(
        {
            "class_id": [0, 1],
            "cycle_fluxes": [(1,), (-1,)],
            "flux_label": ["+", "-"],
            "probability": [0.5, 0.5],
            "energy_sample": [-1.0, 1.0],
        }
    )
    sampled = sampled_conditioned_energies({"z_joint": joint, "x_joint": joint[:1]}, shots=50)
    shots = sampled["class_energies"]["shots_x_energy"]
    assert shots.tolist() == [50, 0] and shots.dtype.kind == "i"


def test_a_class_without_shots_counts_in_the_distances() -> None:
    exact = exact_class_thermodynamics(SPEC, [0.0, 0.75])
    lost = exact.loc[(exact["beta"] == 0.75) & (exact["class_id"] == 1), "annealed_class_weight"]
    only_class_0 = pd.DataFrame(
        {"beta": [0.75], "class_id": [0], "flux_label": ["+"], "probability": [1.0]}
    )
    table, distances = probability_diagnostics(exact, only_class_0)
    assert table["class_id"].tolist() == [0, 1] and table["probability"].tolist() == [1.0, 0.0]
    assert distances["total_variation_to_annealed"].tolist() == pytest.approx(lost.tolist())
    assert distances["total_variation_to_uniform"].tolist() == [0.5]
    with pytest.raises(ValueError, match=r"no row for these \(beta, class_id\): \[\(0.5, 0\)\]"):
        probability_diagnostics(exact, only_class_0.assign(beta=0.5))


def test_reconstruction_has_no_circuit_energy_without_circuit_data() -> None:
    exact = exact_class_thermodynamics(SPEC, [0.5, 0.75])
    circuit = pd.DataFrame({"beta": [0.75], "class_id": [0], "probability": [1.0]})
    table = reconstruction_table(exact, circuit)
    weighted = table[table["estimator_id"] == "ed_circuit_weighted"]
    assert weighted["beta"].tolist() == [0.75]
    assert weighted["energy"].tolist() == [
        exact.loc[(exact["beta"] == 0.75) & (exact["class_id"] == 0), "thermal_energy"].item()
    ]


# ------------------------------------------------------------- free energies
def test_a_missing_energy_error_stays_missing_and_never_becomes_zero() -> None:
    betas = [0.0, 0.25, 0.5]
    exact = exact_class_thermodynamics(SPEC, betas)
    energies = operational_class_energy_sweep(SPEC, betas, shots_per_basis=100)
    prior = class_prior_from_random_bonds(SPEC)

    def errors(table: pd.DataFrame) -> list[float]:
        summary = quenched_free_energy_summary(
            exact, table, prior, dimension=16, method="trapezoid"
        )["summary"]
        return summary["operational_ti_uniform_quenched_free_energy_stderr"].tolist()[1:]

    complete = errors(energies)
    assert 0 < complete[0] < complete[1]
    last = (energies["beta"] == 0.5) & (energies["class_id"] == 1)
    incomplete = energies.assign(energy_stderr=energies["energy_stderr"].mask(last))
    assert errors(incomplete)[0] == complete[0]  # does not use the energy at beta = 0.5
    assert math.isnan(errors(incomplete)[1])
    assert np.isnan(errors(energies.drop(columns="energy_stderr"))).all()
    with pytest.raises(ValueError, match=r"no energies of the classes \[1\]"):
        errors(energies[energies["class_id"] == 0])


@pytest.mark.parametrize("method", ["trapezoid", "simpson"])
def test_an_energy_missing_later_keeps_the_free_energies_before_it(method) -> None:
    betas = [0.0, 0.25, 0.5, 0.75]
    energies = operational_class_energy_sweep(SPEC, betas, shots_per_basis=100)
    prior = class_prior_from_random_bonds(SPEC)

    def tables(count: int, missing: float | None = None) -> dict[str, pd.DataFrame]:
        grid = betas[:count]
        table = energies[energies["beta"].isin(grid)]
        lost = (table["beta"] == missing) & (table["class_id"] == 1)  # no X shots, for example
        estimates = table[["energy_estimate", "energy_stderr"]].mask(lost)
        return quenched_free_energy_summary(
            exact_class_thermodynamics(SPEC, grid),
            table.assign(**estimates),
            prior,
            dimension=16,
            method=method,
        )

    before, after = tables(2), tables(4, missing=0.5)
    known = after["operational_log_partitions"]
    unknown = (known["class_id"] == 1) & (known["beta"] >= 0.5)
    results = [
        "integrated_energy",
        "log_partition_reconstructed",
        "log_partition_stderr",
        "free_energy_reconstructed",
        "free_energy_stderr",
    ]
    assert known.loc[unknown, results].isna().all(axis=None) and unknown.sum() == 2
    pd.testing.assert_frame_equal(
        known[known["beta"] <= 0.25], before["operational_log_partitions"]
    )
    complete = tables(4)["operational_log_partitions"]
    pd.testing.assert_frame_equal(known[~unknown], complete[~unknown])
    assert complete[results[:3]].notna().all(axis=None)
    pd.testing.assert_frame_equal(
        after["summary"][:2].reset_index(drop=True), before["summary"], check_exact=False
    )


def test_a_class_of_weight_zero_does_not_make_the_average_unknown() -> None:
    betas = [0.0, 0.25, 0.5]
    exact = exact_class_thermodynamics(SPEC, betas)
    energies = operational_class_energy_sweep(SPEC, betas, shots_per_basis=100)
    unknown = energies["class_id"] == 1
    energies = energies.assign(energy_stderr=energies["energy_stderr"].mask(unknown))
    only_class_0 = class_prior_from_random_bonds(SPEC, p_negative=0.0)
    assert only_class_0["quenched_class_weight"].tolist() == [1.0, 0.0]
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # log(0)
        tables = quenched_free_energy_summary(
            exact, energies, only_class_0, dimension=16, method="trapezoid"
        )
    summary, classes = tables["summary"], tables["class_reconstruction"]
    clean = classes[classes["class_id"] == 0]
    assert len(classes) == 2 * len(betas)
    assert summary["operational_uniform_quenched_energy_stderr"].tolist() == pytest.approx(
        clean["energy_stderr"].tolist()
    )
    assert (summary["operational_ti_uniform_quenched_free_energy_stderr"][1:] > 0).all()


@pytest.mark.parametrize("function", [exact_class_thermodynamics, operational_class_energy_sweep])
@pytest.mark.parametrize("betas", [[0.5, 0.5], [0.3, 0.1 + 0.2, 0.5]])
def test_repeated_beta_values_are_refused_where_tables_are_normalised(function, betas) -> None:
    with pytest.raises(ValueError, match="must not contain duplicates"):
        function(SPEC, betas)


def test_studies_with_equal_beta_values_are_equal_and_hashable() -> None:
    study = QuenchedFreeEnergyStudy(SPEC, np.linspace(0.0, 1.0, 5))
    same = QuenchedFreeEnergyStudy(SPEC, [0.0, 0.25, 0.5, 0.75, 1.0])
    assert study == same and hash(study) == hash(same)
    assert study != QuenchedFreeEnergyStudy(SPEC, [0.0, 1.0])


# ----------------------------------------------------------- invalid values
@pytest.mark.parametrize("beta", [math.nan, math.inf, -0.5, True, None])
def test_beta_must_be_finite_and_non_negative(beta: object) -> None:
    for call in (
        lambda: branch_thermodynamics(SPEC, (1,) * 4, (1,) * 4, beta),
        lambda: certify_kraus_map(SPEC, beta, all_one_step_kraus(SPEC, 0.5), "one step"),
        lambda: class_study([0.0, beta]),
        lambda: class_study([0.0, 0.5], selected_beta=beta),
        lambda: probability_sweep(SPEC, [beta]),
        lambda: ITEProtocol(beta=beta),
        lambda: native_energy(SPEC, beta),
        lambda: clean_thermodynamics(SPEC, [0.0, beta]),
        lambda: exact_class_thermodynamics(SPEC, [0.0, beta]),
        lambda: QuenchedFreeEnergyStudy(SPEC, [0.0, beta]),
    ):
        with pytest.raises(ValueError, match="finite and non-negative"):
            call()


@pytest.mark.parametrize("steps", [0, 1.5, 2.0, True, "2"])
def test_steps_must_be_a_positive_integer(steps: object) -> None:
    with pytest.raises(ValueError, match="steps must be a positive integer"):
        ITEProtocol(beta=0.5, steps=steps)


def test_protocols_store_plain_values() -> None:
    protocol = ITEProtocol(
        beta=np.float64(0.5), steps=np.int64(2), input_mode="basis", basis_bits=[0, np.int64(1)]
    )
    assert protocol == ITEProtocol(0.5, 2, input_mode="basis", basis_bits=(0, 1))
    assert hash(protocol) == hash(ITEProtocol(0.5, 2, input_mode="basis", basis_bits=(0, 1)))
    assert type(protocol.beta) is float and type(protocol.steps) is int


def test_the_cached_term_matrix_cannot_be_changed() -> None:
    matrix = pauli_term_matrix("X", (0,), 2)
    with pytest.raises(ValueError, match="read-only"):
        matrix *= 0
    assert pauli_term_matrix("X", (0,), 2)[0, 1] == 1
