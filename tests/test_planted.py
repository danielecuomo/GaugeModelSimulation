"""Planted one-step model: closed forms, Bernoulli class law, PlantedExecutor."""

from __future__ import annotations

from itertools import product
from math import log, pi

import numpy as np
import pytest
from qiskit_aer import AerSimulator

from gauge_simulation.ancilla_resolved import ITEProtocol, PlantedExecutor, TFIMSpec
from gauge_simulation.ancilla_resolved.backends import (
    exact_class_probabilities,
    exact_conditioned_energies,
    exact_probability_dict,
    sampled_counts,
)
from gauge_simulation.ancilla_resolved.circuits import build_tfim_circuit
from gauge_simulation.ancilla_resolved.circuits.primitive import ite_angle
from gauge_simulation.ancilla_resolved.execution import decode_counts
from gauge_simulation.ancilla_resolved.measurements import (
    conditioned_energy_from_counts,
    cycle_fluxes_from_counts,
    direct_energy_from_counts,
    displayed_bits_little_endian,
    term_correlators_from_counts,
)
from gauge_simulation.ancilla_resolved.models import pauli_term_matrix
from gauge_simulation.ancilla_resolved.planted import (
    cycle_flux_expectations,
    native_class_probabilities,
    native_energy,
    nishimori_beta,
    nishimori_probability,
    per_term_predictions,
    planted_comparison,
    sample_planted_bits,
)
from gauge_simulation.ancilla_resolved.thermodynamics import class_prior_from_random_bonds
from gauge_simulation.ancilla_resolved.topology import honeycomb_patch

MIXED_2X2 = dict(gamma=[0.4, 0.7, 1.0, 0.2], eta=0.6, compiled_bond_signs=(1, -1, -1, 1))


def _brute_force(spec: TFIMSpec, beta: float, mapping: str) -> dict[str, np.ndarray]:
    """Exact statistics from K_s = K_{m-1} ... K_0 (spec order) and rho_0 = 1 / 2^n."""

    n, m = spec.num_system_qubits, spec.num_terms
    dim = 2**n
    h1 = np.array([[1.0, 1.0], [1.0, -1.0]]) / np.sqrt(2)
    hadamard = np.array([[1.0]])
    for _ in range(n):
        hadamard = np.kron(hadamard, h1)
    factors = []
    for term in spec.terms:
        theta = ite_angle(beta, 1, term.signed_coefficient, mapping)
        pauli = pauli_term_matrix(term.kind, term.sites, n)
        factors.append(
            {s: (np.cos(theta) * np.eye(dim) + s * np.sin(theta) * pauli) / np.sqrt(2) for s in (1, -1)}
        )
    z = 1 - 2 * ((np.arange(dim)[:, None] >> np.arange(n)[None, :]) & 1)
    record_mean = np.zeros(m)
    correlator = np.zeros(m)
    flux = np.zeros(spec.lattice.cycle_rank)
    classes = np.zeros(spec.lattice.num_classes)
    total = 0.0
    for signs in product((1, -1), repeat=m):
        kraus = np.eye(dim)
        for j, s in enumerate(signs):
            kraus = factors[j][s] @ kraus
        rho = kraus @ kraus.conj().T / dim
        probability = float(np.real(np.trace(rho)))
        total += probability
        record_mean += probability * np.array(signs)
        pz = np.real(np.diag(rho))
        px = np.real(np.diag(hadamard @ rho @ hadamard))
        for j, term in enumerate(spec.terms):
            if term.kind == "ZZ":
                u, v = term.sites
                correlator[j] += signs[j] * np.sum(pz * z[:, u] * z[:, v])
            else:
                correlator[j] += signs[j] * np.sum(px * z[:, term.sites[0]])
        effective = np.array(signs[: spec.num_bond_terms]) * np.array(spec.compiled_bond_signs)
        flux += probability * np.array(spec.lattice.cycle_fluxes(effective))
        classes[spec.lattice.class_id(effective)] += probability
    energy = sum(term.signed_coefficient * c for term, c in zip(spec.terms, correlator))
    return {
        "total": total,
        "record_mean": record_mean,
        "correlator": correlator,
        "flux": flux,
        "classes": classes,
        "energy": energy,
    }


@pytest.mark.parametrize(
    "spec",
    [
        TFIMSpec.rectangular(1, 2),
        TFIMSpec.rectangular(1, 3, gamma=[0.3, -0.9], eta=[0.2, 0.5, 1.1], compiled_bond_signs=[1, -1]),
        TFIMSpec.rectangular(2, 2, **MIXED_2X2),
    ],
    ids=["1x2", "1x3-mixed", "2x2-mixed"],
)
@pytest.mark.parametrize("beta", [0.0, 0.7, 1.4])
@pytest.mark.parametrize("mapping", ["exact_kraus", "linear"])
def test_closed_forms_match_brute_force_kraus(spec, beta, mapping) -> None:
    exact = _brute_force(spec, beta, mapping)
    assert exact["total"] == pytest.approx(1.0, abs=1e-12)
    np.testing.assert_allclose(exact["record_mean"], 0.0, atol=1e-12)
    table = per_term_predictions(spec, beta, mapping)
    np.testing.assert_allclose(table["expected"], exact["correlator"], atol=1e-12)
    np.testing.assert_allclose(table["record_mean"], 0.0)
    assert table["energy_contribution"].sum() == pytest.approx(exact["energy"], abs=1e-12)
    assert native_energy(spec, beta, mapping) == pytest.approx(exact["energy"], abs=1e-12)
    np.testing.assert_allclose(cycle_flux_expectations(spec, beta, mapping), exact["flux"], atol=1e-12)
    classes = native_class_probabilities(spec, beta, mapping)
    np.testing.assert_allclose(classes["probability"], exact["classes"], atol=1e-12)
    assert list(classes["class_id"]) == list(range(spec.lattice.num_classes))


@pytest.mark.slow
def test_closed_forms_match_brute_force_on_a_mixed_hexagon() -> None:
    """A six-cycle at large beta, with non-uniform couplings and compiled signs.

    About 50k dense 64x64 products: 2.5 s on an idle machine, minutes when the
    BLAS threads compete with other jobs, hence ``slow``.
    """

    spec = TFIMSpec.from_lattice(
        honeycomb_patch("hexagon"),
        gamma=[0.3, 0.9, 0.5, 1.1, 0.7, 0.2],
        eta=[0.4, 0.8, 0.6, 1.0, 0.3, 0.5],
        compiled_bond_signs=[1, -1, 1, 1, -1, -1],
    )
    test_closed_forms_match_brute_force_kraus(spec, 1.5, "exact_kraus")


def test_exact_kraus_closed_forms_in_terms_of_tanh() -> None:
    spec = TFIMSpec.rectangular(2, 3, gamma=np.linspace(0.3, 1.2, 7), eta=np.linspace(0.9, 0.2, 6),
                                compiled_bond_signs=(1, -1, 1, 1, -1, -1, 1))
    beta = 0.83
    table = per_term_predictions(spec, beta)
    c = table["signed_coefficient"].to_numpy()
    np.testing.assert_allclose(table["sin2theta"], -np.tanh(beta * c), atol=1e-14)
    np.testing.assert_allclose(table["cos2theta"], 1 / np.cosh(beta * c), atol=1e-14)
    gamma, eta = np.array(spec.gamma), np.array(spec.eta)
    expected = -sum(
        g * np.tanh(beta * g) / (np.cosh(beta * eta[u]) * np.cosh(beta * eta[v]))
        for g, (u, v) in zip(gamma, spec.lattice.edges)
    ) - np.sum(eta * np.tanh(beta * eta))
    assert native_energy(spec, beta) == pytest.approx(expected, abs=1e-13)
    fluxes = cycle_flux_expectations(spec, beta)
    for k, cycle in enumerate(spec.lattice.cycle_basis):
        assert fluxes[k] == pytest.approx(np.prod(-np.tanh(beta * gamma[list(cycle)])), abs=1e-14)


def test_hexagon_reference_energy() -> None:
    hexagon = TFIMSpec.from_lattice(honeycomb_patch("hexagon"))
    t, ch = np.tanh(pi / 4), np.cosh(pi / 4)
    assert native_energy(hexagon, 1.0) == pytest.approx(-6 * (pi / 4) * t * (1 / ch**2 + 1), abs=1e-12)
    assert native_energy(hexagon, 1.0) == pytest.approx(-4.851657001523521, abs=1e-12)
    assert cycle_flux_expectations(hexagon, 1.5)[0] == pytest.approx(np.tanh(1.5 * pi / 4) ** 6)


def _record_law_classes(spec: TFIMSpec, beta: float) -> np.ndarray:
    """Class law of P(s_B) = 2^-n sum_z prod_b (1 + s_b z_u z_v t_b) / 2 (enumeration)."""

    n, n_bonds = spec.num_system_qubits, spec.num_bond_terms
    t = per_term_predictions(spec, beta)["sin2theta"].to_numpy()[:n_bonds]
    u = np.array([edge[0] for edge in spec.lattice.edges])
    v = np.array([edge[1] for edge in spec.lattice.edges])
    z = 1 - 2 * ((np.arange(2**n)[:, None] >> np.arange(n)[None, :]) & 1)
    zz = z[:, u] * z[:, v]
    classes = np.zeros(spec.lattice.num_classes)
    for bonds in product((1, -1), repeat=n_bonds):
        probability = np.mean(np.prod((1 + np.array(bonds) * zz * t) / 2, axis=1))
        effective = np.array(bonds) * np.array(spec.compiled_bond_signs)
        classes[spec.lattice.class_id(effective)] += probability
    return classes


@pytest.mark.parametrize(
    "spec",
    [
        TFIMSpec.rectangular(2, 2),
        TFIMSpec.rectangular(2, 3, compiled_bond_signs=(1, -1, 1, -1, 1, 1, -1)),
        TFIMSpec.from_lattice(honeycomb_patch("hexagon")),
        TFIMSpec.from_graph(6, TFIMSpec.rectangular(2, 3).lattice.edges, gamma=0.5),
    ],
    ids=["2x2", "2x3-mixed", "hexagon", "2x3-fundamental-basis"],
)
@pytest.mark.parametrize("beta", [0.4, 1.3])
def test_native_class_weights_are_bernoulli_on_the_nishimori_line(spec, beta) -> None:
    bernoulli = native_class_probabilities(spec, beta)["probability"].to_numpy()
    np.testing.assert_allclose(bernoulli, _record_law_classes(spec, beta), atol=1e-13)
    gamma = spec.gamma[0]
    prior = class_prior_from_random_bonds(spec, p_negative=nishimori_probability(beta, gamma))
    np.testing.assert_allclose(bernoulli, prior["quenched_class_weight"].to_numpy(), atol=1e-13)
    assert bernoulli.sum() == pytest.approx(1.0, abs=1e-13)


def test_class_law_with_non_uniform_couplings() -> None:
    spec = TFIMSpec.rectangular(2, 3, gamma=np.linspace(0.2, 1.4, 7), eta=0.3,
                                compiled_bond_signs=(-1, 1, 1, -1, 1, -1, 1))
    for beta in (0.25, 1.1):
        np.testing.assert_allclose(
            native_class_probabilities(spec, beta)["probability"],
            _record_law_classes(spec, beta),
            atol=1e-13,
        )


def test_nishimori_helpers() -> None:
    assert nishimori_probability(log(2), 1.0) == pytest.approx(0.8)
    assert nishimori_probability(1.0, -0.5) == pytest.approx((1 + np.tanh(0.5)) / 2)
    assert nishimori_beta(0.8) == pytest.approx(log(2))
    assert nishimori_beta(0.8, coupling=pi / 4) == pytest.approx(log(2) / (pi / 4))
    assert nishimori_beta(0.5) == 0.0 and nishimori_beta(1.0) == float("inf")
    assert nishimori_beta(nishimori_probability(0.37, 1.7), 1.7) == pytest.approx(0.37)
    with pytest.raises(ValueError, match="0.5, 1"):
        nishimori_beta(0.3)


@pytest.mark.parametrize(
    ("spec", "mapping"),
    [
        (TFIMSpec.rectangular(1, 2), "exact_kraus"),
        (TFIMSpec.rectangular(1, 2), "linear"),
        (TFIMSpec.rectangular(1, 3, gamma=[0.3, -0.9], eta=[0.2, 0.5, 1.1], compiled_bond_signs=[1, -1]),
         "exact_kraus"),
        (TFIMSpec.rectangular(2, 2), "exact_kraus"),
    ],
    ids=["1x2", "1x2-linear", "1x3-mixed", "2x2"],
)
def test_native_energy_matches_aer_exact_direct_energy(spec, mapping) -> None:
    bundle = build_tfim_circuit(spec, ITEProtocol(beta=1.0, angle_mapping=mapping))
    exact = exact_conditioned_energies(bundle)
    assert native_energy(spec, 1.0, mapping) == pytest.approx(
        exact["direct_unconditioned_energy"], abs=1e-9
    )


def test_planted_sampler_moments_match_closed_forms() -> None:
    rng = np.random.default_rng(123)
    for spec, beta in ((TFIMSpec.rectangular(2, 2, **MIXED_2X2), 0.9),
                       (TFIMSpec.from_lattice(honeycomb_patch("hexagon")), 1.5)):
        shots = 200_000
        record_z, system_z = sample_planted_bits(spec, beta, "z", shots, rng)
        record_x, system_x = sample_planted_bits(spec, beta, "x", shots, rng)
        sz, zz = 1 - 2 * record_z.astype(int), 1 - 2 * system_z.astype(int)
        sx, xx = 1 - 2 * record_x.astype(int), 1 - 2 * system_x.astype(int)
        predictions = per_term_predictions(spec, beta)
        for row in predictions.itertuples():
            if row.kind == "ZZ":
                u, v = row.sites
                values = sz[:, row.term] * zz[:, u] * zz[:, v]
            else:
                values = sx[:, row.term] * xx[:, row.sites[0]]
            sigma = np.sqrt(row.variance / shots)
            assert abs(values.mean() - row.expected) < 4 * sigma
            assert abs(sz[:, row.term].mean()) < 4 / np.sqrt(shots)
        effective = sz[:, : spec.num_bond_terms] * np.array(spec.compiled_bond_signs)
        for k, cycle in enumerate(spec.lattice.cycle_basis):
            flux = np.prod(effective[:, list(cycle)], axis=1)
            expected = cycle_flux_expectations(spec, beta)[k]
            assert abs(flux.mean() - expected) < 4 * np.sqrt((1 - expected**2) / shots)


def _assert_close(a: float, b: float, sigma: float, label: str) -> None:
    assert abs(a - b) < 4 * sigma, f"{label}: {a} vs {b} (sigma {sigma})"


def _compare_executions(bundle, aer_z, aer_x, planted_z, planted_x) -> None:
    aer_classes = decode_counts(bundle, aer_z)["classes"].set_index("class_id")
    planted_classes = decode_counts(bundle, planted_z)["classes"].set_index("class_id")
    n_a, n_p = sum(aer_z.values()), sum(planted_z.values())
    for class_id in set(aer_classes.index) | set(planted_classes.index):
        p_a = float(aer_classes["probability"].get(class_id, 0.0))
        p_p = float(planted_classes["probability"].get(class_id, 0.0))
        p = (p_a * n_a + p_p * n_p) / (n_a + n_p)
        _assert_close(p_a, p_p, np.sqrt(p * (1 - p) * (1 / n_a + 1 / n_p)), f"class {class_id}")
    aer_energy = conditioned_energy_from_counts(bundle, aer_z, aer_x)
    planted_energy = conditioned_energy_from_counts(bundle, planted_z, planted_x)
    e_a, s_a = direct_energy_from_counts(bundle, aer_z, aer_x)
    e_p, s_p = direct_energy_from_counts(bundle, planted_z, planted_x)
    assert e_a == pytest.approx(aer_energy["direct_unconditioned_energy"], abs=1e-12)
    assert e_p == pytest.approx(planted_energy["direct_unconditioned_energy"], abs=1e-12)
    _assert_close(e_a, e_p, np.hypot(s_a, s_p), "direct energy")
    merged = aer_energy["class_energies"].merge(
        planted_energy["class_energies"], on="class_id", suffixes=("_aer", "_planted")
    )
    for row in merged.itertuples():
        sigma = np.hypot(row.energy_stderr_aer, row.energy_stderr_planted)
        _assert_close(row.energy_estimate_aer, row.energy_estimate_planted, sigma, "class energy")
    expected = native_energy(bundle.spec, bundle.protocol.beta)
    _assert_close(e_p, expected, s_p, "planted vs exact energy")
    _assert_close(e_a, expected, s_a, "aer vs exact energy")


def test_planted_executor_matches_aer_on_2x2() -> None:
    spec = TFIMSpec.rectangular(2, 2, **MIXED_2X2)
    bundle = build_tfim_circuit(spec, ITEProtocol(beta=1.2))
    simulator = AerSimulator(method="statevector")
    shots = 6000
    # Distinct, far-apart seeds: Aer seeds shot k with seed_simulator + k.
    aer = {basis: sampled_counts(bundle, basis, shots=shots, seed=17 + 1_000_000 * i, backend=simulator)
           for i, basis in enumerate(("z", "x"))}
    executor = PlantedExecutor(shots=shots, seed=99)
    planted = {basis: executor.run(bundle, basis).counts for basis in ("z", "x")}
    _compare_executions(bundle, aer["z"], aer["x"], planted["z"], planted["x"])
    table = planted_comparison(bundle, aer["z"], aer["x"])
    assert len(table) == spec.num_terms + spec.lattice.cycle_rank + 1
    assert table["z_score"].abs().max() < 4


def test_planted_executor_count_keys_match_aer_format() -> None:
    spec = TFIMSpec.rectangular(1, 2)
    simulator = AerSimulator(method="statevector")
    for architecture in ("coherent_reuse", "measure_reset_trajectory", "fresh_trajectory"):
        bundle = build_tfim_circuit(spec, ITEProtocol(beta=1.0, architecture=architecture))
        for basis in ("ancilla", "z", "x"):
            aer = sampled_counts(bundle, basis, shots=3000, seed=3, backend=simulator)
            execution = PlantedExecutor(shots=3000, seed=4).run(bundle, basis)
            planted = execution.counts
            shape = {(len(key), tuple(i for i, ch in enumerate(key) if ch == " ")) for key in aer}
            assert {(len(key), tuple(i for i, ch in enumerate(key) if ch == " ")) for key in planted} == shape
            assert set(planted) == set(aer), (architecture, basis)
            assert execution.provider == "planted" and execution.backend_name == "planted"
            assert sum(planted.values()) == 3000
            assert [r.name for r in execution.measured_circuit.cregs] == list(execution.register_counts)


def test_planted_executor_rejects_unsupported_bundles() -> None:
    spec = TFIMSpec.rectangular(1, 2)
    executor = PlantedExecutor(shots=10)
    with pytest.raises(ValueError, match="PlantedExecutor"):
        executor.submit(build_tfim_circuit(spec, ITEProtocol(beta=1.0, steps=2)), "z")
    with pytest.raises(ValueError, match="basis"):
        executor.submit(build_tfim_circuit(spec, ITEProtocol(beta=1.0)), "y")
    with pytest.raises(ValueError, match="shots"):
        PlantedExecutor(shots=0)


@pytest.mark.parametrize("mode, bits", [("zero", None), ("basis", (1, 0, 1))])
def test_basis_inputs_record_means_and_gauge_invariant_law(mode, bits) -> None:
    """Generic circuit with a basis input: E[s_b] = t_b z'_u z'_v; classes as for mixed input."""

    spec = TFIMSpec.rectangular(1, 3, gamma=[0.3, -0.9], eta=[0.2, 0.5, 1.1], compiled_bond_signs=[1, -1])
    bundle = build_tfim_circuit(spec, ITEProtocol(beta=1.2, input_mode=mode, basis_bits=bits))
    probabilities = exact_probability_dict(bundle, "ancilla")
    keys = np.fromiter(probabilities, dtype=np.int64)
    signs = 1 - 2 * ((keys[:, None] >> np.arange(spec.num_terms)[None, :]) & 1)
    weights = np.fromiter(probabilities.values(), dtype=float)
    predictions = per_term_predictions(spec, 1.2, input_bits=bits or (0, 0, 0))
    # 1e-10, not 1e-12: Aer builds round differently (a source build of 0.18.4 gives
    # 5.5e-12 for a zero mean; the PyPI wheels give 1.9e-14).
    np.testing.assert_allclose(weights @ signs, predictions["record_mean"], atol=1e-10)
    classes = exact_class_probabilities(bundle)["classes"].set_index("class_id")["probability"]
    expected = native_class_probabilities(spec, 1.2).set_index("class_id")["probability"]
    np.testing.assert_allclose(classes.reindex(expected.index).fillna(0.0), expected, atol=1e-12)
    energy = exact_conditioned_energies(bundle)["direct_unconditioned_energy"]
    assert energy == pytest.approx(native_energy(spec, 1.2), abs=1e-12)
    counts = PlantedExecutor(shots=20000, seed=1).run(bundle, "ancilla").counts
    bits_matrix = np.array([displayed_bits_little_endian(key, spec.num_terms) for key in counts])
    sampled = np.fromiter(counts.values(), dtype=float) @ (1 - 2 * bits_matrix) / 20000
    assert np.all(np.abs(sampled - predictions["record_mean"]) < 5 / np.sqrt(20000))


def test_planted_executor_is_reproducible_with_independent_basis_streams(tmp_path) -> None:
    from gauge_simulation.ancilla_resolved.runs import create_run, fetch_results, record_jobs

    spec = TFIMSpec.rectangular(2, 2)
    bundle = build_tfim_circuit(spec, ITEProtocol(beta=0.8))
    first = PlantedExecutor(shots=500, seed=5)
    job = first.submit(bundle, "z")
    second_job = PlantedExecutor(shots=500, seed=5).submit(bundle, "z")
    assert job.status() == "DONE" and job.job_id is not None and job.job_id.startswith("planted-z-")
    assert second_job.job_id != job.job_id
    assert job.metadata["seed"] == 5 and job.result().metadata["seed"] == 5
    assert job.result().counts == second_job.result().counts
    record_z = cycle_fluxes_from_counts(bundle, first.run(bundle, "z").counts, "z")
    record_x = cycle_fluxes_from_counts(bundle, first.run(bundle, "x").counts, "x")
    assert record_z["measured"].iloc[0] != record_x["measured"].iloc[0]

    unseeded = PlantedExecutor(shots=200, seed=None)
    unseeded_a = unseeded.submit(bundle, "z")
    unseeded_b = unseeded.submit(bundle, "z")
    assert unseeded_a.job_id != unseeded_b.job_id
    assert unseeded_a.metadata["seed"] is None and unseeded_a.result().metadata["seed"] is None
    assert sum(unseeded_a.result().counts.values()) == 200
    run = create_run(bundle, unseeded, bases=("z",), root=tmp_path, run_id="unseeded")
    record_jobs(run, {"z": unseeded_a})
    fetch_results(run, jobs={"z": unseeded_a}, bundle=bundle)
    record_jobs(run, {"z": unseeded_b})
    fetched = fetch_results(run, jobs={"z": unseeded_b}, bundle=bundle)
    assert fetched["z"].job_id == unseeded_b.job_id
    assert run.load_counts("z") == unseeded_b.result().counts


def test_term_correlators_from_counts_on_known_counts() -> None:
    spec = TFIMSpec.rectangular(1, 2)
    bundle = build_tfim_circuit(spec, ITEProtocol(beta=1.0))
    # 3 record bits (bond, field0, field1) then 2 system bits; keys are MSB first.
    # clbits: s_bond=0 (+1), s_f0=1 (-1), s_f1=0 (+1), sys0=1 (-1), sys1=0 (+1).
    key = "".join(str(bit) for bit in reversed([0, 1, 0, 1, 0]))
    table = term_correlators_from_counts(bundle, {key: 10}, {key: 10})
    # bond: s * z0 * z1 = (+1)(-1)(+1) = -1; field 0: s * x0 = (-1)(-1) = +1; field 1: +1.
    assert list(table["measured"]) == [-1.0, 1.0, 1.0]
    assert list(table["basis"]) == ["z", "x", "x"]


@pytest.mark.parametrize("architecture", ["fresh_trajectory", "measure_reset_trajectory"])
def test_multi_step_count_estimators_use_final_record_step(architecture: str) -> None:
    def _key(bits: list[int]) -> str:
        return "".join(str(bit) for bit in reversed(bits))

    spec = TFIMSpec.rectangular(
        1, 2, gamma=[0.7], eta=[0.3, -1.1], compiled_bond_signs=[-1]
    )
    bundle = build_tfim_circuit(spec, ITEProtocol(beta=0.8, steps=2, architecture=architecture))
    # Two steps of 3 record bits (bond, field0, field1) followed by 2 system bits.
    z_a = _key([0, 0, 0] + [1, 1, 0] + [1, 0])  # final s=(-1, -1, +1), z=(-1, +1) -> bond -1
    z_b = _key([1, 1, 1] + [0, 0, 1] + [1, 0])  # final s=(+1, +1, -1), z=(-1, +1) -> bond +1
    x_a = _key([1, 1, 1] + [0, 0, 1] + [0, 1])  # final s=(+1, +1, -1), x=(+1, -1) -> f=(+1, +1)
    z_counts = {z_a: 3, z_b: 1}
    x_counts = {x_a: 4}
    energy, _ = direct_energy_from_counts(bundle, z_counts, x_counts)
    conditioned = conditioned_energy_from_counts(bundle, z_counts, x_counts)
    assert energy == pytest.approx(conditioned["direct_unconditioned_energy"])
    correlators = term_correlators_from_counts(bundle, z_counts, x_counts)
    # bond s*z0*z1: 3*(+1) + 1*(-1) = +0.5; fields: +1.0, +1.0 (step 0 alone would give -0.5, -1, -1).
    assert list(correlators["measured"]) == pytest.approx([0.5, 1.0, 1.0])

    square = TFIMSpec.rectangular(2, 2, compiled_bond_signs=[1, 1, 1, 1])
    sq_bundle = build_tfim_circuit(
        square, ITEProtocol(beta=0.6, steps=2, architecture=architecture)
    )
    # Step 0 has all +1 bonds (flux +1); step 1 flips one bond (flux -1).
    sq_key = _key([0, 0, 0, 0, 0, 0, 0, 0] + [1, 0, 0, 0, 0, 1, 0, 1] + [0, 1, 1, 0])
    fluxes = cycle_fluxes_from_counts(sq_bundle, {sq_key: 5}, "z")
    assert list(fluxes["measured"]) == [-1.0]
    sq_energy, _ = direct_energy_from_counts(sq_bundle, {sq_key: 5}, {sq_key: 5})
    sq_conditioned = conditioned_energy_from_counts(sq_bundle, {sq_key: 5}, {sq_key: 5})
    assert sq_energy == pytest.approx(sq_conditioned["direct_unconditioned_energy"])
