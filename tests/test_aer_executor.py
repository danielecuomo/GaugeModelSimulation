"""AerExecutor: precise default simulator, wide circuits and independent per-basis seeds."""

from __future__ import annotations

from collections import Counter
import itertools
import json

import numpy as np
import pytest
from qiskit import QuantumCircuit
from qiskit_aer import AerSimulator
from qiskit_ibm_runtime.fake_provider import FakeLagosV2

from gauge_simulation import ITEProtocol, PlantedExecutor, TFIMSpec
from gauge_simulation.backends.aer import sampled_counts
from gauge_simulation.circuits import build_tfim_circuit
from gauge_simulation.executors import AerExecutor, IBMRuntimeExecutor, IonQExecutor
from gauge_simulation.executors.base import (
    BASIS_SEED_STREAMS,
    basis_seed,
    check_seed,
    is_dynamic_circuit,
)

BASES = tuple(BASIS_SEED_STREAMS)


def test_basis_seeds_are_deterministic_distinct_and_far_apart() -> None:
    shots_bound = 10**9  # Aer seeds shot k with seed + k: blocks must not overlap
    for seed in (0, 1, 2026, 2**40):
        seeds = [basis_seed(seed, basis) for basis in BASES]
        assert seeds == [basis_seed(seed, basis.upper()) for basis in BASES]
        assert all(0 <= value < 2**62 for value in seeds)
        for a, b in itertools.combinations(seeds, 2):
            assert abs(a - b) > shots_bound
    # Neighbouring executor seeds (a common habit: seed=11 for z, seed=12 for x)
    # must not reuse each other's per-shot random numbers either.
    for basis in BASES:
        assert abs(basis_seed(11, basis) - basis_seed(12, basis)) > shots_bound
    assert basis_seed(None, "z") is None


@pytest.mark.parametrize("seed", [-1, 1.5, True, "7"])
def test_invalid_seeds_are_rejected(seed) -> None:
    with pytest.raises(ValueError, match="seed"):
        check_seed(seed)
    for executor in (AerExecutor, IonQExecutor, PlantedExecutor):
        with pytest.raises(ValueError, match="seed must be a non-negative integer"):
            executor(shots=10, seed=seed)
    with pytest.raises(ValueError, match="seed_transpiler must be a non-negative integer"):
        IBMRuntimeExecutor(shots=10, seed_transpiler=seed)
    with pytest.raises(ValueError, match="seed_simulator must be a non-negative integer"):
        IBMRuntimeExecutor(shots=10, sampler_options={"simulator": {"seed_simulator": seed}})


def test_default_backend_is_the_precise_mps_simulator_and_widens() -> None:
    executor = AerExecutor(shots=10)
    assert executor.backend.options.method == "matrix_product_state"
    assert executor.backend.options.chop_threshold == 1e-30
    wide = executor._backend_for(QuantumCircuit(66))
    assert wide.num_qubits == 66 and wide.options.chop_threshold == 1e-30
    assert executor._backend_for(QuantumCircuit(5)) is executor.backend
    statevector = AerExecutor(shots=10, method="statevector")
    assert statevector.backend.options.method == "statevector"


def test_user_backends_are_never_replaced() -> None:
    from qiskit_aer import AerSimulator

    backend = AerSimulator(method="matrix_product_state")
    executor = AerExecutor(shots=10, backend=backend)
    assert executor._backend_for(QuantumCircuit(66)) is backend


def test_each_basis_runs_with_its_own_recorded_seed() -> None:
    # Mid-circuit measurements and resets: the case where Aer seeds shot k with seed + k.
    bundle = build_tfim_circuit(
        TFIMSpec.rectangular(1, 2),
        ITEProtocol(beta=0.8, steps=2, architecture="measure_reset_trajectory"),
    )
    executor = AerExecutor(shots=64, seed=5)
    seeds = {}
    for basis in BASES:
        execution = executor.run(bundle, basis)
        assert is_dynamic_circuit(execution.measured_circuit)
        assert execution.seed == 5
        seeds[basis] = execution.metadata["seed_simulator"]
        assert seeds[basis] == basis_seed(5, basis)
        assert sum(execution.counts.values()) == 64
    assert len(set(seeds.values())) == len(BASES)
    again = AerExecutor(shots=64, seed=5).run(bundle, "z")
    assert again.counts == executor.run(bundle, "z").counts


def test_a_simulator_of_a_device_repeats_a_seeded_run() -> None:
    """Such a simulator has a coupling map, and the transpiler routes at random."""

    bundle = build_tfim_circuit(TFIMSpec.rectangular(1, 2), ITEProtocol(beta=0.8))
    device = AerSimulator.from_backend(FakeLagosV2())
    runs = [
        AerExecutor(shots=64, seed=5, backend=device, optimization_level=level).run(bundle, "z")
        for level in (0, 0, 0, 1, 1, 1)
    ]
    for same in (runs[:3], runs[3:]):
        assert all(run.transpiled_circuit == same[0].transpiled_circuit for run in same)
        assert all(run.counts == same[0].counts for run in same)
    counts = [sampled_counts(bundle, "z", shots=64, seed=5, backend=device) for _ in range(4)]
    assert all(other == counts[0] for other in counts)


def test_a_seed_of_more_than_64_bits_works_on_a_simulator_of_a_device() -> None:
    bundle = build_tfim_circuit(TFIMSpec.rectangular(1, 2), ITEProtocol(beta=0.8))
    device = AerSimulator.from_backend(FakeLagosV2())
    seed = 2**127 + 12345
    run = AerExecutor(shots=16, seed=seed, backend=device).run(bundle, "z")
    assert run.seed == seed and sum(run.counts.values()) == 16
    assert run.counts == sampled_counts(bundle, "z", shots=16, seed=seed, backend=device)
    ibm = IBMRuntimeExecutor(backend=FakeLagosV2(), seed_transpiler=seed)
    first, second = (ibm.compile(bundle, "z").transpiled_circuit for _ in range(2))
    assert first == second


class _SeedRecorder(AerSimulator):
    """Statevector AerSimulator that records the ``seed_simulator`` of every run call."""

    def __init__(self) -> None:
        super().__init__(method="statevector")
        self.seeds: list[int | None] = []

    def run(self, circuits, **options):  # type: ignore[override]
        self.seeds.append(options.get("seed_simulator"))
        return super().run(circuits, **options)


def test_sampled_counts_hashes_its_seed_per_basis() -> None:
    # sampled_counts used to pass ``seed`` to Aer unchanged (2026 for every basis
    # by default), so the ancilla, z and x runs of one seed replayed the same
    # per-shot random numbers.
    bundle = build_tfim_circuit(
        TFIMSpec.rectangular(1, 2),
        ITEProtocol(beta=0.8, steps=2, architecture="measure_reset_trajectory"),
    )
    backend = _SeedRecorder()
    for basis in BASES:
        assert sum(sampled_counts(bundle, basis, shots=32, seed=2026, backend=backend).values()) == 32
    sampled_counts(bundle, "z", shots=32, seed=None, backend=backend)
    assert backend.seeds == [basis_seed(2026, basis) for basis in BASES] + [None]
    assert sampled_counts(bundle, "z", shots=32, seed=7) == sampled_counts(bundle, "z", shots=32, seed=7)


@pytest.mark.parametrize("seed", [7, np.int64(7)], ids=["int", "numpy"])
def test_ibm_local_sampler_seed_is_derived_per_basis(seed) -> None:
    executor = IBMRuntimeExecutor(
        shots=10, backend="fake_fez", sampler_options={"simulator": {"seed_simulator": seed}}
    )
    json.dumps(executor.run_settings())  # a run saves its settings as JSON
    assert executor._sampler_options_for(None) == {"simulator": {"seed_simulator": 7}}
    derived = {
        basis: executor._sampler_options_for(basis)["simulator"]["seed_simulator"]
        for basis in BASES
    }
    assert derived == {basis: basis_seed(7, basis) for basis in BASES}
    assert executor.sampler_options == {"simulator": {"seed_simulator": 7}}  # unchanged
    unseeded = IBMRuntimeExecutor(shots=10, backend="fake_fez")
    assert unseeded._sampler_options_for("z") is None


@pytest.mark.parametrize(
    "architecture, registers",
    [("coherent_reuse", ["measurement"]), ("measure_reset_trajectory", ["record", "system"])],
)
def test_aer_counts_are_kept_per_register(architecture, registers) -> None:
    protocol = ITEProtocol(beta=0.8, steps=2, architecture=architecture)
    bundle = build_tfim_circuit(TFIMSpec.rectangular(1, 2), protocol)
    execution = AerExecutor(shots=64).run(bundle, "z")
    assert list(execution.register_counts) == registers
    for position, name in enumerate(reversed(registers)):
        expected = Counter()
        for key, count in execution.counts.items():
            expected[key.split(" ")[position]] += count
        assert execution.register_counts[name] == expected


def test_aer_executor_gives_every_submission_a_unique_job_id() -> None:
    bundle = build_tfim_circuit(TFIMSpec.rectangular(1, 2), ITEProtocol(beta=0.5))
    executor = AerExecutor(shots=16, seed=None, method="statevector")
    first = executor.submit(bundle, "z")
    second = executor.submit(bundle, "z")
    assert first.job_id and second.job_id and first.job_id != second.job_id

    class _IdlessBackend(AerSimulator):
        def run(self, circuits, **options):  # type: ignore[override]
            job = super().run(circuits, **options)
            job.job_id = lambda: None
            return job

    idless = AerExecutor(shots=16, seed=None, backend=_IdlessBackend(method="statevector"))
    a = idless.submit(bundle, "z")
    b = idless.submit(bundle, "z")
    assert a.job_id and b.job_id and a.job_id != b.job_id
