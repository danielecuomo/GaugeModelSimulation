"""Local Aer implementation of the common executor interface."""

from __future__ import annotations

import uuid
import warnings

from qiskit import QuantumCircuit, transpile
from scipy.sparse import SparseEfficiencyWarning

from ..circuits import CircuitBundle, add_final_measurements
from ..execution import CircuitExecution
from .base import (
    BackendExecutor,
    ExecutionJob,
    backend_name,
    basis_seed,
    check_basis,
    check_seed,
    raw_job_id,
    register_marginals,
    transpiler_seed,
)


class AerExecutor(BackendExecutor):
    """Execute circuits locally, using matrix-product-state Aer by default.

    Without ``backend`` (or with ``"auto"``) the executor owns its simulator:
    for ``method="matrix_product_state"`` it is
    :func:`gauge_simulation.backends.aer.default_simulator`
    (``chop_threshold=1e-30``; Aer's default 1e-8 biases the Born
    probabilities of wide circuits), widened per circuit beyond Aer's
    advertised 63 qubits. Each basis is sampled with its own simulator seed,
    :func:`~gauge_simulation.executors.base.basis_seed`
    ``(seed, basis)``, so the ancilla, z and x jobs of one executor are
    independent; the seed used is stored in ``execution.metadata["seed_simulator"]``.
    """

    provider = "aer"

    def is_local_run(self, plans=None) -> bool:
        return True

    def __init__(
        self,
        *,
        shots: int = 4096,
        seed: int | None = 2026,
        backend=None,
        optimization_level: int = 0,
        method: str = "matrix_product_state",
    ) -> None:
        if isinstance(shots, bool) or int(shots) != shots or int(shots) <= 0:
            raise ValueError(f"shots must be a positive integer; received {shots!r}.")
        if optimization_level not in range(4):
            raise ValueError("optimization_level must be 0, 1, 2, or 3.")
        self.seed = check_seed(seed)
        self.method = str(method)
        self._owns_backend = backend is None or (
            isinstance(backend, str) and backend.lower() == "auto"
        )
        if backend is None or isinstance(backend, str):
            try:
                from qiskit_aer import Aer
            except ImportError as exc:  # pragma: no cover - environment dependent
                raise ImportError(
                    "Aer is a separate package. Install this repository with "
                    "`python -m pip install -e .` to install qiskit-aer."
                ) from exc
            if self._owns_backend:
                backend = self._owned_simulator(None)
            else:
                backend = Aer.get_backend(backend)
        self.backend = backend
        self.shots = int(shots)
        self.optimization_level = int(optimization_level)

    def _owned_simulator(self, num_qubits: int | None):
        """The executor's own simulator; ``num_qubits`` widens an MPS simulator."""

        if self.method == "matrix_product_state":
            from ..backends.aer import default_simulator

            return default_simulator(num_qubits)
        from qiskit_aer import AerSimulator

        return AerSimulator(method=self.method)

    def _backend_for(self, circuit: QuantumCircuit):
        backend = self.backend
        limit = getattr(backend, "num_qubits", None)
        if (
            self._owns_backend
            and self.method == "matrix_product_state"
            and isinstance(limit, int)
            and circuit.num_qubits > limit
        ):
            return self._owned_simulator(circuit.num_qubits)
        return backend

    def submit(self, bundle: CircuitBundle, basis: str = "ancilla") -> ExecutionJob:
        basis = check_basis(basis)
        seed_simulator = basis_seed(self.seed, basis)
        measured = add_final_measurements(bundle, basis=basis)
        backend = self._backend_for(measured)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", category=SparseEfficiencyWarning)
            compiled = transpile(
                measured,
                backend=backend,
                optimization_level=self.optimization_level,
                seed_transpiler=transpiler_seed(self.seed),
            )
            raw_job = backend.run(
                compiled,
                shots=self.shots,
                seed_simulator=seed_simulator,
            )

        name = backend_name(backend)
        identifier = raw_job_id(raw_job) or f"aer-{basis}-{uuid.uuid4().hex}"

        def load(job) -> CircuitExecution:
            result = job.result()
            counts = {
                str(key): int(value)
                for key, value in result.get_counts(0).items()
            }
            metadata = {}
            if getattr(result, "results", None):
                metadata = dict(getattr(result.results[0], "metadata", {}) or {})
            metadata["seed_simulator"] = seed_simulator
            return CircuitExecution(
                bundle=bundle,
                basis=basis,
                shots=self.shots,
                seed=self.seed,
                measured_circuit=measured,
                transpiled_circuit=compiled,
                counts=counts,
                backend_name=name,
                provider=self.provider,
                job_id=identifier,
                register_counts=register_marginals(counts, measured),
                metadata=metadata,
            )

        return ExecutionJob(
            provider=self.provider,
            backend=name,
            raw_job=raw_job,
            loader=load,
            job_id=identifier,
            metadata={"basis": basis, "shots": self.shots, "seed_simulator": seed_simulator},
        )


__all__ = ["AerExecutor"]
