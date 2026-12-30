"""Optional, experimental Quantinuum implementation of the common executor interface."""

from __future__ import annotations

from typing import Any

from ..circuits import CircuitBundle, add_final_measurements
from ..execution import CircuitExecution
from .base import BackendExecutor, ExecutionJob, backend_name


_LOCK_MESSAGE = (
    "Quantinuum submission is locked, and this executor is experimental (docs/hardware.md says "
    "what is missing). Set submit=True in Python after reviewing the circuit."
)


class QuantinuumExecutor(BackendExecutor):
    """Experimental: execute with a caller-configured pytket Quantinuum backend.

    ``create_executor`` refuses this provider, because its circuits, counts and saved jobs are
    not tested yet. Created directly, the executor sends nothing unless ``submit=True``, also
    to a local pytket backend.
    """

    provider = "quantinuum"

    def __init__(
        self,
        backend,
        *,
        shots: int = 4096,
        optimization_level: int = 2,
        submit: bool = False,
    ):
        if shots <= 0:
            raise ValueError("shots must be positive.")
        self.backend = backend
        self.shots = int(shots)
        self.optimization_level = int(optimization_level)
        self.hardware_submission_enabled = bool(submit)

    def _check_lock(self) -> None:
        if not self.hardware_submission_enabled:
            raise PermissionError(_LOCK_MESSAGE)

    def check_for_run(
        self, bundle: CircuitBundle, basis: str, plan: Any = None, *, record: Any = None
    ) -> None:
        self._check_lock()

    def submit(self, bundle: CircuitBundle, basis: str = "ancilla") -> ExecutionJob:
        self._check_lock()
        try:
            from pytket.extensions.qiskit import qiskit_to_tk
        except ImportError as exc:  # pragma: no cover - optional dependency
            raise ImportError(
                'Install the Quantinuum extra to use this executor: '
                'pip install "gauge_simulation[quantinuum]".'
            ) from exc
        measured = add_final_measurements(bundle, basis=basis)
        tk_circuit = qiskit_to_tk(measured)
        compiled = self.backend.get_compiled_circuit(
            tk_circuit,
            optimisation_level=self.optimization_level,
        )
        handle = self.backend.process_circuit(compiled, n_shots=self.shots)
        name = backend_name(self.backend)

        def load(raw_handle) -> CircuitExecution:
            result = self.backend.get_result(raw_handle)
            counts = {str(key): int(value) for key, value in result.get_counts().items()}
            return CircuitExecution(
                bundle=bundle,
                basis=basis,
                shots=sum(counts.values()),
                seed=None,
                measured_circuit=measured,
                transpiled_circuit=None,
                counts=counts,
                backend_name=name,
                provider=self.provider,
                job_id=str(raw_handle),
                metadata={"compiled_type": type(compiled).__name__},
            )

        return ExecutionJob(
            provider=self.provider,
            backend=name,
            raw_job=handle,
            loader=load,
            job_id=str(handle),
        )


__all__ = ["QuantinuumExecutor"]
