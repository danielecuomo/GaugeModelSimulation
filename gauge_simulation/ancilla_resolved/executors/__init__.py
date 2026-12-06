"""Provider-neutral circuit execution.

Provider SDKs (qiskit-ibm-runtime services, qiskit-ionq) are imported lazily
inside the executors, so importing this package opens no provider session.
"""

from .aer import AerExecutor
from .base import BackendExecutor, CompiledPlan, ExecutionJob
from .factory import create_executor
from .ibm import IBMRuntimeExecutor
from .inputs import aggregate_counts, random_basis_instances
from .ionq import IonQExecutor, IonQPlan


__all__ = [
    "AerExecutor",
    "BackendExecutor",
    "CompiledPlan",
    "ExecutionJob",
    "IBMRuntimeExecutor",
    "IonQExecutor",
    "IonQPlan",
    "aggregate_counts",
    "create_executor",
    "random_basis_instances",
]
