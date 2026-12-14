"""IBM Quantum Runtime executor with safe account and submission defaults.

Safety model:

* ``submit=False`` is the default lock: :meth:`IBMRuntimeExecutor.submit`
  raises ``PermissionError`` until it is explicitly enabled.
* :meth:`IBMRuntimeExecutor.compile` is a dry run.  It never submits; for
  fake backends (``"fake_fez"``, ...) and ``BackendV2`` objects it does not
  contact any service either.
* No API token is ever accepted or stored; the Runtime service is created
  lazily from a locally saved profile only when a real device is named.

With ``submit=True`` and a fake backend, circuits run locally through the
Runtime ``SamplerV2`` local mode (noisy Aer simulation, never a real QPU).
"""

from __future__ import annotations

from ..base import two_qubit_gate_count, two_qubit_gate_counts
from .backends import (
    EMULATOR_PREFIX,
    EMULATOR_SCHEDULING,
    FAKE_BACKENDS,
    check_faulty_components,
    check_native_layout,
    coupling_edges,
    fake_backend,
    is_local_backend,
    parse_emulator_name,
    plan_qpu_seconds,
    qpu_time_estimate,
    supports_dynamic_circuits,
    supports_measure_reset,
)
from .calibration import (
    CALIBRATION_REGISTER,
    calibration_snapshot,
    execution_from_sampler_result,
    measured_device_qubits,
    readout_calibration_circuits,
    readout_calibration_payload,
    usage_seconds,
)
from .executor import IBMRuntimeExecutor, SERVER_DRY_RUN_TIMEOUT

__all__ = [
    "CALIBRATION_REGISTER",
    "EMULATOR_PREFIX",
    "EMULATOR_SCHEDULING",
    "FAKE_BACKENDS",
    "SERVER_DRY_RUN_TIMEOUT",
    "IBMRuntimeExecutor",
    "calibration_snapshot",
    "check_faulty_components",
    "check_native_layout",
    "coupling_edges",
    "execution_from_sampler_result",
    "fake_backend",
    "is_local_backend",
    "measured_device_qubits",
    "parse_emulator_name",
    "plan_qpu_seconds",
    "qpu_time_estimate",
    "readout_calibration_circuits",
    "readout_calibration_payload",
    "supports_dynamic_circuits",
    "supports_measure_reset",
    "two_qubit_gate_count",
    "two_qubit_gate_counts",
    "usage_seconds",
]
