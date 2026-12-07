"""Optional simulation and hardware execution adapters."""

from .aer import (
    default_simulator,
    exact_class_probabilities,
    exact_conditioned_energies,
    exact_probability_dict,
    probability_diagnostics,
    probability_sweep,
    sampled_counts,
    sampled_class_probabilities,
    sampled_conditioned_energies,
    sampled_record_probabilities,
)

from .emulator import DeviceLikeEmulator

__all__ = [
    "DeviceLikeEmulator",
    "default_simulator",
    "exact_class_probabilities",
    "exact_conditioned_energies",
    "exact_probability_dict",
    "probability_diagnostics",
    "probability_sweep",
    "sampled_counts",
    "sampled_class_probabilities",
    "sampled_conditioned_energies",
    "sampled_record_probabilities",
]
