"""Protocol choices with explicit multi-step interpretation."""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Any

import numpy as np


ARCHITECTURES = {
    "coherent_reuse",
    "fresh_trajectory",
    "measure_reset_trajectory",
}
ANGLE_MAPPINGS = {"linear", "exact_kraus"}
# Input modes prepared by the generic builder ``circuits.build_tfim_circuit``.
INPUT_MODES = {"purification", "basis", "zero"}
# Input modes prepared only by layout-specific builders. ``measure_plus``
# (``heavy_hex.build_heavy_hex_bundle``) applies H and a scratch measurement
# to every spin, i.e. a uniformly random computational basis state.
NATIVE_INPUT_MODES = {"measure_plus"}
# Input modes whose ensemble-averaged system input is the maximally mixed state.
MAXIMALLY_MIXED_INPUT_MODES = {"purification", "measure_plus"}


def check_beta(beta: Any, name: str = "beta") -> float:
    """Return ``beta`` as a finite, non-negative ``float``, else raise ``ValueError``."""

    try:
        value = float(beta)
    except (TypeError, ValueError):  # None, or text that is no number
        value = math.nan
    if isinstance(beta, (bool, np.bool_)) or not (math.isfinite(value) and value >= 0):
        raise ValueError(f"{name} must be finite and non-negative; received {beta!r}.")
    return value


def check_steps(steps: Any, name: str = "steps") -> int:
    """Return ``steps`` as a positive ``int``, else raise ``ValueError``."""

    if isinstance(steps, bool) or not isinstance(steps, (int, np.integer)) or steps < 1:
        raise ValueError(f"{name} must be a positive integer; received {steps!r}.")
    return int(steps)


@dataclass(frozen=True)
class ITEProtocol:
    beta: float
    steps: int = 1
    angle_mapping: str = "exact_kraus"
    architecture: str = "coherent_reuse"
    input_mode: str = "purification"
    basis_bits: tuple[int, ...] | None = None

    def __post_init__(self) -> None:
        angle_mapping = self.angle_mapping.lower()
        architecture = self.architecture.lower()
        input_mode = self.input_mode.lower()
        object.__setattr__(self, "beta", check_beta(self.beta))
        object.__setattr__(self, "steps", check_steps(self.steps))
        if angle_mapping not in ANGLE_MAPPINGS:
            raise ValueError(f"angle_mapping must be one of {sorted(ANGLE_MAPPINGS)}.")
        if architecture not in ARCHITECTURES:
            raise ValueError(f"architecture must be one of {sorted(ARCHITECTURES)}.")
        if input_mode not in INPUT_MODES | NATIVE_INPUT_MODES:
            raise ValueError(
                f"input_mode must be one of {sorted(INPUT_MODES | NATIVE_INPUT_MODES)}."
            )
        if input_mode == "basis" and self.basis_bits is None:
            raise ValueError("basis_bits are required when input_mode='basis'.")
        if self.basis_bits is not None:
            if any(bit not in (0, 1) for bit in self.basis_bits):
                raise ValueError("basis_bits must contain only 0 and 1.")
            object.__setattr__(self, "basis_bits", tuple(int(bit) for bit in self.basis_bits))
        object.__setattr__(self, "angle_mapping", angle_mapping)
        object.__setattr__(self, "architecture", architecture)
        object.__setattr__(self, "input_mode", input_mode)

    @property
    def interpretation(self) -> str:
        if self.architecture == "coherent_reuse" and self.steps == 1:
            return "one-step sign-configured product formula"
        if self.architecture == "coherent_reuse":
            return "operational final-record branch; static H_s is not assumed"
        return "measured time-ordered sign trajectory"

