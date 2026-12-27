"""Reusable study objects composed from the public experiment API."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

import pandas as pd

from ..models import TFIMSpec
from .operational import operational_class_energy_sweep
from ..thermodynamics import (
    check_beta_values,
    class_prior_from_random_bonds,
    exact_class_thermodynamics,
    quadrature_convergence_report,
    quenched_free_energy_summary,
)


@dataclass(frozen=True)
class QuenchedFreeEnergyStudy:
    """Reconstruct quenched free energy from class-resolved energy curves."""

    spec: TFIMSpec
    beta_values: Sequence[float]
    shots_per_basis: int = 4096
    integration_method: str = "simpson"

    def __post_init__(self) -> None:
        # A tuple: equal studies compare equal and can be hashed.
        values = check_beta_values(self.beta_values, unique=True)
        object.__setattr__(self, "beta_values", tuple(values.tolist()))

    def run(self) -> dict[str, object]:
        exact = exact_class_thermodynamics(self.spec, self.beta_values)
        operational = operational_class_energy_sweep(
            self.spec,
            self.beta_values,
            shots_per_basis=self.shots_per_basis,
        )
        prior = class_prior_from_random_bonds(self.spec, p_negative=0.5)
        result = quenched_free_energy_summary(
            exact,
            operational,
            prior,
            dimension=2**self.spec.num_system_qubits,
            method=self.integration_method,
        )
        result["exact_class_thermodynamics"] = exact
        result["operational_class_energies"] = operational
        return result

    def convergence(self, point_counts: Sequence[int] = (5, 9, 15, 29)) -> pd.DataFrame:
        return quadrature_convergence_report(
            self.spec,
            max(self.beta_values),
            point_counts=point_counts,
            method=self.integration_method,
        )


__all__ = [
    "QuenchedFreeEnergyStudy",
]
