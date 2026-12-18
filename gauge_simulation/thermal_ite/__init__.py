"""Cuomo & van Leeuwen (2026): imaginary-time thermal curves for the TFIM and XY models.

``build_hamiltonian`` returns a ``GaugeModel`` with exact and circuit-based ground-state
energies and thermal quantities; ``plot_simulation_results`` draws them.
"""

from .hamiltonian import GaugeModel
from .models import build_hamiltonian, get_system_qubit_limit
from .plotting import plot_simulation_results

__all__ = ["GaugeModel", "build_hamiltonian", "get_system_qubit_limit", "plot_simulation_results"]
