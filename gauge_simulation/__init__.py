"""Gauge-invariant imaginary-time simulation.

The historic TFIM/XY API remains available at the package root so the
published notebooks keep working.  The explicit TFIM extension is available
as :mod:`gauge_simulation.ancilla_resolved`.
"""

from importlib.metadata import PackageNotFoundError, version as _package_version

from .hamiltonian import GaugeModel
from . import models
from . import plotting
from . import ancilla_resolved

try:
    __version__ = _package_version("gauge_simulation")
except PackageNotFoundError:  # pragma: no cover - uninstalled source checkout
    __version__ = "0.0.0+unknown"

__all__ = ["GaugeModel", "__version__", "ancilla_resolved", "models", "plotting"]
