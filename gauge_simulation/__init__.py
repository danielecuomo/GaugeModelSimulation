"""Gauge-invariant imaginary-time simulation.

The TFIM/XY API (:mod:`gauge_simulation.models`, :mod:`gauge_simulation.plotting`)
is at the package root; the ancilla-resolved TFIM extension is
:mod:`gauge_simulation.ancilla_resolved`.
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
