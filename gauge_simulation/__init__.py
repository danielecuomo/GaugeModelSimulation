"""Imaginary-time and gauge-class simulation tools.

The shared code lives at the top of the package. Two subpackages hold what only
one paper needs: :mod:`gauge_simulation.thermal_ite` (Cuomo & van Leeuwen, 2026) and
:mod:`gauge_simulation.quenched_classes` (Adisa & Cuomo, 2026).

Hardware-provider imports stay optional: importing ``gauge_simulation`` exposes the
mathematical and circuit-building API without opening a provider session or
configuring Matplotlib.
"""

from importlib.metadata import PackageNotFoundError, version as _package_version

from .branches import BranchRecord, record_from_bits, record_from_signs
from .circuits import CircuitBundle
from .config import ExecutionConfig, ExperimentConfig
from .execution import CircuitExecution, decode_counts, run_aer_experiment
from .experiments import ExperimentResult, GaugeITEExperiment
from .executors import (
    AerExecutor,
    BackendExecutor,
    ExecutionJob,
    IBMRuntimeExecutor,
    IonQExecutor,
    create_executor,
)
from .heavy_hex import HoneycombEmbedding
from .runs import (
    Run,
    RunManifest,
    analyse_run,
    create_run,
    fetch_results,
    load_run,
    rebuild_bundle,
    run_experiment_file,
    run_preflight,
    submit_run,
)
from .measurements import conditioned_energy_from_counts
from .models import TFIMSpec, Term
from .protocols import ITEProtocol
from .simulation import clean_ground_energy, clean_spectrum, clean_thermodynamics
from .thermodynamics import (
    quadrature_convergence_report,
    quenched_free_energy_summary,
    reconstruct_class_log_partitions,
)
from .mitigation import ReadoutErrors, ReadoutMitigator
from .planted import PlantedExecutor
from .topology import GraphLattice, RectangularLattice

__all__ = [
    "BranchRecord",
    "CircuitBundle",
    "CircuitExecution",
    "ExecutionConfig",
    "ExecutionJob",
    "ExperimentConfig",
    "ExperimentResult",
    "GaugeITEExperiment",
    "GraphLattice",
    "HoneycombEmbedding",
    "IBMRuntimeExecutor",
    "ITEProtocol",
    "IonQExecutor",
    "PlantedExecutor",
    "ReadoutErrors",
    "ReadoutMitigator",
    "RectangularLattice",
    "Run",
    "RunManifest",
    "TFIMSpec",
    "Term",
    "AerExecutor",
    "BackendExecutor",
    "analyse_run",
    "clean_ground_energy",
    "clean_spectrum",
    "clean_thermodynamics",
    "decode_counts",
    "conditioned_energy_from_counts",
    "create_executor",
    "create_run",
    "fetch_results",
    "load_run",
    "quadrature_convergence_report",
    "quenched_free_energy_summary",
    "record_from_bits",
    "record_from_signs",
    "rebuild_bundle",
    "reconstruct_class_log_partitions",
    "run_aer_experiment",
    "run_experiment_file",
    "run_preflight",
    "submit_run",
]

try:
    __version__ = _package_version("gauge_simulation")
except PackageNotFoundError:  # pragma: no cover - uninstalled source checkout
    __version__ = "0.0.0+unknown"
