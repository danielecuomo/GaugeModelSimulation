"""Imaginary-time and gauge-class simulation tools.

The package keeps hardware-provider imports optional. Importing
``gauge_simulation.ancilla_resolved`` therefore exposes the mathematical and circuit-building API
without opening a provider session or configuring Matplotlib.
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
from .operational import operational_class_energy_sweep
from .protocols import ITEProtocol
from .simulation import clean_ground_energy, clean_spectrum, clean_thermodynamics
from .studies import (
    QuenchedFreeEnergyStudy,
)
from .thermodynamics import (
    quadrature_convergence_report,
    quenched_free_energy_summary,
    reconstruct_class_log_partitions,
)
from .mitigation import ReadoutErrors, ReadoutMitigator
from .paper import run_paper_analysis, save_result_tables
from .planted import PlantedExecutor
from .topology import GraphLattice, RectangularLattice
from .workflows import reproduce_paper_results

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
    "QuenchedFreeEnergyStudy",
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
    "operational_class_energy_sweep",
    "quadrature_convergence_report",
    "quenched_free_energy_summary",
    "record_from_bits",
    "record_from_signs",
    "rebuild_bundle",
    "reconstruct_class_log_partitions",
    "reproduce_paper_results",
    "run_aer_experiment",
    "run_experiment_file",
    "run_paper_analysis",
    "run_preflight",
    "save_result_tables",
    "submit_run",
]

try:
    __version__ = _package_version("gauge_simulation")
except PackageNotFoundError:  # pragma: no cover - uninstalled source checkout
    __version__ = "0.0.0+unknown"
