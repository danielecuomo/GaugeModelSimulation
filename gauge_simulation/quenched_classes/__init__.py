"""Adisa & Cuomo (2026): gauge-flux classes, operator certification and quenched
free-energy reconstruction, with every table and principal figure of the paper.
"""

from .analysis import run_paper_analysis, save_result_tables
from .operational import operational_class_energy_sweep
from .reproduce import reproduce_paper_results
from .studies import QuenchedFreeEnergyStudy

__all__ = [
    "QuenchedFreeEnergyStudy",
    "operational_class_energy_sweep",
    "reproduce_paper_results",
    "run_paper_analysis",
    "save_result_tables",
]
