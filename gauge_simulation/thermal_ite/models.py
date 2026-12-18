# gauge_simulation/thermal_ite/models.py

from __future__ import annotations

import math

import psutil

from ..topology import RectangularLattice
from .hamiltonian import GaugeModel


def get_system_qubit_limit(memory_factor: float = 0.75) -> int:
    """
    Get the maximum number of qubits the local system can reasonably simulate
    based on available memory (RAM)

    Args:
        memory_factor (float): Fraction of the available RAM to dedicate to the
                               simulation (setting it to 75% by default)

    Returns:
        int: The maximum safe number of qubits that can be run for the simulation
    """
    # Get the available memory in bytes
    available_mem_bytes = psutil.virtual_memory().available

    # Get fraction of memory to use
    safe_mem_bytes = available_mem_bytes * memory_factor

    # Convert available memory to qubits
    # For N qubits, there are 2^N amplitudes, each amp takes about 16 bytes
    # total_memory = 16 * 2 ** N
    max_safe_qubit = math.floor(math.log2(safe_mem_bytes / 16))

    return max_safe_qubit

def build_hamiltonian(
    model: str,
    lattice_size: list[int],
    trotter_steps: int = 2,
) -> GaugeModel:
    """
    Initialize a GaugeModel for the TFIM or the XY model.

    Parameters
    ----------
    model : "tfim" or "xy"
    lattice_size  : A list containing [rows, cols].
        [rows, cols]; e.g. [1, 3] for a 3-site 1D chain, or [2, 2] for a 4-site 2D lattice.
        This must be a 2-element iterable defining the lattice dimensions.
    trotter_steps : int
        Number of Trotter steps used in the imaginary-time evolution (ITE) circuit.

    Returns
    -------
    GaugeModel
        Object containing methods for both exact diagonalization and 
        circuit-based simulation (ITE).
    
    Raises
    ------
    ValueError
        If the total number of qubits exceeds 20.
    """
    if not (isinstance(lattice_size, list) and len(lattice_size) == 2):
        raise ValueError("lattice_size must be a list of two integers [rows, cols].")
    
    rows, cols = lattice_size

    if not (isinstance(rows, int) and isinstance(cols, int) and rows > 0 and cols > 0):
        raise ValueError("Both rows and cols must be positive integers.")

    model_low = model.lower()
    if model_low not in ("tfim", "xy"):
        raise ValueError("model must be 'tfim' or 'xy'.")

    # Register: system, one ancilla per Hamiltonian term, purification
    num_qubits = rows * cols
    num_bonds = len(RectangularLattice(rows, cols).edges)
    num_terms = num_qubits + num_bonds if model_low == "tfim" else 2 * num_bonds
    total_num_qubits = 2 * num_qubits + num_terms

    # Check for simulation feasibility; good when running on a low-end to mid-range PC
    local_system_limit = get_system_qubit_limit()
    if total_num_qubits > local_system_limit:
        raise ValueError(
            f"Total qubits required ({total_num_qubits}) exceeds local system limit ({local_system_limit}). "
            "Simulation requires more memory than is currently available. "
            "Consider reducing lattice_size."
        )

    return GaugeModel(
        model=model_low,
        lattice_size=lattice_size,
        trotter_steps=trotter_steps,
    )
