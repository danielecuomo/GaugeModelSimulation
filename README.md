# Quantum simulation in imaginary time for gauge-invariant models

[![DOI](https://img.shields.io/badge/DOI-10.1088%2F1402--4896%2Fae4dce-blue)](https://doi.org/10.1088/1402-4896/ae4dce)
[![Qiskit](https://img.shields.io/badge/Qiskit-Mentorship-6929C4)](https://github.com/qiskit-advocate/qamp-2025/issues/5)
![Python](https://img.shields.io/badge/Python-3.12%2B-3776AB?logo=python&logoColor=white)
![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)
[![Qiskit Ecosystem](https://qisk.it/e-0747c243)](https://qisk.it/e)


This repository contains Jupyter Notebooks for
simulating gauge-invariant models in imaginary time and computing thermal
averages.  It has two integrated paths:

- **Legacy TFIM/XY:** the original object-oriented API and published
  notebooks.  These remain stable for reproducibility.
- **Ancilla-resolved TFIM:** an explicit extension which retains every
  ancilla record, classifies gauge fluxes, and reconstructs
  class-conditioned thermodynamic quantities.

<p align="center">
  <img src="https://github.com/user-attachments/assets/f941d69b-26e8-4fc3-8688-a06b39ce46ed" width="350" alt="Description">
  <img src="https://github.com/user-attachments/assets/e4a8e1ce-cea8-42ba-a1a2-1c562cac03f4" width="350" alt="Description">
</p>

### Ground–State Evaluation

The package allows you to obtain both the **approximate** ground–state energy
(from the circuit-based imaginary–time method) and the **exact** ground–state
energy (from diagonalization of the stored Hamiltonian operator). 
Check `gauge_simulation_run.py` for other accessible quantities.

```python
from gauge_simulation import models

H = models.build_hamiltonian(model = "tfim", lattice_size=[1,3])

exact_groundstate = H.exact_ground_state()

approx_groundstate = H.approximate_ground_state()

print(f"Exact:  {exact_groundstate:.4f}")
print(f"Approx: {approx_groundstate:.4f}")
```

```text
Exact:  -2.7441
Approx: -2.5255
```

The bond parameters are currently set to π/4.

## Installation

Python 3.11 to 3.14. Install the package in editable mode with its
dependencies, so the example notebooks can import `gauge_simulation` directly:

```bash
pip install -e ".[ionq,test]"   # or `pip install -e .` without the IonQ provider and pytest
```

`requirements.txt` pins the exact versions the original notebooks were tested
with on Python 3.12. Some of them (NumPy 1.26.4, SciPy 1.13.1) have no prebuilt
packages for Python 3.13 or later, so pip tries to compile SciPy and fails
without a Fortran compiler. Use it on Python 3.12 only:
`pip install -r requirements.txt && pip install -e .`


## Legacy notebooks

The original notebooks remain in [`notebooks/`](notebooks), unchanged:

- [`Notebook_Implementation_v1_1.ipynb`](notebooks/Notebook_Implementation_v1_1.ipynb)
  is the object-oriented TFIM/XY workflow;
- [`Notebook_Theory_v1.ipynb`](notebooks/Notebook_Theory_v1.ipynb) documents
  the theoretical foundations; and
- the TFIM and XY notebooks retain the original model-specific derivations.

Imports such as `from gauge_simulation import models, plotting` remain
supported.  New code may make this choice explicit with
`gauge_simulation.legacy`.

## Ancilla-resolved TFIM extension

The successor implementation is an explicit subpackage:
`gauge_simulation.ancilla_resolved`.  It reuses the original TFIM
ancilla–Pauli primitive and adds configurable circuit architectures,
gauge-flux classification, class-conditioned observables, quenched
thermodynamic reconstruction, and modular simulator or hardware execution.

```python
from gauge_simulation.ancilla_resolved import (
    ExecutionConfig,
    GaugeITEExperiment,
    ITEProtocol,
    TFIMSpec,
)

spec = TFIMSpec.rectangular(rows=2, cols=2)
protocol = ITEProtocol(
    beta=0.75,
    angle_mapping="exact_kraus",
    architecture="coherent_reuse",
    input_mode="purification",
)
execution = ExecutionConfig(provider="aer", shots=4096, seed=2026)
result = GaugeITEExperiment(spec, protocol, execution=execution).run(
    "class_probabilities"
)
print(result.classes)
```

The ancilla-resolved notebooks are in
[`notebooks/ancilla_resolved/`](notebooks/ancilla_resolved).  They begin with
[`00_from_legacy_to_ancilla_resolved.ipynb`](notebooks/ancilla_resolved/00_from_legacy_to_ancilla_resolved.ipynb),
which compares the two APIs, then cover energy estimation, circuit
architectures, record classification, class thermodynamics, quenched
reconstruction, and backend selection.

The corresponding executable scripts remain in [`examples/`](examples).
The command-line entry point is also available after installation:

```bash
gauge-ite run --rows 2 --cols 2 --beta 0.75 --observable energy
```

For the complete ancilla-resolved API, thermodynamics, and hardware workflow,
see [the extension guide](docs/ancilla_resolved.md).

## Tutorials

[`notebooks/tutorials/`](notebooks/tutorials) holds seven notebooks stored **with their
outputs**, each run top to bottom in one fresh kernel: the one-step instrument, a 2×2 lattice
end to end, the planted reference model, the heavy-hex plan on FakeFez, the run lifecycle on a
local noise simulator, the device-like emulator study, and experiment files with preflight.
Nothing in them contacts a QPU. Re-execute them with `python scripts/execute_notebooks.py`
(needs the `notebook` extra).

## Hardware runs

- Docs: [conventions](docs/conventions.md) (terms, signs, angles, bits), [physics](docs/physics.md) (planted reference model, heavy-hex primitive, input choice, readout mitigation with same-job calibration), [hardware](docs/hardware.md) (providers, run directories, submission).
- Examples: [`07_planted_reference.py`](examples/07_planted_reference.py) (closed-form reference) and [`08_heavy_hex_plan.py`](examples/08_heavy_hex_plan.py) (SWAP-free heavy-hex plan; broken couplers are avoided).
- [`07_pilot_heavy_hex.ipynb`](notebooks/ancilla_resolved/07_pilot_heavy_hex.ipynb) rehearses the pilot end to end on a local FakeFez noise model.
- [`scripts/device_like_emulator.py`](scripts/device_like_emulator.py) runs a patch on `DeviceLikeEmulator` (asymmetric readout, idle relaxation scheduled as late or as soon as possible) and compares inputs, raw and readout-mitigated, for either heavy-hex gate order.
- Executors submit nothing unless created with `submit=True`; credentials stay out of code (IBM: a saved Runtime profile; IonQ: `IONQ_API_KEY`).
