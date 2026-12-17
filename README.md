# Quantum simulation in imaginary time for gauge-invariant models

[![DOI](https://img.shields.io/badge/DOI-10.1088%2F1402--4896%2Fae4dce-blue)](https://doi.org/10.1088/1402-4896/ae4dce)
[![Qiskit](https://img.shields.io/badge/Qiskit-Mentorship-6929C4)](https://github.com/qiskit-advocate/qamp-2025/issues/5)
![Python](https://img.shields.io/badge/Python-3.11--3.14-3776AB?logo=python&logoColor=white)
![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)
[![Qiskit Ecosystem](https://qisk.it/e-0747c243)](https://qisk.it/e)


This repository implements imaginary-time quantum simulation for
gauge-invariant spin models and thermal-average estimation.

### APIs at a glance

| Path | Entry point | Use it for | Saved outputs | Start here |
|---|---|---|---|---|
| **Legacy TFIM/XY** *(Cuomo & van Leeuwen, 2026)* | `gauge_simulation.models` (also `gauge_simulation.legacy`) | Reproducing the original published notebooks and simulating the **XY** model | None (in-memory) | [`paper_1_cuomo_2026_ite/`](notebooks/paper_1_cuomo_2026_ite/README.md) |
| **Ancilla-resolved core** *(Adisa & Cuomo, 2026)* | `gauge_simulation.ancilla_resolved` (`TFIMSpec`, `ITEProtocol`, `GaugeITEExperiment`), `gauge-ite` | TFIM circuits with explicit ancilla records, gauge-flux classification, class thermodynamics, quenched reconstruction, and local Aer simulation | Optional flat folder via `gauge-ite run --save` ([schema](docs/data_dictionary.md)) | [Extension guide](docs/ancilla_resolved.md), [`00_basic_tutorial.ipynb`](notebooks/tutorials/00_basic_tutorial.ipynb) |
| **Hardware & run workflow** *(extends `ancilla_resolved`)* | `heavy_hex`, `IBMRuntimeExecutor`, `IonQExecutor`, `runs` (`Run` / `create_run`), `tools/run_experiment.py`, `gauge-ite heavy-hex` / `jobs` | SWAP-free IBM heavy-hex embeddings, IonQ execution, offline dry runs, readout mitigation, and resumable remote jobs | Structured `runs/<run_id>/` directory with manifest, calibration & job IDs ([schema](docs/hardware.md)) | [Hardware runbook](docs/hardware.md), [`tutorials/`](notebooks/tutorials/README.md) (`01–08`) |

The Adisa & Cuomo (2026) code and the current hardware workflow share the same
`gauge_simulation.ancilla_resolved` package (no separate migration needed).
Most `ancilla_resolved` workflow steps accept both module functions and compact
[method-style](docs/hardware.md#method-style) calls (e.g. `Run.create`,
`HoneycombEmbedding.from_backend`, `result.direct_energy()`).  For a
side-by-side comparison with the legacy API, see
[comparing with the legacy API](docs/ancilla_resolved.md#comparing-with-the-legacy-api).

<p align="center">
  <img src="https://github.com/user-attachments/assets/f941d69b-26e8-4fc3-8688-a06b39ce46ed" width="350" alt="Description">
  <img src="https://github.com/user-attachments/assets/e4a8e1ce-cea8-42ba-a1a2-1c562cac03f4" width="350" alt="Description">
</p>

### Ground–State Evaluation (legacy API)

The package allows you to obtain both the **approximate** ground–state energy
(from the circuit-based imaginary–time method) and the **exact** ground–state
energy (from diagonalization of the stored Hamiltonian operator). 
See [`Notebook_Implementation_v1_1.ipynb`](notebooks/paper_1_cuomo_2026_ite/Notebook_Implementation_v1_1.ipynb) for thermal averages, free energy, entropy, and variance.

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
dependencies, so the notebooks can import `gauge_simulation` directly:

```bash
pip install -e ".[ionq,test]"   # or `pip install -e .` without the IonQ provider and pytest
```

`requirements.txt` pins the exact versions the original notebooks were tested
with on Python 3.12. Some of them (NumPy 1.26.4, SciPy 1.13.1) have no prebuilt
packages for Python 3.13 or later, so pip tries to compile SciPy and fails
without a Fortran compiler. Use it on Python 3.12 only:
`pip install -r requirements.txt && pip install -e .`

Upgrading from an earlier version? [CHANGELOG.md](CHANGELOG.md) lists the breaking
changes and what to use instead.

## Repository layout

Most users only need `gauge_simulation/`, `notebooks/`, and `docs/` (plus the
installed `gauge-ite` CLI). `tools/` holds auxiliary maintenance and offline
validation scripts, and `tests/` is the test suite.

| Path | Contents |
|---|---|
| `gauge_simulation/` | The package: the legacy TFIM/XY API and the `ancilla_resolved` extension |
| `notebooks/tutorials/` | Nine executed tutorials (`00–08`): core API tour (`00`) through offline hardware-pilot rehearsal (`01–08`) |
| `notebooks/paper_1_cuomo_2026_ite/` | Original legacy TFIM/XY notebooks (Cuomo & van Leeuwen, *Phys. Scr.* 2026) |
| `notebooks/paper_2_adisa_2026_quenched/` | Quickstart, executed 47-cell teaching walkthrough, reproduction notebook, and `configs/paper_2x3.json` (Adisa & Cuomo, arXiv:2610.38707) |
| [`docs/`](docs/README.md) | Extension guide, concepts, gauge classes, data dictionary, paper-code map, conventions, physics, hardware guide |
| [`tools/`](tools/README.md) | Auxiliary maintenance & offline validation scripts (notebook re-execution, doc-benchmark sweeps, plus the `run_experiment.py` JSON batch runner and `configs/`) |
| `tests/` | The test suite: `python -m pytest` |
| [`CHANGELOG.md`](CHANGELOG.md) | Notable changes, with the breaking ones and what to use instead |

The notebooks in `tutorials/` and `paper_2_adisa_2026_quenched/` are stored with their outputs, so they
can be read on GitHub without running anything.

## Legacy notebooks (Cuomo & van Leeuwen, 2026)

The original notebooks live in [`notebooks/paper_1_cuomo_2026_ite/`](notebooks/paper_1_cuomo_2026_ite/README.md), unchanged:

- [`Notebook_Implementation_v1_1.ipynb`](notebooks/paper_1_cuomo_2026_ite/Notebook_Implementation_v1_1.ipynb)
  is the object-oriented TFIM/XY workflow;
- [`Notebook_Theory_v1.ipynb`](notebooks/paper_1_cuomo_2026_ite/Notebook_Theory_v1.ipynb) documents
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

For a guided tour of energy estimation, circuit architectures, record
classification, class thermodynamics, quenched reconstruction, and backend
selection, open [`00_basic_tutorial.ipynb`](notebooks/tutorials/00_basic_tutorial.ipynb).
For a direct side-by-side comparison with the legacy API, see
[comparing with the legacy API](docs/ancilla_resolved.md#comparing-with-the-legacy-api).

The command-line entry point is also available after installation:

```bash
gauge-ite run --rows 2 --cols 2 --beta 0.75 --observable energy
```

For the complete ancilla-resolved API, thermodynamics, and hardware workflow,
see [the extension guide](docs/ancilla_resolved.md).

## Tutorials

[`notebooks/tutorials/`](notebooks/tutorials/README.md) holds nine sequential notebooks (`00–08`),
all stored **with their outputs**, each run top to bottom in one fresh kernel: the basic core-API
tour (`00`), then the one-step instrument, a 2×2 lattice
end to end, the planted reference model, the heavy-hex plan on FakeFez, the run lifecycle on a
local noise simulator, the device-like emulator study, experiment files with preflight, and a
rehearsal of the hardware pilot on a local noise model. Nothing in them contacts a QPU.
`python tools/execute_notebooks.py` re-executes them alongside the notebooks in
`notebooks/paper_2_adisa_2026_quenched/` (needs the `notebook` extra).

## Quenched-thermodynamics paper reproduction (Adisa & Cuomo, 2026)

The numerical tables, plots, and walkthrough for *Quenched Thermodynamics from
Ancilla-Assisted Imaginary-Time Evolution* (Adisa & Cuomo, [arXiv:2610.38707](https://arxiv.org/abs/2610.38707))
can be regenerated from this repository. The workflow is part of the package
(`gauge-ite paper`, `reproduce_paper_results`); the notebooks, config and docs
below are in the repository only:

```bash
gauge-ite paper --output artifacts/paper
```

- **Notebooks & config:** [`notebooks/paper_2_adisa_2026_quenched/`](notebooks/paper_2_adisa_2026_quenched/README.md) — `quickstart.ipynb`,
  `teaching_walkthrough.ipynb` (fully executed), `paper_reproduction.ipynb`, and `configs/paper_2x3.json`.
- **Docs:** [paper-to-code map](docs/paper_code_map.md), [concepts](docs/concepts.md),
  [circuit architectures](docs/circuit_architectures.md), [gauge classes](docs/gauge_classes.md),
  and [data dictionary](docs/data_dictionary.md).

## Hardware runs

- Docs: [conventions](docs/conventions.md) (terms, signs, angles, bits), [physics](docs/physics.md) (planted reference model, heavy-hex primitive, input choice, readout mitigation with same-job calibration), [hardware](docs/hardware.md) (providers, run directories, submission, [method style](docs/hardware.md#method-style)).
- Notebooks: [`03_planted_reference_model.ipynb`](notebooks/tutorials/03_planted_reference_model.ipynb) (closed-form reference), [`04_heavy_hex_plan_on_fake_fez.ipynb`](notebooks/tutorials/04_heavy_hex_plan_on_fake_fez.ipynb) (SWAP-free heavy-hex plan; broken couplers are avoided) and [`08_pilot_rehearsal.ipynb`](notebooks/tutorials/08_pilot_rehearsal.ipynb) (the pilot end to end on a local FakeFez noise model).
- [`tools/device_like_emulator.py`](tools/device_like_emulator.py) runs a patch on `DeviceLikeEmulator` (asymmetric readout, idle relaxation scheduled as late or as soon as possible) and compares inputs, raw and readout-mitigated, for either heavy-hex gate order.
- Executors submit nothing unless created with `submit=True`; credentials stay out of code (IBM: a saved Runtime profile; IonQ: `IONQ_API_KEY`).

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md) for the development setup, test and lint commands, notebook checks, and pull-request guidelines.
