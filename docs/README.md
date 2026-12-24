# Documentation index

Reference guides for `gauge_simulation` (for runnable examples,
see [`notebooks/tutorials/`](../notebooks/tutorials/README.md),
[`notebooks/paper_1_thermal_ite/`](../notebooks/paper_1_thermal_ite/README.md) and
[`notebooks/paper_2_quenched_classes/`](../notebooks/paper_2_quenched_classes/README.md)).

## Getting started & concepts

| Document | Contents |
|---|---|
| [guide.md](guide.md) | Overview, basic simulation, gauge classes, CLI, saved outputs, package architecture and class diagrams |
| [concepts.md](concepts.md) | Plain-language glossary (branches, gauge classes, annealed vs quenched, distances) |
| [circuit_architectures.md](circuit_architectures.md) | Coherent reuse, fresh trajectory, measure-reset, and persistent records |
| [gauge_classes.md](gauge_classes.md) | Step-by-step decoding from measured Qiskit bitstrings to flux classes |

## Conventions, physics & hardware

| Document | Contents |
|---|---|
| [conventions.md](conventions.md) | Term ordering, signs, elementary angles, and Qiskit bit-order conventions |
| [physics.md](physics.md) | Planted one-step reference model, heavy-hex primitives, gate orders, and readout mitigation |
| [hardware.md](hardware.md) | IBM heavy-hex and IonQ runbook, safety rules, run directories, CLI, and method API |

## Method-specific code & output schemas

| Document | Contents |
|---|---|
| [thermal_ite.md](thermal_ite.md) | `thermal_ite`: TFIM and XY thermal curves of Cuomo & van Leeuwen (2026), and how they use the shared code |
| [quenched_classes.md](quenched_classes.md) | `quenched_classes`: map from Adisa & Cuomo (2026) results to functions, CSV tables, and figures |
| [data_dictionary.md](data_dictionary.md) | Every column of the tables of `gauge-ite run --save`, `classify`, `quickstart`, `draw`, and `paper` |
