# Documentation index

Reference guides for `gauge_simulation.ancilla_resolved` (for runnable examples,
see [`notebooks/tutorials/basics/`](../notebooks/tutorials/basics),
[`notebooks/tutorials/hardware/`](../notebooks/tutorials/hardware/README.md), and
[`notebooks/paper_2_adisa_2026_quenched/`](../notebooks/paper_2_adisa_2026_quenched/README.md)).

## Getting started & concepts

| Document | Contents |
|---|---|
| [ancilla_resolved.md](ancilla_resolved.md) | Extension overview, legacy API comparison, basic simulation, CLI, saved outputs, and package architecture |
| [concepts.md](concepts.md) | Plain-language glossary (branches, gauge classes, annealed vs quenched, distances) |
| [circuit_architectures.md](circuit_architectures.md) | Coherent reuse, fresh trajectory, measure-reset, and persistent records |
| [gauge_classes.md](gauge_classes.md) | Step-by-step decoding from measured Qiskit bitstrings to flux classes |

## Conventions, physics & hardware

| Document | Contents |
|---|---|
| [conventions.md](conventions.md) | Term ordering, signs, elementary angles, and Qiskit bit-order conventions |
| [physics.md](physics.md) | Planted one-step reference model, heavy-hex primitives, gate orders, and readout mitigation |
| [hardware.md](hardware.md) | IBM heavy-hex and IonQ runbook, safety rules, run directories, CLI, and method API |

## Adisa & Cuomo (2026) & output schemas

| Document | Contents |
|---|---|
| [paper_code_map.md](paper_code_map.md) | Mapping from Adisa & Cuomo (2026) results to package functions, CSV tables, and figures |
| [data_dictionary.md](data_dictionary.md) | Column definitions for `gauge-ite run --save`, `classify`, and paper tables |
