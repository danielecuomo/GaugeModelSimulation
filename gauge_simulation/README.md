# `gauge_simulation`

The shared code sits at this level; two subpackages hold what only one method needs.

| Folder | Contents |
|---|---|
| this folder | Shared code: models and lattices, circuits (`circuits/`, `heavy_hex/`), execution (`executors/`, `backends/`), run directories (`runs/`), readout mitigation (`mitigation/`), exact thermodynamics, and the `gauge-ite` command line |
| [`thermal_ite/`](thermal_ite/) | Ground-state energies and thermal curves of the TFIM and XY models by imaginary-time evolution (Cuomo & van Leeuwen, 2026); see [docs/thermal_ite.md](../docs/thermal_ite.md) |
| [`quenched_classes/`](quenched_classes/) | Operator certification, the quenched free-energy study, and the tables and figures of Adisa & Cuomo (2026); see [docs/quenched_classes.md](../docs/quenched_classes.md) |

The shared code never imports `thermal_ite` or `quenched_classes`. The full architecture
table and the class diagrams are in [docs/guide.md](../docs/guide.md#package-architecture).
