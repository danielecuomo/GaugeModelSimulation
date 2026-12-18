# Changelog

Notable changes to `gauge_simulation`, newest first, in the format of
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

### Breaking changes

- The notebooks of Cuomo & van Leeuwen (2026) moved to
  [`notebooks/paper_1_cuomo_2026_ite/`](notebooks/paper_1_cuomo_2026_ite/README.md), and
  `examples/` and `notebooks/ancilla_resolved/` were replaced by
  [`notebooks/tutorials/00_basic_tutorial.ipynb`](notebooks/tutorials/00_basic_tutorial.ipynb).
- Five thin wrappers were removed; call what they wrapped: `run_ibm_sampler` (module
  `backends.ibm` removed) → `IBMRuntimeExecutor(..., submit=True).run(bundle, basis=...)`;
  `run_quantinuum` (module `backends.quantinuum` removed) →
  `QuantinuumExecutor(backend, ...).run(bundle, basis=...)`;
  `sampled_record_probabilities` → `decode_counts(bundle, sampled_counts(bundle, ...))`;
  `BetaSweepStudy` and `ArchitectureComparisonStudy` → a loop over
  `GaugeITEExperiment(...).run(...)`.
- Each measurement basis now gets its own simulator seed, so seeded samples differ from
  earlier versions. Exact simulations of larger circuits are more accurate (Aer MPS
  `chop_threshold=1e-30`).
- Two unused aliases were removed: the module `gauge_simulation.legacy` (import from
  `gauge_simulation`) and `supports_measure_reset` (use `supports_dynamic_circuits`).

### Added

- Hardware workflows for IBM Quantum (SWAP-free heavy-hex circuits with calibration-aware
  placement) and IonQ, with offline compilation, dry runs, and QPU-time estimates; see
  [docs/hardware.md](docs/hardware.md).
- Readout-error mitigation, a correlated-flip diagnostic, and `DeviceLikeEmulator`.
- Run directories (`Run`), `gauge-ite heavy-hex`, `gauge-ite jobs`, and the `run` options
  `--dry-run`, `--format`, and `--provider-option`.
- General lattices (`GraphLattice`) and the closed-form planted reference model
  (`PlantedExecutor`).
- Reproduction of Adisa & Cuomo (2026): `gauge-ite paper`, three notebooks, and five
  reference docs.
- Executed tutorials (`notebooks/tutorials/00–08`), a [docs index](docs/README.md),
  [CONTRIBUTING.md](CONTRIBUTING.md), [tools/](tools/README.md), and CI on Python 3.11–3.14.

### Changed

- `CITATION.cff` is valid CFF 1.2.0 and lists Adisa & Cuomo (2026) as a reference.
