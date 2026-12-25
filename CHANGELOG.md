# Changelog

Notable changes to `gauge_simulation`, newest first, in the format of
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

### Breaking changes

- The package layout changed:
  - the shared code moved up from `gauge_simulation.ancilla_resolved` to `gauge_simulation`
    (for example `from gauge_simulation import TFIMSpec`);
  - the TFIM/XY API of Cuomo & van Leeuwen (2026) moved to `gauge_simulation.thermal_ite`
    (`from gauge_simulation.thermal_ite import models, plotting`); `gauge_simulation.core` is
    gone, and `GaugeModel.circuit(beta)` replaces `GaugeModel.qc` and `GaugeModel.params`;
  - the reproduction of Adisa & Cuomo (2026) moved to `gauge_simulation.quenched_classes`
    (`reproduce_paper_results`, `run_paper_analysis`, `save_result_tables`,
    `QuenchedFreeEnergyStudy`, `operational_class_energy_sweep`), and
    `ancilla_resolved.paper` is now `quenched_classes.analysis`;
  - `ancilla_resolved.estimators` (`effective_sample_size`, `reweight_class_observables`) was
    removed; nothing used it.
- The notebooks of Cuomo & van Leeuwen (2026) moved to
  [`notebooks/paper_1_thermal_ite/`](notebooks/paper_1_thermal_ite/README.md), and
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
- `gauge-ite jobs submit` sends the jobs that a saved run still needs, and `gauge-ite jobs
  list` shows the runs of a folder. In Python, `executor_for_run(manifest, submit=True)`
  gives the executor for it.
- General lattices (`GraphLattice`) and the closed-form planted reference model
  (`PlantedExecutor`).
- Reproduction of Adisa & Cuomo (2026): `gauge-ite paper`, three notebooks
  ([`notebooks/paper_2_quenched_classes/`](notebooks/paper_2_quenched_classes/README.md)),
  and five reference docs.
- Executed tutorials (`notebooks/tutorials/00–08`), a [docs index](docs/README.md),
  [CONTRIBUTING.md](CONTRIBUTING.md), [tools/](tools/README.md), and CI on Python 3.11–3.14.

### Changed

- `CITATION.cff` is valid CFF 1.2.0 and lists Adisa & Cuomo (2026) as a reference.
- With `rerun`, a run on a local backend simulates only the bases it names and those without
  counts. It simulated all bases again.
- A `DeviceLikeEmulator` with other noise options than the default is called
  `emulator_<device>_custom`. To continue a run that an earlier version saved with such an
  emulator, give it the old name: `name="emulator_<device>"`.
