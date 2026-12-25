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
- General lattices (`GraphLattice`) and the closed-form planted reference model
  (`PlantedExecutor`).
- Reproduction of Adisa & Cuomo (2026): `gauge-ite paper`, three notebooks
  ([`notebooks/paper_2_quenched_classes/`](notebooks/paper_2_quenched_classes/README.md)),
  and five reference docs.
- Executed tutorials (`notebooks/tutorials/00–08`), a [docs index](docs/README.md),
  [CONTRIBUTING.md](CONTRIBUTING.md), [tools/](tools/README.md), and CI on Python 3.11–3.14.

### Changed

- `CITATION.cff` is valid CFF 1.2.0 and lists Adisa & Cuomo (2026) as a reference.

### Fixed

- Wrong settings are refused where they come in, instead of being rounded, ignored or run:
  `shots`, `seed` and `optimization_level` that are not whole numbers, couplings that are not
  finite, wrong values in experiment files and in `gauge-ite paper --config`, and `input` or
  `protocol` in an experiment file where no patch uses them. Numbers given as text (`"4096"`)
  are refused too, and `1e4` or `10000.0` is accepted for shots only.
- An experiment that gets its own `executor` no longer records the default Aer settings:
  `execution_config` and `result.config.execution` are `None`.
- `save_circuit` keeps names with dots apart (`beta_0.25` and `beta_0.75` were both saved as
  `beta_0`), and saved JSON files have `null` where they had `Infinity` or `NaN`.
- `gauge-ite classify` reads the `counts/<basis>.json` files of a run folder, with the lattice
  and the protocol of that run. `with_protocol` drops `basis_bits` when it changes to another
  input.
- `gauge-ite account` hides the passwords of proxies too.
- `requirements.txt` lists all dependencies (`pandas` and `pylatexenc` were missing).
