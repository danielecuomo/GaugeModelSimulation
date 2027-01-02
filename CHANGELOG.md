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

- `GaugeITEExperiment` and `gauge-ite run --observable energy` with `backend="auto"` measure
  Z and X on one IBM device. Before, each basis went to the device that was least busy then,
  so an energy could combine two devices.
- An IBM circuit compiled earlier is checked again right before it is sent. It is refused if
  its device is not operational now, or if IBM gives no current calibration. If a coupler or
  qubit that it uses broke since, `submit_run` compiles it again, and refuses it if it still
  uses that part (as heavy-hex circuits do, and usually those with a fixed `initial_layout`);
  before, it was sent.
- If `gauge-ite heavy-hex --submit` or an experiment file stops after its first job, the error
  says which jobs were sent and how to send only the rest. Repeating the command could send,
  and pay for, all of them again. An energy that stops after its Z job names that job too.
- Aer runs save their counts per classical register, as IBM, IonQ and planted runs do.
- A seeded run on an Aer simulator of a device repeats exactly; its compilation had no seed.
- `unique_records` and `observed_records` count measured records; in Z and X runs they also
  counted the system bits.
- Everything that reads counts refuses values that are no number of shots (negative, fractional,
  text) and binary keys of the wrong length; missing bits were taken as zeros.
- Gauge classes without shots are no longer left out silently: `classes_in_one_basis` lists the
  classes that were measured in only one basis, `probability_diagnostics` gives a class without
  shots probability 0, and the class plots show it. It refuses a β without exact values, which
  it left out.
- An unknown energy error stays unknown (NaN) in the free energies; it became 0.
- β = NaN, ∞, `True` or below 0 and fractional `steps` are refused everywhere, also in the
  curves and circuits of `thermal_ite`. Class tables refuse repeated β values.
- `gauge-ite quickstart` works for several steps and names what it leaves out, and
  `plot_flux_lattice` works for graph lattices.
- `thermal_ite`: curves and plots work for one or two β values and without a converged fit,
  `GaugeModel` refuses unknown models (they gave the XY model), `plot_circuit` shows its drawing
  in Jupyter, and it and `plot_simulation_results` save the figure when they get a `filename`.
- Readout-error mitigation works without saved predictions and for several steps. A job is
  corrected with the readout errors that its device had when it was sent. If they could not be
  read then, the analysis says so and does not use the old ones. `gauge-ite heavy-hex` on a
  device says when its jobs do not measure these errors themselves (`--readout-calibration`).
