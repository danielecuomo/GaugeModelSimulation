# Changelog

Notable changes to `gauge_simulation`, newest first, in the format of
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/). The log starts with the work
that reaches `main` through pull request #8; older changes are in the git history.

## [Unreleased]

### Breaking changes

Compared with `main` at `3401ae9`. Apart from the items below, every public module,
function, class, constructor, and `gauge-ite` command and option of `main` still exists
with the same parameters and defaults. Install requirements only widen: Python 3.14 is
now allowed, and there are new optional extras.

- **Published notebooks moved.** The seven notebooks of Cuomo & van Leeuwen (2026) moved,
  unchanged, from `notebooks/` to
  [`notebooks/paper_1_cuomo_2026_ite/`](notebooks/paper_1_cuomo_2026_ite/README.md).
  Links to the old paths break.
- **Examples merged into one notebook.** The six `examples/*.py` scripts and the six
  matching notebooks `notebooks/ancilla_resolved/01–06` are replaced by
  [`notebooks/tutorials/00_basic_tutorial.ipynb`](notebooks/tutorials/00_basic_tutorial.ipynb),
  which covers the same six topics.
  `notebooks/ancilla_resolved/00_from_legacy_to_ancilla_resolved.ipynb` is now the section
  [Comparing with the legacy API](docs/ancilla_resolved.md#comparing-with-the-legacy-api).
- **Four unused helpers removed.** Each was a thin wrapper around code that remains; call
  that code instead. The replacements also work on `main`, so code can be migrated before
  upgrading.

  | Removed from `gauge_simulation.ancilla_resolved` | Replacement |
  |---|---|
  | `backends.ibm.run_ibm_sampler(bundle, backend, basis, shots, optimization_level)`; the module `backends.ibm` is gone | `IBMRuntimeExecutor(backend=backend, shots=shots, optimization_level=optimization_level, submit=True).run(bundle, basis=basis)`. Pass the helper's defaults explicitly if you relied on them (`basis="ancilla"`, `shots=4096`, `optimization_level=1`; the executor's own default level is 3). It returns the `CircuitExecution` whose fields the helper copied into a dict (`job_id`, `counts`, `register_counts`, `transpiled_circuit`, `metadata`). |
  | `backends.sampled_record_probabilities(bundle, shots, seed)` | `decode_counts(bundle, sampled_counts(bundle, basis="ancilla", shots=shots, seed=seed))` |
  | `BetaSweepStudy(spec, protocol, beta_values, execution, observable).run()` | `[GaugeITEExperiment(spec, dataclasses.replace(protocol, beta=b), execution=execution).run(observable) for b in beta_values]` |
  | `ArchitectureComparisonStudy(spec, protocol, execution, architectures, observable).run()` | `{a: GaugeITEExperiment(spec, dataclasses.replace(protocol, architecture=a), execution=execution).run(observable) for a in architectures}` |

  Imports: `from gauge_simulation.ancilla_resolved import GaugeITEExperiment, decode_counts`,
  `from gauge_simulation.ancilla_resolved.backends import sampled_counts`, and
  `from gauge_simulation.ancilla_resolved.executors.ibm import IBMRuntimeExecutor`.
- **Same seed, different samples.** Each measurement basis now gets its own simulator
  seed, derived from `seed`. On `main` every basis reused one seed, which correlates the
  samples of different bases (in circuits with mid-circuit measurements, Aer seeds shot
  *k* with `seed + k`). Seeded finite-shot results therefore differ from `main` within
  statistical error: plain `gauge-ite run` (seed 2026) gives class counts 2187/1909 on
  `main` and 2230/1866 now. The seed change does not affect exact probabilities.
- **Exact results of larger circuits.** The default Aer matrix-product-state simulator now
  uses `chop_threshold=1e-30`. Aer's default (1e-8), used on `main`, can bias exact results
  of larger circuits: −1.5e-3 in the energy of a 24-qubit circuit at β = 1.5. Small
  lattices are unaffected (bit-identical for 2×2 at β = 0.75 and 2×3 at β = 1.5).

### Added

- **Hardware workflows** for IBM Quantum and IonQ: SWAP-free heavy-hex circuits with
  calibration-aware placement, offline compilation, dry runs, and QPU-time estimates. The
  new IonQ executor has the same submission lock as the IBM one (`submit=False` by
  default). See [docs/hardware.md](docs/hardware.md).
- **Readout-error mitigation** from calibration snapshots or same-job calibration circuits,
  a correlated-flip diagnostic, and `DeviceLikeEmulator` for local device-like runs.
- **Run directories** managed by `Run` (create, submit, refresh, fetch, analyse), the
  commands `gauge-ite heavy-hex` and `gauge-ite jobs status|fetch|analyse`, and the `run`
  options `--dry-run`, `--format {json,text}`, and `--provider-option`.
- **General lattices** (`GraphLattice`, `TFIMSpec.from_graph`) and the closed-form planted
  reference model (`PlantedExecutor`).
- **Reproduction of Adisa & Cuomo (2026)**, ported with permission from
  `GaugeModelClassification` v0.2.0: `gauge-ite paper`, `reproduce_paper_results`, three
  executed notebooks, and five reference documents.
- **Tutorials, documentation, and project files:** the executed tutorials
  `notebooks/tutorials/00–08` (real-hardware steps are shown in cells that are not run), a
  documentation index ([docs/README.md](docs/README.md)), [CONTRIBUTING.md](CONTRIBUTING.md),
  [tools/](tools/README.md), this changelog, and CI on Python 3.11–3.14 with a weekly run of
  the slow tests.

### Changed

- `gauge-ite run --provider` also accepts `ionq` and `planted`.
- `executors/ibm.py` became the subpackage `executors/ibm/`; its import path and public
  names are unchanged.
- `gauge_simulation.ancilla_resolved.__version__` comes from the package metadata
  (`1.1.0`); on `main` it was the hard-coded `0.3.0`.
- Count dictionaries (`CircuitExecution.counts`) have sorted keys.
- `CITATION.cff` now validates against the CFF 1.2.0 schema (`article-number`, which is not
  a CFF key, became `start`), adds a title, the license, the repository and a third author,
  and lists Adisa & Cuomo (2026) as a reference.
