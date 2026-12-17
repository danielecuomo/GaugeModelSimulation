# Tutorials: executed notebooks, one story

Nine notebooks (`00–08`) that start with a quick tour of `gauge_simulation.ancilla_resolved`
and then build up from the single-ancilla instrument to an offline device-campaign rehearsal.
Each is stored **executed**: it was run top to bottom in a fresh kernel, so the execution
counts read 1, 2, 3, … and every table, print-out and figure on the page comes from that one
run. Read them on GitHub or in Jupyter without running anything.

Nothing here contacts IBM Quantum or IonQ. The notebooks use Aer, the `FakeFez` snapshot,
`DeviceLikeEmulator` and the planted model. Run directories go to temporary folders, never into
the repository.

| # | Notebook | What it shows | Runtime* |
|---|---|---|---|
| 0 | [`00_basic_tutorial.ipynb`](00_basic_tutorial.ipynb) | Quick tour of the core API: exact ground/circuit energy, inspecting the three circuit architectures, classifying multi-step ancilla records, exact class thermodynamics, quenched free energy vs. operational TI, and switching backends | 8 s |
| 1 | [`01_one_step_instrument.ipynb`](01_one_step_instrument.ipynb) | The ancilla primitive as a two-outcome instrument $K_s=(\cos\theta+s\sin\theta P)/\sqrt2$: angle maps, the Kraus operators read off the circuits, one full step, product-formula error $\propto\beta^4$ | 5 s |
| 2 | [`02_small_lattice_end_to_end.ipynb`](02_small_lattice_end_to_end.ipynb) | 2×2 lattice with Aer: circuit → count keys → records → gauge classes → class-conditioned energies, against exact values; a $\beta$ sweep; the one-call API | 15 s |
| 3 | [`03_planted_reference_model.ipynb`](03_planted_reference_model.ipynb) | Closed forms of one step from a mixed input (Nishimori-line class law), an exact cross-check, `PlantedExecutor` counts, z-score calibration over 200 repeats, a 24-spin patch, gauge covariance of basis inputs | 37 s |
| 4 | [`04_heavy_hex_plan_on_fake_fez.ipynb`](04_heavy_hex_plan_on_fake_fez.ipynb) | SWAP-free honeycomb patches on FakeFez avoiding broken couplers, a device map, the term-to-qubit map, per-basis compile checks, QPU-time estimates, gate orders, an Aer check of the device circuit, the `gauge-ite heavy-hex` report | 6 s |
| 5 | [`05_run_lifecycle_offline.ipynb`](05_run_lifecycle_offline.ipynb) | One run end to end on a local FakeFez noise simulator: `create_run` → `submit_run` → `fetch_results` → `analyse_run`, the manifest, readout mitigation with same-job calibration, drift and flip-correlation tests, re-analysis from disk | 61 s |
| 6 | [`06_device_like_emulator.ipynb`](06_device_like_emulator.ipynb) | Why non-covariant noise makes the input matter; idle windows of `pinned` vs `compact` under ALAP/ASAP schedules; inputs × gate orders × schedules on `DeviceLikeEmulator`, raw and mitigated; the readout law of the mixed input; a replication; independent Aer random streams | 6.5 min |
| 7 | [`07_experiment_files_and_preflight.ipynb`](07_experiment_files_and_preflight.ipynb) | Experiment files: validation (credentials refused), dry-run preflight of the pilot and its control, `scripts/run_experiment.py`, a full planted rehearsal, the IonQ plan, the checklist for a real submission | 23 s |
| 8 | [`08_pilot_rehearsal.ipynb`](08_pilot_rehearsal.ipynb) | The pilot end to end on a local FakeFez noise model: 6- and 14-spin patches and their resources, ideal (planted) statistics, noisy runs through the IBM path at three $\beta$ values, readout mitigation, energy and flux against $\beta$, class probabilities against the Nishimori law, the static `basis` input next to `measure_plus` | 2 min |

\* On 4 CPU cores; about 11 minutes for the series. Every simulation is seeded, so a
re-execution with the same package versions reproduces the numbers (checked for notebooks 5,
6 and 8); timings, temporary paths and job ids change.

## Re-executing

```bash
python -m pip install -e ".[notebook]"
python scripts/execute_notebooks.py                       # tutorials/ and paper_2_adisa_2026_quenched/, in order
python scripts/execute_notebooks.py notebooks/tutorials/03_planted_reference_model.ipynb
```

`scripts/execute_notebooks.py` clears every output, runs the notebook in a fresh kernel from its
own folder and writes it back only if no cell failed. Notebook 6 takes several minutes; run it
in the background (`... > execute.log 2>&1 &`).

## Related material

- [Comparing with the legacy API](../../docs/ancilla_resolved.md#comparing-with-the-legacy-api):
  side-by-side snippet of the original Cuomo & van Leeuwen (2026) API and `ancilla_resolved`.
- [`../../docs/`](../../docs/README.md): extension guide, conventions, physics derivations, hardware runbook.
- [`../../scripts/`](../../scripts/README.md): auxiliary maintenance tools, JSON batch runner, and offline validation studies quoted in the docs.
