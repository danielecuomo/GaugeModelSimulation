# Scripts

Auxiliary standalone CLI scripts — mostly for repository maintenance and offline
numerical checks that back up the documentation. **Most users only need the
`gauge_simulation` package, the installed `gauge-ite` CLI, and
[`notebooks/`](../notebooks/README.md).**

None of these scripts are part of the installed package. The one user-facing
exception is `run_experiment.py` (with `configs/`), used to run declarative JSON
batch campaigns from the terminal.

## Workflow and maintenance

| File | Purpose | Notes |
|---|---|---|
| [`run_experiment.py`](run_experiment.py) | Run a declarative JSON batch-experiment file (one run directory per `(patch, beta)`); dry run by default, `--submit` to send | User-facing; `gauge-ite` has no JSON batch subcommand yet. Tested in `tests/test_hardware_workflow.py` and demonstrated in [`07_experiment_files_and_preflight.ipynb`](../notebooks/tutorials/07_experiment_files_and_preflight.ipynb). |
| [`execute_notebooks.py`](execute_notebooks.py) | Re-execute stored notebooks top to bottom in place (defaults to `notebooks/tutorials/` and `notebooks/paper_2_adisa_2026_quenched/`) | Maintainer tool; requires `pip install -e ".[notebook]"`. |

`configs/` holds the three shipped campaign files consumed by `run_experiment.py`
(pass explicit paths, e.g. `python scripts/run_experiment.py scripts/configs/pilot_heavy_hex_fez.json --output-root runs`):

- [`configs/pilot_heavy_hex_fez.json`](configs/pilot_heavy_hex_fez.json) — IBM `fake_fez` heavy-hex pilot dry run (`measure_plus` input, same-job readout calibration).
- [`configs/pilot_heavy_hex_fez_static_control.json`](configs/pilot_heavy_hex_fez_static_control.json) — matching static-basis control on the 6-spin patch.
- [`configs/ionq_2x2_random_basis.json`](configs/ionq_2x2_random_basis.json) — IonQ 2×2 random-basis campaign (offline dry run; `--submit` targets the IonQ simulator).

## Standalone offline validation studies

Multi-minute, flag-driven numerical checks reproducing numbers quoted in
[`docs/physics.md`](../docs/physics.md) and [`docs/hardware.md`](../docs/hardware.md).
They are independent of the notebooks and are linted (not executed) in CI:

| File | Purpose | Quoted in |
|---|---|---|
| [`device_like_emulator.py`](device_like_emulator.py) | Input-dependence sweep on `DeviceLikeEmulator`, raw and readout-mitigated (~3 min; `--quick` ~1 min) | [`docs/physics.md`](../docs/physics.md), [`docs/hardware.md`](../docs/hardware.md) |
| [`validate_heavy_hex.py`](validate_heavy_hex.py) | Heavy-hex sampling sweep (6/14/24 spins) against planted closed forms | [`docs/physics.md`](../docs/physics.md) |
| [`validate_ionq_random_basis.py`](validate_ionq_random_basis.py) | Offline Aer check of IonQ random-basis inputs against purification | [`docs/hardware.md`](../docs/hardware.md) |
| [`readout_model_check.py`](readout_model_check.py) | Monte Carlo false-positive rate and power of the per-qubit readout test (~1 min) | [`docs/physics.md`](../docs/physics.md) |
