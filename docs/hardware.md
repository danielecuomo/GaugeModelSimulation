# Hardware runs: runbook and data dictionary

This page covers running the one-step ancilla-resolved circuit on IBM
heavy-hex devices and on IonQ, plus the run directories that keep each
experiment reproducible. Every command below works offline (fake IBM backends,
the planted model, Aer) until you pass `--submit`.

## Safety rules

- **Never submit to a QPU or a cloud simulator without the project owner's
  explicit go-ahead for that run.** Executors are created with `submit=False`.
  Without `--submit` (CLI) or `submit=True` (Python), every IBM or IonQ
  submission raises `PermissionError`. Fake IBM backends are locked too.
- Credentials never go into code, notebooks, configs, logs or commits. IBM uses
  a saved Runtime profile; IonQ reads `IONQ_API_KEY` from the environment.
  Configs, CLI options and manifests reject option names that look like
  credentials (`token`, `api_key`, `password`, `secret`, ...).
- Always look at a dry run first. Dry runs compile offline and print what
  would be submitted.
- `--server-dry-run` (step 4) is the only option that sends jobs to IBM
  without `--submit`. They run on a mock device and use no QPU time, but they
  are created under the profile's instance; agree on it with the project
  owner like a submission.
- `submit_plan` and `server_dry_run` reject plans whose backend disagrees with
  the executor's explicit backend selection before creating a sampler.
- `backend="auto"` chooses the least busy IBM device once per run directory and
  once per `GaugeITEExperiment`, and measures all their bases on it. A run saves
  one calibration snapshot when it is created. A direct call of `executor.run` or
  `executor.submit` chooses again every time, so name the device there.

## IBM heavy-hex runbook

1. **Save the profile once, outside the repository.** Use the hidden-prompt
   helper:

   ```bash
   gauge-ite configure ibm --profile lab      # asks for the token, saves it with Qiskit
   gauge-ite account check --profile lab      # shows the saved metadata, never the token
   ```

   or, in a Python shell outside the repo:
   `QiskitRuntimeService.save_account(channel="ibm_quantum_platform", token=..., instance=..., name="lab")`.

2. **Dry run.** Fake backends need no account:

   ```bash
   gauge-ite heavy-hex --backend fake_fez --spins 6 --beta 1.0
   ```

   A real device needs the saved profile even for a dry run, because the
   device target and calibration come from IBM Quantum. Nothing is submitted:

   ```bash
   gauge-ite heavy-hex --backend ibm_fez --profile lab --spins 14 --beta 1.0
   ```

   Options:
   - `--gamma`, `--eta`: couplings.
   - `--no-calibration`: rank patches by cycle rank only, ignoring calibration
     errors (broken couplers and faulty qubits are still avoided, see below).
   - `--exclude q1,q2`: device qubits the patch must not use.
   - `--bases ancilla,z,x`: bases to compile.
   - `--shots`, `--optimization-level` (default 1), `--seed` (transpiler seed).
   - `--readout-calibration`: every job also measures the readout errors of its own
     qubits. Recommended on a real device, because the published values can be out of
     date when the job runs (step 7). A job then takes about three times the QPU time.
   - `--input {measure_plus,zero,basis}` and `--basis-bits`: input state (see step 3).
   - `--gate-order {pinned,compact}`: `pinned` (default) adds barriers that keep
     prepared states from idling whether the device schedules early or late;
     `compact` has the fewest CZ layers and no barriers. Same gates either way
     (`docs/physics.md`, sections 3 and 5).
   - `--format {json,text}`: output format (`json` by default; `text` prints a
     compact human-readable summary table, also available on `gauge-ite jobs`
     and `gauge-ite run --dry-run`).

   **Broken couplers and qubits.** IBM calibrations report a coupler whose
   two-qubit gate failed calibration with error 1.0; the FakeFez snapshot has
   7 of 176, e.g. CZ(106,107). The same happens to the one-qubit gates of a
   qubit, e.g. qubit 72 of FakeStrasbourg. The placement
   (`heavy_hex.faulty_components`) never puts a gate on a coupler with error
   at least 0.5 or one the backend properties flag, and never uses a qubit
   with a one-qubit gate error of at least 0.5, with readout error at least
   0.25, or one the properties flag. Couplers given as `faulty_couplers=[(a,
   b), ...]` (Python) are avoided as well. A bond whose bridge qubit sits on
   a broken coupler is not available, so two hexagons merge into a 10-cycle
   there. Before this check, the 14-spin FakeFez patch put its bond (105,107)
   on CZ(106,107); on the device-like emulator that correlator came out at
   −0.04 to −0.12 times its exact value, i.e. the term was lost.

   **Later calibrations.** Calibrations change daily, so a layout saved on an
   earlier one can go stale: re-embed on the day of the run. `compile` lists
   gates on broken couplers and faulty qubits under `problems` and refuses
   heavy-hex plans that have any. Other plans keep the complete list in
   `metadata["faulty_components"]`. A plan compiled earlier is checked again
   right before it is sent. `submit_plan` and `server_dry_run` refuse it if

   - its device is not operational now;
   - IBM gives no current calibration (`RuntimeError`; try again later);
   - a coupler or qubit that it uses broke since, i.e. is faulty in the current
     calibration and not in that list. `submit_run` then compiles the plan again,
     and refuses it if it still uses that part, as heavy-hex plans do, and
     usually those with a fixed `initial_layout`. If the part breaks between two
     jobs of a run, `submit_run` stops; call it again to compile and send the rest.

   A high readout error counts only for the placement, not in these checks. A
   coupler counts as broken only if none of its two-qubit gates works, so with a
   backend object made with `use_fractional_gates=True` a circuit can still use a
   broken gate.

3. **Check the plan** (JSON on stdout):
   - `embedding`: spin qubits, bond ancillas, field qubits and `physical_layout`
     (logical qubit `i` sits on device qubit `physical_layout[i]`), the
     error score, and `avoided_faulty` (the broken couplers and faulty qubits
     of this calibration).
   - `plans.<basis>`: check these fields:
     - `swap_count` must be 0 and `problems` must be empty.
     - `two_qubit_gate_count` must equal `2|E| + n`.
     - `initial_layout` must equal `physical_layout`.
     - `dynamic` and `depth`.
     - `metadata.qpu_time_estimate` (see [Budget](#budget)).
   - `dynamic`: true when any plan needs mid-circuit measurement or reset.
   - `predictions`: exact planted one-step values (energy, cycle fluxes and
     per-term correlators) to compare against.

   **Input choice.** `measure_plus` (the default) draws a fresh random input
   in every shot with a mid-circuit measurement layer, so the circuit is
   dynamic; it is the maximally mixed input for any noise. The static inputs
   `--input zero` and `--input basis --basis-bits 0101...` need no mid-circuit
   measurement, and patches without reused ancillas then need no reset
   either. By gauge covariance they reproduce every gauge-invariant
   observable exactly for an ideal circuit and under Pauli noise, but not
   under amplitude damping or asymmetric readout (`docs/physics.md`,
   section 5). The pilot uses `measure_plus`;
   `tools/configs/pilot_heavy_hex_fez_static_control.json` (basis input
   100100) is its static control.

4. **Save the run directory** (still nothing is submitted):

   ```bash
   gauge-ite heavy-hex --backend ibm_fez --profile lab --spins 14 --beta 1.0 \
       --readout-calibration --save --output-root runs --run-name fez-hh14-beta1
   ```

   **Optional server-side check (no QPU time).** `--server-dry-run` sends
   each basis's job, with exactly the circuits `--submit` would send
   (experiment circuit, then any calibration circuits), with Runtime's
   `dry_run=True` (qiskit-ibm-runtime 0.52 or later). IBM runs it on the
   device's mock counterpart (`ibm_fez` becomes `mock_fez`): the job is
   validated on IBM's side and its QPU time estimated. The results are random
   mock data; they are decoded once, to check that this package reads IBM's
   result format, and never stored.

   ```bash
   gauge-ite heavy-hex --backend ibm_fez --profile lab --spins 14 --beta 1.0 \
       --readout-calibration --server-dry-run
   ```

   The report gains `server_dry_run.<basis>` (`job_id`, `status`, `decoded`,
   IBM's `quantum_seconds_estimate` next to this package's
   `local_estimate_seconds`, and `error` if something failed) and the total
   `server_quantum_seconds_estimate` (null if any basis has no estimate).
   Failures are reported, not raised (IBM notes that access to dry runs may
   be restricted), also if the device goes offline between two bases; the
   command then exits with status 1 after printing the full report. Each
   basis waits up to `--server-dry-run-timeout` seconds (default 600; 0
   returns right after sending, and the job id can be looked up later).
   Fake and `emulator:` backends are refused, because Runtime's
   local mode ignores `dry_run`; `--submit` cannot be combined with it. In
   Python: `IBMRuntimeExecutor(...).server_dry_run(bundle, plan)`.

5. **Submit only after the explicit go-ahead.** Add `--submit` to the same command,
   with another `--run-name`, which steps 6 and 7 then need (the folder of step 4
   exists). It implies `--save`. The executor recompiles nothing: it submits
   the transpiled circuits of the dry run and stores the job ids in the
   manifest. On a fake backend `--submit` runs a local noisy simulation. That
   is slow beyond a few qubits (minutes for 18 qubits), and its results are
   fetched and analysed immediately. A faster rehearsal, used by
   `notebooks/tutorials/08_pilot_rehearsal.ipynb`, passes
   `AerSimulator.from_backend(FakeFez(), method="matrix_product_state",
   chop_threshold=1e-30)` as the executor's `backend`: the same noise model at
   about 1 ms per shot plus 6 s per job.

   That noise model makes readout symmetric and leaves idle qubits alone. For
   a rehearsal closer to the device pass
   `DeviceLikeEmulator(FakeFez())` instead
   (`gauge_simulation.backends`). It keeps Aer's gate errors
   and adds the asymmetric readout errors the device publishes
   (`prob_meas1_prep0`, `prob_meas0_prep1`) and thermal relaxation of idle
   qubits: each circuit is scheduled with the device durations, as late as
   possible (default) or as soon as possible (`scheduling="asap"`), and every
   idle gap gets the T1/T2 channel of its qubit. How the device places idle
   time is not published, so run both. The heavy-hex circuits use the pinned
   gate order by default (`docs/physics.md`, sections 3 and 5), which keeps
   prepared states from waiting under either schedule. The emulator's
   readout errors go into the calibration snapshot, so step 7 mitigates with
   exactly the values applied, also if a saved run is submitted with another
   emulator than it was created with. Many devices have a few qubits without a usable
   readout error (none published, or 50 % or more): a circuit that uses one is
   refused, unless you choose the errors yourself (`readout=`). Circuits with
   control flow need `idle_noise=False`; the heavy-hex circuits have none. The
   emulator is an `AerSimulator` subclass on purpose: Runtime's local mode runs
   an `AerSimulator` as given but replaces any other backend by
   `AerSimulator.from_backend`, which would drop the added noise.

   ```python
   from qiskit_ibm_runtime.fake_provider import FakeFez
   from gauge_simulation.backends import DeviceLikeEmulator
   emulator = DeviceLikeEmulator(FakeFez())   # readout="asymmetric", idle_noise=True
   executor = IBMRuntimeExecutor(backend=emulator, shots=4000, optimization_level=1, submit=True)
   ```

   On the command line the backend name `emulator:fake_fez` does the same
   (`gauge-ite heavy-hex --backend emulator:fake_fez --spins 6 --submit`).
   `emulator:ibm_fez` reads the device's current target and calibration with
   the saved profile and emulates it locally; nothing is submitted to the
   device. Both schedule idle time as late as possible; append `:asap`
   (`emulator:fake_fez:asap`, backend name `emulator_fake_fez_asap`) for the
   other bracket, in the CLI and in an experiment file's `backend`.
   `python tools/device_like_emulator.py` compares the inputs of
   the pilot and its control on the emulator, raw and readout-mitigated.

6. **Fetch later, by job id**, from any session:

   ```bash
   gauge-ite jobs status  runs/fez-hh14-beta1 --profile lab
   gauge-ite jobs fetch   runs/fez-hh14-beta1 --profile lab
   gauge-ite jobs analyse runs/fez-hh14-beta1
   ```

   `jobs` uses the profile recorded in the manifest unless `--profile` or
   `--instance` is given. If the provider cannot be reached or a download fails,
   each job keeps its last known status, with the message next to it, and
   `jobs fetch` exits with status 1; repeat it later. A job that failed on the
   device is `ERROR` instead, and a retry sends it again. Results of local runs (fake
   backends, Aer, planted) existed only in the submitting session, so `jobs fetch`
   explains that and exits with status 1.

7. **Readout-error mitigation** is part of `jobs analyse` / `analyse_run`
   whenever the manifest has a calibration snapshot (every IBM run created
   with the default `include_calibration=True`), with or without saved
   predictions. It writes `analysis/readout_mitigated_comparison.csv` (raw and
   mitigated estimates next to the planted values, which exist for one step
   only), `readout_mitigated_classes.csv` with ancilla counts, and
   `summary.json["readout_mitigation"]`; the raw tables are unchanged. For a
   device it uses the snapshot's asymmetric `prob_meas1_prep0` and
   `prob_meas0_prep1`; for fake and Aer backends the symmetric
   `readout_error`, which is what their local noise models apply. The method
   and its limits are in `docs/physics.md`, section 6.

   A job that was sent with other circuits or values than those of its run has its
   own snapshot, which is used for it. A device is asked for its values again before
   each job, at most once a minute, and without an answer nothing is sent (step 2). If
   the readout error of a qubit is missing in them, or another executor could not read
   them, the run's earlier ones are not used for the job, because they may be out of
   date. Unless every job has its own readout calibration (below), there is then no
   mitigated estimate, and `summary.json["readout_mitigation"]["error"]` gives the
   reason. New values that the device gets while a job waits in the queue are not seen;
   a readout calibration in the job itself covers that. To use other numbers, or the
   run's earlier ones on purpose:

   ```python
   from gauge_simulation import ReadoutErrors, Run, analyse_run
   readout = ReadoutErrors.from_backend(backend, qubits)   # or from_dict / from_noise_model
   # or, with the values that the run was created with:
   # readout = ReadoutErrors.from_calibration_snapshot(Run.load(run_dir).manifest.calibration)
   analyse_run(run_dir, readout=readout)                    # readout=None turns it off
   ```

   On `DeviceLikeEmulator(FakeFez())` (6-spin patch, beta = 1, six inputs,
   20000 shots per basis, pinned gate order) mitigation moves the mean energy
   ratio from 0.919 to 0.985 and removes the input dependence of the raw
   estimates (`docs/physics.md`, section 5). Gate errors and relaxation make up
   the rest.

   **Same-job readout calibration.** The snapshot holds the device's last
   published calibration, and readout errors drift between calibrations.
   With `readout_calibration` every job also runs two short circuits on the
   qubits it measures: all |0>, then all |1>, each with a barrier before the
   measurements and with the job's shots (Runtime wants one shot count for
   every circuit of a job). Their counts are stored with the run's counts.
   `analyse_run` (`readout="auto"`) then mitigates each run with the errors
   measured in its own job, and adds their binomial uncertainty to every
   standard error (`docs/physics.md`, section 6). It also writes
   `analysis/readout_calibration.csv` (per job and qubit: counts, estimates,
   standard errors, the snapshot's values and drift z-scores) and reports the
   snapshot-mitigated energy next to it in `summary.json`.
   `analysis/readout_flip_correlations.csv` tests, pair by pair, whether the
   calibration's readout errors are independent between qubits, as the
   mitigation assumes (exact test; pairs flagged at a 1 % family-wise error
   rate are listed in `summary.json`; `docs/physics.md`, section 6).

   ```bash
   gauge-ite heavy-hex --backend ibm_fez --profile lab --spins 6 --readout-calibration   # dry run
   gauge-ite jobs analyse runs/<run> --readout calibration   # or snapshot, none; default auto
   ```

   In experiment files the option is `"provider_options": {"readout_calibration": true}`
   (set in both pilot files); in Python it is
   `IBMRuntimeExecutor(..., readout_calibration=True)`. It costs two circuits'
   worth of shots per job: about 2 s of QPU time per job at 4000 shots on Fez,
   against about 1 s for the experiment circuit. The dry-run report adds both
   in `qpu_time_estimate_seconds`. The experiment circuit is the first pub of
   the job and is unchanged (same counts for the same simulator seed).

   On the emulator with known asymmetric readout errors (6 spins, beta = 1,
   4000 shots per basis, readout errors only):
   - the same-job estimates match the applied errors (largest deviation 2.6
     standard errors over 108 values);
   - the mitigated energy is −4.837 ± 0.047 against −4.852 exact (raw −4.228);
   - the calibration adds 0.009 to that error, in quadrature.

   With errors one third of the true ones, as a stale snapshot would give,
   the mitigated energy misses by more than 4 standard errors
   (`tests/test_readout_calibration.py`).

The same steps are available in Python:

```python
from gauge_simulation import (
    IBMRuntimeExecutor, analyse_run, create_run, fetch_results, load_run, submit_run,
)
from gauge_simulation.workflows import (
    heavy_hex_bundle, heavy_hex_patch, planted_predictions,
)

executor = IBMRuntimeExecutor(
    backend="ibm_fez", profile="lab", optimization_level=1, readout_calibration=True
)
embedding, spec = heavy_hex_patch(executor.resolve_backend(), 14)
bundle = heavy_hex_bundle(embedding, spec, beta=1.0)
run = create_run(bundle, executor, bases=("ancilla", "z", "x"),
                 predictions=planted_predictions(spec, 1.0))       # dry run
# after the go-ahead, with the same settings and submit=True:
#   executor = IBMRuntimeExecutor(..., submit=True); submit_run(run, executor, bundle)
# later: fetch_results(load_run(run.path)); analyse_run(run.path)
```

## IonQ runbook

- **Key.** Export `IONQ_API_KEY` in the shell that submits. Never write it to
  a file in the repository. Dry runs and offline tests need no key.
- **Dry run.** Compiles offline for a generic all-to-all CNOT basis:

  ```bash
  gauge-ite run --provider ionq --rows 2 --cols 2 --provider-option noise_model=aria-1 --dry-run
  ```

- **Backends.** `simulator` (cloud simulator) or `qpu.<device>`.
- **Noise models** (cloud simulator only):
  - `ideal`;
  - `aria-1`, `forte-1` and `forte-enterprise-1`;
  - `aria-2`, legacy: the Aria 2 QPU was retired in October 2025, but the
    noise model is still offered.

  These are the names in IonQ's guide "Simulation with noise models"
  (docs.ionq.com, checked December 2026). qiskit-ionq does not validate
  them; the IonQ API does.
- **Error mitigation** (`error_mitigation=debiasing`): QPUs only. IonQ
  documents it for at least 500 shots.
- **Random-basis inputs** (default `mixed_input=random_basis`):
  - The purification input is replaced by `input_instances` (default 32)
    seeded uniform basis states, and the shots are split evenly among them.
  - This uses fewer qubits than purification (2x3: 19 instead of 25) and gives
    the same gauge-invariant statistics.
  - `tools/validate_ionq_random_basis.py` checks this offline, with Aer
    standing in for IonQ. With its defaults (2x3, β = 0.9, 20000 shots per
    basis, 32 instances) it gives −4.995 ± 0.019 against the exact −4.975
    (December 2026).
  - Static instances share jobs. Dynamic circuits need one job per instance.
  - With a seed, the ideal cloud simulator also runs one job per instance.
    qiskit-ionq (1.1.1 and main, December 2026) draws the counts of every
    circuit in a job from the same seeded random numbers. In one shared job,
    32 instances gave an energy spread 3.4 times the reported error.
    `seed=None` keeps shared jobs with fresh randomness.
  - Job seeds depend on the basis, so the z and x runs are independent.
  - Mid-circuit measurement runs on the simulator only with a noise model.
  - Per-shot memory needs a QPU or a noisy simulator with `memory=True`.
  - `mixed_input=purification` keeps the purification qubits.
- **Experiment file.** `tools/configs/ionq_2x2_random_basis.json` holds the 2x2
  open lattice with the `aria-1` noise model and 32 instances.

## Experiment files and the runner

`tools/configs/*.json` describe a batch of runs, one run directory per
(patch, beta). Each directory name includes a zero-padded batch index (e.g.
`01`, `02`) so patches with the same shape or nearby beta values cannot
collide, and `run_experiment_file` checks every target path before creating the
first run. With `--submit`, it writes and checks all runs before it sends the first
job, so a patch that does not fit on the device does not leave the others paid:

```bash
python tools/run_experiment.py tools/configs/pilot_heavy_hex_fez.json --output-root runs
python tools/run_experiment.py tools/configs/pilot_heavy_hex_fez.json --submit   # go-ahead only
```

`tools/configs/pilot_heavy_hex_fez_static_control.json` is the control for the
pilot: the 6-spin patch at beta = 1 with a fixed `basis` input, which makes the
circuit static (2 jobs). For the ideal circuit, and for Pauli noise, gauge
covariance makes its gauge-invariant estimators equal to the `measure_plus`
ones (`docs/physics.md`). T1 decay and asymmetric readout are not gauge
covariant, so a difference between the two runs measures them. On the FakeFez
noise model (Aer MPS, 20000 shots per basis) the energies of `measure_plus`,
`zero`, all-ones and three random basis inputs agree: −4.432 to −4.467,
± 0.018 each, χ² = 2.26 on 5 dof, against ideal −4.852. Aer's model puts no
noise on idle qubits and makes readout symmetric (qubit 21: 0.68 % both ways,
against P(0|1) = 1.3 % and P(1|0) = 0.05 % in the snapshot), so only the
device can show the effect.

The runner does a dry run by default and works offline for fake backends and
the planted provider. To rehearse a whole run, use `"provider": "planted"`: it
samples the exact planted model, needs no Aer and no device, and is seeded.
With `--submit`, local runs are fetched and analysed at once, and remote runs
are left for `gauge-ite jobs fetch`.

Each printed row (one per run, JSON on stdout) carries the checks to make
before submitting (`runs.run_preflight`, read from the manifest's
`compile_stats`): `jobs` (provider jobs: one per basis, or IonQ's job
groups), `swap_count` (SWAPs over all bases; null when nothing was
transpiled), `problems` (per basis, only bases with any) and
`qpu_time_estimate_seconds` (the rough IBM estimate, same-job calibration
included; null when unknown). A one-line total goes to stderr; for the pilot
on FakeFez:

```text
preflight: 6 run(s), 18 job(s), 0 SWAP(s), QPU time ~54.6 s plus per-job overhead; runs with problems: none
```

The format has schema `gauge-ite-experiment/1`. It is validated by
`config.validate_experiment_file`, which rejects unknown and credential-like
keys.

| key | required | meaning (default) |
| --- | --- | --- |
| `schema` | yes | `"gauge-ite-experiment/1"` |
| `name` | yes | run-name stem: letters, digits, `.`, `_`, `-` |
| `provider` | yes | `ibm`, `ionq`, `planted` or `aer` |
| `shots` | yes | shots per basis |
| `betas` | yes | list of positive inverse temperatures |
| `patches` | yes | `{"type": "heavy_hex", "spins": n}` (also `exclude`, `basis_bits`) or `{"type": "rectangular", "rows": r, "cols": c, "boundary": "open"}` |
| `backend` | heavy-hex | device or fake backend that hosts the patches (`fake_fez`); IonQ: `simulator` |
| `bases` | no | `["ancilla", "z", "x"]` for heavy-hex, else `["z", "x"]` |
| `input` | no | heavy-hex input `measure_plus`, `zero` or `basis` (`measure_plus`) |
| `gate_order` | no | heavy-hex gate order `pinned` or `compact` (`pinned`) |
| `gamma`, `eta` | no | uniform couplings (pi/4) |
| `calibration` | no | calibration-aware embedding (true); broken couplers and faulty qubits are avoided either way |
| `exclude` | no | device qubits never used ([]) |
| `optimization_level` | no | transpiler level (provider default) |
| `protocol` | no | ITEProtocol fields for rectangular patches (`steps`, `angle_mapping`, ...) |
| `provider_options` | no | as for `--provider-option`, validated per provider |
| `profile`, `instance` | no | IBM profile and instance *names* |
| `seed` | no | transpiler, instance and planted seeds (2026) |
| `description`, `notes` | no | free text, stored in the manifest |

## Budget

- **IBM.** Each compiled plan carries `metadata.qpu_time_estimate.seconds`, a
  **rough** figure: `shots x (estimated circuit duration + default rep delay)`.
  - The duration comes from `QuantumCircuit.estimate_duration(target)` and the
    rep delay from the backend's `default_rep_delay`.
  - Queue time and per-job overhead (seconds per job) are not included.
  - The field is null when durations are unavailable.
  - On the FakeFez snapshot, with 4000 shots per basis:

    | patch | qubits | two-qubit gates | estimated QPU time per basis |
    | --- | --- | --- | --- |
    | 6 spins | 18 | 18 | 1.01 s (circuit 3.4 µs) |
    | 14 spins | 39 | 46 | 1.03 s (circuit 6.7 µs) |

    The 250 µs rep delay dominates. The pilot (2 patches x 3 betas x 3 bases
    = 18 jobs) is therefore about 18 s of QPU time plus overhead.
  - Same-job readout calibration (`readout_calibration`, on in the pilot
    files) adds two circuits with the job's shots to every job: about 2.0 s
    per job at 4000 shots. With it the pilot is about 54 s plus overhead, and
    the static control about 6 s. The plan field is
    `metadata.readout_calibration.qpu_time_estimate_seconds`.
  - `--server-dry-run` (step 4) adds IBM's own estimate for each job
    (`quantum_seconds_estimate`), next to this one, without using QPU time.
  - After `jobs fetch`, the manifest records the charged `usage_seconds` per job.
- **IonQ.** Cost depends on shots, gate counts and the backend. The dry run
  reports `two_qubit_gates_per_instance`, `num_instances` and `num_jobs` (2x2:
  12 qubits, 24 CNOTs per instance on the generic basis, one job for 32 static
  instances). Check the current prices in your IonQ account before submitting.

## Run directories: data dictionary

```
<root>/<run_id>/
    manifest.json                     RunManifest, schema_version 1
    .lock                             advisory lock file (created on submit/fetch)
    circuits/<basis>_measured.qpy     measured circuit(s) (+ .txt drawing)
    circuits/<basis>_transpiled.qpy   compiled circuit(s) (+ .txt drawing)
    circuits/<basis>_readout_calibration.qpy
                                      same-job calibration circuits, if enabled
    circuits/<basis>_2_*.qpy          circuits of a later job, if they differ (then _3, ...)
    predictions.json                  planted predictions, when they apply
    counts/<basis>.json               canonical counts (written by fetch)
    analysis/                         written by `jobs analyse` / analyse_run
```

IonQ random-basis runs store every instance circuit, in instance order, in one
QPY file per basis.

**`manifest.json`** is JSON with sorted keys. Its fields:

| field | meaning |
| --- | --- |
| `schema_version` | 1 |
| `run_id`, `created_utc` | directory name; UTC creation time |
| `provider`, `backend`, `shots`, `bases` | where and how it ran |
| `optimization_level`, `seed` | transpiler level; executor seed (IonQ instances) |
| `local_backend` | true for fake IBM backends, Aer, planted and IonQ stand-ins: results exist only in the submitting session |
| `git` | commit hash and dirty flag of the repository (null outside git) |
| `package_version`, `environment` | package versions, Python, platform |
| `account` | IBM profile and instance names, never secrets |
| `provider_options`, `sampler_options` | executor settings (credential-like keys redacted) |
| `input_strategy` | e.g. `measure_plus`, `random_basis`, `purification` |
| `model` | lattice (description, label, edges), `gamma`, `eta`, compiled bond signs, `spec` |
| `protocol` | ITEProtocol fields (beta, steps, angle mapping, input mode, ...) |
| `bundle` | `kind` (`generic` or `heavy_hex`), `physical_layout`, `layout_backend`, `heavy_hex_embedding` (the embedding JSON used to rebuild the circuit), `heavy_hex_gate_order` |
| `calibration` | IBM calibration snapshot of the qubits of the dry-run circuits, at creation: readout error and duration, T1/T2, two-qubit gate errors, and `prob_meas1_prep0` / `prob_meas0_prep1` where published (used by readout mitigation, unless the job has its own snapshot) |
| `compile_stats` | per basis: the dry-run plan (depth, gate counts, SWAPs, problems, layouts, `dynamic`, QPU-time estimate, and in `metadata` the `faulty_components` that its circuit uses) |
| `jobs` | per basis: `job_ids`, `status` (the last one the provider reported, `SUBMITTING` while a provider call is in flight, or `INCOMPLETE` when a multi-job basis stopped part-way), `submitted_utc`, `shots`, `usage_seconds`, `counts_path` and `metadata` (the `run_settings` the job was sent with, IonQ job grouping, per-slot `job_statuses`, the `error` of a failed lookup or download, the `failure` reason of an IonQ job, the `readout_calibration` pubs and qubits, `replaced_job_ids`, an `unconfirmed_rerun`; for a job with circuits of its own, their `circuit_files` name; and the `calibration_snapshot` of its qubits if it has such circuits or the backend had other values than `calibration` above when it was sent, or only the `error` if the executor could not read them; a job for an IBM device is then not sent) |
| `notes` | free text |

**Failures and resubmission.** `submit_run`, `record_jobs`, `fetch_results` and
`refresh_status` take an advisory lock on `.lock` and reload `manifest.json`
under it so two notebooks sharing a run directory cannot submit the same remote
basis twice or overwrite each other's updates. `submit_run` checks the submission
lock and the settings, device and circuits of every basis before it sends the first
job. Right before each job is sent, it persists the attempt (`SUBMITTING` for a
single-job basis, or `INCOMPLETE` with per-slot `metadata["job_statuses"]` for
multi-job IonQ bases), and records each returned job id as `SUBMITTED` before asking
the provider for its status, so an interrupted status lookup still leaves an id to
retrieve. If a call times out after the provider accepts it, automatic retries are
refused until you check the provider and pass `resubmit=[...]` (in Python on
`submit_run` / `Run.submit`).

Any other status is the last one the provider reported. If `refresh_status` or
`fetch_results` cannot reach a job or download its results, the job keeps its status,
the message goes to `metadata["error"]`, and the next call asks again. The job is
still there, so there is no need to submit another one. A failed IonQ job is told apart
from this: qiskit-ionq raises `IonQJobFailureError` when it is looked up, and the job
becomes `ERROR`, with the reason in `metadata["failure"]`.

Calling `submit_run` again preserves live and completed jobs. A single-job basis
in `ERROR`, `CANCELLED`, or `FAILED` is submitted again. A multi-job IonQ basis
resumes only confirmed missing (`NOT_SUBMITTED`) or failed groups while keeping
completed and running jobs and the original `job_groups` and
`instance_basis_bits`. A group that was sent without an answer (`SUBMITTING`) blocks
the automatic retry until you check the provider and pass `resubmit=[basis]`. This
submits only the jobs that failed, were never sent or got no answer. Any other job whose
id is saved was accepted by the provider and is not sent again, even if an earlier
version saved `UNKNOWN` for it. (If it saved a failure without saying which job failed,
run `refresh_status` first.) Repeating the same request therefore submits nothing;
`rerun=[basis]` submits the whole basis again on purpose. The earlier jobs and their
results stay in use until the provider accepts a job of the rerun. An attempt that got no
answer is saved in `metadata["unconfirmed_rerun"]`. From then on, no job of this basis is
sent automatically, neither a failed one nor one that was never sent: check with the
provider first, then pass `resubmit=[basis]` or `rerun=[basis]`.
Replaced ids stay in `metadata["replaced_job_ids"]`.

**A command that stops half-way.** `gauge-ite heavy-hex --submit`,
`tools/run_experiment.py --submit` and `run_experiment_file(..., submit=True)` create new
timestamped folders every time, so repeating them sends every job again (with a fixed name,
e.g. `--run-name`, the second call is refused). If the provider stops answering or refuses a
later job, the error lists the folders and the jobs that were sent. Resume each folder with
`Run.load(folder).submit(executor)`. If a job was perhaps sent (`SUBMITTING`, `INCOMPLETE`),
this stops: check with the provider, then name the basis in `resubmit`.

**Settings of a retry.** The run directory decides what a job runs: backend, shots,
seeds, input instances, noise model, error mitigation, compile and sampler options.
The executor you pass provides the account and the submission lock, so a later
session cannot change part of a run through its own defaults:

| what is submitted | settings used |
| --- | --- |
| a retry, automatic or with `resubmit` | those of the job it replaces (`metadata["run_settings"]`) |
| a basis without a job, once the run has started | those the run was created with |
| the first submission of a run | those the run was created with; `ValueError` if the executor's differ |
| a basis named in `rerun` | those of the executor you pass, on the run's backend |

A `UserWarning` lists the executor settings that were not used. A `ValueError`
stops the call before anything is sent if the executor is for another provider, or
another IBM or IonQ backend, or if a job record has no `run_settings` (saved by an
earlier version). `QuantinuumExecutor` cannot restore settings, so other shots or
another optimization level are refused; its device is not checked, because every
Quantinuum backend is saved under the same name. Local runs submit every basis again
with the executor you pass.

IBM circuits of a loaded run are compiled again, with the saved options and
transpiler seed, for the run's own backend (never a device `backend='auto'` would
pick now). As at the first submission, a device that is not operational, is too
small, or lacks the mid-circuit operations of the circuit is refused. Without a fixed
layout, a new calibration can move the circuits to other qubits; heavy-hex bundles and
`initial_layout` fix it. In the session that created the run, its circuits are sent as
they are, unless the job runs with other settings (`rerun`), a coupler or qubit that they
use broke since, or the executor was given another local backend object.

**Results are read with what their job ran.** If the circuits of an IBM job differ from
those of the dry run, because a retry moved or `rerun` used another layout, they are
saved under their own name (`circuits/x_2_transpiled.qpy`) before the job is sent, and
its record names them. `Run.load_circuits` and the analysis then use them, so each bit
is corrected with the readout errors of the qubit it was measured on. IonQ circuits are
compiled at submission: `circuits/` keeps those of the dry run, and results are read with
the seed and input instances saved in the job's record.

Counts belong to the job ids that produced them: after a basis gets a new job,
fetch and analysis ignore its old `counts/<basis>.json` until the new job's
counts replace it. Passing a stale in-memory handle to `fetch_results(jobs=...)`
whose job ids disagree with the current manifest is ignored, leaving both the
current status and stored counts untouched.

`refresh_status` and `fetch_results` wait for the provider without holding the lock, so
an answer can arrive after another session has updated the same record. The updated
record is then kept, so a late `RUNNING` never replaces a saved `DONE`; a late answer can
only add counts that are still missing. The next refresh picks up anything else it had.

`rebuild_bundle(load_run(dir))` rebuilds the circuit bundle from `model`,
`protocol` and `bundle`. Rebuilders are registered per bundle kind in
`runs.BUNDLE_REBUILDERS`: `generic` and `heavy_hex`.

**Count keys** (`counts/<basis>.json`, field `counts`) follow the Qiskit
convention:
- Classical registers appear in reverse creation order, separated by spaces,
  each written most-significant bit first.
- Record bit `j` is term `j`: bonds in `lattice.edges` order, then fields.
  Bit 0 means `s_j = +1`.
- The effective bond sign is the measured sign times the compiled sign.
- Heavy-hex z/x keys read `"<system> <record>"`. Ancilla-basis keys hold the
  record only. Coherent-reuse generic circuits use one `measurement` register.
- Decode with `execution.decode_counts` or
  `measurements.conditioned_energy_from_counts`.
- The file also stores `shots`, `job_id`, `backend`, per-register marginals
  (`register_counts`) and `metadata`.
- With same-job readout calibration, `metadata.readout_calibration` holds the
  calibrated device `qubits` (bit `k` of the calibration keys reads
  `qubits[k]`), the `preparations` `["0", "1"]` and the raw `counts` of both
  circuits. `Run.load_readout_calibration(basis)` reads them.

**`predictions.json`** (one-step circuits only):
- `energy`: the direct energy.
- `cycle_fluxes`: one entry per basis cycle (`bonds` as term indices, `expected` mean flux).
- `per_term`: each term's `kind`, `sites`, `signed_coefficient`, `basis`,
  `correlator` (`s*z_u*z_v` or `s*x_v`), `expected`, `variance` and
  `energy_contribution`.
- `beta`, `angle_mapping`, and a note.

Every value is gauge invariant, so it holds for the `measure_plus`,
`purification`, `zero` and `basis` inputs.

**`analysis/`** (a new analysis replaces these files and leaves others alone):
- `summary.json` contains:
  - bases and shots;
  - decoded record summaries per basis;
  - with z and x counts: `direct_unconditioned_energy`,
    `class_reconstructed_energy`, `absolute_closure_error` and the interpretation;
  - the predictions;
  - `planted_max_abs_z_score`, when the planted comparison applies.
- `<basis>_classes.csv`: gauge-class table per basis.
- `class_energies.csv`: class-conditioned energies.
- `planted_comparison.csv`: per-term correlators, fluxes and energy, with
  columns `expected`, `measured`, `stderr` and `z_score`.
- With readout mitigation (IBM runs):
  - `readout_mitigated_comparison.csv`: the same rows with `raw`,
    `raw_stderr`, `mitigated`, `stderr` (total), `calibration_stderr` (the
    part from a same-job calibration, else 0) and `z_score`. It does not need
    the predictions. With several steps the exact values are not known, so
    `expected` and `z_score` are empty;
  - `readout_mitigated_classes.csv`: mitigated class probabilities (with
    ancilla counts);
  - `readout_calibration.csv`: same-job calibration per job and qubit, with
    the snapshot's values and drift z-scores;
  - `readout_flip_correlations.csv`: per job, preparation and qubit pair,
    joint readout flips against independence (`p_value`, Holm-adjusted
    `p_value_holm` over the run; empty if one of the qubits never flipped);
  - `summary.json["readout_mitigation"]`: `source`, `direct_energy`,
    `direct_energy_stderr`, `direct_energy_calibration_stderr`,
    `raw_direct_energy`, `max_abs_z_score` and, with a same-job calibration,
    `calibration` (jobs, qubits, mean errors, largest drift,
    `correlated_flips`) and `snapshot` (the same numbers mitigated with the
    snapshot). If the mitigation you asked for is not possible, or a calibration
    could not be read, `error` says why. With a same-job calibration, that `error` is
    in `snapshot`: the mitigated estimates are complete, but the largest drift and the
    snapshot and drift columns of `readout_calibration.csv` are missing.


## Method style

`HoneycombEmbedding`, `CircuitBundle`, `GaugeITEExperiment`, `Run` and
`ExperimentResult` offer every step as a method. Each method calls the module
function of the same step, which keeps working unchanged. In Jupyter notebooks,
`HoneycombEmbedding`, `CompiledPlan`, `Run`, `RunManifest` and `ExperimentResult`
also display as compact HTML summary cards:

```python
emb = HoneycombEmbedding.from_backend(backend, 6)                 # embed_honeycomb
bundle = emb.bundle(beta=1.0)                                     # build_heavy_hex_bundle
exp = GaugeITEExperiment.from_bundle(bundle, executor=executor)   # unified experiment object
run = Run.create(bundle, executor, root="runs", run_id="pilot")   # create_run
run.submit(executor)                                              # submit_run
run.refresh(); run.fetch(); run.status_table()                    # refresh_status, fetch_results
summary = run.analyse()                                           # analyse_run
energy = result.direct_energy()                                   # ExperimentResult analysis
```
