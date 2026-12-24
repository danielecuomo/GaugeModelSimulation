# Contributing to GaugeModelSimulation

Contributions, bug reports, and documentation improvements are welcome. This
guide summarizes the development setup, checks, and safety rules used in this
repository.

## Setup

Python 3.11–3.14 is supported. Create a virtual environment and install the
package in editable mode with the development and notebook extras:

```bash
python -m venv .venv
source .venv/bin/activate   # Windows: .venv\Scripts\activate
python -m pip install -e ".[dev,notebook]"
```

*(Use `pip install -e ".[test,ionq]"` if you do not need `ruff` or JupyterLab; the fast
test suite needs `qiskit-ionq`.)*

## Safety rules

- **Never commit credentials, tokens, API keys, or saved provider profiles.**
  IBM credentials live in a local Qiskit Runtime profile (`gauge-ite configure ibm`);
  IonQ uses the `IONQ_API_KEY` environment variable.
- **Never submit jobs to real quantum hardware or cloud simulators in tests,
  notebooks, or unapproved runs.** The IBM and IonQ executors send nothing to a
  provider unless created with `submit=True`; `QuantinuumExecutor` has no such
  lock and submits to whatever pytket backend it is given. Aer and
  `PlantedExecutor` run locally. Use Aer, `PlantedExecutor`, fake IBM backends
  (`fake_fez`, ...), or `DeviceLikeEmulator` (`emulator:fake_fez`) for offline
  development.
- **Keep generated outputs out of git.** `runs/` (outside the package
  `gauge_simulation/runs/`), `artifacts/`, and `decoded_counts/`
  are gitignored.

## Checks to run before opening a PR

```bash
# Lint (same scope as CI)
ruff check gauge_simulation tests tools --select F

# Fast test suite (runs in ~1 min; excludes slow and hardware markers by default)
python -m pytest -q
```

If you change numerical physics, heavy-hex circuits, readout mitigation, the
Adisa & Cuomo (2026) workflow, or notebooks, also run the slow suite (numerical
sweeps, paper table check, and quick notebook re-executions):

```bash
python -m pytest -m slow -q
```

The slow suite takes about 7 minutes and 2 GB of RAM.

CI runs the fast suite on Python 3.11–3.14, and once without `qiskit-ionq`, for
every pull request and for pushes to `main`. A branch without a pull request
gets no CI run: open a pull request (a draft is fine), or, with write access,
start the workflow on that branch from **Actions → tests → Run workflow**, which
also runs the slow suite (Python 3.13). Both suites also run every Monday on
`main`, to catch new Qiskit and Aer releases within the supported version
ranges.

## Notebooks

Stored notebooks in `notebooks/tutorials/` and
`notebooks/paper_2_quenched_classes/` are kept **with their
outputs** so they can be read on GitHub without executing them. After editing a notebook, re-execute it cleanly from top
to bottom in a fresh kernel:

```bash
python tools/execute_notebooks.py path/to/notebook.ipynb
```

Static checks in `tests/test_notebooks.py` enforce:

- sequential execution counts `1..N` with no error outputs;
- plain Python only (no `%` or `!` cell/line magics);
- no leaked local host paths (`/Users/`, `/home/`, `/tmp/`, `/root/`) or
  credential-like literals;
- file size under 2 MB;
- every tutorial and paper notebook linked from its directory's `README.md`.

## Conventions & compatibility

- **Thermal ITE (`gauge_simulation.thermal_ite`):** keep `build_hamiltonian`,
  `GaugeModel` and `plot_simulation_results` working, so the notebooks in
  `notebooks/paper_1_thermal_ite/` stay reproducible.
- **Quenched classes (`gauge_simulation.quenched_classes`):** preserve the public
  helpers used by `quenched_classes.analysis` and the `gauge-ite run --save`
  folder layout documented in [docs/data_dictionary.md](docs/data_dictionary.md).
- **Optional providers:** keep `qiskit-ibm-runtime` and `qiskit-ionq` loaded
  lazily so importing `gauge_simulation` does not import them.
- **Layout:** shared code sits at the top of `gauge_simulation` and never imports
  `thermal_ite` or `quenched_classes`; code that only one method needs goes in its
  subpackage.
- **Architecture:** pure numerical modules (`thermodynamics.py`,
  `measurements.py`, `simulation.py`, `quenched_classes/operational.py`) stay
  functional; use classes where state, lifecycle, or provider polymorphism
  clarify the code. See the architecture table in
  [docs/guide.md](docs/guide.md#package-architecture).

## Pull requests

1. Branch from `main` using a descriptive branch name (e.g.
   `git switch --no-track -c fix/my-change origin/main`).
2. Keep commits focused and include tests for bug fixes or new behavior.
3. Add a line to [CHANGELOG.md](CHANGELOG.md) under *Unreleased* for any user-facing
   change (breaking ones under *Breaking changes*).
4. Open a pull request against `main` summarizing what changed and which checks
   you ran. Review is routed automatically via `.github/CODEOWNERS` (`@danielecuomo`).
