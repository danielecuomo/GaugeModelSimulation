# Adisa & Cuomo (2026) — reproduction and notebooks

These notebooks and the fixed configuration accompany *Quenched Thermodynamics
from Ancilla-Assisted Imaginary-Time Evolution* (Adisa & Cuomo,
[arXiv:2610.38707](https://arxiv.org/abs/2610.38707)), ported from the paper-2
companion release into `gauge_simulation.ancilla_resolved`. All three notebooks
are stored **with their outputs**, each executed top to bottom in one fresh
kernel so they can be read directly on GitHub without running anything.

Install the package in editable mode from the repository root (`pip install -e .`)
so every notebook and CLI command imports `gauge_simulation.ancilla_resolved`
directly.

## Reproducing the tables and figures

Run either the installed CLI or the compatibility wrapper from the repository
root (both validate `--config` against the fixed paper settings):

```bash
gauge-ite paper --output artifacts/paper
# or with the explicit config file:
gauge-ite paper --config notebooks/adisa_2026/configs/paper_2x3.json --output artifacts/paper
# or via the script wrapper:
python scripts/reproduce_paper.py --output artifacts/paper
```

Outputs are written under `artifacts/paper/` (gitignored):

- `tables/`: the 17 CSV tables used for numerical statements;
- `figures/`: PNG files for inspection and PDF files for publication.

The default [`configs/paper_2x3.json`](configs/paper_2x3.json) configuration
uses a 2×2 open lattice for exact operator certification and a 2×3 open lattice
for gauge-class probabilities and class-conditioned energies. The seed controls
finite-shot simulator samples only; exact tables do not depend on the seed.

See [`docs/paper_code_map.md`](../../docs/paper_code_map.md) for the direct
link between each paper result and the function that calculates it.

## Notebooks

- [`quickstart.ipynb`](quickstart.ipynb) — shortest path from a `TFIMSpec` to
  exact clean thermodynamics, a circuit diagram, and a decoded gauge-class table.
- [`teaching_walkthrough.ipynb`](teaching_walkthrough.ipynb) — self-contained
  47-cell walkthrough covering lattice term ordering, loop fluxes and gauge
  equivalence, circuit architectures (`coherent_reuse`, `fresh_trajectory`,
  `measure_reset_trajectory`), exact vs linear angles, record decoding and
  persistence, exact class Gibbs thermodynamics, uniform/annealed/quenched vs
  circuit-native weights, class-conditioned energies, operator certification,
  gauge covariance, and input preparation. Runs entirely in memory without
  writing to `runs/` or `artifacts/`.
- [`paper_reproduction.ipynb`](paper_reproduction.ipynb) — runs
  `reproduce_paper_results` with the settings of `configs/paper_2x3.json`
  (written out in its first code cell; it does not read the file), writing the
  17 CSV tables and 6 principal figures (PNG and PDF) to `artifacts/paper` and
  displaying the summary tables inline.

To re-execute these notebooks in place:

```bash
python scripts/execute_notebooks.py notebooks/adisa_2026
```
