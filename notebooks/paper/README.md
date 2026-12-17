# Paper-2 notebooks

These three notebooks accompany *Quenched Thermodynamics from Ancilla-Assisted
Imaginary-Time Evolution* (Adisa & Cuomo) and are ported from the paper-2
companion release into `gauge_simulation.ancilla_resolved`. All three are
stored **with their outputs**, each executed top to bottom in one fresh kernel
so they can be read directly on GitHub without running anything.

Install the package in editable mode from the repository root (`pip install -e .`)
so every notebook imports `gauge_simulation.ancilla_resolved` directly.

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
  `reproduce_paper_results` with the settings of `paper/configs/paper_2x3.json`
  (written out in its first code cell; it does not read the file), writing the
  17 CSV tables and 6 principal figures (PNG and PDF) to `artifacts/paper` and
  displaying the summary tables inline.

To re-execute these notebooks in place:

```bash
python scripts/execute_notebooks.py notebooks/paper
```
