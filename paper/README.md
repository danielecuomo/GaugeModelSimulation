# Reproducing the paper-2 results

This directory holds the fixed configuration and entry script to regenerate the
numerical tables and principal figures for the ancilla-resolved gauge-class
paper (*Quenched Thermodynamics from Ancilla-Assisted Imaginary-Time
Evolution*, Adisa & Cuomo).

Run either:

```bash
python paper/reproduce.py --output artifacts/paper
```

or through the installed CLI:

```bash
gauge-ite paper --output artifacts/paper
```

The output has two folders (both ignored by git under `artifacts/`):

- `tables/`: the 17 CSV tables used for numerical statements;
- `figures/`: PNG files for inspection and PDF files for publication.

The default `paper/configs/paper_2x3.json` configuration uses a 2x2 open lattice
for exact operator certification and a 2x3 open lattice for gauge-class
probabilities and class-conditioned energies. The seed controls finite-shot
simulator samples only; exact tables do not depend on the seed.

See [docs/paper_code_map.md](../docs/paper_code_map.md) for the direct link
between each paper result and the function that calculates it, and
[notebooks/paper/](../notebooks/paper/README.md) for the executed walkthrough
and reproduction notebooks.
