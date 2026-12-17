# Tutorials

Two complementary series for `gauge_simulation.ancilla_resolved`, both stored
**with their outputs**:

- [`basics/`](basics) — seven short notebooks (`00–06`), one per feature of the
  extension (comparing the original and ancilla-resolved APIs, energy estimation, circuit
  architectures, record classification, class thermodynamics, quenched free
  energy, and backend selection).
- [`hardware/`](hardware/README.md) — eight sequential notebooks (`01–08`)
  building up from the single-ancilla instrument to an offline FakeFez pilot
  rehearsal. Nothing in them contacts a real QPU.

Re-execute both folders in place:

```bash
python scripts/execute_notebooks.py notebooks/tutorials
```
