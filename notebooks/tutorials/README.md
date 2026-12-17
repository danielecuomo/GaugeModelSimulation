# Tutorials

Two complementary series for `gauge_simulation.ancilla_resolved`, both stored
**with their outputs**:

- [`basics/`](basics) — six short notebooks (`01–06`), one per feature of the
  extension (energy estimation, circuit architectures, record classification,
  class thermodynamics, quenched free energy, and backend selection).  For a
  side-by-side comparison with the legacy API, see
  [`docs/ancilla_resolved.md`](../../docs/ancilla_resolved.md#comparing-with-the-legacy-api).
- [`hardware/`](hardware/README.md) — eight sequential notebooks (`01–08`)
  building up from the single-ancilla instrument to an offline FakeFez pilot
  rehearsal. Nothing in them contacts a real QPU.

Re-execute both folders in place:

```bash
python scripts/execute_notebooks.py notebooks/tutorials
```
