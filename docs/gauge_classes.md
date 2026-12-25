# From measurement bits to gauge classes

The classifier performs these steps for every measured count key:

1. Restore Qiskit's displayed bit order to the package's record order.
2. Convert bit `0` to sign `+1` and bit `1` to sign `-1`.
3. Separate bond-term signs from transverse-field signs at every step.
4. Combine measured bond signs with any bond signs compiled into the circuit.
5. Multiply bond signs around each plaquette and independent cycle.
6. Encode negative independent-cycle fluxes in an integer `class_id`.
7. Aggregate the observed records by their final class.

For open rectangular lattices, the independent cycle fluxes are the
plaquette fluxes. Periodic lattices additionally need non-contractible Wilson
loops, so `cycle_fluxes` is the complete class label while
`plaquette_fluxes` remains useful local information.

The command

```bash
gauge-ite classify counts.json --rows 2 --cols 3
```

writes both the record-level `branches.csv` and the aggregated `classes.csv`.
The file can also be `counts/<basis>.json` of a run folder. The lattice and the protocol
are then those of the run, and the options are not needed.
