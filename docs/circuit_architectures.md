# Circuit architectures

## Coherent reuse

The same ancilla assigned to a Hamiltonian term is reused during every step.
Only the final ancilla measurement is available. For one step, the record has
a direct sign-configured product-formula interpretation. For several steps,
earlier histories remain coherent and hidden, so the final record must be
treated as an operational branch rather than one static Hamiltonian history.

## Fresh trajectory

Every step receives a new ancilla set. Measuring all sets at the end produces
a time-ordered sequence of signs. This uses the most qubits but exposes the
full trajectory without mid-circuit measurement.

## Measure and reset

Each step measures its ancillas, stores the classical outcomes, resets the
ancillas, and reuses the physical qubits. The recorded information is again a
time-ordered trajectory. The backend must support dynamic circuits.

## Persistent records

A trajectory is persistent when every measured sign is identical at every
step. Only that subset can be read as repeated evolution under the same
sign-configured Hamiltonian. Its probability is reported as
`persistent_probability`. Coherent reuse has no time-resolved record, so this
quantity is deliberately undefined there.

## Logical and transpiled circuits

The logical circuit expresses the scientific algorithm. The measured circuit
adds the requested classical measurements. The transpiled circuit is the gate
sequence accepted by a particular backend. `gauge-ite run` keeps them in
memory by default. `gauge-ite run --save` writes all three to disk, because a
saved hardware or simulator result is not fully reproducible from the logical
diagram alone.
