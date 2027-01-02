"""SWAP-free honeycomb patches on IBM heavy-hex devices.

Heavy-hex coupling graphs are honeycomb lattices whose edges carry one extra
qubit. A patch places

* one spin on each chosen degree-3 qubit;
* one bond ancilla on the degree-2 qubit between two chosen spins (the patch
  is the induced subgraph, so every such qubit carries a bond);
* one field ancilla per spin on a free neighbour that the patch does not use
  (distinct per spin). A spin without a free neighbour (all three neighbours
  are its bond ancillas) runs its field term on one of its own bond ancillas
  after that bond has been measured (measure + reset: a dynamic circuit).

Every interaction is then a nearest-neighbour two-qubit gate, so the circuit
needs no SWAPs and exactly ``2|E| + n`` two-qubit gates.

Primitive (same Kraus operators as the repo primitive,
:math:`K_s=(\\cos\\theta+s\\sin\\theta P)/\\sqrt2`, bit 0 <-> :math:`s=+1`):

* bond ``b = (u, v)`` on ancilla ``a``: RY(2θ_b)(a) → CZ(a, u) → CZ(a, v) → H(a)
  → measure(a) into record bit ``b``;
* field ``v`` on ancilla ``f``: RY(2θ_v)(f) → CX(f → v) → H(f) → measure(f) into
  record bit ``num_bonds + v``;

with θ_j = ``ite_angle(beta, 1, c_j, "exact_kraus")`` and ``c_j`` the signed
coefficient of term ``j`` (package term order: bonds in ``lattice.edges``
order, then fields). Bond Kraus factors commute and fields act on distinct
spins, so the circuit equals the spec-ordered product as long as every field of
spin ``v`` follows all bonds incident to ``v``. The CZs are ordered by a proper
colouring of the ancilla-spin CZ pairs (3 colours when some spin has three
bonds, otherwise 2, e.g. for a lone hexagon).

Gate orders (``gate_order``; both give the same gates and the same instrument):

* ``"pinned"`` (default): on every spin the CZs with ancillas that are reused
  for fields come first, and barriers pin each preparation to the qubits it
  acts on next (a bond ancilla's RY to its two spins; a field ancilla's RY and
  CX to its spin). Prepared ancillas then wait at most a few gate times for
  their first two-qubit gate and for their measurement, whether the device
  runs operations as soon or as late as possible.
* ``"compact"``: the CZs in the fewest parallel layers (one per colour), no
  barriers. Scheduled as soon as possible, the RYs run at the start and wait
  through the scratch measurement of ``"measure_plus"``, and the H that turns
  a field's CX into a CZ leaves its spin in the X basis while a reused ancilla
  is measured and reset. Scheduled as late as possible, CZs that precede a
  reused ancilla's CZ on a spin are pulled early, and their bond ancillas wait,
  entangled with the spins, for the final measurement layer.
  (``docs/physics.md``, section 5, has the emulator numbers.)

Inputs (``input_strategy``):

* ``"measure_plus"`` (default): H on every spin and a scratch measurement into
  that spin's field record bit before any bond (the field measurement
  overwrites it later). The spins collapse to a uniformly random basis state,
  i.e. the maximally mixed input of the one-step planted model
  (:mod:`gauge_simulation.planted`) without purification qubits.
* ``"zero"``: the spins start in ``|0...0>``.
* ``"basis"``: X on spin ``v`` when ``basis_bits[v] == 1``.

By gauge covariance all three give the same law for every gauge-invariant
quantity (fluxes, record x readout correlators, class probabilities and class
energies); only raw record means differ. With ``"zero"`` or ``"basis"`` and no
reused ancilla the circuit is static: every measurement is the last operation
on its qubit and there is no reset.

Logical qubits of a bundle: spins ``0 .. n-1`` (spin order), bond ancillas
``n .. n+E-1`` (edge order), then the free field ancillas (spin order);
``bundle.physical_layout[i]`` is the device qubit of logical qubit ``i``.
"""

from __future__ import annotations

from .circuit import (
    HEAVY_HEX_GATE_ORDERS,
    HEAVY_HEX_INPUT_STRATEGIES,
    build_heavy_hex_bundle,
    embedding_from_bundle,
    logical_two_qubit_pairs,
)
from .embedding import (
    EMBEDDING_FORMAT,
    MAX_FACE_LENGTH as MAX_FACE_LENGTH,
    OBJECTIVES as OBJECTIVES,
    HoneycombEmbedding,
    embed_honeycomb,
)
from .layout import check_layout_on_backend, heavy_hex_resource_table
from .target import (
    MAX_COUPLER_ERROR,
    MAX_QUBIT_GATE_ERROR,
    MAX_READOUT_ERROR,
    PhysicalEdge as PhysicalEdge,
    coupling_edges_from_backend,
    faulty_components,
    qubit_error_scores,
)

__all__ = [
    "EMBEDDING_FORMAT",
    "HEAVY_HEX_GATE_ORDERS",
    "HEAVY_HEX_INPUT_STRATEGIES",
    "MAX_COUPLER_ERROR",
    "MAX_QUBIT_GATE_ERROR",
    "MAX_READOUT_ERROR",
    "HoneycombEmbedding",
    "build_heavy_hex_bundle",
    "check_layout_on_backend",
    "coupling_edges_from_backend",
    "embed_honeycomb",
    "embedding_from_bundle",
    "faulty_components",
    "heavy_hex_resource_table",
    "logical_two_qubit_pairs",
    "qubit_error_scores",
]
