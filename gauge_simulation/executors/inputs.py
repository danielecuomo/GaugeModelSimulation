"""Random computational-basis inputs that realise a maximally mixed system.

The purification input entangles every system qubit with a reference qubit
that is never measured, so the system starts in the maximally mixed state
:math:`\\mathbb 1/2^n`.  The same input is a uniform mixture of basis states,
so each shot can instead start from a basis state :math:`|z'\\rangle` drawn
uniformly at random.  This removes the :math:`n` reference qubits (2x3: 19
qubits instead of 25), which matters on hardware.

Statistics: the ZZ/X circuits are gauge covariant.  Starting from
:math:`|z'\\rangle` instead of :math:`|0\\cdots0\\rangle` flips bond record
bits by :math:`z'_u z'_v` and Z readouts by :math:`z'`, which leaves cycle
fluxes (gauge classes) and every record-conditioned energy sample
:math:`s_b z_u z_v`, :math:`s_v x_v` unchanged.  Class probabilities and
class-conditioned energies are therefore reproduced exactly in distribution
for any instance set; individual record (branch) frequencies are reproduced
only on average over the random draw of instances.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Iterable, Mapping
from dataclasses import replace

import numpy as np

from ..circuits import CircuitBundle, build_tfim_circuit


def split_shots(shots: int, instances: int) -> tuple[int, ...]:
    """Split ``shots`` over at most ``instances`` parts as evenly as possible.

    The parts sum to ``shots``, each is at least 1, and earlier parts get the
    remainder.  With fewer shots than instances, ``shots`` parts of one shot
    are returned.
    """

    if isinstance(shots, bool) or int(shots) != shots or int(shots) <= 0:
        raise ValueError(f"shots must be a positive integer; got {shots!r}.")
    if isinstance(instances, bool) or int(instances) != instances or int(instances) <= 0:
        raise ValueError(f"instances must be a positive integer; got {instances!r}.")
    shots, instances = int(shots), int(instances)
    count = min(instances, shots)
    base, remainder = divmod(shots, count)
    return tuple(base + (1 if index < remainder else 0) for index in range(count))


def random_basis_instances(
    bundle: CircuitBundle,
    instances: int,
    shots: int,
    seed: int | None,
) -> list[tuple[CircuitBundle, int]]:
    """Replace a purification input by seeded uniform random basis inputs.

    Returns ``(variant_bundle, shots_for_variant)`` pairs.  Each variant is
    ``build_tfim_circuit(spec, replace(protocol, input_mode="basis",
    basis_bits=bits))`` with independent uniform bits (``numpy`` generator
    seeded with ``seed``); the shots are split by :func:`split_shots`.  Only
    generic bundles with ``input_mode="purification"`` are accepted: heavy-hex
    bundles define their own input strategy.
    """

    kind = getattr(bundle, "kind", "generic")
    if kind != "generic":
        raise ValueError(
            f"Random-basis inputs apply to generic bundles; this bundle has kind {kind!r}, "
            "which defines its own input strategy."
        )
    if bundle.protocol.input_mode != "purification":
        raise ValueError(
            "Random-basis inputs replace a purification (maximally mixed) input; "
            f"this bundle uses input_mode={bundle.protocol.input_mode!r}."
        )
    parts = split_shots(shots, instances)
    rng = np.random.default_rng(seed)
    n_system = bundle.spec.num_system_qubits
    bits_table = rng.integers(0, 2, size=(len(parts), n_system))
    reference_system = len(bundle.layout.system_qubits)
    reference_record = bundle.layout.num_record_bits
    variants: list[tuple[CircuitBundle, int]] = []
    for bits, part in zip(bits_table, parts):
        protocol = replace(
            bundle.protocol,
            input_mode="basis",
            basis_bits=tuple(int(bit) for bit in bits),
        )
        variant = build_tfim_circuit(bundle.spec, protocol)
        if (
            variant.layout.num_record_bits != reference_record
            or len(variant.layout.system_qubits) != reference_system
        ):
            raise RuntimeError(
                "Random-basis variant changed the measured register sizes "
                f"(record {variant.layout.num_record_bits} vs {reference_record}, system "
                f"{len(variant.layout.system_qubits)} vs {reference_system}); counts would "
                "not be comparable."
            )
        variants.append((variant, int(part)))
    return variants


def _key_shape(key: str) -> tuple[int, ...]:
    return tuple(len(part) for part in str(key).split(" "))


def aggregate_counts(counts_list: Iterable[Mapping[str, int]]) -> dict[str, int]:
    """Sum count dictionaries that share one key format.

    Every key of every dictionary must have the same register structure
    (number of space-separated registers and their widths); otherwise the
    inputs come from incompatible circuits and ``ValueError`` is raised.
    """

    total: Counter[str] = Counter()
    shape: tuple[int, ...] | None = None
    seen_any = False
    for index, counts in enumerate(counts_list):
        seen_any = True
        for key, value in counts.items():
            key_shape = _key_shape(key)
            if shape is None:
                shape = key_shape
            elif key_shape != shape:
                raise ValueError(
                    f"Count key {key!r} in dictionary {index} has register widths "
                    f"{key_shape}, expected {shape}; aggregate only counts of circuits "
                    "with identical classical registers."
                )
            if int(value) < 0:
                raise ValueError(f"Negative count {value!r} for key {key!r}.")
            total[str(key)] += int(value)
    if not seen_any:
        raise ValueError("aggregate_counts needs at least one count dictionary.")
    return {key: value for key, value in sorted(total.items()) if value > 0}


__all__ = ["aggregate_counts", "random_basis_instances", "split_shots"]
