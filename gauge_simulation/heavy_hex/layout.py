"""Backend compatibility checks and resource tables for heavy-hex layouts."""

from __future__ import annotations

import math
from typing import Any, Sequence

from ..circuits import CircuitBundle
from .circuit import logical_two_qubit_pairs
from .embedding import HoneycombEmbedding
from .target import (
    MAX_COUPLER_ERROR,
    MAX_QUBIT_GATE_ERROR,
    PhysicalEdge,
    _backend_name,
    coupling_edges_from_backend,
    faulty_components,
)

def _layout_targets(
    bundle_or_embedding: CircuitBundle | HoneycombEmbedding,
) -> tuple[list[int], list[tuple[str, int, int]], bool] | None:
    """Extract ``(used_qubits, labelled_pairs, dynamic)``, or ``None`` if no physical layout."""

    if isinstance(bundle_or_embedding, HoneycombEmbedding):
        embedding = bundle_or_embedding
        pairs = [(f"{a}-{b}", a, b) for a, b in embedding.interaction_edges()]
        return list(embedding.physical_qubits), pairs, embedding.is_dynamic
    if isinstance(bundle_or_embedding, CircuitBundle):
        bundle = bundle_or_embedding
        if bundle.physical_layout is None:
            return None
        layout = bundle.physical_layout
        pairs = [
            (f"logical {i}-{j}", layout[i], layout[j]) for i, j in logical_two_qubit_pairs(bundle)
        ]
        return list(layout), pairs, "reset" in bundle.circuit.count_ops()
    raise TypeError("Pass a CircuitBundle or a HoneycombEmbedding.")


def _check_interaction_edges(
    pairs: Sequence[tuple[str, int, int]],
    coupling: set[PhysicalEdge],
    broken: frozenset[PhysicalEdge],
    name: str,
) -> list[str]:
    problems: list[str] = []
    reported: set[PhysicalEdge] = set()
    for label, p, q in pairs:
        edge = (min(p, q), max(p, q))
        if edge in reported:
            continue
        if edge not in coupling:
            reported.add(edge)
            problems.append(
                f"Interaction {label} -> physical ({p}, {q}) is not a coupling edge of {name}."
            )
        elif edge in broken:
            reported.add(edge)
            problems.append(
                f"Interaction {label} -> physical ({p}, {q}) uses a broken coupler of {name} "
                f"(two-qubit error >= {MAX_COUPLER_ERROR} or flagged faulty); re-embed the patch."
            )
    return problems


def _check_target_capabilities(
    target: Any, used: Sequence[int], dynamic: bool, name: str
) -> list[str]:
    if target is None:
        return []
    problems: list[str] = []
    names = set(getattr(target, "operation_names", ()) or ())
    if "measure" not in names:
        problems.append(f"{name} does not support measurement.")
    else:
        measure = target["measure"]  # the key None stands for every qubit
        measurable = set(used) if None in measure else {qargs[0] for qargs in measure}
        missing = sorted(q for q in used if q not in measurable)
        if missing:
            problems.append(f"Qubits {missing} cannot be measured on {name}.")
    if dynamic and "reset" not in names:
        problems.append(f"The circuit reuses ancillas (reset) but {name} has no reset.")
    return problems


def check_layout_on_backend(
    bundle_or_embedding: CircuitBundle | HoneycombEmbedding,
    backend: Any,
) -> list[str]:
    """List the reasons a fixed layout cannot run SWAP-free on ``backend``.

    An empty list means every two-qubit interaction maps to a coupling edge
    that is not broken (:func:`faulty_components`), every used qubit exists,
    can be measured and is not faulty (a broken one-qubit gate, or flagged by
    the backend properties), and reset is available when the circuit is
    dynamic. A layout built for one device is generally invalid on another
    (e.g. FakeFez vs FakeTorino), and a saved layout can go stale on the same
    device when a coupler or a qubit breaks.
    Qubits with a high readout error are not reported (they run, with a
    large readout correction); :func:`embed_honeycomb` avoids them.
    """

    coupling = set(coupling_edges_from_backend(backend))
    name = _backend_name(backend) or type(backend).__name__
    target = getattr(backend, "target", None)
    num_qubits = getattr(backend, "num_qubits", None) or (
        1 + max((v for _, v in coupling), default=-1)
    )
    extracted = _layout_targets(bundle_or_embedding)
    if extracted is None:
        return ["The bundle has no physical_layout; nothing to check."]
    used, pairs, dynamic = extracted

    problems = [
        f"Qubit {qubit} does not exist on {name} ({num_qubits} qubits)."
        for qubit in used
        if not 0 <= qubit < int(num_qubits)
    ]
    flagged, broken = faulty_components(backend, max_readout_error=math.inf)
    problems.extend(_check_interaction_edges(pairs, coupling, broken, name))
    faulty_used = sorted(set(used) & set(flagged))
    if faulty_used:
        problems.append(
            f"Qubits {faulty_used} are faulty on {name} (one-qubit gate error >= "
            f"{MAX_QUBIT_GATE_ERROR} or flagged faulty); re-embed the patch."
        )
    problems.extend(_check_target_capabilities(target, used, dynamic, name))
    return problems


def heavy_hex_resource_table(
    embeddings: Sequence[HoneycombEmbedding],
) -> list[dict[str, Any]]:
    """Summaries of several embeddings (convenience for plans and notebooks)."""

    return [embedding.summary() for embedding in embeddings]
