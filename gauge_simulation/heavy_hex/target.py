"""Duck-typed backend target inspection: coupling edges, error scores and faulty components."""

from __future__ import annotations

from collections.abc import Iterator
import math
from statistics import median
from typing import Any, Iterable

from qiskit.circuit import Gate

#: Two-qubit gate error at or above which a coupler counts as broken. IBM
#: calibrations report broken couplers with error 1.0 (FakeFez: 7 of 176).
MAX_COUPLER_ERROR = 0.5
#: One-qubit gate error at or above which a qubit counts as broken; IBM
#: calibrations report error 1.0 here too (FakeStrasbourg: qubit 72).
MAX_QUBIT_GATE_ERROR = 0.5
#: Readout error at or above which :func:`embed_honeycomb` avoids a qubit.
MAX_READOUT_ERROR = 0.25

PhysicalEdge = tuple[int, int]


def _backend_name(backend: Any) -> str | None:
    name = getattr(backend, "name", None)
    if callable(name):
        name = name()
    return None if name is None else str(name)


def _looks_like_backend(value: Any) -> bool:
    return any(hasattr(value, attribute) for attribute in ("coupling_map", "target", "get_edges"))


def coupling_edges_from_backend(backend: Any) -> list[PhysicalEdge]:
    """Undirected, deduplicated coupling edges ``(u, v)``, ``u < v``, sorted.

    Accepts a BackendV2 (``coupling_map`` or ``target.build_coupling_map()``),
    a BackendV1 (``configuration().coupling_map``), a ``CouplingMap`` or an
    iterable of qubit pairs.
    """

    if hasattr(backend, "get_edges"):
        pairs = backend.get_edges()
    else:
        coupling = getattr(backend, "coupling_map", None)
        if coupling is None and getattr(backend, "target", None) is not None:
            coupling = backend.target.build_coupling_map()
        if coupling is None and callable(getattr(backend, "configuration", None)):
            coupling = getattr(backend.configuration(), "coupling_map", None)
        if coupling is None:
            if isinstance(backend, Iterable) and not isinstance(backend, (str, bytes)):
                coupling = backend
            else:
                raise ValueError(
                    f"Cannot read a coupling map from {type(backend).__name__}; pass a "
                    "BackendV2, a CouplingMap or a list of qubit pairs."
                )
        pairs = coupling.get_edges() if hasattr(coupling, "get_edges") else coupling
    edges = set()
    for pair in pairs:
        u, v = (int(pair[0]), int(pair[1]))
        if u != v:
            edges.add((min(u, v), max(u, v)))
    return sorted(edges)


def _finite_error(properties: Any) -> float | None:
    error = getattr(properties, "error", None)
    if error is None:
        return None
    error = float(error)
    return error if math.isfinite(error) else None


def _target_readout_errors(target: Any, names: set[str]) -> dict[int, float]:
    readout: dict[int, float] = {}
    if "measure" not in names:
        return readout
    for qargs, properties in target["measure"].items():
        error = _finite_error(properties)
        if qargs and error is not None:
            readout[int(qargs[0])] = error
    return readout


def _target_gate_errors(
    target: Any, names: set[str], num_qubits: int
) -> Iterator[tuple[tuple[int, ...], float]]:
    """``(qubits, error)`` of every gate on ``num_qubits`` qubits with a finite error."""

    for name in sorted(names):
        try:
            operation = target.operation_from_name(name)
        except Exception:  # noqa: BLE001 - defensive against exotic targets
            continue
        if getattr(operation, "num_qubits", None) != num_qubits:
            continue
        if num_qubits == 1 and not isinstance(operation, Gate):
            continue  # a measurement, a reset or a delay
        for qargs, properties in target[name].items():
            error = _finite_error(properties)
            if qargs is not None and error is not None:
                yield tuple(int(q) for q in qargs), error


def _target_error_maps(
    backend: Any,
) -> tuple[dict[int, float], dict[PhysicalEdge, float], dict[int, float]]:
    """Finite readout, smallest two-qubit and largest one-qubit gate errors of the target."""

    target = getattr(backend, "target", None)
    if target is None:
        return {}, {}, {}
    names = set(getattr(target, "operation_names", ()) or ())
    two_qubit: dict[PhysicalEdge, float] = {}
    for qargs, error in _target_gate_errors(target, names, 2):
        edge = (min(qargs), max(qargs))
        two_qubit[edge] = min(two_qubit.get(edge, math.inf), error)
    one_qubit: dict[int, float] = {}
    for (qubit,), error in _target_gate_errors(target, names, 1):
        one_qubit[qubit] = max(one_qubit.get(qubit, 0.0), error)
    return _target_readout_errors(target, names), two_qubit, one_qubit


def _properties_faulty(backend: Any) -> tuple[set[int], set[PhysicalEdge]]:
    """Faulty qubits and couplers reported by ``backend.properties()``."""

    qubits: set[int] = set()
    couplers: set[PhysicalEdge] = set()
    method = getattr(backend, "properties", None)
    if not callable(method):
        return qubits, couplers
    try:
        properties = method()
    except Exception:  # noqa: BLE001 - provider dependent
        return qubits, couplers
    if properties is None:
        return qubits, couplers
    try:
        qubits.update(int(q) for q in properties.faulty_qubits())
    except Exception:  # noqa: BLE001 - not every properties object has it
        pass
    try:
        for gate in properties.faulty_gates():
            operands = tuple(int(q) for q in getattr(gate, "qubits", ()))
            if len(operands) == 1:
                qubits.update(operands)
            elif len(operands) == 2:
                couplers.add((min(operands), max(operands)))
    except Exception:  # noqa: BLE001 - not every properties object has it
        pass
    return qubits, couplers


def qubit_error_scores(backend: Any) -> dict[int, float]:
    """Heuristic per-qubit cost from ``backend.target`` (lower is better).

    ``score(q) = readout_error(q) + sum of two-qubit gate errors over the
    coupling edges incident to q`` (for each edge the smallest error over its
    directions and over the target's two-qubit operations). Missing or
    non-finite readout (two-qubit) errors are replaced by the median of the
    known readout (two-qubit) errors, or 0 when none is known, so the function
    never fails on incomplete calibration data. A broken coupler (error 1.0 in
    IBM calibrations) adds its full error to both end qubits, so patches avoid
    its neighbourhood where they can: a failed two-qubit calibration often
    points to a defect on one of the two qubits. :func:`embed_honeycomb` in
    any case never places a gate on it (:func:`faulty_components`).
    """

    edges = coupling_edges_from_backend(backend)
    target = getattr(backend, "target", None)
    num_qubits = getattr(backend, "num_qubits", None) or getattr(target, "num_qubits", None)
    if not num_qubits:
        num_qubits = 1 + max((v for _, v in edges), default=-1)

    readout, two_qubit, _ = _target_error_maps(backend)
    default_readout = median(readout.values()) if readout else 0.0
    default_two_qubit = median(two_qubit.values()) if two_qubit else 0.0
    scores = {q: float(readout.get(q, default_readout)) for q in range(int(num_qubits))}
    for edge in edges:
        error = two_qubit.get(edge, default_two_qubit)
        for q in edge:
            scores[q] = scores.get(q, default_readout) + float(error)
    return scores


def faulty_components(
    backend: Any,
    *,
    max_coupler_error: float = MAX_COUPLER_ERROR,
    max_readout_error: float = MAX_READOUT_ERROR,
    max_qubit_gate_error: float = MAX_QUBIT_GATE_ERROR,
) -> tuple[frozenset[int], frozenset[PhysicalEdge]]:
    """Qubits and couplers of ``backend`` that a patch must not use.

    A coupler is faulty when its smallest two-qubit error (over directions and
    two-qubit operations) is at least ``max_coupler_error``, or when
    ``backend.properties().faulty_gates()`` lists a two-qubit gate on it.
    A qubit is faulty when its readout error is at least ``max_readout_error``,
    when one of its one-qubit gates has an error of at least
    ``max_qubit_gate_error``, or when ``backend.properties()`` lists the qubit
    or a one-qubit gate on it as faulty. Couplers are returned as sorted pairs.
    Without calibration data nothing is faulty.
    """

    readout, two_qubit, one_qubit = _target_error_maps(backend)
    qubits = {q for q, error in readout.items() if error >= max_readout_error}
    qubits |= {q for q, error in one_qubit.items() if error >= max_qubit_gate_error}
    couplers = {edge for edge, error in two_qubit.items() if error >= max_coupler_error}
    flagged_qubits, flagged_couplers = _properties_faulty(backend)
    qubits |= flagged_qubits
    couplers |= flagged_couplers
    return frozenset(qubits), frozenset(couplers)
