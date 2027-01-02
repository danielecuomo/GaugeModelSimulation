"""IBM backend resolution helpers, native-layout checks and QPU-time estimates."""

from __future__ import annotations

from collections import Counter
from collections.abc import Iterable, Iterator, Mapping, Sequence
import math
import re
import time
from typing import Any
from weakref import WeakKeyDictionary

from qiskit import QuantumCircuit

from ...heavy_hex import MAX_COUPLER_ERROR, MAX_QUBIT_GATE_ERROR, faulty_components
from ..base import active_qubits, backend_name

#: Snake-case names resolved to ``qiskit_ibm_runtime.fake_provider`` classes
#: without any service.  Other ``fake_<name>`` strings are looked up as
#: ``Fake<Name>`` / ``Fake<Name>V2`` in the same module.
FAKE_BACKENDS: Mapping[str, str] = {
    "fake_fez": "FakeFez",
    "fake_torino": "FakeTorino",
    "fake_sherbrooke": "FakeSherbrooke",
    "fake_marrakesh": "FakeMarrakesh",
    "fake_kingston": "FakeKingston",
    "fake_brisbane": "FakeBrisbane",
}

EMULATOR_PREFIX = "emulator:"
# Idle-time placement of ``"emulator:<device>:<scheduling>"`` names; the first is the default.
EMULATOR_SCHEDULING = ("alap", "asap")

#: Seconds before :func:`refresh_calibration` asks for the calibration of a device again.
CALIBRATION_MAX_AGE = 60.0
_calibration_read: WeakKeyDictionary[Any, float] = WeakKeyDictionary()


def _json_number(value: Any) -> float | None:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if number == number else None  # drop NaN


def parse_emulator_name(selection: str) -> tuple[str, str] | None:
    """``(device, scheduling)`` of an ``"emulator:<device>[:alap|:asap]"`` name.

    Returns ``None`` for any other selection. The device keeps its spelling
    (fake names are matched case-insensitively later); the scheduling is
    lower case and ``"alap"`` when omitted.
    """

    text = selection.strip()
    if not text.lower().startswith(EMULATOR_PREFIX):
        return None
    device_name, separator, qualifier = text[len(EMULATOR_PREFIX) :].partition(":")
    device_name = device_name.strip()
    if not device_name or device_name.lower() == "auto":
        raise ValueError(
            "Name the emulated device: 'emulator:fake_fez' (offline) or "
            "'emulator:ibm_fez' (calibration read with the saved profile)."
        )
    scheduling = qualifier.strip().lower() if separator else EMULATOR_SCHEDULING[0]
    if scheduling not in EMULATOR_SCHEDULING:
        raise ValueError(
            f"Unknown emulator scheduling {qualifier.strip()!r} in {text!r}: use "
            f"'emulator:{device_name}' or 'emulator:{device_name}:alap' (idle time as late "
            f"as possible, the default) or 'emulator:{device_name}:asap' (as soon as possible)."
        )
    return device_name, scheduling


def _fake_backend_class(name: str) -> type | None:
    """The fake device whose name in lower case is ``name``, such as ``"fake_fez"``."""

    if not name.startswith("fake_"):
        return None
    from qiskit_ibm_runtime import fake_provider

    stem = "Fake" + "".join(part.capitalize() for part in name[len("fake_") :].split("_"))
    for class_name in (FAKE_BACKENDS.get(name), stem, f"{stem}V2"):
        if class_name and hasattr(fake_provider, class_name):
            return getattr(fake_provider, class_name)
    return None


def local_backend_selection(name: str) -> str | None:
    """``backend=`` string that selects the fake device or emulator called ``name``.

    Returns ``None`` for any other backend, such as an emulator with its own name or noise.
    """

    name = name.lower()
    if _fake_backend_class(name):
        return name
    if not name.startswith("emulator_"):
        return None
    device_name = name.removeprefix("emulator_").removesuffix("_asap")
    if not (_fake_backend_class(device_name) or re.fullmatch("ibm_[a-z0-9]+", device_name)):
        return None
    return f"{EMULATOR_PREFIX}{device_name}{':asap' if name.endswith('_asap') else ''}"


def fake_backend(name: str):
    """Instantiate a ``qiskit_ibm_runtime`` fake backend from a snake-case name.

    Works offline: no account, service or network access is involved.
    """

    key = str(name).strip().lower()
    if not key.startswith("fake_"):
        raise ValueError(f"{name!r} is not a fake backend name (expected 'fake_<device>').")
    try:
        backend_class = _fake_backend_class(key)
    except ImportError as exc:  # pragma: no cover - environment dependent
        raise ImportError("Install qiskit-ibm-runtime to use fake IBM backends.") from exc
    if backend_class is not None:
        return backend_class()
    raise ValueError(
        f"Unknown fake backend {name!r}. Known names: {sorted(FAKE_BACKENDS)} "
        "(other qiskit_ibm_runtime.fake_provider classes work as 'fake_<device>')."
    )


def _operation_names(backend: Any) -> set[str]:
    target = getattr(backend, "target", None)
    operations = set(getattr(target, "operation_names", ()) or ())
    if not operations:
        configuration = getattr(backend, "configuration", None)
        configuration = configuration() if callable(configuration) else configuration
        operations = set(getattr(configuration, "basis_gates", ()) or ())
    return operations


def supports_dynamic_circuits(backend: Any) -> bool:
    """Return whether a backend exposes mid-circuit measurement and reset.

    This is the capability our dynamic circuits need (measure-reset
    trajectories, heavy-hex ancilla reuse); they use no classical
    feed-forward.  IBM backends evolve, so capability is read from the
    selected backend's target rather than from a list of device names.
    """

    return {"measure", "reset"}.issubset(_operation_names(backend))


def coupling_edges(backend: Any) -> tuple[tuple[int, int], ...]:
    """Directed coupling edges ``(control, target)`` of a backend, sorted."""

    coupling_map = getattr(backend, "coupling_map", None)
    if coupling_map is not None and hasattr(coupling_map, "get_edges"):
        return tuple(sorted({(int(a), int(b)) for a, b in coupling_map.get_edges()}))
    target = getattr(backend, "target", None)
    edges: set[tuple[int, int]] = set()
    if target is not None:
        for name in target.operation_names:
            for qargs in target.qargs_for_operation_name(name) or ():
                if qargs is not None and len(qargs) == 2:
                    edges.add((int(qargs[0]), int(qargs[1])))
    return tuple(sorted(edges))


def check_native_layout(
    compiled: QuantumCircuit,
    initial_layout: Sequence[int] | None,
    coupling_edges: Iterable[Sequence[int]],
    *,
    swap_count: int | None = None,
) -> list[str]:
    """List native-layout problems of a transpiled (ISA) circuit.

    Checks, in order: SWAPs inserted by routing (``swap_count`` as measured
    during compilation; otherwise ``swap`` gates left in ``compiled``),
    two-qubit gates on physical pairs absent from ``coupling_edges``
    (treated as undirected), active physical qubits outside the image of
    ``initial_layout`` (logical qubit ``i`` -> physical ``initial_layout[i]``),
    and a final layout that differs from the initial one.  An empty list
    means the circuit runs exactly on the requested qubits without routing.
    """

    problems: list[str] = []
    swaps = int(swap_count) if swap_count is not None else int(compiled.count_ops().get("swap", 0))
    if swaps:
        problems.append(f"routing inserted {swaps} SWAP gate(s)")

    edges = {frozenset((int(a), int(b))) for a, b in coupling_edges if int(a) != int(b)}
    uncoupled: Counter[tuple[str, tuple[int, int]]] = Counter()
    for instruction in compiled.data:
        name = instruction.operation.name
        if name in {"barrier", "measure", "delay"} or len(instruction.qubits) != 2:
            continue
        pair = tuple(sorted(compiled.find_bit(qubit).index for qubit in instruction.qubits))
        if frozenset(pair) not in edges:
            uncoupled[(name, pair)] += 1
    if uncoupled:
        listed = ", ".join(
            f"{name} on {pair} x{count}" for (name, pair), count in sorted(uncoupled.items())[:5]
        )
        more = "" if len(uncoupled) <= 5 else f" (+{len(uncoupled) - 5} more pairs)"
        problems.append(f"two-qubit gates on uncoupled physical pairs: {listed}{more}")

    layout = getattr(compiled, "layout", None)
    expected: list[int] | None = None
    if initial_layout is not None:
        expected = [int(qubit) for qubit in initial_layout]
        outside = sorted(set(active_qubits(compiled)) - set(expected))
        if outside:
            problems.append(f"active physical qubits outside the layout image: {outside}")
    if layout is not None:
        applied = list(layout.initial_index_layout(filter_ancillas=True))
        if expected is None:
            expected = applied
        elif applied != expected:
            problems.append(
                f"transpiler used initial layout {applied} instead of the requested {expected}"
            )
        final = list(layout.final_index_layout(filter_ancillas=True))
        if final != expected:
            problems.append(f"final layout {final} differs from the initial layout {expected}")
    return problems


def refresh_calibration(backend: Any) -> None:
    """Read the current calibration of an IBM device, at most once a minute.

    The backend object of a device keeps the calibration that it read first, even if IBM has
    none to give when it is asked again. Then, or if there was none at all, this raises
    ``RuntimeError``. A local backend has a fixed one.
    """

    if is_local_backend(backend) or not callable(getattr(backend, "refresh", None)):
        return
    now = time.time()  # unlike time.monotonic(), it counts the time that a computer sleeps
    if 0 <= now - _calibration_read.get(backend, -math.inf) < CALIBRATION_MAX_AGE:
        return
    before = backend.properties()
    backend.refresh()
    after = backend.properties()
    if after is None or after is before:
        raise RuntimeError(
            f"IBM gives no current calibration of {backend_name(backend)!r}, so it is not known "
            "what is broken now. Try again later."
        )
    if before is None:  # maybe it came only now, and the target was built without it
        backend.refresh()
    _calibration_read[backend] = now


def _two_qubit_gates(compiled: QuantumCircuit) -> Iterator[tuple[str, tuple[int, int]]]:
    """Name and qubits, sorted, of every two-qubit gate of a transpiled circuit."""

    for instruction in compiled.data:
        if len(instruction.qubits) == 2 and instruction.operation.name != "barrier":
            p, q = sorted(compiled.find_bit(qubit).index for qubit in instruction.qubits)
            yield instruction.operation.name, (p, q)


def used_faulty_components(compiled: QuantumCircuit, backend: Any) -> dict[str, list[Any]]:
    """Every broken coupler and faulty qubit that a transpiled circuit uses.

    ``{"couplers": [[0, 1], [5, 6]], "qubits": [3]}``, or ``{}`` if there is none: a plan
    saves it, so what broke later can be told from what was known.

    Broken couplers and faulty qubits are those of
    :func:`~gauge_simulation.heavy_hex.faulty_components`
    without its readout threshold: couplers whose calibrated two-qubit error
    is at least ``MAX_COUPLER_ERROR`` and qubits with a one-qubit gate error of
    at least ``MAX_QUBIT_GATE_ERROR`` (IBM reports broken gates with error 1.0),
    and those the backend properties flag. A gate on a broken coupler wipes out
    its term, so a layout saved on an earlier calibration must be checked again
    before it runs.
    """

    faulty, broken = faulty_components(backend, max_readout_error=math.inf)
    couplers = broken.intersection(pair for _, pair in _two_qubit_gates(compiled))
    qubits = faulty.intersection(active_qubits(compiled))
    used = {"couplers": [list(pair) for pair in sorted(couplers)], "qubits": sorted(qubits)}
    return {kind: components for kind, components in used.items() if components}


def check_faulty_components(
    compiled: QuantumCircuit, backend: Any, known: Mapping[str, Sequence[Any]] | None = None
) -> list[str]:
    """List uses of broken couplers and faulty qubits in a transpiled circuit.

    They are those of :func:`used_faulty_components` without the ``known`` ones, an earlier
    result of it. A message names at most five couplers, so messages cannot be compared.
    """

    new = {
        kind: [item for item in components if item not in (known or {}).get(kind, ())]
        for kind, components in used_faulty_components(compiled, backend).items()
    }
    problems: list[str] = []
    if couplers := new.get("couplers"):
        hits = Counter(gate for gate in _two_qubit_gates(compiled) if list(gate[1]) in couplers)
        listed = ", ".join(
            f"{name} on {pair} x{count}" for (name, pair), count in sorted(hits.items())[:5]
        )
        more = "" if len(hits) <= 5 else f" (+{len(hits) - 5} more pairs)"
        problems.append(
            f"two-qubit gates on broken couplers (error >= {MAX_COUPLER_ERROR} or flagged "
            f"faulty): {listed}{more}"
        )
    if qubits := new.get("qubits"):
        problems.append(
            f"active qubits that are faulty (one-qubit gate error >= {MAX_QUBIT_GATE_ERROR} "
            f"or flagged faulty): {qubits}"
        )
    return problems


def qpu_time_estimate(
    compiled: QuantumCircuit, backend: Any, shots: int
) -> dict[str, object] | None:
    """Rough QPU time: ``shots * (circuit duration + default rep delay)``.

    The duration comes from ``QuantumCircuit.estimate_duration(target)`` and
    the repetition delay from the backend's ``default_rep_delay``.  Queueing,
    compilation and per-job overheads are not included.  Returns ``None``
    when either number is unavailable (old Qiskit, missing durations,
    control flow).
    """

    target = getattr(backend, "target", None)
    estimate = getattr(compiled, "estimate_duration", None)
    rep_delay = getattr(backend, "default_rep_delay", None)
    if rep_delay is None:
        configuration = getattr(backend, "configuration", None)
        try:
            configuration = configuration() if callable(configuration) else configuration
        except Exception:  # noqa: BLE001 - optional information
            configuration = None
        rep_delay = getattr(configuration, "default_rep_delay", None)
    if target is None or not callable(estimate) or rep_delay is None:
        return None
    try:
        duration = float(estimate(target, unit="s"))
        rep_delay = float(rep_delay)
    except Exception:  # noqa: BLE001 - durations are optional target data
        return None
    if not (math.isfinite(duration) and math.isfinite(rep_delay)):
        return None
    return {
        "seconds": round(int(shots) * (duration + rep_delay), 3),
        "circuit_duration_s": duration,
        "rep_delay_s": rep_delay,
        "shots": int(shots),
        "note": "rough: shots x (circuit duration + default rep delay); excludes queue "
        "time and per-job overhead (a few seconds per job)",
    }


def plan_qpu_seconds(metadata: Mapping[str, Any]) -> float | None:
    """Rough QPU seconds of one compiled IBM job, from a plan's ``metadata``.

    The experiment circuit's :func:`qpu_time_estimate` plus, when the plan
    carries same-job readout calibration, the estimate of its calibration
    pubs. ``None`` when either is unknown. Accepts ``CompiledPlan.metadata``
    and the ``metadata`` of a saved ``compile_stats`` entry alike.
    """

    estimate = metadata.get("qpu_time_estimate")
    seconds = _json_number(estimate.get("seconds")) if isinstance(estimate, Mapping) else None
    calibration = metadata.get("readout_calibration")
    if seconds is None or not calibration:
        return seconds
    if not isinstance(calibration, Mapping):
        return None
    extra = _json_number(calibration.get("qpu_time_estimate_seconds"))
    return None if extra is None else seconds + extra


def is_local_backend(backend: Any) -> bool:
    """True for fake/simulator backends that never reach a real QPU."""

    module = type(backend).__module__
    if "fake_provider" in module or module.startswith("qiskit_aer"):
        return True
    return not module.startswith("qiskit_ibm_runtime")
