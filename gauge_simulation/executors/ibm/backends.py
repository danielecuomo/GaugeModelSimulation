"""IBM backend resolution helpers, native-layout checks and QPU-time estimates."""

from __future__ import annotations

from collections import Counter
from collections.abc import Iterable, Mapping, Sequence
import math
import re
from typing import Any

from qiskit import QuantumCircuit

from ...heavy_hex import MAX_COUPLER_ERROR, faulty_components
from ..base import active_qubits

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


def _json_number(value: Any) -> float | None:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if number == number else None  # drop NaN


def parse_emulator_name(selection: str) -> tuple[str, str] | None:
    """``(device, scheduling)`` of an ``"emulator:<device>[:alap|:asap]"`` name.

    The name that a saved run gives its emulator, ``"emulator_<device>[_asap]"``, works
    too. Returns ``None`` for any other selection. The device keeps its spelling
    (fake names are matched case-insensitively later); the scheduling is
    lower case and ``"alap"`` when omitted.
    """

    text = selection.strip()
    if text.lower().startswith("emulator_"):
        name = text[len("emulator_") :]
        if name.lower().endswith("_asap"):
            name = f"{name[: -len('_asap')]}:asap"
        text = f"{EMULATOR_PREFIX}{name}"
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


def check_faulty_components(compiled: QuantumCircuit, backend: Any) -> list[str]:
    """List uses of broken couplers and faulty qubits in a transpiled circuit.

    Broken couplers and faulty qubits are those of
    :func:`~gauge_simulation.heavy_hex.faulty_components`
    without its readout threshold: couplers whose calibrated two-qubit error
    is at least ``MAX_COUPLER_ERROR`` (IBM reports a broken coupler with error
    1.0) or that the backend properties flag, and qubits the properties flag.
    A gate on a broken coupler wipes out its term, so a layout saved on an
    earlier calibration must be checked again before it runs.
    """

    flagged, broken = faulty_components(backend, max_readout_error=math.inf)
    problems: list[str] = []
    if broken:
        hits: Counter[tuple[str, tuple[int, int]]] = Counter()
        for instruction in compiled.data:
            if len(instruction.qubits) != 2 or instruction.operation.name == "barrier":
                continue
            p, q = sorted(compiled.find_bit(qubit).index for qubit in instruction.qubits)
            if (p, q) in broken:
                hits[(instruction.operation.name, (p, q))] += 1
        if hits:
            listed = ", ".join(
                f"{name} on {pair} x{count}" for (name, pair), count in sorted(hits.items())[:5]
            )
            more = "" if len(hits) <= 5 else f" (+{len(hits) - 5} more pairs)"
            problems.append(
                f"two-qubit gates on broken couplers (error >= {MAX_COUPLER_ERROR} or flagged "
                f"faulty): {listed}{more}"
            )
    if flagged:
        on_faulty = sorted(set(active_qubits(compiled)) & set(flagged))
        if on_faulty:
            problems.append(f"active qubits flagged faulty by the backend: {on_faulty}")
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


def plan_qpu_seconds(metadata: Mapping[str, Any], shots: int | None = None) -> float | None:
    """Rough QPU seconds of one compiled IBM job, from a plan's ``metadata``.

    The experiment circuit's :func:`qpu_time_estimate` plus, when the plan
    carries same-job readout calibration, the estimate of its calibration
    pubs. ``None`` when either is unknown. Accepts ``CompiledPlan.metadata``
    and the ``metadata`` of a saved ``compile_stats`` entry alike. ``shots`` is
    for the same circuits with another number of shots.
    """

    estimate = metadata.get("qpu_time_estimate")
    if not isinstance(estimate, Mapping):
        return None
    seconds, planned = _json_number(estimate.get("seconds")), _json_number(estimate.get("shots"))
    calibration = metadata.get("readout_calibration")
    if seconds is not None and calibration:
        extra = None
        if isinstance(calibration, Mapping):
            extra = _json_number(calibration.get("qpu_time_estimate_seconds"))
        seconds = None if extra is None else seconds + extra
    if seconds is None or shots is None or shots == planned:
        return seconds
    return seconds * shots / planned if planned else None


def is_local_backend(backend: Any) -> bool:
    """True for fake/simulator backends that never reach a real QPU."""

    module = type(backend).__module__
    if "fake_provider" in module or module.startswith("qiskit_aer"):
        return True
    return not module.startswith("qiskit_ibm_runtime")
