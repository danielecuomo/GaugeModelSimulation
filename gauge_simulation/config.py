"""Immutable configuration objects for reproducible experiments."""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import dataclass
import json
import math
from pathlib import Path
from types import MappingProxyType
from typing import Any

import numpy as np

from .models import TFIMSpec
from .protocols import ITEProtocol


PROVIDERS = {"aer", "ibm", "ionq", "planted", "quantinuum"}
OBSERVABLES = {"class_probabilities", "trajectory_records", "energy"}

#: Provider-specific options accepted by :func:`executors.create_executor`.
PROVIDER_OPTION_KEYS: Mapping[str, frozenset[str]] = MappingProxyType(
    {
        "aer": frozenset(),
        "ibm": frozenset(
            {"initial_layout", "sampler_options", "require_swap_free", "readout_calibration"}
        ),
        "ionq": frozenset({"noise_model", "input_instances", "mixed_input", "error_mitigation"}),
        "planted": frozenset(),
        "quantinuum": frozenset(),
    }
)
#: Substrings of option names that indicate a credential (case-insensitive).
SECRET_MARKERS = ("token", "api_key", "apikey", "password", "secret", "credential")


def check_shots(shots: Any, name: str = "shots") -> int:
    """Return ``shots`` as a positive ``int``, else raise ``ValueError``; ``1e4`` is accepted."""

    try:
        value = int(shots)
    except (TypeError, ValueError, OverflowError):
        value = 0
    if isinstance(shots, (bool, np.bool_)) or value != shots or value <= 0:
        raise ValueError(f"{name} must be a positive integer; received {shots!r}.")
    return value


def check_seed(seed: Any, name: str = "seed") -> int | None:
    """Return ``seed`` as a non-negative ``int`` (or ``None``), else raise ``ValueError``."""

    if seed is None:
        return None
    if isinstance(seed, bool) or not isinstance(seed, (int, np.integer)) or int(seed) < 0:
        raise ValueError(f"{name} must be a non-negative integer or None; received {seed!r}.")
    return int(seed)


def check_optimization_level(level: Any) -> int:
    """Return the transpiler ``level`` as an ``int``, else raise ``ValueError``."""

    if isinstance(level, bool) or not isinstance(level, (int, np.integer)) or not 0 <= level <= 3:
        raise ValueError(f"optimization_level must be 0, 1, 2, or 3; received {level!r}.")
    return int(level)


class FrozenMapping(Mapping):
    """Read-only, hashable mapping used for frozen provider-option values."""

    __slots__ = ("_data",)

    def __init__(self, data: Mapping[str, Any] | Iterable[tuple[str, Any]] = ()) -> None:
        self._data = dict(data)

    def __getitem__(self, key: str) -> Any:
        return self._data[key]

    def __iter__(self):
        return iter(self._data)

    def __len__(self) -> int:
        return len(self._data)

    def __hash__(self) -> int:
        return hash(frozenset(self._data.items()))

    def __eq__(self, other: object) -> bool:
        if isinstance(other, Mapping):
            return dict(self.items()) == dict(other.items())
        return NotImplemented

    def __repr__(self) -> str:
        return f"FrozenMapping({self._data!r})"


def _freeze(value: Any) -> Any:
    """Recursively turn lists into tuples and mappings into :class:`FrozenMapping`."""

    if isinstance(value, Mapping):
        return FrozenMapping({str(key): _freeze(item) for key, item in value.items()})
    if isinstance(value, (list, tuple)):
        return tuple(_freeze(item) for item in value)
    if isinstance(value, set):
        return tuple(sorted(_freeze(item) for item in value))
    return value


def thaw(value: Any) -> Any:
    """Inverse of the internal freezing: mappings become dicts, tuples become lists."""

    if isinstance(value, Mapping):
        return {str(key): thaw(item) for key, item in value.items()}
    if isinstance(value, tuple):
        return [thaw(item) for item in value]
    return value


def _reject_secrets(value: Any, path: str = "provider_options") -> None:
    if isinstance(value, Mapping):
        for key, item in value.items():
            lowered = str(key).lower()
            if any(marker in lowered for marker in SECRET_MARKERS):
                raise ValueError(
                    f"{path}[{key!r}] looks like a credential. Credentials never go into "
                    "configurations: use a saved IBM profile or the IONQ_API_KEY variable."
                )
            _reject_secrets(item, f"{path}[{key!r}]")
    elif isinstance(value, (list, tuple)):
        for item in value:
            _reject_secrets(item, path)


def normalize_provider_options(
    options: Mapping[str, Any] | Iterable[tuple[str, Any]] | None,
) -> tuple[tuple[str, Any], ...]:
    """Return provider options as a sorted tuple of ``(key, frozen value)`` pairs."""

    if options is None:
        return ()
    pairs = list(options.items()) if isinstance(options, Mapping) else list(options)
    normalized: dict[str, Any] = {}
    for pair in pairs:
        if not isinstance(pair, (tuple, list)) or len(pair) != 2:
            raise ValueError(
                "provider_options must be a mapping or a sequence of (key, value) pairs."
            )
        key, value = pair
        key = str(key).strip()
        if not key:
            raise ValueError("provider option names must be non-empty strings.")
        if key in normalized:
            raise ValueError(f"provider option {key!r} is given more than once.")
        normalized[key] = value
    _reject_secrets(normalized)
    return tuple((key, _freeze(normalized[key])) for key in sorted(normalized))


def validate_provider_options(provider: str, options: Mapping[str, Any]) -> None:
    """Raise ``ValueError`` for option names the provider does not accept."""

    allowed = PROVIDER_OPTION_KEYS.get(provider)
    if allowed is None:
        raise ValueError(f"provider must be one of {sorted(PROVIDERS)}.")
    unknown = sorted(set(options) - set(allowed))
    if unknown:
        accepted = sorted(allowed) if allowed else "none"
        raise ValueError(
            f"Unknown provider option(s) {unknown} for provider {provider!r}; "
            f"accepted options: {accepted}."
        )


@dataclass(frozen=True)
class ExecutionConfig:
    """Describe where and how circuits are executed.

    Credentials are intentionally absent.  IBM credentials are loaded from a
    saved local profile and IonQ reads ``IONQ_API_KEY``; neither is embedded
    in a script, notebook, result, or object representation.

    ``provider_options`` holds provider-specific settings (see
    :data:`PROVIDER_OPTION_KEYS`), e.g. ``{"initial_layout": [...]}`` for IBM
    or ``{"noise_model": "aria-1"}`` for IonQ.  It is stored as a sorted tuple
    of ``(key, value)`` pairs with lists frozen to tuples and mappings to
    read-only, hashable :class:`FrozenMapping` objects (so the configuration
    stays hashable); :attr:`options` exposes it as a read-only mapping and
    :func:`thaw` turns it back into plain dicts and lists.
    """

    provider: str = "aer"
    backend: str | Any = "auto"
    shots: int = 4096
    seed: int | None = 2026
    optimization_level: int | None = None
    profile: str | None = None
    instance: str | None = None
    submit: bool = False
    provider_options: tuple[tuple[str, Any], ...] = ()

    def __post_init__(self) -> None:
        provider = str(self.provider).lower()
        if provider not in PROVIDERS:
            raise ValueError(f"provider must be one of {sorted(PROVIDERS)}.")
        object.__setattr__(self, "shots", check_shots(self.shots))
        object.__setattr__(self, "seed", check_seed(self.seed))
        if self.optimization_level is not None:
            level = check_optimization_level(self.optimization_level)
            object.__setattr__(self, "optimization_level", level)
        options = normalize_provider_options(self.provider_options)
        validate_provider_options(provider, dict(options))
        object.__setattr__(self, "provider", provider)
        object.__setattr__(self, "provider_options", options)

    @property
    def options(self) -> Mapping[str, Any]:
        """Provider options as a read-only mapping."""

        return FrozenMapping(self.provider_options)

    @property
    def resolved_optimization_level(self) -> int:
        if self.optimization_level is not None:
            return self.optimization_level
        if self.provider == "ibm":
            return 3
        if self.provider == "ionq":
            return 1
        return 0


@dataclass(frozen=True)
class ExperimentConfig:
    """Complete scientific and execution configuration for one experiment.

    ``execution`` is ``None`` for an experiment that was given an executor: its settings are
    those of the executor, and each ``CircuitExecution`` of the result records the shots, the
    seed and the device.
    """

    spec: TFIMSpec
    protocol: ITEProtocol
    observable: str = "class_probabilities"
    execution: ExecutionConfig | None = ExecutionConfig()

    def __post_init__(self) -> None:
        observable = str(self.observable).lower()
        if observable not in OBSERVABLES:
            raise ValueError(f"observable must be one of {sorted(OBSERVABLES)}.")
        object.__setattr__(self, "observable", observable)



# ----------------------------------------------------------- experiment files
#: Schema tag of declarative experiment files (``tools/configs/*.json``).
EXPERIMENT_SCHEMA = "gauge-ite-experiment/1"
#: Input strategies of heavy-hex bundles (``build_heavy_hex_bundle``).
HEAVY_HEX_INPUTS = ("measure_plus", "zero", "basis")
#: Gate orders of heavy-hex bundles (``build_heavy_hex_bundle``).
HEAVY_HEX_GATE_ORDERS = ("pinned", "compact")
EXPERIMENT_PROVIDERS = ("aer", "ibm", "ionq", "planted")
_BASES = ("ancilla", "z", "x")
_NAME_CHARACTERS = frozenset(
    "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789._-"
)
_EXPERIMENT_FIELDS = frozenset(
    {
        "schema",
        "name",
        "description",
        "provider",
        "backend",
        "shots",
        "seed",
        "betas",
        "bases",
        "patches",
        "gamma",
        "eta",
        "input",
        "gate_order",
        "calibration",
        "exclude",
        "optimization_level",
        "protocol",
        "provider_options",
        "profile",
        "instance",
        "notes",
    }
)
_PATCH_FIELDS = {
    "heavy_hex": frozenset({"type", "spins", "exclude", "basis_bits"}),
    "rectangular": frozenset({"type", "rows", "cols", "boundary"}),
}
_PROTOCOL_FIELDS = frozenset({"steps", "angle_mapping", "architecture", "input_mode", "basis_bits"})


def _positive_int(value: Any, name: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int) or value <= 0:
        raise ValueError(f"{name} must be a positive integer, got {value!r}.")
    return value


def _qubit_list(value: Any, name: str) -> list[int]:
    if not isinstance(value, list) or any(
        isinstance(q, bool) or not isinstance(q, int) or q < 0 for q in value
    ):
        raise ValueError(f"{name} must be a list of non-negative qubit indices.")
    return list(value)


def _bit_list(value: Any, name: str) -> list[int]:
    bits = [str(bit) for bit in value] if isinstance(value, list) else list(str(value))
    if not bits or set(bits) - {"0", "1"}:
        raise ValueError(f"{name} must be a string or list of 0/1 values, got {value!r}.")
    return [int(bit) for bit in bits]


def _validated_patch(patch: Any, index: int, input_strategy: str) -> dict[str, Any]:
    label = f"patches[{index}]"
    if not isinstance(patch, Mapping) or patch.get("type") not in _PATCH_FIELDS:
        raise ValueError(f"{label} must be an object with type in {sorted(_PATCH_FIELDS)}.")
    kind = patch["type"]
    unknown = sorted(set(patch) - _PATCH_FIELDS[kind])
    if unknown:
        raise ValueError(
            f"{label}: unknown key(s) {unknown} for type {kind!r}; "
            f"allowed: {sorted(_PATCH_FIELDS[kind])}."
        )
    if kind == "rectangular":
        boundary = patch.get("boundary", "open")
        if boundary not in ("open", "periodic"):
            raise ValueError(f"{label}.boundary must be 'open' or 'periodic'.")
        return {
            "type": kind,
            "rows": _positive_int(patch.get("rows"), f"{label}.rows"),
            "cols": _positive_int(patch.get("cols"), f"{label}.cols"),
            "boundary": boundary,
        }
    spins = _positive_int(patch.get("spins"), f"{label}.spins")
    bits = patch.get("basis_bits")
    if input_strategy == "basis":
        if bits is None:
            raise ValueError(f"{label}.basis_bits is required when input is 'basis'.")
        bits = _bit_list(bits, f"{label}.basis_bits")
        if len(bits) != spins:
            raise ValueError(f"{label}.basis_bits needs {spins} bits, got {len(bits)}.")
    elif bits is not None:
        raise ValueError(f"{label}.basis_bits is only used with input 'basis'.")
    return {
        "type": kind,
        "spins": spins,
        "exclude": _qubit_list(patch.get("exclude", []), f"{label}.exclude"),
        "basis_bits": bits,
    }


def _number(value: Any, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise ValueError(f"{name} must be a finite number, got {value!r}.")
    return float(value)


def _check_experiment_keys(data: Any) -> None:
    if not isinstance(data, Mapping):
        raise ValueError("An experiment file must contain a JSON object.")
    _reject_secrets(data, "experiment")
    unknown = sorted(set(data) - _EXPERIMENT_FIELDS)
    if unknown:
        raise ValueError(
            f"Unknown experiment key(s) {unknown}; allowed: {sorted(_EXPERIMENT_FIELDS)}."
        )
    if data.get("schema") != EXPERIMENT_SCHEMA:
        raise ValueError(f"schema must be {EXPERIMENT_SCHEMA!r}, got {data.get('schema')!r}.")


def _experiment_name(name: Any) -> str:
    if not isinstance(name, str) or not name or set(name) - _NAME_CHARACTERS:
        raise ValueError("name must be a non-empty string of letters, digits, '.', '_' or '-'.")
    return name


def _one_of(value: Any, allowed: tuple[str, ...], key: str) -> str:
    if value not in allowed:
        raise ValueError(f"{key} must be one of {list(allowed)}.")
    return value


def _positive_numbers(values: Any, key: str) -> list[float]:
    if not isinstance(values, list) or not values:
        raise ValueError(f"{key} must be a non-empty list of positive numbers.")
    numbers = [_number(value, f"{key}[]") for value in values]
    if min(numbers) <= 0:
        raise ValueError(f"{key} must be positive.")
    return numbers


def _experiment_patches(patches: Any, input_strategy: str) -> list[dict[str, Any]]:
    if not isinstance(patches, list) or not patches:
        raise ValueError("patches must be a non-empty list.")
    return [_validated_patch(patch, i, input_strategy) for i, patch in enumerate(patches)]


def _experiment_backend(backend: Any, provider: str, heavy: bool) -> str | None:
    if backend is not None and not isinstance(backend, str):
        raise ValueError("backend must be a string.")
    if heavy and provider not in ("ibm", "planted"):
        raise ValueError("heavy_hex patches run with provider 'ibm' or 'planted'.")
    if heavy and (backend is None or backend.lower() == "auto"):
        raise ValueError("heavy_hex patches need backend: a device or fake backend name.")
    return backend


def _experiment_bases(bases: Any) -> list[str]:
    if not isinstance(bases, list) or not bases or set(bases) - set(_BASES):
        raise ValueError(f"bases must be a non-empty list drawn from {list(_BASES)}.")
    return list(dict.fromkeys(bases))


def _protocol_fields(protocol: Any, beta: float) -> dict[str, Any]:
    if not isinstance(protocol, Mapping) or set(protocol) - _PROTOCOL_FIELDS:
        raise ValueError(f"protocol may only set {sorted(_PROTOCOL_FIELDS)}.")
    fields = dict(protocol)
    if "steps" in fields:
        fields["steps"] = _positive_int(fields["steps"], "protocol.steps")
    for key in ("angle_mapping", "architecture", "input_mode"):
        if key in fields and not isinstance(fields[key], str):
            raise ValueError(f"protocol.{key} must be a string, got {fields[key]!r}.")
    if fields.get("basis_bits") is not None:
        fields["basis_bits"] = _bit_list(fields["basis_bits"], "protocol.basis_bits")
    ITEProtocol(beta, **fields)  # raises for values that no circuit can have
    return fields


def _experiment_provider_options(provider: str, options: Any) -> dict[str, Any]:
    if not isinstance(options, Mapping):
        raise ValueError("provider_options must be an object.")
    validate_provider_options(provider, options)
    return dict(options)


def validate_experiment_file(data: Any) -> dict[str, Any]:
    """Validate a declarative experiment description; return it with defaults filled.

    JSON object with schema :data:`EXPERIMENT_SCHEMA`.  Required: ``schema``,
    ``name``, ``provider`` (aer, ibm, ionq or planted), ``shots``, ``betas``
    and ``patches``.  Optional (default): ``description``, ``backend``,
    ``seed`` (2026), ``bases`` (``["ancilla", "z", "x"]`` with heavy-hex
    patches, else ``["z", "x"]``), ``gamma`` and ``eta`` (pi/4), ``input``
    (heavy-hex input strategy, ``"measure_plus"``), ``gate_order`` (heavy-hex
    gate order, ``"pinned"``, or ``"compact"``), ``calibration`` (true:
    calibration-aware embedding), ``exclude`` (qubits never used),
    ``optimization_level``, ``protocol`` (ITEProtocol fields for rectangular
    patches), ``provider_options``, ``profile`` and ``instance`` (IBM profile
    *names*), ``notes``.  A patch is ``{"type": "heavy_hex", "spins": n}``
    (optional ``exclude``, and ``basis_bits`` when ``input`` is ``"basis"``),
    embedded on ``backend`` for provider ibm or planted, or ``{"type":
    "rectangular", "rows": r, "cols": c}`` (optional ``boundary``).  Unknown
    keys and credential-like keys raise ``ValueError``.
    """

    _check_experiment_keys(data)
    name = _experiment_name(data.get("name"))
    provider = _one_of(data.get("provider"), EXPERIMENT_PROVIDERS, "provider")
    betas = _positive_numbers(data.get("betas"), "betas")
    given = data.get("input")
    input_strategy = _one_of("measure_plus" if given is None else given, HEAVY_HEX_INPUTS, "input")
    gate_order = _one_of(data.get("gate_order", "pinned"), HEAVY_HEX_GATE_ORDERS, "gate_order")
    patches = _experiment_patches(data.get("patches"), input_strategy)
    heavy = any(patch["type"] == "heavy_hex" for patch in patches)
    backend = _experiment_backend(data.get("backend"), provider, heavy)
    bases = _experiment_bases(data.get("bases", list(_BASES) if heavy else ["z", "x"]))
    protocol = _protocol_fields(data.get("protocol", {}), betas[0])
    if protocol and all(patch["type"] == "heavy_hex" for patch in patches):
        raise ValueError(
            "protocol is only used by rectangular patches: a heavy_hex circuit is always one "
            "exact_kraus step, and 'input' chooses its input."
        )
    if given is not None and not heavy:
        raise ValueError(
            "input is only used by heavy_hex patches; rectangular ones take protocol.input_mode."
        )
    level = data.get("optimization_level")
    if level is not None:
        level = check_optimization_level(level)
    for key in ("description", "profile", "instance", "notes"):
        if data.get(key) is not None and not isinstance(data[key], str):
            raise ValueError(f"{key} must be a string.")
    if not isinstance(data.get("calibration", True), bool):
        raise ValueError("calibration must be true or false.")
    options = data.get("provider_options")
    options = _experiment_provider_options(provider, {} if options is None else options)
    return {
        "schema": EXPERIMENT_SCHEMA,
        "name": name,
        "description": data.get("description"),
        "provider": provider,
        "backend": backend,
        "shots": check_shots(data.get("shots")),
        "seed": check_seed(data.get("seed", 2026)),
        "betas": betas,
        "bases": bases,
        "patches": patches,
        "gamma": _number(data.get("gamma", math.pi / 4), "gamma"),
        "eta": _number(data.get("eta", math.pi / 4), "eta"),
        "input": input_strategy if heavy else None,
        "gate_order": gate_order,
        "calibration": data.get("calibration", True),
        "exclude": _qubit_list(data.get("exclude", []), "exclude"),
        "optimization_level": level,
        "protocol": protocol,
        "provider_options": options,
        "profile": data.get("profile"),
        "instance": data.get("instance"),
        "notes": data.get("notes"),
    }


def load_experiment_file(path: str | Path) -> dict[str, Any]:
    """Read and validate an experiment file (see :func:`validate_experiment_file`)."""

    path = Path(path)
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        raise ValueError(f"{path} is not valid JSON: {exc}") from exc
    return validate_experiment_file(data)


__all__ = [
    "EXPERIMENT_SCHEMA",
    "ExecutionConfig",
    "ExperimentConfig",
    "FrozenMapping",
    "OBSERVABLES",
    "PROVIDERS",
    "PROVIDER_OPTION_KEYS",
    "SECRET_MARKERS",
    "check_optimization_level",
    "check_seed",
    "check_shots",
    "load_experiment_file",
    "normalize_provider_options",
    "thaw",
    "validate_experiment_file",
    "validate_provider_options",
]
