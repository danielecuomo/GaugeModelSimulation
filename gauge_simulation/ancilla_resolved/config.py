"""Immutable configuration objects for reproducible experiments."""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from types import MappingProxyType
from typing import Any

from .models import TFIMSpec
from .protocols import ITEProtocol


PROVIDERS = {"aer", "ibm", "ionq", "quantinuum"}
OBSERVABLES = {"class_probabilities", "trajectory_records", "energy"}

#: Provider-specific options accepted by :func:`executors.create_executor`.
PROVIDER_OPTION_KEYS: Mapping[str, frozenset[str]] = MappingProxyType(
    {
        "aer": frozenset(),
        "ibm": frozenset({"initial_layout", "sampler_options", "require_swap_free"}),
        "ionq": frozenset({"noise_model", "input_instances", "mixed_input", "error_mitigation"}),
        "quantinuum": frozenset(),
    }
)
#: Substrings of option names that indicate a credential (case-insensitive).
SECRET_MARKERS = ("token", "api_key", "apikey", "password", "secret", "credential")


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
        if self.shots <= 0:
            raise ValueError("shots must be positive.")
        if self.optimization_level is not None and self.optimization_level not in range(4):
            raise ValueError("optimization_level must be 0, 1, 2, or 3.")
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
    """Complete scientific and execution configuration for one experiment."""

    spec: TFIMSpec
    protocol: ITEProtocol
    observable: str = "class_probabilities"
    execution: ExecutionConfig = ExecutionConfig()

    def __post_init__(self) -> None:
        observable = str(self.observable).lower()
        if observable not in OBSERVABLES:
            raise ValueError(f"observable must be one of {sorted(OBSERVABLES)}.")
        object.__setattr__(self, "observable", observable)


__all__ = [
    "ExecutionConfig",
    "ExperimentConfig",
    "FrozenMapping",
    "OBSERVABLES",
    "PROVIDERS",
    "PROVIDER_OPTION_KEYS",
    "SECRET_MARKERS",
    "normalize_provider_options",
    "thaw",
    "validate_provider_options",
]
