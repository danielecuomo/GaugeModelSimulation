"""Create provider executors from one small configuration object."""

from __future__ import annotations

from ..config import ExecutionConfig, thaw, validate_provider_options
from .aer import AerExecutor
from .base import BackendExecutor


def create_executor(config: ExecutionConfig | None = None, **overrides) -> BackendExecutor:
    """Return the requested executor; Aer is the default.

    Provider options (``config.provider_options``) are validated per provider
    and forwarded: IBM accepts ``initial_layout``, ``sampler_options``,
    ``require_swap_free`` and ``readout_calibration``; IonQ accepts
    ``noise_model``, ``input_instances``, ``mixed_input`` and
    ``error_mitigation``.  Both stay locked unless ``config.submit`` is true;
    ``QuantinuumExecutor`` has no such lock.  ``"planted"`` samples the exact
    one-step planted model offline (:class:`planted.PlantedExecutor`, seeded by
    ``config.seed``), to rehearse a whole run without Aer or a device.
    """

    if config is None:
        config = ExecutionConfig(**overrides)
    elif overrides:
        raise ValueError("Pass either an ExecutionConfig or keyword overrides, not both.")

    options = {key: thaw(value) for key, value in config.provider_options}
    validate_provider_options(config.provider, options)

    if config.provider == "aer":
        backend = (
            None
            if isinstance(config.backend, str) and config.backend.lower() == "auto"
            else config.backend
        )
        return AerExecutor(
            shots=config.shots,
            seed=config.seed,
            backend=backend,
            optimization_level=config.resolved_optimization_level,
        )
    if config.provider == "ibm":
        from .ibm import IBMRuntimeExecutor

        return IBMRuntimeExecutor(
            shots=config.shots,
            backend=config.backend,
            profile=config.profile,
            instance=config.instance,
            optimization_level=config.resolved_optimization_level,
            submit=config.submit,
            seed_transpiler=config.seed,
            **options,
        )
    if config.provider == "ionq":
        from .ionq import IonQExecutor

        if config.profile or config.instance:
            raise ValueError(
                "profile/instance are IBM settings; IonQ reads its key from IONQ_API_KEY."
            )
        backend = config.backend
        if isinstance(backend, str) and backend.lower() == "auto":
            backend = "simulator"
        return IonQExecutor(
            backend,
            shots=config.shots,
            submit=config.submit,
            seed=config.seed,
            optimization_level=config.resolved_optimization_level,
            **options,
        )
    if config.provider == "planted":
        from ..planted import PlantedExecutor

        if config.profile or config.instance:
            raise ValueError("The planted provider runs offline; profile/instance do not apply.")
        return PlantedExecutor(shots=config.shots, seed=config.seed)
    if config.provider == "quantinuum":
        if isinstance(config.backend, str):
            raise ValueError(
                "Quantinuum requires a configured backend object in Python."
            )
        from .quantinuum import QuantinuumExecutor

        return QuantinuumExecutor(
            config.backend,
            shots=config.shots,
            optimization_level=config.resolved_optimization_level,
        )
    raise AssertionError(f"Unhandled provider: {config.provider}")


def executor_class_for_provider(provider: str) -> type[BackendExecutor] | None:
    """Return the built-in :class:`BackendExecutor` subclass for ``provider``, or ``None``.

    ``provider`` is matched exactly, as recorded in run manifests (``"ibm"``,
    not ``"IBM"``); :class:`~gauge_simulation.config.ExecutionConfig`
    lower-cases user input before it gets here.
    """

    key = str(provider)
    if key == "aer":
        return AerExecutor
    if key == "ibm":
        from .ibm import IBMRuntimeExecutor

        return IBMRuntimeExecutor
    if key == "ionq":
        from .ionq import IonQExecutor

        return IonQExecutor
    if key == "planted":
        from ..planted import PlantedExecutor

        return PlantedExecutor
    if key == "quantinuum":
        from .quantinuum import QuantinuumExecutor

        return QuantinuumExecutor
    return None


def executor_for_manifest(
    manifest,
    *,
    profile: str | None = None,
    instance: str | None = None,
) -> BackendExecutor:
    """Build a submission-locked executor able to retrieve jobs from ``manifest``."""

    cls = executor_class_for_provider(manifest.provider)
    if cls is None:
        raise ValueError(f"Results of provider {manifest.provider!r} cannot be retrieved by job id.")
    return cls.from_manifest(manifest, profile=profile, instance=instance)


__all__ = ["create_executor", "executor_class_for_provider", "executor_for_manifest"]
