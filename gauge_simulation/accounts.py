"""Secure, notebook-free IBM account configuration helpers."""

from __future__ import annotations

from getpass import getpass
import re
from typing import Any

from .config import SECRET_MARKERS

_HIDDEN = "<stored securely>"


def _runtime_service_class():
    try:
        from qiskit_ibm_runtime import QiskitRuntimeService
    except ImportError as exc:  # pragma: no cover - environment dependent
        raise ImportError(
            "Configuring an IBM account needs qiskit-ibm-runtime, a dependency of "
            'gauge_simulation: pip install "qiskit-ibm-runtime>=0.41".'
        ) from exc
    return QiskitRuntimeService


def _redact(value: Any) -> Any:
    """Copy of ``value`` without credentials: secret keys, and logins in proxy addresses."""

    if isinstance(value, dict):
        return {
            key: (
                _HIDDEN
                if any(marker in str(key).lower() for marker in SECRET_MARKERS)
                else _redact(item)
            )
            for key, item in value.items()
        }
    if isinstance(value, (list, tuple)):
        return [_redact(item) for item in value]
    if isinstance(value, str):  # http://user:password@host:port
        return re.sub(r"(?<=://)\S*@", f"{_HIDDEN}@", value)
    return value


def configure_ibm_account(
    *,
    token: str | None = None,
    profile: str = "default",
    instance: str | None = None,
    channel: str = "ibm_quantum_platform",
    overwrite: bool = False,
    set_as_default: bool = True,
) -> dict[str, object]:
    """Save an IBM Runtime account locally and return only safe metadata.

    If ``token`` is omitted, it is requested with a hidden terminal prompt.
    API tokens should never be typed into a notebook or committed script.
    """

    secret = token if token is not None else getpass("IBM Quantum API token: ")
    if not secret.strip():
        raise ValueError("An IBM Quantum API token is required.")
    service_class = _runtime_service_class()
    kwargs: dict[str, object] = {
        "token": secret.strip(),
        "channel": channel,
        "name": profile,
        "overwrite": overwrite,
        "set_as_default": set_as_default,
    }
    if instance:
        kwargs["instance"] = instance
    service_class.save_account(**kwargs)
    return {
        "profile": profile,
        "channel": channel,
        "instance": instance,
        "token": _HIDDEN,
        "set_as_default": set_as_default,
    }


def ibm_account_status(profile: str | None = None) -> dict[str, object]:
    """Report whether a saved IBM profile exists without revealing secrets."""

    service_class = _runtime_service_class()
    accounts = service_class.saved_accounts(name=profile) if profile else service_class.saved_accounts()
    if profile:
        found = bool(accounts)
        selected = accounts
    else:
        found = bool(accounts)
        selected = accounts
    return {
        "profile": profile,
        "configured": found,
        "saved_accounts": _redact(selected),
    }


__all__ = ["configure_ibm_account", "ibm_account_status"]
