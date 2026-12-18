"""JSON normalisation, secret redaction and path helpers for run directories."""

from __future__ import annotations

from collections.abc import Mapping
from datetime import datetime, timezone
import json
import math
from pathlib import Path
import re
from typing import Any

import numpy as np

from ..config import SECRET_MARKERS

REDACTED = "<redacted>"


def json_safe(value: Any) -> Any:
    """Convert ``value`` to JSON-native types (NaN becomes ``None``)."""

    if isinstance(value, Mapping):
        return {str(key): json_safe(item) for key, item in value.items()}
    if isinstance(value, (set, frozenset)):
        return sorted((json_safe(item) for item in value), key=repr)
    if isinstance(value, (list, tuple)):
        return [json_safe(item) for item in value]
    if isinstance(value, np.ndarray):
        return json_safe(value.tolist())
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    if isinstance(value, (int, np.integer)):
        return int(value)
    if isinstance(value, (float, np.floating)):
        number = float(value)
        return None if math.isnan(number) else number
    if value is None or isinstance(value, str):
        return value
    if isinstance(value, Path):
        return str(value)
    name = getattr(value, "name", None)  # enums such as JobStatus / ErrorMitigation
    return str(name) if isinstance(name, str) else str(value)


def redact_secrets(value: Any) -> Any:
    """Replace values stored under credential-like keys by ``"<redacted>"``."""

    if isinstance(value, Mapping):
        output = {}
        for key, item in value.items():
            lowered = str(key).lower()
            if any(marker in lowered for marker in SECRET_MARKERS):
                output[str(key)] = REDACTED
            else:
                output[str(key)] = redact_secrets(item)
        return output
    if isinstance(value, (list, tuple)):
        return [redact_secrets(item) for item in value]
    return value


def _clean(value: Any) -> Any:
    return redact_secrets(json_safe(value))


def _write_json(path: Path, value: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def _utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _safe_name(text: Any) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", str(text)).strip("_") or "run"


def _tupleize(value: Any) -> Any:
    if isinstance(value, list):
        return tuple(_tupleize(item) for item in value)
    return value
