"""JSON normalisation, secret redaction and path helpers for run directories."""

from __future__ import annotations

from collections.abc import Mapping
from contextlib import contextmanager
from datetime import datetime, timezone
import json
import math
import os
from pathlib import Path
import re
import tempfile
from typing import Any

import numpy as np

from ..config import SECRET_MARKERS

REDACTED = "<redacted>"


def json_safe(value: Any) -> Any:
    """Convert ``value`` to JSON-native types (NaN and infinity become ``None``)."""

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
        return number if math.isfinite(number) else None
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
    text = json.dumps(value, indent=2, sort_keys=True) + "\n"
    fd, tmp_name = tempfile.mkstemp(dir=path.parent, prefix=f".{path.name}.", suffix=".tmp")
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            handle.write(text)
        os.replace(tmp_name, path)
    except BaseException:
        Path(tmp_name).unlink(missing_ok=True)
        raise


def _utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _safe_name(text: Any) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", str(text)).strip("_") or "run"


def _tupleize(value: Any) -> Any:
    if isinstance(value, list):
        return tuple(_tupleize(item) for item in value)
    return value


@contextmanager
def lock_run_dir(path: Path):
    """Acquire an exclusive advisory lock on ``path / '.lock'``.

    The lock file is kept on disk so concurrent callers never lock separate
    inodes on POSIX filesystems.
    """

    path.mkdir(parents=True, exist_ok=True)
    lock_path = path / ".lock"
    with lock_path.open("a+", encoding="utf-8") as handle:
        if os.name == "nt":  # pragma: no cover - Windows only
            import msvcrt

            handle.seek(0)
            msvcrt.locking(handle.fileno(), msvcrt.LK_LOCK, 1)
            try:
                yield
            finally:
                handle.seek(0)
                msvcrt.locking(handle.fileno(), msvcrt.LK_UNLCK, 1)
        else:
            import fcntl

            fcntl.flock(handle.fileno(), fcntl.LOCK_EX)
            try:
                yield
            finally:
                fcntl.flock(handle.fileno(), fcntl.LOCK_UN)
