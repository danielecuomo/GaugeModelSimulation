"""Fixtures shared by the test files."""

from __future__ import annotations

from collections.abc import Iterator
from importlib.util import find_spec
from unittest import mock

import pytest


@pytest.fixture
def no_ionq_provider() -> Iterator[None]:
    """A test that builds a real IonQ provider fails; without qiskit-ionq none can be built."""

    if find_spec("qiskit_ionq") is None:
        yield
        return
    with mock.patch("qiskit_ionq.IonQProvider", side_effect=AssertionError("no IonQ provider")):
        yield
