"""``requirements.txt`` pins every dependency that ``pyproject.toml`` declares."""

from __future__ import annotations

from pathlib import Path
import tomllib

from packaging.requirements import Requirement

ROOT = Path(__file__).resolve().parents[1]


def test_every_dependency_has_a_pinned_version_that_fits() -> None:
    project = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]
    lines = (ROOT / "requirements.txt").read_text(encoding="utf-8").splitlines()
    pins = dict(line.split("==") for line in lines if line and not line.startswith("#"))
    for item in project["dependencies"]:
        requirement = Requirement(item)
        assert requirement.name in pins, f"{requirement.name} is not in requirements.txt"
        assert requirement.specifier.contains(pins[requirement.name]), item
