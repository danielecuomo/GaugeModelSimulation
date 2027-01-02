"""The documentation describes every command, and the columns that the commands write."""

from __future__ import annotations

from pathlib import Path
import re

import pandas as pd
import pytest

from gauge_simulation import TFIMSpec
from gauge_simulation.cli import build_parser, main
from gauge_simulation.quenched_classes import analysis

DOCS = Path(__file__).parents[1] / "docs"
DICTIONARY = DOCS / "data_dictionary.md"


def _documented_columns() -> tuple[dict[str, set[str]], set[str]]:
    """The columns in the section of each table, and those of the shared sections."""

    tables: dict[str, set[str]] = {}
    shared: set[str] = set()
    sections = [shared]
    for line in DICTIONARY.read_text(encoding="utf-8").splitlines():
        if line.startswith("## "):
            files = re.findall(r"`(\w+\.csv)`", line)
            sections = [tables.setdefault(name, set()) for name in files] or [shared]
        elif line.startswith("| `"):
            for section in sections:
                section.update(re.findall(r"`(\w+)`", line.split("|")[1]))
        elif line.startswith("- `") and ".json" not in line.split(":")[0]:  # not keys of JSON files
            shared.update(re.findall(r"`(\w+)`", line.split(":")[0]))
    return tables, shared


@pytest.fixture(scope="module")
def written_columns(tmp_path_factory) -> dict[str, set[str]]:
    folder = tmp_path_factory.mktemp("tables")
    model = ["--rows", "2", "--cols", "2", "--beta", "0.75"]
    assert main(["quickstart", *model, "--output", str(folder)]) == 0
    assert main(["draw", *model, "--no-png", "--output", str(folder / "circuits")]) == 0
    run = ["run", *model, "--observable", "energy", "--shots", "50", "--save", "--no-png"]
    assert main([*run, "--output-root", str(folder)]) == 0
    square = TFIMSpec.rectangular(2, 2)  # the paper's 2x3 lattice takes minutes
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(analysis.TFIMSpec, "rectangular", lambda *shape: square)
        results = analysis.run_paper_analysis(beta_values=(0.0, 0.75), shots=100)
    analysis.save_result_tables(results, folder)
    columns: dict[str, set[str]] = {}
    for path in folder.rglob("*.csv"):  # a run writes some of its tables once per basis
        columns.setdefault(path.name, set()).update(pd.read_csv(path, nrows=0).columns)
    return columns


def test_every_table_and_column_is_described(written_columns) -> None:
    tables, shared = _documented_columns()
    assert set(tables) == set(written_columns)
    missing = {
        name: sorted(columns - tables[name] - shared)
        for name, columns in written_columns.items()
        if columns - tables[name] - shared
    }
    assert missing == {}


def test_every_described_column_exists(written_columns) -> None:
    tables, shared = _documented_columns()
    outdated = {
        name: sorted(columns - written_columns[name])
        for name, columns in tables.items()
        if columns - written_columns.get(name, set())
    }
    assert outdated == {}
    assert shared - set().union(*written_columns.values()) == set()


def test_the_guide_lists_every_command() -> None:
    section = (DOCS / "guide.md").read_text(encoding="utf-8").split("## Command line")[1]
    section = section.split("\n## ")[0]
    listed = re.findall(r"`([\w-]+)`", " ".join(re.findall(r"^\| (`[^|]+)\|", section, re.M)))
    commands = re.search(r"\{([\w,-]+)\}", build_parser().format_usage())
    assert commands is not None and sorted(listed) == sorted(commands.group(1).split(","))
