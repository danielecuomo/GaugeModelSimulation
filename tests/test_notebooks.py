"""Static checks of the executed notebooks (tutorials and paper_2_quenched_classes).

The notebooks are stored with their outputs; these tests do not run them
(``tools/execute_notebooks.py`` does, in minutes). They check that every
notebook is valid, was executed top to bottom in one kernel (execution counts
1, 2, 3, ... in cell order), finished without errors, contains no local paths
in its outputs and compiles as plain Python; that the numbered series have no
gaps; and that every tutorial and paper notebook is listed in its README.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import nbformat
import pytest

ROOT = Path(__file__).resolve().parents[1]
TUTORIALS = ROOT / "notebooks" / "tutorials"
PAPER = ROOT / "notebooks" / "paper_2_quenched_classes"
NOTEBOOKS = sorted(TUTORIALS.glob("*.ipynb")) + sorted(PAPER.glob("*.ipynb"))
#: Output text that would leak this machine's layout or a failed run into the repository.
FORBIDDEN_OUTPUT = re.compile(r"/home/|/tmp/|/root/|/Users/|Traceback \(most recent call last\)")
#: A literal value (16+ characters, not a "..." placeholder) given to a credential-like name.
CREDENTIAL = re.compile(
    r"""(?i)(token|api[_-]?key|secret|password)\\?["']?\s*[:=]\s*\\?["'][^"'.<>\s\\]{16,}"""
)


def _source(cell) -> str:
    source = cell["source"]
    return "".join(source) if isinstance(source, list) else str(source)


def _output_text(output) -> str:
    if output.get("output_type") == "stream":
        return _source({"source": output.get("text", "")})
    data = {
        key: value for key, value in output.get("data", {}).items() if not key.startswith("image/")
    }
    return json.dumps(data)


def _ids(paths: list[Path]) -> list[str]:
    return [path.relative_to(ROOT / "notebooks").with_suffix("").as_posix() for path in paths]


def test_the_series_are_complete_and_indexed() -> None:
    tutorials = [path.name for path in sorted(TUTORIALS.glob("*.ipynb"))]
    assert [name[:3] for name in tutorials] == [f"{index:02d}_" for index in range(0, 9)], tutorials
    readme = (TUTORIALS / "README.md").read_text(encoding="utf-8")
    for name in tutorials:
        assert f"]({name})" in readme, f"{name} is not linked from notebooks/tutorials/README.md"
    paper_notebooks = [path.name for path in sorted(PAPER.glob("*.ipynb"))]
    assert paper_notebooks == [
        "paper_reproduction.ipynb",
        "quickstart.ipynb",
        "teaching_walkthrough.ipynb",
    ], paper_notebooks
    paper_readme = (PAPER / "README.md").read_text(encoding="utf-8")
    for name in paper_notebooks:
        assert f"]({name})" in paper_readme, (
            f"{name} is not linked from notebooks/paper_2_quenched_classes/README.md"
        )


@pytest.mark.parametrize("path", NOTEBOOKS, ids=_ids(NOTEBOOKS))
def test_notebook_was_executed_in_one_pass_without_errors(path: Path) -> None:
    notebook = nbformat.read(path, as_version=4)
    nbformat.validate(notebook)
    assert notebook.metadata["kernelspec"]["name"] == "python3"
    code_cells = [cell for cell in notebook.cells if cell.cell_type == "code"]
    assert code_cells, "a notebook without code"
    counts = [cell.get("execution_count") for cell in code_cells]
    assert counts == list(range(1, len(code_cells) + 1)), (
        f"execution counts {counts}: re-run with tools/execute_notebooks.py"
    )
    outputs = [output for cell in code_cells for output in cell.get("outputs", [])]
    assert outputs, "the notebook is stored without outputs"
    assert not [output for output in outputs if output.get("output_type") == "error"]
    for output in outputs:
        match = FORBIDDEN_OUTPUT.search(_output_text(output))
        assert match is None, f"output contains {match.group(0)!r}"
    assert path.stat().st_size < 2_000_000, "keep stored notebooks below 2 MB"


@pytest.mark.parametrize("path", NOTEBOOKS, ids=_ids(NOTEBOOKS))
def test_notebook_holds_no_credentials(path: Path) -> None:
    # Code, markdown and outputs alike: credentials live in a saved profile or the environment.
    match = CREDENTIAL.search(path.read_text(encoding="utf-8"))
    assert match is None, f"credential-like literal: {match.group(0)[:40]!r}"


@pytest.mark.parametrize("path", NOTEBOOKS, ids=_ids(NOTEBOOKS))
def test_notebook_formulas_have_not_lost_a_backslash(path: Path) -> None:
    r"""A tab in the text is the start of a \times written with one backslash in the JSON file."""

    notebook = json.loads(path.read_text(encoding="utf-8"))
    for cell in notebook["cells"]:
        if cell["cell_type"] == "markdown":
            assert re.search(r"[\a\b\t\v\f\r]", _source(cell)) is None, _source(cell)[:80]


#: Notebooks quick enough for the slow suite (about 2.5 minutes together). Tutorials 5, 6
#: and 8 (1, 6.5 and 2 minutes) are re-executed with ``tools/execute_notebooks.py``.
QUICK = [
    TUTORIALS / name
    for name in (
        "00_basic_tutorial.ipynb",
        "01_one_step_instrument.ipynb",
        "02_small_lattice_end_to_end.ipynb",
        "03_planted_reference_model.ipynb",
        "04_heavy_hex_plan_on_fake_fez.ipynb",
        "07_experiment_files_and_preflight.ipynb",
    )
] + [PAPER / "quickstart.ipynb"]


@pytest.mark.slow
@pytest.mark.parametrize("path", QUICK, ids=_ids(QUICK))
def test_quick_notebook_still_runs(path: Path, tmp_path: Path, monkeypatch) -> None:
    # Runs in memory from the notebook's folder: the stored file is not touched, and the
    # kernel's temporary run directories go to tmp_path. Catches API drift the static checks miss.
    nbclient = pytest.importorskip("nbclient")
    monkeypatch.setenv("TMPDIR", str(tmp_path))
    notebook = nbformat.read(path, as_version=4)
    client = nbclient.NotebookClient(
        notebook,
        timeout=600,
        kernel_name="python3",
        resources={"metadata": {"path": str(path.parent)}},
    )
    client.execute()
    code_cells = [cell for cell in notebook.cells if cell.cell_type == "code"]
    assert [cell.execution_count for cell in code_cells] == list(range(1, len(code_cells) + 1))


@pytest.mark.parametrize("path", NOTEBOOKS, ids=_ids(NOTEBOOKS))
def test_notebook_code_is_plain_python(path: Path) -> None:
    notebook = nbformat.read(path, as_version=4)
    code = "\n\n".join(_source(cell) for cell in notebook.cells if cell.cell_type == "code")
    assert not re.search(r"^\s*[%!]", code, flags=re.MULTILINE), (
        "no IPython magics or shell escapes"
    )
    compile(code, str(path), "exec")
    assert "submit=True" not in code or "is_local_backend" in code or "planted" in code, (
        "submit=True only with a local backend check or the planted provider"
    )
