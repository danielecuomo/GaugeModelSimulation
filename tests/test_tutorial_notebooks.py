"""Static checks of the executed tutorial notebooks (notebooks/tutorials).

The notebooks are stored with their outputs; these tests do not run them
(``scripts/execute_notebooks.py`` does, in minutes). They check that every
notebook is valid, was executed top to bottom in one kernel (execution counts
1, 2, 3, ... in cell order), finished without errors, contains no local paths
in its outputs, compiles as plain Python, and is listed in the series README.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import nbformat
import pytest

ROOT = Path(__file__).resolve().parents[1]
TUTORIALS = ROOT / "notebooks" / "tutorials"
NOTEBOOKS = sorted(TUTORIALS.glob("*.ipynb"))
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


def test_the_series_is_complete_and_indexed() -> None:
    names = [path.name for path in NOTEBOOKS]
    assert len(names) == 7, names
    assert [name[:3] for name in names] == [f"{index:02d}_" for index in range(1, 8)]
    readme = (TUTORIALS / "README.md").read_text(encoding="utf-8")
    for name in names:
        assert f"]({name})" in readme, f"{name} is not linked from notebooks/tutorials/README.md"


@pytest.mark.parametrize("path", NOTEBOOKS, ids=[path.stem for path in NOTEBOOKS])
def test_tutorial_was_executed_in_one_pass_without_errors(path: Path) -> None:
    notebook = nbformat.read(path, as_version=4)
    nbformat.validate(notebook)
    assert notebook.metadata["kernelspec"]["name"] == "python3"
    code_cells = [cell for cell in notebook.cells if cell.cell_type == "code"]
    assert code_cells, "a tutorial without code"
    counts = [cell.get("execution_count") for cell in code_cells]
    assert counts == list(range(1, len(code_cells) + 1)), (
        f"execution counts {counts}: re-run with scripts/execute_notebooks.py"
    )
    outputs = [output for cell in code_cells for output in cell.get("outputs", [])]
    assert outputs, "the notebook is stored without outputs"
    assert not [output for output in outputs if output.get("output_type") == "error"]
    for output in outputs:
        match = FORBIDDEN_OUTPUT.search(_output_text(output))
        assert match is None, f"output contains {match.group(0)!r}"
    assert path.stat().st_size < 2_000_000, "keep stored notebooks below 2 MB"


@pytest.mark.parametrize("path", NOTEBOOKS, ids=[path.stem for path in NOTEBOOKS])
def test_tutorial_holds_no_credentials(path: Path) -> None:
    # Code, markdown and outputs alike: credentials live in a saved profile or the environment.
    match = CREDENTIAL.search(path.read_text(encoding="utf-8"))
    assert match is None, f"credential-like literal: {match.group(0)[:40]!r}"


#: Tutorials quick enough for the slow suite (about 1.5 minutes together). Notebooks 5 and 6
#: (1 and 6.5 minutes) are re-executed with ``scripts/execute_notebooks.py``.
QUICK = (
    "01_one_step_instrument.ipynb",
    "02_small_lattice_end_to_end.ipynb",
    "03_planted_reference_model.ipynb",
    "04_heavy_hex_plan_on_fake_fez.ipynb",
    "07_experiment_files_and_preflight.ipynb",
)


@pytest.mark.slow
@pytest.mark.parametrize("name", QUICK)
def test_quick_tutorial_still_runs(name: str, tmp_path: Path, monkeypatch) -> None:
    # Runs in memory from the notebook's folder: the stored file is not touched, and the
    # kernel's temporary run directories go to tmp_path. Catches API drift the static checks miss.
    nbclient = pytest.importorskip("nbclient")
    monkeypatch.setenv("TMPDIR", str(tmp_path))
    notebook = nbformat.read(TUTORIALS / name, as_version=4)
    client = nbclient.NotebookClient(
        notebook,
        timeout=600,
        kernel_name="python3",
        resources={"metadata": {"path": str(TUTORIALS)}},
    )
    client.execute()
    code_cells = [cell for cell in notebook.cells if cell.cell_type == "code"]
    assert [cell.execution_count for cell in code_cells] == list(range(1, len(code_cells) + 1))


@pytest.mark.parametrize("path", NOTEBOOKS, ids=[path.stem for path in NOTEBOOKS])
def test_tutorial_code_is_plain_python(path: Path) -> None:
    notebook = nbformat.read(path, as_version=4)
    code = "\n\n".join(_source(cell) for cell in notebook.cells if cell.cell_type == "code")
    assert not re.search(r"^\s*[%!]", code, flags=re.MULTILINE), (
        "no IPython magics or shell escapes"
    )
    compile(code, str(path), "exec")
    assert "submit=True" not in code or "is_local_backend" in code or "planted" in code, (
        "submit=True only with a local backend check or the planted provider"
    )
