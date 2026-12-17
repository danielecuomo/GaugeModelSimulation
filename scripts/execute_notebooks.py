"""Execute notebooks top to bottom and store their outputs in place.

Every notebook is cleared, run in a fresh kernel from its first cell to its
last (working directory: the notebook's folder), and written back only if no
cell failed. The stored execution counts are then 1, 2, 3, ... in cell order,
so a reader sees exactly one uninterrupted run. Nothing here submits to a
device: the notebooks run offline (Aer, fake backends, the planted model).

Examples::

    python scripts/execute_notebooks.py           # tutorials/basics, tutorials/hardware, paper_2_adisa_2026_quenched
    python scripts/execute_notebooks.py notebooks/tutorials/hardware/03_planted_reference_model.ipynb
    python scripts/execute_notebooks.py --timeout 1800 notebooks/tutorials

Requires ``nbformat``, ``nbclient`` and ``ipykernel`` (``pip install -e ".[notebook]"``).
"""

from __future__ import annotations

import argparse
import sys
import time
from collections.abc import Iterable, Sequence
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_TARGETS = (
    ROOT / "notebooks" / "tutorials" / "basics",
    ROOT / "notebooks" / "tutorials" / "hardware",
    ROOT / "notebooks" / "paper_2_adisa_2026_quenched",
)


def notebook_paths(targets: Iterable[Path]) -> list[Path]:
    """Expand files and folders into a sorted, duplicate-free list of notebooks."""

    paths: list[Path] = []
    for target in targets:
        target = target.resolve()
        if target.is_dir():
            paths.extend(
                sorted(p for p in target.rglob("*.ipynb") if ".ipynb_checkpoints" not in p.parts)
            )
        elif target.suffix == ".ipynb" and target.is_file():
            paths.append(target)
        else:
            raise FileNotFoundError(f"{target} is neither a notebook nor a folder of notebooks.")
    unique = list(dict.fromkeys(paths))
    if not unique:
        raise FileNotFoundError("No notebooks found.")
    return unique


def execute_notebook(path: Path, *, timeout: int, kernel: str) -> float:
    """Run ``path`` in a fresh kernel and overwrite it with the outputs; return seconds."""

    import nbformat
    from nbclient import NotebookClient
    from nbclient.exceptions import CellExecutionError, CellTimeoutError, DeadKernelError

    notebook = nbformat.read(path, as_version=4)
    for cell in notebook.cells:
        if cell.cell_type == "code":
            cell.outputs = []
            cell.execution_count = None
            cell.metadata.pop("execution", None)
    client = NotebookClient(
        notebook,
        timeout=timeout,
        kernel_name=kernel,
        resources={"metadata": {"path": str(path.parent)}},
        record_timing=False,
    )
    started = time.perf_counter()
    try:
        client.execute()
    except (CellExecutionError, CellTimeoutError, DeadKernelError) as exc:
        raise RuntimeError(
            f"{path.name}: execution failed ({type(exc).__name__}); the file was not changed.\n{exc}"
        ) from exc
    elapsed = time.perf_counter() - started
    notebook.metadata.pop("widgets", None)
    nbformat.validate(notebook)
    nbformat.write(notebook, path)
    return elapsed


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "targets",
        nargs="*",
        type=Path,
        default=list(DEFAULT_TARGETS),
        help="Notebooks or folders (default: tutorials/basics, tutorials/hardware, paper_2_adisa_2026_quenched).",
    )
    parser.add_argument("--timeout", type=int, default=1200, help="Seconds per cell (1200).")
    parser.add_argument("--kernel", default="python3", help="Jupyter kernel name (python3).")
    args = parser.parse_args(argv)
    if args.timeout <= 0:
        parser.error("--timeout must be positive.")
    try:
        paths = notebook_paths(args.targets)
    except FileNotFoundError as exc:
        parser.error(str(exc))
    failures = 0
    for path in paths:
        try:
            seconds = execute_notebook(path, timeout=args.timeout, kernel=args.kernel)
        except RuntimeError as exc:
            failures += 1
            print(f"FAILED {path.relative_to(ROOT) if path.is_relative_to(ROOT) else path}")
            print(exc, file=sys.stderr)
            continue
        shown = path.relative_to(ROOT) if path.is_relative_to(ROOT) else path
        print(f"ok     {shown}  ({seconds:.0f} s)", flush=True)
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
