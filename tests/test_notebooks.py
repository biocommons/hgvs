"""Validate example notebooks and execute their Python cells in IPython."""

from ast import literal_eval
from pathlib import Path

import nbformat
import pytest
from IPython.core.inputtransformer2 import TransformerManager
from IPython.core.interactiveshell import InteractiveShell
from traitlets.config import Config

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"
NOTEBOOKS = sorted(EXAMPLES.rglob("*.ipynb"))
OFFLINE = {"creating-a-variant.ipynb"}
EXECUTION_CASES = [
    pytest.param(path, id=path.relative_to(EXAMPLES).as_posix())
    if path.relative_to(EXAMPLES).as_posix() in OFFLINE
    else pytest.param(path, id=path.relative_to(EXAMPLES).as_posix(), marks=pytest.mark.network)
    for path in NOTEBOOKS
]


@pytest.mark.parametrize("path", NOTEBOOKS, ids=lambda path: path.relative_to(EXAMPLES).as_posix())
def test_notebook_format(path):
    """Validate the schema and code syntax, including the legacy v3 example."""
    notebook = nbformat.read(path, as_version=4)
    nbformat.validate(notebook)
    transformer = TransformerManager()
    for index, cell in enumerate(notebook.cells, 1):
        if cell.cell_type == "code":
            compile(transformer.transform_cell(cell.source), f"{path.name}, cell {index}", "exec")


@pytest.mark.parametrize("path", EXECUTION_CASES)
def test_example_notebook(path, tmp_path, monkeypatch):
    """Run the code cells, using the notebook's recorded scalar results offline."""
    notebook = nbformat.read(path, as_version=4)
    check_outputs = path.relative_to(EXAMPLES).as_posix() in OFFLINE
    monkeypatch.chdir(tmp_path)
    shell = InteractiveShell(
        ipython_dir=str(tmp_path / ".ipython"),
        user_ns={},
        config=Config({"HistoryManager": {"enabled": False}}),
    )
    try:
        for index, cell in enumerate(notebook.cells, 1):
            if cell.cell_type != "code":
                continue
            execution = shell.run_cell(cell.source)
            if not execution.success:
                execution.raise_error()
            if check_outputs:
                for output in cell.outputs:
                    if output.output_type == "execute_result":
                        text = output.data.get("text/plain", "")
                        if text.startswith(('"', "'")):
                            assert execution.result == literal_eval(text), (
                                f"{path.name}, cell {index}"
                            )
    finally:
        shell.cleanup()
