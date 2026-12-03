"""Execute examples that do not require external data in a fresh namespace."""

import json
from pathlib import Path

import pytest


EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


@pytest.mark.parametrize("filename", ["creating-a-variant.ipynb"])
def test_offline_notebook(filename):
    path = EXAMPLES / filename
    notebook = json.loads(path.read_text(encoding="utf-8"))
    namespace = {"__name__": "__notebook__"}
    for cell_number, cell in enumerate(notebook["cells"], 1):
        if cell["cell_type"] == "code":
            source = "".join(cell["source"])
            exec(compile(source, f"{path.name} cell {cell_number}", "exec"), namespace)
