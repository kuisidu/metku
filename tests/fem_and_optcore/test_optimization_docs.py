"""The usage example of docs/optimization-architecture.md runs and gives the stated optimum."""
import contextlib
import io
import re
import warnings
from pathlib import Path

DOC = Path(__file__).resolve().parents[2] / "docs" / "optimization-architecture.md"


def test_architecture_page_example_runs():
    code = re.findall(r"```python\n(.*?)```", DOC.read_text(encoding="utf-8"), re.S)[-1]
    out = io.StringIO()
    with warnings.catch_warnings(), contextlib.redirect_stdout(out):
        warnings.simplefilter("ignore")
        exec(compile(code, "optimization-architecture.md", "exec"), {})
    lines = out.getvalue().strip().splitlines()
    assert [ln.split()[0] for ln in lines] == ["slp", "slsqp", "ga"]
    assert all("feasible = True" in ln for ln in lines)
    assert all("W = 12.0" in ln for ln in lines[:2])
