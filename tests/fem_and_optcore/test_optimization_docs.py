"""The usage example of docs/optimization-architecture.md runs and gives the stated optimum."""

import contextlib
import io
import re
import warnings
from pathlib import Path

DOC = Path(__file__).resolve().parents[2] / "docs" / "optimization-architecture.md"


def _blocks():
    return re.findall(r"```python\n(.*?)```", DOC.read_text(encoding="utf-8"), re.S)


def test_architecture_page_example_runs():
    code = _blocks()[-1]
    out = io.StringIO()
    with warnings.catch_warnings(), contextlib.redirect_stdout(out):
        warnings.simplefilter("ignore")
        exec(compile(code, "optimization-architecture.md", "exec"), {})
    lines = out.getvalue().strip().splitlines()
    assert [ln.split()[0] for ln in lines] == ["slp", "slsqp", "ga"]
    assert all("feasible = True" in ln for ln in lines)
    assert all("W = 12.0" in ln for ln in lines[:2])


def test_ga_operator_example_runs_and_gives_the_stated_optimum():
    code = next(b for b in _blocks() if b.startswith("# ga-operators-example"))
    out = io.StringIO()
    with warnings.catch_warnings(), contextlib.redirect_stdout(out):
        warnings.simplefilter("ignore")
        exec(compile(code, "optimization-architecture.md", "exec"), {})
    lines = out.getvalue().strip().splitlines()
    assert [" ".join(ln.split()[:2]) for ln in lines] == ["by name", "own callables"]
    assert all("f = 8.0" in ln and "feasible = True" in ln for ln in lines)
    from metku.optimization.solvers.ga_operators import MUTATIONS

    MUTATIONS._ops.pop("one_step", None)  # the example registers it at import level
