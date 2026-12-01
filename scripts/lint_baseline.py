"""Legacy lint baseline for ruff and mypy (WP-1 / WP-22).

``ruff check .``, ``ruff format --check .`` and ``mypy`` are blocking CI gates. Legacy code that
has not been modernised yet is listed in ``pyproject.toml`` between ``BEGIN/END legacy-baseline``
markers:

* ``lint``   -- ruff per-file-ignores (only the rule codes the file still violates; F821 and
                syntax errors are never baselined),
* ``format`` -- files excluded from ``ruff format --check``,
* ``mypy``   -- modules with ``ignore_errors``.

New and refactored modules are not listed, so they are checked strictly. The lists may only
shrink: ``tests/architecture/test_lint_baseline.py`` fails when a module outside the list
has errors and when a listed module/rule is already clean (trim it).

Usage::

    python scripts/lint_baseline.py            # report drift (exit 1 on drift)
    python scripts/lint_baseline.py --write    # rewrite the blocks (shrink only)
    python scripts/lint_baseline.py --write --allow-growth   # deliberate, reviewed growth
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import tempfile
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PYPROJECT = ROOT / "pyproject.toml"
NEVER_BASELINED = ("F821", "E9")  # prefix match: undefined names, syntax errors

BLOCK = re.compile(
    r"(?P<begin>^# BEGIN legacy-baseline: (?P<name>\w+)\n)(?P<body>.*?)(?P<end>^# END legacy-baseline: (?P=name)\n)",
    re.S | re.M,
)


def _run(cmd: list[str]) -> subprocess.CompletedProcess[str]:
    return subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, check=False)


def _rel(filename: str) -> str:
    return os.path.relpath(filename, ROOT).replace("\\", "/")


def _text() -> str:
    return PYPROJECT.read_text(encoding="utf-8")


def _permanent_ignores() -> dict[str, list[str]]:
    ignores = tomllib.loads(_text())["tool"]["ruff"]["lint"]["per-file-ignores"]
    return {k: v for k, v in ignores.items() if "*" in k}


def _toml_inline(d: dict[str, list[str]]) -> str:
    items = ", ".join(f"{json.dumps(k)} = {json.dumps(v)}" for k, v in d.items())
    return "{" + items + "}"


def ruff_lint_actual() -> dict[str, list[str]]:
    """Baselinable rule codes violated per file with the baseline switched off."""
    cmd = [
        sys.executable, "-m", "ruff", "check", ".", "--no-cache", "--output-format", "json",
        "--config", f"lint.per-file-ignores = {_toml_inline(_permanent_ignores())}",
    ]  # fmt: skip
    found: dict[str, set[str]] = {}
    for e in json.loads(_run(cmd).stdout or "[]"):
        if not e["code"].startswith(NEVER_BASELINED):
            found.setdefault(_rel(e["filename"]), set()).add(e["code"])
    return {f: sorted(c) for f, c in sorted(found.items())}


def ruff_format_actual() -> list[str]:
    cmd = [
        sys.executable, "-m", "ruff", "format", "--check", ".", "--no-cache", "--output-format", "json",
        "--config", "format.exclude = []",
    ]  # fmt: skip
    return sorted({_rel(e["filename"]) for e in json.loads(_run(cmd).stdout or "[]")})


def mypy_actual() -> list[str]:
    """Modules with mypy errors with the baseline switched off."""
    text = BLOCK.sub(lambda m: "" if m["name"] == "mypy" else m.group(0), _text())
    with tempfile.TemporaryDirectory() as tmp:
        cfg = Path(tmp) / "pyproject.toml"
        cfg.write_text(text, encoding="utf-8")
        res = _run(
            [
                sys.executable,
                "-m",
                "mypy",
                "--config-file",
                str(cfg),
                "--no-incremental",
                "--no-error-summary",
            ]
        )
    mods: set[str] = set()
    for m in re.finditer(r"^(?P<path>[^:\n]+\.pyi?):\d+(?::\d+)?: error:", res.stdout, re.M):
        p = m["path"].replace("\\", "/").removesuffix(".py").removesuffix(".pyi")
        mods.add(p.removesuffix("/__init__").replace("/", "."))
    return sorted(mods)


def baseline_from_pyproject() -> tuple[dict[str, list[str]], list[str], list[str]]:
    cfg = tomllib.loads(_text())["tool"]
    ignores = cfg["ruff"]["lint"]["per-file-ignores"]
    lint = {k: sorted(v) for k, v in ignores.items() if "*" not in k}
    fmt = sorted(cfg["ruff"]["format"].get("exclude", []))
    mypy: list[str] = []
    for ov in cfg["mypy"].get("overrides", []):
        if ov.get("ignore_errors"):
            mods = ov["module"]
            mypy += [mods] if isinstance(mods, str) else mods
    return lint, fmt, sorted(mypy)


def drift() -> list[str]:
    """Human-readable differences between baseline and reality (empty = in sync)."""
    lint_base, fmt_base, mypy_base = baseline_from_pyproject()
    problems: list[str] = []

    lint_actual = ruff_lint_actual()
    for f in sorted(set(lint_actual) | set(lint_base)):
        have, want = set(lint_actual.get(f, [])), set(lint_base.get(f, []))
        if have - want:
            problems.append(f"ruff: {f} violates {sorted(have - want)} outside the legacy baseline")
        if want - have:
            problems.append(
                f"ruff: {f} is already clean for {sorted(want - have)}; trim the baseline"
            )

    fmt_actual = set(ruff_format_actual())
    for f in sorted(fmt_actual - set(fmt_base)):
        problems.append(f"ruff format: {f} is not formatted and not in the legacy baseline")
    for f in sorted(set(fmt_base) - fmt_actual):
        problems.append(f"ruff format: {f} is already formatted; trim the baseline")

    mypy_set = set(mypy_actual())
    for m in sorted(mypy_set - set(mypy_base)):
        problems.append(f"mypy: {m} has errors and is not in the legacy baseline")
    for m in sorted(set(mypy_base) - mypy_set):
        problems.append(f"mypy: {m} is already clean; trim the baseline")
    return problems


def _render_lint(d: dict[str, list[str]]) -> str:
    return "".join(f"{json.dumps(f)} = {json.dumps(c)}\n" for f, c in sorted(d.items()))


def _render_format(files: list[str]) -> str:
    return "exclude = [\n" + "".join(f"    {json.dumps(f)},\n" for f in sorted(files)) + "]\n"


def _render_mypy(mods: list[str]) -> str:
    body = "".join(f"    {json.dumps(m)},\n" for m in sorted(mods))
    return f"[[tool.mypy.overrides]]\nmodule = [\n{body}]\nignore_errors = true\n"


def write(allow_growth: bool) -> None:
    old_lint, old_fmt, old_mypy = baseline_from_pyproject()
    lint, fmt, mypy = ruff_lint_actual(), ruff_format_actual(), mypy_actual()
    if not allow_growth:
        lint = {f: [c for c in codes if c in old_lint.get(f, [])] for f, codes in lint.items()}
        lint = {f: c for f, c in lint.items() if c}
        fmt = [f for f in fmt if f in old_fmt]
        mypy = [m for m in mypy if m in old_mypy]
    rendered = {
        "lint": _render_lint(lint),
        "format": _render_format(fmt),
        "mypy": _render_mypy(mypy),
    }
    raw = PYPROJECT.read_bytes()
    eol = "\r\n" if b"\r\n" in raw else "\n"
    text = BLOCK.sub(lambda m: m["begin"] + rendered[m["name"]] + m["end"], _text())
    PYPROJECT.write_bytes(text.replace("\n", eol).encode("utf-8"))


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument(
        "--write", action="store_true", help="rewrite the baseline blocks (shrink only)"
    )
    ap.add_argument(
        "--allow-growth", action="store_true", help="with --write: also add new entries"
    )
    args = ap.parse_args()
    if args.write:
        write(args.allow_growth)
        return 0
    problems = drift()
    for p in problems:
        print(p)
    return 1 if problems else 0


if __name__ == "__main__":
    raise SystemExit(main())
