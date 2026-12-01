"""The repository is public: tracked source and docs must not contain absolute
or personal paths (home directories, cloud-drive folders, tool state folders)."""

import re
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
TEXT_SUFFIXES = {".py", ".md", ".toml", ".txt", ".cfg", ".yml", ".yaml", ".rst", ".json"}
FORBIDDEN = re.compile(
    r"[A-Za-z]:[\\/]+Users[\\/]"
    r"|/home/[A-Za-z0-9_.-]+/"
    r"|/Users/[A-Za-z0-9_.-]+/"
    r"|OneDrive"
    r"|session-state"
    r"|\.copilot",
    re.IGNORECASE,
)
THIS_FILE = Path(__file__).resolve()


def _tracked_files():
    try:
        out = subprocess.run(
            ["git", "ls-files", "-z"], cwd=ROOT, capture_output=True, check=True
        ).stdout.decode()
    except (OSError, subprocess.CalledProcessError):
        pytest.skip("not a git checkout")
    return [ROOT / p for p in out.split("\0") if p]


def test_no_personal_or_absolute_paths_in_tracked_text_files():
    offenders = []
    for path in _tracked_files():
        if (
            path.suffix.lower() not in TEXT_SUFFIXES
            or path.resolve() == THIS_FILE
            or not path.is_file()
        ):
            continue
        text = path.read_text(encoding="utf-8", errors="ignore")
        for no, line in enumerate(text.splitlines(), 1):
            if FORBIDDEN.search(line):
                offenders.append(f"{path.relative_to(ROOT)}:{no}: {line.strip()[:100]}")
    assert not offenders, "personal/absolute paths found:\n" + "\n".join(offenders)
