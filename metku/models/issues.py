"""Validation issue / error style: field, message and an actionable suggestion."""

from __future__ import annotations

import difflib
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from typing import Any

from pydantic import ValidationError


@dataclass(frozen=True, slots=True)
class ValidationIssue:
    location: str
    message: str
    suggestion: str = ""
    input_value: Any = None

    def __str__(self) -> str:
        text = f"{self.location}: {self.message}"
        return f"{text} Suggestion: {self.suggestion}" if self.suggestion else text


class MetkuValidationError(ValueError):
    """Construction-time validation failure with one issue per problem."""

    def __init__(self, model: str, issues: Sequence[ValidationIssue]) -> None:
        self.model = model
        self.issues = tuple(issues)
        lines = "\n".join(f"  - {i}" for i in self.issues)
        super().__init__(f"Invalid {model} ({len(self.issues)} problem(s)):\n{lines}")


def _location(loc: Iterable[Any]) -> str:
    parts = [str(p) for p in loc]
    return ".".join(parts) if parts else "<root>"


def _issue_from_error(err: Any, known_fields: Sequence[str]) -> ValidationIssue:
    loc = tuple(err["loc"])
    msg = str(err["msg"])
    etype = err["type"]
    suggestion = ""
    if etype == "extra_forbidden":
        name = str(loc[-1])
        msg = f"Unknown field {name!r}."
        close = difflib.get_close_matches(name, known_fields, n=1)
        if close:
            suggestion = f"Did you mean {close[0]!r}?"
        elif known_fields:
            suggestion = f"Allowed fields: {', '.join(known_fields)}."
    elif etype == "missing":
        msg = "Field is required."
        suggestion = f"Provide a value for {str(loc[-1])!r}."
    elif etype in ("literal_error", "enum"):
        suggestion = "Use one of: " + msg.removeprefix("Input should be ") + "."
        msg = "Value is not allowed."
    elif etype == "value_error":
        msg = msg.removeprefix("Value error, ")
        head, sep, tail = msg.partition(" Expected ")
        if sep:
            msg, suggestion = head, "Use " + tail[0].lower() + tail[1:]
    return ValidationIssue(_location(loc), msg, suggestion, err.get("input"))


def issues_from_pydantic(
    exc: ValidationError, known_fields: Sequence[str] = ()
) -> list[ValidationIssue]:
    return [_issue_from_error(e, known_fields) for e in exc.errors()]
