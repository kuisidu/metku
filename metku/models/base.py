"""``MetkuModel``: strict, frozen, JSON-serializable base for all metku models."""

from __future__ import annotations

import json
from contextvars import ContextVar
from enum import StrEnum
from pathlib import Path
from typing import Annotated, Any, Self

from pydantic import BaseModel, ConfigDict, Field, StringConstraints, ValidationError

from metku._version import __version__
from metku.log import get_logger
from metku.models.issues import (
    MetkuValidationError,
    ValidationIssue,
    issues_from_pydantic,
)
from metku.units.system import UnitSystem

logger = get_logger(__name__)

# Pydantic drops the validation context when a model defines a custom __init__,
# so from_dict passes it through this variable instead.
_validation_context: ContextVar[dict[str, Any] | None] = ContextVar(
    "metku_validation_context", default=None
)


class EurocodeEdition(StrEnum):
    GEN1 = "gen1"
    GEN2 = "gen2"


NationalAnnexId = Annotated[str, StringConstraints(pattern=r"^([A-Z]{2}|EN)$")]


class Metadata(BaseModel):
    """Provenance embedded in every model and result."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    metku_version: str = __version__
    eurocode_edition: EurocodeEdition = EurocodeEdition.GEN1
    national_annex: NationalAnnexId = "FI"


class MetkuModel(BaseModel):
    """Base model: frozen, ``extra='forbid'``, with metadata and round-trip helpers."""

    model_config = ConfigDict(
        frozen=True,
        extra="forbid",
        str_strip_whitespace=True,
        use_enum_values=False,
    )

    metadata: Metadata = Field(default_factory=Metadata)

    def __init__(self, /, **data: Any) -> None:
        try:
            self.__pydantic_validator__.validate_python(
                data, self_instance=self, context=_validation_context.get()
            )
        except ValidationError as exc:
            raise self._wrap(exc) from None

    @classmethod
    def _wrap(cls, exc: ValidationError) -> MetkuValidationError:
        return MetkuValidationError(
            cls.__name__, issues_from_pydantic(exc, tuple(cls.model_fields))
        )

    @classmethod
    def from_dict(cls, data: dict[str, Any], *, unit_system: UnitSystem | None = None) -> Self:
        """Validate ``data``; bare numbers use ``unit_system`` input units if given."""
        ctx = {"unit_system": unit_system} if unit_system else None
        token = _validation_context.set(ctx)
        try:
            obj = cls(**data)
        finally:
            _validation_context.reset(token)
        if obj.metadata.metku_version != __version__:
            logger.warning(
                "%s was written by metku %s, running %s",
                cls.__name__,
                obj.metadata.metku_version,
                __version__,
            )
        return obj

    @classmethod
    def from_json(cls, text: str, *, unit_system: UnitSystem | None = None) -> Self:
        try:
            data = json.loads(text)
        except json.JSONDecodeError as exc:
            raise MetkuValidationError(cls.__name__, [_json_issue(exc)]) from None
        if not isinstance(data, dict):
            raise MetkuValidationError(
                cls.__name__,
                [_issue("<root>", "JSON document must be an object.", "Wrap the data in {...}.")],
            )
        return cls.from_dict(data, unit_system=unit_system)

    def to_dict(self, *, unit_system: UnitSystem | None = None) -> dict[str, Any]:
        """JSON-compatible dict; quantities become unit strings."""
        ctx = {"unit_system": unit_system} if unit_system else None
        return self.model_dump(mode="json", context=ctx)

    def to_json(self, *, indent: int | None = 2, unit_system: UnitSystem | None = None) -> str:
        ctx = {"unit_system": unit_system} if unit_system else None
        return self.model_dump_json(indent=indent, context=ctx)

    def with_changes(self, **changes: Any) -> Self:
        """Return a validated copy with fields replaced (models are frozen)."""
        data = {name: getattr(self, name) for name in type(self).model_fields}
        data.update(changes)
        return type(self)(**data)

    @classmethod
    def json_schema(cls) -> dict[str, Any]:
        return cls.model_json_schema()

    @classmethod
    def write_schema(cls, path: str | Path) -> Path:
        p = Path(path)
        p.write_text(json.dumps(cls.json_schema(), indent=2), encoding="utf-8")
        return p


def _issue(location: str, message: str, suggestion: str) -> ValidationIssue:
    return ValidationIssue(location, message, suggestion)


def _json_issue(exc: json.JSONDecodeError) -> ValidationIssue:
    return _issue(
        f"line {exc.lineno}, column {exc.colno}",
        f"Invalid JSON: {exc.msg}.",
        "Check for missing commas, quotes or brackets.",
    )
