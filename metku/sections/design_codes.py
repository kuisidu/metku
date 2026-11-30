"""Design-code providers for sections (dependency inversion).

Sections never import a Eurocode implementation. They depend on the small
Protocols below and look the concrete provider up here. The default providers
are the first-generation Eurocode modules, resolved lazily by name on first use;
call :func:`set_design_code` to plug in another implementation.
"""

from __future__ import annotations

import importlib
from collections.abc import Mapping
from typing import Any, Literal, Protocol

CodeKind = Literal["steel", "timber"]


class SteelSectionCode(Protocol):
    """Steel section classification, buckling and plate-buckling rules."""

    E: float
    density: float
    gammaM0: float
    buckling_curve: Mapping[str, float]

    def buckling_reduction_factor(self, *args: Any, **kwargs: Any) -> Any: ...
    def CHS_class(self, *args: Any, **kwargs: Any) -> Any: ...
    def outstand_part_in_compression(self, *args: Any, **kwargs: Any) -> Any: ...
    def internal_part_in_compression(self, *args: Any, **kwargs: Any) -> Any: ...
    def internal_part_in_bending(self, *args: Any, **kwargs: Any) -> Any: ...
    def internal_part_comp_bend(self, *args: Any, **kwargs: Any) -> Any: ...
    def shear_eta(self, *args: Any, **kwargs: Any) -> Any: ...


class TimberFireCode(Protocol):
    """Charring rules for timber sections."""

    def charring_speed(self, *args: Any, **kwargs: Any) -> Any: ...
    def d_char_n(self, *args: Any, **kwargs: Any) -> Any: ...


class FireProtectionLike(Protocol):
    """Fire protection layer attached to a timber section side."""

    tf_from_charring: bool

    def protected_material(self, mat: Any) -> None: ...
    def set_ta(self) -> None: ...
    def set_tf_for_gypsumF(self) -> None: ...


_DEFAULT_PROVIDERS: dict[str, str] = {
    "steel": "metku.eurocodes.gen1.en1993.section_code",
    "timber": "metku.eurocodes.gen1.en1995.en1995_1_2",
}

_providers: dict[str, Any] = {}


def get_design_code(kind: CodeKind) -> Any:
    """Return the provider registered for ``kind`` (default: gen1 Eurocodes)."""
    if kind not in _providers:
        _providers[kind] = importlib.import_module(_DEFAULT_PROVIDERS[kind])
    return _providers[kind]


def set_design_code(kind: CodeKind, provider: Any) -> None:
    """Register ``provider`` as the design code used by new sections of ``kind``."""
    if kind not in _DEFAULT_PROVIDERS:
        raise ValueError(f"Unknown design-code kind: {kind!r}")
    _providers[kind] = provider
