"""Interfaces that every Eurocode generation must provide.

Design objects talk to a generation only through these Protocols, so that
generation modules can be swapped without touching the design code.
"""

from __future__ import annotations

from typing import ClassVar, Protocol, runtime_checkable

from metku.eurocodes.common.edition import EurocodeGen


@runtime_checkable
class EN1993Part1_1(Protocol):
    """Cross-section and member resistance checks of EN 1993-1-1.

    Units: N, mm, MPa. The clause numbers belong to each generation's
    implementation; the interface only fixes names and signatures.
    ``gen1`` implements these as module-level functions in
    ``metku.eurocodes.gen1.en1993.en1993_1_1`` (EN 1993-1-1:2005+AC:2006
    family); ``gen2`` must provide the same names.
    """

    EDITION: ClassVar[EurocodeGen]

    def epsilon(self, fy: float) -> float:
        """Material factor epsilon = sqrt(235/fy)."""
        ...

    def tension_resistance(self, A: float, fy: float) -> float:
        """Design plastic resistance of a cross-section in tension."""
        ...

    def compression_resistance(self, A: float, fy: float) -> float:
        """Design resistance of a cross-section in compression."""
        ...

    def bending_resistance(self, WRd: float, fy: float) -> float:
        """Design bending moment resistance of a cross-section."""
        ...

    def shear_resistance(self, Ashear: float, fy: float) -> float:
        """Design shear resistance of a cross-section."""
        ...

    def slenderness(self, A: float, fy: float, Ncr: float) -> float:
        """Non-dimensional slenderness for flexural buckling."""
        ...

    def buckling_reduction_factor(self, slend: float, imp_factor: float) -> float:
        """Buckling reduction factor chi."""
        ...

    def buckling_strength(self, A: float, fy: float, chi: float) -> float:
        """Design buckling resistance of a compression member."""
        ...

    def equivalent_moment_factor(
        self, Mend: object, Mspan: object = None, load: str = "uniform"
    ) -> float:
        """Equivalent uniform moment factor C_m."""
        ...

    def kyy(self, UN: float, slend: float, Cmy: float = 1.0, section_class: int = 2) -> float:
        """Interaction factor k_yy."""
        ...

    def kzy(
        self,
        ky: float = 0.0,
        UN: float = 0.0,
        slend: float = 1.0,
        CmLT: float = 1.0,
        section_class: int = 2,
        susceptible_to_torsion: bool = False,
    ) -> float:
        """Interaction factor k_zy."""
        ...
