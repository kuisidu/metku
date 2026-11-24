"""EN 1993-1-1 (Steel structures, general rules), second generation - SKELETON.

Must satisfy :class:`metku.eurocodes.common.protocols.EN1993Part1_1`. All
functions raise ``NotImplementedError``; no formulas are implemented yet.
Gen1 counterpart: ``metku.eurocodes.gen1.en1993.en1993_1_1``.
"""

from metku.eurocodes.common.edition import EurocodeGen

EDITION = EurocodeGen.GEN2
IMPLEMENTED = False


def _todo(name: str) -> NotImplementedError:
    return NotImplementedError(f"EN 1993-1-1 (gen2): {name} is not implemented yet.")


def epsilon(fy: float) -> float:
    """Material factor epsilon (gen2 EN 1993-1-1)."""
    raise _todo("epsilon")


def tension_resistance(A: float, fy: float) -> float:
    """Cross-section tension resistance (gen2 EN 1993-1-1)."""
    raise _todo("tension_resistance")


def compression_resistance(A: float, fy: float) -> float:
    """Cross-section compression resistance (gen2 EN 1993-1-1)."""
    raise _todo("compression_resistance")


def bending_resistance(WRd: float, fy: float) -> float:
    """Cross-section bending resistance (gen2 EN 1993-1-1)."""
    raise _todo("bending_resistance")


def shear_resistance(Ashear: float, fy: float) -> float:
    """Cross-section shear resistance (gen2 EN 1993-1-1)."""
    raise _todo("shear_resistance")


def slenderness(A: float, fy: float, Ncr: float) -> float:
    """Non-dimensional slenderness (gen2 EN 1993-1-1)."""
    raise _todo("slenderness")


def buckling_reduction_factor(slend: float, imp_factor: float) -> float:
    """Buckling reduction factor (gen2 EN 1993-1-1)."""
    raise _todo("buckling_reduction_factor")


def buckling_strength(A: float, fy: float, chi: float) -> float:
    """Member buckling resistance (gen2 EN 1993-1-1)."""
    raise _todo("buckling_strength")


def equivalent_moment_factor(Mend: object, Mspan: object = None, load: str = "uniform") -> float:
    """Equivalent uniform moment factor (gen2 EN 1993-1-1)."""
    raise _todo("equivalent_moment_factor")


def kyy(UN: float, slend: float, Cmy: float = 1.0, section_class: int = 2) -> float:
    """Interaction factor k_yy (gen2 EN 1993-1-1)."""
    raise _todo("kyy")


def kzy(
    ky: float = 0.0,
    UN: float = 0.0,
    slend: float = 1.0,
    CmLT: float = 1.0,
    section_class: int = 2,
    susceptible_to_torsion: bool = False,
) -> float:
    """Interaction factor k_zy (gen2 EN 1993-1-1)."""
    raise _todo("kzy")
