"""Edition handling: explicit code_edition, mismatch errors, gen2 skeleton."""

import pytest

from metku.eurocodes.common import EditionMismatchError, EurocodeGen, NationalAnnex, get_code
from metku.eurocodes.gen1.national_annex import FI
from metku.sections.steel.ISection import IPE
from metku.structures.steel.fin_plate_joint import FinPlateJoint
from metku.structures.steel.steel_member import SteelMember


def test_no_default_edition_module():
    with pytest.raises(ModuleNotFoundError):
        __import__("metku.eurocodes.en1993")


def test_gen2_part_not_implemented():
    with pytest.raises(NotImplementedError):
        get_code(EurocodeGen.GEN2, "en1993-1-1")


def test_member_requires_edition_and_rejects_mix():
    with pytest.raises(TypeError):
        SteelMember(IPE(300), 3000)
    with pytest.raises(EditionMismatchError):
        SteelMember(IPE(300), 3000, code_edition=EurocodeGen.GEN2)


def test_joint_requires_edition():
    with pytest.raises(TypeError):
        FinPlateJoint(IPE(300), None)
    with pytest.raises(EditionMismatchError):
        FinPlateJoint(IPE(300), None, code_edition=EurocodeGen.GEN2)


def test_fi_annex_values():
    assert isinstance(FI, NationalAnnex) and FI.edition is EurocodeGen.GEN1
    assert (FI.gammaM0, FI.gammaM2, FI.alpha_cc) == (1.0, 1.25, 0.85)
    assert (FI.lambda_LT0_rolled, FI.beta_LT_rolled) == (0.4, 0.75)
    assert (FI.lambda_LT0_welded, FI.beta_LT_welded, FI.f_kc) == (0.2, 1.0, 1.0)
    assert (FI.gammaM_st, FI.gammaM_glt, FI.gammaM_lvl, FI.gammaM_other) == (1.3, 1.25, 1.2, 1.3)
    assert (
        FI.gammaM_connections,
        FI.gammaM_accidental_timber,
        FI.gammaM_fi_timber,
        FI.k_m_other,
    ) == (1.3, 1.0, 1.0, 1.0)
    assert (FI.preload_factor, FI.gammaM2_accidental, FI.weld_quality_class_min) == (0.7, 1.1, "C")
