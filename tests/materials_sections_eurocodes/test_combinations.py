"""Combination tests: materials -> sections -> Eurocode design through the injection seam.

Covers provider swap (steel and timber), explicit design_code, edition selection,
protocol conformance of both generations and layer/cross-import rules.
"""

import math
import subprocess
import sys

import pytest
from pytest import approx

import metku.eurocodes.gen1.en1993.en1993_1_1 as ec3
from metku.common.edition import EurocodeGen as NeutralGen
from metku.eurocodes.common import (
    EditionMismatchError,
    EN1993Part1_1,
    EurocodeGen,
    available_parts,
    get_code,
)
from metku.eurocodes.gen1.national_annex import FI, get_national_annex
from metku.eurocodes.gen2.national_annex import get_national_annex as get_gen2_annex
from metku.materials.steel import Steel
from metku.materials.timber_data import T
from metku.sections import design_codes
from metku.sections.steel.CHS import CHS
from metku.sections.steel.ISection import IPE
from metku.sections.steel.RHS import RHS
from metku.sections.steel.wi import WISection
from metku.sections.timber.timber_section import TimberSection
from metku.structures.steel.steel_member import SteelMember


def _fresh_python(code: str) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)


class SteelProvider:
    """Minimal alternative steel provider: delegates to gen1 but with its own gammaM0 and E."""

    def __init__(self, gammaM0=1.0, E=210e3):
        self._real = design_codes.get_design_code("steel")
        self.gammaM0 = gammaM0
        self.E = E
        self.density = self._real.density
        self.buckling_curve = self._real.buckling_curve
        self.calls = []

    def compression_resistance(self, A, fy):
        self.calls.append("compression_resistance")
        return A * fy / self.gammaM0

    def bending_resistance(self, W, fy):
        self.calls.append("bending_resistance")
        return W * fy / self.gammaM0

    def shear_resistance(self, Av, fy):
        return Av * fy / math.sqrt(3) / self.gammaM0

    def __getattr__(self, name):
        return getattr(self._real, name)


class TestMaterialToSectionToDesign:
    @pytest.mark.parametrize("grade", ["S235", "S275", "S355"])
    def test_catalogue_strength_flows_into_resistances(self, grade):
        mat = getattr(Steel, grade)
        s = IPE(300, fy=mat.fy)
        assert s.fy == mat.fy and s.fu == mat.fu
        assert s.NRd == approx(ec3.compression_resistance(s.A, mat.fy))
        assert s.MRd == approx(ec3.bending_resistance(s.Wply, mat.fy))
        assert s.VRd == approx(ec3.shear_resistance(s.Ashear[1], mat.fy))

    @pytest.mark.parametrize(
        "maker",
        [
            lambda fy: IPE(300, fy=fy),
            lambda fy: RHS(200, 100, 8, fy=fy),
            lambda fy: CHS(168.3, 6.3, fy=fy),
            lambda fy: WISection(500, 8, 200, 12, fy=fy),
        ],
        ids=["IPE", "RHS", "CHS", "WI"],
    )
    def test_resistance_scales_linearly_with_fy(self, maker):
        a, b = maker(235), maker(355)
        assert b.NRd / a.NRd == approx(355 / 235)
        assert b.VRd / a.VRd == approx(355 / 235)

    def test_epsilon_follows_material(self):
        for grade in ("S235", "S275", "S355"):
            fy = getattr(Steel, grade).fy
            assert IPE(300, fy=fy).eps == approx(ec3.epsilon(fy))

    def test_higher_grade_can_worsen_classification(self):
        # same geometry, same compression: class depends on epsilon (eps 1.0 -> 0.81)
        low, high = IPE(300, fy=235), IPE(300, fy=355)
        for s in (low, high):
            s.Ned, s.Med = -50e3, [0.0, 0.0]
        assert low.section_class() < high.section_class()

    def test_member_buckling_chain(self):
        # EN 1993-1-1 6.3.1: chi from epsilon-based slenderness and curve of the section
        s = IPE(300, fy=355)
        m = SteelMember(s, 4000, mtype="column", code_edition=EurocodeGen.GEN1)
        lam = m.slenderness()
        chi = [ec3.buckling_reduction_factor(lam[i], s.imp_factor[i]) for i in (0, 1)]
        assert m.NbRd[0] == approx(chi[0] * s.A * 355, rel=1e-3)
        assert m.NbRd[1] == approx(chi[1] * s.A * 355, rel=1e-3)
        assert m.NbRd[1] < m.NbRd[0] < s.NRd

    def test_member_resistance_decreases_with_length(self):
        s = IPE(300)
        short = SteelMember(s, 3000, mtype="column", code_edition=EurocodeGen.GEN1).NbRd[1]
        long = SteelMember(s, 6000, mtype="column", code_edition=EurocodeGen.GEN1).NbRd[1]
        assert long < short


class TestSteelProviderSwap:
    def test_default_is_gen1_provider(self):
        assert IPE(300).code is design_codes.get_design_code("steel")
        assert design_codes.get_design_code("steel").EDITION is EurocodeGen.GEN1

    def test_registered_provider_is_used_by_new_sections(self):
        fake = SteelProvider(gammaM0=1.1, E=70e3)
        design_codes.set_design_code("steel", fake)
        s = IPE(300)
        assert s.E == 70e3
        assert s.NRd == approx(s.A * s.fy / 1.1)
        assert s.MRd == approx(s.Wply * s.fy / 1.1)
        assert "compression_resistance" in fake.calls and "bending_resistance" in fake.calls

    def test_swap_applies_to_every_section_family(self):
        design_codes.set_design_code("steel", SteelProvider(gammaM0=1.25))
        for s in (IPE(300), RHS(200, 100, 8), CHS(168.3, 6.3), WISection(500, 8, 200, 12)):
            assert s.NRd == approx(s.A * 355 / 1.25), type(s).__name__

    def test_explicit_design_code_overrides_registry(self):
        design_codes.set_design_code("steel", SteelProvider(gammaM0=2.0))
        explicit = SteelProvider(gammaM0=1.0)
        s = IPE(300)
        s.code = explicit
        assert s.NRd == approx(s.A * 355)

    def test_restoring_provider_restores_numbers(self):
        before = IPE(300).NRd
        real = design_codes.get_design_code("steel")
        design_codes.set_design_code("steel", SteelProvider(gammaM0=1.5))
        assert IPE(300).NRd != approx(before)
        design_codes.set_design_code("steel", real)
        assert IPE(300).NRd == approx(before)

    def test_unknown_kind_rejected(self):
        with pytest.raises(ValueError):
            design_codes.set_design_code("concrete", object())


class TestTimberProviderSwap:
    def test_default_provider_charring(self):
        t = TimberSection(100, 200, T.C24)
        assert (t.beta_0, t.beta_n) == (0.65, 0.8)

    def test_swapped_provider_drives_charring_depth(self):
        class Fake:
            @staticmethod
            def charring_speed(*a, **k):
                return [1.0, 1.0]

            @staticmethod
            def d_char_n(fp, t, beta_n):
                return 10.0

        design_codes.set_design_code("timber", Fake())
        t = TimberSection(100, 200, T.C24)
        t.R = 30
        assert (t.beta_0, t.beta_n) == (1.0, 1.0)
        assert t.B == approx(100 - 20)

    def test_hardwood_material_reaches_provider(self):
        # D3 + D12 end-to-end: D30 (hardwood, rho_k 530) uses the 0.5/0.55 row
        assert TimberSection(100, 200, T.D30).beta_n == 0.55


class TestEditions:
    def test_neutral_and_eurocodes_enum_are_the_same(self):
        assert NeutralGen is EurocodeGen
        assert [e.value for e in EurocodeGen] == ["gen1", "gen2"]

    @pytest.mark.parametrize("part", available_parts())
    def test_gen1_resolves_every_part(self, part):
        assert get_code(EurocodeGen.GEN1, part).__name__.startswith("metku.eurocodes.gen1.")

    @pytest.mark.parametrize("part", [p for p in available_parts() if not p.endswith("constants")])
    def test_gen2_parts_are_skeletons(self, part):
        with pytest.raises(NotImplementedError):
            get_code(EurocodeGen.GEN2, part)

    def test_string_edition_and_errors(self):
        assert get_code("gen1", "en1993-1-1") is ec3
        with pytest.raises(ValueError):
            get_code("gen3", "en1993-1-1")
        with pytest.raises(ValueError):
            get_code(EurocodeGen.GEN1, "en9999")
        assert get_code(EurocodeGen.GEN1, "EN1993-1-1") is ec3

    def test_gen1_module_satisfies_protocol(self):
        assert isinstance(ec3, EN1993Part1_1) and ec3.EDITION is EurocodeGen.GEN1

    def test_gen2_skeleton_satisfies_protocol_but_is_unimplemented(self):
        import metku.eurocodes.gen2.en1993.en1993_1_1 as g2

        assert (
            isinstance(g2, EN1993Part1_1)
            and g2.EDITION is EurocodeGen.GEN2
            and g2.IMPLEMENTED is False
        )
        with pytest.raises(NotImplementedError):
            g2.epsilon(355)

    def test_gen2_cannot_be_plugged_into_member_with_gen1_section(self):
        with pytest.raises(EditionMismatchError):
            SteelMember(IPE(300), 3000, code_edition=EurocodeGen.GEN2)

    def test_national_annex_selection(self):
        assert get_national_annex("fi") is FI
        with pytest.raises(ValueError):
            get_national_annex("SE")
        with pytest.raises(NotImplementedError):
            get_gen2_annex("FI")

    def test_constants_come_from_the_annex(self):
        assert (ec3.gammaM0, ec3.gammaM1, ec3.gammaM2) == (FI.gammaM0, FI.gammaM1, FI.gammaM2)


class TestLayering:
    def test_eurocodes_gen1_do_not_import_upper_layers(self):
        proc = _fresh_python(
            "import sys\n"
            "import metku.eurocodes.gen1.en1993.en1993_1_1, metku.eurocodes.gen1.en1993.en1993_1_5, "
            "metku.eurocodes.gen1.en1995.en1995_1_1, metku.eurocodes.gen1.en1995.en1995_1_2\n"
            "bad = [m for m in sys.modules if m.startswith(('metku.sections', 'metku.structures', "
            "'metku.raami', 'metku.optimization'))]\n"
            "assert not bad, bad\n"
        )
        assert proc.returncode == 0, proc.stderr

    def test_materials_do_not_import_sections_or_structures(self):
        proc = _fresh_python(
            "import sys\n"
            "import metku.materials.steel, metku.materials.timber_data, metku.materials.base\n"
            "bad = [m for m in sys.modules if m.startswith(('metku.sections', 'metku.structures', 'metku.raami'))]\n"
            "assert not bad, bad\n"
        )
        assert proc.returncode == 0, proc.stderr

    def test_sections_use_the_seam_only(self):
        proc = _fresh_python(
            "import sys\n"
            "import metku.sections.steel.ISection, metku.sections.steel.CHS, metku.sections.timber.timber_section\n"
            "from metku.sections import design_codes\n"
            "assert not [m for m in sys.modules if m.startswith('metku.eurocodes')]\n"
            "design_codes.get_design_code('steel'); design_codes.get_design_code('timber')\n"
            "assert 'metku.eurocodes.gen1.en1993.section_code' in sys.modules\n"
        )
        assert proc.returncode == 0, proc.stderr

    def test_default_edition_is_never_implicit(self):
        # no module-level default: the registry requires an edition
        with pytest.raises(TypeError):
            get_code(part="en1993-1-1")
