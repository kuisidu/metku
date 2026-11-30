"""WP-9: sections are independent of eurocodes; design-code providers are injected.

Numeric pins were taken before the decoupling and must not change.
"""

import subprocess
import sys

import pytest
from pytest import approx

from metku.materials.timber_data import T
from metku.sections import design_codes
from metku.sections.steel.CHS import CHS
from metku.sections.steel.ISection import IPE
from metku.sections.steel.RHS import RHS
from metku.sections.steel.wi import WISection
from metku.sections.timber.timber_section import TimberSection


class TestNumericsUnchanged:
    def test_ipe(self):
        s = IPE(300)
        assert s.imp_factor == [0.21, 0.34]
        assert s.imp_factor_LT == 0.34
        assert s.section_class() == 1
        assert s.NRd == approx(1910326.5867945156)
        assert s.MRd == approx(223066339.69355825)

    def test_rhs_and_chs(self):
        r, c = RHS(200, 100, 8), CHS(168.3, 6.3)
        assert r.imp_factor == [0.49, 0.49]
        assert r.NRd == approx(1535107.9403582404)
        assert c.NRd == approx(1138239.8591000773)

    def test_welded_i(self):
        w = WISection(500, 8, 200, 12)
        assert w.imp_factor == [0.34, 0.49]
        assert w.NRd == approx(3055840.0)
        assert w.VRd == approx(936582.2254815643)

    def test_steel_constants(self):
        s = IPE(300)
        assert s.E == 210.0e3
        assert s.density == 7850.0e-9

    def test_timber_charring(self):
        t = TimberSection(100, 200, T.C24)
        assert (t.beta_0, t.beta_n) == (0.65, 0.8)
        t.R = 30
        assert t.H == approx(169.0)
        assert t.B == approx(38.0)


class TestProviderIsInjected:
    def test_steel_provider_can_be_swapped(self):
        real = design_codes.get_design_code("steel")

        class FakeCode:
            def __getattr__(self, name):
                return getattr(real, name)

            buckling_curve = {"a": 0.5, "b": 0.5, "c": 0.5, "d": 0.5}

        design_codes.set_design_code("steel", FakeCode())
        try:
            assert IPE(300).imp_factor == [0.5, 0.5]
        finally:
            design_codes.set_design_code("steel", real)
        assert IPE(300).imp_factor == [0.21, 0.34]

    def test_sections_use_registered_provider(self):
        s = IPE(300)
        assert s.code is design_codes.get_design_code("steel")


def test_importing_sections_does_not_load_eurocodes():
    code = (
        "import sys\n"
        "import metku.sections.steel.ISection, metku.sections.steel.RHS, "
        "metku.sections.steel.CHS, metku.sections.steel.wi, metku.sections.steel.wbox, "
        "metku.sections.steel.wq, metku.sections.composite.composite_beam, "
        "metku.sections.composite.composite_column, metku.sections.timber.timber_section\n"
        "bad = [m for m in sys.modules if m.startswith('metku.eurocodes')]\n"
        "assert not bad, bad\n"
    )
    proc = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
