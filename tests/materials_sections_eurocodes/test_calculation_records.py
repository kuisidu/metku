"""Calculation records: schema, serialisation, equality with the plain checks, units, sections."""

import json
import math

import pytest
from pytest import approx

import metku.eurocodes.gen1.en1993.en1993_1_1 as ec3
from metku.common.records import CalcInput, CalculationRecord, UNVERIFIED, utilisation_of
from metku.sections import design_codes
from metku.sections.steel.CHS import CHS
from metku.sections.steel.ISection import IPE
from metku.sections.steel.RHS import RHS
from metku.sections.steel.wbox import WBSection
from metku.sections.steel.wi import WISection
from metku.units import ureg

PLAIN_VS_RECORD = [
    (
        "tension",
        lambda: ec3.tension_resistance(5381, 355),
        lambda: ec3.tension_resistance_record(5381, 355),
    ),
    (
        "compression",
        lambda: ec3.compression_resistance(5381, 355),
        lambda: ec3.compression_resistance_record(5381, 355),
    ),
    (
        "bending",
        lambda: ec3.bending_resistance(628356, 355),
        lambda: ec3.bending_resistance_record(628356, 355),
    ),
    (
        "shear",
        lambda: ec3.shear_resistance(2560, 355),
        lambda: ec3.shear_resistance_record(2560, 355),
    ),
    (
        "slenderness",
        lambda: ec3.slenderness(5381, 355, 3.2e6),
        lambda: ec3.slenderness_record(5381, 355, 3.2e6),
    ),
    (
        "chi",
        lambda: ec3.buckling_reduction_factor(1.1, 0.34),
        lambda: ec3.buckling_reduction_factor_record(1.1, 0.34),
    ),
    (
        "buckling",
        lambda: ec3.buckling_strength(5381, 355, 0.6),
        lambda: ec3.buckling_strength_record(5381, 355, 0.6),
    ),
]


@pytest.mark.parametrize("name,plain,record", PLAIN_VS_RECORD, ids=[p[0] for p in PLAIN_VS_RECORD])
class TestEveryRecord:
    def test_result_equals_the_plain_function(self, name, plain, record):
        rec = record()
        assert rec.result == plain() and float(rec) == plain()

    def test_metadata_is_filled(self, name, plain, record):
        rec = record()
        assert (
            rec.clause.startswith("EN 1993-1-1, ") and rec.formula and rec.quantity and rec.symbol
        )
        assert (rec.edition, rec.annex, rec.validation_status) == ("gen1", "FI", UNVERIFIED)
        assert rec.inputs

    def test_units_are_pint_parsable(self, name, plain, record):
        rec = record()
        for item in (*rec.inputs, *rec.intermediates):
            ureg.Quantity(item.value, item.unit or "dimensionless")
        assert rec.result_quantity().magnitude == rec.result

    def test_json_round_trip(self, name, plain, record):
        rec = record()
        again = CalculationRecord.from_json(rec.to_json())
        assert again == rec
        assert json.loads(rec.to_json())["result"] == rec.result

    def test_markdown_mentions_clause_and_result(self, name, plain, record):
        text = record().to_markdown()
        assert "EN 1993-1-1" in text and "Result:" in text and "unverified" in text


class TestHandCalculations:
    def test_compression_and_units(self):
        rec = ec3.compression_resistance_record(5381.2, 355, NEd=-1.5e6)
        assert rec.result == approx(5381.2 * 355) and rec.unit == "N"
        assert rec.result_quantity().to("kN").magnitude == approx(1910.3, rel=1e-4)
        assert rec.action.value == 1.5e6  # compression magnitude
        assert rec.utilisation == approx(1.5e6 / (5381.2 * 355))
        assert rec.input("gammaM0").value == 1.0 and rec.input("fy").unit == "MPa"

    def test_utilisation_absent_without_action(self):
        rec = ec3.bending_resistance_record(628356, 355)
        assert rec.action is None and rec.utilisation is None
        assert "Utilisation" not in rec.to_markdown()

    def test_bending_utilisation_uses_magnitude(self):
        rec = ec3.bending_resistance_record(628356, 355, MEd=-100e6)
        assert rec.utilisation == approx(100e6 / (628356 * 355))

    def test_shear_formula(self):
        rec = ec3.shear_resistance_record(2560, 355, VEd=200e3)
        assert rec.result == approx(2560 * 355 / math.sqrt(3))
        assert rec.utilisation == approx(200e3 / rec.result)

    def test_chi_intermediate_phi(self):
        rec = ec3.buckling_reduction_factor_record(1.0, 0.34)
        phi = 0.5 * (1 + 0.34 * 0.8 + 1.0)
        assert rec.input("Phi").value == approx(phi)
        assert rec.result == approx(1 / (phi + math.sqrt(phi**2 - 1.0)))

    def test_chain_slenderness_chi_resistance(self):
        # A = 5381 mm2, fy = 355, Ncr = pi^2 E I / L^2 for IPE 300 y-axis, L = 5 m
        s = IPE(300)
        ncr = math.pi**2 * 210e3 * s.Iy / 5000**2
        lam = ec3.slenderness_record(s.A, 355, ncr)
        chi = ec3.buckling_reduction_factor_record(lam.result, s.imp_factor[0])
        nb = ec3.buckling_strength_record(s.A, 355, chi.result, NEd=-1.0e6)
        assert nb.result == approx(chi.result * s.A * 355)
        assert nb.utilisation == approx(1.0e6 / nb.result)

    def test_dict_form_is_plain_json_types(self):
        data = ec3.shear_resistance_record(2560, 355, VEd=1.0).to_dict()
        json.dumps(data)
        assert {
            "quantity",
            "symbol",
            "result",
            "unit",
            "formula",
            "clause",
            "inputs",
            "intermediates",
            "action",
            "utilisation",
            "edition",
            "annex",
            "validation_status",
        } <= set(data)

    def test_from_dict_defaults_and_status_never_verified_by_code(self):
        rec = CalculationRecord.from_dict(
            {
                "quantity": "q",
                "symbol": "s",
                "result": 1.0,
                "unit": "N",
                "formula": "f",
                "clause": "c",
            }
        )
        assert rec.validation_status == UNVERIFIED and rec.inputs == [] and rec.action is None

    def test_missing_input_name(self):
        with pytest.raises(KeyError):
            ec3.shear_resistance_record(2560, 355).input("nope")

    def test_utilisation_of(self):
        assert utilisation_of(None, 10.0) is None
        assert utilisation_of(-5.0, 10.0) == 0.5
        assert utilisation_of(5.0, 0.0) == math.inf

    def test_calc_input_round_trip(self):
        item = CalcInput("fy", 355.0, "MPa", "yield strength")
        assert CalcInput.from_dict(item.to_dict()) == item


class TestSectionRecords:
    @pytest.mark.parametrize(
        "make",
        [
            lambda: IPE(300),
            lambda: RHS(200, 100, 8),
            lambda: CHS(168.3, 6.3),
            lambda: WISection(500, 8, [200, 250], [12, 15]),
            lambda: WBSection(400, 8, 200, 12),
        ],
        ids=["IPE", "RHS", "CHS", "WI", "WB"],
    )
    def test_records_equal_the_section_properties(self, make):
        s = make()
        recs = s.resistance_records()
        assert recs["N_Rd"].result == approx(s.NRd)
        assert recs["M_Rd"].result == approx(s.MRd)
        assert recs["V_Rd"].result == approx(s.VRd)
        assert recs["class"] == s.section_class()

    def test_actions_give_utilisation(self):
        s = IPE(300)
        s.Ned, s.Med, s.Ved = -200e3, [60e6, 0.0], [0.0, 50e3]
        recs = s.resistance_records()
        assert recs["N_Rd"].utilisation == approx(200e3 / s.NRd)
        assert recs["M_Rd"].utilisation == approx(60e6 / s.MRd)
        assert recs["V_Rd"].utilisation == approx(50e3 / s.VRd)
        assert "Section class" in recs["M_Rd"].notes

    def test_tension_uses_the_tension_record(self):
        s = IPE(300)
        s.Ned = 100e3
        assert s.resistance_records()["N_Rd"].symbol == "N_pl,Rd"

    def test_no_actions_no_utilisation(self):
        recs = IPE(300).resistance_records()
        assert all(recs[k].utilisation is None for k in ("N_Rd", "M_Rd", "V_Rd"))

    def test_provider_without_records_is_reported(self):
        real = design_codes.get_design_code("steel")

        class Bare:
            def __getattr__(self, name):
                if name.endswith("_record"):
                    raise AttributeError(name)
                return getattr(real, name)

        design_codes.set_design_code("steel", Bare())
        with pytest.raises(NotImplementedError, match="calculation records"):
            IPE(300).resistance_records()
