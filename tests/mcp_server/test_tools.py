"""The MCP tool functions (no SDK needed): section properties, check, FEM, optimizer, discovery."""

import math

import pytest
from pydantic import TypeAdapter, ValidationError

from metku.mcp_server import tools
from metku.mcp_server.models import (
    ListSectionsRequest,
    RunOptimizerRequest,
    SectionCheckRequest,
    SectionPropertiesRequest,
    SectionSpec,
    SolveFemRequest,
)

SPEC = TypeAdapter(SectionSpec)


def spec(**kw):
    return SPEC.validate_python(kw)


SECTIONS = [
    dict(type="catalogue", name="IPE 300"),
    dict(type="catalogue", name="HEA 200"),
    dict(type="catalogue", name="HE 200 M"),
    dict(type="catalogue", name="RHS 200x100x8"),
    dict(type="catalogue", name="SHS 100X100X5.0"),
    dict(type="catalogue", name="CHS 168.3x5"),
    dict(type="I", h_mm=300, b_mm=150, tf_mm=10.7, tw_mm=7.1, r_mm=15),
    dict(type="RHS", h_mm=200, b_mm=100, t_mm=8),
    dict(type="SHS", h_mm=100, t_mm=5),
    dict(type="CHS", d_mm=168.3, t_mm=5),
]


@pytest.mark.parametrize("section", SECTIONS, ids=lambda s: s.get("name") or s["type"])
def test_properties_and_png_for_every_section_type(section):
    props, png = tools.section_properties(
        SectionPropertiesRequest(section=spec(**section), render_png=True)
    )
    assert props.A_mm2 > 0 and props.Iy_mm4 >= props.Iz_mm4 * 0.99
    assert props.mass_kg_per_m == pytest.approx(props.A_mm2 * 7850e-6, rel=1e-9)
    assert png is not None and png[:8] == b"\x89PNG\r\n\x1a\n"


def test_ipe300_matches_the_catalogue_table():
    props, png = tools.section_properties(
        SectionPropertiesRequest(section=spec(type="catalogue", name="ipe 300"), render_png=False)
    )
    assert png is None
    assert props.name == "IPE 300" and props.fy_MPa == 355.0
    assert props.A_mm2 == pytest.approx(5381, rel=2e-3)  # manufacturer table: 53.8 cm2
    assert props.Iy_mm4 == pytest.approx(8356e4, rel=2e-3)  # 8356 cm4
    assert props.Wpl_y_mm3 == pytest.approx(628.4e3, rel=2e-3)  # 628.4 cm3
    assert props.mass_kg_per_m == pytest.approx(42.2, rel=5e-3)  # 42.2 kg/m
    assert props.iy_mm == pytest.approx(124.6, rel=5e-3)


def test_name_and_dimensions_agree_for_rhs():
    by_name = tools.section_properties(
        SectionPropertiesRequest(
            section=spec(type="catalogue", name="RHS 200x100x8"), render_png=False
        )
    )[0]
    by_dims = tools.section_properties(
        SectionPropertiesRequest(
            section=spec(type="RHS", h_mm=200, b_mm=100, t_mm=8), render_png=False
        )
    )[0]
    assert by_name.A_mm2 == pytest.approx(by_dims.A_mm2, rel=1e-6)
    assert by_name.steel_grade == "S355"


def test_steel_grade_sets_the_yield_strength():
    props = tools.section_properties(
        SectionPropertiesRequest(
            section=spec(type="catalogue", name="IPE 200", steel_grade="S235"), render_png=False
        )
    )[0]
    assert props.fy_MPa == 235.0


@pytest.mark.parametrize(
    "bad, text",
    [
        (dict(type="catalogue", name="IPE 305"), "not in the catalogue"),
        (dict(type="catalogue", name="XYZ 5"), "section family"),
        (dict(type="catalogue", name="IPE 300", steel_grade="S999"), "Unknown steel grade"),
        (dict(type="RHS", h_mm=100, b_mm=300, t_mm=60), "Impossible hollow section"),
        (dict(type="I", h_mm=100, b_mm=50, tf_mm=60, tw_mm=5), "Impossible I section"),
    ],
)
def test_invalid_sections_give_readable_errors(bad, text):
    with pytest.raises(ValueError, match=text):
        tools.section_properties(SectionPropertiesRequest(section=spec(**bad)))


def test_negative_dimensions_are_rejected_by_the_model():
    with pytest.raises(ValidationError, match="greater than 0"):
        spec(type="CHS", d_mm=-1, t_mm=5)


def test_list_sections_filters():
    ipe = tools.list_sections(ListSectionsRequest(family="IPE", contains="300"))
    assert ipe.names == ["IPE 300"]
    some = tools.list_sections(ListSectionsRequest(limit=5))
    assert len(some.names) == 5 and some.total_matching > 500
    assert set(some.families) == {"IPE", "HE", "RHS", "SHS", "CHS"}


def test_check_section_numbers_and_records():
    sec = spec(type="catalogue", name="HEA 200")
    res = tools.check_section(
        SectionCheckRequest(
            section=sec, code_edition="gen1", N_Ed_kN=-300, V_Ed_kN=40, M_Ed_y_kNm=50
        )
    )
    props = tools.section_properties(SectionPropertiesRequest(section=sec, render_png=False))[0]
    n_rd = props.A_mm2 * 355 / 1.0 / 1e3  # kN, gammaM0 = 1.0
    rec = {r.quantity: r for r in res.records}
    assert rec["N_Rd"].result == pytest.approx(n_rd, rel=1e-9)
    assert res.utilization["N"] == pytest.approx(300 / n_rd, rel=1e-9)
    assert res.utilization["My"] == pytest.approx(50e6 / (rec["M_c,Rd,y"].result * 1e6), rel=1e-9)
    assert res.max_utilization == pytest.approx(max(res.utilization.values()))
    assert res.passed and res.code_edition == "gen1" and res.national_annex == "FI"
    assert res.validation_status == "unverified"
    assert all(
        r.clause.startswith("EN 1993-1-1") for r in res.records if r.quantity != "Section class"
    )


def test_check_section_fails_when_overloaded():
    res = tools.check_section(
        SectionCheckRequest(
            section=spec(type="catalogue", name="IPE 100"), code_edition="gen1", M_Ed_y_kNm=100
        )
    )
    assert not res.passed and res.utilization["My"] > 1


def test_check_section_edition_is_required_and_gen2_is_reported():
    with pytest.raises(ValidationError):
        SectionCheckRequest(section=spec(type="catalogue", name="IPE 100"))
    with pytest.raises(ValueError, match="gen2.*not implemented"):
        tools.check_section(
            SectionCheckRequest(section=spec(type="catalogue", name="IPE 100"), code_edition="gen2")
        )


def test_check_section_uses_the_injected_provider(monkeypatch):
    import types

    from metku.eurocodes.gen1.en1993 import section_code

    provider = types.SimpleNamespace(**{n: getattr(section_code, n) for n in section_code.__all__})
    provider.gammaM0 = 1.1
    provider.tension_resistance = lambda A, fy: A * fy / 1.1
    provider.compression_resistance = lambda A, fy: A * fy / 1.1
    provider.bending_resistance = lambda W, fy: W * fy / 1.1
    provider.shear_resistance = lambda A, fy: A * fy / math.sqrt(3) / 1.1
    monkeypatch.setattr(tools, "_steel_code", lambda edition: provider)
    req = SectionCheckRequest(
        section=spec(type="catalogue", name="IPE 300"), code_edition="gen1", N_Ed_kN=100
    )
    res = tools.check_section(req)
    monkeypatch.undo()
    base = tools.check_section(req)
    assert res.utilization["N"] == pytest.approx(base.utilization["N"] * 1.1)


def _bar_model(**extra):
    node = lambda i, x: {"id": i, "x": x, "y": 0.0}  # noqa: E731
    return {
        "nodes": [node(1, 0.0), node(2, 2.0)],
        "materials": [{"id": 1, "youngs_modulus": 210e9}],
        "sections": [{"id": 1, "area": 1e-3}],
        "elements": [
            {"id": 1, "kind": "truss", "node_i": 1, "node_j": 2, "section": 1, "material": 1}
        ],
        "supports": [{"node": 1, "fixed": ["ux", "uy"]}, {"node": 2, "fixed": ["uy"]}],
        "load_cases": [{"id": 1, "nodal_loads": [{"node": 2, "fx": 1e5}]}],
        **extra,
    }


def test_solve_fem_bar_matches_hand_calculation():
    res = tools.solve_fem(SolveFemRequest(model=_bar_model()))
    out = res.results["1"]
    assert out["displacements"]["2"]["ux"] == pytest.approx(1e5 * 2.0 / (210e9 * 1e-3), rel=1e-9)
    assert out["reactions"]["1"]["fx"] == pytest.approx(-1e5, rel=1e-9)
    assert out["member_forces"]["1"]["N"] == [pytest.approx(1e5), pytest.approx(1e5)]


def test_solve_fem_beam_cantilever_second_order():
    model = _bar_model()
    model["elements"][0] = {**model["elements"][0], "kind": "beam"}
    model["sections"] = [{"id": 1, "area": 1e-2, "inertia": 1e-4}]
    model["supports"] = [{"node": 1, "fixed": ["ux", "uy", "rz"]}]
    model["load_cases"] = [{"id": 1, "nodal_loads": [{"node": 2, "fy": -1e3}]}]
    lin = tools.solve_fem(SolveFemRequest(model=model)).results["1"]
    so = tools.solve_fem(SolveFemRequest(model=model, analysis="second_order"))
    assert lin["displacements"]["2"]["uy"] == pytest.approx(-1e3 * 8 / (3 * 210e9 * 1e-4), rel=1e-9)
    assert so.analysis == "second_order"


def test_solve_fem_errors_are_readable():
    with pytest.raises(ValidationError, match="unknown node"):
        SolveFemRequest(model={**_bar_model(), "supports": [{"node": 9, "fixed": ["ux"]}]})
    with pytest.raises(ValueError, match="no load cases"):
        tools.solve_fem(SolveFemRequest(model=_bar_model(load_cases=[])))
    with pytest.raises(ValueError, match="Unknown load ids"):
        tools.solve_fem(SolveFemRequest(model=_bar_model(), load_ids=[7]))
    mech = _bar_model(supports=[{"node": 1, "fixed": ["ux", "uy"]}])
    with pytest.raises(ValueError, match="cannot be solved"):
        tools.solve_fem(SolveFemRequest(model=mech))


def test_list_solvers_marks_the_runnable_ones():
    entries = {s.name: s for s in tools.list_solvers().solvers}
    assert {"slp", "mislp", "ga", "vns"} <= set(entries)
    assert all(entries[n].available_in_run_optimizer for n in ("slp", "mislp", "ga", "vns"))
    assert not entries["slsqp"].available_in_run_optimizer
    assert entries["mislp"].discrete


@pytest.mark.parametrize("solver", ["slp", "mislp", "ga", "vns"])
def test_run_optimizer_reports_raw_analysis_counts(solver):
    res = tools.run_optimizer(
        RunOptimizerRequest(
            solver=solver, max_iterations=3, max_evaluations=200, max_time_s=60, seed=1
        )
    )
    assert res.solver == solver and len(res.areas) == 10
    assert res.n_fe_analyses >= res.n_distinct_designs > 0
    assert res.objective > 0 and res.reference_optimum > 0
    assert res.variables == ("continuous" if solver == "slp" else "catalogue")


def test_run_optimizer_is_deterministic_and_time_limited():
    req = RunOptimizerRequest(solver="slp", max_iterations=300, max_time_s=0.2, seed=3)
    a, b = tools.run_optimizer(req), tools.run_optimizer(req.model_copy(update={"max_time_s": 5}))
    assert a.elapsed_s < 5 and b.n_fe_analyses > 0
    c = tools.run_optimizer(RunOptimizerRequest(solver="ga", max_iterations=3, seed=4))
    d = tools.run_optimizer(RunOptimizerRequest(solver="ga", max_iterations=3, seed=4))
    assert c.areas == d.areas and c.n_fe_analyses == d.n_fe_analyses


def test_run_optimizer_validates_input():
    with pytest.raises(ValidationError):
        RunOptimizerRequest(solver="slp", max_iterations=100000)
    with pytest.raises(ValidationError):
        RunOptimizerRequest(solver="newton")
    with pytest.raises(ValueError, match="start_areas must lie within"):
        tools.run_optimizer(RunOptimizerRequest(solver="slp", start_areas=[1000.0] * 10))


def _cantilever_3d(L=2.0, E=210e9, Iz=1e-4, Iy=2e-5):
    return {
        "nodes": [{"id": 1, "x": 0.0, "y": 0.0, "z": 0.0}, {"id": 2, "x": L, "y": 0.0, "z": 0.0}],
        "materials": [{"id": 1, "youngs_modulus": E}],
        "sections": [
            {"id": 1, "area": 1e-2, "inertia": Iz, "inertia_y": Iy, "torsion_constant": 1e-5}
        ],
        "elements": [
            {"id": 1, "kind": "beam", "node_i": 1, "node_j": 2, "section": 1, "material": 1}
        ],
        "supports": [{"node": 1, "fixed": ["ux", "uy", "uz", "rx", "ry", "rz"]}],
        "load_cases": [{"id": 1, "nodal_loads": [{"node": 2, "fy": -1e3, "fz": -1e3}]}],
    }


def test_solve_fem_3d_cantilever_tip_deflection_both_axes():
    L, E, Iz, Iy, P = 2.0, 210e9, 1e-4, 2e-5, 1e3
    out = tools.solve_fem(SolveFemRequest(model=_cantilever_3d())).results["1"]
    tip = out["displacements"]["2"]
    assert tip["uy"] == pytest.approx(-P * L**3 / (3 * E * Iz), rel=1e-9)  # strong axis (I_z)
    assert tip["uz"] == pytest.approx(-P * L**3 / (3 * E * Iy), rel=1e-9)  # I_y
    base = out["reactions"]["1"]
    assert base["fy"] == pytest.approx(P) and base["fz"] == pytest.approx(P)
    assert base["my"] == pytest.approx(-P * L, rel=1e-9) or abs(base["my"]) == pytest.approx(P * L)
    mf = out["member_forces"]["1"]
    assert mf["Vz"] is not None and abs(mf["M"][0]) == pytest.approx(P * L)


def test_solve_fem_3d_space_truss_tripod():
    E, A, P = 210e9, 1e-3, 1e3
    base = [
        {"id": i + 1, "x": math.cos(a), "y": math.sin(a), "z": 0.0}
        for i, a in enumerate((0, 2 * math.pi / 3, 4 * math.pi / 3))
    ]
    model = {
        "nodes": [*base, {"id": 4, "x": 0.0, "y": 0.0, "z": 1.0}],
        "materials": [{"id": 1, "youngs_modulus": E}],
        "sections": [{"id": 1, "area": A}],
        "elements": [
            {"id": i, "kind": "truss", "node_i": i, "node_j": 4, "section": 1, "material": 1}
            for i in (1, 2, 3)
        ],
        "supports": [{"node": i, "fixed": ["ux", "uy", "uz"]} for i in (1, 2, 3)],
        "load_cases": [{"id": 1, "nodal_loads": [{"node": 4, "fz": -P}]}],
    }
    out = tools.solve_fem(SolveFemRequest(model=model)).results["1"]
    assert out["displacements"]["4"]["uz"] == pytest.approx(-2 * math.sqrt(2) * P / (3 * E * A))
    assert out["member_forces"]["2"]["N"][0] == pytest.approx(-P * math.sqrt(2) / 3)
    assert sum(r["fz"] for r in out["reactions"].values()) == pytest.approx(P)


def test_solve_fem_3d_beam_needs_3d_section_properties():
    model = _cantilever_3d()
    model["sections"] = [{"id": 1, "area": 1e-2, "inertia": 1e-4}]
    with pytest.raises(ValidationError, match="inertia_y"):
        SolveFemRequest(model=model)
