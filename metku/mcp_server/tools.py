"""The metku MCP tools as plain, SDK-free functions: request model in, response model out.

``server.py`` registers them with FastMCP. Failures that a user can fix are raised as
``ValueError`` with a readable message (no tracebacks reach the client).
"""

from __future__ import annotations

import importlib
import io
import math
import re
import warnings
from functools import lru_cache
from typing import Any

from metku.mcp_server.models import (
    CalcRecord,
    CatalogueSection,
    CHSDimensions,
    ISectionDimensions,
    ListSectionsRequest,
    ListSectionsResponse,
    ListSolversResponse,
    RHSDimensions,
    RunOptimizerRequest,
    RunOptimizerResponse,
    SectionCheckRequest,
    SectionCheckResponse,
    SectionProperties,
    SectionPropertiesRequest,
    SHSDimensions,
    SolveFemRequest,
    SolveFemResponse,
    SolverEntry,
)

MAX_FEM_ELEMENTS = 2000
OPTIMIZER_SOLVERS = ("slp", "mislp", "ga", "vns")
NATIONAL_ANNEX = "FI"
_SECTION_CODE_MODULES = {"gen1": "metku.eurocodes.gen1.en1993.section_code"}
FAMILIES = ("IPE", "HE", "RHS", "SHS", "CHS")


def _bootstrap() -> None:
    """Known-good import order of the core domain packages (circular imports, see tests)."""
    import metku.eurocodes.gen1.en1993  # noqa: F401
    import metku.materials  # noqa: F401
    import metku.sections  # noqa: F401
    import metku.structures  # noqa: F401


def warm_up() -> None:
    """Import everything the tools need in the calling (main) thread.

    The core domain packages have circular imports; importing them first from concurrent worker
    threads can deadlock on the import locks, so the server does it once, up front.
    """
    _bootstrap()
    _catalogue()
    import metku.framefem  # noqa: F401
    import metku.optimization.constraints  # noqa: F401
    import metku.optimization.objective  # noqa: F401
    import metku.optimization.solvers  # noqa: F401
    import metku.optimization.structopt  # noqa: F401
    import metku.optimization.variables  # noqa: F401
    import metku.optimization_problems.ten_bar  # noqa: F401
    import metku.sections.steel.CHS  # noqa: F401
    import metku.sections.steel.ISection  # noqa: F401
    import metku.sections.steel.RHS  # noqa: F401
    from metku.eurocodes.common import get_code  # noqa: F401

    importlib.import_module(_SECTION_CODE_MODULES["gen1"])


# ------------------------------------------------------------------------------ catalogue
@lru_cache(maxsize=1)
def _catalogue() -> dict[str, Any]:
    _bootstrap()
    from metku.sections.steel import catalogue as c

    def dims(key: str) -> tuple[float, ...]:
        return tuple(float(x) for x in re.findall(r"\d+(?:\.\d+)?", key))

    families: dict[str, dict[str, Any]] = {
        "IPE": {k: v for k, v in c.profile.items() if k.startswith("IPE")},
        "HE": {k: v for k, v in c.profile.items() if k.startswith("HE ")},
        "RHS": dict(c.rhs_profiles),
        "SHS": dict(c.shs_profiles),
        "CHS": dict(c.chs_profiles),
    }
    index = {
        (fam, dims(key)): key
        for fam, items in families.items()
        if fam in ("RHS", "SHS", "CHS")
        for key in items
    }
    return {"families": families, "index": index, "grades": c.mat}


def _norm(name: str) -> str:
    name = re.sub(r"\s+", " ", name.strip().upper())
    match = re.fullmatch(r"(HE)(AA|A|B|C|M) ?(\d+)", name.replace(" ", ""))
    if match:  # 'HEA 200' -> 'HE 200 A'
        return f"HE {match.group(3)} {match.group(2)}"
    return name


def _family_of(name: str) -> str | None:
    for fam in FAMILIES:
        if name.startswith(fam):
            return fam
    return None


def list_sections(request: ListSectionsRequest) -> ListSectionsResponse:
    cat = _catalogue()["families"]
    names = [k for fam, items in cat.items() if request.family in (None, fam) for k in items]
    if request.contains:
        needle = request.contains.strip().lower()
        names = [n for n in names if needle in n.lower()]
    return ListSectionsResponse(
        names=names[: request.limit], total_matching=len(names), families=list(FAMILIES)
    )


def _fy(grade: str) -> float:
    grades = _catalogue()["grades"]
    key = grade.strip().upper()
    if key not in grades:
        raise ValueError(f"Unknown steel grade {grade!r}; known: {', '.join(grades)}.")
    return float(grades[key]["f_y"])


def build_section(spec: Any) -> tuple[Any, str, str]:
    """Return ``(section, display name, family)`` for a section request model."""
    _bootstrap()
    from metku.sections.steel.CHS import CHS
    from metku.sections.steel.ISection import CustomISection
    from metku.sections.steel.RHS import RHS, SHS

    fy = _fy(spec.steel_grade)
    if isinstance(spec, CatalogueSection):
        name = _norm(spec.name)
        fam = _family_of(name)
        if fam is None:
            raise ValueError(
                f"Cannot tell the section family of {spec.name!r}; use a name such as 'IPE 300', "
                "'HE 200 A', 'RHS 200x100x8', 'SHS 100x100x5' or 'CHS 168.3x5'."
            )
        cat = _catalogue()
        if fam in ("IPE", "HE"):
            data = cat["families"][fam].get(name)
            if data is None:
                raise ValueError(f"{spec.name!r} is not in the catalogue; see list_sections.")
            sec = CustomISection(data["h"], data["b"], data["t_f"], data["t_w"], data["r"], fy=fy)
            return sec, name, fam
        key = cat["index"].get((fam, tuple(float(x) for x in re.findall(r"\d+(?:\.\d+)?", name))))
        if key is None:
            raise ValueError(
                f"{spec.name!r} is not in the catalogue; see list_sections or give "
                "the dimensions instead."
            )
        d = cat["families"][fam][key]
        if fam == "CHS":
            return CHS(d["d"], d["t"], fy=fy), key, fam
        if fam == "SHS":
            return SHS(d["b"], d["t"], fy=fy), key, fam
        return RHS(d["h"], d["b"], d["t"], fy=fy), key, fam
    if isinstance(spec, ISectionDimensions):
        if spec.tf_mm * 2 >= spec.h_mm or spec.tw_mm >= spec.b_mm:
            raise ValueError("Impossible I section: need 2*tf_mm < h_mm and tw_mm < b_mm.")
        sec = CustomISection(spec.h_mm, spec.b_mm, spec.tf_mm, spec.tw_mm, spec.r_mm, fy=fy)
        return sec, f"I {spec.h_mm:g}x{spec.b_mm:g}x{spec.tw_mm:g}/{spec.tf_mm:g}", "I"
    if isinstance(spec, RHSDimensions):
        _check_hollow(spec.t_mm, min(spec.h_mm, spec.b_mm))
        return (
            RHS(spec.h_mm, spec.b_mm, spec.t_mm, fy=fy),
            f"RHS {spec.h_mm:g}x{spec.b_mm:g}x{spec.t_mm:g}",
            "RHS",
        )
    if isinstance(spec, SHSDimensions):
        _check_hollow(spec.t_mm, spec.h_mm)
        return (
            SHS(spec.h_mm, spec.t_mm, fy=fy),
            f"SHS {spec.h_mm:g}x{spec.h_mm:g}x{spec.t_mm:g}",
            "SHS",
        )
    if isinstance(spec, CHSDimensions):
        _check_hollow(spec.t_mm, spec.d_mm)
        return CHS(spec.d_mm, spec.t_mm, fy=fy), f"CHS {spec.d_mm:g}x{spec.t_mm:g}", "CHS"
    raise ValueError(f"Unsupported section specification: {spec!r}")


def _check_hollow(t: float, size: float) -> None:
    if 2 * t >= size:
        raise ValueError(
            f"Impossible hollow section: wall thickness {t:g} mm must be less than "
            f"half the smallest outer dimension ({size:g} mm)."
        )


# ------------------------------------------------------------------- section properties
def _point(p: Any) -> tuple[float, float] | None:
    return None if p is None else (float(p[0]), float(p[1]))


def _properties(sec: Any, name: str, fam: str, grade: str) -> SectionProperties:
    A = float(sec.A)
    Iy, Iz = float(sec.Iy), float(sec.Iz)
    centroid = _point(sec.centroid_point()) or (0.0, 0.0)
    return SectionProperties(
        name=name,
        kind=fam,
        steel_grade=grade.upper(),
        fy_MPa=float(sec.fy),
        A_mm2=A,
        Iy_mm4=Iy,
        Iz_mm4=Iz,
        Wel_y_mm3=float(sec.Wel[0]),
        Wel_z_mm3=float(sec.Wel[1]),
        Wpl_y_mm3=float(sec.Wpl[0]),
        Wpl_z_mm3=float(sec.Wpl[1]),
        iy_mm=math.sqrt(Iy / A),
        iz_mm=math.sqrt(Iz / A),
        It_mm4=float(sec.It),
        Iw_mm6=float(sec.Iw) if fam in ("IPE", "HE", "I") else None,
        Avz_mm2=float(sec.Ashear[1]),
        mass_kg_per_m=A * float(sec.code.density) * 1000.0,
        centroid_mm=centroid,
        shear_centre_mm=_point(sec.shear_centre_point()),
    )


def render_png(sec: Any, title: str) -> bytes:
    """PNG of ``sec.draw()`` (matplotlib Agg canvas, no pyplot state, no window)."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    fig = Figure(figsize=(5.0, 5.0), dpi=100)
    FigureCanvasAgg(fig)
    ax = fig.subplots()
    sec.draw(ax=ax)
    ax.set_title(title)
    buf = io.BytesIO()
    fig.savefig(buf, format="png")
    return buf.getvalue()


def section_properties(request: SectionPropertiesRequest) -> tuple[SectionProperties, bytes | None]:
    sec, name, fam = build_section(request.section)
    props = _properties(sec, name, fam, request.section.steel_grade)
    png = render_png(sec, f"{name} ({props.steel_grade})") if request.render_png else None
    return props, png


# ------------------------------------------------------------------------ section check
def _steel_code(edition: str):
    """Resolve the steel provider of ``edition`` (the design-code injection seam)."""
    from metku.eurocodes.common import EurocodeGen, get_code

    gen = EurocodeGen(edition)
    get_code(gen, "en1993-1-1")  # NotImplementedError for gen2
    module = _SECTION_CODE_MODULES.get(gen.value)
    if module is None:
        raise NotImplementedError(f"No steel section code for Eurocode {gen.value}.")
    return importlib.import_module(module)


def check_section(request: SectionCheckRequest) -> SectionCheckResponse:
    try:
        code = _steel_code(request.code_edition)
    except NotImplementedError as exc:
        raise ValueError(
            f"Eurocode edition {request.code_edition!r} is not available: {exc}"
        ) from None
    from metku.eurocodes.common import EurocodeGen, require_same_edition

    sec, name, _ = build_section(request.section)
    require_same_edition(EurocodeGen(request.code_edition), sec, context=name)
    sec.code = code  # inject the edition's provider
    sec.Ned = request.N_Ed_kN * 1e3
    sec.Med = [request.M_Ed_y_kNm * 1e6, request.M_Ed_z_kNm * 1e6]
    sec.Ved = [0.0, request.V_Ed_kN * 1e3]
    warns: list[str] = []
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        cls = int(sec.section_class())
        n_rd = float(sec.axial_force_resistance())
        m_rd_y = float(sec.bending_resistance(C=cls, axis="y")[0])
        m_rd_z = float(sec.bending_resistance(C=cls, axis="z")[0])
        v_rd = float(sec.shear_force_resistance(C=cls, axis="z"))
    warns += sorted({str(w.message).replace("\n", " ").strip("! ") for w in caught})
    if cls == 4:
        warns.append(
            "Class 4: effective section properties are not implemented; gross/elastic "
            "properties were used, the result is not reliable."
        )
    gamma = float(code.gammaM0)
    fy = float(sec.fy)
    wy = sec.Wpl[0] if cls < 3 else sec.Wel[0]
    wz = sec.Wpl[1] if cls < 3 else sec.Wel[1]
    util = {
        "N": abs(request.N_Ed_kN * 1e3) / n_rd,
        "V": abs(request.V_Ed_kN * 1e3) / v_rd,
        "My": abs(request.M_Ed_y_kNm * 1e6) / m_rd_y,
        "Mz": abs(request.M_Ed_z_kNm * 1e6) / m_rd_z,
    }
    util["N+My+Mz"] = util["N"] + util["My"] + util["Mz"]
    warns.append(
        "Interaction is the conservative linear sum N + My + Mz, not the refined "
        "interaction rules; member buckling is not checked."
    )
    common = {"f_y [MPa]": fy, "gammaM0 [-]": gamma}
    tension = request.N_Ed_kN >= 0
    records = [
        CalcRecord(
            quantity="Section class",
            formula="classification of flange and web parts",
            clause="EN 1993-1-1 5.5",
            inputs={"f_y [MPa]": fy},
            result=cls,
            unit="-",
        ),
        CalcRecord(
            quantity="N_Rd",
            formula="N_Rd = A f_y / gammaM0",
            unit="kN",
            result=n_rd / 1e3,
            clause="EN 1993-1-1 6.2.3 (tension)" if tension else "EN 1993-1-1 6.2.4 (compression)",
            inputs={"A [mm2]": float(sec.A), **common},
        ),
        CalcRecord(
            quantity="V_c,Rd",
            formula="V_c,Rd = A_v f_y / (sqrt(3) gammaM0)",
            clause="EN 1993-1-1 6.2.6",
            unit="kN",
            result=v_rd / 1e3,
            inputs={"A_v [mm2]": float(sec.Ashear[1]), **common},
        ),
        CalcRecord(
            quantity="M_c,Rd,y",
            formula="M_c,Rd = W f_y / gammaM0 (W_pl class 1-2, W_el class 3+)",
            clause="EN 1993-1-1 6.2.5",
            unit="kNm",
            result=m_rd_y / 1e6,
            inputs={"W [mm3]": float(wy), **common},
        ),
        CalcRecord(
            quantity="M_c,Rd,z",
            formula="M_c,Rd = W f_y / gammaM0 (W_pl class 1-2, W_el class 3+)",
            clause="EN 1993-1-1 6.2.5",
            unit="kNm",
            result=m_rd_z / 1e6,
            inputs={"W [mm3]": float(wz), **common},
        ),
    ]
    worst = max(util.values())
    return SectionCheckResponse(
        section=name,
        code_edition=request.code_edition,
        national_annex=NATIONAL_ANNEX,
        section_class=cls,
        utilization=util,
        max_utilization=worst,
        passed=worst <= 1.0,
        records=records,
        warnings=warns,
        validation_status="unverified",
    )


# --------------------------------------------------------------------------------- FEM
def solve_fem(request: SolveFemRequest) -> SolveFemResponse:
    from metku.framefem import AnalysisType, FEMSolverError, NativeSolver

    model = request.model
    if len(model.elements) > MAX_FEM_ELEMENTS:
        raise ValueError(
            f"Model has {len(model.elements)} elements; the limit of this tool is "
            f"{MAX_FEM_ELEMENTS}."
        )
    if not model.load_ids:
        raise ValueError("The model has no load cases or combinations; add at least one load case.")
    if request.load_ids is not None:
        unknown = sorted(set(request.load_ids) - set(model.load_ids))
        if unknown:
            raise ValueError(f"Unknown load ids {unknown}; available: {list(model.load_ids)}.")
    solver = NativeSolver()
    try:
        if request.analysis is AnalysisType.SECOND_ORDER:
            res = solver.solve_second_order(model, request.load_ids)
        else:
            res = solver.solve_linear(model, request.load_ids)
    except FEMSolverError as exc:
        raise ValueError(f"The model cannot be solved: {exc}") from None
    data = res.model_dump(mode="json")
    return SolveFemResponse(
        analysis=str(res.analysis), results=data["results"], metku_version=data["metku_version"]
    )


# ----------------------------------------------------------------------------- solvers
def list_solvers() -> ListSolversResponse:
    from metku.optimization.solvers import list_solvers as registry

    return ListSolversResponse(
        solvers=[
            SolverEntry(
                name=i.name,
                description=i.description,
                discrete=i.discrete,
                gradient_based=i.gradient_based,
                stochastic=i.stochastic,
                available_in_run_optimizer=i.name in OPTIMIZER_SOLVERS,
            )
            for i in registry()
        ]
    )


def run_optimizer(request: RunOptimizerRequest) -> RunOptimizerResponse:
    import numpy as np

    from metku.optimization.solvers import get_solver
    from metku.optimization_problems import ten_bar as tb

    variables = request.variables or ("continuous" if request.solver == "slp" else "catalogue")
    if variables == "continuous":
        cfg, catalog, x_default = tb.IMPERIAL, None, 10.0
        unit, area_unit, ref, lo, hi = "lb", "in2", tb.PUBLISHED_WEIGHT, cfg.a_min, cfg.a_max
    else:
        cfg, catalog, x_default = tb.THESIS_SI, tb.THESIS_CATALOG, tb.THESIS_X0
        unit, area_unit, ref = "kg", "mm2", tb.THESIS_DISCRETE_MASS
        lo, hi = min(catalog), max(catalog)
    if request.start_areas is not None:
        bad = [a for a in request.start_areas if not lo <= a <= hi]
        if bad:
            raise ValueError(
                f"start_areas must lie within [{lo:g}, {hi:g}] {area_unit}; got {bad}."
            )
        x0 = np.asarray(request.start_areas, dtype=float)
    else:
        x0 = None if request.solver == "ga" else np.full(10, float(x_default))
    model = tb.TenBarModel.create("framefem", cfg)
    problem = model.problem(x_default, catalog=catalog)
    options = {"max_evals": request.max_evaluations} if request.solver == "ga" else {}
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            res = get_solver(request.solver, **options).solve(
                problem,
                x0=x0,
                maxiter=request.max_iterations,
                maxtime=request.max_time_s,
                seed=request.seed,
            )
    except ImportError as exc:
        raise ValueError(str(exc)) from None
    return RunOptimizerResponse(
        solver=request.solver,
        variables=variables,
        objective_name="weight" if unit == "lb" else "mass",
        objective_unit=unit,
        objective=float(res.f),
        feasible=bool(res.feasible),
        max_violation=float(res.max_violation),
        areas=[float(a) for a in res.x],
        area_unit=area_unit,
        n_iterations=int(res.n_iter),
        n_fe_analyses=int(res.n_evals),
        n_distinct_designs=int(res.n_distinct),
        elapsed_s=float(res.elapsed),
        stop_reason=str(res.message),
        reference_optimum=float(ref),
    )
