"""Request and response models of the metku MCP tools (Pydantic v2, no MCP SDK import).

Units are part of the field names (``_mm``, ``_mm2``, ``_kN`` ...). Their JSON schemas are what an
MCP client sees as the tool contract (see ``tests/mcp_server/tool_schemas.json``).
"""

from __future__ import annotations

from typing import Annotated, Any, Literal

from pydantic import BaseModel, ConfigDict, Field

from metku.framefem.interface import AnalysisType, FEMModel


class _Model(BaseModel):
    model_config = ConfigDict(extra="forbid")


# ------------------------------------------------------------------------------ sections
STEEL_GRADE_DESC = "Steel grade name, e.g. 'S235', 'S275', 'S355' (yield strength from EN 10025-2)."


class CatalogueSection(_Model):
    """A section from the built-in catalogue, selected by its name."""

    type: Literal["catalogue"] = "catalogue"
    name: str = Field(
        description=(
            "Catalogue name, e.g. 'IPE 300', 'HE 200 A', 'HE 200 M', 'RHS 200x100x8', "
            "'SHS 100X100X5', 'CHS 168.3X5'. Use list_sections to discover names."
        )
    )
    steel_grade: str = Field(default="S355", description=STEEL_GRADE_DESC)


class ISectionDimensions(_Model):
    """Doubly symmetric rolled I section given by its dimensions."""

    type: Literal["I"] = "I"
    h_mm: float = Field(gt=0, description="Overall depth h [mm].")
    b_mm: float = Field(gt=0, description="Flange width b [mm].")
    tf_mm: float = Field(gt=0, description="Flange thickness t_f [mm].")
    tw_mm: float = Field(gt=0, description="Web thickness t_w [mm].")
    r_mm: float = Field(default=0.0, ge=0, description="Root radius r [mm].")
    steel_grade: str = Field(default="S355", description=STEEL_GRADE_DESC)


class RHSDimensions(_Model):
    """Rectangular hollow section given by its dimensions."""

    type: Literal["RHS"] = "RHS"
    h_mm: float = Field(gt=0, description="Overall depth h [mm].")
    b_mm: float = Field(gt=0, description="Overall width b [mm].")
    t_mm: float = Field(gt=0, description="Wall thickness t [mm].")
    steel_grade: str = Field(default="S355", description=STEEL_GRADE_DESC)


class SHSDimensions(_Model):
    """Square hollow section given by its dimensions."""

    type: Literal["SHS"] = "SHS"
    h_mm: float = Field(gt=0, description="Outer side length h = b [mm].")
    t_mm: float = Field(gt=0, description="Wall thickness t [mm].")
    steel_grade: str = Field(default="S355", description=STEEL_GRADE_DESC)


class CHSDimensions(_Model):
    """Circular hollow section given by its dimensions."""

    type: Literal["CHS"] = "CHS"
    d_mm: float = Field(gt=0, description="Outer diameter d [mm].")
    t_mm: float = Field(gt=0, description="Wall thickness t [mm].")
    steel_grade: str = Field(default="S355", description=STEEL_GRADE_DESC)


SectionSpec = Annotated[
    CatalogueSection | ISectionDimensions | RHSDimensions | SHSDimensions | CHSDimensions,
    Field(discriminator="type", description="Steel section: catalogue name or dimensions."),
]


class SectionPropertiesRequest(_Model):
    section: SectionSpec
    render_png: bool = Field(
        default=True,
        description=(
            "Also return a PNG drawing of the section with centroid (G), shear centre (S) "
            "and the y/z axes."
        ),
    )


class SectionProperties(_Model):
    """Geometric and mechanical properties; lengths in mm, areas mm2, moments of area mm4."""

    name: str
    kind: str
    steel_grade: str
    fy_MPa: float
    A_mm2: float = Field(description="Cross-section area.")
    Iy_mm4: float = Field(description="Second moment of area about the strong axis y.")
    Iz_mm4: float = Field(description="Second moment of area about the weak axis z.")
    Wel_y_mm3: float
    Wel_z_mm3: float
    Wpl_y_mm3: float
    Wpl_z_mm3: float
    iy_mm: float = Field(description="Radius of gyration about y.")
    iz_mm: float = Field(description="Radius of gyration about z.")
    It_mm4: float = Field(description="St. Venant torsion constant.")
    Iw_mm6: float | None = Field(default=None, description="Warping constant (I sections only).")
    Avz_mm2: float = Field(description="Shear area for shear along z (vertical).")
    mass_kg_per_m: float
    centroid_mm: tuple[float, float] = Field(description="Centroid (y, z) from mid-depth.")
    shear_centre_mm: tuple[float, float] | None = Field(
        default=None, description="Shear centre (y, z); null when not available for the section."
    )


class ListSectionsRequest(_Model):
    family: Literal["IPE", "HE", "RHS", "SHS", "CHS"] | None = Field(
        default=None, description="Only list this family (all when omitted)."
    )
    contains: str | None = Field(
        default=None, description="Case-insensitive text the name must contain, e.g. '300'."
    )
    limit: int = Field(default=200, ge=1, le=1000, description="Maximum number of names returned.")


class ListSectionsResponse(_Model):
    names: list[str]
    total_matching: int = Field(description="Matches before applying `limit`.")
    families: list[str]


# ------------------------------------------------------------------------ section check
class SectionCheckRequest(_Model):
    section: SectionSpec
    code_edition: Literal["gen1", "gen2"] = Field(
        description=(
            "Eurocode generation, required, never assumed. 'gen1' = EN 1993-1-1:2005+AC; "
            "'gen2' (2022 editions) is not implemented yet and returns an error."
        )
    )
    N_Ed_kN: float = Field(default=0.0, description="Axial force, tension positive [kN].")
    V_Ed_kN: float = Field(default=0.0, description="Shear force along z (vertical) [kN].")
    M_Ed_y_kNm: float = Field(
        default=0.0, description="Bending moment about the strong axis y [kNm]."
    )
    M_Ed_z_kNm: float = Field(
        default=0.0, description="Bending moment about the weak axis z [kNm]."
    )


class CalcRecord(_Model):
    """One line of the calculation: quantity, formula, clause, inputs, result."""

    quantity: str
    formula: str
    clause: str
    inputs: dict[str, float | str]
    result: float
    unit: str


class SectionCheckResponse(_Model):
    section: str
    code_edition: str
    national_annex: str
    section_class: int
    utilization: dict[str, float] = Field(
        description="N, V, My, Mz and the conservative linear sum N + My + Mz (all dimensionless)."
    )
    max_utilization: float
    passed: bool = Field(description="max_utilization <= 1.0")
    records: list[CalcRecord]
    warnings: list[str]
    validation_status: Literal["unverified", "verified"] = Field(
        description="Only a human marks a module verified; until then results are unverified."
    )


# ------------------------------------------------------------------------------- FEM
class SolveFemRequest(_Model):
    model: FEMModel = Field(
        description=(
            "Declarative model in SI units: coordinates [m], areas [m2], inertia [m4], "
            "Young's modulus [Pa], forces [N], moments [N*m]. 2D: nodes without z (dofs ux, uy, "
            "rz). 3D: every node has z (6 dofs); beams need inertia, inertia_y and "
            "torsion_constant [m4]; local x along the member, local z = global Z unless "
            "`orientation` is set; trusses carry axial force only."
        )
    )
    analysis: AnalysisType = Field(
        default=AnalysisType.LINEAR, description="'linear' or 'second_order' (P-delta)."
    )
    load_ids: list[int] | None = Field(
        default=None, description="Load case / combination ids to solve (all when omitted)."
    )


class SolveFemResponse(_Model):
    """Results per load id: displacements [m, rad], reactions [N, N*m], member end forces
    (start, end) [N, N*m]."""

    analysis: str
    results: dict[str, Any]
    metku_version: str


# ------------------------------------------------------------------------- optimizer
class RunOptimizerRequest(_Model):
    solver: Literal["slp", "mislp", "ga", "vns"] = Field(description="Registered optimizer to run.")
    variables: Literal["continuous", "catalogue"] | None = Field(
        default=None,
        description=(
            "'continuous': published imperial benchmark (areas in in2, 0.1..40; weight "
            "in lb, optimum 5060.85). 'catalogue': thesis SI benchmark with discrete "
            "catalogue areas (mm2; mass in kg, thesis optimum 2489.95). Default: "
            "continuous for slp, catalogue for mislp/ga/vns."
        ),
    )
    max_iterations: int = Field(
        default=50, ge=1, le=300, description="Iteration / generation / neighbourhood limit."
    )
    max_evaluations: int = Field(
        default=3000,
        ge=10,
        le=20000,
        description="Cap on FE analyses; enforced by ga (max_evals); other solvers stop on "
        "iterations or time and report the raw count.",
    )
    max_time_s: float = Field(
        default=30.0, gt=0, le=300, description="Wall-clock limit [s]; the run stops at it."
    )
    seed: int = Field(default=0, description="Random seed (same seed, same result).")
    start_areas: list[float] | None = Field(
        default=None,
        min_length=10,
        max_length=10,
        description="Optional start design: 10 bar areas (in2 or mm2 as chosen by `variables`).",
    )


class RunOptimizerResponse(_Model):
    solver: str
    variables: str
    objective_name: str
    objective_unit: str
    objective: float
    feasible: bool
    max_violation: float
    areas: list[float]
    area_unit: str
    n_iterations: int
    n_fe_analyses: int = Field(
        description=(
            "Raw total number of FE analyses requested (repeated designs count again, "
            "gradient evaluations included)."
        )
    )
    n_distinct_designs: int
    elapsed_s: float
    stop_reason: str
    reference_optimum: float


class SolverEntry(_Model):
    name: str
    description: str
    discrete: bool
    gradient_based: bool
    stochastic: bool
    available_in_run_optimizer: bool


class ListSolversResponse(_Model):
    solvers: list[SolverEntry]
