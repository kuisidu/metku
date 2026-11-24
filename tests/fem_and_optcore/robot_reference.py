"""Format and comparison code for stored Robot Structural Analysis reference results.

Reference files live in ``tests/fem_and_optcore/references/robot_*.json`` and are produced
by a human (see ``references/README.md``). Nothing here contains Robot numbers.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Literal

from pydantic import BaseModel, ConfigDict, Field, model_validator

from metku.framefem.interface import (
    BucklingResult,
    Displacement,
    FEMModel,
    FEMResults,
    FEMSolver,
    MemberForces,
    Reaction,
    SecondOrderOptions,
)

REFERENCE_DIR = Path(__file__).parent / "references"
_DISPLACEMENT_KINDS = dict(
    ux="linear", uy="linear", uz="linear", rx="angular", ry="angular", rz="angular"
)
_REACTION_KINDS = dict(
    fx="linear", fy="linear", fz="linear", mx="angular", my="angular", mz="angular"
)


class _Strict(BaseModel):
    model_config = ConfigDict(extra="forbid")


class RobotSource(_Strict):
    tool: str  # e.g. "Autodesk Robot Structural Analysis Professional"
    version: str
    model_file: str  # name/location of the original Robot model
    exported_on: str  # ISO date
    notes: str = ""  # analysis settings (e.g. P-Delta options, mesh), unit conversion, sign flips


class Tolerance(_Strict):
    rel: float = Field(default=1e-3, gt=0)  # relative to the largest magnitude of the category
    abs_translation: float = Field(default=1e-9, ge=0)  # [m]
    abs_rotation: float = Field(default=1e-9, ge=0)  # [rad]
    abs_force: float = Field(default=1e-3, ge=0)  # [N]
    abs_moment: float = Field(default=1e-3, ge=0)  # [N*m]


class Expected(_Strict):
    displacements: dict[int, Displacement] | None = None
    reactions: dict[int, Reaction] | None = None
    member_forces: dict[int, MemberForces] | None = None
    critical_factors: tuple[float, ...] | None = None  # buckling: ascending


class RobotReference(_Strict):
    name: str
    description: str
    source: RobotSource
    verified_by: str = Field(min_length=1)  # the human who checked the numbers against Robot
    analysis: Literal["linear", "second_order", "buckling"]
    model: FEMModel  # SI units; node/element/load ids chosen by the author (keep Robot numbers)
    load_id: int
    tolerance: Tolerance = Tolerance()
    expected: Expected

    @model_validator(mode="after")
    def _check_expected(self) -> RobotReference:
        if self.load_id not in self.model.load_ids:
            raise ValueError("load_id is not a load case/combination of the model")
        if self.analysis == "buckling":
            if not self.expected.critical_factors:
                raise ValueError("buckling references need expected.critical_factors")
        elif not (
            self.expected.displacements or self.expected.reactions or self.expected.member_forces
        ):
            raise ValueError("give at least one of displacements, reactions, member_forces")
        return self


def load_reference(path: Path) -> RobotReference:
    return RobotReference.model_validate(json.loads(path.read_text(encoding="utf-8")))


def reference_files() -> list[Path]:
    return sorted(REFERENCE_DIR.glob("robot_*.json"))


def _close(actual: float, expected: float, rel: float, abs_tol: float, scale: float) -> bool:
    return abs(actual - expected) <= max(abs_tol, rel * scale)


def compare(reference: RobotReference, solver: FEMSolver) -> None:
    """Run the reference model with ``solver`` and assert agreement with the stored values."""
    tol, exp, model = reference.tolerance, reference.expected, reference.model
    if reference.analysis == "buckling":
        out: BucklingResult = solver.buckling(
            model, reference.load_id, n_modes=len(exp.critical_factors or ())
        )
        assert exp.critical_factors is not None
        assert len(out.critical_factors) >= len(exp.critical_factors)
        for got, want in zip(out.critical_factors, exp.critical_factors, strict=False):
            assert _close(got, want, tol.rel, 0.0, abs(want)), (got, want)
        return
    if reference.analysis == "linear":
        results: FEMResults = solver.solve_linear(model, [reference.load_id])
    else:
        results = solver.solve_second_order(model, [reference.load_id], SecondOrderOptions())
    res = results[reference.load_id]
    groups = (
        (res.displacements, exp.displacements, _DISPLACEMENT_KINDS, tol.abs_translation, tol.abs_rotation),
        (res.reactions, exp.reactions, _REACTION_KINDS, tol.abs_force, tol.abs_moment),
    )  # fmt: skip
    for got_map, want_map, kinds, abs_linear, abs_angular in groups:
        if want_map is None:
            continue
        scale = {
            kind: max(
                (
                    abs(getattr(w, k))
                    for w in want_map.values()
                    for k, kk in kinds.items()
                    if kk == kind
                ),
                default=0.0,
            )
            for kind in ("linear", "angular")
        }
        abs_tol = {"linear": abs_linear, "angular": abs_angular}
        for node_id, want in want_map.items():
            for k, kind in kinds.items():
                got, want_value = getattr(got_map[node_id], k), getattr(want, k)
                assert _close(got, want_value, tol.rel, abs_tol[kind], scale[kind]), (
                    node_id,
                    k,
                    got,
                    want_value,
                )  # fmt: skip    if exp.member_forces is not None:
        scale = max(
            abs(v) for mf in exp.member_forces.values() for q in mf.model_dump().values() if q
            for v in q
        )  # fmt: skip
        for el_id, want in exp.member_forces.items():
            got_mf = res.member_forces[el_id]
            for field, want_pair in want.model_dump().items():
                if want_pair is None:
                    continue
                abs_tol = tol.abs_moment if field in ("M", "My", "T") else tol.abs_force
                for got, w in zip(getattr(got_mf, field), want_pair, strict=True):
                    assert _close(got, w, tol.rel, abs_tol, scale), (el_id, field, got, w)
