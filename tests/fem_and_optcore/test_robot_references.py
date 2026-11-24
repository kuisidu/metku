"""Robot reference results: format checks and the comparison machinery.

Stored references (``references/robot_*.json``, added by a human) are solved by the native
solver and, when available, OpenSees. No Robot numbers live in the repository yet, so the
per-file tests are skipped until the first file is added (see ``references/README.md``).
"""

import json

import pytest
from pydantic import ValidationError

from metku.framefem.interface import (
    Dof,
    Element,
    ElementKind,
    FEMModel,
    LoadCase,
    Material,
    NodalLoad,
    Node,
    Section,
    Support,
)
from metku.framefem.native import NativeSolver
from metku.framefem.opensees import OpenSeesSolver, opensees_available
from robot_reference import (
    REFERENCE_DIR,
    Expected,
    RobotReference,
    RobotSource,
    compare,
    load_reference,
    reference_files,
)

SOLVERS = [pytest.param(NativeSolver(), id="native")]
SOLVERS.append(
    pytest.param(
        OpenSeesSolver(),
        id="opensees",
        marks=pytest.mark.skipif(not opensees_available(), reason="openseespy not available"),
    )
)


def test_stored_robot_references_validate_and_agree():
    files = reference_files()
    if not files:
        pytest.skip("no Robot reference files stored yet (see references/README.md)")
    for path in files:
        reference = load_reference(path)
        for solver in (NativeSolver(), *([OpenSeesSolver()] if opensees_available() else [])):
            compare(reference, solver)


@pytest.mark.parametrize("path", reference_files(), ids=lambda p: p.name)
def test_each_stored_reference(path):
    compare(load_reference(path), NativeSolver())


def test_schema_file_is_in_sync_with_the_format():
    schema = json.loads(
        (REFERENCE_DIR / "reference_format.schema.json").read_text(encoding="utf-8")
    )
    assert schema == RobotReference.model_json_schema()


def test_template_lists_the_documented_keys():
    template = json.loads(
        (REFERENCE_DIR / "robot_template.json.example").read_text(encoding="utf-8")
    )
    fields = set(RobotReference.model_fields) | {"_comment"}
    assert set(template) == fields
    assert set(template["source"]) == set(RobotSource.model_fields)
    assert set(template["expected"]) == set(Expected.model_fields)
    with pytest.raises(ValidationError):  # the template must not load as a real reference
        RobotReference.model_validate({k: v for k, v in template.items() if k != "_comment"})


# ---- comparison machinery, exercised on a synthetic (self-generated, NOT Robot) case ----
def _cantilever():
    return FEMModel(
        nodes=(Node(id=1, x=0, y=0), Node(id=2, x=4, y=0)),
        materials=(Material(id=1, youngs_modulus=210e9),),
        sections=(Section(id=1, area=1e-2, inertia=2e-5),),
        elements=(Element(id=1, kind=ElementKind.BEAM, node_i=1, node_j=2, section=1, material=1),),
        supports=(Support(node=1, fixed=(Dof.UX, Dof.UY, Dof.RZ)),),
        load_cases=(LoadCase(id=1, nodal_loads=(NodalLoad(node=2, fy=-1e4),)),),
    )


def _synthetic_reference(perturb=1.0):
    model = _cantilever()
    res = NativeSolver().solve_linear(model)[1]
    return RobotReference(
        name="synthetic",
        description="self-consistency of the comparison code; not a Robot result",
        source=RobotSource(
            tool="none (synthetic)", version="-", model_file="-", exported_on="1970-01-01"
        ),
        verified_by="test-suite",
        analysis="linear",
        model=model,
        load_id=1,
        expected={
            "displacements": {
                k: v.model_copy(update={"uy": v.uy * perturb}) for k, v in res.displacements.items()
            },
            "reactions": res.reactions,
            "member_forces": res.member_forces,
        },
    )


@pytest.mark.parametrize("solver", SOLVERS)
def test_comparison_accepts_matching_and_rejects_deviating_results(solver):
    compare(_synthetic_reference(), solver)
    with pytest.raises(AssertionError):
        compare(_synthetic_reference(perturb=1.05), solver)


def test_reference_requires_a_human_verifier_and_some_expectation():
    good = _synthetic_reference()
    data = good.model_dump(mode="json")
    with pytest.raises(ValidationError):
        RobotReference.model_validate({**data, "verified_by": ""})
    with pytest.raises(ValidationError):
        RobotReference.model_validate({**data, "expected": {}})
    with pytest.raises(ValidationError):
        RobotReference.model_validate({**data, "load_id": 99})
    with pytest.raises(ValidationError):
        RobotReference.model_validate({**data, "analysis": "buckling"})
