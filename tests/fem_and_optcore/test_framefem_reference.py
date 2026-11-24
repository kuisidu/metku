"""Characterization + analytical-reference tests for ``metku.framefem``.

Units follow framefem conventions: N, mm, MPa (E = 210e3).  All models are
tiny and deterministic.  Sign conventions of element end forces are the ones
produced by the current code (fz = shear, my = bending moment, fx = axial).

References
----------
* Textbook beam tables (e.g. Gere & Goodno, Mechanics of Materials, App. G;
  Roark's Formulas for Stress and Strain, Table 8.1).
* Slope-deflection method for the portal frame
  (https://en.wikipedia.org/wiki/Slope_deflection_method).
* Euler buckling: P_cr = pi^2 E I / (K L)^2
  (https://en.wikipedia.org/wiki/Buckling).
"""
import numpy as np
import pytest

import metku.framefem as ff
from metku.framefem.elements.ebbeam import EBBeam, EBBeam3D
from metku.framefem.elements.eb_semi_rigid_beam import EBSemiRigidBeam
from metku.framefem.elements.rod import Rod

E = 210e3
A = 1.0e3
I = 2.0e6
L = 1000.0
P = 1000.0
Q = 2.0  # N/mm


def _new_fem(section=None):
    fem = ff.FrameFEM()
    fem.add_section(section or ff.BeamSection(A, I))
    fem.add_material(E, 0.3, 7850e-9)
    return fem


def _beam_line(ne, elem_cls=EBBeam, **kw):
    """Straight beam along x with ``ne`` elements, nodes 0..ne."""
    fem = _new_fem()
    for x in np.linspace(0.0, L, ne + 1):
        fem.add_node(x, 0.0)
    for i in range(ne):
        fem.add_element(elem_cls(fem.nodes[i], fem.nodes[i + 1],
                                 fem.sections[0], fem.materials[0], **kw))
    return fem


def _solve(fem):
    fem.add_loadcase(supp_id=1, load_id=1)
    fem.nodal_dofs()
    fem.linear_statics(lcase=1, support_method="REM")
    return fem


def _udl(fem, q=-Q):
    for el in fem.elements:
        fem.add_load(ff.LineLoad(1, el, [0, 1], [q, q], "y"))


def _uy(fem, nid):
    return fem.nodes[nid].u[1][1]


def _rz(fem, nid):
    return fem.nodes[nid].u[1][2]


# --------------------------------------------------------------------------
# Basic model-building behavior
# --------------------------------------------------------------------------
def test_model_building_counts():
    fem = _beam_line(3)
    fem.add_support(1, 0, [0, 1, 2])
    assert fem.nnodes() == 4
    assert fem.nels() == 3
    assert fem.nsupp() == 1
    fem.nodal_dofs()
    assert fem.dofs == 12  # 4 nodes * 3 dofs
    assert list(fem.nodes[2].dofs) == [6, 7, 8]


def test_element_geometry():
    fem = _beam_line(2)
    assert fem.elements[0].length() == pytest.approx(L / 2)
    assert np.allclose(fem.elements[0].direction_cosines(), [1.0, 0.0])


def test_global_stiffness_symmetric_with_rigid_body_modes():
    fem = _beam_line(2)
    fem.add_loadcase(1, 1)
    fem.nodal_dofs()
    K = fem.global_stiffness_matrix()
    assert K.shape == (9, 9)
    assert np.allclose(K, K.T)
    # 3 rigid-body modes in the plane
    assert np.linalg.matrix_rank(K, tol=1e-6 * np.abs(K).max()) == 6


def test_single_element_stiffness_entries():
    """k = EA/L axial; 12EI/L^3, 4EI/L, 2EI/L bending (Euler-Bernoulli)."""
    fem = _beam_line(1)
    fem.add_loadcase(1, 1)
    fem.nodal_dofs()
    K = fem.global_stiffness_matrix()
    assert K[0, 0] == pytest.approx(E * A / L)
    assert K[0, 3] == pytest.approx(-E * A / L)
    assert K[1, 1] == pytest.approx(12 * E * I / L**3)
    assert K[2, 2] == pytest.approx(4 * E * I / L)
    assert K[2, 5] == pytest.approx(2 * E * I / L)


# --------------------------------------------------------------------------
# Cantilever
# --------------------------------------------------------------------------
@pytest.mark.parametrize("ne", [1, 4])
def test_cantilever_tip_point_load(ne):
    """delta = P L^3/(3EI), theta = P L^2/(2EI)  (Gere, App. G, case 4)."""
    fem = _beam_line(ne)
    fem.add_support(1, 0, [0, 1, 2])
    fem.add_load(ff.PointLoad(1, fem.nodes[-1], [0, -P, 0], 1.0))
    _solve(fem)
    assert _uy(fem, ne) == pytest.approx(-P * L**3 / (3 * E * I), rel=1e-9)
    assert _rz(fem, ne) == pytest.approx(-P * L**2 / (2 * E * I), rel=1e-9)
    assert fem.nodes[ne].u[1][0] == pytest.approx(0.0, abs=1e-12)
    f0 = fem.elements[0].fint[1]
    assert abs(f0["fz"][0]) == pytest.approx(P, rel=1e-9)
    assert abs(f0["my"][0]) == pytest.approx(P * L, rel=1e-9)
    assert fem.elements[-1].fint[1]["my"][1] == pytest.approx(0.0, abs=1e-6)


def test_cantilever_uniform_load():
    """delta = q L^4/(8EI)  (Gere, App. G, case 1)."""
    fem = _beam_line(4)
    fem.add_support(1, 0, [0, 1, 2])
    _udl(fem)
    _solve(fem)
    assert _uy(fem, 4) == pytest.approx(-Q * L**4 / (8 * E * I), rel=1e-9)
    assert _rz(fem, 4) == pytest.approx(-Q * L**3 / (6 * E * I), rel=1e-9)
    f0 = fem.elements[0].fint[1]
    assert abs(f0["my"][0]) == pytest.approx(Q * L**2 / 2, rel=1e-9)
    assert abs(f0["fz"][0]) == pytest.approx(Q * L, rel=1e-9)


def test_cantilever_axial_load():
    """delta = N L/(EA)."""
    fem = _beam_line(2)
    fem.add_support(1, 0, [0, 1, 2])
    fem.add_load(ff.PointLoad(1, fem.nodes[-1], [P, 0, 0], 1.0))
    _solve(fem)
    assert fem.nodes[2].u[1][0] == pytest.approx(P * L / (E * A), rel=1e-9)
    assert abs(fem.elements[0].fint[1]["fx"][0]) == pytest.approx(P, rel=1e-9)


def test_cantilever_end_moment():
    """delta = M L^2/(2EI), theta = M L/(EI)."""
    M = 1.0e5
    fem = _beam_line(2)
    fem.add_support(1, 0, [0, 1, 2])
    fem.add_load(ff.PointLoad(1, fem.nodes[-1], [0, 0, M], 1.0))
    _solve(fem)
    assert _uy(fem, 2) == pytest.approx(M * L**2 / (2 * E * I), rel=1e-9)
    assert _rz(fem, 2) == pytest.approx(M * L / (E * I), rel=1e-9)


# --------------------------------------------------------------------------
# Simply supported beam
# --------------------------------------------------------------------------
def test_simply_supported_uniform_load():
    """delta_mid = 5 q L^4/(384 EI), R = qL/2, Mmax = qL^2/8."""
    fem = _beam_line(4)
    fem.add_support(1, 0, [0, 1])
    fem.add_support(1, 4, [1])
    _udl(fem)
    _solve(fem)
    assert _uy(fem, 2) == pytest.approx(-5 * Q * L**4 / (384 * E * I), rel=1e-9)
    assert _rz(fem, 0) == pytest.approx(-Q * L**3 / (24 * E * I), rel=1e-9)
    assert abs(fem.elements[0].fint[1]["fz"][0]) == pytest.approx(Q * L / 2, rel=1e-9)
    assert abs(fem.elements[-1].fint[1]["fz"][1]) == pytest.approx(Q * L / 2, rel=1e-9)
    assert abs(fem.elements[1].fint[1]["my"][1]) == pytest.approx(Q * L**2 / 8, rel=1e-9)
    assert fem.elements[0].fint[1]["my"][0] == pytest.approx(0.0, abs=1e-5)


def test_simply_supported_midspan_point_load():
    """delta = P L^3/(48EI), R = P/2, M = P L/4 (Gere, App. G, case 4)."""
    fem = _beam_line(2)
    fem.add_support(1, 0, [0, 1])
    fem.add_support(1, 2, [1])
    fem.add_load(ff.PointLoad(1, fem.nodes[1], [0, -P, 0], 1.0))
    _solve(fem)
    assert _uy(fem, 1) == pytest.approx(-P * L**3 / (48 * E * I), rel=1e-9)
    assert abs(fem.elements[0].fint[1]["fz"][0]) == pytest.approx(P / 2, rel=1e-9)
    assert abs(fem.elements[0].fint[1]["my"][1]) == pytest.approx(P * L / 4, rel=1e-9)


def test_simply_supported_point_plus_line_load_reactions():
    """Statics: P at L/4 plus q over the span."""
    fem = _beam_line(4)
    fem.add_support(1, 0, [0, 1])
    fem.add_support(1, 4, [1])
    fem.add_load(ff.PointLoad(1, fem.nodes[1], [0, -P, 0], 1.0))
    _udl(fem)
    _solve(fem)
    r_left = abs(fem.elements[0].fint[1]["fz"][0])
    r_right = abs(fem.elements[-1].fint[1]["fz"][1])
    assert r_left == pytest.approx(0.75 * P + Q * L / 2, rel=1e-9)
    assert r_right == pytest.approx(0.25 * P + Q * L / 2, rel=1e-9)
    assert r_left + r_right == pytest.approx(P + Q * L, rel=1e-9)


# --------------------------------------------------------------------------
# Fixed-fixed beam
# --------------------------------------------------------------------------
def test_fixed_fixed_uniform_load():
    """M_end = qL^2/12, delta_mid = qL^4/(384EI), M_mid = qL^2/24."""
    fem = _beam_line(4)
    fem.add_support(1, 0, [0, 1, 2])
    fem.add_support(1, 4, [0, 1, 2])
    _udl(fem)
    _solve(fem)
    assert _uy(fem, 2) == pytest.approx(-Q * L**4 / (384 * E * I), rel=1e-9)
    assert abs(fem.elements[0].fint[1]["my"][0]) == pytest.approx(Q * L**2 / 12, rel=1e-9)
    assert abs(fem.elements[-1].fint[1]["my"][1]) == pytest.approx(Q * L**2 / 12, rel=1e-9)
    assert abs(fem.elements[1].fint[1]["my"][1]) == pytest.approx(Q * L**2 / 24, rel=1e-9)


def test_fixed_fixed_midspan_point_load():
    """M_end = P L/8, delta = P L^3/(192 EI)."""
    fem = _beam_line(2)
    fem.add_support(1, 0, [0, 1, 2])
    fem.add_support(1, 2, [0, 1, 2])
    fem.add_load(ff.PointLoad(1, fem.nodes[1], [0, -P, 0], 1.0))
    _solve(fem)
    assert _uy(fem, 1) == pytest.approx(-P * L**3 / (192 * E * I), rel=1e-9)
    assert abs(fem.elements[0].fint[1]["my"][0]) == pytest.approx(P * L / 8, rel=1e-9)


def test_single_element_fixed_end_moments_triangular_load():
    """Fixed-end moments of a load rising 0 -> q: qL^2/30 and qL^2/20."""
    q = 3.0
    fem = _beam_line(1)
    fem.add_support(1, 0, [0, 1, 2])
    fem.add_support(1, 1, [0, 1, 2])
    fem.add_load(ff.LineLoad(1, fem.elements[0], [0, 1], [0.0, -q], "y"))
    _solve(fem)
    m = np.abs(fem.elements[0].fint[1]["my"])
    assert m[0] == pytest.approx(q * L**2 / 30, rel=1e-6)
    assert m[1] == pytest.approx(q * L**2 / 20, rel=1e-6)


def test_load_factor_scaling_is_linear():
    def tip(f):
        fem = _beam_line(2)
        fem.add_support(1, 0, [0, 1, 2])
        fem.add_load(ff.PointLoad(1, fem.nodes[-1], [0, -P, 0], f))
        _solve(fem)
        return _uy(fem, 2)

    assert tip(2.0) == pytest.approx(2 * tip(1.0), rel=1e-12)


# --------------------------------------------------------------------------
# Portal frame
# --------------------------------------------------------------------------
def _portal(H=L, span=L):
    fem = _new_fem()
    for xy in [(0, 0), (0, H), (span, H), (span, 0)]:
        fem.add_node(*xy)
    for i in range(3):
        fem.add_element(EBBeam(fem.nodes[i], fem.nodes[i + 1],
                               fem.sections[0], fem.materials[0]))
    fem.add_support(1, 0, [0, 1, 2])
    fem.add_support(1, 3, [0, 1, 2])
    return fem


def test_portal_frame_sway_slope_deflection():
    """Fixed-base portal (equal EI, H = L), horizontal load P at the eaves.

    Slope-deflection method, antisymmetric mode: delta = 0.14172 mm.  The FEM
    includes axial deformation, hence a 2-3 % tolerance.
    """
    H = span = L
    fem = _portal()
    fem.add_load(ff.PointLoad(1, fem.nodes[1], [P, 0, 0], 1.0))
    _solve(fem)
    a = 4 * E * I / H + 6 * E * I / span
    b = 6 * E * I / H**2
    theta = -b / a
    k_per_delta = 6 * E * I / H**2 * theta + 12 * E * I / H**3
    delta = P / (2 * k_per_delta)
    assert delta == pytest.approx(0.14172, rel=1e-4)
    assert fem.nodes[2].u[1][0] == pytest.approx(delta, rel=0.02)
    assert fem.nodes[1].u[1][0] == pytest.approx(delta, rel=0.03)


def test_portal_frame_global_equilibrium():
    fem = _portal()
    fem.add_load(ff.PointLoad(1, fem.nodes[1], [P, 0, 0], 1.0))
    fem.add_load(ff.LineLoad(1, fem.elements[1], [0, 1], [-Q, -Q], "y"))
    _solve(fem)
    left, right = fem.elements[0].fint[1], fem.elements[2].fint[1]
    assert abs(left["fz"][0]) + abs(right["fz"][1]) == pytest.approx(P, rel=1e-6)
    assert abs(left["fx"][0]) + abs(right["fx"][1]) == pytest.approx(Q * L, rel=1e-6)


def test_portal_frame_symmetric_gravity_load():
    """Symmetric load: no sway, equal vertical reactions qL/2."""
    fem = _portal()
    fem.add_load(ff.LineLoad(1, fem.elements[1], [0, 1], [-Q, -Q], "y"))
    _solve(fem)
    assert abs(fem.nodes[1].u[1][0] + fem.nodes[2].u[1][0]) < 1e-9
    assert abs(fem.elements[0].fint[1]["fx"][0]) == pytest.approx(Q * L / 2, rel=1e-6)


# --------------------------------------------------------------------------
# Rod / truss
# --------------------------------------------------------------------------
def _two_bar_truss():
    fem = _new_fem(ff.Section(A))
    fem.add_node(0, 0)
    fem.add_node(L, 0)
    fem.add_node(L / 2, L / 2)
    for i in (0, 1):
        fem.add_element(Rod(fem.nodes[i], fem.nodes[2],
                            fem.sections[0], fem.materials[0]))
    return fem


def test_two_bar_truss():
    """Symmetric two-bar truss, apex load P: N = P/(2 sin a),
    v = N l/(E A sin a)."""
    fem = _two_bar_truss()
    fem.add_support(1, 0, [0, 1])
    fem.add_support(1, 1, [0, 1])
    fem.add_load(ff.PointLoad(1, fem.nodes[2], [0, -P, 0], 1.0))
    _solve(fem)
    alpha = np.pi / 4
    length = L / 2 / np.cos(alpha)
    N = P / (2 * np.sin(alpha))
    v = N * length / (E * A * np.sin(alpha))
    assert _uy(fem, 2) == pytest.approx(-v, rel=1e-5)
    assert fem.nodes[2].u[1][0] == pytest.approx(0.0, abs=1e-12)
    for el in fem.elements:
        assert el.fint[1]["fx"][0] == pytest.approx(-N, rel=1e-5)  # compression


def test_rod_has_no_rotational_dofs():
    fem = _two_bar_truss()
    fem.nodal_dofs()
    assert fem.nodes[2].dofs[2] == -1
    assert fem.dofs == 6  # 3 nodes * 2 translations


# --------------------------------------------------------------------------
# Linear buckling
# --------------------------------------------------------------------------
def test_linear_buckling_cantilever_column():
    """Euler: P_cr = pi^2 E I/(4 L^2) for a cantilever column (K = 2)."""
    fem = _new_fem()
    ne = 8
    for y in np.linspace(0, L, ne + 1):
        fem.add_node(0, y)
    for i in range(ne):
        fem.add_element(EBBeam(fem.nodes[i], fem.nodes[i + 1],
                               fem.sections[0], fem.materials[0]))
    fem.add_support(1, 0, [0, 1, 2])
    fem.add_load(ff.PointLoad(1, fem.nodes[-1], [0, -1.0, 0], 1.0))
    _solve(fem)
    res = fem.linear_buckling(lcase=1, k=2)
    p_cr = np.pi**2 * E * I / (4 * L**2)
    assert res[0][0] == pytest.approx(p_cr, rel=1e-3)
    assert res[0][1] > res[0][0]


# --------------------------------------------------------------------------
# Former defects (fixed) and interface checks
# --------------------------------------------------------------------------
def test_default_support_method_zero_works():
    fem = _beam_line(2)
    fem.add_support(1, 0, [0, 1, 2])
    fem.add_load(ff.PointLoad(1, fem.nodes[-1], [0, -P, 0], 1.0))
    fem.add_loadcase(1, 1)
    fem.nodal_dofs()
    fem.linear_statics(lcase=1)
    assert _uy(fem, 2) == pytest.approx(-P * L**3 / (3 * E * I), rel=1e-9)


def test_semi_rigid_cantilever_root_spring():
    """Rotational spring k at the root: delta = P L^3/(3EI) + P L^2/k."""
    k = 1.0e9
    fem = _beam_line(1, EBSemiRigidBeam, rot_stiff=[k, np.inf])
    fem.add_support(1, 0, [0, 1, 2])
    fem.add_load(ff.PointLoad(1, fem.nodes[1], [0, -P, 0], 1.0))
    _solve(fem)
    expected = -(P * L**3 / (3 * E * I) + P * L**2 / k)
    assert _uy(fem, 1) == pytest.approx(expected, rel=1e-6)


def test_semi_rigid_beam_line_load():
    fem = _beam_line(1, EBSemiRigidBeam, rot_stiff=[np.inf, np.inf])
    fem.add_support(1, 0, [0, 1, 2])
    fem.add_support(1, 1, [0, 1, 2])
    fem.add_load(ff.LineLoad(1, fem.elements[0], [0, 1], [-Q, -Q], "y"))
    _solve(fem)
    assert abs(fem.elements[0].fint[1]["my"][0]) == pytest.approx(Q * L**2 / 12, rel=1e-6)


def test_3d_beam_construction_default_reference_node():
    fem = ff.FrameFEM()
    n1 = fem.add_node(0, 0, 0)
    n2 = fem.add_node(L, 0, 0)
    fem.add_section(ff.BeamSection(A, I, I, 2 * I))
    fem.add_material(E, 0.3, 7850e-9)
    EBBeam3D(n1, n2, fem.sections[0], fem.materials[0])


def test_fem_solver_protocol_and_results():
    from metku.framefem import FEMSolver
    fem = _beam_line(2)
    assert isinstance(fem, FEMSolver)
    fem.add_support(1, 0, [0, 1, 2])
    fem.add_load(ff.PointLoad(1, fem.nodes[-1], [0, -P, 0], 1.0))
    fem.add_loadcase(1, 1)
    fem.nodal_dofs()
    fem.linear_statics(lcase=1)
    res = fem.results(1)
    assert res.displacements[2][1] == pytest.approx(-P * L**3 / (3 * E * I), rel=1e-9)
    assert res.reactions[0][1] == pytest.approx(P, rel=1e-9)
    assert res.reactions[0][2] == pytest.approx(P * L, rel=1e-9)
    assert abs(res.member_forces[0].M[0]) == pytest.approx(P * L, rel=1e-9)


@pytest.mark.parametrize("method", ["ZERO", "zero", "REM", ff.SupportMethod.REM])
def test_support_method_accepts_legacy_strings(method):
    fem = _beam_line(2)
    fem.add_support(1, 0, [0, 1, 2])
    fem.add_load(ff.PointLoad(1, fem.nodes[-1], [0, -P, 0], 1.0))
    fem.add_loadcase(1, 1)
    fem.nodal_dofs()
    fem.linear_statics(lcase=1, support_method=method)
    assert _uy(fem, 2) == pytest.approx(-P * L**3 / (3 * E * I), rel=1e-9)


def test_invalid_support_method_rejected():
    fem = _beam_line(1)
    with pytest.raises(ValueError):
        fem.linear_statics(support_method="bogus")
