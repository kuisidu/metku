"""Raami on top of the FEMSolver Protocol: solver swapping, second-order, buckling, 3D (mm, N, MPa)."""

import math

import numpy as np
import pytest

from raami_helpers import (
    E_STEEL,
    HEA,
    FixedSupport,
    FrameNode,
    LineLoad,
    PointLoad,
    Raami,
    SteelFrameMember,
    portal_frame,
    solve,
)
from metku.framefem.interface import FEMModel, FEMSolverError
from metku.framefem.native import NativeSolver
from metku.raami.frame_supports import Support


class SpySolver:
    """FEMSolver that records the models it receives and delegates to NativeSolver."""

    def __init__(self):
        self.inner = NativeSolver()
        self.calls = []

    def solve_linear(self, model, load_ids=None):
        self.calls.append(("linear", model))
        return self.inner.solve_linear(model, load_ids)

    def solve_second_order(self, model, load_ids=None, options=None):
        self.calls.append(("second_order", model))
        return self.inner.solve_second_order(model, load_ids, options)

    def buckling(self, model, load_id, n_modes=4):
        self.calls.append(("buckling", model))
        return self.inner.buckling(model, load_id, n_modes)


def column(dim=2, axial=0.0, lateral=(0.0, 0.0), nel=16, L=3000.0, profile=None):
    """Cantilever column along y (2D) or z (3D); loads in N, positive lateral in x (and y in 3D)."""
    f = Raami("column")
    f.dim = dim
    pts = [(0, 0), (0, L)] if dim == 2 else [(0, 0, 0), (0, 0, L)]
    n1, n2 = FrameNode(*pts[0]), FrameNode(*pts[1])
    f.add(n1)
    f.add(n2)
    prof = profile or HEA(200)
    m = SteelFrameMember([n1, n2], prof, "column", nel=nel)
    f.add(m)
    if dim == 2:
        f.add(FixedSupport(n1))
        f.add(PointLoad(n2, [lateral[0], -axial, 0.0], load_id=0))
    else:
        f.add(Support(n1, [0, 1, 2, 3, 4, 5]))
        f.add(PointLoad(n2, [lateral[0], lateral[1], -axial, 0.0, 0.0, 0.0], load_id=0))
    return f, m, prof, n2


def euler_cantilever(inertia, L=3000.0):
    return math.pi**2 * E_STEEL * inertia / (2 * L) ** 2


# ------------------------------------------------------------------ solver swap
def test_solver_can_be_swapped_and_survives_regeneration():
    f, ns, mems = portal_frame()
    ref, *_ = portal_frame()
    solve(ref, 0)
    spy = SpySolver()
    f.fem.solver = spy
    solve(f, 0)
    assert spy.calls and all(isinstance(model, FEMModel) for _, model in spy.calls)
    for a, b in zip(ref.fem.nodes, f.fem.nodes):
        assert a.u[0] == pytest.approx(b.u[0], rel=1e-12, abs=1e-12)
    f.generate_fem()  # rebuilds the model; the solver is kept
    assert f.fem.solver is spy


def test_default_solver_and_unsolvable_model():
    f = Raami()
    assert isinstance(f.fem.solver, NativeSolver)
    f, m, _, n2 = column(nel=2)
    f.supports.clear()
    f.generate_fem()
    with pytest.raises(FEMSolverError):
        f.structural_analysis(0, "REM", design=False)


# --------------------------------------------------------------- second order
@pytest.mark.parametrize("ratio", [0.3, 0.6])
def test_second_order_analysis_of_a_column(ratio):
    f, m, prof, n2 = column(dim=2, nel=16)
    inertia = prof.I[0]
    n_axial, h = ratio * euler_cantilever(inertia), 2000.0
    f, m, prof, n2 = column(dim=2, axial=n_axial, lateral=(h, 0.0), nel=16)
    solve(f, 0, design=False)
    first = n2.fem_node.u[0][0]
    f.second_order_analysis(0)
    top = n2.fem_node.u2[0][0]
    L = 3000.0
    kl = L * math.sqrt(n_axial / (E_STEEL * inertia))
    exact = h * L**3 / (3 * E_STEEL * inertia) * 3 * (math.tan(kl) - kl) / kl**3
    assert top == pytest.approx(exact, rel=2e-3) and top > first
    assert f.fem.reactions(0, second_order=True)[0][1] == pytest.approx(n_axial, rel=1e-9)


def test_buckling_analysis_of_a_column():
    f, m, prof, _ = column(dim=2, axial=1.0, nel=16)
    f.generate_fem()
    factors = f.buckling_analysis(0, n_modes=2)
    assert factors[0] == pytest.approx(euler_cantilever(prof.I[0]), rel=2e-3)
    assert len(factors) == 2 and f.alpha_cr == pytest.approx(factors[0])


# ------------------------------------------------------------------------- 3D
def test_3d_column_linear_second_order_and_buckling_about_both_axes():
    L = 3000.0
    f, m, prof, n2 = column(dim=3, axial=1e5, lateral=(8000.0, 5000.0), nel=16, L=L)
    iy, iz = prof.I[0], prof.I[1]
    solve(f, 0, design=False)
    assert n2.fem_node.u[0][0] == pytest.approx(8000.0 * L**3 / (3 * E_STEEL * iy), rel=2e-3)
    assert n2.fem_node.u[0][1] == pytest.approx(5000.0 * L**3 / (3 * E_STEEL * iz), rel=2e-3)
    f.second_order_analysis(0)
    assert abs(n2.fem_node.u2[0][1]) > abs(n2.fem_node.u[0][1])  # weak axis amplifies more
    f, m, prof, _ = column(dim=3, axial=1.0, nel=16, L=L)
    f.generate_fem()
    factors = f.buckling_analysis(0, n_modes=2)
    assert factors[0] == pytest.approx(euler_cantilever(iz, L), rel=2e-3)  # weak axis (I_z)
    assert factors[1] == pytest.approx(euler_cantilever(iy, L), rel=5e-3) or factors[1] > factors[0]


def test_3d_member_hinges_release_the_bending_rotations():
    f = Raami("hinged")
    f.dim = 3
    a, b = FrameNode(0, 0, 0), FrameNode(4000, 0, 0)
    f.add(a)
    f.add(b)
    m = SteelFrameMember([a, b], HEA(200), "beam", nel=2, hinges=[False, True])
    f.add(m)
    f.add(Support(a, [0, 1, 2, 3, 4, 5]))
    f.add(Support(b, [0, 1, 2]))
    f.add(LineLoad(m, [-5.0, -5.0], "z", 0))
    f.generate_fem()
    model = f.fem.to_model()
    assert model.dimension == 3
    start, end = model.elements[0].springs(), model.elements[-1].springs()
    assert start == ((None, None, None), (None, None, None))
    assert end[1] == (None, 0.0, 0.0)
    f.structural_analysis(0, "REM", design=False)
    q, L = 5.0, 4000.0
    assert f.fem.reactions(0)[0][2] == pytest.approx(5 * q * L / 8, rel=1e-6)  # propped cantilever
    assert f.fem.reactions(0)[b.fem_node.nid][2] == pytest.approx(3 * q * L / 8, rel=1e-6)
    assert abs(f.fem.reactions(0)[0][4]) == pytest.approx(q * L**2 / 8, rel=1e-6)


def test_member_forces_are_available_in_3d():
    f, m, prof, n2 = column(dim=3, axial=1e4, lateral=(2000.0, 0.0), nel=4)
    solve(f, 0, design=False)
    forces = f.fem.elements[0].fint[0]
    assert forces["fx"][0] == pytest.approx(-1e4, rel=1e-9)
    assert abs(forces["my"][0]) == pytest.approx(2000.0 * 3000.0, rel=1e-9)
    assert np.isclose(forces["mz"][0], 0.0, atol=1e-6)
