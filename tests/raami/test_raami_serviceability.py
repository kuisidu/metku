"""SLS checks (frame2d ``print_info`` limits ported): beam deflection L/300, column drift H/150.

Deflection is measured relative to the chord between the member ends, drift is the relative
transverse displacement of the member ends (both dimension-agnostic).
"""
import numpy as np
import pytest

from raami_helpers import (E_STEEL, IPE, FixedSupport, FrameNode, LineLoad, PointLoad, Raami,
                           SteelFrameMember, XYHingedSupport, YHingedSupport, portal_frame,
                           simply_supported_beam, solve)


def test_beam_deflection_matches_beam_theory_and_limit():
    L, q = 6000.0, -10.0
    f, m = simply_supported_beam(L=L, q=q, nel=6, profile=IPE(300))
    solve(f)
    rec = f.serviceability_check(0)[0]
    exact = 5 * abs(q) * L**4 / (384 * E_STEEL * IPE(300).Iy)
    assert rec["member"] is m
    assert rec["kind"] == "deflection"
    assert rec["value"] == pytest.approx(exact, rel=1e-9)
    assert rec["limit"] == pytest.approx(L / 300)
    assert rec["utilization"] == pytest.approx(exact / (L / 300))
    assert rec["ok"] == (exact <= L / 300)


def test_custom_limit_changes_verdict():
    f, _ = simply_supported_beam(L=6000.0, q=-10.0, nel=6, profile=IPE(300))
    solve(f)
    strict = f.serviceability_check(0, beam_limit=2000)[0]
    loose = f.serviceability_check(0, beam_limit=50)[0]
    assert strict["ok"] is False and loose["ok"] is True


def test_cantilever_deflection_relative_to_chord():
    """Deviation from the end-to-end chord, evaluated at the (exact) nodal deflections."""
    L, P = 3000.0, -5000.0
    f = Raami("c")
    n1, n2 = FrameNode(0, 0), FrameNode(L, 0)
    f.add(n1)
    f.add(n2)
    m = SteelFrameMember([n1, n2], IPE(200), "beam", nel=4)
    f.add(m)
    f.add(FixedSupport(n1))
    f.add(PointLoad(n2, [0, P, 0], load_id=0))
    solve(f)
    rec = f.serviceability_check(0)[0]
    EI = E_STEEL * IPE(200).Iy
    x = np.linspace(0, L, 5)
    w = abs(P) / (6 * EI) * (3 * L * x**2 - x**3)
    assert rec["value"] == pytest.approx(np.max(np.abs(w - w[-1] * x / L)), rel=1e-9)


def test_column_drift_of_portal_frame():
    f, ns, (c1, b, c2) = portal_frame(H=4000.0, L=8000.0, q=-20.0)
    f.add(PointLoad(ns[1], [20000.0, 0, 0], load_id=0))
    solve(f)
    recs = {id(r["member"]): r for r in f.serviceability_check(0)}
    r1 = recs[id(c1)]
    assert r1["kind"] == "drift"
    assert r1["limit"] == pytest.approx(4000.0 / 150)
    drift = abs(c1.fem_nodes[-1].u[0][0] - c1.fem_nodes[0].u[0][0])
    assert r1["value"] == pytest.approx(drift, rel=1e-9)
    assert recs[id(b)]["kind"] == "deflection"


def test_report_lists_every_member(capsys):
    f, ns, _ = portal_frame()
    solve(f)
    f.print_serviceability(0)
    out = capsys.readouterr().out
    assert out.count("\n") >= 5 and "L/300" in out and "H/150" in out
