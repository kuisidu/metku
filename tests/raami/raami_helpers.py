"""Shared builders for the raami tests.

Units follow raami: mm, N, MPa (N/mm for line loads, N*mm for moments).
"""
import io
import os
import sys
from contextlib import redirect_stdout

import matplotlib

matplotlib.use("Agg")

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

# Same known-good import order as tests/characterization (circular imports in the core domain packages).
import metku.eurocodes.gen1.en1993  # noqa: E402,F401
import metku.materials  # noqa: E402,F401
import metku.sections  # noqa: E402,F401
import metku.structures  # noqa: E402,F401

import numpy as np  # noqa: E402

from metku.raami.frame_loads import LineLoad, PointLoad  # noqa: E402
from metku.raami.frame_member import SteelFrameMember  # noqa: E402
from metku.raami.frame_node import FrameNode  # noqa: E402
from metku.raami.frame_supports import (  # noqa: E402
    FixedSupport, XYHingedSupport, YHingedSupport)
from metku.raami.raami import Raami  # noqa: E402
from metku.sections.steel.ISection import HEA, IPE  # noqa: E402

E_STEEL = 210000.0  # MPa


def quiet(fn, *args, **kwargs):
    """Call fn with stdout suppressed (raami prints debugging output)."""
    with redirect_stdout(io.StringIO()):
        return fn(*args, **kwargs)


def solve(frame, load_id="ALL", design=True):
    frame.generate_fem()
    frame.structural_analysis(load_id, "REM", design)
    return frame


def simply_supported_beam(L=6000.0, q=-10.0, nel=6, profile=None, load_id=0):
    f = Raami("beam")
    n1, n2 = FrameNode(0, 0), FrameNode(L, 0)
    f.add(n1)
    f.add(n2)
    m = SteelFrameMember([n1, n2], profile or IPE(300), "beam", nel=nel)
    f.add(m)
    f.add(XYHingedSupport(n1))
    f.add(YHingedSupport(n2))
    f.add(LineLoad(m, [q, q], "y", load_id))
    return f, m


def cantilever(L=3000.0, P=-5000.0, nel=4, profile=None):
    f = Raami("cantilever")
    n1, n2 = FrameNode(0, 0), FrameNode(L, 0)
    f.add(n1)
    f.add(n2)
    m = SteelFrameMember([n1, n2], profile or IPE(200), "beam", nel=nel)
    f.add(m)
    f.add(FixedSupport(n1))
    f.add(PointLoad(n2, [0, P, 0], load_id=0))
    return f, m


def portal_frame(H=4000.0, L=8000.0, q=-20.0, col=None, beam=None, nel_col=4,
                 nel_beam=8, base="fixed"):
    f = Raami("portal")
    ns = [FrameNode(0, 0), FrameNode(0, H), FrameNode(L, H), FrameNode(L, 0)]
    for n in ns:
        f.add(n)
    col = col or HEA(240)
    beam = beam or IPE(360)
    c1 = SteelFrameMember([ns[0], ns[1]], col, "column", nel=nel_col)
    b = SteelFrameMember([ns[1], ns[2]], beam, "beam", nel=nel_beam)
    c2 = SteelFrameMember([ns[3], ns[2]], col, "column", nel=nel_col)
    for m in (c1, b, c2):
        f.add(m)
    sup = FixedSupport if base == "fixed" else XYHingedSupport
    f.add(sup(ns[0]))
    f.add(sup(ns[3]))
    f.add(LineLoad(b, [q, q], "y", 0))
    return f, ns, (c1, b, c2)


def reaction(frame, node, load_id):
    """Reaction vector (Fx, Fy, M) at a FrameNode."""
    r = frame.fem.reactions(load_id)
    return r[frame.fem.nodes.index(node.fem_node)]


def disp(node, load_id):
    return np.asarray(node.fem_node.u[load_id], dtype=float)
