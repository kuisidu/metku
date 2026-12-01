"""Characterization (pinned current behaviour) of the Raami truss classes.

Covers SimpleTruss (+ examples), PlaneTruss/SlopedTruss, VierendeelTruss and PortalTruss:
topology/node/member counts, geometry and deterministic FEM solutions.
"""

import numpy as np
import pytest

from raami_helpers import PointLoad, XYHingedSupport, quiet, reaction
from metku.raami.raami_plane_truss import (
    BottomChord,
    PlaneTruss,
    SlopedTruss,
    TopChord,
    TrussBrace,
    TubularKGapJoint,
    TubularYJoint,
)
from metku.raami.raami_portal_truss import PortalTruss
from metku.raami.raami_simple_truss import (
    SimpleTruss,
    SimpleTrussMember,
    SimpleTrussSteelMember,
    ten_bar_truss,
    three_bar_truss,
)
from metku.raami.raami_vierendeel import VierendeelTruss
from metku.sections.steel.RHS import RHS, SHS

# The pinned values come from the legacy FEM, which rounded element lengths to 3 decimals;
# the FEMSolver-based results are exact and differ from them by up to ~2e-6.
FEM_RTOL = 1e-5


# ----------------------------------------------------------- simple truss ----
class TestSimpleTruss:
    def test_three_bar_truss(self):
        t = three_bar_truss()
        assert (len(t.nodes), len(t.members), len(t.supports)) == (4, 3, 3)
        assert all(type(m) is SimpleTrussMember for m in t.members.values())
        assert all(m.mtype == "bar" for m in t.members.values())
        np.testing.assert_allclose(
            t.fem.nodes[0].u[0], [1.3440030257, 0.7200847227, 0.0], rtol=FEM_RTOL
        )
        N = [m.nodal_forces[0]["N"][0] for m in t.members.values()]
        np.testing.assert_allclose(
            N, [35430.06186354118, -81782.06004090472, -86541.53841618473], rtol=FEM_RTOL
        )
        # rods carry constant axial force along the member
        assert t.members[0].nodal_forces[0]["N"][0] == pytest.approx(
            t.members[0].nodal_forces[0]["N"][1]
        )

    def test_three_bar_truss_steel_members_give_same_forces(self):
        t = three_bar_truss(truss_type="steel")
        assert all(type(m) is SimpleTrussSteelMember for m in t.members.values())
        N = [m.nodal_forces[0]["N"][0] for m in t.members.values()]
        np.testing.assert_allclose(
            N, [35430.06186354118, -81782.06004090472, -86541.53841618473], rtol=FEM_RTOL
        )

    def test_three_bar_truss_two_load_cases(self):
        t = three_bar_truss(nlc=2)
        assert sorted(t.load_cases) == [2, 3]
        np.testing.assert_allclose(
            t.fem.nodes[0].u[2], [1.2299950902, 0.1140079355, 0.0], rtol=FEM_RTOL
        )
        np.testing.assert_allclose(
            t.fem.nodes[0].u[3], [0.1140079355, 0.6060767871, 0.0], rtol=FEM_RTOL
        )
        # linear superposition of the two load cases equals the single combined case
        np.testing.assert_allclose(
            t.fem.nodes[0].u[2] + t.fem.nodes[0].u[3],
            [1.3440030257, 0.7200847227, 0.0],
            rtol=FEM_RTOL,
            atol=1e-12,
        )

    def _ten_bar(self):
        L, F = 3000.0, 200e3
        nodes = [[2 * L, L], [2 * L, 0], [L, L], [L, 0], [0, 0], [0, L]]
        mems = [[4, 2], [2, 0], [5, 3], [3, 1], [2, 3], [0, 1], [4, 3], [5, 2], [2, 1], [3, 0]]
        t = SimpleTruss(nodes, mems, [RHS(50, 50, 3) for _ in range(10)])
        t.add(PointLoad(t.nodes[1], [0, -F, 0]))
        t.add(PointLoad(t.nodes[3], [0, -F, 0]))
        t.add(XYHingedSupport(t.nodes[4]))
        t.add(XYHingedSupport(t.nodes[5]))
        t.generate_fem()
        t.calculate(support_method="REM", design=False)
        return t

    def test_ten_bar_truss_solution(self):
        t = self._ten_bar()
        assert (len(t.nodes), len(t.members)) == (6, 10)
        U = [n.u[0].tolist() for n in t.fem.nodes]
        np.testing.assert_allclose(
            U[0], [12.440807555514638, -55.69299502137467, 0.0], rtol=FEM_RTOL
        )
        np.testing.assert_allclose(
            U[1], [-13.973960755395128, -57.8127608152753, 0.0], rtol=FEM_RTOL
        )
        np.testing.assert_allclose(
            U[2], [10.32104176161401, -24.57090995155006, 0.0], rtol=FEM_RTOL
        )
        np.testing.assert_allclose(
            U[3], [-10.810772887113796, -26.445810182700793, 0.0], rtol=FEM_RTOL
        )
        np.testing.assert_allclose(U[4] + U[5], [0] * 6, atol=1e-9)
        N = [m.nodal_forces[0]["N"][0] for m in t.members.values()]
        np.testing.assert_allclose(
            N,
            [
                -269732.9372805734,
                80249.26696120694,
                295952.5293860925,
                -119750.73303879323,
                70979.24195596161,
                80249.26696120687,
                -409270.02500524494,
                390729.9749947545,
                169353.12325681277,
                -113489.61007652058,
            ],
            rtol=FEM_RTOL,
        )

    def test_ten_bar_truss_example_function(self):
        ten_bar_truss()

    def test_simple_truss_member_type_selection(self):
        t = SimpleTruss([[0, 0], [1000, 0]], [[0, 1]], [RHS(50, 50, 3)], truss_type="steel")
        assert type(t.members[0]) is SimpleTrussSteelMember
        t = SimpleTruss([[0, 0], [1000, 0]], [[0, 1]], [RHS(50, 50, 3)])
        assert type(t.members[0]) is SimpleTrussMember
        assert t.members[0].frame is t and t.members[0].mem_id == 0
        assert t.__name__ == "Raami Truss"


# ------------------------------------------------------------ plane truss ----
class TestPlaneTrussGeometry:
    def test_plane_truss_defaults(self):
        t = PlaneTruss()
        assert (t.span, t.Hleft, t.Hmid, t.Hright) == (10000, 1000, 1500, 1000)
        assert t.origin == (0, 0)
        assert set(t.member_groups) == {"top_chord", "bottom_chord"}
        assert t.braces_as_beams is False
        assert len(t.members) == 0

    @pytest.mark.parametrize(
        "kwargs",
        [dict(left_height=2000, mid_height=1500), dict(right_height=2000, mid_height=1500)],
    )
    def test_plane_truss_rejects_mid_height_below_ends(self, kwargs):
        with pytest.raises(ValueError, match="cannot be smaller than height"):
            PlaneTruss(**kwargs)

    def test_sloped_truss_dimensions(self):
        t = SlopedTruss(h2=2000, h1=1500, dx1=1000, dx2=1000)
        assert (t.span, t.Hleft, t.Hmid, t.Hright) == (20000, 1500, 2000, 1500)

    @pytest.mark.parametrize(
        "topology,ndiv,kwargs,counts",
        [
            # nodes, members, top chord, bottom chord, braces, top nodes, bottom nodes
            ("K", 4, {}, (17, 31, 8, 7, 16, 9, 8)),
            ("N", 4, {}, (16, 29, 8, 6, 15, 9, 7)),
            ("KT", 3, {}, (19, 35, 12, 5, 18, 13, 6)),
            ("K", 4, dict(first_diagonal_up=True, edge_verticals=False), (17, 31, 8, 7, 16, 9, 8)),
        ],
    )
    def test_topology_counts(self, topology, ndiv, kwargs, counts):
        t = SlopedTruss(h2=2000, h1=1500, dx1=1000, dx2=1000)
        t.generate_topology(topology, ndiv, **kwargs)
        got = (
            len(t.nodes),
            len(t.members),
            len(t.top_chord),
            len(t.bottom_chord),
            len(t.braces),
            len(t.top_nodes),
            len(t.bottom_nodes),
        )
        assert got == counts
        assert len(t.members) == len(t.top_chord) + len(t.bottom_chord) + len(t.braces)

    def test_k_truss_members_and_geometry(self):
        t = SlopedTruss(h2=2000, h1=1500, dx1=1000, dx2=1000)
        t.generate_topology("K", 4)
        assert list(t.members)[:3] == ["TC0", "TC1", "TC2"] and list(t.members)[-1] == "B30"
        assert isinstance(t.members["TC0"], TopChord)
        assert isinstance(t.members["BC8"], BottomChord)
        assert isinstance(t.members["B15"], TrussBrace)
        assert [m.mtype for m in (t.members["TC0"], t.members["BC8"], t.members["B15"])] == [
            "top_chord",
            "bottom_chord",
            "brace",
        ]
        assert list(t.members["TC0"].lcr) == [0.9, 1.0] and list(t.members["B15"].lcr) == [1.0, 1.0]
        assert [
            repr(m.cross_section) for m in (t.members["TC0"], t.members["BC8"], t.members["B15"])
        ] == ["RHS 160X160X5.0", "RHS 140X140X5.0", "RHS 90X90X5.0"]
        np.testing.assert_allclose(t.top_nodes[1].coords, [2285.7142857142853, 114.28571428571426])
        np.testing.assert_allclose(t.bottom_nodes[0].coords, [1000.0, -1500.0])
        assert t.height_of_slope_left() == pytest.approx(500.0)
        # top chord ends are at the span ends; ridge node is at midspan
        assert t.top_nodes[0].x == 0 and t.top_nodes[-1].x == pytest.approx(20000)
        assert t.top_nodes[4].x == pytest.approx(10000) and t.top_nodes[4].y == pytest.approx(500.0)
        assert t.weight() == pytest.approx(1290.7819526996022, rel=1e-9)
        W = t.weight_detailed()
        np.testing.assert_allclose(
            W, [477.187621939888, 372.4130281464178, 441.1813026132963], rtol=1e-9
        )
        assert sum(W) == pytest.approx(t.weight(), rel=1e-12)

    def test_truss_symmetry_detection(self):
        t = SlopedTruss(h2=2000, h1=1500, dx1=1000, dx2=1000)
        t.generate_topology("K", 4)
        t.symmetry()
        assert t.top_nodes[0].symmetry_node is t.top_nodes[-1]
        assert t.top_nodes[4].symmetry_node is None
        assert t.members["TC0"].symmetry_pair is t.members["TC7"]
        assert sum(1 for m in t.members.values() if m.symmetry_pair is not None) == 30

    def test_joint_generation(self):
        t = SlopedTruss(h2=2000, h1=1500, dx1=1000, dx2=1000)
        t.generate_topology("K", 4)
        t.generate_supports()
        t.generate_joints()
        assert len(t.joints) == 17
        assert len(t.supports) == 2
        assert {type(j).__name__ for j in t.joints.values()} == {
            "TubularYJoint",
            "TubularKGapJoint",
        }
        assert all(isinstance(j, (TubularYJoint, TubularKGapJoint)) for j in t.joints.values())

    def test_uniform_load_generation(self):
        t = SlopedTruss(h2=2000, h1=1500, dx1=1000, dx2=1000)
        t.generate_topology("K", 4)
        t.generate_uniform_load(q=-25)
        assert len(t.loads) == len(t.top_chord) == 8
        assert all(np.allclose(l.values, [-25, -25]) for l in t.loads.values())
        assert set(l.direction for l in t.loads.values()) == {"y"}

    def test_cost_pinned(self):
        t = SlopedTruss(h2=2000, h1=1500, dx1=1000, dx2=1000)
        t.generate_topology("K", 4)
        t.generate_supports()
        t.generate_joints()
        t.generate_uniform_load(q=-25)
        t.generate_fem(model="no_eccentricity")
        t.structural_analysis(t.load_ids[0], "REM")
        total = quiet(t.cost)
        assert total == pytest.approx(1713.7349772086707, rel=1e-8)
        assert t.costs["material"] == pytest.approx(1290.781952699602, rel=1e-9)
        assert t.costs["welding"] == pytest.approx(168.6353183206145, rel=1e-8)
        assert t.costs["sawing"] == pytest.approx(154.34632999002815, rel=1e-8)


def _k_truss(model):
    t = SlopedTruss(h2=2000, h1=1500, dx1=1000, dx2=1000)
    t.generate_topology("K", 4)
    t.generate_supports()
    t.generate_joints()
    t.generate_uniform_load(q=-25)
    t.generate_fem(model=model)
    t.structural_analysis(t.load_ids[0], "REM")
    return t


class TestPlaneTrussFEM:
    def test_no_eccentricity_model(self):
        t = _k_truss("no_eccentricity")
        assert (len(t.fem.nodes), len(t.fem.elements)) == (62, 76)
        assert max(abs(n.u[0][1]) for n in t.fem.nodes) == pytest.approx(
            59.1149554488519, rel=FEM_RTOL
        )
        r = t.fem.reactions(0)
        assert sorted(r) == [0, 8]
        np.testing.assert_allclose(r[0], [0, 250312.4098626259, 0], atol=1e-3, rtol=FEM_RTOL)
        np.testing.assert_allclose(r[8], [0, 250312.4098626259, 0], atol=1e-3, rtol=FEM_RTOL)
        u = {k: m.utilization[0] for k, m in t.members.items()}
        assert u["TC0"] == pytest.approx(0.310683, abs=1e-6)
        assert u["TC3"] == pytest.approx(0.860026, abs=1e-6)
        assert u["TC4"] == pytest.approx(0.860026, abs=1e-6)
        assert u["BC8"] == pytest.approx(0.343126, abs=1e-6)
        assert u["BC11"] == pytest.approx(0.673972, abs=1e-6)
        assert max(u.values()) < 1.0

    def test_chord_members_are_split_into_elements(self):
        t = _k_truss("no_eccentricity")
        assert all(len(t.members[f"TC{i}"].fem_elements) >= 1 for i in range(8))
        assert sum(len(m.fem_elements) for m in t.members.values()) >= 31

    def test_en1993_eccentricity_model(self):
        t = _k_truss("en1993")
        assert (len(t.fem.nodes), len(t.fem.elements)) == (77, 91)
        assert max(abs(n.u[0][1]) for n in t.fem.nodes) == pytest.approx(
            59.97517991551249, rel=FEM_RTOL
        )
        r = t.fem.reactions(0)
        np.testing.assert_allclose(r[0][1] + r[15][1], 500624.819, rtol=1e-6)
        gaps = [j.gap for j in t.joints.values() if isinstance(j, TubularKGapJoint)]
        assert gaps[:4] == pytest.approx([69.97, 59.8637, 50.9813, 43.1135], abs=1e-4)

    @pytest.mark.parametrize("model", ["no_eccentricity", "en1993"])
    def test_design_joints(self, model):
        # B5: chord shear in the gap now comes from the continuous chord when no gap element exists.
        # Values are regression pins of current behaviour, not verified against the standard.
        t = _k_truss(model)
        quiet(t.design_joints, t.load_ids[0])
        u = [float(np.max(j.utilization[t.load_ids[0]])) for j in t.joints.values()]
        assert len(u) == 17 and all(x > 0 for x in u)
        assert u[0] == pytest.approx(u[8], rel=1e-6)  # symmetric truss, symmetric load
        assert u[0] == pytest.approx({"no_eccentricity": 2.851, "en1993": 2.860}[model], abs=2e-3)

    def test_no_eccentricity_model_has_no_gap_elements(self):
        t = _k_truss("no_eccentricity")
        assert t.joints[1].fem_elements["gap"] is None


# -------------------------------------------------------------- Vierendeel ----
class TestVierendeel:
    def make(self, nel=2):
        t = VierendeelTruss(span=8000, height=1000, panels=4)
        quiet(t.generate_topology, nel_chord=nel, nel_brace=nel)
        return t

    def test_topology_and_geometry(self):
        t = self.make()
        assert (
            len(t.nodes),
            len(t.members),
            len(t.top_chord),
            len(t.bottom_chord),
            len(t.braces),
        ) == (10, 13, 4, 4, 5)
        assert list(t.members) == [
            "TC0",
            "TC1",
            "TC2",
            "TC3",
            "BC4",
            "BC5",
            "BC6",
            "BC7",
            "B8",
            "B9",
            "B10",
            "B11",
            "B12",
        ]
        np.testing.assert_allclose(
            [(n.x, n.y) for n in t.top_nodes],
            [(0, 1000), (2000, 1000), (4000, 1000), (6000, 1000), (8000, 1000)],
        )
        np.testing.assert_allclose(
            [(n.x, n.y) for n in t.bottom_nodes],
            [(0, 0), (2000, 0), (4000, 0), (6000, 0), (8000, 0)],
        )
        # all braces are verticals modelled as beam elements
        assert t.braces_as_beams is True
        assert all(m.mtype == "beam" for m in t.braces.values())
        assert all(m.length() == pytest.approx(1000) for m in t.braces.values())
        assert t.weight() == pytest.approx(420.3518661708209, rel=1e-9)

    def test_default_panel_count_in_constructor(self):
        t = VierendeelTruss()
        assert (t.span, t.Hleft, t.Hmid, t.Hright, t._npanels) == (10000, 1000, 1000, 1000, 5)

    def test_supports(self):
        t = self.make()
        t.generate_supports()
        kinds = [type(s).__name__ for s in t.supports.values()]
        assert kinds == ["XYHingedSupport", "YHingedSupport"]
        assert t.supports[0].node is t.bottom_nodes[0]
        assert t.supports[1].node is t.bottom_nodes[-1]

    def test_chord_point_loads(self):
        t = self.make()
        t.generate_chord_point_load(p=[-5000, -10000])
        vals = sorted(float(l.v[1]) for l in t.loads.values())
        assert vals == [-10000, -10000, -10000, -5000, -5000]
        assert all(l.node in t.top_nodes for l in t.loads.values())

    def test_uniform_load_on_bottom_chord(self):
        t = self.make()
        t.generate_uniform_load(q=-3.0, chord="bottom")
        assert len(t.loads) == 4
        assert all(l.member in t.bottom_chord for l in t.loads.values())

    def test_fem_solution(self):
        t = self.make()
        t.generate_supports()
        t.generate_uniform_load(q=-10)
        t.generate_fem(model="no_eccentricity")
        t.structural_analysis(t.load_ids[0], "REM", design=True)
        r = t.fem.reactions(0)
        np.testing.assert_allclose(r[5], [0, 40000.0, 0], atol=1e-6, rtol=1e-9)
        np.testing.assert_allclose(r[9], [0, 40000.0, 0], atol=1e-6, rtol=1e-9)
        assert min(n.u[0][1] for n in t.fem.nodes) == pytest.approx(
            -26.347541882082094, rel=FEM_RTOL
        )
        u = {k: m.utilization[0] for k, m in t.members.items()}
        assert u["TC0"] == pytest.approx(0.263952, abs=1e-6)
        assert u["TC1"] == pytest.approx(0.222397, abs=1e-6)
        assert u["BC4"] == pytest.approx(0.319566, abs=1e-6)
        assert u["B8"] == pytest.approx(0.899258, abs=1e-6)
        assert u["B10"] == pytest.approx(0.016547, abs=1e-6)

    def test_generate_joints(self):
        t = self.make()
        quiet(t.generate_joints)
        assert len(t.joints) > 0
        assert all(j.angle > 0 for j in t.joints.values())


# ------------------------------------------------------------ portal truss ----
def _portal(solve=True):
    p = PortalTruss()
    quiet(
        p.create_truss,
        topology="K",
        ndiv=3,
        h2=2000,
        h1=1500,
        dx=0,
        nel_chord=6,
        nel_brace=4,
        first_diagonal_up=True,
    )
    quiet(p.generate_uniform_load, "truss", q=-25, ltype="snow")
    quiet(p.create_columns, profile=SHS(250, 8), hinges=[False, False], nel=[8, 4])
    quiet(p.create_truss_to_column_joints, y_joint_node=True)
    quiet(p.generate_supports)
    p.symmetry()
    if solve:
        quiet(p.generate_fem, truss_eccentricity=True, column_eccentricity=True)
        quiet(p.structural_analysis, load_id=p.load_ids[0], support_method="REM")
    return p


class TestPortalTruss:
    def test_before_truss(self):
        p = PortalTruss()
        assert (p.L, p.height) == (20000, 10000)
        assert len(p.nodes) == 2
        assert repr(p) == "Portal Truss: height = 10000.00 mm, span = 20000.00 mm"
        np.testing.assert_array_equal(p.nodes[1].coords, [20000, 0])

    def test_create_truss_counts(self):
        p = PortalTruss()
        quiet(
            p.create_truss,
            topology="K",
            ndiv=3,
            h2=2000,
            h1=1500,
            dx=0,
            nel_chord=6,
            nel_brace=4,
            first_diagonal_up=True,
        )
        assert (len(p.nodes), len(p.members), len(p.truss.members)) == (19, 29, 29)
        assert p.bottom_chord_to_column is True
        assert tuple(p.truss.origin) == (0, 10000)
        assert p.truss.fem is p.fem

    def test_geometry_after_columns(self):
        p = _portal(solve=False)
        assert (len(p.nodes), len(p.members), len(p.columns)) == (21, 31, 2)
        assert [type(c).__name__ for c in p.columns] == ["MultiSpanSteelMember"] * 2
        assert repr(p.col_profile) == "SHS 250X250X8.0"
        assert p.col_length == 10000
        assert p.ridge_height() == pytest.approx(10500.0)
        assert len(p.column_joints) == 4
        assert p.weight() == pytest.approx(2475.994171903596, rel=1e-9)
        # NOTE: weight_detailed returns the truss weights only (columns are printed but not returned)
        np.testing.assert_allclose(
            p.weight_detailed(), [477.187621939888, 413.7922534960198, 403.7074045346064], rtol=1e-9
        )
        assert set(p.member_groups) >= {"top_chord", "bottom_chord", "columns"}
        assert list(p.columns[0].lcr) == [1.0, 1.0] and p.columns[0].sway is True

    def test_supports_fixed_and_pinned(self):
        p = _portal(solve=False)
        assert [type(s).__name__ for s in p.supports.values()] == ["FixedSupport", "FixedSupport"]
        q = PortalTruss()
        quiet(q.generate_supports, col_base="pinned")
        assert [type(s).__name__ for s in q.supports.values()] == ["XYHingedSupport"] * 2

    def test_fem_solution(self):
        p = _portal()
        assert (len(p.fem.nodes), len(p.fem.elements)) == (202, 216)
        r = [reaction(p, n, 0) for n in p.nodes[:2]]
        np.testing.assert_allclose(r[0], [10815.813287, 247183.401119, -33880421.5907], rtol=1e-6)
        np.testing.assert_allclose(r[1], [-10815.813288, 247183.401118, 33880421.5924], rtol=1e-6)
        assert max(abs(n.u[0][1]) for n in p.fem.nodes) == pytest.approx(
            58.278456993056075, rel=1e-8
        )
        u = {k: m.utilization[0] for k, m in p.members.items()}
        assert [k for k in p.members if k.startswith("COL")] == ["COL29", "COL30"]
        assert p.columns[0].utilization[0] == pytest.approx(0.45097527507, rel=1e-6)
        assert p.columns[0].utilization[0] == pytest.approx(p.columns[1].utilization[0], rel=1e-6)
        # Values re-pinned after bug B1 (truss line loads applied twice by PortalTruss.generate_fem)
        # and bug B2 (legacy FEM kept only the last line load per element) were fixed.
        assert u["TC0"] == pytest.approx(0.24690, abs=1e-5)
        assert u["TC3"] == pytest.approx(0.93871, abs=1e-5)
        assert u["BC8"] == pytest.approx(0.91355, abs=1e-5)
        assert u["B15"] == pytest.approx(0.82192, abs=1e-5)

    def test_column_line_load(self):
        p = _portal(solve=False)
        quiet(p.generate_uniform_load, "column", q=9, member="left", load_id=0, ltype="wind")
        loads = [l for l in p.loads.values() if l.member is p.columns[0]]
        assert len(loads) == 1 and loads[0].direction == "x"
        assert loads[0].name == "COL_left"
