"""Characterization (pinned current behaviour) of the Raami frame model and its components.

Pinned numbers come from the current implementation. The expected values are
numerically cross-checked against hand calculations in test_raami_analytical_frame.py;
here they pin exact outputs (including utilization ratios from the EN 1993 member
check) so refactoring changes are detected.
"""

import io
from contextlib import redirect_stdout

import numpy as np
import pytest

from raami_helpers import (
    HEA,
    IPE,
    FixedSupport,
    FrameNode,
    LineLoad,
    PointLoad,
    Raami,
    SteelFrameMember,
    XYHingedSupport,
    YHingedSupport,
    cantilever,
    disp,
    portal_frame,
    reaction,
    simply_supported_beam,
    solve,
)
from metku.raami.frame_loads import LoadCase, LoadCombination, LoadIDs, PWLineLoad
from metku.raami.frame_member import MemberGroup, MultiSpanSteelMember
from metku.raami.frame_supports import Support, XHingedSupport
from metku.raami.raami_enums import (
    LoadCaseEnum,
    LoadCombinationEnum,
    MemberTypeEnum,
    SupportMethodEnum,
)
from metku.raami.raami_functions import divide_line_segment


# ---------------------------------------------------------------- nodes ----
class TestFrameNode:
    def test_constructors(self):
        np.testing.assert_array_equal(FrameNode(1, 2, 3).coords, [1, 2, 3])
        np.testing.assert_array_equal(FrameNode([1, 2]).coords, [1, 2])
        np.testing.assert_array_equal(FrameNode((1, 2)).coords, [1, 2])
        assert FrameNode(np.array([4, 5])).x == 4

    def test_repr_and_ids(self):
        n = FrameNode(1, 2)
        assert repr(n) == "FrameNode []: (1.000,2.000)"
        assert repr(FrameNode(1, 2, 3)) == "FrameNode []: (1.000,2.000,3.000)"
        f = Raami()
        a, b = FrameNode(0, 0), FrameNode(1, 0)
        f.add(a)
        f.add(b)
        assert (a.node_id, b.node_id) == (0, 1)
        assert repr(b) == "FrameNode [1]: (1.000,0.000)"

    def test_setter_updates_connected_member_before_fem(self):
        n1, n2 = FrameNode(0, 0), FrameNode(3000, 0)
        m = SteelFrameMember([n1, n2], IPE(200), "beam", nel=3)
        n2.x = 4000
        assert m.length() == pytest.approx(4000)
        assert m.member.length == pytest.approx(4000)
        assert m.global_node_coords[-1][0] == pytest.approx(4000)

    def test_setter_after_fem_generation(self):
        f, ns, (c1, b, c2) = portal_frame()
        f.generate_fem()
        ns[2].x = 9000
        assert f.fem.nodes[ns[2].fem_node.nid].x == 9000  # bug B6 fixed: FE node follows


# ------------------------------------------------------------- supports ----
def test_support_dofs():
    n = FrameNode(0, 0)
    assert FixedSupport(n).dofs == [0, 1, 2]
    assert XYHingedSupport(n).dofs == [0, 1]
    assert XHingedSupport(n).dofs == [0]
    assert YHingedSupport(n).dofs == [1]
    s = Support(n, [1, 2], supp_id=3)
    assert (s.dofs, s.supp_id, s.node) == ([1, 2], 3, n)
    assert FixedSupport(n).supp_id == 1


def test_support_with_unlinked_fem_node_reports_failure(capsys):
    n = FrameNode(0, 0)
    Support(n, [0]).add_support(Raami().fem)
    assert "Setting of support not successful." in capsys.readouterr().out


# ---------------------------------------------------------------- loads ----
class TestLoads:
    def test_load_ids(self):
        assert LoadIDs == {
            "ULS": 0,
            "SLS_Characteristic": 1,
            "SLS_Frequent": 2,
            "SLS_Quasi_permanent": 3,
            "ACC": 4,
            "SELF-WEIGHT": 100,
        }

    def test_load_ids_accept_both_spellings(self):
        """frame2d used LoadIDs.ULS / LoadIDs.Accidental (an Enum); raami used a dict."""
        assert LoadIDs.ULS == LoadIDs["ULS"] == 0
        assert LoadIDs.SLS_Characteristic == LoadIDs.SLS_Charasteristic == 1
        assert LoadIDs.SLS_Frequent == LoadIDs["SLS_Frequent"] == 2
        assert LoadIDs.SLS_Quasi_permanent == 3
        assert LoadIDs.ACC == LoadIDs.Accidental == LoadIDs["Accidental"] == 4
        assert LoadIDs.SELF_WEIGHT == LoadIDs.Self_weight == LoadIDs["SELF-WEIGHT"] == 100
        with pytest.raises(AttributeError):
            LoadIDs.NOPE
        with pytest.raises(KeyError):
            LoadIDs["NOPE"]

    def test_load_ids_attribute_usable_as_load_id(self):
        f, m = simply_supported_beam(load_id=LoadIDs.ULS)
        solve(f, LoadIDs.ULS)
        assert m.MyEd is not None

    @pytest.mark.parametrize(
        "ltype,lead,comb,factor",
        [
            ("live", True, "ULS", 1.5),
            ("live", False, "ULS", 1.05),
            ("snow", False, "ULS", 1.05),
            ("wind", True, "ULS", 1.5),
            ("wind", False, "ULS", 0.9),
            ("dead", True, "ULS", 1.15),
            ("dead", False, "ULS", 1.15),
            ("live", True, "SLS", 1.0),
            ("live", False, "SLS", 0.7),
            ("wind", False, "SLS", 0.6),
            ("dead", True, "SLS", 1.0),
            ("other", True, "ULS", 1.0),
        ],
    )
    def test_factored(self, ltype, lead, comb, factor):
        f, m = simply_supported_beam(q=0.0)
        ll = LineLoad(m, [-1, -1], "y", 0, ltype=ltype)
        ll.factored(comb, lead)
        assert ll.f == pytest.approx(factor)

    def test_ltype_is_upper_cased(self):
        f, m = simply_supported_beam()
        assert LineLoad(m, [-1, -1], "y", ltype="live").ltype == "LIVE"

    def test_loadcase(self):
        f, m = simply_supported_beam(q=0.0)
        a = LineLoad(m, [-1, -1], "y", 7, ltype="dead")
        lc = LoadCase(5, [a])
        assert a.load_id == 5
        assert lc.load_type == "DEAD"
        assert repr(lc) == "Load case 5. Total loads: 1"
        lc.add(a)  # duplicates ignored
        assert len(lc.loads) == 1
        assert LoadCase(1).load_type is None

    def test_loadcase_combine_returns_factored_copies(self):
        f, m = simply_supported_beam(q=0.0)
        a = LineLoad(m, [-1, -1], "y", 0, ltype="live")
        combined = LoadCase(1, [a]).combine("ULS", leading=True)
        assert combined[0] is not a
        assert combined[0].f == 1.5
        assert a.f == 1.0

    def test_lead_variable_load_is_first_non_dead(self):
        f, m = simply_supported_beam(q=0.0)
        dead = LoadCase(1, [LineLoad(m, [-1, -1], "y", 1, ltype="dead", name="G")])
        live = LoadCase(2, [LineLoad(m, [-1, -1], "y", 2, ltype="live", name="Q")])
        assert LoadCombination(10, "ULS", [dead, live]).lead_variable_load is live
        assert LoadCombination(11, "ULS", [dead]).lead_variable_load is None

    def test_combination_adds_factored_loads_to_frame(self):
        f, m = simply_supported_beam(q=0.0, load_id=1)
        f.loads.clear()
        f.load_cases.clear()
        f.load_ids.clear()
        m.loads.clear()
        lc1 = LoadCase(1, [LineLoad(m, [-4, -4], "y", 1, ltype="dead", name="G")])
        lc2 = LoadCase(2, [LineLoad(m, [-6, -6], "y", 2, ltype="live", name="Q")])
        f.add(lc1)
        f.add(lc2)
        f.add(LoadCombination(10, "ULS", [lc1, lc2]))
        assert [(k, l.load_id, l.f) for k, l in f.loads.items()] == [
            ("G", 1, 1.0),
            ("Q", 2, 1.0),
            ("G2", 10, 1.15),
            ("Q3", 10, 1.5),
        ]
        assert sorted(f.load_cases) == [1, 2, 10]

    def test_duplicate_load_names_are_renamed(self):
        f, m = simply_supported_beam(q=-1.0)
        f.add(LineLoad(m, [-2, -2], "y", 0))
        assert list(f.loads) == ["LineLoad", "LineLoad1"]

    def test_load_ids_contain_duplicates(self):
        """Characterizes a quirk: adding a load creates a LoadCase (which registers the id)
        and the id is appended again, so load_ids has duplicates."""
        f, m = simply_supported_beam()
        assert f.load_ids == [0, 0]
        f.add(PointLoad(f.nodes[0], [1, 0, 0], load_id=1))
        assert f.load_ids == [0, 0, 1, 1]

    def test_pwlineload_values_and_uniform_zone_forces(self):
        f, m = simply_supported_beam(q=0.0, nel=6)
        f.loads.clear()
        f.load_cases.clear()
        f.load_ids.clear()
        m.loads.clear()
        f.add(PWLineLoad(m, [-10, -20], 0.5, "y", 0))
        solve(f, 0, design=False)
        # total load: 3 elements at -10 and 3 elements at -20 N/mm over 1000 mm each
        assert reaction(f, f.nodes[0], 0)[1] + reaction(f, f.nodes[1], 0)[1] == pytest.approx(90000)

    def test_trapezoidal_line_load_resultant(self):
        f, m = simply_supported_beam(q=0.0, nel=6)
        f.loads.clear()
        f.load_cases.clear()
        f.load_ids.clear()
        m.loads.clear()
        f.add(LineLoad(m, [-10, -20], "y", 0))
        solve(f, 0, design=False)
        assert reaction(f, f.nodes[0], 0)[1] + reaction(f, f.nodes[1], 0)[1] == pytest.approx(90000)
        # triangular part pushes more to the heavier (right) end
        assert reaction(f, f.nodes[1], 0)[1] > reaction(f, f.nodes[0], 0)[1]

    def test_local_coordinate_system_line_load(self):
        """A local-axis line load on a vertical member acts horizontally."""
        f = Raami("col")
        n1, n2 = FrameNode(0, 0), FrameNode(0, 3000)
        f.add(n1)
        f.add(n2)
        c = SteelFrameMember([n1, n2], IPE(200), "column", nel=3)
        f.add(c)
        f.add(FixedSupport(n1))
        f.add(LineLoad(c, [-5, -5], "y", 0, coord_sys="local"))
        solve(f, 0, design=False)
        assert abs(reaction(f, n1, 0)[0]) == pytest.approx(15000)
        assert reaction(f, n1, 0)[1] == pytest.approx(0, abs=1e-6)


# -------------------------------------------------------- Raami model ----
class TestRaamiModel:
    def test_add_rejects_unknown_type(self):
        with pytest.raises(ValueError, match="cannot be added to Raami"):
            Raami().add("not a member")

    def test_add_returns_self_for_chaining(self):
        f = Raami()
        assert f.add(FrameNode(0, 0)) is f

    def test_repr_weight_bounding_box(self):
        f, ns, (c1, b, c2) = portal_frame()
        assert repr(f) == "Frame portal with 3 members"
        assert f.weight() == pytest.approx(939.2670457362391, rel=1e-9)
        assert c1.weight() == pytest.approx(241.26370988868067, rel=1e-9)
        assert b.weight() == pytest.approx(456.73962595887775, rel=1e-9)
        assert tuple(map(float, f.xrange())) == (0.0, 8000.0)
        assert tuple(map(float, f.yrange())) == (0.0, 4000.0)

    def test_member_and_support_ids(self):
        f, ns, mems = portal_frame()
        assert [m.mem_id for m in f.members.values()] == [0, 1, 2]
        assert [n.node_id for n in f.nodes] == [0, 1, 2, 3]
        assert list(f.supports) == [0, 1]
        assert all(m.frame is f for m in mems)

    def test_symmetry_detection(self):
        f, ns, (c1, b, c2) = portal_frame()
        f.symmetry()
        assert [(n.node_id, n.symmetry_node.node_id) for n in f.nodes] == [
            (0, 3),
            (1, 2),
            (2, 1),
            (3, 0),
        ]
        assert c1.symmetry_pair is c2 and c2.symmetry_pair is c1
        assert b.symmetry_pair is None

    def test_fem_model_size_and_regeneration(self):
        f, ns, mems = portal_frame()
        f.generate_fem()
        # quirk: generate_fem sets fem_generated=True and then clear_fem() resets it to False
        assert f.fem_generated is False
        assert (len(f.fem.nodes), len(f.fem.elements)) == (17, 16)
        assert [len(m.fem_elements) for m in mems] == [4, 8, 4]
        n_first = len(f.fem.elements)
        f.generate_fem()  # second call rebuilds from scratch and gives the same model
        assert len(f.fem.elements) == n_first

    def test_load_ids_without_explicit_id_use_first(self):
        f, m = simply_supported_beam()
        f.generate_fem()
        f.structural_analysis(None, "REM", False)
        assert m.nodal_forces[0]["My"][3] == pytest.approx(45e6)

    def test_calculate_is_structural_analysis_alias(self):
        f, m = simply_supported_beam()
        f.generate_fem()
        f.calculate(support_method="REM", design=False)
        assert sorted(m.nodal_forces) == [0]

    def test_reactions_equal_end_forces(self):
        """Reactions from FEM and member end forces agree for the beam."""
        f, m = simply_supported_beam()
        solve(f)
        assert m.nodal_forces[0]["Vz"][0] == pytest.approx(reaction(f, f.nodes[0], 0)[1])

    def test_member_check_failure_flag_with_overloaded_member(self):
        f, m = simply_supported_beam(q=-150.0)
        solve(f)
        assert m.utilization[0] > 1.0
        assert m.resistance_check is False

    def test_print_member_utilization(self):
        f, ns, mems = portal_frame()
        solve(f)
        buf = io.StringIO()
        with redirect_stdout(buf):
            f.print_member_utilization(details=True)
        out = buf.getvalue()
        assert out.startswith("** Member utilization ratios for portal **")
        assert " Member   0: HE 240 A" in out
        assert "  Length =   4000 mm" in out
        assert "  Load case 0: 0.264" in out
        assert "  Load case 0: 0.249" in out

    def test_print_member_utilization_to_file(self, tmp_path):
        f, ns, mems = portal_frame()
        solve(f)
        p = tmp_path / "util.txt"
        f.print_member_utilization(filename=str(p))
        txt = p.read_text()
        assert txt.splitlines()[0] == "** Member utilization ratios for portal **"
        assert "Load case 0: 0.264" in txt

    def test_self_weight_load_case(self):
        f, m = simply_supported_beam(q=0.0)
        f.add_self_weight()
        assert f.self_weight is True
        assert f.load_ids == [0, 0, 100, 100]
        assert list(f.loads) == ["LineLoad", "self-weight"]
        np.testing.assert_allclose(f.loads["self-weight"].values, [-IPE(300).self_weight()] * 2)
        f.add_self_weight()  # toggles: re-adding does not duplicate member load
        assert f.self_weight is True

    def test_remove_self_weight_flags(self):
        f, m = simply_supported_beam()
        f.add_self_weight()
        f.remove_self_weight()
        assert f.self_weight is False and m.self_weight is False

    def test_plot_smoke(self):
        import matplotlib.pyplot as plt

        f, ns, mems = portal_frame()
        solve(f)
        f.plot(show=False)
        plt.close("all")


# --------------------------------------------- pinned FEM / design output ----
class TestPinnedResults:
    def test_simple_beam(self):
        f, m = simply_supported_beam()
        solve(f)
        assert f.fem.nodes[4].u[0][1] == pytest.approx(-9.616581535859536, rel=1e-9)
        assert m.utilization[0] == pytest.approx(0.20173370873355284, rel=1e-8)
        assert m.NEd[0] == pytest.approx(0, abs=1e-6)
        # |Ved| is the same at both ends (30 kN); the sign of the tie is a round-off accident
        assert abs(m.VzEd[0]) == pytest.approx(30000, rel=1e-9)
        assert m.MyEd[0] == pytest.approx(45e6, rel=1e-9)
        np.testing.assert_allclose(m.member.slenderness(), [0.6301495871, 2.344266766], rtol=1e-8)

    def test_cantilever(self):
        f, m = cantilever()
        solve(f)
        np.testing.assert_allclose(
            disp(f.nodes[1], 0), [0, -11.027657570311725, -5.5138287852e-3], rtol=1e-9, atol=1e-12
        )
        assert m.utilization[0] == pytest.approx(0.1915055301666307, rel=1e-8)
        np.testing.assert_allclose(
            reaction(f, f.nodes[0], 0), [0, 5000, 1.5e7], rtol=1e-9, atol=1e-6
        )

    def test_portal_frame(self):
        f, ns, (c1, b, c2) = portal_frame()
        solve(f)
        np.testing.assert_allclose(
            disp(ns[1], 0), [0.0684698994, -0.1983208294, -0.0043106345], rtol=1e-7
        )
        np.testing.assert_allclose(
            disp(ns[2], 0), [-0.0684698994, -0.1983208294, 0.0043106345], rtol=1e-7
        )
        np.testing.assert_allclose(
            reaction(f, ns[0], 0), [26143.759601, 80000, -34718815.94], rtol=1e-7
        )
        np.testing.assert_allclose(
            reaction(f, ns[3], 0), [-26143.759601, 80000, 34718815.94], rtol=1e-7
        )
        assert c1.utilization[0] == pytest.approx(0.2642653149353291, rel=1e-8)
        assert b.utilization[0] == pytest.approx(0.24915556959105117, rel=1e-8)
        assert c2.utilization[0] == pytest.approx(0.26426531493534366, rel=1e-8)
        assert b.MyEd[0] == pytest.approx(90143777.53565486, rel=1e-8)
        assert c1.MyEd[0] == pytest.approx(-69856222.46434066, rel=1e-8)
        assert c1.NEd[0] == pytest.approx(-80000, rel=1e-8)
        assert c1.resistance_check is True

    def test_get_max_forces(self):
        f, ns, (c1, b, c2) = portal_frame()
        solve(f)
        r = c1.get_max_forces([0])
        assert set(r) == {"min N", "max N", "min Vz", "max Vz", "min My", "max My"}
        assert r["min My"]["My"] == pytest.approx(-69856222.46434066, rel=1e-8)
        assert r["max My"]["My"] == pytest.approx(34718815.93994313, rel=1e-8)
        assert r["min My"]["load_id"] == 0

    def test_multiple_load_cases_all(self):
        f, ns, (c1, b, c2) = portal_frame()
        f.add(PointLoad(ns[1], [5000, 0, 0], load_id=1))
        solve(f, "ALL")
        assert sorted(c1.utilization) == [0, 1]
        assert c1.utilization[1] == pytest.approx(0.021621335965544365, rel=1e-6)
        assert b.utilization[1] == pytest.approx(0.011954426799165186, rel=1e-6)
        np.testing.assert_allclose(
            reaction(f, ns[0], 1), [-2510.12214, -1077.84347, 5715410.88], rtol=1e-6
        )

    def test_design_false_skips_utilization(self):
        f, m = simply_supported_beam()
        solve(f, 0, design=False)
        assert m.utilization == {}


# -------------------------------------------------------- frame members ----
class TestSteelFrameMember:
    def make(self, **kw):
        a, b = FrameNode(0, 0), FrameNode(3000, 4000)
        return SteelFrameMember([a, b], IPE(300), "beam", nel=5, **kw)

    def test_geometry(self):
        m = self.make(lcr=[0.8, 0.6], sway=True)
        assert repr(m) == "SteelFrameMember []: IPE 300"
        assert m.length() == pytest.approx(5000)
        assert m.angle == pytest.approx(0.9272952180016122)
        np.testing.assert_allclose(m.dir_vector, [0.6, 0.8])
        np.testing.assert_allclose(m.perpendicular, [0.8, -0.6])
        np.testing.assert_allclose(m.local_to_global(0.25), [750, 1000])
        assert m.global_to_local(np.array([1500.0, 2000.0])) == pytest.approx(0.5)
        np.testing.assert_allclose(m.local_node_coords, [0, 0.2, 0.4, 0.6, 0.8, 1.0])
        assert len(m.global_node_coords) == 6

    def test_vertical_member_angle(self):
        a, b = FrameNode(0, 0), FrameNode(0, 1000)
        assert SteelFrameMember([a, b], IPE(200), "column").angle == pytest.approx(np.pi / 2)

    def test_negative_slope_angle_is_measured_in_0_pi(self):
        a, b = FrameNode(0, 0), FrameNode(1000, -1000)
        assert SteelFrameMember([a, b], IPE(200), "beam").angle == pytest.approx(0.75 * np.pi)

    def test_buckling_length_data(self):
        m = self.make(lcr=[0.8, 0.6], sway=True)
        assert list(m.lcr) == [0.8, 0.6]
        np.testing.assert_allclose(m.member.lcr, [0.8, 0.6])
        assert m.member.length == pytest.approx(5000)
        np.testing.assert_allclose(m.member.slenderness(), [0.42009972, 1.17213338], rtol=1e-7)
        assert m.sway is True

    def test_defaults(self):
        m = self.make()
        assert list(m.lcr) == [1.0, 1.0]
        assert m.hinges == [False, False]
        assert m.sway is False
        assert m.allowable_utilization == 1.0
        assert m.resistance_check is True
        assert m.material.__repr__() == "S355"

    def test_weight_and_cost(self):
        m = self.make()
        assert m.weight() == pytest.approx(211.21216487798515, rel=1e-9)
        assert m.cost() == pytest.approx(211.21216487798515, rel=1e-9)
        assert m.material_cost() == m.cost()

    def test_sections_for_checks_are_at_nodes(self):
        m = self.make()
        assert sorted(m.member.sections) == pytest.approx([0, 0.2, 0.4, 0.6, 0.8, 1.0])

    def test_member_links_nodes(self):
        a, b = FrameNode(0, 0), FrameNode(1000, 0)
        m = SteelFrameMember([a, b], IPE(200))
        assert a.members == [m] and b.members == [m]
        assert m.opposite_node(a) is b

    def test_element_types_by_member_type(self):
        from metku.raami.fem_bridge import BeamElement as EBBeam
        from metku.raami.fem_bridge import RodElement as Rod

        for mtype, cls in (
            ("beam", EBBeam),
            ("column", EBBeam),
            ("bar", Rod),
            ("brace", Rod),
            ("top_chord", EBBeam),
            ("bottom_chord", EBBeam),
        ):
            f = Raami()
            a, b = FrameNode(0, 0), FrameNode(2000, 0)
            f.add(a)
            f.add(b)
            m = SteelFrameMember([a, b], IPE(200), mtype, nel=2)
            f.add(m)
            f.generate_fem()
            assert all(type(e) is cls for e in m.fem_elements), mtype

    def test_hinge_release_flags_on_end_elements(self):
        f = Raami()
        a, b = FrameNode(0, 0), FrameNode(4000, 0)
        f.add(a)
        f.add(b)
        m = SteelFrameMember([a, b], IPE(200), "beam", nel=2, hinges=[True, True])
        f.add(m)
        f.generate_fem()
        assert m.fem_elements[0].releases == [2]
        assert m.fem_elements[-1].releases == [5]
        assert m.robot_releases() == "ELEments 1 ORIgin RY END RY\n"

    @pytest.mark.parametrize(
        "hinges,expected",
        [
            ([True, False], "ELEments 1 ORIgin RY \n"),
            ([False, True], "ELEments 1 END RY \n"),
            ([False, False], None),
        ],
    )
    def test_robot_releases(self, hinges, expected):
        f = Raami()
        a, b = FrameNode(0, 0), FrameNode(4000, 0)
        m = SteelFrameMember([a, b], IPE(200), hinges=hinges)
        f.add(m)
        assert m.robot_releases() == expected

    def test_is_section(self):
        m = self.make()
        assert m.is_section(IPE(300))
        assert not m.is_section(IPE(330))

    def test_make_section_accepts_steel_grade_names(self):
        """Bug B8: make_section's default material is the grade name 'S355', which the section
        constructors (numeric fy) rejected."""
        from metku.sections.steel.catalogue import make_section

        assert make_section("IPE 300").fy == 355
        assert make_section("IPE 300", "S420").fy == 420
        assert make_section("HE 200 A", 275.0).fy == 275
        assert make_section("RHS 200x200x10", "S355J2H").fy == 355
        with pytest.raises(ValueError, match="steel grade"):
            make_section("IPE 300", "timber")

    def test_optimum_design_selects_smaller_section_for_light_load(self):
        f, m = simply_supported_beam(q=-2.0, profile=IPE(500))
        f.generate_fem()
        f.structural_analysis("ALL", "REM", True)
        changed = m.optimum_design("CURRENT")
        assert changed is True
        assert m.cross_section.__repr__() != "IPE 500"
        assert all(u <= 1.0 for u in m.utilization.values())

    def test_cross_section_setter_updates_member_profile(self):
        m = self.make()
        new = IPE(400)
        m.cross_section = new
        assert m.member.profile is new

    def test_symmetry_pair_shares_cross_section(self):
        f, ns, (c1, b, c2) = portal_frame()
        f.symmetry()
        c1.cross_section = HEA(300)
        assert c2.cross_section.__repr__() == "HE 300 A"

    def test_memberless_cost_uses_section_cost(self):
        """FrameMember.cost falls back to length*section cost when no design member exists."""
        from metku.raami.frame_member import FrameMember

        a, b = FrameNode(0, 0), FrameNode(1000, 0)
        sec = IPE(200)
        assert FrameMember([a, b], sec).cost() == pytest.approx(1000 * sec.cost())


class TestMemberGroup:
    def test_group_shares_section(self):
        a, b, c = FrameNode(0, 0), FrameNode(1000, 0), FrameNode(2000, 0)
        m1 = SteelFrameMember([a, b], IPE(200), "beam")
        m2 = SteelFrameMember([b, c], IPE(200), "beam")
        g = MemberGroup([m1, m2], "G")
        assert g.cross_section.__repr__() == "IPE 200"
        g.cross_section = IPE(240)
        assert m1.cross_section.__repr__() == m2.cross_section.__repr__() == "IPE 240"


class TestMultiSpanSteelMember:
    def make(self):
        nn = [FrameNode(0, 0), FrameNode(3000, 4000), FrameNode(6000, 8000)]
        return MultiSpanSteelMember(
            nn, HEA(200), "column", mem_id="M", nel=[2, 3], lcr=[0.7, 0.9], sway=True
        )

    def test_construction(self):
        ms = self.make()
        assert repr(ms) == "MultiSpanSteelMember [M]"
        assert len(ms.members) == 2
        assert [m.mem_id for m in ms.members] == ["M0", "M1"]
        assert ms.num_elements == [2, 3]
        assert [type(m).__name__ for m in ms.members] == ["SteelFrameMember"] * 2

    def test_geometry(self):
        ms = self.make()
        assert ms.length() == pytest.approx(10000)
        assert ms.weight() == pytest.approx(422.5752324485972, rel=1e-9)
        assert [m.length() for m in ms.members] == pytest.approx([5000, 5000])
        np.testing.assert_allclose(ms.dir_vector, [0.6, 0.8])
        assert ms.angle == pytest.approx(0.9272952180016122)
        np.testing.assert_allclose(ms.local_to_global(0.5), [3000, 4000])
        assert ms.global_to_local(np.array([3000.0, 4000.0])) == pytest.approx(0.5)
        x1, x2 = ms.end_coords()
        np.testing.assert_array_equal(x1, [0, 0])
        np.testing.assert_array_equal(x2, [6000, 8000])
        assert len(ms.coords()) == 3

    def test_nodal_coordinates(self):
        ms = self.make()
        ms.calc_nodal_coordinates()
        assert len(ms.global_node_coords) == 6
        np.testing.assert_allclose(ms.local_node_coords, [0, 0.25, 0.5, 2 / 3, 5 / 6, 1.0])

    def test_buckling_length_factors_reach_submembers(self):
        ms = self.make()
        assert ms.lcr == [0.7, 0.9]
        for m in ms.members:
            assert list(m.lcr) == [0.7, 0.9]
            np.testing.assert_allclose(m.member.lcr, [0.7, 0.9])
        ms.lcr = [0.5, 0.6]
        assert all(list(m.lcr) == [0.5, 0.6] for m in ms.members)

    def test_cross_section_setter_is_stored(self):
        ms = self.make()
        assert ms.material.__repr__() == "S355"
        assert ms.is_section(HEA(200))

    def test_default_nel_is_per_span(self):
        nn = [FrameNode(0, 0), FrameNode(1000, 0), FrameNode(2000, 0)]
        assert MultiSpanSteelMember(nn, IPE(200), nel=4).num_elements == [4, 4]

    def test_robot_releases(self):
        assert self.make().robot_releases() is None

    def test_can_be_added_to_raami_frame(self):
        """Bug B3: Raami.add rejected MultiSpanMember; sub-members never got the frame."""
        g = Raami("ms")
        nn = [FrameNode(0, 0), FrameNode(5000, 0), FrameNode(10000, 0)]
        for n in nn:
            g.add(n)
        ms = MultiSpanSteelMember(nn, IPE(300), "beam", mem_id="M", nel=4)
        g.add(ms)
        assert all(sub.frame is g for sub in ms.members) and ms.frame is g
        g.add(XYHingedSupport(nn[0]))
        g.add(YHingedSupport(nn[1]))
        g.add(YHingedSupport(nn[2]))
        g.add(LineLoad(ms.members[0], [-1.0, -1.0], "y", load_id=1))
        g.generate_fem()
        assert len(g.fem.elements) == 8
        g.structural_analysis("ALL", "REM", True)
        assert sum(r[1] for r in g.fem.reactions(1).values()) == pytest.approx(5000.0, rel=1e-6)


# --------------------------------------------------------- functions/enums ----
def test_divide_line_segment():
    pts = divide_line_segment(np.array([0.0, 0.0]), np.array([3.0, 6.0]), 3)
    np.testing.assert_allclose(pts, [[0, 0], [1, 2], [2, 4], [3, 6]])
    assert len(divide_line_segment(np.array([0.0, 0.0]), np.array([1.0, 0.0]), 1)) == 2


def test_enums():
    assert [e.value for e in MemberTypeEnum] == ["COLUMN", "BEAM", "BRACE"]
    assert [e.value for e in SupportMethodEnum] == ["REM", "ZERO"]
    assert [e.value for e in LoadCaseEnum] == [
        "PERMANENT",
        "IMPOSED_A",
        "IMPOSED_B",
        "IMPOSED_C",
        "IMPOSED_D",
        "IMPOSED_E",
        "SNOW",
        "WIND",
    ]
    assert [e.value for e in LoadCombinationEnum] == [
        "ULS",
        "SLS_CH",
        "SLS_FR",
        "SLS_QP",
        "FIRE",
        "ACC",
    ]
    assert MemberTypeEnum.COLUMN == "COLUMN"
    assert MemberTypeEnum("COLUMN") is MemberTypeEnum.COLUMN
    with pytest.raises(ValueError):
        MemberTypeEnum("column")
