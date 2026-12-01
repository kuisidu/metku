"""Smoke / characterization tests of the Raami export functions (Abaqus, Robot)."""

import io
import os

import pytest

from raami_helpers import portal_frame, quiet, solve
from metku.raami.exports import AbaqusOptions, write_elset, write_nset
from metku.raami.raami_plane_truss import SlopedTruss


class TestWriteSets:
    def test_elset_without_instance(self):
        buf = io.StringIO()
        write_elset(buf, "MYSET", [1, 2, 3])
        assert buf.getvalue() == "*Elset, elset=MYSET\n1, 2, 3\n"

    def test_elset_with_instance_and_line_wrapping_at_16(self):
        buf = io.StringIO()
        write_elset(buf, "S", list(range(1, 19)), instance="I")
        lines = buf.getvalue().splitlines()
        assert lines[0] == "*Elset, elset=S, instance=I"
        assert lines[1] == ", ".join(str(i) for i in range(1, 17))
        assert lines[2] == "17, 18"

    def test_nset(self):
        buf = io.StringIO()
        write_nset(buf, "N", [5, 6], instance="P")
        assert buf.getvalue() == "*Nset, nset=N, instance=P\n5, 6\n"

    def test_empty_set_writes_header_only(self):
        buf = io.StringIO()
        write_nset(buf, "N", [])
        assert buf.getvalue() == "*Nset, nset=N\n"


class TestAbaqusOptions:
    def test_defaults(self):
        o = AbaqusOptions()
        assert (o.x_monitor, o.n_monitored) == (0, 1)
        assert o.mpc == [] and o.ecc_elements == [] and o.included_members == []
        assert o.elsets == {} and o.load_elsets == {} and o.load_nsets == {}
        assert o.top_gap_elements == [] and o.bottom_gap_elements == []

    def test_kwargs_override_known_attributes_only(self):
        o = AbaqusOptions(x_monitor=5, n_monitored=3, unknown=1)
        assert (o.x_monitor, o.n_monitored) == (5, 3)
        assert not hasattr(o, "unknown")

    def test_instances_do_not_share_lists(self):
        a, b = AbaqusOptions(), AbaqusOptions()
        a.mpc.append(1)
        assert b.mpc == []


class TestFrameToAbaqus:
    def test_portal_frame_inp_content(self, tmp_path):
        f, ns, mems = portal_frame()
        solve(f)
        quiet(
            f.to_abaqus,
            target_dir=str(tmp_path),
            filename="P",
            partname="Port",
            options=AbaqusOptions(),
        )
        d = tmp_path / "P_ABAQUS"
        assert sorted(os.listdir(d)) == ["P.inp", "P_Materials_Elastic.txt", "P_Sections.txt"]
        inp = (d / "P.inp").read_text()
        lines = inp.splitlines()
        assert lines[0] == "** P"
        assert "*Part, name=Port" in lines
        assert "*Element, type=B31" in lines
        assert "*End Part" in lines and "*End Assembly" in lines and "*End Step" in lines
        # nodes are written in metres, y mapped to the third coordinate
        node_lines = lines[lines.index("*Node") + 1 : lines.index("*Element, type=B31")]
        assert len(node_lines) == 17
        assert node_lines[0].split(",") == [
            "      1",
            "   0.0000000000",
            "  0.0000000000",
            "   0.0000000000",
        ]
        assert node_lines[2].split(",")[1].strip() == "8.0000000000"
        assert node_lines[2].split(",")[3].strip() == "4.0000000000"
        assert any(l.split(",")[1].strip() == "8.0000000000" for l in node_lines)
        assert max(float(l.split(",")[3]) for l in node_lines) == pytest.approx(4.0)
        # 16 beam elements, element 1 connects nodes 1 and 5 (first internal column node)
        els = lines[
            lines.index("*Element, type=B31") + 1 : lines.index(
                "**", lines.index("*Element, type=B31")
            )
        ]
        assert len(els) == 16
        assert [x.strip() for x in els[0].split(",")] == ["1", "1", "5"]
        # fixed supports at both column bases
        assert "*Nset, nset=fixed, instance=P" in lines
        assert lines[lines.index("*Nset, nset=fixed, instance=P") + 1].split(",") == [
            "    1",
            "     4",
        ]
        assert "fixed, ENCASTRE" in lines
        assert "*Static, riks" in lines
        # include statements point to the other generated files
        assert any(l.startswith("*Include, Input=") and l.endswith("P_Sections.txt") for l in lines)
        assert any(
            l.startswith("*Include, Input=") and l.endswith("P_Materials_Elastic.txt")
            for l in lines
        )

    def test_sections_and_materials_headers(self, tmp_path):
        f, ns, mems = portal_frame()
        solve(f)
        quiet(
            f.to_abaqus,
            target_dir=str(tmp_path),
            filename="P",
            partname="Port",
            options=AbaqusOptions(),
        )
        d = tmp_path / "P_ABAQUS"
        sec = (d / "P_Sections.txt").read_text()
        assert sec.startswith("** Cross-sectional data for P\n** Created on")
        assert sec.endswith("**")
        mat = (d / "P_Materials_Elastic.txt").read_text()
        assert mat == "**\n** This file contains materials for P\n**\n"

    def test_existing_output_folder_is_reused(self, tmp_path, capsys):
        f, ns, mems = portal_frame()
        solve(f)
        for _ in range(2):
            f.to_abaqus(
                target_dir=str(tmp_path), filename="P", partname="Port", options=AbaqusOptions()
            )
        assert "already exists" in capsys.readouterr().out

    def test_included_members_with_int_keys(self, tmp_path):
        """Bug B9 fixed: int member names no longer break the file names, and I sections
        (portal frame columns/beam) are exported as Abaqus I beam sections."""
        f, ns, mems = portal_frame()
        solve(f)
        f.to_abaqus(
            target_dir=str(tmp_path),
            filename="P",
            partname="Port",
            options=AbaqusOptions(included_members=[0, 1, 2]),
        )
        folder = tmp_path / "P_ABAQUS"
        text = (folder / "P_Sections.txt").read_text()
        assert text.count("section=I") == 3 and "elset=0," in text.replace("elset=0, ", "elset=0,")

    def test_i_section_abaqus_data_is_in_metres(self, tmp_path):
        from metku.sections.steel.ISection import IPE

        path = tmp_path / "s.txt"
        sec = IPE(300)
        sec.abaqus(str(path), matname="M", setname="S")
        lines = path.read_text().splitlines()
        i = next(k for k, l in enumerate(lines) if l.startswith("*Beam Section"))
        assert "elset=S" in lines[i] and "material=M_Mat" in lines[i] and "section=I" in lines[i]
        l, h, b1, b2, t1, t2, t3 = (float(v) for v in lines[i + 1].split(","))
        assert (l, h, b1, b2) == pytest.approx((0.15, 0.30, sec.b / 1e3, sec.b / 1e3))
        assert (t1, t2, t3) == pytest.approx((sec.tf / 1e3, sec.tf / 1e3, sec.tw / 1e3))

    def test_sections_without_abaqus_export_say_so(self, tmp_path):
        from metku.sections.steel.CHS import CHS

        with pytest.raises(NotImplementedError, match="Abaqus"):
            CHS(100, 5).abaqus(str(tmp_path / "x.txt"))

    def test_default_options_are_not_shared_between_calls(self):
        """Bug B9 fixed: no mutable default argument (AbaqusOptions() built per call)."""
        import inspect
        from metku.raami.raami import Raami
        from metku.raami.raami_plane_truss import PlaneTruss
        from metku.raami.raami_portal_truss import PortalTruss

        for cls in (Raami, PlaneTruss, PortalTruss):
            assert inspect.signature(cls.to_abaqus).parameters["options"].default is None


class TestTrussToAbaqus:
    def make(self):
        t = SlopedTruss(h2=2000, h1=1500, dx1=1000, dx2=1000)
        t.generate_topology("K", 4)
        t.generate_supports()
        t.generate_joints()
        t.generate_uniform_load(q=-25)
        t.generate_fem(model="no_eccentricity")
        t.structural_analysis(t.load_ids[0], "REM")
        return t

    def test_truss_inp_content(self, tmp_path):
        t = self.make()
        opts = AbaqusOptions()
        quiet(t.to_abaqus, target_dir=str(tmp_path), filename="T", partname="Tr", options=opts)
        d = tmp_path / "T_ABAQUS"
        assert sorted(os.listdir(d)) == ["T.inp", "T_Materials_Elastic.txt", "T_Sections.txt"]
        lines = (d / "T.inp").read_text().splitlines()
        node_lines = lines[lines.index("*Node") + 1 : lines.index("*Element, type=B31")]
        assert len(node_lines) == 62
        # chord halves become element sets with their own section/material
        assert sorted(opts.elsets) == [
            "Bottom_chord_left",
            "Bottom_chord_right",
            "Top_chord_left",
            "Top_chord_right",
        ]
        assert {k: len(v) for k, v in opts.elsets.items()} == {
            "Top_chord_left": 16,
            "Top_chord_right": 16,
            "Bottom_chord_left": 14,
            "Bottom_chord_right": 14,
        }
        assert len(opts.included_members) == 16 and opts.included_members[0] == "B15"
        assert "*Nset, nset=hinged, instance=T" in lines
        assert "*Nset, nset=y_supp, instance=T" in lines
        assert "hinged, PINNED" in lines
        assert "y_supp, 3" in lines
        mats = (d / "T_Materials_Elastic.txt").read_text()
        for name in opts.elsets:
            assert f"*Material, name={name}_Mat" in mats
        assert "*Elastic\n2.10000e+11, 0.3" in mats
        sections = (d / "T_Sections.txt").read_text()
        assert len(sections) > 1000

    def test_default_options_are_not_shared_between_calls(self, tmp_path):
        """Bug B9 fixed: ``options`` defaults to None and an AbaqusOptions is built per call, so
        state written during one export (elsets, included_members) no longer leaks."""
        import inspect

        t = self.make()
        assert inspect.signature(t.to_abaqus).parameters["options"].default is None
        for name in ("a", "b"):
            os.makedirs(tmp_path / name)
            quiet(t.to_abaqus, target_dir=str(tmp_path / name), filename="T")
        sizes = [sum(p.stat().st_size for p in (tmp_path / n / "T_ABAQUS").iterdir()) for n in "ab"]
        assert sizes[0] == sizes[1]


class TestToRobot:
    def test_portal_frame_str_file(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        f, ns, mems = portal_frame()
        f.to_robot("Rob")
        lines = (tmp_path / "Rob.str").read_text().splitlines()
        assert lines[0].startswith(";+") and "Rob" in lines[1] and "ROBOT 97" in lines[1]
        assert "ROBOT97 " in lines
        assert "FRAme PLAne " in lines
        assert "NODes 4  ELEments 3 " in lines
        assert "LENgth=mm\tForce=N " in lines
        i = lines.index("NODes ")
        assert [l.split() for l in lines[i + 1 : i + 5]] == [
            ["1", "0", "0"],
            ["2", "0.0", "4000.0"],
            ["3", "8000.0", "4000.0"],
            ["4", "8000.0", "0.0"],
        ]
        j = lines.index("ELEments ")
        assert [l.split() for l in lines[j + 4 : j + 7]] == [
            ["1", "1", "2"],
            ["2", "2", "3"],
            ["3", "4", "3"],
        ]
        k = lines.index("PROperties ")
        assert lines[k + 1 : k + 7] == [
            ' "S355" ',
            " 1   HEA 240    ",
            ' "S355" ',
            " 2   IPE 360    ",
            ' "S355" ',
            " 3   HEA 240    ",
        ]
        s = lines.index("SUPports ")
        assert lines[s + 2 : s + 4] == [" 1  ", " 4  "]  # fixed supports: no free dofs listed
        assert lines[-1] == "END"
