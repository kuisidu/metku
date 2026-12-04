"""End-to-end smoke test of the metku MCP server over stdio.

Launches ``metku-mcp`` (from the active environment) with the official MCP Python SDK client, calls
every tool and prints a PASS/FAIL table. Returned PNG images are saved to ``--out`` (default: a
``metku_mcp_smoke`` folder in the system temp directory).

    pip install -e ".[mcp]"
    python examples/mcp_smoke_test.py

Exit code 0 when every check passes. Use ``--module`` to start ``python -m metku.mcp_server``
instead of the console script.
"""

from __future__ import annotations

import argparse
import asyncio
import base64
import json
import shutil
import sys
import tempfile
import time
from pathlib import Path

from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client

E, L, P = 210e9, 2.0, 1e3
IZ, IY = 1e-4, 2e-5


def _beam_model(three_d: bool) -> dict:
    nodes = [{"id": 1, "x": 0.0, "y": 0.0}, {"id": 2, "x": L, "y": 0.0}]
    section = {"id": 1, "area": 1e-2, "inertia": IZ}
    fixed = ["ux", "uy", "rz"]
    load = {"node": 2, "fy": -P}
    if three_d:
        for n in nodes:
            n["z"] = 0.0
        section |= {"inertia_y": IY, "torsion_constant": 1e-5}
        fixed = ["ux", "uy", "uz", "rx", "ry", "rz"]
        load = {"node": 2, "fy": -P, "fz": -P}
    return {
        "nodes": nodes,
        "materials": [{"id": 1, "youngs_modulus": E}],
        "sections": [section],
        "elements": [
            {"id": 1, "kind": "beam", "node_i": 1, "node_j": 2, "section": 1, "material": 1}
        ],
        "supports": [{"node": 1, "fixed": fixed}],
        "load_cases": [{"id": 1, "nodal_loads": [load]}],
    }


def _close(a: float, b: float, rel: float = 1e-6) -> bool:
    return abs(a - b) <= rel * abs(b)


class Runner:
    def __init__(self, session: ClientSession, out: Path) -> None:
        self.session, self.out, self.rows = session, out, []

    async def check(self, label: str, tool: str, args: dict, verify, timeout: float = 180):
        t0 = time.perf_counter()
        try:
            res = await asyncio.wait_for(self.session.call_tool(tool, args), timeout)
            if res.isError:
                raise AssertionError(f"tool error: {res.content[0].text[:200]}")
            detail = verify(res)
            status = "PASS"
        except Exception as exc:  # noqa: BLE001 - report every failure, keep going
            status, detail = "FAIL", f"{type(exc).__name__}: {exc}"[:200]
        self.rows.append((label, tool, status, time.perf_counter() - t0, str(detail or "")))

    def save_png(self, res, name: str) -> str:
        image = next(c for c in res.content if c.type == "image")
        data = base64.b64decode(image.data)
        assert data[:8] == b"\x89PNG\r\n\x1a\n", "not a PNG"
        path = self.out / name
        path.write_bytes(data)
        return f"saved {path.name} ({len(data)} bytes)"


async def run(params: StdioServerParameters, out: Path) -> list:
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()
    async with stdio_client(params) as (read, write), ClientSession(read, write) as session:
        await asyncio.wait_for(session.initialize(), 120)
        startup = time.perf_counter() - t0
        r = Runner(session, out)
        r.rows.append(("server start + initialize", "-", "PASS", startup, ""))

        names = sorted(t.name for t in (await session.list_tools()).tools)
        expected = [
            "check_section",
            "list_sections",
            "list_solvers",
            "run_optimizer",
            "section_properties",
            "solve_fem",
        ]
        r.rows.append(("list tools", "-", "PASS" if names == expected else "FAIL", 0.0, str(names)))

        def solvers_ok(x):
            found = {s["name"] for s in x.structuredContent["solvers"]}
            assert {"slp", "mislp", "ga", "vns"} <= found, found
            return f"{len(found)} solvers"

        def sections_ok(x):
            assert "HE 200 A" in x.structuredContent["names"]
            return f"{x.structuredContent['total_matching']} match"

        await r.check("list solvers", "list_solvers", {}, solvers_ok)
        await r.check(
            "list sections (HE 200 A)",
            "list_sections",
            {"request": {"family": "HE", "contains": "200 A"}},
            sections_ok,
        )

        def props(x):
            assert _close(x.structuredContent["A_mm2"], 5381, 2e-3), x.structuredContent["A_mm2"]
            return f"A={x.structuredContent['A_mm2']:.0f} mm2; " + r.save_png(x, "ipe300.png")

        await r.check(
            "section properties IPE 300 + PNG",
            "section_properties",
            {"request": {"section": {"type": "catalogue", "name": "IPE 300"}}},
            props,
        )
        await r.check(
            "section properties CHS by dimensions + PNG",
            "section_properties",
            {"request": {"section": {"type": "CHS", "d_mm": 168.3, "t_mm": 5}}},
            lambda x: r.save_png(x, "chs168_5.png"),
        )

        def section_check(x):
            s = x.structuredContent
            assert s["code_edition"] == "gen1" and s["validation_status"] == "unverified"
            return f"class {s['section_class']}, max utilization {s['max_utilization']:.3f}"

        await r.check(
            "section check HEA 200, code_edition=gen1",
            "check_section",
            {
                "request": {
                    "section": {"type": "catalogue", "name": "HEA 200"},
                    "code_edition": "gen1",
                    "N_Ed_kN": -300,
                    "M_Ed_y_kNm": 50,
                    "V_Ed_kN": 40,
                }
            },
            section_check,
        )

        def tip(x, key, expected):
            u = x.structuredContent["results"]["1"]["displacements"]["2"][key]
            assert _close(u, expected), f"{key}={u:.6e}, expected {expected:.6e}"
            return f"{key}={u:.4e} m (PL^3/3EI={expected:.4e})"

        await r.check(
            "FEM 2D cantilever vs PL^3/3EI",
            "solve_fem",
            {"request": {"model": _beam_model(False)}},
            lambda x: tip(x, "uy", -P * L**3 / (3 * E * IZ)),
        )

        def fem3d(x):
            return (
                tip(x, "uy", -P * L**3 / (3 * E * IZ))
                + "; "
                + tip(x, "uz", -P * L**3 / (3 * E * IY))
            )

        await r.check(
            "FEM 3D cantilever vs PL^3/3EI (both axes)",
            "solve_fem",
            {"request": {"model": _beam_model(True)}},
            fem3d,
        )

        def optimizer(x):
            s = x.structuredContent
            assert s["n_fe_analyses"] >= s["n_distinct_designs"] > 0 and len(s["areas"]) == 10
            return (
                f"objective={s['objective']:.1f} {s['objective_unit']} "
                f"(ref {s['reference_optimum']}), FE analyses={s['n_fe_analyses']}, "
                f"distinct={s['n_distinct_designs']}, stop={s['stop_reason']}"
            )

        for solver in ("slp", "mislp", "ga", "vns"):
            await r.check(
                f"10-bar optimizer {solver}",
                "run_optimizer",
                {
                    "request": {
                        "solver": solver,
                        "max_iterations": 5,
                        "max_evaluations": 300,
                        "max_time_s": 20,
                        "seed": 1,
                    }
                },
                optimizer,
            )

        # Negative cases: the server must answer with readable errors, never hang or crash.
        for label, tool, args, text in (
            (
                "error: gen2 not implemented",
                "check_section",
                {
                    "request": {
                        "section": {"type": "catalogue", "name": "HEA 200"},
                        "code_edition": "gen2",
                    }
                },
                "not implemented",
            ),
            (
                "error: optimizer limit exceeded",
                "run_optimizer",
                {"request": {"solver": "ga", "max_iterations": 10**6}},
                "max_iterations",
            ),
        ):
            t1 = time.perf_counter()
            res = await asyncio.wait_for(session.call_tool(tool, args), 60)
            ok = (
                res.isError
                and text in res.content[0].text
                and "Traceback" not in res.content[0].text
            )
            r.rows.append((label, tool, "PASS" if ok else "FAIL", time.perf_counter() - t1, ""))
        return r.rows


def _can_run(exe: str) -> bool:
    import subprocess

    try:
        subprocess.run([exe, "--help"], capture_output=True, timeout=120, check=True)
    except (OSError, subprocess.SubprocessError):
        return False
    return True


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", type=Path, default=Path(tempfile.gettempdir()) / "metku_mcp_smoke")
    parser.add_argument("--module", action="store_true", help="start python -m metku.mcp_server")
    parser.add_argument("--command", help="server executable (default: metku-mcp next to python)")
    args = parser.parse_args()

    if args.module:
        params = StdioServerParameters(command=sys.executable, args=["-m", "metku.mcp_server"])
    else:
        exe = args.command or shutil.which("metku-mcp", path=str(Path(sys.executable).parent))
        exe = exe or shutil.which("metku-mcp")
        if exe is None:
            print('metku-mcp not found; run: pip install -e ".[mcp]"', file=sys.stderr)
            return 2
        params = StdioServerParameters(command=exe, args=[])
        if not _can_run(exe):
            print(f"{exe} cannot be started (blocked?); falling back to python -m metku.mcp_server")
            params = StdioServerParameters(command=sys.executable, args=["-m", "metku.mcp_server"])
    print(f"server: {params.command} {' '.join(params.args)}")

    rows = asyncio.run(asyncio.wait_for(run(params, args.out), 900))
    width = max(len(r[0]) for r in rows)
    print(f"\n{'check':<{width}}  result  time_s  detail")
    for label, _tool, status, secs, detail in rows:
        print(f"{label:<{width}}  {status:<6}  {secs:6.2f}  {detail}")
    failed = [r for r in rows if r[2] != "PASS"]
    print(f"\n{len(rows) - len(failed)}/{len(rows)} passed; images in {args.out}")
    print(json.dumps({"failed": [r[0] for r in failed]}))
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
