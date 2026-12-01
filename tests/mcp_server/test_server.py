"""In-process MCP client tests for every tool, plus the tool-schema snapshot.

Regenerate the snapshot after an intended schema change:
``PYTHONPATH=. python tests/mcp_server/test_server.py --update``.
"""

import asyncio
import base64
import json
import sys
from pathlib import Path

import pytest

pytest.importorskip("mcp")

from mcp.shared.memory import create_connected_server_and_client_session as connect  # noqa: E402

from metku.mcp_server import create_server  # noqa: E402

SNAPSHOT = Path(__file__).with_name("tool_schemas.json")
TOOLS = [
    "check_section",
    "list_sections",
    "list_solvers",
    "run_optimizer",
    "section_properties",
    "solve_fem",
]


def call(name, arguments=None):
    async def go():
        async with connect(create_server()._mcp_server) as client:
            return await client.call_tool(name, arguments or {})

    return asyncio.run(go())


def schemas() -> dict:
    async def go():
        async with connect(create_server()._mcp_server) as client:
            listing = await client.list_tools()
            return {
                t.name: {
                    "description": t.description,
                    "inputSchema": t.inputSchema,
                    "outputSchema": t.outputSchema,
                }
                for t in listing.tools
            }

    return dict(sorted(asyncio.run(go()).items()))


def test_all_tools_are_registered_with_descriptions():
    found = schemas()
    assert sorted(found) == TOOLS
    assert all(len(t["description"]) > 40 for t in found.values())


def test_list_solvers():
    res = call("list_solvers")
    assert not res.isError
    assert {"slp", "mislp", "ga", "vns"} <= {s["name"] for s in res.structuredContent["solvers"]}


def test_list_sections():
    res = call("list_sections", {"request": {"family": "HE", "contains": "200 A"}})
    assert "HE 200 A" in res.structuredContent["names"]


def test_section_properties_returns_json_and_png_image():
    res = call(
        "section_properties", {"request": {"section": {"type": "catalogue", "name": "IPE 300"}}}
    )
    assert not res.isError
    assert [c.type for c in res.content] == ["text", "image"]
    image = res.content[1]
    assert image.mimeType == "image/png"
    assert base64.b64decode(image.data)[:8] == b"\x89PNG\r\n\x1a\n"
    assert res.structuredContent["A_mm2"] == pytest.approx(5381, rel=2e-3)
    assert json.loads(res.content[0].text)["name"] == "IPE 300"


def test_section_properties_without_png():
    res = call(
        "section_properties",
        {"request": {"section": {"type": "CHS", "d_mm": 168.3, "t_mm": 5}, "render_png": False}},
    )
    assert [c.type for c in res.content] == ["text"]


def test_check_section():
    res = call(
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
    )
    out = res.structuredContent
    assert not res.isError and out["passed"] and out["validation_status"] == "unverified"
    assert out["records"][1]["quantity"] == "N_Rd"


def test_check_section_errors_are_readable():
    res = call(
        "check_section",
        {"request": {"section": {"type": "catalogue", "name": "HEA 200"}, "code_edition": "gen2"}},
    )
    assert res.isError and "not implemented" in res.content[0].text
    res = call("check_section", {"request": {"section": {"type": "catalogue", "name": "HEA 200"}}})
    assert res.isError and "code_edition" in res.content[0].text
    assert "Traceback" not in res.content[0].text


def test_solve_fem():
    model = {
        "nodes": [{"id": 1, "x": 0.0, "y": 0.0}, {"id": 2, "x": 2.0, "y": 0.0}],
        "materials": [{"id": 1, "youngs_modulus": 210e9}],
        "sections": [{"id": 1, "area": 1e-3}],
        "elements": [
            {"id": 1, "kind": "truss", "node_i": 1, "node_j": 2, "section": 1, "material": 1}
        ],
        "supports": [{"node": 1, "fixed": ["ux", "uy"]}, {"node": 2, "fixed": ["uy"]}],
        "load_cases": [{"id": 1, "nodal_loads": [{"node": 2, "fx": 1e5}]}],
    }
    res = call("solve_fem", {"request": {"model": model}})
    assert not res.isError
    assert res.structuredContent["results"]["1"]["displacements"]["2"]["ux"] == pytest.approx(
        1e5 * 2 / (210e9 * 1e-3)
    )
    bad = call("solve_fem", {"request": {"model": {**model, "supports": []}}})
    assert bad.isError and "cannot be solved" in bad.content[0].text


def test_run_optimizer():
    res = call("run_optimizer", {"request": {"solver": "slp", "max_iterations": 5, "seed": 1}})
    out = res.structuredContent
    assert not res.isError and out["n_fe_analyses"] >= out["n_distinct_designs"] > 0
    assert out["area_unit"] == "in2" and out["reference_optimum"] == 5060.85


def test_run_optimizer_rejects_unbounded_runs():
    res = call("run_optimizer", {"request": {"solver": "ga", "max_iterations": 10**6}})
    assert res.isError and "max_iterations" in res.content[0].text


def test_stdio_server_process_answers_requests():
    from mcp import ClientSession, StdioServerParameters
    from mcp.client.stdio import stdio_client

    params = StdioServerParameters(
        command=sys.executable,
        args=["-m", "metku.mcp_server"],
        cwd=Path(__file__).resolve().parents[2],
    )

    async def go():
        async with stdio_client(params) as (read, write), ClientSession(read, write) as session:
            await session.initialize()
            tools = [t.name for t in (await session.list_tools()).tools]
            res = await session.call_tool("list_sections", {"request": {"contains": "IPE 300"}})
            check = await session.call_tool(
                "check_section",
                {
                    "request": {
                        "section": {"type": "catalogue", "name": "IPE 300"},
                        "code_edition": "gen1",
                        "N_Ed_kN": -100,
                    }
                },
            )
            return tools, res.structuredContent["names"], check.isError

    async def guarded():
        return await asyncio.wait_for(go(), 120)

    tools, names, check_failed = asyncio.run(guarded())
    assert sorted(tools) == TOOLS and names == ["IPE 300"] and not check_failed


def test_tool_schemas_match_the_snapshot():
    expected = json.loads(SNAPSHOT.read_text(encoding="utf-8"))
    assert schemas() == expected, (
        "tool schema changed; if intended run: python tests/mcp_server/test_server.py --update"
    )


if __name__ == "__main__":
    if "--update" in sys.argv:
        SNAPSHOT.write_text(
            json.dumps(schemas(), indent=2, sort_keys=True) + "\n", encoding="utf-8"
        )
        print("wrote", SNAPSHOT.name)


def test_solve_fem_3d_through_the_client():
    from test_tools import _cantilever_3d

    res = call("solve_fem", {"request": {"model": _cantilever_3d()}})
    assert not res.isError
    tip = res.structuredContent["results"]["1"]["displacements"]["2"]
    assert tip["uz"] == pytest.approx(-1e3 * 8 / (3 * 210e9 * 2e-5), rel=1e-9)
