"""FastMCP registration of the metku tools. The only module that uses the MCP SDK."""

from __future__ import annotations

import contextlib
import json
import sys
from collections.abc import Callable
from typing import Any

import anyio.to_thread
from mcp.server.fastmcp import FastMCP
from mcp.types import CallToolResult, ImageContent, TextContent

from metku.mcp_server import tools
from metku.mcp_server.models import (
    ListSectionsRequest,
    ListSectionsResponse,
    ListSolversResponse,
    RunOptimizerRequest,
    RunOptimizerResponse,
    SectionCheckRequest,
    SectionCheckResponse,
    SectionPropertiesRequest,
    SolveFemRequest,
    SolveFemResponse,
)

INSTRUCTIONS = (
    "metku: structural engineering calculations (steel sections, Eurocode section check, 2D/3D "
    "frame and truss FEM, optimization benchmark). All tools are stateless. Units are in the field "
    "names. Results are unverified aids, not a substitute for engineering judgement."
)


def _call_quietly(fn: Callable[..., Any], *args: Any) -> Any:
    # Legacy metku code prints; on the stdio transport stdout carries the protocol, so any
    # stray print must go to stderr (the transport holds its own handle on the real stdout).
    with contextlib.redirect_stdout(sys.stderr):
        return fn(*args)


async def _offload(fn: Callable[..., Any], *args: Any) -> Any:
    """Run a blocking tool in a worker thread so the protocol loop stays responsive."""
    return await anyio.to_thread.run_sync(_call_quietly, fn, *args)


def build_server() -> FastMCP:
    tools.warm_up()
    mcp = FastMCP("metku", instructions=INSTRUCTIONS)

    @mcp.tool(
        description=(
            "Discovery: list the optimizers registered in metku (name, description, whether they "
            "handle discrete variables, gradient based, stochastic) and which of them run_optimizer "
            "accepts."
        )
    )
    async def list_solvers() -> ListSolversResponse:
        return await _offload(tools.list_solvers)

    @mcp.tool(
        description=(
            "Discovery: list catalogue steel section names (IPE, HE, RHS, SHS, CHS), optionally "
            "filtered by family or text, e.g. contains='300'. Names can be used in section_properties "
            "and check_section."
        )
    )
    async def list_sections(request: ListSectionsRequest) -> ListSectionsResponse:
        return await _offload(tools.list_sections, request)

    @mcp.tool(
        description=(
            "Properties of a steel I, RHS, SHS or CHS section given by catalogue name or dimensions "
            "(mm): area, second moments, section moduli, radii of gyration, torsion constant, shear "
            "area, mass per metre, centroid and shear centre. Optionally returns a PNG drawing with "
            "centroid, shear centre and axes."
        )
    )
    async def section_properties(request: SectionPropertiesRequest) -> CallToolResult:
        props, png = await _offload(tools.section_properties, request)
        data = props.model_dump(mode="json")
        content: list[Any] = [TextContent(type="text", text=json.dumps(data, indent=2))]
        if png is not None:
            import base64

            content.append(
                ImageContent(
                    type="image", mimeType="image/png", data=base64.b64encode(png).decode("ascii")
                )
            )
        return CallToolResult(content=content, structuredContent=data)

    @mcp.tool(
        description=(
            "Eurocode EN 1993-1-1 cross-section check (class, N, V, M resistances and utilization) "
            "of a steel section. code_edition ('gen1' or 'gen2') is required and never assumed; gen2 "
            "is not implemented yet. Forces in kN / kNm, tension positive. Simplified (linear "
            "interaction, no member buckling); results are marked unverified."
        )
    )
    async def check_section(request: SectionCheckRequest) -> SectionCheckResponse:
        return await _offload(tools.check_section, request)

    @mcp.tool(
        description=(
            "Solve a declarative 2D or 3D frame/truss FEM model (metku FEMModel, SI units: m, N, Pa, "
            "N*m) with the native solver. Linear or second-order analysis; returns displacements, "
            "support reactions and member end forces per load case / combination. 3D: give every node "
            "a z coordinate; beams then need inertia (I_z), inertia_y and torsion_constant, supports "
            "may fix ux, uy, uz, rx, ry, rz, loads may use fz, mx, my, mz and beams may set "
            "orientation. Without z the model is 2D (ux, uy, rz; fx, fy, mz)."
        )
    )
    async def solve_fem(request: SolveFemRequest) -> SolveFemResponse:
        return await _offload(tools.solve_fem, request)

    @mcp.tool(
        description=(
            "Run a named optimizer (slp, mislp, ga, vns) on the built-in classic 10-bar truss "
            "benchmark (continuous imperial variant or thesis SI catalogue variant). Reports the "
            "raw total number of FE analyses. Bounded by max_iterations, max_evaluations (ga) and "
            "max_time_s."
        )
    )
    async def run_optimizer(request: RunOptimizerRequest) -> RunOptimizerResponse:
        return await _offload(tools.run_optimizer, request)

    return mcp
