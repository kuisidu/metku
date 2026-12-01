# MCP server (`metku-mcp`)

`metku-mcp` exposes a few stateless metku calculations as [Model Context Protocol](https://modelcontextprotocol.io)
tools, so an AI assistant (Claude Desktop, GitHub Copilot, any MCP client) can call them. It is an
**optional extra**: the core library never imports it or the MCP SDK.

```
pip install "metku[mcp]"        # from a checkout: pip install -e ".[mcp]"
metku-mcp                       # stdio transport (default)
metku-mcp --transport streamable-http --host 127.0.0.1 --port 8000
```

Without the extra, `metku-mcp` exits with a message naming `pip install "metku[mcp]"`.

## Client configuration

Claude Desktop (`claude_desktop_config.json`), VS Code / Copilot (`.vscode/mcp.json`, with the
top-level key `servers` instead of `mcpServers`):

```json
{
  "mcpServers": {
    "metku": { "command": "metku-mcp", "args": [] }
  }
}
```

If `metku-mcp` is not on the `PATH`, point `command` at the script inside the environment where the
extra is installed (`<venv>/bin/metku-mcp` or `<venv>\Scripts\metku-mcp.exe`), or launch it with
that environment's interpreter: `{"command": "<venv>/bin/python", "args": ["-m", "metku.mcp_server"]}`.

VS Code / Copilot (`.vscode/mcp.json`) with an explicit interpreter, which also works where `.exe`
launchers are blocked by policy:

```json
{
  "servers": {
    "metku": { "type": "stdio", "command": "<venv>/bin/python", "args": ["-m", "metku.mcp_server"] }
  }
}
```

## Trying it

```
python examples/mcp_smoke_test.py            # starts the server over stdio, calls every tool, prints PASS/FAIL
python examples/mcp_smoke_test.py --module   # start `python -m metku.mcp_server` instead of the script
npx @modelcontextprotocol/inspector metku-mcp
npx @modelcontextprotocol/inspector --cli <venv>/bin/python -m metku.mcp_server --method tools/list
```

The extra pins the official SDK to `mcp<2` (SDK 2.x renamed `FastMCP`).

## Tools

| Tool | What it does |
|---|---|
| `list_solvers` | optimizers registered in metku and which ones `run_optimizer` accepts |
| `list_sections` | catalogue names (IPE, HE, RHS, SHS, CHS), filter by family / text |
| `section_properties` | properties of an I / RHS / SHS / CHS section (catalogue name or dimensions) and a PNG drawing with centroid, shear centre and axes |
| `check_section` | EN 1993-1-1 cross-section check; `code_edition` (`gen1`/`gen2`) is required, `gen2` is not implemented yet |
| `solve_fem` | linear or second-order solve of a declarative `FEMModel` with the native solver, **2D and 3D** (frames and space trusses; SI units) |
| `run_optimizer` | `slp`, `mislp`, `ga` or `vns` on the built-in 10-bar truss benchmark; reports the raw total number of FE analyses |

Every tool takes one `request` object; units are in the field names (`h_mm`, `N_Ed_kN`,
`M_Ed_y_kNm`, ...). The FEM model uses SI units (m, N, Pa, N*m). The JSON schemas are pinned in
`tests/mcp_server/tool_schemas.json`.

Example arguments of `check_section`:

```json
{"request": {"section": {"type": "catalogue", "name": "HEA 200"}, "code_edition": "gen1",
             "N_Ed_kN": -300, "M_Ed_y_kNm": 50, "V_Ed_kN": 40}}
```

## Limits and errors

* `solve_fem` dimension: a model is 3D iff all nodes have `z`. 3D beams need `inertia` (I_z),
  `inertia_y` and `torsion_constant`; supports may fix `ux, uy, uz, rx, ry, rz`; nodal loads may use
  `fz, mx, my, mz`; `orientation` sets the local z of a beam. Results carry 3D displacements,
  reactions and member forces (`N, V, Vz, T, M, My`, each as start/end). Example, cantilever along x
  with a tip load in -z: `uz = -P L^3 / (3 E I_y)`.

* `run_optimizer`: `max_iterations` <= 300, `max_evaluations` <= 20000 (enforced by `ga`),
  `max_time_s` <= 300; the solver stops at its deadline. Tools run in a worker thread.
* `solve_fem`: at most 2000 elements.
* Invalid input returns a tool error with a readable message (field path and reason), never a
  traceback.

## Scope and caveats

Tools are stateless: nothing is kept between calls. The section check is simplified (class, N, V,
M, linear interaction N + My + Mz; no member buckling) and its results are marked
`validation_status = "unverified"` until a human verifies the module (see
[Verification](concepts/verification.md)). Only public numbers and clause references are used. The
design is described in `docs/refactoring/15-mcp-server.md` (repository only).
