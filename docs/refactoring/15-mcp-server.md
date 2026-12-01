# 15 - MCP server (`metku[mcp]`, `metku-mcp`)

## Intent
Let AI assistants (Claude Desktop, Copilot, any MCP client) call metku as tools: section
properties and drawings, a Eurocode section check, a small FEM solve, and the optimization
benchmark. Constraint: the core stays free of the MCP SDK and the server is a thin wrapper over
existing public APIs. No GUI, no state kept between calls.

## Spec
* **Packaging:** optional extra `metku[mcp]` (`mcp>=1.10,<2`, the official Python SDK), console script
  `metku-mcp` (stdio transport by default; `--transport streamable-http|sse` optional).
  `pip install metku` stays pure and never imports `mcp`.
* **Boundary:** `metku.mcp_server` is a leaf package: it may import any metku subpackage, no other
  metku module may import it or the `mcp` SDK. Enforced by an import-linter contract and by an AST
  test. Importing `metku.mcp_server` works without the SDK; `create_server()`/`main()` then fail
  with a message naming `pip install "metku[mcp]"`.
* **Layout:** `models.py` (Pydantic v2 request/response models, pydantic only), `tools.py` (pure
  functions request model -> response model, no SDK), `server.py` (FastMCP registration, the only
  SDK user), `__init__.py` (`main`, `create_server`).
* **Units:** the tool API uses explicit unit suffixes (`_mm`, `_mm2`, `_kN`, `_kNm`, `_MPa`, `_m`,
  `_N`, `_Pa`); FEM models use the SI contract of `metku.framefem.FEMModel` (m, N, Pa).
* **Tools:** `list_solvers`, `list_sections`, `section_properties` (I / RHS / SHS / CHS by
  catalogue name or dimensions, optional PNG of `draw()` with centroid, shear centre, axes; Agg
  backend), `check_section` (EN 1993-1-1 cross-section check, required `code_edition`; the edition
  is applied through the `metku.sections.design_codes` provider seam, gen2 reports "not
  implemented"), `solve_fem` (declarative `FEMModel`, 2D and 3D: nodes with `z`, 6-dof beams, space trusses; linear or second order), `run_optimizer`
  (`slp|mislp|ga|vns` on the built-in 10-bar benchmark; results carry the raw total FE-analysis
  count `n_evals`; hard limits on iterations, evaluations and wall-clock time).
* **Errors:** invalid input becomes a readable `ValueError` text (field path + message), never a
  traceback; solver failures (`FEMSolverError`, `NotImplementedError`) likewise.
* **Standards policy:** the check returns public formulas and clause numbers only; results are
  marked `validation_status = "unverified"` until a human verifies the module.

## Plan
1. Spec (this note). 2. Package skeleton, extra, console script, boundary contract and tests.
3. Tools + models. 4. In-process client tests for every tool, schema snapshot. 5. Usage docs,
changelog. Each step is one commit.

## Tests
`tests/mcp_server/`: tool functions, in-process MCP client (`create_connected_server_and_client_session`)
for every tool incl. image content, JSON-schema snapshot (`tool_schemas.json`; regenerate with
`python tests/mcp_server/test_server.py --update`), boundary AST test, import-linter contract,
subprocess test that core works with `mcp` blocked and that `metku-mcp` names the extra.

## Risks
SDK API drift (pin `>=1.10`, snapshot test notices schema change); long runs (limits + worker
thread so the protocol loop stays responsive; the thread is not killed, the solver stops at its
own deadline); optimization code under active change by other work (the tool only uses the
registry, `TenBarModel` and `OptimizationResult`).
