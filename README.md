# metku

**metku** is a Python backend library for the analysis, Eurocode design and optimization of
steel structures (frames and trusses), with timber as a secondary material. It is written for
structural engineers who work with scripts and notebooks. There is no GUI, web interface or CLI.

> **Status: pre-1.0 refactoring branch.** The public API is unstable and will change without
> notice. There is **no PyPI release yet**; `pip install metku` does not install this library
> from a release. Much of what is described below as the target architecture is *planned*, not
> implemented. See [Status of features](#status-of-features).

## Disclaimer

metku is provided under the MIT licence without warranty. **Results must be verified by a
qualified structural engineer** before they are used for a real structure. No design module is
marked as verified yet; only humans may mark a module verified, after checking it against an
independent source. See [docs/disclaimer.md](docs/disclaimer.md).

## Target architecture (v1.0)

Defined in [docs/refactoring/02-spec.md](docs/refactoring/02-spec.md). Layers, lowest first:
base, materials, sections, eurocodes, members/joints, raami, problems. `fem` and `optimization`
are independent. Import rules are enforced with import-linter.

| Module | Purpose |
|---|---|
| `units`, `models` | User-selectable units converted at the public API boundary only (internals use plain floats); Pydantic v2 models with JSON round-trip. |
| `materials`, `sections` | Steel (S235-S700), stainless steel and timber; steel I/RHS/SHS/CHS, welded I and box, cold-formed sections; catalogues as bundled data. |
| `eurocodes` | Explicit `gen1` (2005) and `gen2` editions plus `common`; national parameters as `NationalAnnex` objects (Finnish annex for 1.0). |
| `members`, `joints` | Member design (steel, timber secondary) returning calculation records. `joints.toolbox`: public building-block resistances (bolts, welds, plate bearing, EN 1993-1-8 components). Standard-guided joints only where the standard is clear: plane RHS truss joints, end plate, fin plate, column base. |
| `fem` | `FEMSolver` protocol; native solver (first-order, P-delta, buckling) as default; OpenSees adapter as optional extra. |
| `raami` | The single framework (2D and 3D in one model) for frames and trusses; replaces `frame2d`/`truss2d`. |
| `optimization`, `problems` | Generic optimization core with no domain imports; structural problems and benchmarks in `problems`. |
| `cost` | Optional add-on for fabrication cost. |
| `reports`, `plotting` | Planned renderers for calculation records (Markdown/HTML/LaTeX source/PDF) and matplotlib plots. |

Out of scope for 1.0: design of 3D (space) truss joints and connection types without a clear
standard procedure. Users can build those from the toolbox.

## Status of features

The code on this branch is a mid-refactoring snapshot, so package names differ from the target:
`structures` (future `members`/`joints`), `framefem` (future `fem`), `optimization_problems`
(future `problems`), and `frame2d`/`truss2d` (legacy, to be deleted).

| Area | State |
|---|---|
| `raami` frame/truss modelling, native FEM, member checks | Exists; covered by characterization and analytical tests; API unstable |
| Eurocode `gen1` modules (EN 1990-1995 parts) | Exist under `metku/eurocodes/gen1`; unverified |
| Optimization solvers and benchmarks | Exist; being separated from domain code |
| `gen2` editions, `NationalAnnex`, `FEMSolver` protocol, `units`/`models` layer, `reports`, `plotting`, `joints.toolbox` | Planned; see [docs/refactoring/03-plan.md](docs/refactoring/03-plan.md) |
| Calculation-record output with validation status | Planned |

## Installation

Requires Python >= 3.12. There is no release on PyPI yet; install from a clone:

```bash
git clone https://github.com/kuisidu/metku.git
cd metku
git checkout metku-refactoring-v1.0
pip install -e .
```

Core dependencies are numpy, scipy, pandas, matplotlib, pydantic and pint. Optional extras
(defined in `pyproject.toml`):

| Extra | Contents |
|---|---|
| `experimental` | Legacy/optimization code: deap, ortools, treelib, colorama, openpyxl, xlsxwriter, sympy, pygame, pyautocad |
| `gurobi` | gurobipy |
| `opensees` | openseespy |
| `docs` | mkdocs, mkdocs-material, mkdocstrings |
| `dev` | pytest, ruff, mypy, import-linter, build and type stubs |

Example: `pip install -e ".[experimental,dev]"`.

## Quick start

No stable public API exists yet, so this is a snapshot of what runs today with `raami`
(the API may change). It analyses a portal frame and prints member utilization ratios:

```python
from metku.raami.raami import *
from metku.sections.steel.RHS import RHS

section = RHS(200, 200, 6)  # b, h, t [mm]
f = Raami()

L, H = 5000.0, 2000.0  # [mm]
for xy in [[0.0, 0.0], [0.0, H], [L, H], [L, 0.0]]:
    f.add(FrameNode(xy))

f.add(SteelFrameMember(nodes=f.nodes[:2], section=section, mem_type="column", nel=6))
f.add(SteelFrameMember(nodes=f.nodes[1:3], section=section, mem_type="beam", nel=6, hinges=[True, True]))
f.add(SteelFrameMember(nodes=f.nodes[2:4], section=section, mem_type="column", nel=6))

f.add(FixedSupport(f.nodes[0]))
f.add(FixedSupport(f.nodes[-1]))

f.add(LineLoad(f.members[1], [-20, -20], "y", coord_sys="local", load_id=0, ltype="snow", name="Snow"))
f.add(LoadCombination(comb_id=2, comb_type="ULS", load_cases=list(f.load_cases.values())))
f.load_combs[2].combine_loads()

f.generate_fem()
f.structural_analysis(load_id=2, support_method="REM")
f.design_members(load_id=2)
f.print_member_utilization()
```

More scripts are in [metku/examples](metku/examples); some are stale (see
[docs/refactoring/04-baseline.md](docs/refactoring/04-baseline.md)). The output is an
illustration, not a verified design.

## Eurocode editions

The library never picks a Eurocode edition implicitly. The target API requires an explicit
`gen1` (2005 generation) or `gen2` (second generation) choice, together with a national annex
(Finnish annex for 1.0), and every result records both. `gen1` is completed and stabilised
before `gen2`, which is added incrementally per part. Some legacy code paths still use `gen1`
implicitly; making the choice explicit is part of the refactoring plan. See
[docs/concepts/eurocode-editions.md](docs/concepts/eurocode-editions.md).

## Licensed standards policy

Eurocode PDFs (for example from SFS) are licensed and are kept outside this repository. No
verbatim standard text or tables are committed. AI tools must never read, summarise, OCR or mine
them. Calculations are verified by humans using checklists, cited public worked examples and
manufacturer tables, and only a human may mark a module as verified. `gen2` is implemented only
from formulas supplied by a human, per part.

## Development

```bash
pip install -e ".[dev]"
python -m pytest tests -q        # tests; legacy tests also live in metku/**/test_*.py
ruff check .
ruff format --check .
mypy                             # strict for the allowlisted modules in pyproject.toml
lint-imports                     # layering contracts from the spec
pip install -e ".[docs]" && mkdocs serve   # documentation
```

CI is planned for Python 3.12-3.15 on Windows, Linux and macOS. See
[CONTRIBUTING.md](CONTRIBUTING.md) and [CODE_OF_CONDUCT.md](CODE_OF_CONDUCT.md).

## Documentation and project records

- [docs/refactoring/01-intent.md](docs/refactoring/01-intent.md): intent
- [docs/refactoring/02-spec.md](docs/refactoring/02-spec.md): specification
- [docs/refactoring/03-plan.md](docs/refactoring/03-plan.md): work plan
- [docs/refactoring/04-baseline.md](docs/refactoring/04-baseline.md): test baseline
- [CODE_MAP.md](CODE_MAP.md): current code structure
- [CHANGELOG.md](CHANGELOG.md): changes and migration notes

## Authors

Kristo Mela, Jaakko Huusko and Viktor Haimi. Issues and source:
<https://github.com/kuisidu/metku>.

## Licence

[MIT](LICENSE).
