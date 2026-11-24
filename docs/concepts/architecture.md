# Architecture

metku is a single Python package (`metku`) organised in layers with enforced import boundaries
(checked with import-linter). The boundaries make it possible to split the package later.

!!! note
    This describes the **target** architecture of v1.0. Module names below are the planned ones; some
    still carry their 0.x names (for example `framefem` becomes `fem`, `structures` becomes
    `members`/`joints`) until the refactoring is complete.

```mermaid
flowchart TD
    base[units, settings, helpers, models]
    materials --> sections --> eurocodes
    eurocodes --> mj[members, joints]
    mj --> raami
    fem[fem: FEMSolver, native, opensees] --> raami
    raami --> problems
    optimization --> problems
    cost -.optional.-> mj
    raami --> plotting
    eurocodes --> reports
```

## Modules and what they may import

| Module | Purpose | May import |
|---|---|---|
| `units`, `settings`, `helpers`, `models` | foundations | nothing in metku |
| `materials` | steel, stainless steel, timber | base |
| `sections` | cross-sections and their properties | materials, base |
| `eurocodes` | `common`, `gen1`, `gen2`, national annex | materials, base |
| `reports` | render calculation records | base |
| `cost` | optional cost add-on | base |
| `members`, `joints` | member design; joint toolbox and standard-guided joints | eurocodes, sections, materials, cost (optional), reports, base |
| `fem` | `FEMSolver` Protocol, native solver, optional OpenSees adapter | base |
| `raami` | the framework (2D and 3D in one model) | members, joints, sections, materials, eurocodes, fem interface, base |
| `plotting` | matplotlib visualisation | raami, fem results, base |
| `optimization` | generic optimization algorithms | helpers only |
| `problems` | structural optimization problems and benchmarks | optimization, raami, members, joints, cost |

Nothing imports `examples`.

## Design scope

- **Member design** (required): steel members, timber secondary; ULS/SLS checks return calculation records.
- **Connection toolbox** (`metku.joints.toolbox`): stateless building-block resistances (bolts, welds,
  plate bearing, EN 1993-1-8 components) so users can compose their own connection tools.
- **Standard-guided joints**: plane RHS truss joints, end plate, fin plate, column base.
- **Out of scope for 1.0**: 3D truss joint design and connections without a clear standard procedure.

## Public API

Only documented names (`__all__` and the [API reference](../reference/index.md)) are public. Everything
else may change without notice. Semantic versioning applies from 1.0. There are no import-time side
effects; dependencies are passed through constructors or Protocols.

## FEM

The framework talks to a solver only through the `FEMSolver` Protocol. The native solver is the
default; OpenSees is an optional extra. Native solver capabilities planned for 1.0: first-order, P-delta
and buckling analysis.
