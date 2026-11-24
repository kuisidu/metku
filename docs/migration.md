# Migration to 1.0

!!! info "Stub"
    v1.0.0 is a clean break from 0.x: no deprecation shims or aliases. This page is seeded from
    breaking changes known so far and will be completed with `CHANGELOG.md` ("Migration from 0.x")
    before release.

## Packages and imports

| 0.x | 1.0 |
|---|---|
| `metku.eurocodes.en1993...` (and `en1991`, `en1992`, `en1994`, `en1995`) | `metku.eurocodes.gen1.en1993...` (etc.) |
| `from metku.frame2d.frame2d import *` | removed; `raami` is the only framework, no wildcard imports |
| `frame2d`, `truss2d` | removed after porting to `raami` |
| `metku.framefem` | `metku.fem` (`FEMSolver` Protocol, native solver, optional OpenSees) |
| `metku.structures` | `metku.members` and `metku.joints` |
| `metku.optimization_problems` | `metku.problems` (generic algorithms stay in `metku.optimization`) |
| `metku.profiles`, `metku.design` | merged into `metku.sections` |

## Behaviour

- A Eurocode edition (`code_edition`, `gen1` or `gen2`) must be given explicitly; nothing is assumed.
- National parameters come from explicit `NationalAnnex` objects (FI for 1.0).
- Units are handled at the public API boundary only.
- Checks return calculation records with a validation status instead of bare numbers.
- Only names in the documented public API are stable.

!!! note
    Targets above follow the refactoring plan; names are final only once the corresponding work package
    has landed.
