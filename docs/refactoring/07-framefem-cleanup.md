# 07 – framefem cleanup plan (needs approval before any deletion)

Status: **plan only**. Nothing below has been deleted. Authority: user, "free hand to refactor and
modularize, including the legacy framefem implementation".

## 1. Current state (`metku/framefem`, ~5 600 lines)

| Module | Lines | Role | Layer |
|---|---|---|---|
| `interface.py` | 462 | `FEMModel`, results, `FEMSolver` Protocol, StrEnums | **new, keep** |
| `native.py`, `native3d.py` | 417, 367 | `NativeSolver` (linear, P-delta, buckling; 2D+3D) | **new, keep** |
| `opensees.py` | 392 | optional `OpenSeesSolver` | **new, keep** |
| `adapter.py` | 250 | legacy `FrameFEM` <-> `FEMModel` (2D only; 3D raises) | bridge, temporary |
| `framefem.py` | 1817 | legacy mutable `FrameFEM`, `FEMNode`, `Element`, `Section`, `Support`, loads, load cases | **legacy** |
| `elements/ebbeam.py` | 1059 | `EBBeam`, `EBBeam3D` (3D cannot be analysed: missing `It`) | legacy |
| `elements/eb_semi_rigid_beam.py` | 322 | `EBSemiRigidBeam` | legacy |
| `elements/rod.py`, `springs.py` | 163, 142 | `Rod`, spring elements | legacy |
| `loads/`, `sections/` | 60, 74, 26 | duplicate class names of `framefem.py` (broken bare imports) | dead |
| `__init__.py` | 10 | re-exports legacy names | legacy |

## 2. What the new path already supersedes (tested)

| Legacy capability | Replacement | Evidence |
|---|---|---|
| 2D linear beam/rod analysis | `NativeSolver.solve_linear` | `test_fem_interface*.py`, analytic benchmarks, legacy-vs-native comparison via adapter |
| 3D linear analysis | `native3d` | `test_fem_interface_3d*.py`, OpenSees cross-check (1e-13) |
| End releases, semi-rigid springs | `Element.end_springs` / `end_rotational_stiffness` | tests in `test_fem_interface_3d_full.py` |
| P-delta, buckling (legacy code unreliable) | `solve_second_order`, `buckling` | Euler benchmarks, OpenSees cross-check |
| Supports, support_method ZERO/REM, point/line loads, load cases, combinations | `FEMModel` fields + `fem_bridge.FEMModelBuilder` | raami analytic tests |
| Reactions, member end forces | `LinearResults` | raami tests |
| Swappable backend | `FEMSolver` Protocol (+ OpenSees) | `test_opensees_crosscheck.py` |

## 3. Who still uses legacy framefem

| User | Legacy objects used | Status |
|---|---|---|
| `metku/raami/*` | **none** (only `interface`, `native`) | done |
| `metku/frame2d`, `metku/truss2d` | `FrameFEM`, elements, `FEMNode` | deleted at G5 |
| `metku/structures/timber/timber_member.py` | `FEMNode`, `EBBeam`, `EBSemiRigidBeam`, `Rod` | blocked until timber is decoupled from framefem |
| `metku/optimization_problems/results/result_exporter.py` | `from metku.framefem.framefem import *` | wildcard import; needs fix |
| `metku/tests/test_framefem.py` | legacy API | legacy test, goes with legacy code |
| `tests/fem_and_optcore/test_framefem_reference.py`, `test_ten_bar_benchmark.py` | legacy `FrameFEM`, `EBBeam`, `Rod` | characterization tests; the analytic references stay, the legacy-run part is rewritten on `NativeSolver` |
| `adapter.py` and tests in `test_fem_interface*.py` | legacy -> `FEMModel` | exists only to compare old vs new |
| `framefem/loads`, `framefem/sections` | nothing | dead |

## 4. Recommendation

**Delete (no remaining users):**
- `framefem/loads/`, `framefem/sections/` (duplicates, broken imports).
- `elements/springs.py` if the grep in step 1 confirms no importer.
- `EBBeam3D` (unusable; replaced by native 3D).

**Keep:** `interface.py`, `native.py`, `native3d.py`, `opensees.py`.

**Rewrite:**
- `result_exporter.py`: replace wildcard import with explicit imports (or drop the dependency).
- `test_framefem_reference.py`, `test_ten_bar_benchmark.py`: run the same analytic/ten-bar references through `NativeSolver`; keep a small frozen legacy-vs-native comparison until the legacy code is removed.
- Move the neutral pieces (`Material`, `Section` -> already `interface.Section`) so nothing outside legacy needs `framefem.py`.

**Delete later, after G5 (frame2d/truss2d) and timber decoupling:** `framefem.py`, `elements/`
(`EBBeam`, `EBSemiRigidBeam`, `Rod`), `adapter.py`, `metku/tests/test_framefem.py`, legacy
re-exports in `framefem/__init__.py`. After that `metku.framefem` is exactly: interface, native,
native3d, opensees (and could be renamed `metku.fem`).

## 5. Steps (one commit each, full suite + import-linter green, no push)

1. Grep-confirm the "dead" list; delete `loads/`, `sections/`, `springs.py`, `EBBeam3D` (small).
2. Fix the wildcard import in `result_exporter.py`.
3. Port `test_framefem_reference` / `test_ten_bar_benchmark` references onto `NativeSolver`.
4. (After G5 + timber) delete legacy `framefem.py`, `elements/`, `adapter.py`; trim `__init__`.
5. Optional: rename to `metku.fem`, add a Cholesky fast path (benchmark: `cond` check dominates).

**Approval needed:** steps 1–3 are small and reversible; step 4 is the large deletion and waits for
explicit approval together with gate G5.

## Progress

- Steps 1-3 done (f2c84c3 and the following commit): loads/, sections/, EBBeam3D removed (legacy 3D adapter dropped with it; 3D is NativeSolver only); result_exporter uses an explicit import; ten-bar and portal references run on NativeSolver. springs.py kept: still imported by the legacy metku/tests/test_framefem.py. Legacy characterization tests in test_framefem_reference.py remain until step 4.
- Step 4 done: timber_member decoupled (its FEM imports were type-hint-only); `framefem.py`, `elements/` (incl. springs.py), `adapter.py`, `metku/tests/test_framefem.py` and `test_framefem_reference.py` deleted; uncovered analytic cases (end moment, simply supported udl/point, fixed-fixed point) ported to `test_fem_interface.py`; `metku.framefem` exports only the declarative API.