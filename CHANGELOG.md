# Changelog

All notable changes to this project are documented here.
The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/).

## [Unreleased]

### Added

- Interactive result viewer `metku.visualization.ResultViewer` / `Raami.view_results()` (optional extra `viz`, plotly): deflections, one force/moment component at a time (2D: N, V, M; 3D: N, Vy, Vz, T, My, Mz) as diagram and/or values (min/max per member, hover), support reactions, load case dropdown, separate deflection and diagram scale sliders with auto-fit. Reaction values and moment arcs, applied loads with values (hideable), per-component colours with tension blue / compression red, member max/min on hover. Section view toggle (members coloured and thickness-coded by profile, legend with type and area, profile on hover, real I/RHS/CHS outlines at every member with a scale slider); module split with import-linter contracts for visualization. Standalone HTML output. 3D demo: `examples/demo_result_visualizer_3d.py`. Plan: `docs/refactoring/08-result-viewer.md`; demo: `examples/demo_result_visualizer.py`.
- `pyproject.toml` (hatchling) as the single packaging source; CI, CONTRIBUTING, CODE_OF_CONDUCT, PR template.
- Declarative FEM interface `metku.framefem.interface`: immutable Pydantic `FEMModel` in, typed `FEMResults`/`BucklingResult` out; `FEMSolver` Protocol with `solve_linear`, `solve_second_order` (P-delta) and `buckling` (SI units, JSON round-trip). 2D and 3D (nodes with `z`, 6 DOF, `Section.inertia_y`/`torsion_constant`, `Element.orientation`, `Element.end_springs` for 3D end releases/springs, 3D loads/results); the native solver does linear, second-order and buckling analysis in 2D and 3D (3D geometric stiffness: axial force only, no lateral-torsional coupling).
- `adapter.model_from_framefem` converts legacy 2D models (`EBBeam`, `EBSemiRigidBeam`, `Rod`); legacy 3D beams were removed.
- `metku.raami.frame_builders.simple_frame(storeys, bays, storey_height, bay_width, supports=..., nel=...)`: port of the frame2d `Frame2D(simple=[...])` generator; returns a `Raami` with `columns`/`beams` (default HEA 240 / IPE 360, fixed or hinged supports, mm).
- Raami ports from frame2d: semi-rigid member ends (`Sj1`/`Sj2`, N*mm/rad), `LoadIDs` attribute access with frame2d spellings, `Raami.serviceability_check`/`print_serviceability` (beam L/300, column H/150, adjustable), `plot_normal_force`, `plot_shear_force`, `plot_buckling`.
- Raami solves through the `FEMSolver` Protocol (`metku.raami.fem_bridge.FEMModelBuilder`, `Raami.fem.solver`, default `NativeSolver`), in 2D and 3D, with `Raami.second_order_analysis()` and `Raami.buckling_analysis()`; member hinges in 3D release the bending rotations. Runnable demo: `examples/demo_portal_frame.py`.
- Optional `metku.framefem.opensees.OpenSeesSolver` (extra `opensees`) implementing the same Protocol, used to cross-check the native solver (tests skipped without openseespy); property tests (symmetry, rigid-body modes, equilibrium, rotation invariance); format and loader for stored Robot references in `tests/fem_and_optcore/references/` (no values stored yet).
- `metku.framefem.native.NativeSolver` (default backend) and `metku.framefem.adapter` (legacy `FrameFEM` <-> `FEMModel`).
- `StrEnum`s `SupportMethod`, `LoadDirection`, `CoordinateSystem` (legacy strings still accepted).

### Fixed

- materials/sections/eurocodes (test campaign, `docs/refactoring/13-materials-sections-eurocodes-tests.md`): `StainlessSteel` catalogue used E = 200 instead of 200 000 MPa (D1); `steel_data.StainlessSteel.eps` divided by 200 000 instead of 210 000 (D2); `Timber(T.Dxx)` defaulted to softwood, now hardwood for D classes (D3); `SteelSection` Iy/Iz/Wpl/Wel setters overwrote both axes when `rotate=True` (D4); `CHS` Iy/Iz/Wely/Wply raised IndexError, `CHS.torsion_modulus` returned It (now `torsion_constant()` and Wt) (D5); `fy=460` had no catalogue grade (D6); `CustomCHS` called missing methods (D7); unknown `IPE(n)` raises ValueError instead of UnboundLocalError (D8); EN 1993-1-1 Table B.1 class 3/4 `kyy`/`kzz` used min(lambda, 0.6) instead of min(0.6 lambda, 0.6) (D9, needs human verification); EN 1993-1-5 `buckling_factor_internal(psi < -3)` raises ValueError (D10) and `buckling_factor_outstand(1.0, "support")` returned 23.8 instead of 0.43 (D11); EN 1995-1-2 hardwood charring rates for 290 < rho_k < 450 returned None (D12) and `d_char_n` jumped at t = t_f (D13).

- optimization: SLP/MISLP merit penalty now follows the LP multipliers down as well as up (Powell); it used to stay at its infeasible-start value, so steps along curved constraints were rejected and the move limits collapsed (10-bar truss runs stalled at 5400+ lb). New SLP option `adaptive_limits` (per-variable move limits shortened on zig-zag). 10-bar truss: `metku.optimization_problems.ten_bar`, results in `docs/refactoring/11-ten-bar-slp.md`, `examples/ten_bar_slp.py`.
- optimization: new SLP option `penalty_update` (`"powell"` default, `"monotone"` = earlier only-increasing penalty, to reproduce published runs). 10-bar truss model takes a `TenBarConfig` (`THESIS_SI`: the master's thesis case, SI units, catalogue of Table A.1); `TenBarModel.weight` is an instance method. Thesis values reproduced (2487.01 / 2489.95 kg; Fig. 5.1 prints F = 44.537 kN and rho = 2720 kg/m3, the tables need 444.82 kN and 2768 kg/m3), see `docs/refactoring/12-thesis-ten-bar.md`, `examples/ten_bar_thesis.py`.
- framefem: `support_method='ZERO'` (AttributeError), `EBSemiRigidBeam` `transformation_matrix`/`equivalent_nodal_loads` signatures (and load factor), missing `FEMNode` import in `EBBeam3D`.
- raami: `Raami.add` accepts `MultiSpanMember` (B3); `ten_bar_truss(design=True)` runs (B4); `lcr` setter and shared default `hinges` list (B7); `catalogue.make_section` accepts steel grade names so `optimum_design` works (B8); `to_abaqus` default options and `ISection.abaqus` (B9).
- raami (B5): `SlopedTruss.design_joints` works for K gap joints in the `no_eccentricity` and `en1993` FEM models (chord shear in the gap is read from the continuous chord; joints at a chord end with one chord member are handled); `VierendeelTruss.generate_joints` no longer dereferences the unset `TubularYJoint.joint`. Calculation logic unchanged; results are regression-pinned, not verified against the standard.
- raami: several line loads on one element no longer corrupt internal forces (B2); `PortalTruss` no longer applies truss line loads twice (B1); `FrameNode` coordinate setter after FEM generation works (B6). Legacy FEM rounded element lengths to 3 decimals; raami results now differ from older ones by up to ~2e-6.

- optimization core (WP-15, `docs/refactoring/09-optimization-core-fixes.md`): `NumGrad`, `mma_fun` and `MMA` no longer use the removed `np.float`; `Variable.scale` is now applied to every target property (list-wrapped properties ignored it; `IndexVariable` values are never scaled); `BinaryVariable` with a `profile`/`cross_section` target assigns its `section` (it used to write 1) and a `member` target is activated/passivated; `LP` (ortools) sets `feasible`; `COBYLA` fills `best_f`/`best_x`/`feasible` and returns `(f, x)` like `SLSQP` (it returned the scipy result); `CrossSectionVariable` passed its arguments to the wrong parameters; `OptimizationProblem.prob_type` exists (was read by solvers but never set).

### Removed

- `metku.frame2d` and `metku.truss2d` (gate G5; clean break, no shims): use `metku.raami` (`Raami`, `PlaneTruss`, `PortalTruss`, `SimpleTruss`, `metku.raami.frame_builders.simple_frame`). See `docs/migration.md`.
- Consumers built on them: `metku.examples` (`beam`, `beam_optimization`, `frame_optimization`, `threebartruss_optimization`, `trussed_frame`) and in `metku.optimization_problems` the `benchmarks/`, `calculations/`, `results/` packages, `to_csv.py` and the problems `column_calculations`, `column_calculations_KM`, `end_plate_cost`, `structural_problem`, `truss`, `truss_optimization`, `wi_column`. `problems/truss_milp.py` now uses `raami.SimpleTruss`.

- Dead duplicate packages `metku.framefem.loads` and `metku.framefem.sections`; legacy `EBBeam3D` (use `FEMModel` + `NativeSolver` for 3D).
- Legacy FEM: `metku.framefem.framefem` (`FrameFEM`, `FEMNode`, ...), `metku.framefem.elements` (`EBBeam`, `EBSemiRigidBeam`, `Rod`, `LinearSpring`), `metku.framefem.adapter`, and their tests. Use `FEMModel` + `NativeSolver`; `metku.framefem` now exports only the declarative API. `timber_member` no longer imports the legacy FEM (it only used it for type hints).
- Core install is enough for raami (incl. trusses and joints), the FEM layer, member checks and the demo: `colorama` (cost printout) is now optional, `metku.optimization.solvers` loads GA/PSO/VNS/BnB/SLP lazily with an error naming the `experimental` extra, and the undeclared `plotly` was added to that extra. Clean-install checks: `tests/packaging` and the `clean-install` CI job.

### Changed

- optimization (WP-15, `docs/refactoring/10-optimization-modularity.md`, `docs/optimization-architecture.md`) - **API changes**:
  - `OptSolver.solve(problem, x0, maxiter, maxtime, seed, **kw)` is one template method returning an `OptimizationResult` (`x`, `f`, `feasible`, `max_violation`, `n_iter`, `n_evals`, `history`, `message`, ...), which still unpacks as `f, x`; solvers implement `_solve`. `best_x`/`best_f`/`feasible` keep working. Applies to the registered solvers (`slp`, `mislp`, `ga`, `vns`, `discrete-vns`, `slsqp`, `cobyla`, `trust-constr`) and to any solver that uses the default iteration loop (MMA); PSO, BnB, LP, MILP, ALM, TwoPhase, SteepestDescent, SLQP, ACO keep their own `solve` and are not registered.
  - Solver options are typed dataclasses (`SLPOptions`, `MISLPOptions`, `GAOptions`, `VNSOptions`, `DiscreteVNSOptions`) accepted as `options=` or keywords; constructors take **keyword arguments only** (positional `SLP((0.1, 0.1))` no longer works) and reject unknown names with `TypeError`.
  - `SolverName` values are lower case and cover all registered solvers (`slp`, `mislp`, `ga`, `vns`, `discrete-vns`, `slsqp`, `cobyla`, `trust-constr`; lookup ignores case).
  - `SLP`/`MISLP` solve their LP/MILP with scipy (HiGHS) instead of ortools, honour the constraint sense (`>` rows were treated as `<` by SLP and dropped by MISLP; the knapsack benchmark returned 0 instead of -22), accept steps by an exact-penalty merit function with adaptive move limits, `MISLP` enforces integer/index/discrete/binary variables inside its MILP. New options `shrink`, `expand`, `x_tol`, `gradient`; the penalty `C` no longer grows by `gamma` each iteration, `gamma` only shortens the move limits after accepted steps; `MISLP(only_potential=True)` linearises only the near-active constraints.
  - `GA` is reimplemented on numpy (no deap): seeded, feasibility-first constraint handling (or `penalty(violations)`), honours `DiscreteVariable.values` and the upper bound of integer variables. The deap-specific `select`, `select_kwargs` and `best_f` arguments are gone; `mutation_rate` is per gene; `mutation_fun`/`crossover_fun` get plain lists.
  - `VNS` runs any registered solver in a neighbourhood of the incumbent (`solver="ga"|"mislp"|class|instance`) and restores the variable bounds afterwards; `stochastic` and the per-iteration mutation hook are gone. `DiscreteVNS` is a classical shake + local search VNS and terminates.
  - `OptimizationProblem.linearize(x, only_potential, gradient=None)` takes derivatives from a `GradientProvider`; `NumGrad` delegates to `FiniteDifference` (same step as before).
  - `SLSQP`/`COBYLA`/`TrustRegionConstr` start from the variables' current values (was: upper bounds) and report `n_iter`; `COBYLA` now respects the variable bounds and no longer fails on `maxiter < n + 2`; `TrustRegionConstr` no longer returns `-inf` after a solver error.
  - Removed `metku/optimization/solvers/conlin.py` (undefined names, never exported, wrong call `problem.conlin(*x)`); MMA supersedes it (`conlin_fun` and `OptimizationProblem.conlin` remain).
  - Added `metku.optimization.gradient` (`GradientProvider`, `FiniteDifference`, `AnalyticGradient`, `FunctionSet`), `solvers.registry` (`register_solver`, `get_solver`, `list_solvers`), `OptimizationResult`; `LinearConstraint` no longer reads the nonexistent `IndexVariable.idx` (uses the index value).


- API (optimization): closed sets are `StrEnum`s in `metku.optimization.optimzation_enums`: `ConstraintType` (`Constraint.type`; `<`, `>`, `=`, also `<=`, `>=`), `LPBackend` (`LP`, `MILP`), `MoveLimitType` (`SLP`, `MISLP`), `ScipyMethod` (`OptimizationProblem.solve`), `ProblemType` (`OptimizationProblem(prob_type=...)`); `ObjectiveFunction.obj_type` is validated on assignment. Strings still work; invalid values raise `ValueError` when set (an unknown solver name in `OptimizationProblem.solve` raises instead of returning `None`; a bad objective type raises at construction, not at the first call).

- Minimum Python is now 3.12; core dependencies reduced to numpy, scipy, pandas, matplotlib, pydantic.
- Solver/legacy dependencies (deap, ortools, treelib, ...) moved to the `experimental` extra.

### Removed

- `setup.py`, `setup.cfg`, `requirements.txt`.

### Migration notes

- Install with `pip install metku`; use `pip install "metku[experimental]"` for optimization solvers.

