# 06 - frame2d / truss2d gap: what raami lacks

Status: draft for review (no deletion of `frame2d` / `truss2d`: that is gate G5 and needs separate
approval). Method: inventory of public classes/methods of `metku/frame2d` and `metku/truss2d`
compared with `metku/raami` (AST comparison plus reading the code), and a search for every
consumer of `frame2d`/`truss2d` outside those packages. "raami" below means the state after the
FEMSolver migration (2D and 3D, P-delta, buckling, member hinges).

## Already covered by raami (no port needed)
`FrameMember`/`SteelFrameMember`, nodes, supports (Fixed/X/Y/XY hinged), `PointLoad`, `LineLoad`,
`PWLineLoad`, `LoadCase`, `LoadCombination`, self weight, `calculate`, `design_members`, member
optimisation (`optimize_members`), `bmd`, `plot`, `plot_deflection`, `plot_loads`, `to_robot`,
`to_abaqus`, `SimpleTruss`, `PlaneTruss`/`SlopedTruss`, `PortalTruss`, `VierendeelTruss`, RHS truss
joint classes (`Tubular*Joint`, replacing frame2d `TrussJoint` with its chord-face/punching/brace
checks), 3D, second-order analysis and buckling (new, better than frame2d's).

## Gap list

| # | frame2d / truss2d feature | In raami | Used by | Recommendation |
|---|---|---|---|---|
| 1 | Semi-rigid beam-end joints: `FrameMember.Sj1/Sj2` (+ `alpha_to_Sj`, `Sj_to_alpha`, `Frame2D.rigid_joints()`, `hinge_joints()`, Robot `Hy=` release export) | only boolean `hinges` | frame optimisation examples, Robot export | **Port (P1).** The FEM interface already has `end_rotational_stiffness`; map Sj to it (small). |
| 2 | Parametric frame generator `Frame2D(simple=[storeys, bays, H, L], supports=...)`, `generate_nodes/columns/beams/members/supports`, `beams`, `columns` | none (frames are assembled by hand) | `optimization_problems` (structural_problem, end_plate_cost, wi_column, portal_frame_calculations), examples | **Done (P1)** as `metku.raami.frame_builders.simple_frame(...)`. |
| 3 | Serviceability checks and report: `Frame2D.print_info` (beam deflection L/300, L/200, column drift /150, accidental/fire load id with `R`), `check_members_strength` | `print_member_utilization` only (ULS utilisation); no deflection/drift limits | optimisation constraints, examples | **Port (P1)** the SLS deflection/drift checks (needs a decision on the limits, see open questions); fire to WP-19. |
| 4 | Result plots: `plot_normal_force`, `plot_buckling`, `plot_results`/`sfd` (shear) | `bmd`, `plot_deflection`, `plot_deformed`; `fem.draw(buckling_mode=...)` exists | examples, renderer | **Port (P1/WP-17).** Small now that buckling modes are available. |
| 5 | `TimberFrameMember` (timber members in frames, utility factors, fire) | steel only | timber examples | **Port (P2)** after `structures/timber/timber_member` is decoupled from frame2d (plan WP-10a). |
| 6 | `LoadIDs` as `Enum` (`LoadIDs.ULS`, `.Accidental`, ...) vs raami `LoadIDs` dict (`'ULS'`, `'ACC'`, ...) | different spelling/type | all consumers use frame2d style | **Adapt (P1):** provide one enum-like `LoadIDs` with both spellings, then update consumers. |
| 7 | `SteelBeam`, `SteelColumn` (typed members with `check_mtype`) | `SteelFrameMember(mtype="beam"/"column")` | structural_problem, examples, wi_column, 24m_truss | **Do not port;** update consumers to `mtype`. |
| 8 | `Frame2D.delete_member` (a TODO stub), `update_model`, `calc_nodal_coordinates`, `load_cases` property | node setters update the FEM (B6 fixed); `load_cases` dict exists | - | **Port `Raami.remove(member)` (P2);** the rest is covered. |
| 9 | `FrameMember` helpers: `copy`, `round_coordinates`, `line_intersection`/`point_intersection`, `to_global`, `lineload_elements`, `generate_eccentricity_elements`, resistance properties (`NRd`, `VRd`, `MRd`, `NbRd`, `MbRd`, `NEd`...) | partly (`NEd`, `VzEd`, `MyEd`, `utilization`); resistances are on `member.member` | optimisation constraints read `NRd`/`MbRd` | **Port the read-only resistance properties (P2);** geometry helpers only if a consumer needs them. |
| 10 | `to_csv` (per-member coordinates, repeated frames), `robot3D.to_robot_3D` (generates a multi-frame Robot `.str`) | `to_robot`, `to_abaqus` only | examples | **Decision needed (P3).** Probably replace with raami 3D models + `to_robot`; drop `to_robot_3D` unless the user needs it. |
| 11 | `FrameOptimizer` (brute / basinhopping / dual annealing over member parameters) | none | examples | **Belongs to WP-15 (optimization),** not raami. |
| 12 | `truss2d` (`Truss2D`, `TrussColumn`, `TrussWeb`, older `TrussJoint` copies) | superseded by `PlaneTruss` + `PortalTruss` | trussed_frame example, renderer, structural_problem | **Drop** after the consumers move to raami trusses (verify with parity tests). |
| 13 | `frame2d/{frame,member,geometry,loads,supports,materials}.py` | unused duplicate stubs | none | **Delete without porting** (at G5). |
| 14 | Legacy tests (`frame2d/test_frame2d.py`, `metku/tests/test_frame2d.py`, `test_framemember.py`, `frame2d_test.py`) | covered by `tests/raami` for the shared part | - | Port the assertions that are not yet in `tests/raami` (parity checklist), then delete with frame2d. |

## Consumers of frame2d / truss2d outside the two packages (must move before G5)
- `optimization_problems` (19 files): `problems/{structural_problem, truss, truss_milp, truss_optimization, end_plate_cost, wi_column, column_calculations...}`, `benchmarks/*` (24m_truss, benchmark_trusses, simple_ten/fifteen_bar_truss, ...), `calculations/{portal_frame,truss}_calculations`, `results/{renderer, result_exporter, result_plotter}`. Mostly `from metku.frame2d.frame2d import *` (plan WP-15).
- `examples/` (frame_optimization, beam_optimization, beam, threebartruss_optimization, trussed_frame).
- `metku/tests/test_frame2d.py`, `test_framemember.py`.
- Comments only: `sections/steel/{wbox,wi}.py`, `sections/timber/timber_section.py`.

## Recommendation
1. **Port first (P1, small, each with tests): #1 semi-rigid joints, #6 `LoadIDs`, #2 simple frame generator, #3 SLS checks, #4 missing plots.** After these, the optimisation problems can be moved to raami (WP-15) without losing functionality.
2. **P2:** #8 `Raami.remove`, #9 resistance properties, #5 timber members (after the timber decoupling).
3. **Do not port:** #7, #11 (WP-15), #12, #13; **ask the user** about #10 and the SLS limits in #3.
4. Do not delete anything until the consumers (list above) run on raami and a parity checklist passes (gate G5).

## Open questions for the user
- SLS limits (L/300 characteristic, L/200 quasi-permanent, column drift H/150 in frame2d): keep as defaults, or use the Finnish national annex values?
- Is the multi-frame Robot 3D export (`to_robot_3D`) still needed?
- Should `LoadIDs` keep the legacy integer values (0, 1, 2, 3, 4, 100)?

## Port status

Done: #1 semi-rigid joints (Sj1/Sj2), #6 LoadIDs spellings, #3 SLS checks (Raami.serviceability_check, defaults L/300 and H/150, adjustable), #4 plots (normal, shear, buckling), #2 simple-frame generator (`simple_frame`). Done earlier: B1-B4, B6-B9. Open: B5 (eurocodes joints); remaining items are listed below.

## Dropped on purpose

Not ported, and no plan to port unless a consumer needs it:

- #5 timber members in frames: depends on decoupling `structures/timber/timber_member` from frame2d (WP-10a); steel frames come first.
- #7 `SteelBeam`/`SteelColumn`: `SteelFrameMember(mtype="beam"/"column")` replaces them; consumers are updated instead.
- #8 `delete_member` (and `Raami.remove`, P2): frame2d's was a TODO stub; add `Raami.remove` only when a consumer needs it.
- #9 resistance properties and geometry helpers (P2): resistances stay on `member.member`; geometry helpers have no consumer.
- #10 `to_csv`/`to_robot_3D`: replaced by raami 3D models with `to_robot`; multi-frame Robot export not needed.
- #11 `FrameOptimizer`: belongs to the optimization package (WP-15), not raami.
- #12 `truss2d`: superseded by `PlaneTruss`/`PortalTruss`.
- #13 `frame2d/{frame,member,geometry,loads,supports,materials}.py` stubs: unused duplicates, deleted at G5.
