# The thesis 10-bar truss (Huusko, Sec. 5.1) with the new optimization core

Reproduce: `python examples/ten_bar_thesis.py [--no-raami] [--no-discrete]` (run with the repo on
`PYTHONPATH`; about 8 min with 4 workers incl. the multi-start and two-phase studies; `--workers`, `--starts`, `--no-*` options). Model: `metku.optimization_problems.ten_bar`
(`TenBarConfig`, preset `THESIS_SI`, `THESIS_CATALOG`, thesis reference areas). Tests:
`tests/fem_and_optcore/test_ten_bar_slp.py` (thesis section). Plot (move-limit study, Fig. 5.2):
`ten_bar_thesis_convergence.png` in the session `files/` folder.

## Configuration, checked against the PDF

Fig. 5.1: E = 68.95 GPa, L = 9144 mm, F = 44.537 kN, rho = 2720 kg/m^3, fy = +-172.23 MPa,
delta_max = +-50.8 mm; node and bar numbering as given in the request (bars 1,2 top 5-3, 3-1;
3,4 bottom 6-4, 4-2; 5: 3-4; 6: 1-2; 7: 5-4; 8: 6-3; 9: 3-2; 10: 4-1; loads F down at nodes 4
and 2; nodes 5 and 6 pinned) - matches. Constraints (5.2): `|N|/(fy A) - 1 <= 0`,
`|delta|/delta_max - 1 <= 0`, areas from Table A.1 (42 values, 1044.9 ... 21607.5 mm^2),
x0 = 12835.5 mm^2 for all bars, SLP/MISLP parameters (5.1) mL = mU = 0.1, gamma = 0.01, beta = 10,
C = 2e5, acceptance tolerance 1e-4. The model uses `|delta|` of **both** components (ux, uy) of
the four free nodes, written as pairs of smooth rows (36 rows); continuous bounds are the catalogue
ends.

### Discrepancies in Fig. 5.1 (the thesis tables follow the imperial problem)

| item | Fig. 5.1 | used | evidence |
|---|---|---|---|
| F | 44.537 kN | **444.82 kN** (100 kip) | at the thesis discrete areas u_y2 = -50.78 mm (limit 50.8, active); with 44.537 kN all displacements would be 10 times smaller than the limit and 2489.95 kg would not be an optimum |
| rho | 2720 kg/m^3 | **2768 kg/m^3** (0.1 lb/in^3) | 2720 gives 2446.77 kg at the thesis discrete areas; 2768 gives 2489.948 kg (ratio 2768/2720 = 1.0176 = 2489.95/2446.77) |

Model check at the thesis reference areas (framefem and raami adapter give the same numbers; raami
is unit agnostic, N/mm/MPa work as they are):

| areas | mass [kg] | thesis | max g | active |
|---|---|---|---|---|
| thesis SLP (continuous) | 2487.013 | 2487.01 | -5.7e-5 | uy2- |
| discrete optimum | 2489.948 | 2489.95 | -3.2e-4 | uy2- |

The critical constraint is the vertical displacement of node 2 (as stated in the thesis); the
stresses stay well below the limit (the largest is about 98 MPa).

## Continuous SLP from x0 = 12835.5 (m = 0.1, gamma = 0.01, beta = 10, C = 2e5, range limits)

| run | mass [kg] | iterations | analyses* | time [s] | max viol | max abs dA vs thesis [mm^2] |
|---|---|---|---|---|---|---|
| thesis | 2487.01 | - | 3900 | - | <= 1e-4 | - |
| forward, default (adaptive on, Powell) | 2486.80 | 67 | 507 | 1.0 | 4.2e-5 | 197 |
| forward, adaptive off | 2486.74 | 56 | 406 | 0.5 | 6.0e-5 | 135 |
| forward, legacy (adaptive off, monotone penalty) | 2486.72 | 53 | 373 | 1.2 | 7.7e-5 | 121 |
| central, default | 2486.80 | 67 | 818 | 2.6 | 4.2e-5 | 197 |
| central, adaptive off | 2486.74 | 57 | 664 | 2.2 | 6.0e-5 | 135 |
| central, legacy | 2486.72 | 53 | 598 | 2.0 | 7.7e-5 | 121 |
| raami, forward / central, default | 2486.80 | 67 | 507 / 818 | 2.9 / 4.2 | 4.2e-5 | 197 |

\* distinct designs analysed (cache). Times are wall clock on a shared machine and noisy
(single runs of the same case varied 0.5-2.5 s, and twice a run took 20 s while other processes
were busy; a profile of the slow case showed the time in the FEM callbacks, not the LP).

Areas (forward, default) against the thesis:

| | A1 | A2 | A3 | A4 | A5 | A6 | A7 | A8 | A9 | A10 |
|---|---|---|---|---|---|---|---|---|---|---|
| thesis SLP | 20771.91 | 1044.9 | 14977.08 | 9809.49 | 1044.9 | 1044.9 | 5404.22 | 14688.99 | 13910.76 | 1044.9 |
| new | 20701.03 | 1044.9 | 15174.37 | 9861.90 | 1044.9 | 1044.9 | 5397.64 | 14551.73 | 13922.22 | 1044.9 |

Same active set (only u_y2), the same bars at the lower bound (2, 5, 6, 10). The optimum is a flat
valley: all runs end 2486.72-2486.80 kg, 0.01 % below 2487.01 because the acceptance tolerance
(1e-4 normalised) lets the displacement limit be exceeded by up to 8e-5 (the thesis point itself
sits 5.7e-5 inside the limit). The variable values differ by up to 1 %.

### Why the analysis count differs (3900 vs 373-818)

The thesis does not say how analyses were counted. Here a real FEM analysis is counted once per
distinct design (the 36 constraint rows share it, forward differences need 10 per iteration), and
the runs stop after 53-67 iterations on the step tolerance. 3900 analyses = 355 iterations of a
forward-difference loop, or 186 of a central one. Not determinable from the
text; the iteration counts of Fig. 5.2 (convergence in 30-60 iterations) agree with these runs.

## Solver variants (thesis behaviour vs the current solver)

The current SLP has a Powell penalty update and per-variable adaptive move limits (document 11).
`penalty_update="monotone"` (new, cheap option; default `"powell"`) restores the earlier
only-increasing penalty; `adaptive_limits=False` the fixed limits. The thesis solver itself is not
available, so these variants are the closest reproduction.

## Literal Fig. 5.1 values (F = 44.537 kN, rho = 2720) against the thesis tables

The PDF (Fig. 5.1, p. 27) prints exactly these numbers, so the thesis tables were evidently made
with the imperial data (100 kip, 0.1 lb/in^3). `THESIS_AS_PRINTED` keeps the literal values; at the thesis
areas it gives (test `test_figure_values_as_printed_do_not_reproduce_the_thesis_tables`):

| areas | mass [kg] literal | mass [kg] reproduced (F = 444.82 kN, 2768) | thesis | max g literal | max g reproduced |
|---|---|---|---|---|---|
| thesis SLP | 2443.89 | 2487.01 | 2487.01 | -0.900 (no constraint active) | -5.7e-5 (uy2) |
| discrete optimum | 2446.77 | 2489.95 | 2489.95 | -0.900 | -3.2e-4 (uy2) |

No constraint is violated under the literal spec, but all are 90 % slack, so the printed
optimum would be a cheaper design at the lower bound area, not 2487.01 kg.

## Thesis-faithful SLP (forward gradient, m = 0.1, <= 100 iterations, from 12835.5)

| run | mass [kg] | iters | analyses | max viol | stop |
|---|---|---|---|---|---|
| thesis | 2487.01 | - | 3900 | <= 1e-4 | - |
| legacy (monotone, fixed limits) | 2486.72 | 53 | 373 | 7.7e-5 | step < tol |
| default | 2486.80 | 67 | 507 | 4.2e-5 | step < tol |
| legacy, forced to 100 (`x_tol=0`) | 2486.72 | 59 | 380 | 7.7e-5 | move limits exhausted |
| default, forced to 100 | 2486.80 | 75 | 516 | 4.2e-5 | move limits exhausted |

Per-bar difference to the thesis SLP areas [%], A1..A10: legacy -0.23, 0, +0.81, +1.08, 0, 0,
+0.45, -0.73, -0.37, 0; default -0.34, 0, +1.32, +0.53, 0, 0, -0.12, -0.93, +0.08, 0. Bars
2, 5, 6, 10 at the lower bound as in the thesis. Neither variant uses the full 100 iterations
(the limits shrink to zero first). The thesis mass 2487.01 is 5.7e-5 inside the limit, the runs
end up to 8e-5 outside it (acceptance tolerance), hence 0.01 % lower mass.

## Multi-start study (Fig. 5.2): m in {0.05, 0.1, 0.2}, 20 seeded random starts, 100 iterations

Fig. 5.2 (p. 28) shows about 100 runs per limit from random starts, start masses roughly
400-5000 kg; the draw is not specified. Here: `default_rng(0).uniform(1044.9, 21607.5, (N, 10))`,
forward gradient. "Optimum" = feasible and within 0.5 % of 2487.01 kg. Times are medians per run
(4 worker processes on a shared machine, so noisy).

| variant | m | optimum | infeasible at end | feasible but still creeping at 100 | iters (median) | analyses (median) | time [s] |
|---|---|---|---|---|---|---|---|
| default | 0.05 | 100 % | 0 % | 0 % | 70 | 584 | 1.9 |
| default | 0.1 | 100 % | 0 % | 0 % | 66 | 506 | 1.7 |
| default | 0.2 | 100 % | 0 % | 0 % | 67 | 492 | 1.8 |
| legacy | 0.05 | 30 % | 0 % | 70 % | 100 | 951 | 3.2 |
| legacy | 0.1 | 85 % | 0 % | 15 % | 66 | 522 | 1.8 |
| legacy | 0.2 | 100 % | 0 % | 0 % | 56 | 386 | 1.3 |

A 100-start run (earlier, same code) gave the same picture: default 100 % at all three limits;
legacy 34 % / 66 % / 96 % at m = 0.05 / 0.1 / 0.2. Plot: `ten_bar_thesis_convergence.png`
(mass and violation per run; left default, right legacy; x = ended infeasible) and
`ten_bar_thesis_multistart_summary.png`.

Compared with Fig. 5.2: "almost always reaches the optimum" holds for the default solver (and
for the legacy one at m = 0.2); about 25 % infeasible stuck runs at m = 0.2 are **not reproduced**
(0 of 20 and 0 of 100 here). The thesis runs there stop at iteration 37-57 at masses 1000-1700 kg,
below the optimum, so the thesis solver converged to a different (infeasible) KKT-like point
that this LP / filter does not produce; the thesis solver is not available, so the cause is not
determined. The legacy variant's creeping at small m (monotone penalty rejects steps and the
limits collapse) is not seen in the thesis either, which converges within 40 iterations for
m = 0.05, so the default solver is the closer match there.

## Two-phase SLP + VNS (thesis: 2489.95 kg, 6130 +- 560 analyses), 10 seeds

Continuous SLP (100 iterations max) -> nearest catalogue values (2511.17 kg, feasible) -> VNS on
the 42-value catalogue, started at the rounded point. One model object counts distinct designs
over both phases ("total" includes the SLP phase: 373 legacy, 507 default).

| second phase | found 2489.95 | worst [kg] | total analyses, default SLP (mean +- sd) | time [s], default |
|---|---|---|---|---|
| DiscreteVNS, 50 shakes | 8/10 | 2490.39 | 1444 +- 77 | 1.9 |
| DiscreteVNS, 200 shakes | 10/10 | 2489.95 | 3354 +- 162 | 5.1 |
| **DiscreteVNS, 100 shakes, neighbourhood <= 4** | **10/10** | 2489.95 | **1528 +- 141** | 2.3 |
| DiscreteVNS, 100, <= 4, step 2 | 8/10 | 2490.39 | 2350 +- 150 | 3.4 |
| VNS(GA 100), step 1, 50 it | 4/10 | 2497.57 | 5461 +- 1045 | 8.3 |
| VNS(GA 100), step 1, 10 it | 10/10 | 2489.95 | 10152 +- 654 | 17.6 |

The legacy SLP start gives the same masses and about 134 fewer analyses. Result: the thesis
optimum 2489.95 kg (identical areas) is reproduced reliably, 10/10 seeds, by the basic
`discrete-vns` with `step_length=1, max_neighbourhood=4` with about 1530 analyses in total,
fewer than the thesis's 6130 +- 560 (analysis counting conventions may differ, see above). The
GA-based VNS needs 5400-10000. No solver flaw was found; the tuning is only settings
(test `test_discrete_vns_from_the_rounded_slp_point_reaches_the_thesis_discrete_optimum`). No
core `TwoPhase` helper was added: the pipeline is 3 lines in the example (`two_phase`).
Other discrete runs: MISLP from x0 2614.81 kg (78 analyses), MISLP from the rounded SLP
2511.17 (no move, 12), GA from x0 2647.94 (3833, 300 it).
## Changes in the code

- `ten_bar.py`: `TenBarConfig` (`IMPERIAL` default, `THESIS_SI`), generic displacement
  components, normalised constraints, optional catalogue (`problem(catalog=...)`); framefem and
  raami backends take the config. `TenBarModel.weight` is now an instance method.
- THESIS_AS_PRINTED preset (documentation of Fig. 5.1 as printed).
- SLP option `penalty_update` (`"powell"` default, `"monotone"` legacy). No other solver
  change; no flaw found in the solver by this study.
