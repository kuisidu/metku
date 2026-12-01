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

| run | mass [kg] | iterations | analyses* | distinct | time [s] | max viol | max abs dA vs thesis [mm^2] |
|---|---|---|---|---|---|---|---|
| thesis | 2487.01 | - | 3900 | - | - | <= 1e-4 | - |
| forward, default (adaptive on, Powell) | 2486.80 | 67 | 507 (old 507) | 507 | 1.0 | 4.2e-5 | 197 |
| forward, adaptive off | 2486.74 | 56 | 406 (old 406) | 406 | 0.5 | 6.0e-5 | 135 |
| forward, legacy (adaptive off, monotone penalty) | 2486.72 | 53 | 373 (old 373) | 373 | 1.2 | 7.7e-5 | 121 |
| central, default | 2486.80 | 67 | 818 (old 818) | 818 | 2.6 | 4.2e-5 | 197 |
| central, adaptive off | 2486.74 | 57 | 664 (old 664) | 664 | 2.2 | 6.0e-5 | 135 |
| central, legacy | 2486.72 | 53 | 598 (old 598) | 598 | 2.0 | 7.7e-5 | 121 |
| raami, forward / central, default | 2486.80 | 67 | 507 / 818 | 507 / 818 | 2.9 / 4.2 | 4.2e-5 | 197 |

\* `OptimizationResult.n_evals`: every FE analysis the solver requested, **numerical gradient
included**, no credit for memoisation or caches (definition in `docs/optimization-architecture.md`,
*Counting analyses*). "old" = the number printed before the definition was made explicit (distinct
designs analysed by the model's own cache): for SLP the two coincide because SLP never asks for
the same design twice (the base point of a gradient is evaluated once and shared, the accepted
trial point is not re-evaluated), so `n_evals == n_distinct`. Verified at the FE boundary by a
test that counts the real `analyse` calls. Times are wall clock on a shared machine and noisy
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

The thesis does not say how analyses were counted. The count here is the total number of FE
analyses the solver requests, the numerical gradient included (the user requirement: "the number
of FE analysis using SLP must contain the numerical gradient calculation"); the 36 constraint
rows of a design share one analysis. For forward differences the total is
`(n + 1) + trials + n (linearizations - 1)` with n = 10: legacy 11 + 52 trial points + 31 x 10 =
373 (53 iterations, 32 linearizations, the other iterations were rejected steps), default
11 + 66 + 43 x 10 = 507 (67 iterations). The gradient is thus 75-85 % of the total; central
differences cost 17 per later linearization (20, but the four bars at their lower bound are
differenced one-sidedly) and give 598 / 818. An earlier version of these tables printed 373-818
as well, so the gradient was already included; what the definition now rules out is any credit
for memoisation (it changes the GA and VNS counts, not the SLP ones).

The remaining factor 4.8-10 to the thesis's 3900 is **not explained** by counting: 3900 analyses
would be about 350 forward-difference linearizations (or 190 central ones), against 30-45 here
and convergence in 30-60 iterations in the thesis's own Fig. 5.2, i.e. about 65 analyses per
iteration in the thesis against 7.6-11 here. Possible but unverified reasons: the thesis solver
analysed more points per iteration (for example a line search or one analysis per constraint
row and gradient), counted differently (the text gives no definition) or ran more iterations
than the figure suggests. The thesis solver is not available, so the number is reported as it is
and not adjusted.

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

| run | mass [kg] | iters | analyses (`n_evals`) | distinct | max viol | stop |
|---|---|---|---|---|---|---|
| thesis | 2487.01 | - | 3900 | - | <= 1e-4 | - |
| legacy (monotone, fixed limits) | 2486.72 | 53 | 373 (old 373) | 373 | 7.7e-5 | step < tol |
| default | 2486.80 | 67 | 507 (old 507) | 507 | 4.2e-5 | step < tol |
| legacy, forced to 100 (`x_tol=0`) | 2486.72 | 59 | 380 (old 380) | 380 | 7.7e-5 | move limits exhausted |
| default, forced to 100 | 2486.80 | 75 | 516 (old 516) | 516 | 4.2e-5 | move limits exhausted |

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
legacy 34 % / 66 % / 96 % at m = 0.05 / 0.1 / 0.2. The analyses medians of this 20-start table
(584, 506, 492 / 951, 522, 386) were reproduced exactly with `n_evals`. Plot: `ten_bar_thesis_convergence.png`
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

## Multi-start study 2: five start distributions, N = 100 per cell

The thesis start distribution is unknown (the author: "the starting points were random"), so
`examples/ten_bar_multistart.py` repeats the study for five seeded distributions
(`start_points` in `metku.optimization_problems.ten_bar`; bounds 1044.9 ... 21607.5 mm^2):
`uniform` and `loguniform` within the bounds, `catalogue` (random Table A.1 values), `mix` (even
rows feasible by construction - a uniform draw scaled up uniformly to the smallest feasible
factor - odd rows infeasible, uniform in [1044.9, 0.2 ub]) and `upper` (uniform in
[0.1, 1] ub). Settings as in the thesis: mL = mU = m (range limits), gamma = 0.01, beta = 10,
C = 2e5, tolerance 1e-4, 100 iterations, forward gradient. Variants: `default`; `legacy`
(monotone penalty, fixed limits); `thesis-literal` = legacy + `grow_beta=False` (new option, see
below); also the exploratory `legacy-relative` (limits relative to the current value) and
`legacy-fixed-beta` (`update_beta=False`, identical to legacy in every cell). Full table with
iterations, analyses, times and stop reasons: `12-thesis-ten-bar-multistart.md` (generated).
Runtime: 6000 SLP runs in 1139 s wall clock with 18 workers (median 1.5-3.9 s per run).
Analyses counts: the study was **re-run in full** (N = 100, 6000 runs, 2361 s with 12 workers on a
loaded machine) with `n_evals` as the analysis count (gradient included, no cache credit); all 75
cell medians are identical to the earlier table and in every run `n_evals == n_distinct`, so the
numbers did not change (the earlier column already contained the gradient evaluations).
"Opt" = feasible and within 0.5 % of 2487.01 kg; "inf" = infeasible at the end (max violation
> 1e-4); the rest is feasible but not at the optimum (creeping at the iteration limit).
Entries are opt % / inf % at m = 0.05, 0.1, 0.2.

| start | default | legacy | thesis-literal | legacy-relative |
|---|---|---|---|---|
| uniform | 100/0, 100/0, 100/0 | 34/0, 66/0, 96/0 | 34/0, 66/1, 95/2 | 20/0, 25/0, 37/0 |
| loguniform | 100/0, 100/0, 100/0 | 15/0, 44/0, 88/0 | 15/9, 41/23, 75/14 | 1/0, 1/0, 3/0 |
| catalogue | 100/0, 100/0, 100/0 | 13/0, 31/0, 88/1 | 12/5, 22/32, 74/16 | 0/0, 0/0, 0/0 |
| mix | 100/0, 100/0, 100/0 | 79/0, 95/0, 99/0 | 79/0, 78/21, 93/6 | 50/0, 50/0, 50/0 |
| upper | 100/0, 100/0, 100/0 | 41/0, 74/0, 98/0 | 41/0, 74/2, 98/0 | 28/0, 32/0, 55/0 |

Plots (session `files/`): `ten_bar_multistart_summary.png` (stacked shares per distribution,
variant and m) and `ten_bar_multistart_convergence.png` (mass history per run, uniform starts).

### Findings

* The default solver reaches the optimum in 100 % of the 1500 runs of every distribution and
  m, none ends infeasible (median 67-79 iterations, 508-658 analyses). The thesis's "almost
  always" is matched or exceeded.
* Legacy (monotone penalty): never stuck infeasible (one run in 1500 at m = 0.2 from catalogue
  starts hit the iteration limit infeasible); its failure mode is feasible creeping at small m
  (optimum 13-41 % at m = 0.05 except `mix` 79 %), improving with m (88-99 % at 0.2). Relative
  move limits are much worse (creeping everywhere), so they are not the thesis's setting.
* **The thesis's ~25 % infeasible-stuck at m = 0.2 is not reproduced by the repo's legacy
  variant for any distribution (0-1 %)**. It appears only when the bound of the relaxation
  variable is taken literally (`thesis-literal`: beta never above 10, tightened by `update_beta`
  whenever the LP needs less than 1): then 2-16 % of the m = 0.2 runs stop with "no improving
  step" at an infeasible point (loguniform 14 %, catalogue 16 %, mix 6 %), and at m = 0.1 up to
  32 % (catalogue), 23 % (loguniform), 21 % (mix). That is the same order as the thesis figure
  but not a match (the thesis has most failures at 0.2, here at 0.1) and needs those starts.
* Mechanism (checked: with `update_beta=False` the literal variant fails 0 of 40 `mix` starts at
  m = 0.1 against 8 of 40 with it): `update_beta` tightens beta to the small violation the LP
  needed once; a later step raises the violation above that bound (presumably accepted by the merit
    function, not traced step by step), the linearised problem is
  infeasible inside the move limits (beta capped), the step is rejected twice in a row and the
  solver stops. The default solver lets the bound grow to 1.5 x the current violation, so
  the LP always has a feasible point and the penalty (default: Powell update) pulls the iterate back.
  The starting violation (up to 7 in the infeasible starts, below beta = 10) is not the cause.
* `grow_beta=False` is a cheap option (default True, behaviour unchanged). Whether the thesis
  solver did this is not known; it is a hypothesis consistent with the described symptom
  (stops at low mass, infeasible, tens of iterations) only. Not adopted anywhere by default.

## Two-phase SLP + VNS (thesis: 2489.95 kg, 6130 +- 560 analyses), 10 seeds

Continuous SLP (100 iterations max) -> nearest catalogue values (2511.17 kg, feasible) -> VNS on
the 42-value catalogue, started at the rounded point. "Total" is the sum of the `n_evals` of both
phases (every requested analysis, SLP gradient included: 373 legacy, 507 default); the earlier
version of this table counted distinct designs over both phases, which gave the VNS a credit for
every design it revisited (old column).

| second phase | found 2489.95 | worst [kg] | total analyses, default SLP (mean +- sd) | old (distinct) | time [s], default |
|---|---|---|---|---|---|
| DiscreteVNS, 50 shakes | 8/10 | 2490.39 | 2014 +- 89 | 1444 +- 77 | 1.8 |
| DiscreteVNS, 200 shakes | 10/10 | 2489.95 | 6680 +- 155 | 3354 +- 162 | 4.2 |
| **DiscreteVNS, 100 shakes, neighbourhood <= 4** | **10/10** | 2489.95 | **3072 +- 113** | 1528 +- 141 | 1.9 |
| DiscreteVNS, 100, <= 4, step 2 | 8/10 | 2490.39 | 3633 +- 113 | 2350 +- 150 | 4.4 |
| VNS(GA 100), step 1, 50 it | 2/10 | 2496.48 | 5012 +- 759 | 4958* | 7.5 |
| VNS(GA 100), step 1, 10 it | 9/10 | 2490.39 | 9957 +- 546 | - | 13.6 |

\* the previous table said 4/10, 2497.57 and 5461 for this row, and 10/10 and 10152 for the 10-it
row; both were stale (made before the GA was rewritten). Re-running the code at the commit before
this change gives the 2/10, 2496.48, 4958 shown here.

The legacy SLP start gives the same masses and 134 fewer analyses (e.g. 2938 +- 113 for the
recommended setting). Result: the thesis optimum 2489.95 kg (identical areas) is reproduced
reliably, 10/10 seeds, by the basic `discrete-vns` with `step_length=1, max_neighbourhood=4`
with about 3070 analyses in total (373-507 of them SLP, the gradients), half of the thesis's
6130 +- 560. The old figure 1530 undercounted: the VNS asks for every neighbour again when it
revisits a design, and those requests were free. The GA-based VNS needs 5000-10000. No solver
flaw was found; the tuning is only settings
(test `test_discrete_vns_from_the_rounded_slp_point_reaches_the_thesis_discrete_optimum`). No
core `TwoPhase` helper was added: the pipeline is 3 lines in the example (`two_phase`).
Other discrete runs: MISLP from x0 2614.81 kg (78 analyses), MISLP from the rounded SLP
2511.17 (no move, 12), GA from x0 2557.70 (6890 requested analyses, 300 it; the earlier
2647.94 / 3833 predates the GA rewrite).
## Changes in the code

- `ten_bar.py`: `TenBarConfig` (`IMPERIAL` default, `THESIS_SI`), generic displacement
  components, normalised constraints, optional catalogue (`problem(catalog=...)`); framefem and
  raami backends take the config. `TenBarModel.weight` is now an instance method.
- THESIS_AS_PRINTED preset (documentation of Fig. 5.1 as printed).
- SLP option `penalty_update` (`"powell"` default, `"monotone"` legacy). No other solver
  change; no flaw found in the solver by this study.
- Analysis counting (this revision): `OptimizationResult.n_evals` = analyses requested incl. the
  numerical gradient, no cache credit; `n_distinct` = different designs; the examples report
  these instead of `TenBarModel.n_analyses`. See `docs/optimization-architecture.md`.

## Genetic algorithm with replaceable operators, 10 seeds

`GA` was made modular (selection, crossover, mutation by name or callable; Deb rules or static
penalty; elitism, mu + lambda, restarts; `docs/optimization-architecture.md`). Benchmark:
`examples/ten_bar_ga.py`, the 10-bar truss on the 42-value catalogue, **random starts** (no
starting design), seeds 0-9. **Analyses = `n_evals`**, the analyses requested (every offspring
counts, repeated designs too, no cache credit; the table below was first made with the count of
*distinct* designs, which is what `max_evals` then limited). Rows marked R were re-run with the
new definition (`max_evals` now limits requested analyses, so a 6000 budget is 6000 requests,
about 5000 distinct designs for the default GA); the other rows are the earlier runs with a budget
of 6000 *distinct* designs (about 7000 requests for the default GA), kept because the operator
differences are within the seed noise anyway and a full re-run of the 36 settings was not
repeated; their "analyses" column is distinct designs. "found" = feasible mass within 0.01 kg of
the thesis 2489.95 kg, "to find" = mean analyses used until then (generation granularity, over
the successful runs). Time is the
mean wall time per run on a shared, loaded machine (about 10 s per 6000 analyses unloaded, 20-30 s
when other jobs ran; read it as a rough number, rows are not timing-comparable).

| setting (changes to the default only) | mean [kg] | best | worst | found | analyses | to find |
|---|---|---|---|---|---|---|
| R previous GA (pop 20, elite 1, neighbour move), budget 6000 | 2596.7 | 2498.7 | 2743.5 | 0/10 | 6005 (5621 distinct) | - |
| R **new default, patience 30, <= 100 generations** | 2548.9 | 2506.4 | 2607.6 | 0/10 | 2730 (2496 distinct) | - |
| R **new default, budget 6000** (pop 30, elite 3, tournament 3, mixed, gaussian, rate 0.2) | 2499.1 | 2489.95 | 2516.5 | 4/10 | 6024 (5017 distinct) | 4276 |
| tournament 2 / 5 | 2512.2 / 2509.9 | 2490.4 / 2489.95 | 2557.9 / 2578.0 | 0 / 3 | 6015 / 6007 | - / 4264 |
| rank / roulette / truncation | 2521.6 / 2503.1 / 2517.0 | 2493.9 / 2489.95 / 2490.4 | 2555 / 2548 / 2597 | 0 / 2 / 0 | 6010 | - / 4608 / - |
| crossover one_point / two_point / uniform / blend | 2503.3 / 2496.1 / 2504.2 / 2516.8 | 2489.95 / 2489.95 / 2489.95 / 2496.0 | 2553 / 2516 / 2527 / 2542 | 4 / 1 / 3 / 0 | 6008-6013 | 4570 / 3115 / 5543 / - |
| mutation neighbour / neighbour steps 2 / uniform reset | 2572.5 / 2544.5 / 2568.7 | 2513.5 / 2493.3 / 2537.6 | 2620 / 2589 / 2637 | 0 | 6011-6014 | - |
| gaussian sigma 0.05 / 0.2 | 2519.7 / 2612.3 | 2489.95 / 2496.5 | 2578 / 2991 | 3 / 0 | 6009 | 5025 / - |
| mutation rate 0.1 / 0.3 | 2526.0 / 2509.8 | 2489.95 / 2490.4 | 2580 / 2577 | 2 / 0 | 6005-6016 | 4736 / - |
| crossover rate 1.0 | 2505.5 | 2490.4 | 2527.5 | 0/10 | 6010 | - |
| elite 0 / 1 / 5 | 2532.3 / 2505.6 / 2545.6 | 2490.4 / 2490.4 / 2489.95 | 2580 / 2520 / 2933 | 0 / 0 / 1 | 6007-6013 | - / - / 4289 |
| static penalty 1e3 | 2284.7 | 2199.1 | 2802.2 | 0/10 | 6010 | **infeasible results** |
| static penalty 1e4 / 1e5 | 2495.2 / 2503.8 | 2489.95 / 2490.4 | 2523 / 2523 | 5 / 0 | 6009-6012 | 4152 / - |
| mu + lambda replacement | 2502.5 | 2489.95 | 2540.4 | 2/10 | 6010 | 3209 |
| restart after 15 stagnant generations | 2508.7 | 2489.95 | 2551.9 | 3/10 | 6009 | 4444 |
| pop 20 / 50 / 100 | 2506.4 / 2516.5 / 2548.3 | 2489.95 / 2490.4 / 2498.6 | 2553 / 2683 / 2722 | 2 / 0 / 0 | 6004-6043 | 5110 / - / - |
| R **default, budget 15000** | 2493.0 | 2489.95 | 2504.2 | 7/10 | 15015 (10591 distinct) | 6734 |
| default + restart after 15, budget 15000 | 2491.4 | 2489.95 | 2500.2 | 8/10 | 15012 | 8526 |
| R **default, budget 30000** | 2489.95 | 2489.95 | 2489.95 | **10/10** | 30000 (18775 distinct) | 11367 |
| default + restart after 15, budget 30000 | 2489.95 | 2489.95 | 2489.95 | 10/10 | 30014 | 10749 |

Findings (differences of a few tenths of a kg or of one hit in ten are within the seed noise of
10 runs, so no single operator is ranked here):

- The thesis optimum 2489.95 kg is reached, but **not reliably at a thesis-like budget**: 4/10
  seeds at 6000 requested analyses (thesis: 6130 +- 560), 7/10 at 15000, 10/10 at 30000 (the
  successful runs need 4000-11000 analyses on average, the unsuccessful ones sit a few 0.1 kg
  above). The two-phase SLP + `discrete-vns` pipeline above needs about 3100 analyses for 10/10;
  the GA is the slower, derivative-free alternative that needs no start design.
- Compared with the previous GA at the same 6000 analyses the new defaults lower the mean from
  2597 to 2499 kg and the worst run from 2744 to 2516 kg; the earlier single run from the
  uniform start (pop 100, 300 generations, 2558 kg, 6890 requests) is in line. Most of it comes from elitism with 3
  designs plus the Gaussian step mutation; neighbour-position mutation alone (+/- 1 position)
  and uniform reset are clearly worse here (2570 kg means).
- Selection scheme, crossover type and crossover rate matter little (means 2496-2522 kg, all
  within noise); blend crossover (continuous recombination of catalogue indices) is the weakest.
- Constraint handling: Deb's feasibility rules are scale free; the static penalty works only if
  the factor is large enough for the normalised constraints (factor 1e3 returned infeasible
  designs 2200-2800 kg, 1e4 and 1e5 are as good as Deb, one setting reached 5/10 hits, which is
  noise-level evidence of an advantage). Default stays Deb.
- Larger populations do not help at a fixed budget (pop 100: 2548 kg); restarts and mu + lambda
  did not change the hit rates measurably. The default stops at `patience=30` generations
  (about 2700 requested analyses, mean 2549 kg); for the thesis optimum raise `max_evals` and
  `patience`, e.g. `GA(max_evals=30000, patience=10**6)`.
