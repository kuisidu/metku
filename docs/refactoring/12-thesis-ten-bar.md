# The thesis 10-bar truss (Huusko, Sec. 5.1) with the new optimization core

Reproduce: `python examples/ten_bar_thesis.py [--no-raami] [--no-discrete]` (run with the repo on
`PYTHONPATH`; about 3 min with the discrete part). Model: `metku.optimization_problems.ten_bar`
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

## Move-limit study (Fig. 5.2): m in {0.05, 0.1, 0.2}, 5 seeded random starts, 100 iterations

Starts: `numpy.random.default_rng(0).uniform(1044.9, 21607.5, (5, 10))`, forward gradient,
framefem. Plot: top row mass, bottom row maximum violation (dotted: 2487.01 kg and 1e-4); left the
default solver, right the legacy variant.

| variant | m | final mass [kg] over the 5 starts | iterations | feasible |
|---|---|---|---|---|
| default | 0.05 | 2486.71-2486.85 | 58-85 | 5/5 |
| default | 0.1 | 2486.73-2486.83 | 63-75 | 5/5 |
| default | 0.2 | 2486.72-2486.84 | 59-82 | 5/5 |
| legacy | 0.05 | 3043, 2486.76, 2771, 2486.87, 2909 | 60-100 (4 hit the limit, 3 of them far from the optimum and still creeping) | 5/5 |
| legacy | 0.1 | 2486.73-2486.85 | 55-90 | 5/5 |
| legacy | 0.2 | 2486.72-2486.79 (4), 2498.25 (1, hit the limit) | 52-100 | 5/5 |

Findings: the default solver converges from every random start for all three limits; the
violation limit 1e-4 is reached after 15-45 iterations and the mass after 30-60. Thesis Fig. 5.2
has m = 0.05 converging smoothly and m = 0.2 sticking in an infeasible local minimum in 25 % of
the cases (crosses). Neither is reproduced as such: the legacy variant creeps for m = 0.05 (the
inflated monotone penalty rejects steps and the limits collapse, the flaw fixed in document 11),
so the thesis solver evidently was not plain monotone-penalty SLP either; and no run here
stuck at an infeasible point for m = 0.2 (the sample is 5 starts, not the thesis's ~100, so a
25 % rate cannot be excluded: 0 of 5 has about a 24 % chance at that rate). The early mass
overshoot for the small limit (mass rising to 4700 kg) is the thesis's "reaches feasibility as
quickly as possible".

## Discrete runs (catalogue Table A.1, seeded, framefem)

Two-stage procedure of the thesis: SLP optimum -> nearest catalogue value per bar (5.3) ->
VNS with GA (pop 100, crossover 0.8, mutation 0.05) or MISLP. The rounded SLP point weighs 2511.17 kg
(feasible).

| method | mass [kg] | analyses | time [s] |
|---|---|---|---|
| thesis (SLP + VNS) | 2489.95 | 6130 +- 560 | - |
| MISLP from x0 | 2614.81 | 78 | 0.6 |
| MISLP from the rounded SLP | 2511.17 (no move) | 12 | 0.2 |
| VNS(GA 100), step 1, seeds 0 / 1 / 2 | 2490.39 / 2497.57 / 2496.48 | 3941 / 4212 / 3971 | 18-19 |
| VNS(GA 100), step 2, max_expansion 20, seeds 0 / 1 / 2 | 2493.33 / **2489.95** / 2490.39 | 7481 / 7985 / 7625 | 34-35 |
| GA (pop 100) from x0, 300 iterations | 2647.94 | 3833 | 20 |

The thesis optimum (the DLM / GA literature optimum) is found by one of six VNS runs
(2489.95 kg, `max|dA|` = 0). The other VNS runs end 0.02-0.3 % above it (one at 0.3 %, 2497.57),
feasible; the default neighbourhood (step 1, 10 enlargements) is too small, doubling it costs
about twice the analyses. MISLP alone does not leave the rounded point (it stops after 12 analyses), and direct MISLP / GA stall far above. The thesis VNS found it from
every start with 6130 +- 560 analyses; here 7500-8000 for the successful setting, so that result
is not reproduced reliably. Not investigated further (VNS tuning is outside this task).

## Changes in the code

- `ten_bar.py`: `TenBarConfig` (`IMPERIAL` default, `THESIS_SI`), generic displacement
  components, normalised constraints, optional catalogue (`problem(catalog=...)`); framefem and
  raami backends take the config. `TenBarModel.weight` is now an instance method.
- SLP option `penalty_update` (`"powell"` default, `"monotone"` legacy). No other solver
  change; no flaw found in the solver by this study.
