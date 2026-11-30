# SLP on the 10-bar truss

Reproduce: `python examples/ten_bar_slp.py` (table and plot). Problem: continuous areas
0.1-40 in², |σ| ≤ 25 ksi, |u| ≤ 2 in, both 100 kip loads, written as 28 smooth inequalities.
Model: `metku/optimization_problems/ten_bar.py` (framefem-direct and raami adapter).
Tests: `tests/fem_and_optcore/test_ten_bar_slp.py`.

## Model check

framefem at the published areas: W = 5060.93 lb (literature 5060.85, difference from the rounded
areas), max violation 2.7e-3, active: stress 5, uy1, uy2. The model is right.

## Two local optima (not a solver flaw)

| optimum | W [lb] | areas |
|---|---|---|
| published | 5060.85 | 30.52, 0.1, 23.20, 15.22, 0.1, 0.551, 7.457, 21.04, 21.53, 0.1 |
| neighbour | 5076.6 | 30.72, 0.1, 23.9, 14.7, 0.1, **0.1**, 8.54, 20.95, 20.83, 0.1 (A6 at lower bound) |

SLSQP shows the same two (from all-30 it ends at 5076.67; from all-10 at 5060.85); 30 SLSQP runs
from 0.5 % perturbations of the 5076.67 point all return to it, so it is a genuine local minimum.
The earlier 5079.8 was this neighbour reached **before convergence**: see below.

## Solver flaw found and fixed

Before: from two of three random starts SLP used all 300 iterations (5398 and 5648 lb, forward and central
alike) and from all-1/10/30 it crept to 5076.7 only after 260-300 iterations; with short runs it
stops at 5077-5080. Cause: the exact-penalty merit `f + rho*sum(violations)` used a penalty that
only ever increased. While the start was infeasible the LP multiplier (beta penalty) pushed rho to
`C = 2e5`; afterwards any step along a curved constraint (second-order violation 1e-6) was
rejected, the move limits halved, collapsed to 1e-4 of the range and progress was a crawl. Not
the cause (checked): the gradient scheme (forward and central identical iterates), the |σ| as two
inequalities, the convergence tolerance.

Fix (`metku/optimization/solvers/_sequential.py`, `slp.py`):

1. rho follows the multipliers down as well as up (Powell update
   `rho = max(rho_new, (rho + rho_new)/2, 1)`).
2. New SLP option `adaptive_limits` (default on; MISLP unchanged): per-variable move-limit scale
   that shrinks when the variable's step reverses sign and recovers otherwise.

## Results after the fix (SLP defaults, `maxiter=300`, seed 0, `get_solver("slp", gradient=...)`)

Weight W in lb, FEM = number of real FEM analyses, feasible = within `con_tol`. Framefem-direct.
All runs stopped by "step smaller than tolerance" (none hit the limit).

| start | gradient | W | iters | FEM | time s | feasible | max viol | optimum |
|---|---|---|---|---|---|---|---|---|
| all 1 | central | 5060.85 | 92 | 1180 | 1.4 | yes | 3.5e-11 | published |
| all 10 | central | 5060.85 | 171 | 2590 | 2.5 | yes | 3.1e-11 | published |
| all 30 | central | 5060.85 | 168 | 2533 | 2.4 | yes | 8.8e-11 | published |
| random 0 | central | 5076.60 | 82 | 1167 | 1.2 | yes | 5.9e-05 | neighbour |
| random 1 | central | 5076.59 | 73 | 1012 | 1.1 | yes | 6.1e-05 | neighbour |
| random 2 | central | 5060.76 | 79 | 1079 | 1.2 | yes | 8.3e-05 | published |
| all 1 | forward | 5060.85 | 83 | 633 | 0.8 | yes | 4.0e-10 | published |
| all 10 | forward | 5076.56 | 64 | 514 | 0.7 | yes | 5.3e-05 | neighbour |
| all 30 | forward | 5060.85 | 154 | 1394 | 1.8 | yes | 3.7e-11 | published |
| random 0 | forward | 5076.60 | 82 | 692 | 0.7 | yes | 5.9e-05 | neighbour |
| random 1 | forward | 5076.59 | 73 | 613 | 0.6 | yes | 6.1e-05 | neighbour |
| random 2 | forward | 5060.76 | 79 | 619 | 0.7 | yes | 8.3e-05 | published |

Active constraints: stress 5 (+), uy1 (−), uy2 (−) at the published optimum (areas within 0.01 of
the literature, `max|dA|` 0.00); the neighbour has only uy1, uy2 active. 7 of 12 runs reach the
published optimum, 5 the neighbour; **not all starts converge to the same optimum**, which is a
property of the problem (basin choice also flips with last-digit differences: forward all-10
gives the neighbour with framefem but the published optimum with raami). Weights 0.09 lb below
5060.85 (5060.76) are the 8e-5 constraint tolerance. Convergence plot (weight above 5060.85 and
max violation per iteration): `ten_bar_slp_convergence.png` in the session `files/` folder.

## Raami adapter

`RaamiTrussAdapter` (in `ten_bar.py`, not in the core) writes the areas to each member's
`cross_section.A`, calls `calculate` and returns stress and node displacements; `TenBarModel`
turns that into plain callables for any solver. Raami is unit agnostic, so mm/N/MPa are read as
in/kip/ksi. Stresses and displacements equal framefem to 1e-8; 10 of 12 runs have identical
iterations and analyses, the other two (central all-30: 204 iterations; forward all-10: 173
iterations, 5060.85) differ by rounding-level noise, and raami is about 1.5-2x slower (1-5 s
per run). Same optima and weights otherwise; the raami rows come from
`python examples/ten_bar_slp.py` (drop with `--no-raami`).
