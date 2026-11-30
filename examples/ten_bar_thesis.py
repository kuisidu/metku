"""10-bar truss of Huusko's master's thesis (Sec. 5.1, SI units) with the new optimization core.

Prints (1) the model check at the thesis reference areas, (2) SLP from the thesis start with the
thesis parameters (gradient scheme x solver variant x raami), (3) the move-limit study of Fig. 5.2
(saves ``ten_bar_thesis_convergence.png``) and (4) the discrete runs (SLP -> nearest catalogue
value -> MISLP / VNS, GA, direct MISLP; seeded). Run ``python examples/ten_bar_thesis.py
[--no-raami] [--no-discrete] [--plot PATH]``.
"""
from __future__ import annotations

import argparse
import logging
import time
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from metku.optimization.solvers import get_solver
from metku.optimization_problems.ten_bar import (THESIS_CATALOG, THESIS_DISCRETE_AREAS,
                                                 THESIS_DISCRETE_MASS, THESIS_SI,
                                                 THESIS_SLP_AREAS, THESIS_SLP_MASS, THESIS_X0,
                                                 TenBarModel)

DEFAULT_PLOT = Path("ten_bar_thesis_convergence.png")  # relative to the current working directory
THESIS = dict(gamma=0.01, beta=10.0, C=2e5)  # thesis (5.1); the move limits are set per run
VARIANTS = {  # solver variants: the current default and the behaviour of the earlier solver
    "default": dict(adaptive_limits=True, penalty_update="powell"),
    "no adaptive": dict(adaptive_limits=False, penalty_update="powell"),
    "legacy": dict(adaptive_limits=False, penalty_update="monotone"),
}
CATALOG = np.array(THESIS_CATALOG)


class IterationLog(logging.Handler):
    """Collects ``(f, max violation)`` of every SLP iteration from the solver's log records."""

    def __init__(self):
        super().__init__(logging.INFO)
        self.rows: list[tuple[float, float]] = []

    def emit(self, record):
        if record.msg.startswith("iter"):
            self.rows.append((record.args[1], record.args[2]))


def run_slp(x0, backend="framefem", gradient="forward", m=0.1, maxiter=300, variant="default"):
    model = TenBarModel.create(backend, THESIS_SI)
    handler = IterationLog()
    logger = logging.getLogger("metku.optimization.solvers._sequential")
    logger.addHandler(handler)
    level, logger.level = logger.level, logging.INFO
    t0 = time.perf_counter()
    try:
        solver = get_solver("slp", gradient=gradient, move_limits=(m, m), **THESIS,
                            **VARIANTS[variant])
        res = solver.solve(model.problem(THESIS_X0), x0=x0, maxiter=maxiter, seed=0, verb=True)
    finally:
        logger.removeHandler(handler)
        logger.level = level
    return model, res, handler.rows, time.perf_counter() - t0


def nearest(x):
    """Thesis (5.3): the catalogue value closest to each continuous area."""
    return CATALOG[np.argmin(np.abs(CATALOG[None, :] - np.asarray(x)[:, None]), axis=1)]


def reference_check():
    model = TenBarModel.create("framefem", THESIS_SI)
    for name, areas, mass in (("thesis SLP", THESIS_SLP_AREAS, THESIS_SLP_MASS),
                              ("discrete optimum", THESIS_DISCRETE_AREAS, THESIS_DISCRETE_MASS)):
        g = model.constraint_values(areas)
        print(f"{name:17}: mass {model.weight(areas):9.3f} kg (thesis {mass}), max g "
              f"{g.max():+.2e}, active {model.active_constraints(areas)}")


def continuous_table(backends):
    print(f"\nSLP from x0 = {THESIS_X0} (thesis: 2487.01 kg, 3900 analyses), m = 0.1")
    print(f"{'backend':9}{'gradient':9}{'variant':13}{'mass kg':>9}{'iters':>6}{'analyses':>9}"
          f"{'time s':>8}{'feas':>6}{'max viol':>10}  max|dA| vs thesis")
    x0 = np.full(10, THESIS_X0)
    best = None
    for backend in backends:
        for gradient in ("forward", "central"):
            for variant in VARIANTS:
                if backend == "raami" and variant != "default":
                    continue
                model, res, _, secs = run_slp(x0, backend, gradient, variant=variant)
                dev = np.max(np.abs(res.x - THESIS_SLP_AREAS))
                print(f"{backend:9}{gradient:9}{variant:13}{res.f:9.2f}{res.n_iter:6d}"
                      f"{model.n_analyses:9d}{secs:8.1f}{str(res.feasible):>6}"
                      f"{res.max_violation:10.1e}  {dev:7.0f}")
                if backend == "framefem" and gradient == "forward" and variant == "default":
                    best = res
    print("A (forward, default) =", np.round(best.x, 2).tolist())
    return best


def move_limit_study(plot: Path, n_starts: int = 5, maxiter: int = 100):
    rng = np.random.default_rng(0)
    starts = rng.uniform(THESIS_SI.a_min, THESIS_SI.a_max, (n_starts, 10))
    limits = (0.05, 0.1, 0.2)
    colours = {0.05: "tab:blue", 0.1: "tab:red", 0.2: "tab:green"}
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), sharex=True)
    print(f"\nmove-limit study: {n_starts} seeded random starts, forward gradient, "
          f"{maxiter} iterations")
    print(f"{'variant':13}{'m':>6}{'start':>6}{'mass kg':>10}{'iters':>6}{'feas':>6}"
          f"{'max viol':>10}")
    for col, variant in enumerate(("default", "legacy")):
        for m in limits:
            for k, x0 in enumerate(starts):
                _, res, rows, _ = run_slp(x0, m=m, maxiter=maxiter, variant=variant)
                f, v = np.array(rows).T
                it = np.arange(1, len(f) + 1)
                label = f"m = {m}" if k == 0 else None
                axes[0, col].plot(it, f, color=colours[m], alpha=0.7, lw=1, label=label)
                axes[1, col].plot(it, np.maximum(v, 1e-9), color=colours[m], alpha=0.7, lw=1)
                print(f"{variant:13}{m:6}{k:6d}{res.f:10.2f}{res.n_iter:6d}"
                      f"{str(res.feasible):>6}{res.max_violation:10.1e}")
        axes[0, col].axhline(THESIS_SLP_MASS, color="k", ls=":", lw=1)
        axes[0, col].set(title=f"solver variant: {variant}", ylabel="mass [kg]")
        axes[1, col].set(xlabel="iteration", ylabel="max constraint violation", yscale="log")
        axes[1, col].axhline(1e-4, color="k", ls=":", lw=1)
    axes[0, 0].legend()
    fig.suptitle("10-bar truss, SLP from random starts (thesis Fig. 5.2)")
    fig.tight_layout()
    plot.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(plot, dpi=130)
    print("saved", plot)


def discrete_runs(continuous):
    print("\ndiscrete runs on the 42-value catalogue (thesis optimum 2489.95 kg)")
    print(f"{'method':28}{'mass kg':>9}{'analyses':>9}{'time s':>8}{'feas':>6}  max|dA| vs thesis")
    x0 = nearest(continuous.x)

    def report(name, res, model, secs):
        dev = np.max(np.abs(res.x - THESIS_DISCRETE_AREAS))
        print(f"{name:28}{res.f:9.2f}{model.n_analyses:9d}{secs:8.1f}{str(res.feasible):>6}"
              f"  {dev:7.1f}")

    def solve(name, solver, start, seed=0, **kw):
        model = TenBarModel.create("framefem", THESIS_SI)
        t0 = time.perf_counter()
        res = solver.solve(model.problem(THESIS_X0, THESIS_CATALOG), x0=start, seed=seed, **kw)
        report(name, res, model, time.perf_counter() - t0)
        return res

    mislp = dict(gradient="forward", move_limits=(0.1, 0.1), gamma=0.01, beta=10.0, C=2e5)
    print("start (nearest value of the SLP optimum): mass "
          f"{TenBarModel.create('framefem', THESIS_SI).weight(x0):.2f} kg")
    solve("MISLP from x0", get_solver("mislp", **mislp), np.full(10, THESIS_X0), maxiter=200)
    solve("MISLP from rounded SLP", get_solver("mislp", **mislp), x0, maxiter=200)
    for step, expansions in ((1, 10), (2, 20)):
        for seed in range(3):
            solve(f"VNS(GA 100) step {step}, seed {seed}",
                  get_solver("vns", pop_size=100, step_length=step, max_expansion=expansions,
                             solver_params=dict(mutation_rate=0.05)), x0, seed=seed, maxiter=50)
    solve("GA (pop 100) from x0", get_solver("ga", pop_size=100, mutation_rate=0.05),
          np.full(10, THESIS_X0), maxiter=300)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--no-raami", action="store_true")
    parser.add_argument("--no-discrete", action="store_true")
    parser.add_argument("--plot", type=Path, default=DEFAULT_PLOT)
    args = parser.parse_args()
    warnings.filterwarnings("ignore")

    reference_check()
    best = continuous_table(("framefem",) + (() if args.no_raami else ("raami",)))
    move_limit_study(args.plot)
    if not args.no_discrete:
        discrete_runs(best)


if __name__ == "__main__":
    main()
