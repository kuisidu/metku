"""SLP on the classic 10-bar truss: start x gradient scheme x analysis backend.

Prints the result table and saves a convergence plot (weight and maximum constraint violation
per iteration). Run with ``python examples/ten_bar_slp.py [--no-raami] [--plot PATH]``.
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
from metku.optimization_problems.ten_bar import PUBLISHED_AREAS, PUBLISHED_WEIGHT, TenBarModel

DEFAULT_PLOT = Path("ten_bar_slp_convergence.png")  # relative to the current working directory
MAXITER = 300


class IterationLog(logging.Handler):
    """Collects ``(f, max violation)`` of every SLP iteration from the solver's log records."""

    def __init__(self):
        super().__init__(logging.INFO)
        self.rows: list[tuple[float, float]] = []

    def emit(self, record):
        if record.msg.startswith("iter"):
            self.rows.append((record.args[1], record.args[2]))


def starts():
    rng = np.random.default_rng(0)
    out = {f"all {v:g}": np.full(10, float(v)) for v in (1, 10, 30)}
    for k in range(3):
        out[f"random {k}"] = rng.uniform(1.0, 35.0, 10)
    return out


def run(backend, gradient, x0):
    model = TenBarModel.create(backend)
    handler = IterationLog()
    logger = logging.getLogger("metku.optimization.solvers._sequential")
    logger.addHandler(handler)
    level, logger.level = logger.level, logging.INFO
    t0 = time.perf_counter()
    try:
        res = get_solver("slp", gradient=gradient).solve(
            model.problem(), x0=x0, maxiter=MAXITER, seed=0, verb=True
        )
    finally:
        logger.removeHandler(handler)
        logger.level = level
    return model, res, handler.rows, time.perf_counter() - t0


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--no-raami", action="store_true")
    parser.add_argument("--plot", type=Path, default=DEFAULT_PLOT)
    args = parser.parse_args()
    warnings.filterwarnings("ignore")

    reference = TenBarModel.create("framefem")
    print(
        f"published areas: W = {reference.weight(PUBLISHED_AREAS):.2f} lb "
        f"(literature {PUBLISHED_WEIGHT}), max violation "
        f"{reference.max_violation(PUBLISHED_AREAS):.1e}, active "
        f"{reference.active_constraints(PUBLISHED_AREAS)}"
    )
    header = (
        f"{'backend':9}{'gradient':9}{'start':10}{'W [lb]':>10}{'iters':>6}{'FEM':>6}"
        f"{'time s':>8}{'feas':>6}{'max viol':>10}  stop / active constraints / dA"
    )
    print(header)
    curves = {}
    for backend in ("framefem",) + (() if args.no_raami else ("raami",)):
        for gradient in ("central", "forward"):
            for name, x0 in starts().items():
                model, res, rows, secs = run(backend, gradient, x0)
                dev = np.max(np.abs(res.x - PUBLISHED_AREAS))
                print(
                    f"{backend:9}{gradient:9}{name:10}{res.f:10.2f}{res.n_iter:6d}"
                    f"{res.n_evals:6d}{secs:8.1f}{str(res.feasible):>6}"
                    f"{res.max_violation:10.1e}  {res.message}; "
                    f"{','.join(model.active_constraints(res.x))}; max|dA|={dev:.2f}"
                )
                if backend == "framefem":
                    curves[(gradient, name)] = rows
                    if name == "all 10":
                        print("    A =", np.round(res.x, 3).tolist())

    fig, (ax_w, ax_v) = plt.subplots(1, 2, figsize=(12, 4.5))
    for (gradient, name), rows in curves.items():
        w, v = np.array(rows).T
        style = "-" if gradient == "central" else "--"
        ax_w.plot(
            np.arange(1, len(w) + 1),
            np.maximum(w - PUBLISHED_WEIGHT, 1e-2),
            style,
            label=f"{name}, {gradient}",
        )
        ax_v.plot(np.arange(1, len(v) + 1), np.maximum(v, 1e-12), style)
    ax_w.set(
        xlabel="iteration",
        ylabel="W - 5060.85 lb (floor 0.01)",
        yscale="log",
        title="weight above the literature optimum",
    )
    ax_v.set(
        xlabel="iteration",
        ylabel="max constraint violation [ksi or in]",
        yscale="log",
        title="maximum constraint violation",
    )
    ax_w.legend(fontsize=6, ncol=2)
    fig.tight_layout()
    args.plot.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.plot, dpi=130)
    print("saved", args.plot)


if __name__ == "__main__":
    main()
