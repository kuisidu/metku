"""10-bar truss of Huusko's master's thesis (Sec. 5.1, SI units) with the new optimization core.

Prints (1) the model check at the thesis reference areas and with Fig. 5.1 as printed, (2) SLP
from the thesis start with the thesis parameters (gradient scheme x solver variant x raami) and
the per-bar difference to the thesis areas, (3) the multi-start study of Fig. 5.2 (saves
``ten_bar_thesis_convergence.png`` and ``ten_bar_thesis_multistart_summary.png``), (4) the
two-phase runs (SLP -> nearest catalogue value -> VNS, seeded) and (5) other discrete runs (MISLP,
GA). Run ``python examples/ten_bar_thesis.py [--no-raami] [--no-discrete] [--no-multistart]
[--starts N] [--workers N] [--plot PATH]``; the seeded results do not depend on ``--workers``.
"""

from __future__ import annotations

import argparse
import logging
import os
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from metku.optimization.solvers import get_solver
from metku.optimization_problems.ten_bar import (
    THESIS_AS_PRINTED,
    THESIS_CATALOG,
    THESIS_DISCRETE_AREAS,
    THESIS_DISCRETE_MASS,
    THESIS_SI,
    THESIS_SLP_AREAS,
    THESIS_SLP_MASS,
    THESIS_X0,
    TenBarModel,
)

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


def run_slp(
    x0, backend="framefem", gradient="forward", m=0.1, maxiter=300, variant="default", **options
):
    model = TenBarModel.create(backend, THESIS_SI)
    handler = IterationLog()
    logger = logging.getLogger("metku.optimization.solvers._sequential")
    logger.addHandler(handler)
    level, logger.level = logger.level, logging.INFO
    t0 = time.perf_counter()
    try:
        solver = get_solver(
            "slp", gradient=gradient, move_limits=(m, m), **THESIS, **VARIANTS[variant], **options
        )
        res = solver.solve(model.problem(THESIS_X0), x0=x0, maxiter=maxiter, seed=0, verb=True)
    finally:
        logger.removeHandler(handler)
        logger.level = level
    return model, res, handler.rows, time.perf_counter() - t0


def nearest(x):
    """Thesis (5.3): the catalogue value closest to each continuous area."""
    return CATALOG[np.argmin(np.abs(CATALOG[None, :] - np.asarray(x)[:, None]), axis=1)]


def reference_check():
    for config in (THESIS_SI, THESIS_AS_PRINTED):
        model = TenBarModel.create("framefem", config)
        print(f"[{config.name}: F = {config.load / 1e3:.3f} kN, rho = {config.rho * 1e9:.0f}]")
        for name, areas, mass in (
            ("thesis SLP", THESIS_SLP_AREAS, THESIS_SLP_MASS),
            ("discrete optimum", THESIS_DISCRETE_AREAS, THESIS_DISCRETE_MASS),
        ):
            g = model.constraint_values(areas)
            print(
                f"{name:17}: mass {model.weight(areas):9.3f} kg (thesis {mass}), max g "
                f"{g.max():+.2e}, active {model.active_constraints(areas)}"
            )


def continuous_table(backends):
    print(f"\nSLP from x0 = {THESIS_X0} (thesis: 2487.01 kg, 3900 analyses), m = 0.1")
    print(
        f"{'backend':9}{'gradient':9}{'variant':13}{'mass kg':>9}{'iters':>6}{'analyses':>9}"
        f"{'distinct':>9}{'time s':>8}{'feas':>6}{'max viol':>10}  max|dA| vs thesis"
    )
    x0 = np.full(10, THESIS_X0)
    best = None
    for backend in backends:
        for gradient in ("forward", "central"):
            for variant in VARIANTS:
                if backend == "raami" and variant != "default":
                    continue
                model, res, _, secs = run_slp(x0, backend, gradient, variant=variant)
                dev = np.max(np.abs(res.x - THESIS_SLP_AREAS))
                print(
                    f"{backend:9}{gradient:9}{variant:13}{res.f:9.2f}{res.n_iter:6d}"
                    f"{res.n_evals:9d}{res.n_distinct:9d}{secs:8.1f}{str(res.feasible):>6}"
                    f"{res.max_violation:10.1e}  {dev:7.0f}"
                )
                if backend == "framefem" and gradient == "forward" and variant == "default":
                    best = res
    print("A (forward, default) =", np.round(best.x, 2).tolist())
    return best


def faithful_table():
    """Thesis-faithful SLP: at most 100 iterations, forward gradient, m = 0.1, gamma = 0.01."""
    print(
        "\nthesis-faithful SLP (<= 100 iterations, forward gradient); per-bar % difference "
        "of A to the thesis SLP column"
    )
    ref = np.array(THESIS_SLP_AREAS)
    print(
        f"{'run':24}{'mass kg':>9}{'iters':>6}{'analyses':>9}{'distinct':>9}{'time s':>7}"
        f"{'max viol':>10}  stop reason / dA [%] for A1..A10"
    )
    x0 = np.full(10, THESIS_X0)
    for variant in ("legacy", "default"):
        for label, options in (("", {}), (" forced", dict(x_tol=0.0))):
            model, res, _, secs = run_slp(x0, variant=variant, maxiter=100, **options)
            diff = (res.x / ref - 1) * 100
            print(
                f"{variant + label:24}{res.f:9.2f}{res.n_iter:6d}{res.n_evals:9d}"
                f"{res.n_distinct:9d}{secs:7.1f}{res.max_violation:10.1e}  {res.message}"
            )
            print(f"{'':24}A = {np.round(res.x, 2).tolist()}")
            print(f"{'':24}dA% = {np.round(diff, 2).tolist()}")
    print(f"{'thesis':24}{THESIS_SLP_MASS:9.2f}{'-':>6}{3900:9d}")
    print(f"{'':24}A = {list(THESIS_SLP_AREAS)}")


def _start_job(args):
    variant, m, x0 = args
    model, res, rows, secs = run_slp(x0, m=m, maxiter=100, variant=variant)
    f, v = np.array(rows).T
    return dict(
        variant=variant,
        m=m,
        f=f,
        v=v,
        mass=res.f,
        n_iter=res.n_iter,
        feasible=res.feasible,
        viol=res.max_violation,
        analyses=res.n_evals,
        secs=secs,
    )


def _map(fn, jobs, workers):
    if workers <= 1:
        return [fn(job) for job in jobs]
    with ProcessPoolExecutor(workers) as pool:
        return list(pool.map(fn, jobs, chunksize=1))


def multi_start_study(plot: Path, n_starts: int, workers: int, maxiter: int = 100):
    """Fig. 5.2: SLP from seeded uniform random starts within the bounds for m = 0.05/0.1/0.2."""
    rng = np.random.default_rng(0)
    starts = rng.uniform(THESIS_SI.a_min, THESIS_SI.a_max, (n_starts, 10))
    limits, variants = (0.05, 0.1, 0.2), ("default", "legacy")
    jobs = [(variant, m, x0) for variant in variants for m in limits for x0 in starts]
    t0 = time.perf_counter()
    runs = _map(_start_job, jobs, workers)
    print(
        f"\nmulti-start study: {n_starts} seeded uniform random starts, forward gradient, "
        f"{maxiter} iterations, {len(runs)} runs in {time.perf_counter() - t0:.0f} s "
        f"({workers} worker(s))"
    )
    print(
        f"{'variant':9}{'m':>6}{'optimum*':>10}{'infeas.':>9}{'stuck**':>9}{'creeping':>10}"
        f"{'iters med':>10}{'analyses med':>13}{'time med s':>11}"
    )
    summary = {}
    for variant in variants:
        for m in limits:
            sel = [r for r in runs if r["variant"] == variant and r["m"] == m]
            ok = [r["feasible"] and abs(r["mass"] / THESIS_SLP_MASS - 1) <= 5e-3 for r in sel]
            infeasible = [not r["feasible"] for r in sel]
            stuck = [not r["feasible"] and r["n_iter"] < maxiter for r in sel]
            creeping = [r["feasible"] and not o and r["n_iter"] >= maxiter for r, o in zip(sel, ok)]
            summary[variant, m] = tuple(100 * np.mean(a) for a in (ok, infeasible, stuck, creeping))
            print(
                f"{variant:9}{m:6}{summary[variant, m][0]:9.0f}%{summary[variant, m][1]:8.0f}%"
                f"{summary[variant, m][2]:8.0f}%{summary[variant, m][3]:9.0f}%"
                f"{np.median([r['n_iter'] for r in sel]):10.0f}"
                f"{np.median([r['analyses'] for r in sel]):13.0f}"
                f"{np.median([r['secs'] for r in sel]):11.2f}"
            )
    print(
        "* feasible and within 0.5 % of 2487.01 kg   ** ended before the iteration limit "
        "without a feasible design   creeping: feasible, not at the optimum, limit reached"
    )

    colours = {0.05: "tab:blue", 0.1: "tab:red", 0.2: "tab:green"}
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), sharex=True)
    for col, variant in enumerate(variants):
        for m in limits:
            sel = [r for r in runs if r["variant"] == variant and r["m"] == m]
            for k, r in enumerate(sel):
                it = np.arange(1, len(r["f"]) + 1)
                axes[0, col].plot(it, r["f"], color=colours[m], alpha=0.35, lw=0.8)
                axes[1, col].plot(
                    it, np.maximum(r["v"], 1e-9), color=colours[m], alpha=0.35, lw=0.8
                )
                if not r["feasible"]:
                    axes[0, col].plot(it[-1], r["f"][-1], "kx", ms=5)
            padded = np.array(
                [np.pad(r["f"], (0, maxiter - len(r["f"])), mode="edge")[:maxiter] for r in sel]
            )
            axes[0, col].plot(
                np.arange(1, maxiter + 1),
                np.median(padded, axis=0),
                color=colours[m],
                lw=2.2,
                label=f"m = {m} (median)",
            )
        axes[0, col].axhline(THESIS_SLP_MASS, color="k", ls=":", lw=1)
        axes[0, col].set(title=f"solver variant: {variant}", ylabel="mass [kg]", ylim=(0, 5000))
        axes[1, col].set(xlabel="iteration", ylabel="max constraint violation", yscale="log")
        axes[1, col].axhline(1e-4, color="k", ls=":", lw=1)
    axes[0, 0].legend(loc="upper right")
    fig.suptitle(
        f"10-bar truss, SLP from {n_starts} random starts per limit (thesis Fig. 5.2; "
        "x: run ended infeasible)"
    )
    fig.tight_layout()
    plot.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(plot, dpi=130)
    print("saved", plot)

    fig, ax = plt.subplots(figsize=(9, 4))
    labels = [(v, m) for v in variants for m in limits]
    bottom = np.zeros(len(labels))
    for idx, name, colour in (
        (0, "at the optimum", "tab:green"),
        (3, "creeping at the limit", "tab:orange"),
        (1, "infeasible at the end", "tab:red"),
    ):
        share = np.array([summary[key][idx] for key in labels])
        ax.bar(range(len(labels)), share, bottom=bottom, color=colour, label=name)
        bottom += share
    ax.bar(
        range(len(labels)), 100 - bottom, bottom=bottom, color="lightgrey", label="feasible, other"
    )
    ax.set(
        xticks=range(len(labels)),
        ylabel="% of runs",
        xticklabels=[f"{v}\nm = {m}" for v, m in labels],
        title=f"SLP from {n_starts} random starts, 100 iterations",
    )
    ax.legend(fontsize=8, loc="center left", bbox_to_anchor=(1.0, 0.5))
    fig.tight_layout()
    summary_plot = plot.with_name("ten_bar_thesis_multistart_summary.png")
    fig.savefig(summary_plot, dpi=130)
    print("saved", summary_plot)


# (solver, options, iterations): second phase of the SLP + VNS pipeline
VNS_SETTINGS = {
    "DiscreteVNS, 50 shakes": ("discrete-vns", dict(step_length=1), 50),
    "DiscreteVNS, 200 shakes": ("discrete-vns", dict(step_length=1), 200),
    "DiscreteVNS, 100, shake<=4": ("discrete-vns", dict(step_length=1, max_neighbourhood=4), 100),
    "DiscreteVNS, 100, <=4, step 2": (
        "discrete-vns",
        dict(step_length=2, max_neighbourhood=4),
        100,
    ),
    "VNS(GA 100), step 1": (
        "vns",
        dict(pop_size=100, step_length=1, max_expansion=10, solver_params=dict(mutation_rate=0.05)),
        50,
    ),
    "VNS(GA 100), step 1, 10 it": (
        "vns",
        dict(
            pop_size=100,
            maxiter=10,
            step_length=1,
            max_expansion=10,
            solver_params=dict(mutation_rate=0.05),
        ),
        50,
    ),
}


def two_phase(args):
    """SLP (thesis parameters) -> nearest catalogue values (5.3) -> VNS on the catalogue.

    ``analyses`` is the total of both phases (``n_evals`` of the SLP and of the VNS result: every
    requested analysis, numerical-gradient evaluations included)."""
    variant, setting, seed = args
    name, options, maxiter = VNS_SETTINGS[setting]
    model = TenBarModel.create("framefem", THESIS_SI)
    t0 = time.perf_counter()
    cont = get_solver(
        "slp", gradient="forward", move_limits=(0.1, 0.1), **THESIS, **VARIANTS[variant]
    ).solve(model.problem(THESIS_X0), x0=np.full(10, THESIS_X0), maxiter=100, seed=0)
    slp_analyses = cont.n_evals
    start = nearest(cont.x)
    res = get_solver(name, **options).solve(
        model.problem(THESIS_X0, THESIS_CATALOG), x0=start, seed=seed, maxiter=maxiter
    )
    return dict(
        variant=variant,
        setting=setting,
        seed=seed,
        slp_mass=cont.f,
        start_mass=model.weight(start),
        mass=res.f,
        feasible=res.feasible,
        slp_analyses=slp_analyses,
        analyses=slp_analyses + res.n_evals,
        secs=time.perf_counter() - t0,
        dev=float(np.max(np.abs(res.x - THESIS_DISCRETE_AREAS))),
    )


def two_phase_study(workers: int, seeds: int = 10):
    print(f"\ntwo-phase SLP + VNS, {seeds} seeds (thesis: 2489.95 kg, 6130 +- 560 analyses)")
    jobs = [
        (variant, setting, seed)
        for variant in ("legacy", "default")
        for setting in VNS_SETTINGS
        for seed in range(seeds)
    ]
    t0 = time.perf_counter()
    runs = _map(two_phase, jobs, workers)
    print(f"{len(runs)} runs in {time.perf_counter() - t0:.0f} s ({workers} worker(s))")
    print(
        f"{'SLP variant':12}{'second phase':30}{'rounded kg':>11}{'found opt':>10}"
        f"{'worst kg':>9}{'analyses total (SLP) mean +- sd [min-max]':>46}{'time s':>8}"
    )
    for variant in ("legacy", "default"):
        for setting in VNS_SETTINGS:
            sel = [r for r in runs if r["variant"] == variant and r["setting"] == setting]
            hit = sum(r["feasible"] and abs(r["mass"] - THESIS_DISCRETE_MASS) < 0.01 for r in sel)
            an = np.array([r["analyses"] for r in sel])
            print(
                f"{variant:12}{setting:30}{sel[0]['start_mass']:11.2f}{hit:7d}/{len(sel)}"
                f"{max(r['mass'] for r in sel):9.2f}"
                f"{an.mean():11.0f} +- {an.std():4.0f} ({sel[0]['slp_analyses']}) "
                f"[{an.min()}-{an.max()}]{np.mean([r['secs'] for r in sel]):8.1f}"
            )


def discrete_runs(continuous):
    print("\ndiscrete runs on the 42-value catalogue (thesis optimum 2489.95 kg)")
    print(f"{'method':28}{'mass kg':>9}{'analyses':>9}{'time s':>8}{'feas':>6}  max|dA| vs thesis")
    x0 = nearest(continuous.x)

    def report(name, res, model, secs):
        dev = np.max(np.abs(res.x - THESIS_DISCRETE_AREAS))
        print(f"{name:28}{res.f:9.2f}{res.n_evals:9d}{secs:8.1f}{str(res.feasible):>6}  {dev:7.1f}")

    def solve(name, solver, start, seed=0, **kw):
        model = TenBarModel.create("framefem", THESIS_SI)
        t0 = time.perf_counter()
        res = solver.solve(model.problem(THESIS_X0, THESIS_CATALOG), x0=start, seed=seed, **kw)
        report(name, res, model, time.perf_counter() - t0)
        return res

    mislp = dict(gradient="forward", move_limits=(0.1, 0.1), gamma=0.01, beta=10.0, C=2e5)
    print(
        "start (nearest value of the SLP optimum): mass "
        f"{TenBarModel.create('framefem', THESIS_SI).weight(x0):.2f} kg"
    )
    solve("MISLP from x0", get_solver("mislp", **mislp), np.full(10, THESIS_X0), maxiter=200)
    solve("MISLP from rounded SLP", get_solver("mislp", **mislp), x0, maxiter=200)
    solve(
        "GA (pop 100) from x0",
        get_solver("ga", pop_size=100, mutation_rate=0.05),
        np.full(10, THESIS_X0),
        maxiter=300,
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--no-raami", action="store_true")
    parser.add_argument("--no-discrete", action="store_true")
    parser.add_argument("--no-multistart", action="store_true")
    parser.add_argument("--starts", type=int, default=20)
    parser.add_argument("--workers", type=int, default=min(4, os.cpu_count() or 1))
    parser.add_argument("--plot", type=Path, default=DEFAULT_PLOT)
    args = parser.parse_args()
    warnings.filterwarnings("ignore")

    reference_check()
    best = continuous_table(("framefem",) + (() if args.no_raami else ("raami",)))
    faithful_table()
    if not args.no_multistart:
        multi_start_study(args.plot, args.starts, args.workers)
    if not args.no_discrete:
        two_phase_study(args.workers)
        discrete_runs(best)


if __name__ == "__main__":
    main()
