"""Multi-start study of the thesis 10-bar truss (Fig. 5.2) for several start distributions.

SLP with the thesis settings (mL = mU = m, gamma = 0.01, beta = 10, C = 2e5, tolerance 1e-4, 100
iterations, forward gradient) from N random starts per (distribution, variant, move limit).
Prints the table, writes it to ``docs/refactoring/12-thesis-ten-bar-multistart.md`` and saves
``ten_bar_multistart_summary.png`` / ``ten_bar_multistart_convergence.png`` next to ``--plot-dir``.

``python examples/ten_bar_multistart.py [--n 100] [--quick] [--workers 8]
[--dists uniform,mix] [--variants default,legacy] [--overlay uniform] [--plot-dir DIR]``.
The seeded results do not depend on ``--workers``.
"""

from __future__ import annotations

import argparse
import time
from collections import Counter
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from ten_bar_thesis import VARIANTS, _map, run_slp

from metku.optimization_problems.ten_bar import (
    START_KINDS,
    THESIS_SI,
    THESIS_SLP_MASS,
    TenBarModel,
    start_points,
)

PLOT_DIR = Path("ten_bar_results")  # relative to the current working directory
TABLE = (
    Path(__file__).resolve().parents[1] / "docs" / "refactoring" / "12-thesis-ten-bar-multistart.md"
)
LIMITS = (0.05, 0.1, 0.2)
MAXITER = 100
VARIANTS.update(
    {  # exploratory variants (not default behaviour)
        "legacy-relative": dict(
            adaptive_limits=False, penalty_update="monotone", move_limit_type="relative"
        ),
        "legacy-fixed-beta": dict(
            adaptive_limits=False, penalty_update="monotone", update_beta=False
        ),
        "thesis-literal": dict(adaptive_limits=False, penalty_update="monotone", grow_beta=False),
    }
)
CATEGORIES = ("optimum", "creeping", "stuck", "infeasible-at-limit")


def classify(r):
    """optimum | creeping (feasible, not optimum) | stuck (infeasible, stopped early) |
    infeasible-at-limit (infeasible, iteration limit hit)."""
    if r["feasible"]:
        return "optimum" if abs(r["mass"] / THESIS_SLP_MASS - 1) <= 5e-3 else "creeping"
    return "stuck" if r["n_iter"] < MAXITER else "infeasible-at-limit"


def job(args):
    dist, variant, m, k, x0 = args
    model, res, rows, secs = run_slp(x0, m=m, maxiter=MAXITER, variant=variant)
    f, v = np.array(rows).T if rows else (np.zeros(0), np.zeros(0))
    return dict(
        dist=dist,
        variant=variant,
        m=m,
        k=k,
        f=f,
        v=v,
        mass=res.f,
        n_iter=res.n_iter,
        feasible=res.feasible,
        viol=res.max_violation,
        analyses=res.n_evals,
        distinct=res.n_distinct,
        secs=secs,
        message=res.message,
        x0_mass=float(model.weight(x0)),
        x0_viol=model.max_violation(x0),
    )


def summarise(runs, dists, variants):
    rows = []
    for dist in dists:
        for variant in variants:
            for m in LIMITS:
                sel = [r for r in runs if (r["dist"], r["variant"], r["m"]) == (dist, variant, m)]
                cat = Counter(classify(r) for r in sel)
                n = len(sel)
                rows.append(
                    dict(
                        dist=dist,
                        variant=variant,
                        m=m,
                        n=n,
                        **{c: 100 * cat[c] / n for c in CATEGORIES},
                        infeasible=100 * sum(not r["feasible"] for r in sel) / n,
                        iters=np.median([r["n_iter"] for r in sel]),
                        analyses=np.median([r["analyses"] for r in sel]),
                        distinct=np.median([r["distinct"] for r in sel]),
                        repeated=sum(r["analyses"] != r["distinct"] for r in sel),
                        secs=np.median([r["secs"] for r in sel]),
                        messages=Counter(r["message"] for r in sel if not r["feasible"]),
                    )
                )
    return rows


def table_markdown(rows, n, workers, elapsed):
    out = [
        f"Multi-start SLP, N = {n} per cell, forward gradient, {MAXITER} iterations; "
        f"{workers} worker(s), {elapsed:.0f} s wall clock in total. Analyses = "
        "`OptimizationResult.n_evals` (every FE analysis requested, numerical gradient "
        "included, no cache credit); distinct = different designs among them "
        f"(`n_evals != n_distinct` in {sum(r['repeated'] for r in rows)} runs).",
        "",
        "| start | variant | m | optimum % | infeasible at end % | feasible, other % | "
        "iters (median) | analyses (median) | distinct (median) | time [s] (median) | "
        "infeasible stop reasons |",
        "|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for r in rows:
        why = ", ".join(f"{k}: {v}" for k, v in r["messages"].items()) or "-"
        out.append(
            f"| {r['dist']} | {r['variant']} | {r['m']} | {r['optimum']:.0f} | "
            f"{r['infeasible']:.0f} | {r['creeping']:.0f} | {r['iters']:.0f} | "
            f"{r['analyses']:.0f} | {r['distinct']:.0f} | {r['secs']:.1f} | {why} |"
        )
    return "\n".join(out) + "\n"


def plots(runs, rows, dists, variants, overlay, plot_dir, n):
    plot_dir.mkdir(parents=True, exist_ok=True)
    colours = {
        "optimum": "tab:green",
        "creeping": "tab:orange",
        "stuck": "tab:red",
        "infeasible-at-limit": "darkred",
    }
    fig, axes = plt.subplots(
        1, len(dists), figsize=(3.6 * len(dists), 4.2), sharey=True, squeeze=False
    )
    keys = [(v, m) for v in variants for m in LIMITS]
    for ax, dist in zip(axes[0], dists):
        bottom = np.zeros(len(keys))
        for cat in CATEGORIES:
            share = np.array(
                [
                    next(r[cat] for r in rows if (r["dist"], r["variant"], r["m"]) == (dist, v, m))
                    for v, m in keys
                ]
            )
            ax.bar(range(len(keys)), share, bottom=bottom, color=colours[cat], label=cat)
            bottom += share
        ax.set(title=dist, xticks=range(len(keys)))
        ax.set_xticklabels([f"{v}\n{m}" for v, m in keys], fontsize=6, rotation=90)
    axes[0, 0].set_ylabel("% of runs")
    axes[0, -1].legend(fontsize=7, loc="lower right")
    fig.suptitle(f"10-bar SLP multi-start, N = {n} per bar, labels: variant / move limit m")
    fig.tight_layout()
    fig.savefig(plot_dir / "ten_bar_multistart_summary.png", dpi=130)
    plt.close(fig)

    if overlay in dists:
        fig, axes = plt.subplots(
            len(variants),
            len(LIMITS),
            figsize=(4 * len(LIMITS), 2.8 * len(variants)),
            sharex=True,
            sharey=True,
            squeeze=False,
        )
        for i, variant in enumerate(variants):
            for j, m in enumerate(LIMITS):
                ax = axes[i, j]
                for r in runs:
                    if (r["dist"], r["variant"], r["m"]) != (overlay, variant, m) or not len(
                        r["f"]
                    ):
                        continue
                    cat = classify(r)
                    ax.plot(
                        np.arange(1, len(r["f"]) + 1), r["f"], color=colours[cat], alpha=0.4, lw=0.7
                    )
                ax.axhline(THESIS_SLP_MASS, color="k", ls=":", lw=1)
                ax.set(title=f"{variant}, m = {m}", ylim=(0, 6000))
        for ax in axes[-1]:
            ax.set_xlabel("iteration")
        for ax in axes[:, 0]:
            ax.set_ylabel("mass [kg]")
        fig.suptitle(
            f"start distribution: {overlay} (green optimum, orange creeping, red infeasible)"
        )
        fig.tight_layout()
        fig.savefig(plot_dir / "ten_bar_multistart_convergence.png", dpi=130)
        plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--n", type=int, default=100, help="starts per cell")
    ap.add_argument("--quick", action="store_true", help="N = 8, uniform + mix, default + legacy")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--dists", default=",".join(START_KINDS))
    ap.add_argument("--variants", default="default,legacy")
    ap.add_argument("--overlay", default="uniform")
    ap.add_argument("--plot-dir", type=Path, default=PLOT_DIR)
    ap.add_argument("--table", type=Path, default=TABLE)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()
    n, dists, variants = a.n, a.dists.split(","), a.variants.split(",")
    if a.quick:
        n, dists = 8, ["uniform", "mix"]
    model = TenBarModel.create("framefem", THESIS_SI)
    jobs = []
    for dist in dists:
        starts = start_points(dist, n, model, seed=a.seed)
        jobs += [
            (dist, v, m, k, x0) for v in variants for m in LIMITS for k, x0 in enumerate(starts)
        ]
    t0 = time.perf_counter()
    runs = _map(job, jobs, a.workers)
    elapsed = time.perf_counter() - t0
    rows = summarise(runs, dists, variants)
    text = table_markdown(rows, n, a.workers, elapsed)
    for variant in variants:
        bad = [r for r in runs if r["variant"] == variant and not r["feasible"]]
        if bad:
            v0 = np.array([r["x0_viol"] for r in bad])
            ok0 = np.array(
                [r["x0_viol"] for r in runs if r["variant"] == variant and r["feasible"]]
            )
            text += (
                f"\n{variant}: {len(bad)} infeasible ends; start max violation of those "
                f"min/median/max = {v0.min():.1f}/{np.median(v0):.1f}/{v0.max():.1f}; of the "
                f"feasible ends median {np.median(ok0):.1f} (max {ok0.max():.1f}).\n"
            )
    print(text)
    a.table.write_text(text, encoding="utf-8")
    plots(runs, rows, dists, variants, a.overlay, a.plot_dir, n)
    print("saved table", a.table, "and plots in", a.plot_dir)


if __name__ == "__main__":
    main()
