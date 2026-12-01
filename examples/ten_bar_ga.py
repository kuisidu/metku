#!/usr/bin/env python3
"""Genetic algorithm on the thesis 10-bar truss with the 42-value catalogue (thesis: 2489.95 kg).

Runs the GA from random starts (10 seeds per setting, no starting design) with the default
options and with other operators / constraint handling / elitism / replacement, and prints the
mass reached, how often the thesis optimum is found, the analyses requested (``n_evals``: every
requested design counts, repeated ones too) and the distinct designs among them, and the time.
``--quick`` runs a small subset.

    python examples/ten_bar_ga.py [--seeds N] [--workers N] [--quick]

Operators are chosen by name (``selection``, ``crossover``, ``mutation``) or given as callables,
see ``docs/optimization-architecture.md``. Results: ``docs/refactoring/12-thesis-ten-bar.md``.
"""

from __future__ import annotations

import argparse
import logging
import os
import time
import warnings
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from metku.optimization.solvers import get_solver
from metku.optimization_problems.ten_bar import (
    THESIS_CATALOG,
    THESIS_DISCRETE_MASS,
    THESIS_SI,
    THESIS_X0,
    TenBarModel,
)

TOL = 0.01  # kg: "reached the thesis optimum"
UNLIMITED = 10**6  # patience of the budget-limited runs: only max_evals stops them


def budget(n, **options):
    """The GA defaults (or ``options`` instead) stopped by ``n`` requested analyses only."""
    return {"max_evals": n, "patience": UNLIMITED, **options}


# (label, GA options, generation limit); the rows differ from the default in one setting
SETTINGS = [
    ("shipped default, patience 30, 100 gen", dict(), 100),
    (
        "previous GA (pop 20, rate .2, elite 1)",
        dict(pop_size=20, elite=1, mutation="neighbour", max_evals=6000, patience=UNLIMITED),
        UNLIMITED,
    ),
    ("6000: default", budget(6000), UNLIMITED),
    ("6000: selection tournament 2", budget(6000, tournament=2), UNLIMITED),
    ("6000: selection tournament 5", budget(6000, tournament=5), UNLIMITED),
    ("6000: selection rank", budget(6000, selection="rank"), UNLIMITED),
    ("6000: selection roulette", budget(6000, selection="roulette"), UNLIMITED),
    ("6000: selection truncation 0.5", budget(6000, selection="truncation"), UNLIMITED),
    ("6000: crossover one_point", budget(6000, crossover="one_point"), UNLIMITED),
    ("6000: crossover two_point", budget(6000, crossover="two_point"), UNLIMITED),
    ("6000: crossover uniform", budget(6000, crossover="uniform"), UNLIMITED),
    ("6000: crossover blend", budget(6000, crossover="blend"), UNLIMITED),
    ("6000: mutation neighbour", budget(6000, mutation="neighbour"), UNLIMITED),
    (
        "6000: mutation neighbour steps 2",
        budget(6000, mutation="neighbour", mutation_params=dict(steps=2)),
        UNLIMITED,
    ),
    ("6000: mutation uniform reset", budget(6000, mutation="uniform"), UNLIMITED),
    ("6000: gaussian sigma 0.05", budget(6000, mutation_params=dict(sigma=0.05)), UNLIMITED),
    ("6000: gaussian sigma 0.2", budget(6000, mutation_params=dict(sigma=0.2)), UNLIMITED),
    ("6000: mutation rate 0.1", budget(6000, mutation_rate=0.1), UNLIMITED),
    ("6000: mutation rate 0.3", budget(6000, mutation_rate=0.3), UNLIMITED),
    ("6000: crossover rate 1.0", budget(6000, crossover_rate=1.0), UNLIMITED),
    ("6000: elite 0", budget(6000, elite=0), UNLIMITED),
    ("6000: elite 1", budget(6000, elite=1), UNLIMITED),
    ("6000: elite 5", budget(6000, elite=5), UNLIMITED),
    (
        "6000: static penalty 1e3",
        budget(6000, constraint_handling="static", penalty_factor=1e3),
        UNLIMITED,
    ),
    (
        "6000: static penalty 1e4",
        budget(6000, constraint_handling="static", penalty_factor=1e4),
        UNLIMITED,
    ),
    (
        "6000: static penalty 1e5",
        budget(6000, constraint_handling="static", penalty_factor=1e5),
        UNLIMITED,
    ),
    ("6000: mu+lambda replacement", budget(6000, replacement="plus"), UNLIMITED),
    ("6000: restart after 15", budget(6000, restart_after=15), UNLIMITED),
    ("6000: pop 20", budget(6000, pop_size=20), UNLIMITED),
    ("6000: pop 50", budget(6000, pop_size=50), UNLIMITED),
    ("6000: pop 100", budget(6000, pop_size=100), UNLIMITED),
    ("15000: default", budget(15000), UNLIMITED),
    ("15000: restart after 15", budget(15000, restart_after=15), UNLIMITED),
    ("30000: default", budget(30000), UNLIMITED),
    ("30000: restart after 15", budget(30000, restart_after=15), UNLIMITED),
]
QUICK = (0, 1, 2)


class GenerationLog(logging.Handler):
    """``(best feasible mass, analyses so far)`` after every generation."""

    def __init__(self):
        super().__init__(logging.INFO)
        self.rows = []

    def emit(self, record):
        _, best, violation, n_evals = record.args
        self.rows.append((best if violation <= 1e-9 else np.inf, n_evals))


def run(job):
    options, generations, seed = job
    model = TenBarModel.create("framefem", THESIS_SI)
    log = GenerationLog()
    logger = logging.getLogger("metku.optimization.solvers.ga")
    logger.addHandler(log)
    logger.setLevel(logging.INFO)
    t0 = time.perf_counter()
    try:
        res = get_solver("ga", **options).solve(
            model.problem(THESIS_X0, THESIS_CATALOG), maxiter=generations, seed=seed, verb=True
        )
    finally:
        logger.removeHandler(log)
    hit = next((n for f, n in log.rows if f <= THESIS_DISCRETE_MASS + TOL), None)
    return dict(
        mass=res.f,
        feasible=res.feasible,
        analyses=res.n_evals,
        distinct=res.n_distinct,
        hit=hit,
        secs=time.perf_counter() - t0,
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--seeds", type=int, default=10)
    parser.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1))
    parser.add_argument("--quick", action="store_true")
    parser.add_argument("--only", default="", help="run the settings whose label contains this")
    args = parser.parse_args()
    warnings.filterwarnings("ignore")
    settings = [SETTINGS[i] for i in QUICK] if args.quick else SETTINGS
    settings = [s for s in settings if args.only in s[0]]
    print(
        f"GA on the 10-bar truss, 42-value catalogue, {args.seeds} seeds, no starting design "
        f"(thesis optimum {THESIS_DISCRETE_MASS} kg)"
    )
    print(
        f"{'setting':42}{'mean kg':>9}{'best':>9}{'worst':>9}{'found':>7}{'analyses':>9}"
        f"{'distinct':>9}{'to find':>9}{'time s':>8}  feasible"
    )
    with ProcessPoolExecutor(args.workers) as pool:
        for label, options, generations in settings:
            runs = list(pool.map(run, [(options, generations, s) for s in range(args.seeds)]))
            mass = np.array([r["mass"] for r in runs])
            hits = [r["hit"] for r in runs if r["hit"] is not None]
            to_find = f"{np.mean(hits):9.0f}" if hits else f"{'-':>9}"
            print(
                f"{label:42}{mass.mean():9.2f}{mass.min():9.2f}{mass.max():9.2f}"
                f"{len(hits):4d}/{args.seeds:<2d}{np.mean([r['analyses'] for r in runs]):9.0f}"
                f"{np.mean([r['distinct'] for r in runs]):9.0f}"
                f"{to_find}{np.mean([r['secs'] for r in runs]):8.1f}  "
                f"{all(r['feasible'] for r in runs)}",
                flush=True,
            )


if __name__ == "__main__":
    main()
