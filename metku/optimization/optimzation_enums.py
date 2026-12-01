#!/usr/bin/env python3
# -*- coding: utf-8 -*-

#  This source code is licensed under the MIT license. See LICENSE in the repository root directory.
#  Copyright (c) 2022. Metku team.
#  All rights reserved.

from enum import Enum, auto, StrEnum


class UpperStrEnum(StrEnum):
    """String enum whose values are upper-cased."""
    def __new__(cls, value):
        obj = str.__new__(cls, value.upper())
        obj._value_ = obj
        return obj


class ObjectiveTypeEnum(UpperStrEnum):
    MIN = auto()
    MAX = auto()


class _LenientStrEnum(StrEnum):
    """StrEnum whose lookup ignores case and surrounding whitespace."""
    @classmethod
    def _missing_(cls, value):
        if isinstance(value, str):
            key = value.strip().lower()
            for member in cls:
                if member.value.lower() == key:
                    return member
        return None


class ConstraintType(_LenientStrEnum):
    """Constraint sense: g(x) < 0, g(x) > 0 or g(x) = 0 ('<=', '>=' and '==' are aliases)."""
    LT = "<"
    GT = ">"
    EQ = "="

    @classmethod
    def _missing_(cls, value):
        aliases = {"<=": cls.LT, ">=": cls.GT, "==": cls.EQ}
        if isinstance(value, str) and value.strip() in aliases:
            return aliases[value.strip()]
        return super()._missing_(value)


class LPBackend(_LenientStrEnum):
    ORTOOLS = "ortools"
    GUROBI = "gurobi"


class MoveLimitType(_LenientStrEnum):
    """RANGE: move limits relative to the variable range; RELATIVE: to the current value."""
    RANGE = "range"
    RELATIVE = "relative"


class DifferenceScheme(_LenientStrEnum):
    """Finite difference scheme: FORWARD costs n + 1 evaluations, CENTRAL 2 n."""
    FORWARD = "forward"
    CENTRAL = "central"


class ScipyMethod(_LenientStrEnum):
    """Methods of the obsolete ``OptimizationProblem.solve`` wrapper."""
    SLSQP = "slsqp"
    TRUST_CONSTR = "trust-constr"


class ProblemType(StrEnum):
    CONTINUOUS = "continuous"
    DISCRETE = "discrete"
    INDEX = "index"


class SolverName(_LenientStrEnum):
    """Names under which solvers are registered (``get_solver``); lookup ignores case."""
    SLP = "slp"
    MISLP = "mislp"
    GA = "ga"
    VNS = "vns"
    SLSQP = "slsqp"
    COBYLA = "cobyla"
    TRUST_CONSTR = "trust-constr"
    DISCRETE_VNS = "discrete-vns"


class SelectionMethod(_LenientStrEnum):
    """Parent selection of the genetic algorithm (``register_selection`` adds more names)."""
    TOURNAMENT = "tournament"
    ROULETTE = "roulette"
    RANK = "rank"
    TRUNCATION = "truncation"


class CrossoverMethod(_LenientStrEnum):
    """Recombination of the genetic algorithm (``register_crossover`` adds more names)."""
    ONE_POINT = "one_point"
    TWO_POINT = "two_point"
    UNIFORM = "uniform"
    BLEND = "blend"
    MIXED = "mixed"


class MutationMethod(_LenientStrEnum):
    """Mutation of the genetic algorithm (``register_mutation`` adds more names)."""
    UNIFORM = "uniform"
    NEIGHBOUR = "neighbour"
    GAUSSIAN = "gaussian"


class ConstraintHandling(_LenientStrEnum):
    """DEB: feasibility rules (feasible beats infeasible, infeasible ranked by violation);
    STATIC: objective plus a fixed factor times the total violation."""
    DEB = "deb"
    STATIC = "static"


class ObjectiveEnum(Enum):
    WEIGHT = 1
    COST = 2
