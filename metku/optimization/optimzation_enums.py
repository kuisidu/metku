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


class ProblemType(StrEnum):
    CONTINUOUS = "continuous"
    DISCRETE = "discrete"
    INDEX = "index"


class SolverName(StrEnum):
    GA = "GA"
    SLP = "SLP"
    MISLP = "MISLP"


class ObjectiveEnum(Enum):
    WEIGHT = 1
    COST = 2
