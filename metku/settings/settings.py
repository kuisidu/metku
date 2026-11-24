#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#  This source code is licensed under the MIT license. See LICENSE in the repository root directory.
#  Copyright (c) 2022. Metku team.
#  All rights reserved.

from dataclasses import dataclass, field
from typing import ClassVar

import numpy as np

from metku.settings.units import Force, Mass, Unit


@dataclass
class SIBaseUnit:
    name: str = None
    symbol: str = None
    value: float = 1
    factor: float = 1
    s: float = 0
    m: float = 0
    kg: float = 0
    A: float = 0
    K: float = 0
    mol: float = 0
    cd: float = 0

    @property
    def units(self):
        return self.s, self.m, self.kg, self.A, self.K, self.mol, self.cd

    def as_array(self):
        return np.array(self.units)

    def __add__(self, other):
        if isinstance(other, SIBaseUnit):
            return self.value + other.value

    def __mul__(self, other):
        if isinstance(other, SIBaseUnit):
            self.value *= other.value
            self.as_array()
        return self.value * self.as_array()

    def __rmul__(self, other):
        self.value *= other
        return self.value * self.as_array()


class Length:
    mm: ClassVar[SIBaseUnit] = SIBaseUnit(name="millimeter", symbol="mm", m=1e-3)
    m: ClassVar[SIBaseUnit] = SIBaseUnit(name="meter", symbol="m", m=1)


@dataclass
class Parameters:
    length: SIBaseUnit = field(default_factory=lambda: Length.mm)
    force: Unit = field(default_factory=lambda: Force.N)
    mass: Unit = field(default_factory=lambda: Mass.kg)


Settings = Parameters()

if __name__ == '__main__':
    mass = 100 * Length.m
    mass2 = 1000 * Length.mm
    print(mass)
