# -*- coding: utf-8 -*-
# Copyright 2022 Kristo Mela
# This source code is licensed under the MIT license. See LICENSE in the repository root directory.
# Author(s): Kristo Mela
"""
Created on Mon Jan 29 20:13:49 2018

@author: kmela

Class for steel beam. ``metku.structures`` must not depend on the FEM layer, so the beam is
analysed here with a small direct-stiffness Euler-Bernoulli solver (horizontal beam, dofs
ux, uy, rz per node). Units: mm, N, MPa.

"""

import numpy as np

# Constrained dofs (ux, uy, rz) for each support condition
SUPPORT_DOFS = {
    "Free": (),
    "Hinge": (0, 1),
    "X": (0,),
    "Y": (1,),
    "Rigid": (0, 1, 2),
}


class SteelBeam:
    def __init__(self, profile, spans=None, supports=("Hinge", "Y")):
        """Constructor

        profile -- member profile (a steel cross-section, e.g. ``metku.sections.steel.WISection``)
        spans -- list of spans [mm]
        supports -- list of support conditions, one for each support line. Possible values are:
                "Free" .. no support
                "Hinge" .. x- and y- displacements fixed
                "X" .. x-direction fixed
                "Y" .. y-direction fixed
                "Rigid" .. all degrees of freedom fixed

        """

        self.profile = profile
        self.spans = [6.0e3] if spans is None else list(spans)
        self.supports = list(supports)
        if len(self.supports) != len(self.spans) + 1:
            raise ValueError("Number of supports must be the number of spans + 1")
        for s in self.supports:
            if s not in SUPPORT_DOFS:
                raise ValueError(f"Unknown support condition {s!r}")

        self.forces = []
        self.moments = []
        self.loads = []

        self.xcoords = None
        self.displacements = None
        self.element_moments = None

    def nspan(self):
        """Number of spans"""
        return len(self.spans)

    def length(self):
        """Beam length"""
        return sum(self.spans)

    def add_force(self, x, val):
        """Adds a point force to the beam
        input: x .. x-coordinate [mm]
            val .. magnitude [N]. The sign gives the direction (positive is +y)
        """
        self.forces.append((x, val))
        self.displacements = None

    def add_moment(self, x, val):
        """Adds a point moment to the beam
        input: x .. x-coordinate [mm]
            val .. magnitude [Nmm]. Positive is counter-clockwise
        """
        self.moments.append((x, val))
        self.displacements = None

    def add_load(self, q):
        """Adds a uniformly distributed load over the whole beam
        input: q .. load per length [N/mm]. Positive is +y
        """
        self.loads.append(q)
        self.displacements = None

    def mesh(self, nel=10):
        """Generate the nodal coordinates
        input: nel .. number of elements for each span
        """
        x = 0.0
        xs = [x]
        for span in self.spans:
            xs.extend(x + span * (i + 1) / nel for i in range(nel))
            x += span
        xs.extend(p for p, _ in self.forces + self.moments)

        self.xcoords = np.array(_unique_sorted(xs))
        return self.xcoords

    def calculate(self, nel=10):
        """Mesh the beam and solve it. Returns the nodal displacements [ux, uy, rz] as an
        array of shape (nnodes, 3) (mm, mm, rad)."""
        xs = self.mesh(nel)
        n = len(xs)
        E = self.profile.E
        A = self.profile.A
        I = float(np.atleast_1d(self.profile.I)[0])
        q = sum(self.loads)

        def node_at(p):
            return int(np.argmin(np.abs(xs - p)))

        K = np.zeros((3 * n, 3 * n))
        kes = []
        f = np.zeros(3 * n)
        for e in range(n - 1):
            L = xs[e + 1] - xs[e]
            a, b = E * A / L, E * I / L**3
            ke = np.array([
                [a, 0, 0, -a, 0, 0],
                [0, 12 * b, 6 * b * L, 0, -12 * b, 6 * b * L],
                [0, 6 * b * L, 4 * b * L**2, 0, -6 * b * L, 2 * b * L**2],
                [-a, 0, 0, a, 0, 0],
                [0, -12 * b, -6 * b * L, 0, 12 * b, -6 * b * L],
                [0, 6 * b * L, 2 * b * L**2, 0, -6 * b * L, 4 * b * L**2],
            ])  # fmt: skip
            idx = np.arange(3 * e, 3 * e + 6)
            K[np.ix_(idx, idx)] += ke
            kes.append(ke)
            f[idx] += [0, q * L / 2, q * L**2 / 12, 0, q * L / 2, -q * L**2 / 12]
        for p, val in self.forces:
            f[3 * node_at(p) + 1] += val
        for p, val in self.moments:
            f[3 * node_at(p) + 2] += val

        fixed = []
        x = 0.0
        for i, s in enumerate(self.supports):
            fixed.extend(3 * node_at(x) + d for d in SUPPORT_DOFS[s])
            if i < len(self.spans):
                x += self.spans[i]
        free = np.setdiff1d(np.arange(3 * n), fixed)

        u = np.zeros(3 * n)
        try:
            u[free] = np.linalg.solve(K[np.ix_(free, free)], f[free])
        except np.linalg.LinAlgError as exc:
            raise ValueError("The beam is a mechanism: check the supports") from exc

        # Bending moments at the element ends: M = k u - equivalent nodal load (end moments)
        moments = []
        for e in range(n - 1):
            idx = np.arange(3 * e, 3 * e + 6)
            L = xs[e + 1] - xs[e]
            fe = kes[e] @ u[idx] - np.array([0, q * L / 2, q * L**2 / 12, 0, q * L / 2, -q * L**2 / 12])  # fmt: skip
            moments.append((-fe[2], fe[5]))

        self.displacements = u.reshape(n, 3)
        self.element_moments = moments
        return self.displacements

    def max_moment(self):
        """Largest absolute bending moment [Nmm] (calculates if needed)"""
        if self.displacements is None:
            self.calculate()
        return max(abs(m) for pair in self.element_moments for m in pair)

    def max_deflection(self):
        """Largest absolute vertical displacement [mm] (calculates if needed)"""
        if self.displacements is None:
            self.calculate()
        return float(np.max(np.abs(self.displacements[:, 1])))


def _unique_sorted(values, tol=1e-6):
    out = []
    for v in sorted(values):
        if not out or v - out[-1] > tol:
            out.append(v)
    return out


if __name__ == "__main__":
    from metku.sections.steel import WISection

    beam = SteelBeam(WISection(300, 8, [150, 150], [12, 12]), spans=[6.0e3])
    beam.add_load(-10.0)
    beam.calculate(nel=10)
    print(f"Max moment {beam.max_moment() * 1e-6:.2f} kNm (q*L^2/8 = {10 * 6.0**2 / 8:.2f} kNm)")
    print(f"Max deflection {beam.max_deflection():.2f} mm")
