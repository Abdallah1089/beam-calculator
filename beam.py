"""Beam analysis: support reactions, shear force, bending moment and deflection.

Sign convention
---------------
- Loads are positive DOWNWARDS (point loads in N, UDLs in N/m).
- Shear force is positive when the part of the beam left of the cut is pushed up.
- Bending moment is positive when SAGGING.
- Deflection is positive UPWARDS, so a sagging beam has negative deflection.
- x is measured in metres from the left end of the beam.

Method
------
1. Reactions from static equilibrium (sum of forces and moments = 0).
2. Shear force V(x) and bending moment M(x) by summing everything left of x.
3. Deflection from EI * y'' = M(x), integrated twice numerically, with the
   integration constants fixed by the support boundary conditions.
"""

from dataclasses import dataclass

import numpy as np
import matplotlib.pyplot as plt


@dataclass
class PointLoad:
    P: float  # load in N (downwards positive)
    x: float  # position in m from the left end


@dataclass
class UDL:
    w: float      # load intensity in N/m (downwards positive)
    start: float  # start position in m
    end: float    # end position in m


def _cumulative_trapezoid(f, x):
    """Running integral of f(x) from x[0], same length as x (starts at 0)."""
    steps = (f[1:] + f[:-1]) / 2 * np.diff(x)
    return np.concatenate(([0.0], np.cumsum(steps)))


class Beam:
    """A straight beam with constant EI.

    support:
        "simply_supported" - pin + roller at the positions in `supports`
                             (default: both ends). Supports inside the span
                             give overhangs.
        "cantilever"       - fixed at x = 0, free at x = length.
    """

    def __init__(self, length, E, I, support="simply_supported",
                 supports=None, n_points=2001):
        if support not in ("simply_supported", "cantilever"):
            raise ValueError("support must be 'simply_supported' or 'cantilever'")
        self.L = float(length)
        self.E = float(E)
        self.I = float(I)
        self.support = support
        self.supports = tuple(supports) if supports else (0.0, self.L)
        self.loads = []
        self.x = np.linspace(0.0, self.L, n_points)

    # ---- adding loads ---------------------------------------------------
    def add_point_load(self, P, x):
        if not 0 <= x <= self.L:
            raise ValueError(f"point load at x={x} is off the beam")
        self.loads.append(PointLoad(P, x))
        return self

    def add_udl(self, w, start=0.0, end=None):
        end = self.L if end is None else end
        if not 0 <= start < end <= self.L:
            raise ValueError("UDL must satisfy 0 <= start < end <= length")
        self.loads.append(UDL(w, start, end))
        return self

    # ---- statics --------------------------------------------------------
    def _total_load_and_moment_about(self, a):
        """Total downward load, and its clockwise moment about x = a."""
        F = 0.0
        M = 0.0
        for load in self.loads:
            if isinstance(load, PointLoad):
                F += load.P
                M += load.P * (load.x - a)
            else:
                force = load.w * (load.end - load.start)
                centroid = (load.start + load.end) / 2
                F += force
                M += force * (centroid - a)
        return F, M

    def reactions(self):
        """Returns a dict of reactions (upwards positive, moments sagging +)."""
        if self.support == "cantilever":
            F, M0 = self._total_load_and_moment_about(0.0)
            # Wall moment is hogging, so negative in the sagging convention.
            return {"R_A": F, "M_A": -M0}

        a, b = self.supports
        F, M_a = self._total_load_and_moment_about(a)
        R_B = M_a / (b - a)        # moments about A
        R_A = F - R_B              # vertical equilibrium
        return {"R_A": R_A, "R_B": R_B}

    # ---- internal forces ------------------------------------------------
    def shear_force(self):
        x = self.x
        V = np.zeros_like(x)
        r = self.reactions()
        if self.support == "cantilever":
            V += r["R_A"]
        else:
            a, b = self.supports
            V += np.where(x >= a, r["R_A"], 0.0)
            V += np.where(x >= b, r["R_B"], 0.0)
        for load in self.loads:
            if isinstance(load, PointLoad):
                V -= np.where(x >= load.x, load.P, 0.0)
            else:
                covered = np.clip(x, load.start, load.end) - load.start
                V -= load.w * covered
        return V

    def bending_moment(self):
        x = self.x
        M = np.zeros_like(x)
        r = self.reactions()
        if self.support == "cantilever":
            M += r["M_A"] + r["R_A"] * x
        else:
            a, b = self.supports
            M += np.where(x >= a, r["R_A"] * (x - a), 0.0)
            M += np.where(x >= b, r["R_B"] * (x - b), 0.0)
        for load in self.loads:
            if isinstance(load, PointLoad):
                M -= np.where(x >= load.x, load.P * (x - load.x), 0.0)
            else:
                covered = np.clip(x, load.start, load.end) - load.start
                lever = x - (load.start + covered / 2)  # x to centroid of loaded part
                M -= load.w * covered * lever
        return M

    # ---- deflection -----------------------------------------------------
    def slope_and_deflection(self):
        """Integrate EI y'' = M twice, then apply boundary conditions."""
        x = self.x
        curvature = self.bending_moment() / (self.E * self.I)
        slope_raw = _cumulative_trapezoid(curvature, x)
        defl_raw = _cumulative_trapezoid(slope_raw, x)

        if self.support == "cantilever":
            # y(0) = 0 and y'(0) = 0 are already satisfied.
            C1, C2 = 0.0, 0.0
        else:
            # y(a) = 0 and y(b) = 0 at the two supports.
            a, b = self.supports
            ya = np.interp(a, x, defl_raw)
            yb = np.interp(b, x, defl_raw)
            C1 = -(yb - ya) / (b - a)
            C2 = -ya - C1 * a

        slope = slope_raw + C1
        deflection = defl_raw + C1 * x + C2
        return slope, deflection

    # ---- summary + plots ------------------------------------------------
    def summary(self):
        V = self.shear_force()
        M = self.bending_moment()
        _, y = self.slope_and_deflection()
        iV, iM, iy = (int(np.argmax(np.abs(arr))) for arr in (V, M, y))
        return {
            "reactions": self.reactions(),
            "max_shear": (V[iV], self.x[iV]),
            "max_moment": (M[iM], self.x[iM]),
            "max_deflection": (y[iy], self.x[iy]),
        }

    def plot(self, filename=None, title="Beam analysis"):
        V = self.shear_force()
        M = self.bending_moment()
        _, y = self.slope_and_deflection()
        x = self.x

        fig, axes = plt.subplots(3, 1, figsize=(8, 8), sharex=True)
        panels = [
            (V / 1e3, "Shear force (kN)", "tab:blue"),
            (M / 1e3, "Bending moment (kN·m)", "tab:red"),
            (y * 1e3, "Deflection (mm)", "tab:green"),
        ]
        for ax, (data, label, colour) in zip(axes, panels):
            ax.plot(x, data, color=colour, linewidth=2)
            ax.fill_between(x, data, alpha=0.15, color=colour)
            ax.axhline(0, color="black", linewidth=0.8)
            ax.set_ylabel(label)
            ax.grid(alpha=0.3)
        axes[-1].set_xlabel("Position along beam, x (m)")
        axes[0].set_title(title)
        fig.tight_layout()
        if filename:
            fig.savefig(filename, dpi=150)
        return fig
