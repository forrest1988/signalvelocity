"""Flow model: signal A turns into B by moving along the genome and by gain or loss in place.

With ``D = B - A``, a flux ``J`` (signal carried past a point, positive = to the right) and a
source ``S`` (signal that appears or disappears in place)::

    dJ/dx = S - D

Many pairs (J, S) explain the same change. The model takes the cheapest one,

    minimise  sum(J^2 / rho) + reach^2 * sum(S^2 / rho),      rho = (A + B) / 2,

a linearised form of unbalanced optimal transport. ``reach`` (bp) sets the distance over which
movement is cheaper than separate loss and gain. It is a description of the change, not proof
that the same molecules moved.

For drawing, a point at height y inside the shape moves sideways with ``J / rho`` and up or down
with ``y * D / rho``. The vertical direction therefore always has the sign of the local change:
lines sink where signal is lost and rise where it is gained.

Below the lower of the two tracks the signal is the same in A and B. ``unchanged`` decides what
lines look like there: grey, no lines at all (hide), or coloured like the rest (colour).

``viewer_assets/engine.js`` holds a port of this file; change both together (tests/test_viewer.py).
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

FLOOR = 0.02            # added to rho, as a fraction of the maximum
FLANK_REACH = 2         # hidden flanks: this many times the reach on each side
SPACING = 0.115         # inches between lines at density 1
DENSITY, WEIGHT, MIN_CHANGE = 2.0, 0.5, 0.01        # defaults of the user settings
UNCHANGED = ("grey", "hide", "colour")               # lines below both tracks; first = default
STEP, MIN_LENGTH, BASE = 0.015, 0.12, 0.01          # inches
MIN_LENGTH_HIDE = 0.06  # shortest line when lines are kept inside the changed part
HEAD_CHANGED, HEAD_SHARED = 0.09, 0.5               # inches: shorter stretches get no arrow head
SEED_HEIGHTS = (0.5, 0.2, 0.8, 0.35, 0.65, 0.08, 0.93)
FULL_COLOUR = 0.15      # |D| / max at which a line has its full colour


def auto_reach(length: int) -> int:
    """A tenth of the region, rounded to two digits."""
    r = max(1, length // 10)
    m = 10 ** max(0, len(str(r)) - 2)
    return (r + m // 2) // m * m


def flow_flank_bins(reach: float, bin_size: int, minimum: int) -> int:
    return max(minimum, math.ceil(FLANK_REACH * reach / bin_size))


@dataclass
class Flow:
    """Flow per bin (hidden flanks included); bin ``i`` is centred at ``x0 + (i + 0.5) * dx``.

    ``D = S + moved``: the change is the part gained or lost in place plus the part that
    movement brings in or takes away.
    """

    x0: int
    dx: int
    J: np.ndarray
    S: np.ndarray
    D: np.ndarray
    rho: np.ndarray
    reach: float

    @property
    def moved(self) -> np.ndarray:
        return self.D - self.S


def solve_flow(a, b, dx: float, reach: float, scale: float):
    """(J, S, D, rho) with the cheapest J and S for binned signals; no flux at the ends."""
    a, b = np.maximum(a, 0), np.maximum(b, 0)
    d = b - a
    rho = (a + b) / 2 + FLOOR * scale
    k = reach * reach
    # unknowns: flux through the n - 1 faces between bins; symmetric tridiagonal system
    diag = 2 / (rho[:-1] + rho[1:]) + k * (1 / rho[:-1] + 1 / rho[1:]) / dx ** 2
    off = -k / rho[1:-1] / dx ** 2
    v = d / rho
    rhs = -k * (v[:-1] - v[1:]) / dx
    n = diag.size
    c, f = np.zeros(n), np.zeros(n)
    c[0] = off[0] / diag[0] if n > 1 else 0.0
    f[0] = rhs[0] / diag[0]
    for i in range(1, n):
        m = diag[i] - off[i - 1] * c[i - 1]
        c[i] = off[i] / m if i < n - 1 else 0.0
        f[i] = (rhs[i] - off[i - 1] * f[i - 1]) / m
    for i in range(n - 2, -1, -1):
        f[i] -= c[i] * f[i + 1]
    left, right = np.concatenate([[0.0], f]), np.concatenate([f, [0.0]])
    return (left + right) / 2, (right - left) / dx + d, d, rho


def compute_flow(binned_a, binned_b, start: float, bin_size: int, reach: float, scale: float) -> Flow:
    """Flow for binned signals (flanks included) that begin at ``start``."""
    return Flow(start, bin_size, *solve_flow(binned_a, binned_b, bin_size, reach, scale), reach)


class Tracer:
    """Evenly spaced flow lines in inches on a panel of ``width`` x ``height``."""

    def __init__(self, flow: Flow, plan, sig, vmax, y_top, width, height, density=DENSITY,
                 cut=MIN_CHANGE, unchanged=UNCHANGED[0]):
        if unchanged not in UNCHANGED:
            raise ValueError(f"unchanged = '{unchanged}' (use {', '.join(UNCHANGED)})")
        self.w, self.h, self.sep, self.cut = width, height, SPACING / density, cut
        # points kept to measure distances: closer together when the lines are
        self.keep = min(3, max(1, int(self.sep / STEP / 2)))
        self.bp = (plan.disp_end - plan.disp_start) / width               # bp per inch
        self.off = (plan.disp_start - flow.x0) / flow.dx - 0.5
        self.per = self.bp / flow.dx
        self.u = (flow.J / flow.rho / self.bp).tolist()
        self.v = (flow.D / flow.rho).tolist()
        self.s = (np.hypot(flow.J / flow.reach, flow.D) / vmax).tolist()
        self.d = (flow.D / vmax).tolist()
        self.env, self.low = ((np.minimum(f(sig.bp_a, sig.bp_b), y_top) * height / y_top).tolist()
                              for f in (np.maximum, np.minimum))
        self.unchanged = unchanged
        self.eper = self.bp / sig.bp_res
        self.grid: dict = {}

    def top(self, x):
        return self.env[min(max(int(x * self.eper), 0), len(self.env) - 1)]

    def bottom(self, x):
        """Height of the lower track: signal below it is present in both."""
        return self.low[min(max(int(x * self.eper), 0), len(self.low) - 1)]

    def at(self, x, arr):
        t = min(max(x * self.per + self.off, 0.0), len(arr) - 1.0)
        i = min(int(t), len(arr) - 2)
        return arr[i] + (t - i) * (arr[i + 1] - arr[i])

    def direction(self, x, y):
        u, v = self.at(x, self.u), y * self.at(x, self.v)
        m = math.sqrt(u * u + v * v)
        return (u / m, v / m) if m > 0 else (0.0, 0.0)

    def inside(self, x, y):
        return (0 <= x <= self.w and BASE <= y <= self.top(x) and self.at(x, self.s) >= self.cut
                and (self.unchanged != "hide" or y >= self.bottom(x)))

    def near(self, x, y, r):
        cx, cy = int(x / self.sep), int(y / self.sep)
        for i in range(cx - 1, cx + 2):
            for j in range(cy - 1, cy + 2):
                for p in self.grid.get((i, j), ()):
                    if (p[0] - x) * (p[0] - x) + (p[1] - y) * (p[1] - y) < r * r:
                        return True
        return False

    def trace(self, x, y, sign):
        out = []
        for _ in range(3000):
            u, v = self.direction(x, y)
            if u == 0 and v == 0:
                break
            u, v = self.direction(x + sign * u * STEP / 2, y + sign * v * STEP / 2)
            x, y = x + sign * u * STEP, y + sign * v * STEP
            if not self.inside(x, y) or self.near(x, y, 0.55 * self.sep):
                break
            out.append((x, y))
        return out

    def lines(self):
        out, hide = [], self.unchanged == "hide"
        for part in SEED_HEIGHTS:
            for k in range(int(self.w / (self.sep / 2))):
                x = (k + 0.5) * self.sep / 2
                low = self.bottom(x) if hide else 0.0
                y = low + part * (self.top(x) - low)
                if not self.inside(x, y) or self.near(x, y, 0.95 * self.sep):
                    continue
                line = self.trace(x, y, -1)[::-1] + [(x, y)] + self.trace(x, y, 1)
                if (len(line) - 1) * STEP < (MIN_LENGTH_HIDE if hide else MIN_LENGTH):
                    continue
                out.append(line)
                for p in line[::self.keep] + [line[-1]]:
                    self.grid.setdefault((int(p[0] / self.sep), int(p[1] / self.sep)), []).append(p)
        return out

    def styles(self, line):
        """Per point: colour position (-1 = loss, 0 = neutral, 1 = gain), width in points, and
        whether it is drawn in the grey of unchanged signal.

        Colour and width are rounded, so that a line consists of a few pieces of constant style.
        """
        out = []
        for x, y in line:
            c = min(max(self.at(x, self.d) / FULL_COLOUR, -1.0), 1.0)
            w = 0.5 + 1.4 * math.sqrt(min(self.at(x, self.s), 1.0))
            out.append((math.floor(c * 8 + 0.5) / 8, math.floor(w * 5 + 0.5) / 5,
                        self.unchanged == "grey" and y < self.bottom(x)))
        return out


def pieces(styles):
    """Index ranges ``(first, last)`` of equal style; neighbours share a point."""
    out, i = [], 0
    for j in range(1, len(styles) + 1):
        if j == len(styles) or styles[j] != styles[i]:
            out.append((i, min(j, len(styles) - 1)))
            i = j
    return [(a, b) for a, b in out if b > a]


def stretches(styles):
    """Parts of a line that get arrow heads: ``(first, last)`` of changed or unchanged signal.

    Short parts are left out; when all are short, the longest one is returned.
    """
    out, i = [], 0
    for j in range(1, len(styles) + 1):
        if j == len(styles) or styles[j][2] != styles[i][2]:
            out.append((i, j - 1))
            i = j
    long = [(a, b) for a, b in out
            if (b - a) * STEP >= (HEAD_SHARED if styles[a][2] else HEAD_CHANGED)]
    return long or [max(out, key=lambda r: r[1] - r[0])]


def arrow_heads(line, styles, size=0.075, every=1.1):
    """Triangles (inches) along a line: one in the middle of each stretch, more on long ones."""
    out = []
    for a, b in stretches(styles):
        n = max(1, int((b - a) * STEP / every + 0.5))
        for k in range(n):
            i = min(max(a + int((k + 0.55) / n * (b - a)), 1), len(line) - 1)
            (x0, y0), (x, y) = line[max(i - 3, 0)], line[i]
            m = math.sqrt((x - x0) ** 2 + (y - y0) ** 2)
            c, s = (x - x0) / m, (y - y0) / m
            out.append((i, [(x + size * (p * c - q * s), y + size * (p * s + q * c))
                            for p, q in ((0.55, 0), (-0.45, 0.42), (-0.45, -0.42))]))
    return out
