"""Draws example_flow_simulated.png: arrows and flow lines for four simulated changes."""
import os
import tempfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pyBigWig

from signalvelocity.pipeline import Settings, compute, region_flow
from signalvelocity.plotting import STYLE, apply_style, draw_tracks, draw_velocity, make_geometry
from signalvelocity.tracks import Region, Track

X = np.arange(12_000)
W, H, HT = 3.3, 1.15, 0.6


def peak(centre, width, height):
    return height * np.exp(-0.5 * ((X - centre) / width) ** 2)


CASES = [("Shift by 300 bp", peak(5_800, 250, 40), peak(6_100, 250, 40)),
         ("Spread, same total signal", peak(6_000, 220, 40), peak(6_000, 440, 20)),
         ("Gain in place", peak(6_000, 300, 20), peak(6_000, 300, 40)),
         ("Loss in place", peak(6_000, 300, 40), peak(6_000, 300, 20))]


def track(path, values, label):
    bw = pyBigWig.open(path, "w")
    bw.addHeader([("sim", X.size)])
    bw.addEntries("sim", 0, values=values.tolist(), span=1, step=1)
    bw.close()
    return Track(path, label)


apply_style()
fw, fh = 2 * W + 0.9, 2 * (2 * H + HT + 0.72) + 0.12
fig = plt.figure(figsize=(fw, fh))
with tempfile.TemporaryDirectory() as d:
    for i, (name, a, b) in enumerate(CASES):
        x0, y0 = 0.2 + (i % 2) * (W + 0.45), fh - 0.38 - (i // 2) * (2 * H + HT + 0.72)
        ta, tb = (track(os.path.join(d, f"{i}{q}.bw"), v, q) for q, v in (("A", a), ("B", b)))
        for row, style in enumerate(("arrows", "flow")):
            s = Settings(style=style, bins=50)
            plan, sig, fld, _ = compute(ta, tb, Region("sim", 4_500, 7_500), s)
            geom = make_geometry(plan.n_bins, fld.layers, fld.max_value, None, axis_width=W,
                                 velocity_height=H)
            y = y0 - (row + 1) * H - row * 0.12
            ax = fig.add_axes([x0 / fw, y / fh, W / fw, H / fh])
            draw_velocity(ax, fld, plan, sig, geom, grid=False, flow=region_flow(plan, sig, s))
            ax.set(xticks=[], yticks=[], ylabel="")
            ax.text(0.01, 0.97, style, transform=ax.transAxes, va="top", color=STYLE["ink2"])
            if not row:
                ax.set_title(f"{name}  (simulated)", loc="left", fontsize=9, fontweight="bold")
        ax = fig.add_axes([x0 / fw, (y - 0.08 - HT) / fh, W / fw, HT / fh])
        draw_tracks(ax, plan, sig, ("", ""))
        ax.set(xticks=[], yticks=[], ylabel="")
fig.savefig(os.path.join(os.path.dirname(os.path.abspath(__file__)), "example_flow_simulated.png"),
            dpi=170, facecolor="white")
