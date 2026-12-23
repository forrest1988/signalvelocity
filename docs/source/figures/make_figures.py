"""Draws the explanatory figures of the documentation (all simulated data)."""
import os
import tempfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pyBigWig

from signalvelocity.engine import H_WEIGHTS
from signalvelocity.pipeline import Settings, compute, region_flow
from signalvelocity.plotting import STYLE, apply_style, draw_velocity, make_geometry
from signalvelocity.tracks import Region, Track

HERE = os.path.dirname(os.path.abspath(__file__))
X = np.arange(12_000)
REGION = Region("sim", 4_500, 7_500)
W, H = 3.1, 1.25


def peak(centre, width, height):
    return height * np.exp(-0.5 * ((X - centre) / width) ** 2)


def tracks(folder, a, b):
    out = []
    for name, v in (("A", a), ("B", b)):
        path = os.path.join(folder, f"{name}.bw")
        bw = pyBigWig.open(path, "w")
        bw.addHeader([("sim", X.size)])
        bw.addEntries("sim", 0, values=v.tolist(), span=1, step=1)
        bw.close()
        out.append(Track(path, name))
    return out


def panel(ax, pair, s, look=None):
    plan, sig, fld, _ = compute(*pair, REGION, s)
    geom = make_geometry(plan.n_bins, fld.layers, fld.max_value, None, axis_width=W, velocity_height=H)
    draw_velocity(ax, fld, plan, sig, geom, grid=False, flow=region_flow(plan, sig, s), flow_look=look)
    ax.set(xticks=[], yticks=[], ylabel="")


def row(name, pair, cases):
    fig, axes = plt.subplots(1, len(cases), figsize=(len(cases) * (W + 0.15) + 0.1, H + 0.45))
    fig.subplots_adjust(left=0.01, right=0.99, bottom=0.03, top=H / (H + 0.4), wspace=0.05)
    for ax, (title, s, look) in zip(axes, cases):
        panel(ax, pair, s, look)
        ax.set_title(title, loc="left", fontsize=9, fontweight="bold")
    fig.savefig(os.path.join(HERE, name), dpi=170, facecolor="white")


def layers_figure():
    a = np.array([0.2, 0.4, 1.0, 2.2, 3.6, 4.3, 3.4, 2.0, 0.9, 0.4, 0.2])
    b = np.array([0.2, 0.3, 0.6, 1.2, 2.1, 3.2, 4.4, 4.6, 3.1, 1.4, 0.5])
    n, step = 5, 1.0
    fill = [np.clip(v[None] / step - np.arange(n)[:, None], 0, 1) for v in (a, b)]
    fig, axes = plt.subplots(1, 4, figsize=(9.6, 2.3))
    fig.subplots_adjust(left=0.035, right=0.995, bottom=0.12, top=0.86, wspace=0.12)
    ax = axes[0]
    ax.step(np.arange(12) - 0.5, np.append(a, a[-1]), where="post", color=STYLE["track_a"], lw=1.6)
    ax.step(np.arange(12) - 0.5, np.append(b, b[-1]), where="post", color=STYLE["track_b"], lw=1.6)
    ax.text(3.1, 4.05, "A", color=STYLE["track_a"], fontweight="bold")
    ax.text(8.0, 4.35, "B", color=STYLE["track_b"], fontweight="bold")
    ax.set_title("1  Mean signal per bin", loc="left", fontweight="bold", fontsize=9)
    greys = matplotlib.colors.LinearSegmentedColormap.from_list("g", ["#ffffff", "#6c7480"])
    div = matplotlib.colors.LinearSegmentedColormap.from_list("d", [STYLE["loss"], "#ffffff", STYLE["gain"]])
    grid = dict(edgecolors="#d5d9e0", linewidth=0.5)
    for ax, m, cmap, lo, title in ((axes[1], fill[0], greys, 0, "2  Layers of A"), (axes[2], fill[1], greys, 0, "2  Layers of B"),
                                   (axes[3], fill[1] - fill[0], div, -1, "3  B - A")):
        ax.pcolormesh(np.arange(12) - 0.5, np.arange(n + 1) * step, m, cmap=cmap, vmin=lo, vmax=1, **grid)
        ax.set_title(title, loc="left", fontweight="bold", fontsize=9)
    for ax in axes:
        ax.set(xlim=(-0.5, 10.5), ylim=(0, 5), xticks=[], yticks=range(6) if ax is axes[0] else [])
        for k in range(1, 5):
            ax.axhline(k, color="#d5d9e0", lw=0.5, zorder=0)
    fig.supxlabel("bins", fontsize=8, y=0.02)
    fig.savefig(os.path.join(HERE, "layers.png"), dpi=170, facecolor="white")


def kernel_figure():
    m = np.hstack([H_WEIGHTS[:, :0:-1], H_WEIGHTS])
    fig, ax = plt.subplots(figsize=(7.4, 1.9))
    fig.subplots_adjust(left=0.19, right=0.99, bottom=0.25, top=0.97)
    blues = matplotlib.colors.LinearSegmentedColormap.from_list("b", ["#f4f6f9", "#7d95bd"])
    ax.pcolormesh(np.arange(12) - 5.5, np.arange(4), np.log2(m), cmap=blues, edgecolors="white", linewidth=1.5)
    for i in range(3):
        for j in range(11):
            ax.text(j - 5, i + 0.5, f"{m[i, j]:.3g}", ha="center", va="center", fontsize=8, color=STYLE["ink"])
    ax.set(yticks=[0.5, 1.5, 2.5], yticklabels=["same layer", "1 layer above", "2 layers above"], xticks=range(-5, 6),
           xlabel="distance from the bin (bins)")
    ax.tick_params(length=0)
    ax.spines[:].set_visible(False)
    fig.savefig(os.path.join(HERE, "kernel.png"), dpi=170, facecolor="white")


apply_style()
layers_figure()
kernel_figure()
with tempfile.TemporaryDirectory() as d:
    shift = tracks(d, peak(5_800, 250, 40), peak(6_100, 250, 40))
    row("reach.png", shift, [(f"reach {r} bp", Settings(style="flow", bins=50, reach=r), None) for r in (75, 300, 900)])
with tempfile.TemporaryDirectory() as d:
    gain = tracks(d, peak(6_000, 300, 30), peak(6_000, 300, 40))
    row("unchanged.png", gain, [(f"{u}{' (default)' if u == 'grey' else ''}", Settings(style="flow", bins=50), {"unchanged": u})
                                for u in ("grey", "hide", "colour")])
