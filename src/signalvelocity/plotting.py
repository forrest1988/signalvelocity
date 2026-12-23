"""Figures: velocity field over the fused signal shape, plus signal tracks.

Layout is computed in inches so arrow size follows the grid: the arrow shaft and
length are tied to the column pitch with the proportions of the published v0.2.0
plots (shaft 0.18 x pitch, unit arrow 1.72 x pitch; ``--width 0.017 --scale 6`` at
~0.097 in pitch), and each layer row is ~2.6 column pitches tall.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
import matplotlib.pyplot as plt
from matplotlib import rcParams
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.colors import to_rgba
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, MaxNLocator

from .flow import DENSITY, MIN_CHANGE, UNCHANGED, WEIGHT, Tracer, arrow_heads, pieces

STYLE = {
    "gain": "#d6303b",        # more signal in B
    "loss": "#2b6cd4",        # less signal in B
    "ink": "#1d1f23",
    "ink2": "#5f6670",
    "grid": "#e4e7eb",
    "envelope": "#e9ecf0",
    "envelope_edge": "#c3c9d1",
    "track_a": "#8c939d",
    "track_b": "#1d1f23",
    "band_alpha": 0.28,
    "flow_neutral": "#8b929c",   # flow line where the change is close to 0
    "flow_shared": "#b4bac3",    # flow line below both tracks (signal present in A and B)
}
FONT_FAMILY = ["Arial", "Helvetica", "Liberation Sans", "Nimbus Sans", "DejaVu Sans"]  # TrueType first (editable PDF)

ROW_TO_COL = 2.6          # layer row height / column pitch
SHAFT_TO_COL = 0.18       # arrow shaft width / column pitch
UNIT_ARROW_TO_COL = 1.72  # length of a unit vector / column pitch
ALPHA_RAMP = 0.3          # |V| at which an arrow is fully opaque (v0.2.0 colour map: 0.35/0.65)

MARGIN_L, MARGIN_R = 0.80, 0.25
TITLE_H, BOTTOM_H, GAP_H = 0.62, 0.50, 0.10


def apply_style():
    rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": FONT_FAMILY,
        "font.size": 8,
        "axes.edgecolor": STYLE["ink2"],
        "axes.linewidth": 0.6,
        "axes.labelcolor": STYLE["ink"],
        "axes.labelsize": 7.5,
        "xtick.color": STYLE["ink2"],
        "ytick.color": STYLE["ink2"],
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
        "pdf.fonttype": 42,     # editable text in Illustrator / Inkscape
        "ps.fonttype": 42,
        "svg.fonttype": "none",
    })


def auto_layers(n_bins: int) -> int:
    """Default number of layers: about one per 14 columns, between 3 and 10.

    With rows ~2.6 column pitches tall this keeps the arrow field at a ~1:5.4
    aspect ratio; 70-100 bins give 5-7 layers, the range that worked best when
    tuning by hand.
    """
    return int(min(10, max(3, round(n_bins / 14))))


@dataclass
class Geometry:
    fig_width: float
    axis_width: float
    col_pitch: float
    row_pitch: float
    velocity_height: float
    arrow_width: float     # inches
    arrow_scale: float     # vector magnitude per inch of arrow
    y_top: float           # upper y limit of the velocity panel (signal units)


def make_geometry(n_bins, layers, max_value, envelope_max, fig_width=7.5,
                  arrow_width=None, arrow_scale=None, velocity_height=None,
                  max_envelope_ratio=1.5, axis_width=None) -> Geometry:
    """Arrow and row sizes for a panel; ``axis_width`` (inches) overrides ``fig_width``.

    The automatic panel height is kept within 0.9-5 in; an explicit
    ``velocity_height`` is used as given.
    """
    aw = axis_width or fig_width - MARGIN_L - MARGIN_R
    p = aw / n_bins
    y_top = max_value * 1.06
    if envelope_max and envelope_max > max_value:
        y_top = min(envelope_max, max_value * max_envelope_ratio) * 1.04
    frac_layers = max_value / y_top   # share of the panel height taken by the layers
    r = ROW_TO_COL * p
    hv = velocity_height or float(np.clip(layers * r / frac_layers, 0.9, 5.0))
    r = hv * frac_layers / layers
    unit = min(p, r / ROW_TO_COL)
    return Geometry(fig_width=fig_width, axis_width=aw, col_pitch=p, row_pitch=r,
                    velocity_height=hv,
                    arrow_width=arrow_width or SHAFT_TO_COL * unit,
                    arrow_scale=arrow_scale or 1.0 / (UNIT_ARROW_TO_COL * unit),
                    y_top=y_top)


def arrow_colors(V, gain=None, loss=None):
    v = np.ravel(V)
    rgba = np.zeros((v.size, 4))
    rgba[:, :3] = np.where(v[:, None] >= 0, to_rgba(gain or STYLE["gain"])[:3],
                           to_rgba(loss or STYLE["loss"])[:3])
    rgba[:, 3] = np.clip(np.abs(v) / ALPHA_RAMP, 0, 1)
    return rgba


def coord_formatter(span):
    if span <= 60_000:
        return FuncFormatter(lambda v, _: f"{int(round(v)):,}")
    dec = 3 if span <= 1_500_000 else 2 if span <= 15_000_000 else 1
    return FuncFormatter(lambda v, _: f"{v / 1e6:.{dec}f} Mb")


def _step_xy(x, y, res):
    """x = left edges; return arrays for a post-step drawing closed at the right edge."""
    return np.append(x, x[-1] + res), np.append(y, y[-1])


def draw_envelope(ax, sig, envelope):
    if envelope != "none" and sig is not None:
        ex, ey = _step_xy(sig.bp_x, np.maximum(sig.bp_a, sig.bp_b), sig.bp_res)
        if envelope == "fill":
            ax.fill_between(ex, 0, ey, step="post", color=STYLE["envelope"], lw=0, zorder=0)
        ax.step(ex, ey, where="post", color=STYLE["envelope_edge"], lw=0.5, zorder=0.6)


def draw_flow(ax, flow, plan, sig, geom, max_value, envelope="fill", density=DENSITY,
              weight=WEIGHT, cut=MIN_CHANGE, unchanged=UNCHANGED[0], gain=None, loss=None):
    """Fused shape and flow lines on ``ax`` (see flow.py). Returns the number of lines."""
    draw_envelope(ax, sig, envelope)
    tr = Tracer(flow, plan, sig, max_value, geom.y_top, geom.axis_width, geom.velocity_height,
                density=density, cut=cut, unchanged=unchanged)
    to_data = np.array([tr.bp, geom.y_top / geom.velocity_height])
    offset = np.array([plan.disp_start, 0.0])
    shared_colour = np.array(to_rgba(STYLE["flow_shared"]))
    mid, ends = np.array(to_rgba(STYLE["flow_neutral"])), {
        True: np.array(to_rgba(gain or STYLE["gain"])), False: np.array(to_rgba(loss or STYLE["loss"]))}

    def colour(style):
        c, _, shared = style
        return shared_colour if shared else mid + abs(c) * (ends[c > 0] - mid)

    segs, cols, widths, heads, head_cols = [], [], [], [], []
    lines = tr.lines()
    for line in lines:
        xy, st = np.array(line) * to_data + offset, tr.styles(line)
        for i, j in pieces(st):
            segs.append(xy[i:j + 1])
            cols.append(colour(st[i]))
            widths.append(st[i][1] * weight)
        for i, tri in arrow_heads(line, st, 0.075 * math.sqrt(weight)):
            heads.append(np.array(tri) * to_data + offset)
            head_cols.append(colour(st[i]))
    ax.add_collection(LineCollection(segs, colors=cols, linewidths=widths, capstyle="round",
                                     zorder=3), autolim=False)
    ax.add_collection(PolyCollection(heads, facecolors=head_cols, edgecolors="none", zorder=3.1),
                      autolim=False)
    return len(lines)


def draw_field(ax, field, plan, sig, geom, envelope="fill", grid=True, gain=None, loss=None):
    """Fused shape, layer grid and arrows on ``ax``; axis limits must already be set.

    Quiver directions are screen directions, so they are mirrored when an axis is
    inverted: a horizontal arrow always points to the genomic side where the change
    is larger, and an upward vector always points towards higher signal.
    """
    L, step = field.layers, field.step
    x = plan.bin_centers()
    k = (L - 1 - np.arange(L))                        # layer index from the bottom
    Y = np.repeat(((k + 0.5) * step)[:, None], x.size, axis=1)
    X = np.repeat(x[None, :], L, axis=0)
    U = -field.H if ax.xaxis_inverted() else field.H
    V = -field.V if ax.yaxis_inverted() else field.V
    rgba = arrow_colors(field.V, gain, loss)
    keep = rgba[:, 3] > 0.02                           # fully transparent arrows add nothing

    draw_envelope(ax, sig, envelope)
    if grid:
        for kk in range(1, L + 1):
            ax.axhline(kk * step, color=STYLE["grid"], lw=0.45, zorder=0.5)
    ax.quiver(X.ravel()[keep], Y.ravel()[keep], U.ravel()[keep], V.ravel()[keep],
              color=rgba[keep], units="inches", width=geom.arrow_width,
              scale=geom.arrow_scale, pivot="mid", angles="uv", zorder=3,
              headwidth=3.2, headlength=4.0, headaxislength=3.6, minlength=0.0)


def colour_key(label_b, shared=False, gain=None, loss=None):
    """Legend handles and names; ``shared`` adds the grey of signal present in both tracks."""
    names = {f"higher in {label_b}": gain or STYLE["gain"], f"lower in {label_b}": loss or STYLE["loss"]}
    if shared:
        names["in both"] = STYLE["flow_shared"]
    return [Line2D([], [], marker=">", ls="", ms=6, mew=0, color=c) for c in names.values()], list(names)


def draw_velocity(ax, field, plan, sig, geom, envelope="fill", grid=True, flow=None,
                  flow_look=None):
    """Arrows of ``field``, or the lines of ``flow`` when given (``flow_look``: draw_flow options)."""
    ax.set_xlim(plan.disp_start, plan.disp_end)
    ax.set_ylim(0, geom.y_top)
    if flow is None:
        draw_field(ax, field, plan, sig, geom, envelope=envelope, grid=grid)
    else:
        draw_flow(ax, flow, plan, sig, geom, field.max_value, envelope=envelope,
                  **(flow_look or {}))
    ax.set_xlim(plan.disp_start, plan.disp_end)
    ax.set_ylim(0, geom.y_top)
    ax.spines[["top", "right"]].set_visible(False)
    ax.yaxis.set_major_locator(MaxNLocator(3))
    ax.set_ylabel("signal", labelpad=3)


def draw_tracks(ax, plan, sig, labels):
    a, b = sig.bp_a, sig.bp_b
    x, ya = _step_xy(sig.bp_x, a, sig.bp_res)
    _, yb = _step_xy(sig.bp_x, b, sig.bp_res)
    env = np.maximum(ya, yb)
    ax.fill_between(x, 0, env, step="post", color=STYLE["envelope"], lw=0, zorder=0)
    ax.fill_between(x, ya, yb, where=yb >= ya, step="post", color=STYLE["gain"],
                    alpha=STYLE["band_alpha"], lw=0, zorder=1)
    ax.fill_between(x, ya, yb, where=yb < ya, step="post", color=STYLE["loss"],
                    alpha=STYLE["band_alpha"], lw=0, zorder=1)
    ax.step(x, ya, where="post", color=STYLE["track_a"], lw=0.9, zorder=2)
    ax.step(x, yb, where="post", color=STYLE["track_b"], lw=0.9, zorder=2.1)
    ax.set_xlim(plan.disp_start, plan.disp_end)
    ax.set_ylim(0, max(env.max(), 1e-9) * 1.08)
    ax.spines[["top", "right"]].set_visible(False)
    ax.yaxis.set_major_locator(MaxNLocator(3))
    ax.set_ylabel("signal", labelpad=3)
    handles = [Line2D([], [], color=STYLE["track_a"], lw=1.6),
               Line2D([], [], color=STYLE["track_b"], lw=1.6)]
    ax.legend(handles, [f"A  {labels[0]}", f"B  {labels[1]}"], loc="upper right",
              frameon=False, ncol=2, fontsize=7, handlelength=1.4, columnspacing=1.2,
              borderaxespad=0.1, labelcolor=STYLE["ink"])


def velocity_figure(field, plan, sig, labels, geom, show_tracks=True, envelope="fill",
                    title=None, subtitle=None, track_height=0.95, flow=None, flow_look=None):
    apply_style()
    ht = track_height if show_tracks else 0.0
    fig_h = TITLE_H + geom.velocity_height + (GAP_H + ht if show_tracks else 0) + BOTTOM_H
    fig = plt.figure(figsize=(geom.fig_width, fig_h))
    W = geom.fig_width

    def box(y0, h):  # y0 from the bottom, inches
        return [MARGIN_L / W, y0 / fig_h, geom.axis_width / W, h / fig_h]

    y = BOTTOM_H
    ax_t = None
    if show_tracks:
        ax_t = fig.add_axes(box(y, ht))
        y += ht + GAP_H
    ax_v = fig.add_axes(box(y, geom.velocity_height), sharex=ax_t)
    draw_velocity(ax_v, field, plan, sig, geom, envelope=envelope, flow=flow, flow_look=flow_look)
    if show_tracks:
        draw_tracks(ax_t, plan, sig, labels)
        ax_bottom = ax_t
        plt.setp(ax_v.get_xticklabels(), visible=False)
    else:
        ax_bottom = ax_v
    span = plan.disp_end - plan.disp_start
    ax_bottom.xaxis.set_major_locator(MaxNLocator(5))
    ax_bottom.xaxis.set_major_formatter(coord_formatter(span))
    ax_bottom.set_xlabel(plan.region.chrom, labelpad=2, color=STYLE["ink2"])

    # title block
    top = 1 - 0.12 / fig_h
    fig.text(MARGIN_L / W, top, title or f"{labels[1]} vs {labels[0]}", ha="left", va="top",
             fontsize=10.5, fontweight="bold", color=STYLE["ink"])
    if subtitle:
        fig.text(MARGIN_L / W, top - 0.22 / fig_h, subtitle, ha="left", va="top",
                 fontsize=7.5, color=STYLE["ink2"])
    # arrow key, right-aligned above the velocity panel
    key, names = colour_key(labels[1], flow is not None and
                            (flow_look or {}).get("unchanged", UNCHANGED[0]) == "grey")
    fig.legend(key, names,
               loc="upper right", bbox_to_anchor=((MARGIN_L + geom.axis_width) / W, top + 0.02 / fig_h),
               frameon=False, ncol=3, fontsize=7, handletextpad=0.2, columnspacing=1.0,
               labelcolor=STYLE["ink"])
    return fig


def sweep_figure(panels, plan_region, labels, cell_axis_width=3.2):
    """Contact sheet: panels = rows of (field, plan, sig, caption) tuples.

    Every panel uses the same geometry rules as the full figure, so arrow size and
    row height look as they would in the final plot (at ``cell_axis_width`` inches).
    """
    apply_style()
    pad_l, pad_r, cap_h, pad_b, head_h = 0.15, 0.25, 0.26, 0.18, 0.45
    rows = []
    for row in panels:
        geoms = []
        for field, plan, sig, caption in row:
            env = float(np.maximum(sig.bp_a, sig.bp_b).max())
            geoms.append(make_geometry(plan.n_bins, field.layers, field.max_value, env,
                                       fig_width=cell_axis_width + MARGIN_L + MARGIN_R))
        rows.append(geoms)
    ncols = max(len(r) for r in panels)
    cell_w = pad_l + cell_axis_width + pad_r
    row_h = [max(g.velocity_height for g in r) + cap_h + pad_b for r in rows]
    fig_w, fig_h = ncols * cell_w + 0.2, sum(row_h) + head_h
    fig = plt.figure(figsize=(fig_w, fig_h))
    fig.text(0.15 / fig_w, 1 - 0.12 / fig_h,
             f"{labels[1]} vs {labels[0]}  ·  {plan_region}  ·  parameter sweep",
             ha="left", va="top", fontsize=10, fontweight="bold", color=STYLE["ink"])
    y_top = fig_h - head_h
    for row, geoms, rh in zip(panels, rows, row_h):
        y_top -= rh
        for c, ((field, plan, sig, caption), geom) in enumerate(zip(row, geoms)):
            left = 0.1 + c * cell_w + pad_l
            ax = fig.add_axes([left / fig_w, (y_top + pad_b) / fig_h,
                               cell_axis_width / fig_w, geom.velocity_height / fig_h])
            draw_velocity(ax, field, plan, sig, geom, envelope="fill")
            ax.set_ylabel("")
            ax.set_yticks([])
            ax.set_xticks([])
            ax.spines["left"].set_visible(False)
            ax.set_title(caption, fontsize=7.5, color=STYLE["ink"], loc="left", pad=3)
    return fig
