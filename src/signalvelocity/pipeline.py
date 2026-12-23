"""One-call pipeline: two tracks + a region -> velocity figure and tables."""
from __future__ import annotations

import json
import os
import sys
from dataclasses import dataclass, field

import numpy as np

from . import __version__
from .engine import KERNEL_REACH, LEGACY_TRIM, VelocityField, compute_field
from .flow import (DENSITY, MIN_CHANGE, MIN_MOVE, UNCHANGED, WEIGHT, Flow, auto_reach,
                   compute_flow, flow_flank_bins)
from .plotting import auto_layers, make_geometry, sweep_figure, velocity_figure
from .tracks import BinPlan, Region, RegionSignal, Track, load_signal, log, make_plan


@dataclass
class Settings:
    bins: int | None = None           # number of displayed bins (windows)
    bin_size: int | None = None       # or bin size in bp
    target_bins: int = 80             # used when neither is given
    layers: int | None = None         # None = auto
    max_value: float | None = None    # None = max of both binned tracks in the region
    legacy: bool = False
    style: str = "arrows"             # arrows | flow (see flow.py)
    reach: int | None = None          # flow: bp; None = a tenth of the region
    min_move: float = MIN_MOVE        # flow: weakest change that takes part in movement (fraction)
    line_density: float = DENSITY     # flow: 1 = lines about 0.115 in apart
    line_weight: float = WEIGHT       # flow: factor on the line widths
    min_change: float = MIN_CHANGE    # flow: weakest change drawn, fraction of the maximum
    unchanged: str = UNCHANGED[0]     # flow: lines below both tracks: grey | hide | colour
    show_tracks: bool = True
    envelope: str = "fill"            # fill | line | none
    smooth: str = "bin"               # bin | none | <bp>: sliding mean before display
    fig_width: float = 7.5
    arrow_width: float | None = None
    arrow_scale: float | None = None
    velocity_height: float | None = None
    formats: tuple = ("pdf", "png")
    dpi: int = 300
    title: str | None = None
    write_tables: bool = True


@dataclass
class Result:
    region: Region
    plan: BinPlan
    field: VelocityField
    signal: RegionSignal
    params: dict
    outputs: list = field(default_factory=list)
    flow: Flow | None = None



def compute(track_a: Track, track_b: Track, region: Region, s: Settings):
    """Plan bins, read signal and compute the velocity field (no plotting).

    With ``style = "flow"`` the plan has wider flanks; pass the result to :func:`region_flow`.
    """
    if s.style not in ("arrows", "flow"):
        raise ValueError(f"unknown style '{s.style}' (arrows or flow)")
    if s.style == "flow" and s.legacy:
        raise ValueError("the v0.2.0 calculation has no flow style")
    flank = LEGACY_TRIM if s.legacy else KERNEL_REACH
    native = 1
    if not (s.bins or s.bin_size):
        native = max(track_a.native_resolution(region.chrom, region.start, region.end),
                     track_b.native_resolution(region.chrom, region.start, region.end))
    plan = make_plan(region, bin_size=s.bin_size, n_bins=s.bins, target_bins=s.target_bins,
                     native_resolution=native, flank_bins=flank)
    if s.style == "flow":
        reach = s.reach or auto_reach(region.length)
        plan.flank_bins = flow_flank_bins(reach, plan.bin_size, KERNEL_REACH)
    sig = load_signal(track_a, track_b, plan, smooth=s.smooth)
    # the flow style has no layers; the automatic number still sets the panel height
    layers = (s.style == "arrows" and s.layers) or auto_layers(plan.n_bins)
    disp = slice(plan.flank_bins, plan.flank_bins + plan.n_bins)
    if s.max_value:
        vmax = float(s.max_value)
        max_note = "user-defined"
    elif s.legacy:
        # v0.2.0: maximum over every bin of the input (flanks included), rounded up
        vmax = float(np.ceil(max(sig.binned_a.max(), sig.binned_b.max())))
        max_note = "v0.2.0 rule: ceil(max over region + flanks)"
    else:
        vmax = float(max(sig.binned_a[disp].max(), sig.binned_b[disp].max()))
        max_note = "max of both binned tracks over the displayed bins"
    if vmax <= 0:
        raise ValueError(f"{region}: both tracks are empty (no positive signal) in this region")
    fld = compute_field(sig.binned_a, sig.binned_b, layers, vmax, flank_bins=plan.flank_bins,
                        legacy=s.legacy)
    params = {
        "signalvelocity_version": __version__,
        "track_a": os.path.abspath(track_a.path), "label_a": track_a.label,
        "track_b": os.path.abspath(track_b.path), "label_b": track_b.label,
        "region": f"{region.chrom}:{region.start}-{region.end}",
        "displayed_span": f"{region.chrom}:{plan.disp_start}-{plan.disp_end}",
        "fetched_span_with_flanks": f"{region.chrom}:{plan.fetch_start}-{plan.fetch_end}",
        "bin_size": plan.bin_size, "n_bins": plan.n_bins, "flank_bins_each_side": plan.flank_bins,
        "layers": layers, "layers_auto": s.layers is None,
        "max_value": vmax, "max_value_rule": max_note, "signal_per_layer": vmax / layers,
        "kernel": "v0.2.0 (legacy: 1/8 typo, 6-bin trim, ceil max)" if s.legacy
                  else "Extended Data Fig. 2d weights (corrected)",
        "display_smoothing_bp": sig.smooth_bp,
        "notes": plan.notes + sig.warnings,
    }
    if s.style == "flow":
        params.update({"style": "flow", "reach_bp": reach, "reach_auto": not s.reach})
        for k in ("layers", "layers_auto", "signal_per_layer", "kernel"):
            del params[k]
    else:
        params["style"] = "arrows"
    if s.envelope != "none" and np.maximum(sig.bp_a, sig.bp_b).max() > vmax * 1.5:
        params["notes"].append("the fused shape exceeds 1.5x the scaling maximum and is "
                               "clipped at the top of the velocity panel")
    return plan, sig, fld, params


def region_flow(plan: BinPlan, sig: RegionSignal, s: Settings) -> Flow | None:
    """Flow for the output of :func:`compute`; None for the arrow style."""
    if s.style != "flow":
        return None
    disp = slice(plan.flank_bins, plan.flank_bins + plan.n_bins)
    scale = float(max(sig.binned_a[disp].max(), sig.binned_b[disp].max()))
    if scale <= 0:
        raise ValueError(f"{plan.region}: both tracks are empty (no positive signal) in this region")
    return compute_flow(sig.binned_a, sig.binned_b, plan.fetch_start, plan.bin_size,
                        s.reach or auto_reach(plan.region.length), scale, s.min_move)


def flow_look(s: Settings) -> dict:
    return {"density": s.line_density, "weight": s.line_weight, "cut": s.min_change,
            "unchanged": s.unchanged}


def run(track_a: Track, track_b: Track, region: Region, out_prefix: str, s: Settings) -> Result:
    import matplotlib.pyplot as plt

    plan, sig, fld, params = compute(track_a, track_b, region, s)
    labels = (track_a.label, track_b.label)
    env_max = float(np.maximum(sig.bp_a, sig.bp_b).max()) if s.envelope != "none" or s.show_tracks else None
    geom = make_geometry(plan.n_bins, fld.layers, fld.max_value, env_max, fig_width=s.fig_width,
                         arrow_width=s.arrow_width, arrow_scale=s.arrow_scale,
                         velocity_height=s.velocity_height)
    flow = region_flow(plan, sig, s)
    params["figure_width_in"] = s.fig_width
    if flow is None:
        params.update({"arrow_width_in": round(geom.arrow_width, 5),
                       "arrow_scale": round(geom.arrow_scale, 4)})
    else:
        params.update({"min_move": s.min_move, "line_density": s.line_density, "line_weight": s.line_weight,
                       "min_change": s.min_change, "unchanged": s.unchanged})
    subtitle = (f"{region}  ·  {plan.bin_size:,} bp bins × {plan.n_bins}  ·  "
                + (f"flow, reach {flow.reach:,} bp" if flow else
                   f"{fld.layers} layers of {fld.step:.3g}")
                + ("  ·  v0.2.0 legacy mode" if s.legacy else ""))
    fig = velocity_figure(fld, plan, sig, labels, geom, show_tracks=s.show_tracks,
                          envelope=s.envelope, title=s.title, subtitle=subtitle,
                          flow=flow, flow_look=flow_look(s))
    outputs = []
    os.makedirs(os.path.dirname(os.path.abspath(out_prefix)), exist_ok=True)
    for ext in s.formats:
        path = f"{out_prefix}.velocity.{ext}"
        fig.savefig(path, dpi=s.dpi, facecolor="white")
        outputs.append(path)
    plt.close(fig)
    if s.write_tables:
        outputs += write_tables(out_prefix, plan, sig, fld, params, flow)
    return Result(region, plan, fld, sig, params, outputs, flow)


def write_flow_table(path, plan, sig, flow):
    """Per displayed bin: both signals, the two parts of their difference, and the flux."""
    disp = slice(plan.flank_bins, plan.flank_bins + plan.n_bins)
    cols = [v[disp] for v in (sig.binned_a, sig.binned_b, flow.moved, flow.S, flow.J)]
    with open(path, "w") as fh:
        fh.write("chrom\tbin_start\tbin_end\tsignal_a\tsignal_b\tmoved\tin_place\tflux\n")
        for j, s0 in enumerate(plan.bin_starts()):
            fh.write(f"{plan.region.chrom}\t{s0}\t{s0 + plan.bin_size}\t"
                     + "\t".join(f"{v[j]:.6g}" for v in cols) + "\n")


def write_tables(out_prefix, plan, sig, fld, params, flow=None):
    chrom = plan.region.chrom
    starts = plan.bin_starts()
    bed = f"{out_prefix}.bins.bed"
    with open(bed, "w") as fh:
        for s0 in starts:
            fh.write(f"{chrom}\t{s0}\t{s0 + plan.bin_size}\n")
    if flow is None:
        tsv = f"{out_prefix}.vectors.tsv"
        write_vector_table(tsv, plan, sig, fld)
    else:
        tsv = f"{out_prefix}.flow.tsv"
        write_flow_table(tsv, plan, sig, flow)
    js = f"{out_prefix}.params.json"
    with open(js, "w") as fh:
        json.dump({**params, "command": " ".join(sys.argv)}, fh, indent=2)
    return [bed, tsv, js]


def write_vector_table(path, plan, sig, fld):
    chrom, starts = plan.region.chrom, plan.bin_starts()
    disp = slice(plan.flank_bins, plan.flank_bins + plan.n_bins)
    sa, sb = sig.binned_a[disp], sig.binned_b[disp]
    with open(path, "w") as fh:
        fh.write("chrom\tbin_start\tbin_end\tsignal_a\tsignal_b\tlayer\tlayer_from_bottom\t"
                 "fill_a\tfill_b\thorizontal_H\tvertical_V\n")
        L = fld.layers
        for j, s0 in enumerate(starts):
            for yi in range(L):
                fh.write(f"{chrom}\t{s0}\t{s0 + plan.bin_size}\t{sa[j]:.6g}\t{sb[j]:.6g}\t"
                         f"{yi + 1}\t{L - yi}\t{fld.fill_a[yi, j]:.4f}\t{fld.fill_b[yi, j]:.4f}\t"
                         f"{fld.H[yi, j]:.5f}\t{fld.V[yi, j]:.5f}\n")


def run_sweep(track_a: Track, track_b: Track, region: Region, out_prefix: str, s: Settings,
              layers_list, bins_list):
    """Contact sheet over layers x bins to pick parameters quickly."""
    import dataclasses
    import matplotlib.pyplot as plt

    panels = []
    for nb in bins_list:
        row = []
        for nl in layers_list:
            ss = dataclasses.replace(s, layers=nl, bins=nb if nb else s.bins,
                                     bin_size=None if nb else s.bin_size)
            plan, sig, fld, _ = compute(track_a, track_b, region, ss)
            row.append((fld, plan, sig,
                        f"{plan.n_bins} bins × {plan.bin_size:,} bp  ·  {fld.layers} layers"
                        f"{' (auto)' if not nl else ''}"))
        panels.append(row)
    fig = sweep_figure(panels, str(region), (track_a.label, track_b.label))
    os.makedirs(os.path.dirname(os.path.abspath(out_prefix)), exist_ok=True)
    outputs = []
    for ext in s.formats:
        path = f"{out_prefix}.sweep.{ext}"
        fig.savefig(path, dpi=min(s.dpi, 200), facecolor="white")
        outputs.append(path)
    plt.close(fig)
    return outputs
