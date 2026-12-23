"""Command line interface.

v0.3 (one command, bigWig or bedGraph in, flanks handled automatically)::

    signalvelocity -a WT.bw -b KO.bw -r chr9:69,035,000-69,039,600

v0.2.0 interface (unchanged; pre-binned bedGraphs, manual flanks)::

    python -m signalvelocity.cli A.bdg B.bdg --binSize 50 --regionsBedFile roi.bed \\
        --outfilePrefix out [--layers 5 --width 0.017 --scale 6 --yMax 2.5]
"""
from __future__ import annotations

import argparse
import os
import sys

from . import __version__

LEGACY_FLAGS = ("--regionsBedFile", "--outfilePrefix")


# --------------------------------------------------------------------------- v0.2.0
def _build_legacy_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Create a velocity (quiver) plot from two BDG files (v0.2.0 interface)."
    )
    p.add_argument("input1", help="BDG file for condition 1")
    p.add_argument("input2", help="BDG file for condition 2")
    p.add_argument("--binSize", type=int, required=True)
    p.add_argument("--layers", type=int, default=5)
    p.add_argument("--width", type=float, default=0.017)
    p.add_argument("--scale", type=float, default=6)
    p.add_argument("--yMax", type=float, default=2.5)
    p.add_argument("--regionsBedFile", required=True)
    p.add_argument("--outfilePrefix", required=True)
    return p


def legacy_main(argv=None):
    from .core import plotVelocity
    ns = _build_legacy_parser().parse_args(argv)
    plotVelocity(ns.input1, ns.input2, ns.binSize, ns.outfilePrefix, ns.regionsBedFile,
                 ns.layers, ns.width, ns.scale, ns.yMax)


# --------------------------------------------------------------------------- v0.3
def _int_list(text):
    return [int(x) for x in text.replace(" ", "").split(",") if x]


def _positive(kind):
    def parse(text):
        v = kind(text)
        if not 0 < v < float("inf"):
            raise argparse.ArgumentTypeError("must be larger than 0")
        return v
    parse.__name__ = kind.__name__        # used in argparse's error message
    return parse


def _fraction(text):
    v = float(text)
    if not 0 <= v <= 1:
        raise argparse.ArgumentTypeError("must be between 0 and 1")
    return v


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="signalvelocity",
        description="Velocity (quiver) plot of the signal change from track A to track B "
                    "over one genomic region. Bins, hidden flanks, layers and arrow sizes "
                    "are chosen automatically; every choice can be overridden.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    io = p.add_argument_group("input / output")
    io.add_argument("-a", "--track-a", required=True, metavar="A.bw",
                    help="reference track (e.g. wild type / control): bigWig or bedGraph")
    io.add_argument("-b", "--track-b", required=True, metavar="B.bw",
                    help="comparison track (e.g. knockout / treated); red = more signal in B")
    io.add_argument("-r", "--region", required=True, metavar="REGION",
                    help="chr:start-end (commas allowed) or a BED file (one plot per line; "
                         "column 4 names the output)")
    io.add_argument("-o", "--out-prefix", default=None,
                    help="output prefix [default: <labelB>_vs_<labelA>.<region>]")
    io.add_argument("--labels", nargs=2, metavar=("A", "B"),
                    help="names of the two tracks [default: file names]")
    io.add_argument("--formats", default="pdf,png", help="comma-separated: pdf,png,svg")
    io.add_argument("--dpi", type=int, default=300)
    io.add_argument("--no-tables", action="store_true",
                    help="do not write the bins BED, vectors TSV and params JSON")

    grid = p.add_argument_group("grid")
    g = grid.add_mutually_exclusive_group()
    g.add_argument("-n", "--bins", type=int, default=None,
                   help="number of windows (columns) across the region [default: auto, ~80]")
    g.add_argument("-s", "--bin-size", type=int, default=None,
                   help="window size in bp [default: auto]")
    grid.add_argument("-l", "--layers", type=int, default=None,
                      help="number of signal layers (rows) [default: auto, ~bins/14, 3-10]")
    grid.add_argument("--max", dest="max_value", type=float, default=None,
                      help="signal represented by all layers together; fix it to compare "
                           "several plots on one scale [default: max of both tracks]")
    grid.add_argument("--legacy", action="store_true",
                      help="reproduce v0.2.0 numerics (published figures): 1/8 kernel typo, "
                           "integer-rounded maximum including flanks")

    from .flow import DENSITY, MIN_CHANGE, MIN_MOVE, UNCHANGED, WEIGHT
    fl = p.add_argument_group("flow style (lines that follow the signal instead of arrows)")
    fl.add_argument("--style", choices=["arrows", "flow"], default="arrows",
                    help="'flow' draws the cheapest mix of signal moving along the genome and "
                         "signal gained or lost in place; layers are not used")
    fl.add_argument("--reach", type=_positive(int), default=None, metavar="BP",
                    help="how far signal may move before separate loss and gain become the simpler "
                         "explanation [default: a tenth of the region]")
    fl.add_argument("--min-move", type=_fraction, default=MIN_MOVE, metavar="FRACTION",
                    help="weakest change that takes part in movement, as a fraction of the highest "
                         "bin; weaker ones count as gain or loss in place, so noise does not "
                         "look like movement (0 = use all)")
    fl.add_argument("--line-density", type=_positive(float), default=DENSITY,
                    help="how close the lines are; 1 = about 0.115 inches apart, 2 = half of that")
    fl.add_argument("--line-weight", type=_positive(float), default=WEIGHT,
                    help="factor on the line widths")
    fl.add_argument("--min-change", type=_positive(float), default=MIN_CHANGE,
                    help="weakest change that gets a line, as a fraction of the scaling maximum")
    fl.add_argument("--unchanged", choices=UNCHANGED, default=UNCHANGED[0],
                    help="lines below both tracks, where the signal is the same in A and B: "
                         "'grey', 'hide' (lines only where the tracks differ) or 'colour'")

    look = p.add_argument_group("appearance")
    look.add_argument("--no-tracks", action="store_true",
                      help="omit the signal-track panel under the velocity field")
    look.add_argument("--envelope", choices=["fill", "line", "none"], default="fill",
                      help="fused shape max(A, B) per base behind the arrows")
    look.add_argument("--smooth", default="bin", metavar="bin|none|BP",
                      help="sliding mean applied to the tracks before drawing the fused "
                           "shape and the track lines; 'bin' = one bin wide, so the drawn "
                           "shape matches what the arrows see; 'none' = raw per-base signal")
    look.add_argument("--title", default=None)
    look.add_argument("--fig-width", type=float, default=7.5, help="inches")
    look.add_argument("--panel-height", type=float, default=None,
                      help="velocity panel height in inches [default: from bins and layers]")
    look.add_argument("--arrow-width", type=float, default=None,
                      help="arrow shaft width in inches [default: from column spacing]")
    look.add_argument("--arrow-scale", type=float, default=None,
                      help="vector magnitude per inch of arrow; larger = shorter arrows "
                           "[default: from column spacing]")

    sw = p.add_argument_group("parameter sweep (contact sheet instead of the figure)")
    sw.add_argument("--sweep-layers", type=_int_list, default=None, metavar="4,5,6,7",
                    help="layer counts to compare side by side")
    sw.add_argument("--sweep-bins", type=_int_list, default=None, metavar="60,80,100",
                    help="bin counts to compare (rows of the sheet)")

    vw = p.add_argument_group("interactive viewer (one HTML page instead of the figure)")
    vw.add_argument("--viewer", action="store_true",
                    help="write PREFIX.viewer.html: open it in any browser, change bins, layers "
                         "and scale and see the arrows at once; needs no server or internet. "
                         "The page contains the signal around the region(s) and the file paths")
    vw.add_argument("--genes", default=None, metavar="GTF|BED",
                    help="gene annotation to show in the viewer (for figures with genes see "
                         "signalvelocity-tracks)")
    p.add_argument("--version", action="version", version=f"signalvelocity {__version__}")
    return p


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if any(a in LEGACY_FLAGS for a in argv):
        return legacy_main(argv)

    import matplotlib
    matplotlib.use("Agg")
    from .pipeline import Settings, run, run_sweep
    from .tracks import Track, log, parse_regions

    parser = build_parser()
    ns = parser.parse_args(argv)
    if ns.genes and not ns.viewer:
        parser.error("--genes is for --viewer; for a figure with genes use signalvelocity-tracks")
    if ns.viewer and (ns.sweep_layers or ns.sweep_bins):
        parser.error("choose either --viewer or a parameter sweep")
    if ns.style == "flow":
        if ns.legacy:
            parser.error("--style flow and --legacy exclude each other")
        if ns.sweep_layers or ns.sweep_bins:
            parser.error("the parameter sweep is for arrows; use --viewer to tune the flow style")
        if ns.layers and not ns.viewer:
            log("note: --layers has no effect with --style flow")
    labels = ns.labels or (None, None)
    ta = Track(ns.track_a, labels[0])
    tb = Track(ns.track_b, labels[1])
    regions = parse_regions(ns.region)
    formats = tuple(f.strip().lower() for f in ns.formats.split(",") if f.strip())
    s = Settings(bins=ns.bins, bin_size=ns.bin_size, layers=ns.layers, max_value=ns.max_value,
                 legacy=ns.legacy, style=ns.style, reach=ns.reach, min_move=ns.min_move,
                 line_density=ns.line_density, line_weight=ns.line_weight,
                 min_change=ns.min_change, unchanged=ns.unchanged, show_tracks=not ns.no_tracks, envelope=ns.envelope,
                 smooth=ns.smooth, fig_width=ns.fig_width, arrow_width=ns.arrow_width,
                 arrow_scale=ns.arrow_scale, velocity_height=ns.panel_height,
                 formats=formats, dpi=ns.dpi, title=ns.title, write_tables=not ns.no_tables)
    if ns.viewer:
        status = _viewer(ta, tb, regions, s, ns)
        ta.close()
        tb.close()
        return status
    status = 0
    for reg in regions:
        if ns.out_prefix is None:
            prefix = f"{_safe(tb.label)}_vs_{_safe(ta.label)}.{reg.tag}"
        elif len(regions) > 1:
            prefix = f"{ns.out_prefix}.{reg.tag}"
        else:
            prefix = ns.out_prefix
        try:
            if ns.sweep_layers or ns.sweep_bins:
                outs = run_sweep(ta, tb, reg, prefix, s,
                                 ns.sweep_layers or [ns.layers or None],
                                 ns.sweep_bins or [ns.bins or None])
                log(f"{reg}: sweep sheet -> {', '.join(outs)}")
                continue
            res = run(ta, tb, reg, prefix, s)
        except ValueError as e:
            log(f"ERROR {reg}: {e}")
            status = 1
            continue
        pr = res.params
        if pr["style"] == "flow":
            how = (f"flow with reach {pr['reach_bp']:,} bp{' (auto)' if pr['reach_auto'] else ''}, "
                   f"max {pr['max_value']:.4g}")
        else:
            how = (f"{pr['layers']} layers{' (auto)' if pr['layers_auto'] else ''}, "
                   f"max {pr['max_value']:.4g} ({pr['signal_per_layer']:.3g}/layer)")
        log(f"{reg}: {pr['n_bins']} bins x {pr['bin_size']} bp, {how}; read {pr['fetched_span_with_flanks']} "
            f"({pr['flank_bins_each_side']} hidden flank bins per side)")
        for n in pr["notes"]:
            log(f"  note: {n}")
        log(f"  -> {', '.join(os.path.basename(o) for o in res.outputs)}")
    ta.close()
    tb.close()
    return status


def _viewer(ta, tb, regions, s, ns):
    from .tracks import log
    from .viewer import write_viewer
    unused = [f for f, v in (("--arrow-width", ns.arrow_width), ("--arrow-scale", ns.arrow_scale),
                             ("--panel-height", ns.panel_height)) if v]
    if unused:
        log(f"note: the viewer has its own sliders for {', '.join(unused)}; ignored")
    tag = regions[0].tag if len(regions) == 1 else f"{len(regions)}_regions"
    prefix = ns.out_prefix or f"{_safe(tb.label)}_vs_{_safe(ta.label)}.{tag}"
    try:
        path = write_viewer(ta, tb, regions, f"{prefix}.viewer.html", s, ns.genes)
    except (ValueError, FileNotFoundError) as e:
        log(f"ERROR {e}")
        return 1
    log(f"viewer ({os.path.getsize(path) / 1e6:.1f} MB) -> {path}")
    return 0


def _safe(text):
    import re
    return re.sub(r"[^A-Za-z0-9._-]+", "_", text)


if __name__ == "__main__":
    sys.exit(main())
