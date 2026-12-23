"""pyGenomeTracks track type ``signal_velocity``: a velocity plot as one track.

pyGenomeTracks has no plugin entry point; it offers every imported subclass of
``GenomeTrack`` as a ``file_type``. This module holds that subclass. It is loaded
by ``signalvelocity-tracks`` (pyGenomeTracks with this track available) or, after
``signalvelocity-tracks register``, by the plain ``pyGenomeTracks`` command.

The numbers come from the same code as the ``signalvelocity`` command, so equal
tracks, region, bins and layers give equal arrows. Only pyGenomeTracks users need
pyGenomeTracks installed; the rest of the package never imports this module.
"""
from __future__ import annotations

from pygenometracks.tracks.GenomeTrack import GenomeTrack

from .flow import DENSITY, MIN_CHANGE, MIN_MOVE, UNCHANGED, WEIGHT
from .pipeline import Settings, compute, flow_look, region_flow
from .plotting import STYLE, _step_xy, colour_key, draw_field, draw_flow, make_geometry
from .tracks import Region, Track

import numpy as np


class SignalVelocityTrack(GenomeTrack):
    SUPPORTED_ENDINGS = []            # never guessed from the file name: two files are needed
    TRACK_TYPE = "signal_velocity"
    OPTIONS_TXT = GenomeTrack.OPTIONS_TXT + f"""
# Signal change between two tracks as a field of arrows (SignalVelocity).
# file = condition A (reference), second_file = condition B; both bigWig or bedGraph.
# Arrows show B relative to A.
file_type = {TRACK_TYPE}
#file = A.bw
#second_file = B.bw
# names used in the legend and the default title
#label_a = control
#label_b = treated
# grid: number_of_bins or bin_size (bp); default: a round bin size giving ~80 bins
#number_of_bins = 80
#bin_size = 50
# number of layers (arrow rows); default: about one per 14 bins, 3-10
#layers = 6
# signal value at the top of the uppermost layer; default: maximum of both binned tracks
#max_value = 20
# shape behind the arrows, max(A, B) per base: fill, line or none
envelope = fill
# smoothing of that shape: bin (one bin wide), none, or a window in bp
smooth = bin
# corrected weights (default) or v0.2.0 = exact behaviour of SignalVelocity v0.2.0
kernel = corrected
# arrows, or flow = lines showing signal that moves along the genome and signal gained or lost
# in place (no layers; not with kernel = v0.2.0)
style = arrows
# flow only: how far signal may move, in bp (default: a tenth of the region), weakest change that
# takes part in movement (fraction of the maximum), number and width of the lines (factors),
# weakest change drawn (fraction of the maximum)
#reach = 500
#min_move = {MIN_MOVE:g}
#line_density = {DENSITY:g}
#line_weight = {WEIGHT:g}
#min_change = {MIN_CHANGE:g}
# flow only: lines below both tracks, where the signal is the same: grey, hide or colour
#unchanged = {UNCHANGED[0]}
# arrow and line colours: higher in B, lower in B
color = {STYLE['gain']}
negative_color = {STYLE['loss']}
show_layer_grid = true
show_legend = true
show_data_range = true
"""
    DEFAULTS_PROPERTIES = {"height": 5.0, "label_a": None, "label_b": None,
                           "number_of_bins": None, "bin_size": None, "layers": None,
                           "max_value": None, "envelope": "fill", "smooth": "bin",
                           "kernel": "corrected", "style": "arrows", "reach": None,
                           "min_move": MIN_MOVE, "line_density": DENSITY, "line_weight": WEIGHT,
                           "min_change": MIN_CHANGE, "unchanged": UNCHANGED[0], "color": STYLE["gain"],
                           "negative_color": STYLE["loss"], "show_layer_grid": True,
                           "show_legend": True, "show_data_range": True,
                           "orientation": None}
    NECESSARY_PROPERTIES = ["file", "second_file"]
    SYNONYMOUS_PROPERTIES = {"max_value": {"auto": None}, "layers": {"auto": None},
                             "number_of_bins": {"auto": None}, "reach": {"auto": None},
                             "bin_size": {"auto": None}}
    POSSIBLE_PROPERTIES = {"envelope": ["fill", "line", "none"],
                           "kernel": ["corrected", "v0.2.0"], "style": ["arrows", "flow"],
                           "unchanged": list(UNCHANGED),
                           "orientation": [None, "inverted"]}
    BOOLEAN_PROPERTIES = ["show_layer_grid", "show_legend", "show_data_range"]
    STRING_PROPERTIES = ["file", "second_file", "file_type", "title", "overlay_previous",
                         "orientation", "label_a", "label_b", "envelope", "smooth", "kernel", "style",
                         "unchanged",
                         "color", "negative_color"]
    FLOAT_PROPERTIES = {"height": [0, np.inf], "max_value": [1e-12, np.inf],
                        "line_density": [0.1, 10], "line_weight": [0.01, 100], "min_change": [0, 1],
                        "min_move": [0, 1]}
    INTEGER_PROPERTIES = {"number_of_bins": [1, 5000], "bin_size": [1, np.inf],
                          "layers": [1, 100], "reach": [1, np.inf]}

    def set_properties_defaults(self):
        super().set_properties_defaults()
        self.process_color("color")
        self.process_color("negative_color")
        p = self.properties
        if p["number_of_bins"] and p["bin_size"]:
            self.log.warning(f"*Warning* section {p['section_name']}: number_of_bins and "
                             "bin_size are both set; bin_size is ignored.\n")
            p["bin_size"] = None
        smooth = str(p["smooth"]).lower()
        if smooth not in ("bin", "none") and not smooth.isdigit():
            self.log.warning(f"*Warning* section {p['section_name']}: smooth = {p['smooth']} "
                             "is not bin, none or a number of bp; bin will be used.\n")
            smooth = "bin"
        p["smooth"] = smooth
        if p["style"] == "flow" and p["kernel"] == "v0.2.0":
            self.log.warning(f"*Warning* section {p['section_name']}: kernel = v0.2.0 has no flow "
                             "style; arrows will be used.\n")
            p["style"] = "arrows"
        self.track_a = Track(p["file"], p["label_a"])
        self.track_b = Track(p["second_file"], p["label_b"])
        if not p.get("title") and p.get("overlay_previous", "no") == "no":
            p["title"] = f"{self.track_b.label} vs {self.track_a.label}"

    def settings(self) -> Settings:
        p = self.properties
        return Settings(bins=p["number_of_bins"], bin_size=p["bin_size"], layers=p["layers"],
                        max_value=p["max_value"], legacy=p["kernel"] == "v0.2.0",
                        envelope=p["envelope"], smooth=p["smooth"], style=p["style"],
                        reach=p["reach"], min_move=p["min_move"], line_density=p["line_density"],
                        line_weight=p["line_weight"], min_change=p["min_change"],
                        unchanged=p["unchanged"])

    def compute_region(self, chrom, start, end):
        """(plan, sig, field) for the plotted region, or None if there is nothing to draw."""
        p = self.properties
        self.params = self.flow = None
        region = Region(chrom, int(start), int(end))
        try:
            plan, sig, field, self.params = compute(self.track_a, self.track_b, region,
                                                    self.settings())
            self.flow = region_flow(plan, sig, self.settings())
        except ValueError as err:     # e.g. no signal here: leave the track empty, keep the figure
            self.log.warning(f"*Warning* section {p['section_name']}: no velocity plot "
                             f"drawn: {err}\n")
            return None
        return plan, sig, field

    def geometry(self, ax, plan, sig, field):
        """Panel geometry; its ``y_top`` is the y limit of the velocity track."""
        env = None
        if self.properties["envelope"] != "none":
            env = float(np.maximum(sig.bp_a, sig.bp_b).max())
        box = ax.get_window_extent()  # pixels; the panel size is set by pyGenomeTracks
        dpi = ax.figure.dpi
        # arrow size follows the bins inside the plotted span, as in the stand-alone figure
        span = plan.n_bins * plan.bin_size / plan.region.length
        return make_geometry(plan.n_bins, field.layers, field.max_value, env,
                             axis_width=box.width / dpi * span, velocity_height=box.height / dpi)

    def set_ylim(self, ax, top):
        ax.set_ylim(*((top, 0) if self.properties["orientation"] == "inverted" else (0, top)))

    def plot(self, ax, chrom_region, start_region, end_region):
        p = self.properties
        found = self.compute_region(chrom_region, start_region, end_region)
        if found is None:
            return
        plan, sig, field = found
        for note in self.params["notes"]:
            level = self.log.info if "automatically" in note else self.log.warning
            level(f"{p['section_name']}: {note}\n")
        how = (f"flow with reach {self.flow.reach} bp" if self.flow else
               f"{field.layers} layers of {field.step:.4g}")
        self.log.info(f"{p['section_name']}: {plan.n_bins} bins x {plan.bin_size} bp, {how}, max {field.max_value:.4g}, "
                      f"B = {self.track_b.label}, A = {self.track_a.label}\n")

        geom = self.geometry(ax, plan, sig, field)
        self.set_ylim(ax, geom.y_top)
        xlim = ax.get_xlim()
        look = {"envelope": p["envelope"], "gain": p["color"], "loss": p["negative_color"]}
        if self.flow:
            draw_flow(ax, self.flow, plan, sig, geom, field.max_value, **look,
                      **flow_look(self.settings()))
        else:
            draw_field(ax, field, plan, sig, geom, grid=p["show_layer_grid"], **look)
        ax.set_xlim(xlim)             # bins may reach slightly past the region; never widen it
        if p["show_legend"]:
            self.draw_legend(ax)

    def draw_legend(self, ax):
        p = self.properties
        keys, names = colour_key(self.track_b.label, self.flow is not None and p["unchanged"] == "grey",
                                 p["color"], p["negative_color"])
        leg = ax.legend(keys, names, loc="upper right", ncol=3, fontsize="x-small", handletextpad=0.1,
                        columnspacing=0.9, borderpad=0.2, borderaxespad=0.1, frameon=True,
                        framealpha=0.8, edgecolor="none", facecolor="white",
                        labelcolor=STYLE["ink"])
        leg.set_zorder(5)

    def __del__(self):
        for name in ("track_a", "track_b"):
            t = getattr(self, name, None)
            if t is not None:
                t.close()


class SignalVelocityPairTrack(SignalVelocityTrack):
    """Both signals as lines, on the y axis of the velocity track.

    By default the sliding means whose maximum is the grey shape behind the arrows; with
    ``line_shape = bins`` exactly the bin values the arrows are computed from. The two agree
    at the bin centres, but a narrow peak across a bin edge is lower in the bins.

    A pyGenomeTracks bigwig track with the same number of bins would differ: its bin mean
    skips bases without data and may use approximate zoom levels, while the arrows count
    missing bases as 0 (as deepTools does).
    """
    TRACK_TYPE = "signal_velocity_pair"
    OPTIONS_TXT = GenomeTrack.OPTIONS_TXT + f"""
# Signals of both conditions, at the resolution of a signal_velocity track.
# Give file, second_file, number_of_bins/bin_size, layers, max_value, envelope, smooth
# and kernel the same values as in that track: the bins and the y axis are then equal.
file_type = {TRACK_TYPE}
#file = A.bw
#second_file = B.bw
# line colours of A and B
color = {STYLE['track_a']}
second_color = {STYLE['track_b']}
line_width = 1
# smooth: the sliding means whose maximum is the grey shape of the signal_velocity track
# bins: the bin values the arrows are computed from, as steps
line_shape = smooth
"""
    DEFAULTS_PROPERTIES = {**SignalVelocityTrack.DEFAULTS_PROPERTIES, "height": 2.0,
                           "color": STYLE["track_a"], "second_color": STYLE["track_b"],
                           "line_width": 1.0, "line_shape": "smooth"}
    POSSIBLE_PROPERTIES = {**SignalVelocityTrack.POSSIBLE_PROPERTIES,
                           "line_shape": ["smooth", "bins"]}
    STRING_PROPERTIES = SignalVelocityTrack.STRING_PROPERTIES + ["second_color", "line_shape"]
    FLOAT_PROPERTIES = {**SignalVelocityTrack.FLOAT_PROPERTIES, "line_width": [0, np.inf]}

    def set_properties_defaults(self):
        super().set_properties_defaults()
        self.process_color("second_color")

    def plot(self, ax, chrom_region, start_region, end_region):
        p = self.properties
        found = self.compute_region(chrom_region, start_region, end_region)
        if found is None:
            return
        plan, sig, field = found
        disp = slice(plan.flank_bins, plan.flank_bins + plan.n_bins)
        a, b = sig.binned_a[disp], sig.binned_b[disp]
        edges = plan.disp_start + plan.bin_size * np.arange(plan.n_bins + 1)
        if p["line_shape"] == "smooth":
            a, b = sig.bp_a, sig.bp_b
        xlim = ax.get_xlim()
        for v, c, z in ((a, p["color"], 2), (b, p["second_color"], 2.1)):
            if p["line_shape"] == "smooth":
                x, y = _step_xy(sig.bp_x, v, sig.bp_res)
            else:
                x, y = edges, np.append(v, v[-1])
            ax.step(x, y, where="post", color=c, lw=p["line_width"], zorder=z)
        ax.set_xlim(xlim)
        # y axis of the velocity track, raised only if a user maximum would cut the lines
        self.set_ylim(ax, max(self.geometry(ax, plan, sig, field).y_top,
                              1.02 * float(max(a.max(), b.max()))))
