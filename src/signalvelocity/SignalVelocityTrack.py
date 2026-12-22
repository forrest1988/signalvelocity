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

from matplotlib.lines import Line2D
from pygenometracks.tracks.GenomeTrack import GenomeTrack

from .pipeline import Settings, compute
from .plotting import STYLE, draw_field, make_geometry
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
# arrow colours: higher in B, lower in B
color = {STYLE['gain']}
negative_color = {STYLE['loss']}
show_layer_grid = true
show_legend = true
show_data_range = true
"""
    DEFAULTS_PROPERTIES = {"height": 5.0, "label_a": None, "label_b": None,
                           "number_of_bins": None, "bin_size": None, "layers": None,
                           "max_value": None, "envelope": "fill", "smooth": "bin",
                           "kernel": "corrected", "color": STYLE["gain"],
                           "negative_color": STYLE["loss"], "show_layer_grid": True,
                           "show_legend": True, "show_data_range": True,
                           "orientation": None}
    NECESSARY_PROPERTIES = ["file", "second_file"]
    SYNONYMOUS_PROPERTIES = {"max_value": {"auto": None}, "layers": {"auto": None},
                             "number_of_bins": {"auto": None}, "bin_size": {"auto": None}}
    POSSIBLE_PROPERTIES = {"envelope": ["fill", "line", "none"],
                           "kernel": ["corrected", "v0.2.0"],
                           "orientation": [None, "inverted"]}
    BOOLEAN_PROPERTIES = ["show_layer_grid", "show_legend", "show_data_range"]
    STRING_PROPERTIES = ["file", "second_file", "file_type", "title", "overlay_previous",
                         "orientation", "label_a", "label_b", "envelope", "smooth", "kernel",
                         "color", "negative_color"]
    FLOAT_PROPERTIES = {"height": [0, np.inf], "max_value": [1e-12, np.inf]}
    INTEGER_PROPERTIES = {"number_of_bins": [1, 5000], "bin_size": [1, np.inf],
                          "layers": [1, 100]}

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
        self.track_a = Track(p["file"], p["label_a"])
        self.track_b = Track(p["second_file"], p["label_b"])
        if not p.get("title") and p.get("overlay_previous", "no") == "no":
            p["title"] = f"{self.track_b.label} vs {self.track_a.label}"

    def settings(self) -> Settings:
        p = self.properties
        return Settings(bins=p["number_of_bins"], bin_size=p["bin_size"], layers=p["layers"],
                        max_value=p["max_value"], legacy=p["kernel"] == "v0.2.0",
                        envelope=p["envelope"], smooth=p["smooth"])

    def plot(self, ax, chrom_region, start_region, end_region):
        p = self.properties
        region = Region(chrom_region, int(start_region), int(end_region))
        s = self.settings()
        self.params = None
        try:
            plan, sig, field, self.params = compute(self.track_a, self.track_b, region, s)
        except ValueError as err:     # e.g. no signal here: leave the track empty, keep the figure
            self.log.warning(f"*Warning* section {p['section_name']}: no velocity plot "
                             f"drawn: {err}\n")
            return
        for note in self.params["notes"]:
            level = self.log.info if "automatically" in note else self.log.warning
            level(f"{p['section_name']}: {note}\n")
        self.log.info(f"{p['section_name']}: {plan.n_bins} bins x {plan.bin_size} bp, "
                      f"{field.layers} layers of {field.step:.4g}, max {field.max_value:.4g}, "
                      f"B = {self.track_b.label}, A = {self.track_a.label}\n")

        env = float(np.maximum(sig.bp_a, sig.bp_b).max()) if s.envelope != "none" else None
        box = ax.get_window_extent()  # pixels; the panel size is set by pyGenomeTracks
        dpi = ax.figure.dpi
        # arrow size follows the bins inside the plotted span, as in the stand-alone figure
        span = plan.n_bins * plan.bin_size / region.length
        geom = make_geometry(plan.n_bins, field.layers, field.max_value, env,
                             axis_width=box.width / dpi * span, velocity_height=box.height / dpi)
        ax.set_ylim(*((geom.y_top, 0) if p["orientation"] == "inverted" else (0, geom.y_top)))
        xlim = ax.get_xlim()
        draw_field(ax, field, plan, sig, geom, envelope=s.envelope, grid=p["show_layer_grid"],
                   gain=p["color"], loss=p["negative_color"])
        ax.set_xlim(xlim)             # bins may reach slightly past the region; never widen it
        if p["show_legend"]:
            self.draw_legend(ax)

    def draw_legend(self, ax):
        p = self.properties
        keys = [Line2D([], [], marker=">", ls="", ms=6, mew=0, color=p[c])
                for c in ("color", "negative_color")]
        leg = ax.legend(keys, [f"higher in {self.track_b.label}", f"lower in {self.track_b.label}"],
                        loc="upper right", ncol=2, fontsize="x-small", handletextpad=0.1,
                        columnspacing=0.9, borderpad=0.2, borderaxespad=0.1, frameon=True,
                        framealpha=0.8, edgecolor="none", facecolor="white",
                        labelcolor=STYLE["ink"])
        leg.set_zorder(5)

    def __del__(self):
        for name in ("track_a", "track_b"):
            t = getattr(self, name, None)
            if t is not None:
                t.close()
