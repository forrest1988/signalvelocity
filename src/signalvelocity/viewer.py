"""Interactive viewer: one HTML page with the signal of the region(s) inside.

The page needs no server and no internet connection. It holds the signal of each region
and its surroundings as exact runs of equal values, and recomputes the arrows with
``viewer_assets/engine.js``, a port of the Python calculation.
"""
from __future__ import annotations

import base64
import html
import json
import os
from importlib import resources

import numpy as np

from . import __version__
from .genes import load_genes
from .pipeline import Settings, compute
from .tracks import MAX_FETCH_BP, Region, Track, log


def _runs(values: np.ndarray) -> dict:
    """Per-base values as run lengths and run values (lossless), base64 encoded."""
    cut = np.flatnonzero(values[1:] != values[:-1]) + 1
    edge = np.concatenate([[0], cut, [values.size]])
    val = values[edge[:-1]]
    f4 = val.astype("<f4")
    dtype, val = ("f4", f4) if np.array_equal(f4.astype(float), val) else ("f8", val.astype("<f8"))
    return {"len": base64.b64encode(np.diff(edge).astype("<u4").tobytes()).decode(),
            "val": base64.b64encode(val.tobytes()).decode(), "dtype": dtype}


def _window(ta: Track, tb: Track, region: Region, plan) -> tuple[int, int]:
    """Span to embed: one region length on each side, as far as both tracks have data.

    The span read by the first view is always included.
    """
    pad = min(region.length, max(0, (MAX_FETCH_BP - region.length) // 2))
    lo, hi = region.start - pad, region.end + pad
    for t in (ta, tb):
        if t.chrom_sizes is not None:
            a, b = 0, t.chrom_sizes[t.resolve_chrom(region.chrom)]
        else:
            a, b = t.data_extent(t.resolve_chrom(region.chrom))
            a, b = (region.start, region.end) if a is None else (a, b)
        lo, hi = max(lo, a), min(hi, b)
    return min(lo, plan.fetch_start), max(hi, plan.fetch_end)


def region_payload(ta: Track, tb: Track, region: Region, s: Settings, genes=None) -> dict:
    plan, sig, _, _ = compute(ta, tb, region, s)     # also validates the region and settings
    lo, hi = _window(ta, tb, region, plan)
    native = max(t.native_resolution(region.chrom, region.start, region.end) for t in (ta, tb))
    return {"chrom": region.chrom, "start": region.start, "end": region.end,
            "name": region.name, "native": native, "dataStart": lo,
            "tracks": [_runs(t.values(region.chrom, lo, hi)) for t in (ta, tb)],
            "genes": load_genes(genes, region.chrom, lo, hi) if genes else [],
            "warnings": sig.warnings}


def _initial(s: Settings) -> dict:
    return {"binMode": "n" if s.bins else "size" if s.bin_size else "auto",
            "bins": s.bins or s.target_bins, "binSize": s.bin_size or 0, "layers": s.layers or 0,
            "max": s.max_value or 0, "legacy": s.legacy, "envelope": s.envelope,
            "smooth": str(s.smooth), "tracks": s.show_tracks, "title": s.title or "",
            "genes": True, "arrow": 1, "height": 1,
            "style": s.style, "reach": s.reach or 0, "minMove": s.min_move, "density": s.line_density,
            "weight": s.line_weight, "minChange": s.min_change,
            "unchanged": s.unchanged}


def _asset(name: str) -> str:
    return resources.files(__package__).joinpath("viewer_assets", name).read_text(encoding="utf-8")


def viewer_html(ta: Track, tb: Track, regions, s: Settings, genes=None) -> str:
    data = {"version": __version__,
            "files": {"a": os.path.abspath(ta.path), "b": os.path.abspath(tb.path),
                      "labels": [ta.label, tb.label]},
            "init": _initial(s),
            "regions": [region_payload(ta, tb, r, s, genes) for r in regions]}
    # "<" escaped so that no text in the data can close the script element
    text = json.dumps(data, separators=(",", ":")).replace("<", "\\u003c")
    page = _asset("viewer.html")
    for key, value in (("TITLE", html.escape(s.title or f"{tb.label} vs {ta.label}")),
                       ("CSS", _asset("viewer.css")), ("ENGINE", _asset("engine.js")),
                       ("VIEWER", _asset("viewer.js")), ("DATA", text)):
        page = page.replace(f"/*{key}*/", value, 1)
    return page


def write_viewer(ta: Track, tb: Track, regions, path: str, s: Settings, genes=None) -> str:
    page = viewer_html(ta, tb, regions, s, genes)
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(page)
    mb = len(page) / 1e6
    if mb > 25:
        log(f"  note: the viewer file is {mb:.0f} MB; a smaller region opens faster")
    return path
