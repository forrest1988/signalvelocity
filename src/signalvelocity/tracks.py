"""Regions, bin plans and signal reading (bigWig or bedGraph).

Binning matches ``bigwigCompare --binSize <bs> --region <chr:start:end>`` as used
in the v0.2.0 README: per-base values, missing data counted as 0, plain mean per
bin, bins anchored at the start of the fetched span. Unlike the bedGraph route,
consecutive bins with equal values are never merged, so they cannot be lost.
"""
from __future__ import annotations

import gzip
import math
import os
import re
import sys
from dataclasses import dataclass, field

import numpy as np

from .engine import KERNEL_REACH

# 1, 2, 3, 4, 5, 6, 10, 15, 20, 25, 30, 40, 50, 60, 75, 100, 150, ... 7.5 Mb
NICE_BIN_SIZES = sorted({int(m * 10 ** k) for k in range(7)
                         for m in (1, 1.5, 2, 2.5, 3, 4, 5, 6, 7.5) if m * 10 ** k >= 1
                         and float(m * 10 ** k).is_integer()})


MAX_FETCH_BP = 30_000_000


def log(msg: str) -> None:
    print(f"[signalvelocity] {msg}", file=sys.stderr)


# --------------------------------------------------------------------------- regions
@dataclass
class Region:
    chrom: str
    start: int
    end: int
    name: str | None = None

    @property
    def length(self) -> int:
        return self.end - self.start

    def __str__(self) -> str:
        return f"{self.chrom}:{self.start:,}-{self.end:,}"

    @property
    def tag(self) -> str:
        if self.name:
            return re.sub(r"[^A-Za-z0-9._-]+", "_", self.name)
        return f"{self.chrom}_{self.start}_{self.end}"


_REGION_RE = re.compile(r"^\s*([^\s:]+)\s*[:\s]\s*([\d,_]+)\s*[-:\s]\s*([\d,_]+)\s*$")


def parse_regions(text: str) -> list[Region]:
    """Parse ``chr:start-end`` (commas allowed), ``chr:start:end`` or a BED file.

    Coordinates are taken as given (BED/deepTools convention, 0-based start). A BED
    file may hold several regions; column 4, if present, names the output.
    """
    if os.path.isfile(text):
        regions = []
        opener = gzip.open if text.endswith(".gz") else open
        with opener(text, "rt") as fh:
            for line in fh:
                if not line.strip() or line.startswith(("#", "track", "browser")):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 3:
                    f = line.split()
                name = f[3] if len(f) > 3 and f[3] not in (".", "") else None
                regions.append(Region(f[0], int(f[1]), int(f[2]), name))
        if not regions:
            raise ValueError(f"no regions found in {text}")
        return regions
    m = _REGION_RE.match(text)
    if not m:
        raise ValueError(f"cannot parse region '{text}' (use chr:start-end or a BED file)")
    chrom, s, e = m.group(1), int(m.group(2).replace(",", "").replace("_", "")), \
        int(m.group(3).replace(",", "").replace("_", ""))
    if e <= s:
        raise ValueError(f"region end must be larger than start: '{text}'")
    return [Region(chrom, s, e)]


# --------------------------------------------------------------------------- bin plan
@dataclass
class BinPlan:
    """Displayed bins covering the region of interest plus the hidden flank bins."""

    region: Region
    bin_size: int
    n_bins: int                 # displayed bins
    flank_bins: int             # hidden bins on each side (kernel context)
    disp_start: int
    notes: list = field(default_factory=list)

    @property
    def disp_end(self) -> int:
        return self.disp_start + self.n_bins * self.bin_size

    @property
    def fetch_start(self) -> int:
        return self.disp_start - self.flank_bins * self.bin_size

    @property
    def fetch_end(self) -> int:
        return self.disp_end + self.flank_bins * self.bin_size

    @property
    def n_fetch_bins(self) -> int:
        return self.n_bins + 2 * self.flank_bins

    def bin_starts(self) -> np.ndarray:
        return self.disp_start + self.bin_size * np.arange(self.n_bins)

    def bin_centers(self) -> np.ndarray:
        return self.bin_starts() + self.bin_size / 2.0


def nice_bin_size(raw: float, minimum: int = 1) -> int:
    """Closest 'nice' bin size (log scale) to ``raw`` that is >= ``minimum``."""
    cands = [b for b in NICE_BIN_SIZES if b >= minimum and b % max(minimum, 1) == 0] or [minimum]
    raw = max(raw, 1e-9)
    return min(cands, key=lambda b: abs(math.log(b / raw)))


def make_plan(region: Region, bin_size: int | None = None, n_bins: int | None = None,
              target_bins: int = 80, native_resolution: int = 1,
              flank_bins: int = KERNEL_REACH) -> BinPlan:
    """Choose bins so that the displayed bins fully cover ``region``.

    * ``n_bins`` given: exactly that many bins of ``ceil(length / n_bins)`` bp.
    * ``bin_size`` given: ``ceil(length / bin_size)`` bins.
    * neither: a 'nice' bin size giving about ``target_bins`` bins, not finer than
      the native resolution of the tracks.
    The covered span (``n_bins * bin_size``) is centred on the region; the
    ``flank_bins`` hidden bins on each side are added automatically.
    """
    L = region.length
    notes = []
    if n_bins and bin_size:
        raise ValueError("give either the number of bins or the bin size, not both")
    if n_bins:
        bs = max(1, math.ceil(L / n_bins))
        n = n_bins
    elif bin_size:
        bs = int(bin_size)
        n = math.ceil(L / bs)
    else:
        bs = nice_bin_size(L / target_bins, minimum=native_resolution)
        n = math.ceil(L / bs)
        notes.append(f"bin size {bs} bp chosen automatically (~{target_bins} bins; "
                     f"track resolution {native_resolution} bp)")
    if bs < native_resolution:
        notes.append(f"bin size {bs} bp is finer than the track resolution "
                     f"({native_resolution} bp); neighbouring bins will repeat values")
    elif native_resolution > 1 and bs % native_resolution:
        notes.append(f"bin size {bs} bp is not a multiple of the track resolution "
                     f"({native_resolution} bp); bins straddle track intervals")
    pad = n * bs - L
    disp_start = region.start - pad // 2
    if disp_start < 0:
        disp_start = 0
    if n <= 0:
        raise ValueError("region too small for the requested bins")
    return BinPlan(region=region, bin_size=bs, n_bins=n, flank_bins=flank_bins,
                   disp_start=disp_start, notes=notes)


# --------------------------------------------------------------------------- tracks
def _is_bigwig(path: str) -> bool:
    with open(path, "rb") as fh:
        magic = fh.read(4)
    return magic in (b"\x26\xfc\x8f\x88", b"\x88\x8f\xfc\x26")


class Track:
    """A signal track read from a bigWig or a bedGraph (optionally gzipped)."""

    def __init__(self, path: str, label: str | None = None):
        if not os.path.exists(path):
            raise FileNotFoundError(path)
        self.path = path
        self.label = label or _default_label(path)
        self.kind = "bigwig" if _is_bigwig(path) else "bedgraph"
        self._bw = None
        self._bdg_cache: dict = {}
        if self.kind == "bigwig":
            import pyBigWig  # noqa: WPS433
            self._bw = pyBigWig.open(path)
            self.chrom_sizes = dict(self._bw.chroms())
        else:
            self.chrom_sizes = None  # unknown for bedGraph

    def close(self):
        if self._bw is not None:
            self._bw.close()
            self._bw = None

    # chromosome naming (chr9 vs 9), as deepTools does
    def resolve_chrom(self, chrom: str) -> str | None:
        names = self.chrom_sizes.keys() if self.chrom_sizes is not None else self._bdg_chroms()
        if chrom in names:
            return chrom
        alt = chrom[3:] if chrom.startswith("chr") else "chr" + chrom
        if alt in names:
            return alt
        if chrom == "chrM" and "MT" in names:
            return "MT"
        return None

    def _bdg_chroms(self):
        if "_chroms" not in self._bdg_cache:
            self._scan_bdg()
        return self._bdg_cache["_chroms"]

    def _scan_bdg(self, keep=()):
        """One pass over the bedGraph: all chromosome names + records of ``keep``."""
        chroms, recs = set(), {c: [] for c in keep}
        for c, s, e, v in self._iter_bdg():
            chroms.add(c)
            if c in recs:
                recs[c].append((s, e, v))
        self._bdg_cache["_chroms"] = chroms
        for c, r in recs.items():
            arr = np.array(r, dtype=float).reshape(-1, 3)
            self._bdg_cache[("recs", c)] = (arr[:, 0].astype(np.int64),
                                            arr[:, 1].astype(np.int64), arr[:, 2])

    def _bdg_records(self, chrom):
        key = ("recs", chrom)
        if key not in self._bdg_cache:
            alt = chrom[3:] if chrom.startswith("chr") else "chr" + chrom
            self._scan_bdg(keep=(chrom, alt))
        return self._bdg_cache[key]

    def _iter_bdg(self, want: str | None = None):
        opener = gzip.open if self.path.endswith(".gz") else open
        with opener(self.path, "rt") as fh:
            for line in fh:
                if not line.strip() or line.startswith(("#", "track", "browser")):
                    continue
                f = line.split()
                if want is not None and f[0] != want:
                    continue
                yield f[0], int(f[1]), int(f[2]), float(f[3])

    def values(self, chrom: str, start: int, end: int) -> np.ndarray:
        """Per-base signal for ``[start, end)``; missing data and off-chromosome = 0."""
        out = np.zeros(end - start, dtype=np.float64)
        c = self.resolve_chrom(chrom)
        if c is None:
            raise ValueError(f"chromosome '{chrom}' not found in {self.path}")
        if self.kind == "bigwig":
            size = self.chrom_sizes[c]
            s, e = max(start, 0), min(end, size)
            if e > s:
                v = np.asarray(self._bw.values(c, s, e, numpy=True), dtype=np.float64)
                v[~np.isfinite(v)] = 0.0
                out[s - start:e - start] = v
        else:
            st, en, va = self._bdg_records(c)
            for s, e, val in zip(st, en, va):
                if e <= start or s >= end:
                    continue
                out[max(s, start) - start:min(e, end) - start] = val
        return out

    def data_extent(self, chrom: str):
        """(first start, last end) of bedGraph records on ``chrom`` (None, None if absent)."""
        st, en, _ = self._bdg_records(chrom)
        if st.size == 0:
            return None, None
        return int(st.min()), int(en.max())

    def native_resolution(self, chrom: str, start: int, end: int, cap: int = 1000) -> int:
        """Greatest common step of interval boundaries inside the span (1 = base pair)."""
        c = self.resolve_chrom(chrom)
        if c is None:
            return 1
        end = min(end, start + 200_000)  # a sample is enough
        if self.kind == "bigwig":
            s, e = max(start, 0), min(end, self.chrom_sizes[c])
            ivs = self._bw.intervals(c, s, e) or []
            pts = [p for iv in ivs for p in iv[:2] if s < p < e and p != self.chrom_sizes[c]]
        else:
            st, en, _ = self._bdg_records(c)
            pts = [int(p) for p in np.concatenate([st, en]) if start < p < end]
        if len(pts) < 3:
            return 1
        g = int(np.gcd.reduce(np.asarray(pts, dtype=np.int64)))
        return g if 1 <= g <= cap else 1


def _default_label(path: str) -> str:
    base = os.path.basename(path)
    for ext in (".gz", ".bw", ".bigwig", ".bigWig", ".bdg", ".bedgraph", ".bedGraph", ".bg"):
        if base.endswith(ext):
            base = base[: -len(ext)]
    return base


@dataclass
class RegionSignal:
    """Signals of both tracks for one bin plan."""

    plan: BinPlan
    binned_a: np.ndarray        # fetch bins (displayed + flanks)
    binned_b: np.ndarray
    bp_x: np.ndarray            # genomic positions (left edges) of the display profile
    bp_a: np.ndarray            # display profiles over the displayed span
    bp_b: np.ndarray
    bp_res: int                 # bp per point of the display profile
    smooth_bp: int              # sliding-mean window applied before display (0 = raw)
    warnings: list


def sliding_mean(v: np.ndarray, window: int) -> np.ndarray:
    """Centred sliding mean (same length; window truncated at the array ends)."""
    if window <= 1:
        return v.copy()
    c = np.concatenate([[0.0], np.cumsum(v)])
    i = np.arange(v.size)
    lo = np.clip(i - window // 2, 0, v.size)
    hi = np.clip(lo + window, 0, v.size)
    return (c[hi] - c[lo]) / np.maximum(hi - lo, 1)


def load_signal(track_a: Track, track_b: Track, plan: BinPlan, smooth: str | int = "bin",
                max_profile_points: int = 6000) -> RegionSignal:
    """Read per-base signal for the fetch span, bin it, and keep a display profile.

    ``smooth``: ``"bin"`` (default) applies a centred sliding mean one bin wide to
    each track before the display profile is made, so the profile shows the
    signal at the resolution the arrows are computed at (at bin centres it equals
    the binned values); ``"none"``/``0`` keeps per-base values; an integer sets the
    window in bp. The fused shape is then max(A, B) of the display profiles.
    """
    reg = plan.region
    fs, fe = plan.fetch_start, plan.fetch_end
    if fe - fs > MAX_FETCH_BP:
        raise ValueError(f"region plus flanks spans {fe - fs:,} bp; the limit is "
                         f"{MAX_FETCH_BP:,} bp (velocity plots are meant for loci)")
    warns = []
    for t in (track_a, track_b):
        c = t.resolve_chrom(reg.chrom)
        if c is None:
            raise ValueError(f"chromosome '{reg.chrom}' not found in {t.path}")
        if t.chrom_sizes is not None:
            size = t.chrom_sizes[c]
            if fs < 0 or fe > size:
                warns.append(f"{t.label}: flanks reach past the chromosome end; "
                             "missing flank bins are counted as 0")
        else:
            lo, hi = t.data_extent(c)
            if lo is None or lo > fs or hi < fe:
                warns.append(f"{t.label}: bedGraph covers {c}:{lo}-{hi} only, the plot needs "
                             f"{c}:{fs}-{fe} (region + {plan.flank_bins} flank bins per side); "
                             "uncovered bins are counted as 0 - use the bigWig instead")
    a = track_a.values(reg.chrom, fs, fe)
    b = track_b.values(reg.chrom, fs, fe)
    bs = plan.bin_size
    binned_a = a.reshape(-1, bs).mean(axis=1)
    binned_b = b.reshape(-1, bs).mean(axis=1)
    for t, v in ((track_a, a), (track_b, b)):
        if np.any(v < 0):
            warns.append(f"{t.label}: negative values found; SignalVelocity expects "
                         "non-negative coverage (negative bins are treated as 0)")
    # display profile over the displayed span
    if smooth in ("bin", None):
        win = bs
    elif smooth in ("none", "raw", 0, "0"):
        win = 0
    else:
        win = int(smooth)
    if win > 1:  # the flanks give the window context at the edges
        a, b = sliding_mean(a, win), sliding_mean(b, win)
    off = plan.flank_bins * bs
    da, db = a[off:off + plan.n_bins * bs], b[off:off + plan.n_bins * bs]
    res = max(1, math.ceil(da.size / max_profile_points))
    if res > 1:
        m = (da.size // res) * res
        if win >= res:   # already smooth at this scale: sample the window centres
            da, db = da[res // 2:m:res], db[res // 2:m:res]
        else:            # raw: pooled maximum keeps peak tops
            da, db = da[:m].reshape(-1, res).max(axis=1), db[:m].reshape(-1, res).max(axis=1)
    x = plan.disp_start + res * np.arange(da.size)
    return RegionSignal(plan=plan, binned_a=binned_a, binned_b=binned_b, bp_x=x,
                        bp_a=da, bp_b=db, bp_res=res, smooth_bp=max(win, 0), warnings=warns)
