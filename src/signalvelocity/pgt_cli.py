"""``signalvelocity-tracks``: pyGenomeTracks with the ``signal_velocity`` track type.

    signalvelocity-tracks --tracks tracks.ini --region chr9:69035000-69039600 -o fig.pdf
        same options as pyGenomeTracks; the INI may contain signal_velocity sections
    signalvelocity-tracks ini -a A.bw -b B.bw --genes genes.gtf.gz -o tracks.ini
        write an INI, or add the velocity track to an existing one (--base old.ini)
    signalvelocity-tracks register | unregister
        make the plain pyGenomeTracks command of this environment know the track type
"""
from __future__ import annotations

import argparse
import os
import re
import sys

from . import __version__
from .plotting import STYLE
from .tracks import _default_label

SHIM_NAME = "SignalVelocityTrack.py"
SHIM_MARK = "# written by signalvelocity-tracks register"
SHIM = f'''{SHIM_MARK}
# Loads the signal_velocity track type from the signalvelocity package, if installed.
try:
    from signalvelocity.SignalVelocityTrack import SignalVelocityTrack  # noqa: F401
except ImportError:
    pass
'''
SIGNAL_ENDINGS = (".bw", ".bigwig", ".bdg", ".bedgraph", ".bg", ".bedgraph.gz", ".bdg.gz")


def _need_pgt():
    try:
        import pygenometracks.tracks as pt
    except ImportError:
        raise SystemExit("[signalvelocity-tracks] pyGenomeTracks is not installed in this "
                         "environment (conda install -c bioconda pygenometracks)")
    return pt


# --------------------------------------------------------------------------- INI writing
def split_ini(text):
    """[(header, block text)]; the first entry holds anything before the first section."""
    parts = re.split(r"(?m)^(?=\[)", text)
    out = [("", parts[0])] if not parts[0].startswith("[") else [(_header(parts[0]), parts[0])]
    return out + [(_header(p), p) for p in parts[1:]]


def _header(block):
    return block.split("]", 1)[0].lstrip("[").strip()


def _option(block, key):
    m = re.search(rf"(?mi)^\s*{key}\s*[=:]\s*(.*?)\s*$", block)
    return m.group(1) if m else None


def _is_signal(block):
    ft = _option(block, "file_type")
    if ft:
        return ft.lower() in ("bigwig", "bedgraph", "signal_velocity",
                              "signal_velocity_pair")
    f = _option(block, "file")
    return bool(f) and f.lower().endswith(SIGNAL_ENDINGS)


def insert_section(text, section, pair=(), base_dir="."):
    """Put ``section`` below the tracks of the compared ``pair`` if the INI shows them,
    else below the last signal track, else on top. Overlaid tracks stay together."""
    blocks = split_ini(text)
    pair = {os.path.realpath(f) for f in pair}

    def in_pair(b):
        f = _option(b, "file")
        return bool(f) and os.path.realpath(os.path.join(base_dir, f)) in pair

    signal = [i for i, (_, b) in enumerate(blocks) if _is_signal(b)]
    pos = max([i for i in signal if in_pair(blocks[i][1])] or signal, default=None)
    if pos is not None:
        pos += 1
    if pos is None:
        pos = 1 if blocks[0][0] == "" else 0
    else:
        while pos < len(blocks) and (_option(blocks[pos][1], "overlay_previous") or "no") != "no":
            pos += 1
        if pos < len(blocks) and blocks[pos][0].lower() == "spacer":
            pos += 1
    before = "".join(b for _, b in blocks[:pos])
    after = "".join(b for _, b in blocks[pos:])
    return (before.rstrip("\n") + "\n\n" if before.strip() else "") + section + after


def velocity_section(a):
    la, lb = a.labels or (_default_label(a.track_a), _default_label(a.track_b))
    opts = [("file", os.path.abspath(a.track_a)), ("second_file", os.path.abspath(a.track_b)),
            ("file_type", "signal_velocity"), ("title", a.title or f"{lb} vs {la}"),
            ("height", f"{a.height:g}"), ("label_a", la), ("label_b", lb)]
    return _section("signal velocity", opts + _grid_options(a))


def _grid_options(a):
    return [("number_of_bins", a.bins), ("bin_size", a.bin_size), ("layers", a.layers),
            ("max_value", a.max), ("kernel", "v0.2.0" if a.legacy else None),
            ("style", "flow" if a.style == "flow" else None), ("reach", a.reach),
            ("unchanged", a.unchanged)]


def _section(name, opts):
    lines = [f"{k} = {v}" for k, v in opts if v is not None]
    return "\n".join([f"[{name}]"] + lines) + "\n\n[spacer]\nheight = 0.3\n\n"


def pair_section(a, la, lb):
    """Both signals on the velocity track's y axis; the grid options repeat that track's."""
    return _section("signals", [
        ("file", os.path.abspath(a.track_a)), ("second_file", os.path.abspath(a.track_b)),
        ("file_type", "signal_velocity_pair"), ("title", f"{la} (grey), {lb} (black)"),
        ("height", 2), ("label_a", la), ("label_b", lb),
        ("line_shape", "bins" if a.steps else "smooth")] + _grid_options(a))


def full_resolution_sections(a, la, lb):
    """Both signals as ordinary overlaid pyGenomeTracks tracks (~700 points)."""
    text = ""
    for i, (path, color, lab) in enumerate(((a.track_a, STYLE["track_a"], la),
                                            (a.track_b, STYLE["track_b"], lb))):
        text += (f"[signal {lab}]\nfile = {os.path.abspath(path)}\n"
                 f"file_type = {'bigwig' if _is_bw(path) else 'bedgraph'}\n"
                 f"title = {'' if i == 0 else f'{la} (grey), {lb} (black)'}\n"
                 f"height = 2\ncolor = {color}\ntype = line:1\nmin_value = 0\n"
                 + (f"max_value = {a.track_max:g}\n" if a.track_max else "")
                 + ("nans_to_zeros = true\n" if _is_bw(path) else "")
                 + ("overlay_previous = share-y\n" if i else "") + "\n")
    return text + "[spacer]\nheight = 0.3\n\n"


def new_ini(a):
    """Velocity track, both signals (by default as smooth as its grey shape), genes and coordinates."""
    la, lb = a.labels or (_default_label(a.track_a), _default_label(a.track_b))
    text = velocity_section(a)
    text += (full_resolution_sections if a.full_resolution else pair_section)(a, la, lb)
    if a.genes:
        gtf = ".gtf" in a.genes.lower()
        text += (f"[genes]\nfile = {os.path.abspath(a.genes)}\ntitle =\nheight = 1.2\n"
                 f"file_type = {'gtf' if gtf else 'bed'}\n"
                 + ("prefered_name = gene_name\nmerge_transcripts = true\n"
                    "merge_overlapping_exons = true\n" if gtf else "")
                 + f"style = UCSC\nfontsize = 10\narrow_interval = 10\ncolor = {STYLE['ink2']}\n"
                   "labels = true\nlabels_in_margin = true\n\n")
    return text + "[x-axis]\nfontsize = 10\n"


def _is_bw(path):
    from .tracks import _is_bigwig
    return _is_bigwig(path)


def ini_main(argv):
    p = argparse.ArgumentParser(prog="signalvelocity-tracks ini",
                                description="Write a pyGenomeTracks INI with a velocity track, or "
                                            "add the track to an existing INI (--base).")
    p.add_argument("-a", "--track-a", required=True, help="condition A (reference)")
    p.add_argument("-b", "--track-b", required=True, help="condition B")
    p.add_argument("-o", "--out", required=True, help="INI file to write")
    p.add_argument("--base", help="existing INI: the velocity track is added below the two "
                                  "compared tracks (or the last signal track); the rest is kept")
    p.add_argument("--labels", nargs=2, metavar=("A", "B"))
    p.add_argument("--genes", help="GTF(.gz) or BED12 gene annotation (new INI only)")
    p.add_argument("--title")
    p.add_argument("--height", type=float, default=5.0, help="track height in cm (default 5)")
    g = p.add_mutually_exclusive_group()
    g.add_argument("-n", "--bins", type=int)
    g.add_argument("-s", "--bin-size", type=int)
    p.add_argument("-l", "--layers", type=int)
    p.add_argument("--max", type=float, help="signal value at the top layer")
    p.add_argument("--legacy", action="store_true", help="exact v0.2.0 behaviour")
    p.add_argument("--style", choices=["arrows", "flow"], default="arrows",
                   help="flow: lines for signal that moves and signal gained or lost in place")
    p.add_argument("--unchanged", choices=["grey", "hide", "colour"],
                   help="flow: lines below both tracks, where the signal is the same [default: grey]")
    p.add_argument("--reach", type=int, help="flow: how far signal may move, in bp [default: a "
                                             "tenth of the plotted region]")
    low = p.add_mutually_exclusive_group()
    low.add_argument("--steps", action="store_true",
                     help="new INI: draw both signals as steps with exactly the bin values the "
                          "arrows are computed from, instead of smooth lines")
    low.add_argument("--full-resolution", action="store_true",
                     help="new INI: draw both signals as ordinary bigWig tracks (~700 points, "
                          "shows single-base spikes) instead of smooth lines")
    p.add_argument("--region", help="region(s) you will plot, for a new INI: copies the genes "
                                    "there to a small file (pyGenomeTracks needs minutes for a "
                                    "whole-genome GTF); one y scale with --full-resolution")
    a = p.parse_args(argv)
    for f in (a.track_a, a.track_b, a.genes, a.base):
        if f and not os.path.isfile(f):
            p.error(f"file not found: {f}")
    if a.style == "flow" and a.legacy:
        p.error("--style flow and --legacy exclude each other")
    if a.unchanged and a.style != "flow":
        p.error("--unchanged needs --style flow")
    if a.reach is not None and (a.style != "flow" or a.reach < 1):
        p.error("--reach needs --style flow and a value of at least 1 bp")
    if a.base:
        if a.full_resolution or a.steps:
            p.error("--steps and --full-resolution apply to a new INI; the --base INI keeps its "
                    "own tracks")
        if a.genes:
            p.error("--genes applies to a new INI; the --base INI keeps its own annotation")
        with open(a.base) as fh:
            base = fh.read()
        text = insert_section(base, velocity_section(a), pair=(a.track_a, a.track_b),
                              base_dir=os.path.dirname(os.path.abspath(a.base)))
    else:
        os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
        a.track_max = _shared_max(a) if a.region and a.full_resolution else None
        if a.region and a.genes:
            a.genes = _local_genes(a)
        text = new_ini(a)
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out, "w") as fh:
        fh.write(text)
    print(a.out)
    return 0


def _local_genes(a):
    """Copy the annotation records of genes overlapping the region(s) next to the INI."""
    import gzip
    from .tracks import parse_regions
    regions = parse_regions(a.region)
    gtf = ".gtf" in a.genes.lower()
    out = f"{os.path.splitext(a.out)[0]}.genes.{'gtf' if gtf else 'bed'}"
    cs, ce = (3, 4) if gtf else (1, 2)

    def bare(c):
        return c[3:] if c.startswith("chr") else c

    wanted = {bare(r.chrom) for r in regions}
    # records of a gene are contiguous in a GTF: keep whole genes, not only the
    # exons in view, so introns reaching into the region are still drawn
    hold, hit, gene, n = [], False, None, 0
    with (gzip.open if a.genes.endswith(".gz") else open)(a.genes, "rt") as fh, \
            open(out, "w") as oh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if line.startswith("#") or len(f) <= ce or bare(f[0]) not in wanted:
                continue
            m = re.search(r'gene_id "([^"]+)"', f[8]) if gtf and len(f) > 8 else None
            g = m.group(1) if m else line
            if g != gene:
                if hit:
                    oh.writelines(hold)
                    n += 1
                hold, hit, gene = [], False, g
            hold.append(line)
            s0, e0 = int(f[cs]) - (1 if gtf else 0), int(f[ce])
            hit |= any(bare(r.chrom) == bare(f[0]) and s0 < r.end and e0 > r.start
                       for r in regions)
        if hit:
            oh.writelines(hold)
            n += 1
    if not n:
        os.remove(out)
        print("[signalvelocity-tracks] no annotated gene in the region; gene track left out",
              file=sys.stderr)
        return None
    return os.path.abspath(out)


def _shared_max(a):
    from .tracks import Track, parse_regions
    top = 0.0
    for reg in parse_regions(a.region):
        for path in (a.track_a, a.track_b):
            t = Track(path)
            v = t.values(reg.chrom, reg.start, reg.end)
            n = max(1, v.size // 700)          # pyGenomeTracks draws ~700 bin means
            top = max(top, float(v[: v.size // n * n].reshape(-1, n).mean(axis=1).max()))
            t.close()
    return top * 1.05 or None


# --------------------------------------------------------------------------- registration
def register(remove=False):
    path = os.path.join(os.path.dirname(os.path.abspath(_need_pgt().__file__)), SHIM_NAME)
    exists = os.path.exists(path)
    if exists:
        with open(path) as fh:
            if not fh.read().startswith(SHIM_MARK):
                raise SystemExit(f"[signalvelocity-tracks] {path} was not written by this "
                                 "command; leaving it alone")
    if remove:
        if exists:
            os.remove(path)
        print(f"{'removed' if exists else 'nothing to remove:'} {path}")
    else:
        with open(path, "w") as fh:
            fh.write(SHIM)
        print(f"wrote {path}\npyGenomeTracks in this environment now accepts "
              "file_type = signal_velocity")
    return 0


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv[:1] == ["ini"]:
        return ini_main(argv[1:])
    if argv in (["register"], ["unregister"]):
        return register(remove=argv == ["unregister"])
    if not argv or argv[0] in ("-h", "--help"):
        print(__doc__.strip())
        return 0
    if argv == ["--version"]:
        from importlib.metadata import version
        _need_pgt()
        print(f"signalvelocity {__version__}, pyGenomeTracks {version('pyGenomeTracks')}")
        return 0
    _need_pgt()
    from . import SignalVelocityTrack  # noqa: F401  (import makes the track type available)
    from pygenometracks.plotTracks import main as pgt_main
    return pgt_main(argv) or 0


if __name__ == "__main__":
    sys.exit(main())
