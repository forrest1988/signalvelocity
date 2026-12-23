"""Rebuilds the example pages and figures in this folder from the public GEO files.

    python make_examples.py [--data DIR] [--only NAME ...]

Reads only the needed windows of the GEO bigWigs (a few MB in total) and the UCSC refGene models into DIR
(default: a temporary folder; files already in DIR are reused). Then writes for every example:
NAME.viewer.html, NAME.arrows.png and NAME.flow.png. Needs signalvelocity with pyGenomeTracks.
"""
import argparse
import json
import os
import tempfile
import urllib.request
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pyBigWig

from signalvelocity import pgt_cli
from signalvelocity.pipeline import Settings
from signalvelocity.tracks import Region, Track
from signalvelocity.viewer import viewer_html

HERE = os.path.dirname(os.path.abspath(__file__))
FXN = ("hg38", "chr9", 69_024_000, 69_052_000)          # windows read from GEO: assembly, chromosome, start, end
HOXA = ("mm9", "chr6", 52_055_000, 52_250_000)
SUV39H2 = ("hg19", "chr10", 14_919_500, 14_922_600)
RAB8B = ("hg19", "chr15", 63_480_400, 63_483_500)
FLCN = ("hg19", "chr17", 17_138_600, 17_141_900)
YTHDC2 = ("hg38", "chr5", 113_200_000, 114_100_000)
LHX2 = ("hg19", "chr9", 126_600_000, 126_960_000)
ZMYND8 = ("hg19", "chr20", 45_940_000, 46_030_000)
PRO0, PRO1 = "GSM4296314_PRO-seq-01-NELFC-AID-0h.{}.bw", "GSM4296315_PRO-seq-02-NELFC-AID-1h.{}.bw"



def fxn(mark, title, dmso, syngr1):
    """One panel of Brandon et al. 2026, Fig. 1c-f: mean of the two IP replicates in GEO (compound named SynTEF1 there)."""
    return (FXN, 69_035_000, 69_039_600, 50, f"{title} at FXN: SynGR1 vs DMSO",
            ("DMSO", f"FXN_{mark}_DMSO", dmso), ("SynGR1", f"FXN_{mark}_SynGR1", syngr1))


def geo_2022(first, condition, mark):
    return tuple(f"GSM{first + i}_ChIPseq_{condition}_{mark}_IP_rep{i + 1}.bw" for i in (0, 1))


LAYERS = 5        # of the FXN examples, as published; the others use the automatic number
# name: (window, region start, region end, bin size or None, title, (label, local name, GEO file or replicates) for A and B)
EXAMPLES = {
    "FXN_H3K4me3": fxn("H3K4me3", "H3K4me3", geo_2022(5896874, "DMSO", "H3K4me3"), geo_2022(5896894, "SynTEF1", "H3K4me3")),
    "FXN_H3K9me3": fxn("H3K9me3", "H3K9me3",
                       ("GSM9853421_2495044_K9me3_DMSO_R2_IP.hg38.bw", "GSM9853429_2495052_K9me3_DMSO_R3_IP.hg38.bw"),
                       ("GSM9853423_2495046_K9me3_SynTEF1_R2_IP.hg38.bw", "GSM9853431_2495054_K9me3_SynTEF1_R3_IP.hg38.bw")),
    "FXN_HP1a": fxn("HP1a", "HP1\u03b1", geo_2022(5896882, "DMSO", "HP1a"), geo_2022(5896902, "SynTEF1", "HP1a")),
    "FXN_HP1g": fxn("HP1g", "HP1\u03b3", geo_2022(5896890, "DMSO", "HP1y"), geo_2022(5896910, "SynTEF1", "HP1y")),
    "HOXA_H3K4me3": (HOXA, 52_120_000, 52_185_000, None, "H3K4me3: CTCF-site deletion vs WT",
                     ("WT", "HOXA_H3K4me3_WT", "GSM1468401_H3K4me3.MN.WT.bw"),
                     ("CTCF del", "HOXA_H3K4me3_d56", "GSM1468402_H3K4me3.MN.d56.bw")),
    "HOXA_H3K27me3": (HOXA, 52_120_000, 52_185_000, None, "H3K27me3: CTCF-site deletion vs WT",
                      ("WT", "HOXA_H3K27me3_WT", "GSM1468398_H3K27me3.MN.WT.bw"),
                      ("CTCF del", "HOXA_H3K27me3_d56", "GSM1468399_H3K27me3.MN.d56.bw")),
    "SUV39H2_PROseq": (SUV39H2, 14_920_700, 14_921_400, 10, "PRO-seq (+): NELF loss 1 h vs 0 h",
                       ("0 h", "SUV39H2_PROseq_0h", PRO0.format("plus")), ("1 h", "SUV39H2_PROseq_1h", PRO1.format("plus"))),
    "RAB8B_PROseq": (RAB8B, 63_481_600, 63_482_300, 10, "PRO-seq (+): NELF loss 1 h vs 0 h",
                     ("0 h", "RAB8B_PROseq_0h", PRO0.format("plus")), ("1 h", "RAB8B_PROseq_1h", PRO1.format("plus"))),
    "FLCN_PROseq": (FLCN, 17_139_800, 17_140_700, 10, "PRO-seq (-): NELF loss 1 h vs 0 h",
                    ("0 h", "FLCN_PROseq_0h", PRO0.format("minus")), ("1 h", "FLCN_PROseq_1h", PRO1.format("minus"))),
    "YTHDC2_nuclearRNA": (YTHDC2, 113_500_000, 113_800_000, None, "Nuclear RNA: CPSF73 loss vs control",
                          ("control", "YTHDC2_nucRNA_ctrl", "GSM4086000_CPSF73_minus_single_bp.bw"),
                          ("CPSF73 loss", "YTHDC2_nucRNA_auxin", "GSM4086001_CPSF73_auxin_single_bp.bw")),
    "LHX2_H3K27me3": (LHX2, 126_720_000, 126_840_000, None, "H3K27me3: H3K27M vs mutation removed",
                      ("K27M removed", "LHX2_H3K27me3_KO1", "GSM4445812_DIPGXIII-KO1_H3K27me3.normalized.bw"),
                      ("K27M", "LHX2_H3K27me3_K27M1", "GSM4445791_DIPGXIII-K27M1_H3K27me3.normalized.bw")),
    "ZMYND8_H3K4me3": (ZMYND8, 45_970_000, 46_000_000, None, "H3K4me3: KDM5 inhibitor 7 d vs untreated",
                       ("untreated", "ZMYND8_H3K4me3_0d", "GSM2813028_20160323-MCF7ours-0d-me3-KH2879_S3_R1_001_ds20000000.bw"),
                       ("KDM5 inhibitor", "ZMYND8_H3K4me3_C70_7d",
                        "GSM2813034_20160323-MCF7ours-BRK7d-me3-KH2879_S5_R1_001_ds20000000.bw")),
}


def geo_url(name):
    gsm = name.split("_")[0]
    return f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{gsm[:-3]}nnn/{gsm}/suppl/{name}"


def fetch_signal(path, window, geo_files):
    """Copy one window of a GEO bigWig, or the mean of several (bases without data count as 0).

    Minus-strand PRO-seq is negative in GEO and stored here as positive.
    """
    _, chrom, start, end = window
    geo_files = (geo_files,) if isinstance(geo_files, str) else geo_files
    found = []
    for geo_file in geo_files:
        src = pyBigWig.open(geo_url(geo_file))
        name = chrom if chrom in src.chroms() else chrom[3:]
        size, runs = src.chroms()[name], src.intervals(name, start, end) or []
        src.close()
        found.append([(max(r[0], start), min(r[1], end), abs(r[2]) if "PRO-seq" in geo_file else r[2]) for r in runs])
    runs = found[0]
    if len(found) > 1:
        per_base = np.zeros((len(found), end - start))
        for values, part in zip(per_base, found):
            for a, b, v in part:
                values[a - start:b - start] = v
        mean = per_base.mean(0)
        cuts = np.concatenate([[0], np.flatnonzero(np.diff(mean)) + 1, [end - start]])
        runs = [(int(a) + start, int(b) + start, float(mean[a])) for a, b in zip(cuts[:-1], cuts[1:])]
    out = pyBigWig.open(path, "w")
    out.addHeader([(chrom, size)])
    out.addEntries([chrom] * len(runs), [r[0] for r in runs], ends=[r[1] for r in runs], values=[float(r[2]) for r in runs])
    out.close()


def fetch_genes(path, window):
    """Longest refGene transcript per gene, as BED12."""
    asm, chrom, start, end = window
    url = f"https://api.genome.ucsc.edu/getData/track?genome={asm};track=refGene;chrom={chrom};start={start};end={end}"
    best = {}
    for t in json.load(urllib.request.urlopen(url, timeout=60))["refGene"]:
        old = best.get(t["name2"])
        if old is None or t["txEnd"] - t["txStart"] > old["txEnd"] - old["txStart"]:
            best[t["name2"]] = t
    with open(path, "w") as fh:
        for gene, t in sorted(best.items(), key=lambda x: x[1]["txStart"]):
            s, e = ([int(x) for x in t[k].strip(",").split(",")] for k in ("exonStarts", "exonEnds"))
            row = [chrom, t["txStart"], t["txEnd"], gene, 0, t["strand"], t["cdsStart"], t["cdsEnd"], 0, len(s),
                   ",".join(str(b - a) for a, b in zip(s, e)), ",".join(str(a - t["txStart"]) for a in s)]
            fh.write("\t".join(map(str, row)) + "\n")


def build(name, data):
    window, start, end, bin_size, title, a, b = EXAMPLES[name]
    asm, chrom, lo, _ = window
    layers = LAYERS if name.startswith("FXN_") else None
    bw = {}
    for _, local, geo_file in (a, b):
        bw[local] = os.path.join(data, local + ".bw")
        if not os.path.exists(bw[local]):
            fetch_signal(bw[local], window, geo_file)
    genes = os.path.join(data, f"genes.{asm}.{chrom}_{lo}.{name}.bed")
    shared = os.path.join(data, f"genes.{asm}.{chrom}_{lo}.bed")
    if os.path.exists(shared):
        genes = shared
    elif not os.path.exists(genes):
        fetch_genes(genes, window)

    ta, tb = Track(bw[a[1]], a[0]), Track(bw[b[1]], b[0])
    page = viewer_html(ta, tb, [Region(chrom, start, end)], Settings(bin_size=bin_size, layers=layers, title=title), genes)
    for local, geo_file in (a[1:], b[1:]):             # the page's command names the GEO file (or the average), not a local path
        old = json.dumps(os.path.abspath(bw[local]))
        assert page.count(old) == 1, old
        page = page.replace(old, json.dumps(geo_file if isinstance(geo_file, str) else f"{local}.average.bw"))
    with open(os.path.join(HERE, f"{name}.viewer.html"), "w", encoding="utf-8") as fh:
        fh.write(page)

    region = f"{chrom}:{start}-{end}"
    with tempfile.TemporaryDirectory() as tmp:
        for style in ("arrows", "flow"):
            ini = os.path.join(tmp, f"{style}.ini")
            grid = (["-s", str(bin_size)] if bin_size else []) + (["-l", str(layers)] if layers else [])
            calls = (["ini", "-a", bw[a[1]], "-b", bw[b[1]], "--labels", a[0], b[0], "--title", title, "--genes", genes,
                      "--region", region, "--style", style, "-o", ini] + grid,
                     ["--tracks", ini, "--region", region, "--dpi", "130", "--width", "26", "--fontSize", "9",
                      "--trackLabelFraction", "0.18", "-o", os.path.join(HERE, f"{name}.{style}.png")])
            for call in calls:
                if pgt_cli.main(call):
                    raise RuntimeError(f"signalvelocity-tracks {' '.join(call)} failed")
                if call[0] == "ini" and end - start < 1000:      # full coordinates: smaller, so labels do not touch
                    with open(ini) as fh:
                        text = fh.read().replace("[x-axis]\nfontsize = 10", "[x-axis]\nfontsize = 7.5")
                    with open(ini, "w") as fh:
                        fh.write(text)
    return name


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", help="folder for the fetched windows")
    ap.add_argument("--only", nargs="+", choices=EXAMPLES, default=list(EXAMPLES), help="build only these")
    ns = ap.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        folder = os.path.abspath(ns.data or tmp)
        os.makedirs(folder, exist_ok=True)
        with ProcessPoolExecutor(4) as pool:
            for done in pool.map(build, ns.only, [folder] * len(ns.only)):
                print(done, flush=True)
