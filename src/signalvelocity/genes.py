"""Gene models for the viewer: GTF or BED -> one merged model per gene."""
from __future__ import annotations

import gzip
import re

_ATTR = re.compile(r'(\w+) "([^"]*)"')


def load_genes(path: str, chrom: str, start: int, end: int) -> list[dict]:
    """Genes overlapping ``chrom:start-end``, sorted by position.

    Transcripts of a gene are merged: ``exons`` and ``cds`` are the unions of their
    exons and coding parts, as lists of ``[start, end)``.
    """
    bare = chrom[3:] if chrom.startswith("chr") else chrom
    prefixes = (f"{bare}\t", f"chr{bare}\t")
    gtf = ".gtf" in path.lower() or ".gff" in path.lower()
    genes: dict = {}
    with (gzip.open if path.endswith(".gz") else open)(path, "rt") as fh:
        for line in fh:
            if not line.startswith(prefixes):
                continue
            f = line.rstrip("\n").split("\t")
            for key, name, strand, s, e, exons, cds in (_gtf(f) if gtf else _bed(f)):
                g = genes.get(key)
                if g and not gtf and (s > g["end"] or e < g["start"]):
                    key, g = (key, s), None          # same name elsewhere: a separate copy
                if g is None:
                    g = genes[key] = {"name": name, "strand": strand, "start": s, "end": e,
                                      "exons": [], "cds": []}
                g["start"], g["end"] = min(g["start"], s), max(g["end"], e)
                g["exons"] += exons
                g["cds"] += cds
    out = [g for g in genes.values() if g["start"] < end and g["end"] > start]
    for g in out:
        g["exons"], g["cds"] = _union(g["exons"]) or [[g["start"], g["end"]]], _union(g["cds"])
    return sorted(out, key=lambda g: (g["start"], g["end"]))


def _gtf(f):
    if len(f) < 9 or f[2] not in ("exon", "CDS", "stop_codon"):
        return
    at = dict(_ATTR.findall(f[8]))
    gid = at.get("gene_id", "")
    iv = [[int(f[3]) - 1, int(f[4])]]
    yield (gid, at.get("gene_name") or gid, f[6], iv[0][0], iv[0][1],
           iv if f[2] == "exon" else [], iv if f[2] != "exon" else [])


def _bed(f):
    s, e = int(f[1]), int(f[2])
    name = f[3] if len(f) > 3 else ""
    strand = f[5] if len(f) > 5 else "."
    exons = [[s, e]]
    if len(f) >= 12:
        size = [int(x) for x in f[10].split(",") if x]
        off = [int(x) for x in f[11].split(",") if x]
        exons = [[s + o, s + o + n] for o, n in zip(off, size)]
    ts, te = (int(f[6]), int(f[7])) if len(f) > 7 else (s, s)
    cds = [[max(a, ts), min(b, te)] for a, b in exons if min(b, te) > max(a, ts)]
    yield (name, strand), name, strand, s, e, exons, cds


def _union(ivs):
    out = []
    for s, e in sorted(ivs):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out
