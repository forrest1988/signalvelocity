"""Bin planning, track reading and end-to-end CLI tests on synthetic tracks."""
import json
import os
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))

from signalvelocity.engine import KERNEL_REACH, arrow_components, compute_field, layer_matrix  # noqa: E402
from signalvelocity.tracks import (Region, Track, load_signal, make_plan, parse_regions,  # noqa: E402
                                   sliding_mean)

pyBigWig = pytest.importorskip("pyBigWig")

CHROM_LEN = 20_000


def _signal(seed, shift=0):
    x = np.arange(CHROM_LEN)
    rng = np.random.default_rng(seed)
    peak = 40 * np.exp(-0.5 * ((x - 10_000 - shift) / 400.0) ** 2)
    return peak + rng.gamma(1.0, 0.5, CHROM_LEN)


def _write_bw(path, values, chrom="chr9", gap=None):
    bw = pyBigWig.open(str(path), "w")
    bw.addHeader([(chrom, CHROM_LEN)])
    v = values.astype(float).copy()
    keep = np.ones(v.size, bool)
    if gap:
        keep[gap[0]:gap[1]] = False   # no data -> must count as 0
    starts = np.nonzero(keep)[0]
    bw.addEntries([chrom] * starts.size, starts.tolist(), ends=(starts + 1).tolist(),
                  values=v[starts].tolist())
    bw.close()


@pytest.fixture(scope="module")
def tracks(tmp_path_factory):
    d = tmp_path_factory.mktemp("bw")
    a, b = _signal(1), _signal(2, shift=300)
    pa, pb = d / "A.bw", d / "B.bw"
    _write_bw(pa, a, gap=(9_000, 9_100))
    _write_bw(pb, b)
    a0 = a.copy()
    a0[9_000:9_100] = 0
    return str(pa), str(pb), a0, b


def test_parse_regions(tmp_path):
    r = parse_regions("chr9:69,035,000-69,039,600")[0]
    assert (r.chrom, r.start, r.end) == ("chr9", 69035000, 69039600)
    assert parse_regions("chr9:100:200")[0].length == 100
    bed = tmp_path / "r.bed"
    bed.write_text("chr9\t100\t300\tmyLocus\nchr9\t500\t900\n")
    rs = parse_regions(str(bed))
    assert [x.tag for x in rs] == ["myLocus", "chr9_500_900"]


def test_plan_covers_region_and_adds_flanks():
    reg = Region("chr9", 1_000, 5_600)
    p = make_plan(reg, n_bins=80)
    assert p.n_bins == 80 and p.bin_size == 58
    assert p.disp_start <= reg.start and p.disp_end >= reg.end        # never chopped
    assert p.flank_bins == KERNEL_REACH
    assert p.fetch_start == p.disp_start - 5 * 58
    p2 = make_plan(reg, bin_size=50)
    assert p2.n_bins == 92 and p2.disp_start == 1_000
    p3 = make_plan(reg)                                                  # auto
    assert p3.bin_size in (50, 60) and 70 <= p3.n_bins <= 100


def test_auto_bins_respect_track_resolution():
    p = make_plan(Region("chr9", 0, 2_000), native_resolution=50)
    assert p.bin_size % 50 == 0


def test_binning_matches_deeptools_rule(tracks):
    """Per-base values, missing data = 0, plain mean per bin (bigwigCompare)."""
    pa, pb, a, b = tracks
    ta, tb = Track(pa, "A"), Track(pb, "B")
    plan = make_plan(Region("chr9", 8_000, 12_000), bin_size=50)
    sig = load_signal(ta, tb, plan)
    exp_a = a[plan.fetch_start:plan.fetch_end].reshape(-1, 50).mean(axis=1)
    exp_b = b[plan.fetch_start:plan.fetch_end].reshape(-1, 50).mean(axis=1)
    assert np.allclose(sig.binned_a, exp_a, rtol=1e-5)
    assert np.allclose(sig.binned_b, exp_b, rtol=1e-5)
    # chromosome alias "9" -> "chr9"
    assert np.allclose(ta.values("9", 8_000, 8_100), a[8_000:8_100], rtol=1e-5)


def test_chromosome_edge_flanks_are_zero_with_warning(tracks):
    pa, pb, a, _ = tracks
    ta, tb = Track(pa), Track(pb)
    plan = make_plan(Region("chr9", 0, 1_000), bin_size=50)
    sig = load_signal(ta, tb, plan)
    assert plan.fetch_start < 0
    assert np.all(sig.binned_a[:5] == 0)
    assert any("chromosome end" in w for w in sig.warnings)


def test_bedgraph_merged_rows_are_expanded(tmp_path, tracks):
    """deepTools merges equal consecutive bins; v0.2.0 then read those bins as 0."""
    pa, _, _, _ = tracks
    bdg = tmp_path / "merged.bdg"
    bdg.write_text("chr9\t1000\t1200\t3.5\nchr9\t1200\t1250\t1\n")   # 4 bins of 3.5 in one row
    t = Track(str(bdg))
    assert t.kind == "bedgraph"
    v = t.values("chr9", 1000, 1250).reshape(-1, 50).mean(axis=1)
    assert np.allclose(v, [3.5, 3.5, 3.5, 3.5, 1])


def test_sliding_mean_equals_bin_mean_at_bin_centres():
    rng = np.random.default_rng(3)
    v = rng.random(1_000)
    for bs in (50, 75):
        sm = sliding_mean(v, bs)
        centres = np.arange(0, 1_000 - bs + 1, bs) + bs // 2
        means = v[: (1_000 // bs) * bs].reshape(-1, bs).mean(axis=1)
        assert np.allclose(sm[centres[: means.size]], means)


def test_five_flank_bins_are_exactly_enough():
    """Arrows of the displayed bins do not change when more context is added."""
    rng = np.random.default_rng(7)
    a, b = rng.gamma(2, 1, 140), rng.gamma(2, 1, 140)
    vmax = 10.0
    wide = compute_field(a, b, 6, vmax, flank_bins=20)          # displayed: 100 bins
    tight = compute_field(a[15:-15], b[15:-15], 6, vmax, flank_bins=5)
    assert np.allclose(wide.H, tight.H) and np.allclose(wide.V, tight.V)
    with pytest.raises(ValueError):
        compute_field(a, b, 6, vmax, flank_bins=4)


def test_cli_end_to_end(tracks, tmp_path):
    from signalvelocity.cli import main
    pa, pb, _, _ = tracks
    out = tmp_path / "out" / "demo"
    rc = main(["-a", pa, "-b", pb, "-r", "chr9:8,000-12,000", "--labels", "WT", "KO",
               "-o", str(out), "--formats", "png"])
    assert rc == 0
    for suffix in (".velocity.png", ".bins.bed", ".vectors.tsv", ".params.json"):
        assert os.path.exists(str(out) + suffix)
    params = json.load(open(str(out) + ".params.json"))
    assert params["flank_bins_each_side"] == 5 and params["layers_auto"]
    assert params["fetched_span_with_flanks"].startswith("chr9:")
    n_rows = sum(1 for _ in open(str(out) + ".vectors.tsv")) - 1
    assert n_rows == params["n_bins"] * params["layers"]
    rc = main(["-a", pa, "-b", pb, "-r", "chr9:8000-12000", "-o", str(out) + "_legacy",
               "--legacy", "--layers", "5", "--bin-size", "50", "--formats", "png"])
    assert rc == 0
    assert json.load(open(str(out) + "_legacy.params.json"))["flank_bins_each_side"] == 6
    rc = main(["-a", pa, "-b", pb, "-r", "chr9:8000-12000", "-o", str(out),
               "--sweep-layers", "4,6", "--sweep-bins", "40,80", "--formats", "png"])
    assert rc == 0 and os.path.exists(str(out) + ".sweep.png")
