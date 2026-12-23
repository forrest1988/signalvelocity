"""The viewer page must show exactly what the command line computes."""
import json
import os
import re
import shutil
import subprocess
import sys

import numpy as np
import pyBigWig
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
from signalvelocity import cli  # noqa: E402
from signalvelocity.genes import load_genes  # noqa: E402
from signalvelocity.flow import Tracer, arrow_heads, pieces  # noqa: E402
from signalvelocity.pipeline import Settings, compute, region_flow  # noqa: E402
from signalvelocity.plotting import make_geometry  # noqa: E402
from signalvelocity.tracks import Region, Track  # noqa: E402
from signalvelocity.viewer import viewer_html, write_viewer  # noqa: E402

ENGINE = os.path.join(HERE, "..", "src", "signalvelocity", "viewer_assets", "engine.js")
NODE = os.environ.get("NODE") or shutil.which("node")
needs_node = pytest.mark.skipif(not NODE, reason="Node.js not found (set NODE=/path/to/node)")
REGION = Region("chr1", 40_000, 44_000)


@pytest.fixture(scope="module")
def tracks(tmp_path_factory):
    """Peaks with fractional values, plus sparse single bases, gaps and a few negatives."""
    d, rng, x = tmp_path_factory.mktemp("bw"), np.random.default_rng(3), np.arange(100_000)
    out = []
    for name, shift in (("a", 0), ("b", 350)):
        v = sum(h * np.exp(-0.5 * ((x - c - shift) / w) ** 2)
                for h, c, w in ((37.3, 41_500, 300), (12.1, 43_000, 150), (55.0, 52_000, 2_000)))
        v = np.round(np.repeat(v[::7], 7)[: x.size] * rng.uniform(0.8, 1.2, x.size // 7 + 1)
                     .repeat(7)[: x.size], 3)
        spikes = rng.choice(x, 3_000, replace=False)
        v[spikes] += rng.gamma(1, 5, spikes.size)
        v[42_200:42_260] = -1.5
        keep = np.flatnonzero(v != 0)
        p = str(d / f"{name}.bw")
        bw = pyBigWig.open(p, "w")
        bw.addHeader([("chr1", x.size)])
        bw.addEntries(["chr1"] * keep.size, keep.tolist(), ends=(keep + 1).tolist(),
                      values=v[keep].astype(float).tolist())
        bw.close()
        out.append(Track(p, name.upper()))
    return out


def payload(page):
    return json.loads(re.search(r'id="data">(.*?)</script>', page, re.S).group(1))


def in_node(data, cases, tmp_path):
    """Run the page's engine for (start, end, settings) cases."""
    (tmp_path / "in.json").write_text(json.dumps({"data": data, "cases": cases}))
    (tmp_path / "run.js").write_text("""
const E = require(process.argv[2]), q = JSON.parse(require("fs").readFileSync(process.argv[3]));
const g = q.data.regions[0], reg = {native: g.native, tracks: g.tracks.map(t => E.unpack(t, g.dataStart))};
console.log(JSON.stringify(q.cases.map(c => {
  const s = Object.assign({}, q.data.init, c[2]), r = E.compute(reg, c[0], c[1], s), o = {};
  for (const k of ["H", "V", "a", "b", "pa", "pb"]) o[k] = Array.from(r[k]);
  if (r.flow) { for (const k of ["J", "S"]) o[k] = Array.from(r.flow[k]); o.lines = E.flowLines(r, E.geometry(r, s), s); }
  return Object.assign(o, {plan: r.plan, layers: r.layers, max: r.max, res: r.res, outside: r.outside,
    geo: E.geometry(r, s), command: E.command(q.data.files, g.chrom, r, s)});
})));""")
    run = subprocess.run([NODE, str(tmp_path / "run.js"), os.path.abspath(ENGINE),
                          str(tmp_path / "in.json")], capture_output=True, text=True)
    assert run.returncode == 0, run.stderr
    return json.loads(run.stdout)


CASES = [
    ({}, {}),
    ({"binMode": "n", "bins": 63}, {"bins": 63}),                     # 63 / 14 = 4.5: rounding
    ({"binMode": "n", "bins": 150, "layers": 12}, {"bins": 150, "layers": 12}),
    ({"binMode": "size", "binSize": 70}, {"bin_size": 70}),
    ({"max": 9.5, "layers": 4}, {"max_value": 9.5, "layers": 4}),
    ({"legacy": True}, {"legacy": True}),
    ({"legacy": True, "binMode": "n", "bins": 41, "max": 20}, {"legacy": True, "bins": 41, "max_value": 20}),
    ({"smooth": "none"}, {"smooth": "none"}),
    ({"smooth": "7", "binMode": "n", "bins": 30}, {"smooth": "7", "bins": 30}),
]
VIEWS = [(40_000, 44_000), (41_003, 42_110), (38_000, 46_500)]        # as given, zoomed in, zoomed out


@needs_node
def test_page_matches_the_command_line(tracks, tmp_path):
    data = payload(viewer_html(*tracks, [REGION], Settings()))
    cases = [(a, b, js, py) for a, b in VIEWS for js, py in CASES]
    for r, (a, b, js, py) in zip(in_node(data, [c[:3] for c in cases], tmp_path), cases):
        s = Settings(**py)
        plan, sig, fld, _ = compute(*tracks, Region("chr1", a, b), s)
        where = f"{a}-{b} {py}"
        assert not r["outside"], where
        assert (r["plan"]["dispStart"], r["plan"]["bins"], r["plan"]["binSize"], r["layers"],
                r["res"]) == (plan.disp_start, plan.n_bins, plan.bin_size, fld.layers,
                              sig.bp_res), where
        assert r["max"] == pytest.approx(fld.max_value, rel=1e-9), where
        d = slice(plan.flank_bins, plan.flank_bins + plan.n_bins)
        for got, want in ((r["H"], fld.H), (r["V"], fld.V), (r["a"], sig.binned_a[d]),
                          (r["b"], sig.binned_b[d]), (r["pa"], sig.bp_a), (r["pb"], sig.bp_b)):
            np.testing.assert_allclose(got, np.ravel(want), atol=1e-7, err_msg=where)
        g = make_geometry(plan.n_bins, fld.layers, fld.max_value,
                          float(np.maximum(sig.bp_a, sig.bp_b).max()))
        assert [r["geo"][k] for k in ("height", "yTop", "arrowWidth", "arrowScale")] == \
            pytest.approx([g.velocity_height, g.y_top, g.arrow_width, g.arrow_scale]), where


FLOW_VIEWS = VIEWS[:2] + [(38_750, 45_250)]        # wider flanks, so less room to zoom out
FLOW_CASES = [
    ({}, {}),
    ({"reach": 150, "binMode": "n", "bins": 63}, {"reach": 150, "bins": 63}),
    ({"reach": 650, "density": 1.6, "minChange": 0.1, "max": 25},
     {"reach": 650, "line_density": 1.6, "min_change": 0.1, "max_value": 25}),
    ({"density": 3, "weight": 0.2, "minChange": 0.001},
     {"line_density": 3, "line_weight": 0.2, "min_change": 0.001}),
    ({"unchanged": "hide", "minMove": 0}, {"unchanged": "hide", "min_move": 0}),
    ({"minMove": 0.15, "reach": 600}, {"min_move": 0.15, "reach": 600}),
    ({"unchanged": "colour", "max": 12}, {"unchanged": "colour", "max_value": 12}),
    ({"smooth": "none", "density": 0.6, "layers": 12, "legacy": True},    # neither applies
     {"smooth": "none", "line_density": 0.6, "layers": 12}),
]


@needs_node
def test_flow_matches_the_command_line(tracks, tmp_path):
    data = payload(viewer_html(*tracks, [REGION], Settings()))
    cases = [(a, b, {**js, "style": "flow"}, py) for a, b in FLOW_VIEWS
             for js, py in FLOW_CASES]
    total = 0
    for r, (a, b, _, py) in zip(in_node(data, [c[:3] for c in cases], tmp_path), cases):
        s, where = Settings(style="flow", **py), f"{a}-{b} {py}"
        plan, sig, fld, _ = compute(*tracks, Region("chr1", a, b), s)
        flow = region_flow(plan, sig, s)
        assert (r["plan"]["reach"], r["plan"]["flank"], r["layers"], r["outside"]) == \
            (flow.reach, plan.flank_bins, fld.layers, False), where
        np.testing.assert_allclose(r["J"], flow.J, atol=1e-6, err_msg=where)
        np.testing.assert_allclose(r["S"], flow.S, atol=1e-7, err_msg=where)
        g = make_geometry(plan.n_bins, fld.layers, fld.max_value,
                          float(np.maximum(sig.bp_a, sig.bp_b).max()))
        tr = Tracer(flow, plan, sig, fld.max_value, g.y_top, g.axis_width, g.velocity_height,
                    density=s.line_density, cut=s.min_change, unchanged=s.unchanged)
        lines = tr.lines()
        assert len(lines) == len(r["lines"]), where
        for got, line in zip(r["lines"], lines):
            np.testing.assert_allclose(got["points"], line, atol=1e-5, err_msg=where)
            st = tr.styles(line)
            np.testing.assert_allclose(got["styles"], st, err_msg=where)
            assert [tuple(p) for p in got["pieces"]] == pieces(st), where
            heads = arrow_heads(line, st, 0.075 * s.line_weight ** 0.5)
            assert len(heads) == len(got["heads"]), where
            for (i, tri), (j, want) in zip(got["heads"], heads):
                assert i == j, where
                np.testing.assert_allclose(tri, want, atol=1e-4, err_msg=where)
        total += len(lines)
    assert total > 100


@needs_node
def test_shown_flow_command_draws_the_same_view(tracks, tmp_path):
    import shlex
    data = payload(viewer_html(*tracks, [REGION], Settings(style="flow", line_weight=1.4)))
    assert data["init"]["style"] == "flow"
    r = in_node(data, [(41_000, 43_500, {"density": 1.25, "minChange": 0.07, "minMove": 0.025, "layers": 9, "unchanged": "hide"})],
                tmp_path)[0]
    ns = cli.build_parser().parse_args(shlex.split(r["command"])[1:])
    assert (ns.style, ns.reach, ns.line_density, ns.line_weight, ns.min_change, ns.min_move, ns.layers,
            ns.legacy, ns.unchanged) == ("flow", 250, 1.25, 1.4, 0.07, 0.025, None, False, "hide")


@needs_node
def test_shown_command_draws_the_same_view(tracks, tmp_path):
    import shlex
    data = payload(viewer_html(*tracks, [REGION], Settings()))
    js = {"binMode": "n", "bins": 90, "layers": 8, "max": 21.5, "title": "it's 5 > 4", "arrow": 1.3,
          "height": 1.5, "tracks": False}
    r, auto = in_node(data, [(41_000, 43_500, js), (41_000, 43_500, {})], tmp_path)
    for res in (r, auto):
        ns = cli.build_parser().parse_args(shlex.split(res["command"])[1:])
        s = Settings(bins=ns.bins, bin_size=ns.bin_size, layers=ns.layers, max_value=ns.max_value)
        fld = compute(Track(ns.track_a), Track(ns.track_b), Region("chr1", 41_000, 43_500), s)[2]
        np.testing.assert_allclose(res["H"], fld.H.ravel(), atol=1e-7)
    ns = cli.build_parser().parse_args(shlex.split(r["command"])[1:])
    assert ns.title == "it's 5 > 4" and ns.no_tracks
    assert (ns.panel_height, ns.arrow_width, ns.arrow_scale) == pytest.approx(
        [r["geo"][k] for k in ("height", "arrowWidth", "arrowScale")], rel=1e-3)


def test_page_is_self_contained_and_safe(tracks, tmp_path):
    a, b = (Track(t.path, "</script><b>x") for t in tracks)
    page = open(write_viewer(a, b, [REGION, Region("chr1", 50_000, 53_000, "two")],
                             str(tmp_path / "o" / "v.html"), Settings(bins=60))).read()
    data = payload(page)                       # a label cannot close the data element
    assert data["files"]["labels"][0] == "</script><b>x" and "<title></script>" not in page
    assert len(data["regions"]) == 2 and data["init"]["binMode"] == "n"
    assert not re.search(r"(src|href)\s*=|@import|url\(\s*[\"']?http|/\*(CSS|DATA|ENGINE|VIEWER|TITLE)\*/",
                         page.replace("a.href =", "").replace("im.src =", ""))


def test_bedgraph_window_stays_inside_the_data(tmp_path):
    paths = []
    for n in "ab":
        p = tmp_path / f"{n}.bdg"
        p.write_text("".join(f"chr1\t{s}\t{s + 50}\t{(s // 50) % 9 + .1}\n"
                             for s in range(38_000, 46_500, 50)))
        paths.append(Track(str(p)))
    d = payload(viewer_html(*paths, [REGION], Settings()))["regions"][0]
    assert d["dataStart"] == 38_000 and d["native"] == 50 and not d["warnings"]
    assert d["tracks"][0]["dtype"] == "f8"     # decimal text values are kept exactly


def test_genes_from_gtf_and_bed(tmp_path):
    rec = 'chr1\tt\t{}\t{}\t{}\t.\t-\t.\tgene_id "{}"; transcript_id "{}"; gene_name "{}";\n'
    gtf = tmp_path / "g.gtf"
    gtf.write_text("#x\n" + rec.format("gene", 101, 900, "G1", "", "ABC") +
                   rec.format("exon", 101, 200, "G1", "t1", "ABC") +
                   rec.format("exon", 151, 300, "G1", "t2", "ABC") +
                   rec.format("exon", 801, 900, "G1", "t1", "ABC") +
                   rec.format("CDS", 181, 200, "G1", "t1", "ABC") +
                   rec.format("exon", 5001, 5100, "G2", "t3", "FAR"))
    want = [{"name": "ABC", "strand": "-", "start": 100, "end": 900,
             "exons": [[100, 300], [800, 900]], "cds": [[180, 200]]}]
    assert load_genes(str(gtf), "1", 0, 1000) == want
    bed = tmp_path / "g.bed"
    bed.write_text("chr1\t100\t900\tABC\t0\t-\t180\t200\t0\t2\t200,100\t0,700\n")
    assert load_genes(str(bed), "chr1", 0, 1000) == want


def test_command_writes_the_page(tracks, tmp_path):
    args = ["-a", tracks[0].path, "-b", tracks[1].path, "-r", "chr1:40,000-44,000",
            "-o", str(tmp_path / "x")]
    assert cli.main(args + ["--viewer", "-l", "7"]) == 0
    assert payload((tmp_path / "x.viewer.html").read_text())["init"]["layers"] == 7
    assert os.listdir(tmp_path) == ["x.viewer.html"]
    with pytest.raises(SystemExit):
        cli.main(args + ["--genes", "g.gtf"])
