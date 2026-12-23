"""signal_velocity track in pyGenomeTracks (skipped when pyGenomeTracks is absent)."""
import os
import subprocess
import sys

import numpy as np
import pytest

pytest.importorskip("pygenometracks")
pyBigWig = pytest.importorskip("pyBigWig")

from matplotlib.quiver import Quiver  # noqa: E402
from pygenometracks.tracksClass import PlotTracks  # noqa: E402

from signalvelocity import pgt_cli  # noqa: E402
from signalvelocity.SignalVelocityTrack import SignalVelocityTrack  # noqa: E402,F401
from signalvelocity.pipeline import Settings, compute  # noqa: E402
from signalvelocity.tracks import Region, Track  # noqa: E402

SRC = os.path.join(os.path.dirname(__file__), "..", "src")
REG = ("chr1", 20_000, 24_000)


@pytest.fixture()
def bws(tmp_path):
    x = np.arange(60_000)
    out = []
    for name, mu in (("a", 21_800), ("b", 22_300)):      # same peak, shifted by 500 bp
        v = 10 * np.exp(-0.5 * ((x - mu) / 300) ** 2) + 0.2
        p = tmp_path / f"{name}.bw"
        bw = pyBigWig.open(str(p), "w")
        bw.addHeader([("chr1", x.size)])
        bw.addEntries("chr1", 0, values=v.tolist(), span=1, step=1)
        bw.close()
        out.append(str(p))
    return out


def render(ini_text, tmp_path, reg=REG, decreasing=False):
    ini = tmp_path / "t.ini"
    ini.write_text(ini_text)
    trp = PlotTracks(str(ini), 20, dpi=72, plot_regions=[reg])
    fig = trp.plot(str(tmp_path / "t.png"), *reg, decreasing_x_axis=decreasing)
    q = [c for ax in fig.axes for c in ax.collections if isinstance(c, Quiver)]
    return fig, q


def section(a, b, extra=""):
    return (f"[sv]\nfile = {a}\nsecond_file = {b}\nfile_type = signal_velocity\n"
            f"number_of_bins = 80\nlayers = 5\n{extra}\n[x-axis]\n")


@pytest.mark.parametrize("extra,legacy", [("", False), ("kernel = v0.2.0\n", True)])
def test_track_draws_the_same_vectors_as_the_command(bws, tmp_path, extra, legacy):
    _, (q,) = render(section(*bws, extra), tmp_path)
    _, _, f, _ = compute(Track(bws[0]), Track(bws[1]), Region(*REG),
                         Settings(bins=80, layers=5, legacy=legacy))
    keep = np.abs(f.V.ravel()) / 0.3 > 0.02
    np.testing.assert_allclose(q.U, f.H.ravel()[keep])
    np.testing.assert_allclose(q.V, f.V.ravel()[keep])


def test_flow_style_draws_the_lines_of_the_command(bws, tmp_path):
    from matplotlib.collections import LineCollection
    from signalvelocity.flow import Tracer, pieces
    from signalvelocity.pipeline import region_flow
    ini = section(*bws, "style = flow\nreach = 300\nmin_move = 0.1\nline_density = 1.2\nunchanged = hide\n")
    for flip in (False, True):
        fig, q = render(ini, tmp_path, decreasing=flip)
        (lc,) = [c for ax in fig.axes for c in ax.collections if isinstance(c, LineCollection)]
        assert not q
    s = Settings(bins=80, style="flow", reach=300, min_move=0.1)
    plan, sig, f, _ = compute(Track(bws[0]), Track(bws[1]), Region(*REG), s)
    ax = lc.axes
    box, dpi = ax.get_window_extent(), fig.dpi
    tr = Tracer(region_flow(plan, sig, s), plan, sig, f.max_value, ax.get_ylim()[1],
                box.width / dpi, box.height / dpi, density=1.2, unchanged="hide")
    want = [np.array(line[i:j + 1]) for line in tr.lines() for i, j in pieces(tr.styles(line))]
    got = [p.vertices for p in lc.get_paths()]
    assert len(got) == len(want) > 5
    np.testing.assert_allclose(got[0][:, 0], plan.disp_start + want[0][:, 0] * tr.bp, atol=0.5)


def test_directions_follow_inverted_axes(bws, tmp_path):
    _, (q,) = render(section(*bws), tmp_path)
    _, (qx,) = render(section(*bws), tmp_path, decreasing=True)
    _, (qy,) = render(section(*bws, "orientation = inverted\n"), tmp_path)
    np.testing.assert_allclose(qx.U, -q.U)
    np.testing.assert_allclose(qx.V, q.V)
    np.testing.assert_allclose(qy.U, q.U)
    np.testing.assert_allclose(qy.V, -q.V)
    np.testing.assert_allclose(qx.get_facecolor(), q.get_facecolor())
    np.testing.assert_allclose(qy.get_facecolor(), q.get_facecolor())


def test_region_is_not_widened_and_relative_paths_work(bws, tmp_path):
    fig, q = render(section("a.bw", "b.bw").replace("number_of_bins = 80", "bin_size = 70"), tmp_path)
    assert len(q) == 1
    assert q[0].axes.get_xlim() == REG[1:]


def test_pair_track_matches_the_velocity_track(tmp_path):
    """Sparse single-base spikes (PRO-seq like): missing bases must count as 0.

    Default lines: their maximum is the grey shape; ``line_shape = bins``: the arrows' bins.
    """
    rng = np.random.default_rng(1)
    paths = []
    for name in "ab":
        pos = np.sort(rng.choice(np.arange(18_000, 26_000), 900, replace=False))
        p = tmp_path / f"{name}.bw"
        bw = pyBigWig.open(str(p), "w")
        bw.addHeader([("chr1", 60_000)])
        bw.addEntries(["chr1"] * pos.size, pos.tolist(), ends=(pos + 1).tolist(),
                      values=rng.gamma(1, 4, pos.size).tolist())
        bw.close()
        paths.append(str(p))
    # 4,000 bp in 70 bp bins: the bins reach past the region on both sides
    ini = section(*paths).replace("number_of_bins = 80", "bin_size = 70").replace("[x-axis]\n", "")
    pair = ini.replace("[sv]", "[pair]").replace("= signal_velocity", "= signal_velocity_pair")
    steps = pair.replace("[pair]", "[steps]").rstrip() + "\nline_shape = bins\n"
    fig, (q,) = render(ini + pair + "\n" + steps, tmp_path)
    smooth, ax = [x for x in fig.axes
                  if x is not q.axes and len(x.lines) == 2 and x.get_xlim() == REG[1:]]
    plan, sig, _, _ = compute(Track(paths[0]), Track(paths[1]), Region(*REG),
                              Settings(bin_size=70, layers=5))
    d = slice(plan.flank_bins, plan.flank_bins + plan.n_bins)
    for line, v in zip(ax.lines, (sig.binned_a[d], sig.binned_b[d])):
        np.testing.assert_allclose(line.get_ydata()[:-1], v)
        np.testing.assert_allclose(line.get_xdata()[:-1], plan.bin_starts())
    for line, v in zip(smooth.lines, (sig.bp_a, sig.bp_b)):
        np.testing.assert_allclose(line.get_ydata()[:-1], v)
        np.testing.assert_allclose(line.get_xdata()[:-1], sig.bp_x)
    shape = np.maximum(*(line.get_ydata() for line in smooth.lines))
    outline, = [ln for ln in q.axes.lines if len(ln.get_ydata()) == shape.size]
    np.testing.assert_allclose(outline.get_ydata(), shape)
    assert ax.get_ylim() == smooth.get_ylim() == q.axes.get_ylim()


def test_empty_region_keeps_the_figure(tmp_path):
    p = tmp_path / "z.bw"
    bw = pyBigWig.open(str(p), "w")
    bw.addHeader([("chr1", 60_000)])
    bw.addEntries(["chr1"], [100], ends=[200], values=[1.0])
    bw.close()
    _, q = render(section(p, p), tmp_path)
    assert q == [] and (tmp_path / "t.png").exists()


BASE = """# my comment
[sample one]
file = x.bw
title = one

[sample two]
file = y.bw
overlay_previous = share-y

[spacer]

[peaks]
file = p.bed

[x-axis]
"""


def test_insert_goes_below_the_last_signal_track_and_keeps_the_rest():
    new = pgt_cli.insert_section(BASE, "[signal velocity]\nfile_type = signal_velocity\n\n")
    heads = [h for h, _ in pgt_cli.split_ini(new) if h]
    assert heads == ["sample one", "sample two", "spacer", "signal velocity", "peaks", "x-axis"]
    assert new.replace("[signal velocity]\nfile_type = signal_velocity\n\n", "") == BASE
    # below the compared pair when the INI shows it, whatever follows
    other = BASE.replace("[peaks]", "[other]\nfile = z.bw\n\n[spacer]\n\n[peaks]")
    new = pgt_cli.insert_section(other, "[signal velocity]\n\n", pair=("/d/x.bw", "/d/y.bw"),
                                 base_dir="/d")
    heads = [h for h, _ in pgt_cli.split_ini(new) if h]
    assert heads.index("signal velocity") == 3 and heads[4] == "other"
    only_axis = pgt_cli.insert_section("[x-axis]\n", "[signal velocity]\n\n")
    assert only_axis.startswith("[signal velocity]")


def test_command_end_to_end(bws, tmp_path):
    gtf = tmp_path / "g.gtf"
    rec = 'chr1\tt\t{}\t{}\t{}\t.\t+\t.\tgene_id "{g}"; transcript_id "{g}t"; gene_name "{g}";\n'
    gtf.write_text("".join(rec.format(ft, s, e, g=g) for g, s, e in
                           (("IN", 21_000, 30_000), ("OUT", 40_000, 41_000))
                           for ft in ("gene", "transcript", "exon")))
    ini, png = tmp_path / "o" / "t.ini", tmp_path / "o" / "t.png"
    env = {**os.environ, "PYTHONPATH": SRC}
    cmd = [sys.executable, "-m", "signalvelocity.pgt_cli"]
    subprocess.run(cmd + ["ini", "-a", bws[0], "-b", bws[1], "--genes", str(gtf),
                          "--region", "chr1:20,000-24,000", "-o", str(ini)], check=True, env=env)
    assert "signal_velocity_pair" in ini.read_text() and "= bigwig" not in ini.read_text()
    assert "line_shape = smooth" in ini.read_text()
    steps = tmp_path / "o" / "steps.ini"
    subprocess.run(cmd + ["ini", "-a", bws[0], "-b", bws[1], "--steps", "-o", str(steps)],
                   check=True, env=env)
    assert "line_shape = bins" in steps.read_text()
    full = tmp_path / "o" / "full.ini"
    subprocess.run(cmd + ["ini", "-a", bws[0], "-b", bws[1], "--region", "chr1:20,000-24,000",
                          "--full-resolution", "-o", str(full)], check=True, env=env)
    assert "signal_velocity_pair" not in full.read_text()
    assert full.read_text().count("= bigwig") == 2 and full.read_text().count("max_value") == 2
    local = (tmp_path / "o" / "t.genes.gtf").read_text()
    assert '"IN"' in local and '"OUT"' not in local
    subprocess.run(cmd + ["--tracks", str(ini), "--region", "chr1:20000-24000",
                          "-o", str(png)], check=True, env=env)
    assert png.stat().st_size > 5000


def test_register_makes_plain_pygenometracks_aware(bws, tmp_path, monkeypatch):
    """Use a copy of pyGenomeTracks, never the installed one."""
    import shutil
    import pygenometracks
    site = tmp_path / "site"
    shutil.copytree(os.path.dirname(pygenometracks.__file__), site / "pygenometracks",
                    ignore=shutil.ignore_patterns("tests", "__pycache__", "SignalVelocityTrack.py"))
    ini = tmp_path / "t.ini"
    ini.write_text(section(*bws))
    env = {**os.environ, "PYTHONPATH": f"{site}{os.pathsep}{SRC}"}
    reg = [sys.executable, "-m", "signalvelocity.pgt_cli"]
    plain = [sys.executable, "-c", "from pygenometracks.plotTracks import main; main()",
             "--tracks", str(ini), "--region", "chr1:20000-24000", "-o", str(tmp_path / "p.png")]
    assert subprocess.run(plain, env=env, capture_output=True).returncode != 0
    subprocess.run(reg + ["register"], check=True, env=env)
    subprocess.run(plain, check=True, env=env, capture_output=True)
    # without the signalvelocity package the leftover file must not break pyGenomeTracks
    subprocess.run([sys.executable, "-c", "import pygenometracks.tracksClass"], check=True,
                   env={**os.environ, "PYTHONPATH": str(site)})
    subprocess.run(reg + ["unregister"], check=True, env=env)
    assert not (site / "pygenometracks" / "tracks" / "SignalVelocityTrack.py").exists()
