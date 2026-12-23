"""Flow style: known changes must give the expected picture."""
import json
import os
import sys

import numpy as np
import pyBigWig
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
from signalvelocity import cli  # noqa: E402
from signalvelocity.flow import Tracer, arrow_heads, auto_reach, solve_flow  # noqa: E402
from signalvelocity.pipeline import Settings, compute, region_flow  # noqa: E402
from signalvelocity.plotting import make_geometry  # noqa: E402
from signalvelocity.tracks import Region, Track  # noqa: E402

X = np.arange(12_000)
REGION = Region("chr1", 4_000, 8_000)


def peak(centre, width, height=40):
    return height * np.exp(-0.5 * ((X - centre) / width) ** 2)


def noise(v, seed):
    e = np.random.default_rng(seed).normal(0, 0.6, X.size // 50).repeat(50)
    return np.maximum(0, v + e)


CASES = {
    "shift": (peak(5_800, 250), peak(6_100, 250)),
    "spread": (peak(6_000, 220), peak(6_000, 440, 20)),
    "gain": (peak(6_000, 300, 20), peak(6_000, 300, 40)),
    "loss": (peak(6_000, 300, 40), peak(6_000, 300, 20)),
    "noise": (noise(peak(6_000, 300), 1), noise(peak(6_000, 300), 2)),
}


@pytest.fixture(scope="module")
def tracks(tmp_path_factory):
    d, out = tmp_path_factory.mktemp("bw"), {}
    for name, pair in CASES.items():
        out[name] = []
        for lab, v in zip("AB", pair):
            p = str(d / f"{name}{lab}.bw")
            bw = pyBigWig.open(p, "w")
            bw.addHeader([("chr1", X.size)])
            bw.addEntries("chr1", 0, values=v.astype(float).tolist(), span=1, step=1)
            bw.close()
            out[name].append(Track(p, lab))
    return out


def flow_of(pair, cut=0.01, unchanged="grey", **kw):
    s = Settings(style="flow", **kw)
    plan, sig, fld, _ = compute(*pair, REGION, s)
    flow = region_flow(plan, sig, s)
    geom = make_geometry(plan.n_bins, fld.layers, fld.max_value,
                         float(np.maximum(sig.bp_a, sig.bp_b).max()))
    tr = Tracer(flow, plan, sig, fld.max_value, geom.y_top, geom.axis_width, geom.velocity_height,
                cut=cut, unchanged=unchanged)
    return plan, sig, flow, tr


def horizontal(tr):
    """Net sideways travel of the lines (inches, right = positive), left and right half."""
    out = [0.0, 0.0]
    for line in tr.lines():
        for p, q in zip(line, line[1:]):
            out[p[0] > tr.w / 2] += q[0] - p[0]
    return out


def test_parts_add_up_and_movement_conserves_signal(tracks):
    for name, pair in tracks.items():
        plan, sig, f, _ = flow_of(pair)
        np.testing.assert_allclose(f.S + f.moved, sig.binned_b - sig.binned_a, atol=1e-9)
        assert abs(f.moved.sum()) < 1e-8 * np.abs(f.D).sum(), name


def test_solution_is_the_cheapest():
    rng = np.random.default_rng(5)
    a, b, dx, reach = rng.gamma(2, 5, 40), rng.gamma(2, 5, 40), 10, 60
    J, S, D, rho = solve_flow(a, b, dx, reach, max(a.max(), b.max()))

    def cost(face):
        s = np.diff(np.concatenate([[0], face, [0]])) / dx + D
        mid = (rho[1:] + rho[:-1]) / 2
        return (face ** 2 / mid).sum() + reach ** 2 * (s ** 2 / rho).sum()

    face = np.cumsum((S - D) * dx)[:-1]
    np.testing.assert_allclose((np.append(0, face) + np.append(face, 0)) / 2, J, atol=1e-8)
    for _ in range(50):
        assert cost(face + rng.normal(0, 1, face.size)) > cost(face)


def test_known_changes(tracks):
    left, right = horizontal(flow_of(tracks["shift"])[3])
    assert left > 0.5 and right > 0                      # everything runs from the old to the new peak
    left, right = horizontal(flow_of(tracks["spread"])[3])
    assert left < -0.5 and right > 0.5                   # outwards on both sides

    def share(name):
        f = flow_of(tracks[name])[2]
        return np.abs(f.moved).sum() / (np.abs(f.moved).sum() + np.abs(f.S).sum())
    assert share("shift") > 0.6 and share("spread") > 0.6
    assert share("gain") < 0.2 and share("loss") < 0.2   # stays in place
    assert flow_of(tracks["noise"], cut=0.04)[3].lines() == []     # hidden above the noise level


def test_lines_rise_only_where_signal_is_gained(tracks):
    seen = 0
    for name in ("shift", "spread", "gain", "loss"):
        *_, tr = flow_of(tracks[name])
        for line in tr.lines():
            for (x0, y0), (x1, y1) in zip(line, line[1:]):
                d = tr.at((x0 + x1) / 2, tr.d)
                if abs(d) > 0.01:
                    assert (y1 - y0) * d >= 0, name
                    seen += 1
    assert seen > 500


def test_colour_marks_only_the_difference_between_the_tracks(tracks):
    for name in ("shift", "spread", "gain", "loss"):
        grey, hide, colour = (flow_of(tracks[name], unchanged=u)[3] for u in ("grey", "hide", "colour"))
        lines = grey.lines()
        assert lines == colour.lines(), name                  # same lines, only the colour differs
        shared = 0
        for line in lines:
            st = grey.styles(line)
            for (x, y), (_, _, is_shared) in zip(line, st):
                i = min(int(x * grey.eper), len(grey.low) - 1)
                assert is_shared == (y < grey.low[i])
                shared += is_shared
            assert not any(q[2] for q in colour.styles(line))
            if sum(not q[2] for q in st) > 40 and len({q[2] for q in st}) == 2:
                heads = [st[i][2] for i, _ in arrow_heads(line, st)]
                assert False in heads, name                   # the changed part has an arrow head
        assert shared > 100, name
        inside = hide.lines()
        assert len(inside) > 5, name
        assert all(y >= hide.bottom(x) for line in inside for x, y in line), name
    # a gain from 20 to 40 is drawn between 20 and 40 at the summit, not from 0
    *_, tr = flow_of(tracks["gain"], unchanged="hide")
    near = [y for line in tr.lines() for x, y in line if abs(x - tr.w / 2) < 0.1]
    assert min(near) > 0.45 * tr.top(tr.w / 2)
    with pytest.raises(ValueError):
        flow_of(tracks["gain"], unchanged="blue")


def test_longer_reach_moves_more(tracks):
    share = [np.abs(flow_of(tracks["shift"], reach=r)[2].S).sum() for r in (50, 200, 800)]
    assert share[0] > share[1] > share[2]


def test_auto_reach():
    assert [auto_reach(n) for n in (5, 700, 4_600, 65_000, 123_456)] == [1, 70, 460, 6_500, 12_000]


def test_command_line(tracks, tmp_path):
    a, b = tracks["shift"]
    args = ["-a", a.path, "-b", b.path, "-r", "chr1:4000-8000", "-o", str(tmp_path / "x"),
            "--formats", "png", "--dpi", "50"]
    assert cli.main(args + ["--style", "flow", "--reach", "300", "--line-density", "1.5",
                            "--unchanged", "hide"]) == 0
    assert sorted(os.listdir(tmp_path)) == ["x.bins.bed", "x.flow.tsv", "x.params.json",
                                            "x.velocity.png"]
    p = json.load(open(tmp_path / "x.params.json"))
    assert (p["style"], p["reach_bp"], p["line_density"], p["unchanged"]) == ("flow", 300, 1.5, "hide") and "layers" not in p
    t = np.genfromtxt(tmp_path / "x.flow.tsv", names=True, dtype=None, encoding=None)
    np.testing.assert_allclose(t["moved"] + t["in_place"], t["signal_b"] - t["signal_a"], atol=1e-3)
    for bad in (["--legacy"], ["--sweep-layers", "4,5"], ["--reach", "0"]):
        with pytest.raises(SystemExit):
            cli.main(args + ["--style", "flow"] + bad)
