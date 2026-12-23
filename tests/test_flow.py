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
    # nothing moved: a peak grows, or appears, beside one that stays the same
    "uneven": (peak(5_500, 200) + peak(6_300, 200, 10), peak(5_500, 200) + peak(6_300, 200, 30)),
    "new": (peak(5_500, 200), peak(5_500, 200) + peak(6_300, 200)),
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
    J, S, D, rho = solve_flow(a, b, dx, reach, max(a.max(), b.max()), 0)

    def cost(face):
        s = np.diff(np.concatenate([[0], face, [0]])) / dx + D
        mid = (rho[1:] + rho[:-1]) / 2
        return (face ** 2 / mid).sum() + reach ** 2 * (s ** 2 / rho).sum()

    face = np.cumsum((S - D) * dx)[:-1]
    np.testing.assert_allclose((np.append(0, face) + np.append(face, 0)) / 2, J, atol=1e-8)
    # the problem is convex: no step towards another allowed solution may lower the cost
    lower = 0
    for _ in range(200):
        other = D * rng.uniform(0, 1, D.size)                # 0 <= S / D <= 1 ...
        give, take = -(D - other)[D < 0].sum(), (D - other)[D > 0].sum()
        side = (D < 0) if give > take else (D > 0)           # ... and what leaves also arrives
        other[side] = D[side] - (D - other)[side] * min(give, take) / max(give, take)
        step = np.cumsum((other - D) * dx)[:-1] - face
        for size in (1, 0.1, 0.001):
            assert cost(face + size * step) >= cost(face) * (1 - 1e-12)
        lower += 1
    assert lower == 200


def test_signal_only_leaves_losses_and_only_arrives_at_gains():
    rng = np.random.default_rng(8)
    for i in range(40):
        a, b = rng.gamma(1, 5, 90) * (rng.random(90) > 0.2), rng.gamma(1, 5, 90)
        top, cut = max(a.max(), b.max()), (0, 0.04, 0.3)[i % 3]
        J, S, D, rho = solve_flow(a, b, 25, (30, 200, 3000)[i % 3], top, cut)
        moved = D - S
        assert (moved * D >= -1e-6).all() and (np.abs(moved) <= np.abs(D) + 1e-6).all()
        assert np.abs(moved[np.abs(D) < cut * top]).max(initial=0) < 1e-6
        assert abs(moved.sum()) < 1e-5 and np.abs(moved).sum() > 1
        back = solve_flow(b, a, 25, (30, 200, 3000)[i % 3], top, cut)
        np.testing.assert_allclose(back[0], -J, atol=1e-4)       # B to A is the reverse


def test_one_sided_changes_contain_no_movement(tracks):
    for name in ("gain", "loss", "uneven", "new"):
        for reach in (50, 400, 4_000):
            f = flow_of(tracks[name], reach=reach, min_move=0)[2]
            assert np.abs(f.J).max() == 0 and np.abs(f.moved).max() == 0, name
    # scaling one track by a factor is not movement either
    a = np.random.default_rng(1).gamma(1, 5, 60)
    assert not solve_flow(a, 1.7 * a, 10, 100, 1.7 * a.max())[0].any()


def test_changes_below_the_limit_do_not_feed_a_gain(tracks, tmp_path):
    a, b = np.full(60, 20.0), np.full(60, 20.0)
    b[::2] -= 0.5                                      # small losses everywhere, one real gain
    b[25:32] = 40
    assert np.abs(solve_flow(a, b, 50, 400, 40, 0)[0]).max() > 1
    assert not solve_flow(a, b, 50, 400, 40, 0.04)[0].any()
    # a real shift keeps nearly all of its movement
    all_, some = (np.abs(flow_of(tracks["shift"], min_move=m)[2].J).sum() for m in (0, 0.04))
    assert some > 0.95 * all_


def test_known_changes(tracks):
    left, right = horizontal(flow_of(tracks["shift"])[3])
    assert left > 0.5 and right > 0                      # everything runs from the old to the new peak
    left, right = horizontal(flow_of(tracks["spread"])[3])
    assert left < -0.5 and right > 0.5                   # outwards on both sides

    def share(name):
        f = flow_of(tracks[name])[2]
        return np.abs(f.moved).sum() / (np.abs(f.moved).sum() + np.abs(f.S).sum())
    assert share("shift") > 0.6 and share("spread") > 0.6
    assert share("gain") == share("loss") == share("uneven") == 0     # stays in place
    plan, sig, f, tr = flow_of(tracks["noise"], cut=0.08)
    assert tr.lines() == []                              # hidden above the noise level
    assert np.abs(f.moved).sum() < 0.1 * np.abs(f.D).sum()          # and hardly any movement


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
    assert cli.main(args + ["--style", "flow", "--reach", "300", "--min-move", "0.02", "--line-density", "1.5",
                            "--unchanged", "hide"]) == 0
    assert sorted(os.listdir(tmp_path)) == ["x.bins.bed", "x.flow.tsv", "x.params.json",
                                            "x.velocity.png"]
    p = json.load(open(tmp_path / "x.params.json"))
    assert (p["style"], p["reach_bp"], p["min_move"], p["line_density"], p["unchanged"]) == ("flow", 300, 0.02, 1.5, "hide") and "layers" not in p
    t = np.genfromtxt(tmp_path / "x.flow.tsv", names=True, dtype=None, encoding=None)
    np.testing.assert_allclose(t["moved"] + t["in_place"], t["signal_b"] - t["signal_a"], atol=1e-3)
    for bad in (["--legacy"], ["--sweep-layers", "4,5"], ["--reach", "0"], ["--min-move", "2"]):
        with pytest.raises(SystemExit):
            cli.main(args + ["--style", "flow"] + bad)
