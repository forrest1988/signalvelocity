"""Engine regression tests.

1. Toy example of Extended Data Fig. 2 (Brandon et al., Nat Cell Biol 2026): the
   published layer matrices (b, c) and arrow tilts (e, f), rounded to 2 decimals.
2. ``legacy=True`` reproduces v0.2.0 (``core.py``) on the bundled H3K4me3 bedGraphs.

Run: ``PYTHONPATH=src python -m pytest tests`` (or ``python tests/test_engine.py``).
"""
import contextlib
import io
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))

from signalvelocity import core  # noqa: E402  (v0.2.0 reference implementation)
from signalvelocity.engine import (KERNEL_REACH, LEGACY_TRIM, arrow_components,  # noqa: E402
                                   compute_field, layer_matrix)

# Extended Data Fig. 2a/b, bins 1..35
COND1 = [0, 0, 0, 0, 0, 0, 0, 0.2, 1.5, 3, 3.9, 4.3, 3.5, 3.2, 2, 1.2, 0.9, 0.8, 1.1, 1.9,
         2.9, 3.2, 3.3, 2.9, 2.5, 1.9, 0.9, 0.3, 0.2, 0, 0, 0, 0, 0, 0]
COND2 = [0, 0, 0, 0, 0, 0, 0.4, 0.9, 1.7, 2.3, 2.7, 2, 1.4, 1.2, 1, 0.7, 0.5, 0.4, 0.4, 0.3,
         0.2, 0.1, 0.1, 0.1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]

# Extended Data Fig. 2e (horizontal tilt), layers 1..5 (top..bottom), bins 7..29
FIG_H = np.array([
    [0.01, 0.02, 0.04, 0.07, 0.15, 0.00, -0.15, -0.07, -0.04, -0.02, -0.01, 0.00, 0.00, 0.00,
     0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00],
    [0.09, 0.20, 0.41, 0.81, 0.73, -0.15, -0.70, -0.65, -0.43, -0.21, -0.09, -0.01, 0.04, 0.09,
     0.18, 0.15, -0.10, -0.20, -0.10, -0.05, -0.02, -0.01, 0.00],
    [0.18, 0.40, 0.84, 0.98, 0.86, 0.35, -0.48, -1.17, -1.12, -0.52, -0.17, 0.11, 0.43, 0.94,
     0.98, 0.41, -0.20, -0.71, -0.93, -0.72, -0.34, -0.15, -0.06],
    [0.02, 0.08, -0.39, 0.60, 0.67, 0.87, 0.47, -0.30, -0.95, -0.92, -0.33, 0.31, 1.01, 1.33,
     0.94, 0.37, -0.09, -0.55, -1.00, -1.32, -1.09, -0.52, -0.24],
    [0.37, -0.18, -0.52, -0.07, 0.15, 0.34, 0.33, 0.16, -0.02, -0.05, 0.22, 0.51, 0.84, 0.86,
     0.61, 0.36, 0.02, -0.23, -0.54, -1.01, -1.29, -1.05, -0.70],
])
# Extended Data Fig. 2f (vertical tilt), same layout
FIG_V = np.array([
    [0, 0, 0, 0, 0, 0.30, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0.90, 1.00, 0.50, 0.20, 0, 0, 0, 0, 0, 0, 0, 0.20, 0.30, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0.70, 0.90, 1.00, 1.00, 1.00, 0, 0, 0, 0, 0, 0, 0.90, 1.00, 1.00, 0.90, 0.50, 0,
     0, 0, 0],
    [0, 0, -0.20, 0.70, 0.30, 1.00, 1.00, 1.00, 1.00, 0.20, 0, 0, 0.10, 0.90, 1.00, 1.00, 1.00,
     1.00, 1.00, 0.90, 0, 0, 0],
    [-0.40, -0.70, -0.20, 0, 0, 0, 0.60, 0.80, 1.00, 0.30, 0.40, 0.40, 0.60, 0.90, 1.00, 1.00,
     1.00, 1.00, 1.00, 1.00, 0.90, 0.30, 0.20],
])


def _toy_field(legacy):
    # Fig. 2c subtracts condition 2 from condition 1: D = cond1 - cond2, so A = cond2, B = cond1.
    vmax = np.ceil(max(COND1 + COND2))  # 5 -> 1 per layer, as in the figure
    fa = layer_matrix(COND2, 5, vmax)
    fb = layer_matrix(COND1, 5, vmax)
    H, V = arrow_components(fa, fb, legacy=legacy)
    # the figure shows bins 7..29 (0-based 6..28); H/V columns start at bin index KERNEL_REACH
    off = LEGACY_TRIM - KERNEL_REACH
    return fa, fb, H[:, off:off + 23], V[:, off:off + 23]


def test_toy_layers_match_figure():
    fa, fb, _, _ = _toy_field(legacy=False)
    # bin 12 of condition 1 (value 4.3) -> 0.3, 1, 1, 1, 1 from top to bottom
    assert np.allclose(fb[:, 11], [0.3, 1, 1, 1, 1])
    # Fig. 2c, bin 12: 0.3, 1, 1, 0, 0
    assert np.allclose((fb - fa)[:, 11], [0.3, 1, 1, 0, 0])


def test_toy_vertical_matches_figure():
    _, _, _, V = _toy_field(legacy=False)
    assert np.allclose(np.round(V, 2), FIG_V, atol=0.011)


def test_toy_horizontal_matches_figure_with_legacy_kernel():
    """The published Fig. 2e values were computed with the v0.2.0 kernel (1/8 typo).

    Legacy kernel: 107/115 cells equal to 2 decimals, the rest (bottom layer only)
    within 0.04. Corrected kernel (the 1/64 shown in Fig. 2d): 19 cells differ, up
    to 0.14, all in layers 3-5 where the "two layers above" weights apply.
    """
    _, _, H, _ = _toy_field(legacy=True)
    assert np.allclose(H[:4], FIG_H[:4], atol=0.006)
    assert np.allclose(H, FIG_H, atol=0.045)
    _, _, Hc, _ = _toy_field(legacy=False)
    assert np.allclose(Hc[:2], FIG_H[:2], atol=0.011)  # top layers unaffected by the typo


def test_corrected_kernel_is_mirror_symmetric():
    """Mirroring both tracks left-right must mirror V and negate H (fails with the typo)."""
    rng = np.random.default_rng(1)
    a = rng.gamma(2.0, 1.0, 60)
    b = rng.gamma(2.0, 1.0, 60)
    vmax = max(a.max(), b.max())
    fa, fb = layer_matrix(a, 6, vmax), layer_matrix(b, 6, vmax)
    H, V = arrow_components(fa, fb)
    Hm, Vm = arrow_components(fa[:, ::-1], fb[:, ::-1])
    assert np.allclose(Vm[:, ::-1], V)
    assert np.allclose(Hm[:, ::-1], -H)
    Hl, _ = arrow_components(fa, fb, legacy=True)
    Hlm, _ = arrow_components(fa[:, ::-1], fb[:, ::-1], legacy=True)
    assert not np.allclose(Hlm[:, ::-1], -Hl)


def _legacy_reference(bdg1, bdg2, bed, layers):
    """Run the v0.2.0 functions and return X, Y, H, V and the raw binned vectors."""
    with contextlib.redirect_stdout(io.StringIO()):
        tmp = os.path.join(HERE, "_tmp_legacy")
        ref_bins = core.getBinsFromRegion(bed, 50, tmp)
        os.remove(tmp + ".binSize_50.bed")
        d1, o1 = core.importBDG(bdg1)
        d2, o2 = core.importBDG(bdg2)
        r1, r2, mx = core.combineVectors(d1, o1, d2, o2, ref_bins)
        l1 = core.convertRaw2Layers(r1, layers, np.ceil(mx))
        l2 = core.convertRaw2Layers(r2, layers, np.ceil(mx))
        xd, yd = core.checkDims(l1, l2)
        X, Y = core.getXYVectors(xd, yd)
        V = core.getV(l1, l2, xd, yd)
        H = core.getH(l1, l2, xd, yd)
    return np.array(X), np.array(Y), np.array(H), np.array(V), np.array(r1), np.array(r2), mx


def test_legacy_matches_v020_on_bundled_data():
    bdg1 = os.path.join(HERE, "H3K4me3_DMSO.bwc.bin_50.bdg")
    bdg2 = os.path.join(HERE, "H3K4me3_ST1.bwc.bin_50.bdg")
    bed = os.path.join(HERE, "regionOfInterest.bed")
    for layers in (3, 5, 7):
        X, Y, Href, Vref, r1, r2, mx = _legacy_reference(bdg1, bdg2, bed, layers)
        field = compute_field(r1, r2, layers, float(np.ceil(mx)), flank_bins=LEGACY_TRIM,
                              legacy=True)
        assert field.H.size == Href.size
        assert np.allclose(field.H.ravel(), Href, atol=1e-9)
        assert np.allclose(field.V.ravel(), Vref, atol=1e-9)


def test_fixed_weights_differ_only_slightly_from_legacy():
    bdg1 = os.path.join(HERE, "H3K4me3_DMSO.bwc.bin_50.bdg")
    bdg2 = os.path.join(HERE, "H3K4me3_ST1.bwc.bin_50.bdg")
    bed = os.path.join(HERE, "regionOfInterest.bed")
    _, _, Href, Vref, r1, r2, mx = _legacy_reference(bdg1, bdg2, bed, 5)
    field = compute_field(r1, r2, 5, float(np.ceil(mx)), flank_bins=LEGACY_TRIM, legacy=False)
    assert np.allclose(field.V.ravel(), Vref)          # V is unaffected by the typo
    assert np.max(np.abs(field.H.ravel() - Href)) < 0.25


if __name__ == "__main__":
    failed = 0
    for name, fn in list(globals().items()):
        if name.startswith("test_") and callable(fn):
            try:
                fn()
                print(f"PASS {name}")
            except AssertionError as e:  # pragma: no cover
                failed += 1
                print(f"FAIL {name}: {e}")
    sys.exit(1 if failed else 0)
