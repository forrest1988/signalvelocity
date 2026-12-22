"""Numerical core of SignalVelocity: layering and arrow components.

This is a vectorised re-implementation of the algorithm in ``core.py`` (v0.2.0,
Brandon et al., Nat Cell Biol 2026, Extended Data Fig. 2). ``legacy=True``
reproduces v0.2.0 numerically, including its two known deviations from the
published method figure:

* the horizontal-tilt kernel in v0.2.0 divides one term (condition 2, two layers
  above, two bins to the left) by 8 instead of 64 (typo in ``core.getH``);
  Extended Data Fig. 2d shows 1/64 (0.016), which is what ``legacy=False`` uses;
* v0.2.0 rounds the scaling maximum up to the next integer before dividing it by
  the number of layers (wastes most layers for signals below ~1, e.g. CPM).

Conventions
-----------
* Layer matrices are ``(layers, bins)`` with row 0 = top layer (highest signal),
  as in ``core.convertRaw2Layers`` and Extended Data Fig. 2b.
* ``D = B - A``: positive vertical component = more signal in condition B.
* The horizontal kernel reaches ``KERNEL_REACH`` (5) bins to each side, so a bin
  needs 5 flanking bins on each side to get an arrow. v0.2.0 trimmed 6
  (``LEGACY_TRIM``), one more than needed on each side.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

KERNEL_REACH = 5
LEGACY_TRIM = 6

# Weight matrix of Extended Data Fig. 2d (horizontal tilt).
# Rows: current layer (y_i), one layer above (y_i-1), two layers above (y_i-2).
# Columns: distance 0..5 bins from the bin of origin (same weights left and right).
H_WEIGHTS = np.array([
    [1 / 0.5, 1 / 2, 1 / 4, 1 / 8, 1 / 16, 1 / 32],
    [1 / 1.5, 1 / 4, 1 / 8, 1 / 16, 1 / 32, 1 / 64],
    [1 / 16, 1 / 32, 1 / 64, 1 / 128, 1 / 256, 1 / 512],
])
# v0.2.0 typo: condition-2 term at (two layers above, two bins left) used 1/8, not 1/64.
_LEGACY_TYPO_EXTRA = 1 / 8 - 1 / 64


def layer_matrix(values, layers: int, max_value: float, legacy: bool = False) -> np.ndarray:
    """Convert a 1-D binned signal into a ``(layers, bins)`` fill matrix.

    Each layer holds ``max_value / layers`` of signal; a bin fills layers from the
    bottom up, the last one partially (Extended Data Fig. 2b: 4.3 with step 1 ->
    0.3, 1, 1, 1, 1 from top to bottom). Signal above ``max_value`` is clipped.
    """
    x = np.asarray(values, dtype=float)
    if layers < 1:
        raise ValueError("layers must be >= 1")
    if not np.isfinite(max_value) or max_value <= 0:
        return np.zeros((layers, x.size))
    step = max_value / layers
    k = np.arange(layers)[:, None]  # 0 = bottom layer
    fill = np.clip(x[None, :] / step - k, 0.0, 1.0)
    if legacy:
        # v0.2.0 put a negative value into the bottom layer as a negative fraction.
        neg = x < 0
        fill[0, neg] = x[neg] / step
    return fill[::-1].copy()  # row 0 = top layer


def arrow_components(fill_a: np.ndarray, fill_b: np.ndarray, legacy: bool = False):
    """Horizontal (H) and vertical (V) arrow components for B relative to A.

    Returns ``H, V`` of shape ``(layers, bins - 2 * KERNEL_REACH)``: one column per
    bin whose horizontal kernel is fully defined, i.e. bins
    ``KERNEL_REACH .. bins - KERNEL_REACH - 1`` of the input.

    * V (Extended Data Fig. 2d, right): the difference of the cell or of the cell
      one layer above, whichever has the larger absolute value. V is in [-1, 1]
      and also sets the arrow colour.
    * H: |weighted change to the right| - |weighted change to the left|, using the
      current layer and the two layers above (missing layers count as 0).
    """
    fill_a = np.asarray(fill_a, dtype=float)
    fill_b = np.asarray(fill_b, dtype=float)
    if fill_a.shape != fill_b.shape:
        raise ValueError(f"layer matrices differ in shape: {fill_a.shape} vs {fill_b.shape}")
    n_layers, n_bins = fill_a.shape
    reach = KERNEL_REACH
    if n_bins <= 2 * reach:
        raise ValueError(f"need more than {2 * reach} bins (got {n_bins})")

    diff = fill_b - fill_a

    # vertical component
    above = np.zeros_like(diff)
    above[1:] = diff[:-1]
    vert = np.where(np.abs(above) > np.abs(diff), above, diff)

    # horizontal component
    padded = np.vstack([np.zeros((2, n_bins)), diff])  # padded row j = diff row j - 2
    cols = np.arange(reach, n_bins - reach)
    right = np.zeros((n_layers, cols.size))
    left = np.zeros((n_layers, cols.size))
    for lay in range(3):
        rows = padded[2 - lay: 2 - lay + n_layers]  # diff row (y_i - lay)
        for dist in range(reach + 1):
            w = H_WEIGHTS[lay, dist]
            right += w * rows[:, cols + dist]
            left += w * rows[:, cols - dist]
    if legacy:
        padded_b = np.vstack([np.zeros((2, n_bins)), fill_b])
        left += _LEGACY_TYPO_EXTRA * padded_b[0:n_layers, cols - 2]
    horiz = np.abs(right) - np.abs(left)
    return horiz, vert[:, cols]


@dataclass
class VelocityField:
    """Result of :func:`compute_field` for the displayed bins."""

    fill_a: np.ndarray        # (layers, displayed bins), row 0 = top
    fill_b: np.ndarray
    H: np.ndarray             # (layers, displayed bins)
    V: np.ndarray
    layers: int
    max_value: float          # signal represented by all layers together
    step: float               # signal per layer


def compute_field(values_a, values_b, layers: int, max_value: float,
                  flank_bins: int = KERNEL_REACH, legacy: bool = False) -> VelocityField:
    """Layer both signals and compute arrows for the bins between the flanks.

    ``values_a`` / ``values_b`` are binned signals that include ``flank_bins``
    extra bins on each side of the displayed region. ``flank_bins`` must be at
    least ``KERNEL_REACH``; with ``LEGACY_TRIM`` (6) the displayed bins equal those
    of v0.2.0.
    """
    if flank_bins < KERNEL_REACH:
        raise ValueError(f"flank_bins must be >= {KERNEL_REACH}")
    fa = layer_matrix(values_a, layers, max_value, legacy=legacy)
    fb = layer_matrix(values_b, layers, max_value, legacy=legacy)
    H, V = arrow_components(fa, fb, legacy=legacy)
    extra = flank_bins - KERNEL_REACH  # columns of H/V beyond the displayed bins
    n_disp = fa.shape[1] - 2 * flank_bins
    sl = slice(extra, extra + n_disp)
    disp = slice(flank_bins, flank_bins + n_disp)
    return VelocityField(fill_a=fa[:, disp], fill_b=fb[:, disp], H=H[:, sl], V=V[:, sl],
                         layers=layers, max_value=float(max_value),
                         step=float(max_value) / layers)
