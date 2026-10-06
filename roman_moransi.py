"""Moran's I source masking and the sky background measured through it.

Port of the sliding Global Moran's I source mask in H. C. Ferguson's
``moransi_sourcemasking`` package (v0.4, github.com/hcferguson/moransi_sourcemasking,
demo notebook RomanSpaceTelescope/RST_commissioning
notebooks/source_masking/moransi_sourcemasking_demo.ipynb). Copyright (C) 2010
Association of Universities for Research in Astronomy (AURA); BSD-style
licence, full text (conditions and disclaimer) in NOTICE.md.

The idea: in a patch of pure sky, neighbouring pixels are uncorrelated, so
Moran's I (the correlation between each pixel and the mean of its 8
neighbours, over a patch) is ~0; a source makes neighbours alike and I rises
towards 1. I is computed in a ``patch_size`` box around every pixel; the
highest-I pixels (``threshold_value`` percent, or I above a fixed value) are
sources, holes are filled and small islands removed by a binary opening. No
detection threshold in units of the noise, no smoothing kernel matched to a
source size, so the faint wings of extended galaxies go in the mask too.

Same statistic as the package (row-standardised 3x3 kernel with a 0 centre,
optional inverse-variance weights, hard box patch smoothed by ``n_box_passes``
repeated box sums, patches with < ``min_valid_frac`` valid pixels left out).
Differences: box sums use ``scipy.ndimage.uniform_filter`` (same clipped-box
edge handling as the package's integral images) and run in row chunks with a
halo, so memory stays ~0.2 GB for a 4088^2 SCA; the image median is
subtracted first (I does not change, the variance stays well conditioned);
``source_mask`` returns True for SOURCE pixels (the package's
``make_sourcemask`` returns True for sky).

``sky_background`` turns the mask into the background estimate roman-phot
reports: median of the sky pixels for the whole SCA and per superpixel.
"""

from __future__ import annotations

import numpy as np

# The package's defaults.yaml.
DEFAULTS = dict(
    kernel_width=3,               # 3x3 neighbour kernel with a 0 in the centre
    patch_size=20,                # patch full width (box of 2 * (20 // 2) + 1 = 21 px)
    n_box_passes=1,               # repeated box sums: >1 tapers the patch
    opening_iterations=2,         # binary opening removes small mask islands
    threshold_type='percentage',  # 'percentage' or 'I value'
    threshold_value=35.0,         # % of valid pixels with the highest I -> sources, or I cut
    min_valid_frac=0.3,           # patches with fewer valid pixels: I = NaN
    std_floor=1e-6,               # floor on the patch standard deviation
)


def _box_sum(a, half, n_passes=1):
    """Sum over a (2*half+1)^2 box, clipped at the array edges, n_passes times."""
    from scipy.ndimage import uniform_filter
    size = 2 * half + 1
    for _ in range(n_passes):
        a = uniform_filter(a, size=size, mode='constant', cval=0.0) * float(size * size)
    return a


def moran_i(image, *, bad_mask=None, weight=None, kernel_width=3, patch_size=20,
            n_box_passes=1, min_valid_frac=0.3, std_floor=1e-6, chunk_rows=512,
            **_ignored):
    """Sliding-patch Global Moran's I at every pixel (float32, NaN where
    unusable: bad pixel, or < min_valid_frac of the patch valid).

    bad_mask: True where a pixel is unusable (e.g. dq != 0); NaN/inf pixels
    and non-finite / non-positive weights are bad too. weight: per-pixel
    inverse variance, None = uniform.
    """
    image = np.asarray(image)
    ny, nx = image.shape
    valid = np.isfinite(image)
    if bad_mask is not None:
        valid &= ~np.asarray(bad_mask, dtype=bool)
    if weight is not None:
        weight = np.asarray(weight)
        valid &= np.isfinite(weight) & (weight > 0)
    if not valid.any():
        return np.full((ny, nx), np.nan, np.float32)
    # I is shift-invariant; centring keeps <x^2> - <x>^2 well conditioned.
    zero = float(np.median(image[valid]))

    corr_half = kernel_width // 2
    patch_half = patch_size // 2
    halo = corr_half + patch_half * n_box_passes
    # Count a fully valid patch would have, for the min_valid_frac cut.
    side = 2 * halo + 5
    max_cnt = _box_sum(np.ones((side, side)), patch_half, n_box_passes)[side // 2, side // 2]

    out = np.full((ny, nx), np.nan, np.float32)
    for r0 in range(0, ny, chunk_rows):
        r1 = min(ny, r0 + chunk_rows)
        a0, a1 = max(0, r0 - halo), min(ny, r1 + halo)
        v = valid[a0:a1]
        x = np.where(v, image[a0:a1] - zero, 0.0).astype(np.float64)
        w = (v.astype(np.float64) if weight is None
             else np.where(v, weight[a0:a1], 0.0).astype(np.float64))
        wx = w * x
        # Weighted mean of the 8 neighbours (row-standardised kernel).
        nbr_w = _box_sum(w, corr_half) - w
        nbr_mean = (_box_sum(wx, corr_half) - wx) / np.maximum(nbr_w, 1e-12)
        ok = v & (nbr_w > 0)
        w = np.where(ok, w, 0.0)
        x = np.where(ok, x, 0.0)
        nbr_mean = np.where(ok, nbr_mean, 0.0)
        wx = w * x
        cnt = _box_sum(ok.astype(np.float64), patch_half, n_box_passes)
        wsum = (cnt if weight is None else _box_sum(w, patch_half, n_box_passes))
        safe = np.maximum(wsum, 1e-12)
        mu = _box_sum(wx, patch_half, n_box_passes) / safe
        m2 = np.maximum(_box_sum(wx * x, patch_half, n_box_passes) / safe - mu * mu,
                        std_floor ** 2)
        nbar = _box_sum(w * nbr_mean, patch_half, n_box_passes) / safe
        xnbar = _box_sum(wx * nbr_mean, patch_half, n_box_passes) / safe
        i_stat = (xnbar - mu * nbar) / m2
        bad = (cnt < min_valid_frac * max_cnt) | (wsum <= 0) | ~v
        i_stat[bad] = np.nan
        out[r0:r1] = i_stat[r0 - a0:r0 - a0 + (r1 - r0)]
    return out


def source_mask(image, *, bad_mask=None, weight=None, return_i=False, **params):
    """Moran's I source mask: True = source. ``params`` override DEFAULTS.

    Threshold ('percentage': the threshold_value % of valid pixels with the
    highest I; 'I value': I > threshold_value), fill holes, then a binary
    opening with ``opening_iterations`` removes islands smaller than the
    3x3-cross structuring element can hold.
    """
    from scipy.ndimage import binary_fill_holes, binary_opening

    p = {**DEFAULTS, **params}
    unknown = set(p) - set(DEFAULTS)
    if unknown:
        raise TypeError(f'unknown Moran\'s I parameter(s): {sorted(unknown)}')
    i_stat = moran_i(image, bad_mask=bad_mask, weight=weight, **p)
    good = np.isfinite(i_stat)
    if not good.any():
        mask = np.zeros(i_stat.shape, bool)
        return (mask, i_stat) if return_i else mask
    if p['threshold_type'] in ('percentage', 'percentile'):
        cut = np.percentile(i_stat[good], 100.0 - float(p['threshold_value']))
    elif p['threshold_type'] in ('I value', 'ivalue', 'i_value'):
        cut = float(p['threshold_value'])
    else:
        raise ValueError(f"threshold_type must be 'percentage' or 'I value', "
                         f"not {p['threshold_type']!r}")
    with np.errstate(invalid='ignore'):
        mask = i_stat > cut
    mask = binary_fill_holes(mask)
    if p['opening_iterations'] > 0:
        mask = binary_opening(mask, iterations=int(p['opening_iterations']))
    return (mask, i_stat) if return_i else mask


def sky_background(data, dq=None, *, superpixels=(), bin_fn=None, weight=None,
                   **params):
    """Sky level from the pixels the Moran's I mask calls sky.

    data: image (any units, e.g. DN/s); dq: pixels with dq != 0 are left out,
    as in roman-phot's background map. ``superpixels``: sizes to bin the sky
    pixels at with ``bin_fn(image, size)`` (roman_phot.bin_to_superpixels:
    nanmedian per cell on the 4096 detector grid).

    Returns dict: level (median of the sky pixels), rms (their MAD-based
    standard deviation, gradients included), sky_frac (sky / all pixels),
    source_frac (mask / valid pixels), maps {size: binned map}, mask (True =
    source).
    """
    from astropy.stats import mad_std

    data = np.asarray(data)
    bad = ~np.isfinite(data)
    if dq is not None:
        bad |= np.asarray(dq) != 0
    mask = source_mask(data, bad_mask=bad, weight=weight, **params)
    sky = ~mask & ~bad
    vals = data[sky]
    n_valid = int((~bad).sum())
    out = {
        'level': float(np.median(vals)) if vals.size else float('nan'),
        'rms': float(mad_std(vals)) if vals.size else float('nan'),
        'sky_frac': vals.size / data.size,
        'source_frac': float((mask & ~bad).sum()) / n_valid if n_valid else float('nan'),
        'maps': {},
        'mask': mask,
    }
    if superpixels:
        sky_img = np.where(sky, data, np.nan).astype(np.float32)
        for sp in superpixels:
            if sp:
                out['maps'][sp] = bin_fn(sky_img, sp)
    return out
