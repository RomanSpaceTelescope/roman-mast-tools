"""Row destriping of WFI L2 rate images, for stacks and mosaics.

The H4RG detectors read 32 channels of 128 columns at once, one row of
each channel after the other, so 1/f read noise that the reference-pixel
correction leaves behind shows up as an offset per row: faint horizontal
stripes along detector x. In one 600 s 1084 F158 exposure they are
~0.0013 DN/s rms, against 0.018 DN/s per-pixel noise. That is invisible per
pixel, but the eye averages along a row, and stacks and mosaics beat the
pixel noise down faster than the stripes, which are different in every
exposure but still coherent across 4088 columns.

How the offsets are measured (`row_offsets`)
-------------------------------------------
1. Pixels used: clean (`usable`: no bad-pixel or jump flag), not on a
   source. Sources are everything above the sigma-clipped sky + `nsigma` x
   rms, grown by `grow` pixels.
2. Per row and readout channel (128 columns; 124 for the outer two, which
   lost 4 reference columns), a 3-sigma clipped mean of those pixels.
3. Each channel's column of values is high-passed along y: minus its running
   median over `window` rows. What changes slower than that (sky gradients,
   cluster light, a large galaxy, a channel's own level) is kept; only
   row-to-row structure is left.
4. The row offset is the median of the 32 high-passed channel values, so a
   bright extended source in a few channels can't pull it.

Rows with fewer than `min_channels` measured channels get 0 (no change).
The offsets are subtracted from the whole row (`destripe_rows`). Measured on
1084 F158 SCA 1 and 10 (offsets from even columns, tested on odd ones), this
leaves the row-to-row scatter at the noise of the estimate. Correcting each
channel separately was tried too: per channel there are only ~100 sky
pixels per row, and the correction added more noise than it removed.
"""

from __future__ import annotations

import numpy as np

SCA_SIZE = 4088
CHANNEL_WIDTH = 128
N_CHANNELS = 32
DEFAULT_WINDOW = 513       # rows in the running median (odd)
_CHUNK = 512               # rows per block when reducing (bounds memory)


def _channel_edges(nx: int) -> np.ndarray:
    """Column edges of the readout channels. A trimmed 4088-px L2 array lost
    4 reference columns on each side; any other width is cut in 128-px
    blocks from x = 0."""
    ref = (N_CHANNELS * CHANNEL_WIDTH - nx) // 2 if nx == SCA_SIZE else 0
    edges = np.arange(0, nx + CHANNEL_WIDTH, CHANNEL_WIDTH) - ref
    edges = np.clip(edges, 0, nx)
    return np.unique(edges)


def _clipped_means(x: np.ndarray, nsig: float = 3.0) -> np.ndarray:
    """3-sigma clipped mean along the last axis (NaN = not used)."""
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        med = np.nanmedian(x, axis=-1, keepdims=True)
        mad = np.nanmedian(np.abs(x - med), axis=-1, keepdims=True)
        keep = np.abs(x - med) <= nsig * 1.4826 * mad
        x = np.where(keep, x, np.nan)
        return np.nanmean(x, axis=-1)


def _local_threshold(vals: np.ndarray, nsigma: float, fallback: tuple,
                     block=(64, CHANNEL_WIDTH), min_pixels: int = 256):
    """Per-pixel source threshold: median + nsigma x (1.4826 MAD) of the
    usable pixels (non-NaN `vals`) in each `block`; blocks with fewer than
    `min_pixels` take `fallback` = (sky, rms). A global threshold would be
    set by the brightest diffuse light in the frame (a cluster core) and
    miss the stars everywhere else."""
    import warnings
    by, bx = block
    h, w = vals.shape
    H, W = -(-h // by), -(-w // bx)
    pad = np.full((H * by, W * bx), np.nan, dtype=np.float32)
    pad[:h, :w] = vals
    b = pad.reshape(H, by, W, bx).transpose(0, 2, 1, 3).reshape(H, W, by * bx)
    del pad
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        med = np.nanmedian(b, axis=-1)
        rms = 1.4826 * np.nanmedian(np.abs(b - med[..., None]), axis=-1)
    few = np.isfinite(b).sum(axis=-1) < min_pixels
    med[few], rms[few] = fallback
    thr = med + nsigma * rms
    return np.repeat(np.repeat(thr, by, axis=0), bx, axis=1)[:h, :w]


def _fill_nan(v: np.ndarray) -> np.ndarray:
    """Linear interpolation over NaNs along axis 0, column by column."""
    out = v.copy()
    y = np.arange(v.shape[0])
    for j in range(v.shape[1]):
        ok = np.isfinite(v[:, j])
        if ok.sum() >= 2 and not ok.all():
            out[~ok, j] = np.interp(y[~ok], y[ok], v[ok, j])
        elif not ok.any():
            out[:, j] = 0.0
    return out


def row_offsets(data, usable, *, window: int = DEFAULT_WINDOW,
                nsigma: float = 3.0, grow: int = 2, min_pixels: int = 32,
                min_channels: int = 8):
    """Stripe offset of every row of `data` (same units as `data`).

    `usable`: boolean mask of pixels that may be used for the estimate (no
    bad-pixel or jump flag, finite). Returns (offsets, info) with offsets of
    shape (ny,) and info = dict(rms, rows_measured, rows, window).
    """
    from astropy.stats import sigma_clipped_stats
    from scipy.ndimage import maximum_filter, median_filter

    data = np.asarray(data)
    usable = np.asarray(usable, dtype=bool) & np.isfinite(data)
    ny, nx = data.shape
    window = max(3, int(window) | 1)
    info = dict(rms=0.0, rows_measured=0, rows=ny, window=window)
    sample = data[usable][::7]
    if sample.size < 1000:
        return np.zeros(ny, dtype=np.float32), info
    _, sky, rms = sigma_clipped_stats(sample, sigma=3.0, maxiters=5)
    if not rms > 0:
        return np.zeros(ny, dtype=np.float32), info

    edges = _channel_edges(nx)
    nch = len(edges) - 1
    seg = np.full((ny, nch), np.nan)
    for y0 in range(0, ny, _CHUNK):
        y1 = min(y0 + _CHUNK, ny)
        # Source mask on the chunk plus `grow` rows of context.
        a0, a1 = max(y0 - grow, 0), min(y1 + grow, ny)
        sub = np.where(usable[a0:a1], data[a0:a1], np.nan).astype(np.float32)
        thr = _local_threshold(sub, nsigma, (sky, rms))
        with np.errstate(invalid='ignore'):
            hot = sub > thr
        del sub, thr
        if grow:
            hot = maximum_filter(hot, size=2 * grow + 1)
        ok = usable[y0:y1] & ~hot[y0 - a0:y0 - a0 + (y1 - y0)]
        vals = np.where(ok, data[y0:y1], np.nan).astype(np.float32)
        for c in range(nch):
            sl = slice(edges[c], edges[c + 1])
            v = vals[:, sl]
            m = _clipped_means(v)
            n = np.isfinite(v).sum(axis=1)
            m[n < min_pixels] = np.nan
            seg[y0:y1, c] = m
        del vals, ok, hot

    have = np.isfinite(seg)
    hp = seg - median_filter(_fill_nan(seg), size=(window, 1), mode='reflect')
    hp[~have] = np.nan
    n = have.sum(axis=1)
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        off = np.nanmedian(hp, axis=1)
        # Uncertainty of each row's median from the spread of its channels.
        spread = 1.4826 * np.nanmedian(np.abs(hp - off[:, None]), axis=1)
    sig = 1.2533 * spread / np.sqrt(np.maximum(n, 1))
    measured = (n >= min_channels) & np.isfinite(off) & np.isfinite(sig)
    if not measured.any():
        return np.zeros(ny, dtype=np.float32), info
    raw = np.where(measured, off, 0.0)
    # Shrink each row towards 0 by S² / (S² + σ²), S² = stripe variance
    # (offset variance minus what the channel spread explains). Detector
    # stripes are common to all channels; scene light that the source mask
    # missed (cluster stars, a galaxy's wings) differs from channel to
    # channel, so it raises σ and the row is left mostly alone.
    s2 = max(float(np.mean(raw[measured] ** 2) - np.mean(sig[measured] ** 2)), 0.0)
    gain = np.where(measured, s2 / (s2 + sig ** 2 + 1e-30), 0.0)
    off = (raw * gain).astype(np.float32)
    info.update(rms=float(np.std(off[measured])),
                raw_rms=float(np.std(raw[measured])),
                noise=float(np.sqrt(np.mean(sig[measured] ** 2))),
                gain=float(np.mean(gain[measured])),
                rows_measured=int(measured.sum()))
    return off, info


def destripe_rows(data, usable, **kw):
    """`data` with each row's stripe offset (`row_offsets`) subtracted.
    Returns (new array, offsets, info); `data` is not modified."""
    off, info = row_offsets(data, usable, **kw)
    out = np.asarray(data) - off[:, None].astype(np.asarray(data).dtype)
    return out, off, info


def log_stripes(what: str, info: dict):
    """One log line for a destriped SCA."""
    from roman_mast import _log
    if 'raw_rms' not in info:
        _log(f"  {what}: row stripes not measured (too few clean pixels)")
        return
    _log(f"  {what}: row stripes {info['rms']:.2g} rms subtracted "
         f"(measured {info['raw_rms']:.2g}, noise {info['noise']:.2g}, "
         f"gain {info['gain']:.2f})")


def destripe_kwargs(enabled: bool, window=None):
    """`row_offsets` keyword arguments for a CLI setting; None when off."""
    if not enabled:
        return None
    return dict(window=int(window) if window else DEFAULT_WINDOW)
