"""The uniform-weight ramp fit of a Roman L2 file: data + dumo.

Every L2 `_cal` file carries `dumo` ("difference uniform minus optimal",
romancal's ramp_fit step): the slope fitted with uniform weights over all
resultants, minus the optimally weighted slope in `data`. So data + dumo is
the uniform-weight slope. romancal computes it ignoring every resultant flag:

  - jumps are not taken out. Where the optimal fit split a ramp at a cosmic
    ray (DQ JUMP_DET), data + dumo still has the cosmic ray in it.
  - saturated resultants are used. A ramp that saturates part-way (pixel DQ
    SATURATED is only set when every resultant is saturated) reads low.

Off JUMP_DET pixels the two fits agree to a few hundredths of `err` (1043
F062, 6 resultants), so all of the difference is on the JUMP_DET pixels.
JUMP_DET also flags most bright-star cores (PR #51), where the jump is often
not real; there data + dumo is the value to test, so the pixels can't
simply be masked. `uniform_delta` keeps data + dumo on a JUMP_DET pixel
unless |dumo| > nsigma x sqrt(err^2 + (frac x signal)^2), signal = the
background-subtracted data; those pixels take the optimal value from
`data`. On star cores the two fits differ by a few percent of the signal
(1043 F062 SNR >= 50 stars: |dumo| / err 16-84 % = -4.3 .. +5.3), so err
alone would replace a third of them; with frac = 0.2 it is 1.2 %. A cosmic
ray on faint sky (dumo > 0, median 10 err) is caught either way (61 % of
isolated sky jump pixels; the rest move the fit by < 5 err). On 1043 F062
repeats (exposures 2-4) frac = 0.2 gave the best repeatability of the
values tried (0, 0.05, 0.2, 0.5, keep): no more 5-sigma outliers than
`data` for faint stars, and the brightest stars as with 'keep'.
"""

import numpy as np

DQ_JUMP_DET = 1 << 2
DUMO_CR_NSIGMA = 5.0        # |dumo| above this x noise on a JUMP_DET pixel -> use data
DUMO_CR_FRAC = 0.2          # noise = err (+) this x the pixel's signal
JUMP_MODES = ('clip', 'keep', 'data')


def uniform_delta(data, dumo, dq, err, *, jumps='clip', nsigma=DUMO_CR_NSIGMA,
                  frac=DUMO_CR_FRAC, signal=None):
    """(delta, jump, replaced): data + delta is the uniform-fit image.

    `delta` is float32 `dumo`, 0 where it is not finite or where the pixel
    keeps its optimal value. `jumps` says what happens on JUMP_DET pixels:
    'clip' (default) keeps the uniform value unless |dumo| > nsigma x
    sqrt(err^2 + (frac x signal)^2), 'keep' keeps every one (cosmic rays
    included), 'data' takes the optimal value on all of them. `signal` is
    the background-subtracted data (default: data minus its median; < 0
    counts as 0). `jump` and `replaced` are boolean pixel maps. Units are
    those of `data` (scale dumo like data before calling).
    """
    if jumps not in JUMP_MODES:
        raise ValueError(f'jumps must be one of {JUMP_MODES}, not {jumps!r}')
    delta = np.asarray(dumo, dtype=np.float32).copy()
    delta[~np.isfinite(delta)] = 0.0
    if dq is None:
        jump = np.zeros(delta.shape, bool)
    else:
        jump = (np.asarray(dq) & DQ_JUMP_DET) != 0
    if jumps == 'keep':
        replaced = np.zeros(delta.shape, bool)
    elif jumps == 'data' or err is None:
        replaced = jump.copy()
    else:
        if signal is None:
            signal = data - np.nanmedian(data)
        with np.errstate(invalid='ignore'):
            e = np.asarray(err, dtype=np.float32)
            noise = np.hypot(e, frac * np.maximum(np.nan_to_num(signal), 0.0))
            # No usable err: nothing to compare against, take the optimal value.
            replaced = jump & ~(np.abs(delta) <= nsigma * np.where(e > 0, noise, np.nan))
    delta[replaced] = 0.0
    return delta, jump, replaced


def summary(data, delta, jump, replaced, good=None):
    """Pixel counts and the dumo level for the per-SCA summary."""
    good = np.isfinite(data) if good is None else good
    out = {'dumo_n_jump': int((jump & good).sum()),
           'dumo_n_replaced': int((replaced & good).sum())}
    clean = good & ~jump
    out['dumo_median_clean'] = float(np.median(delta[clean])) if clean.any() else float('nan')
    return out


def count_in_apertures(mask, x, y, r):
    """Pixels of `mask` whose centres lie within r of each (x, y)."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    n = len(x)
    out = np.zeros(n, int)
    if n == 0:
        return out
    ny, nx = mask.shape
    k = np.arange(-int(np.ceil(r)), int(np.ceil(r)) + 1)
    oy, ox = (a.ravel() for a in np.meshgrid(k, k, indexing='ij'))
    ok = np.isfinite(x) & np.isfinite(y)
    xi = np.round(np.where(ok, x, 0)).astype(int)
    yi = np.round(np.where(ok, y, 0)).astype(int)
    for s in range(0, n, 50_000):
        sl = slice(s, s + 50_000)
        px, py = xi[sl, None] + ox[None, :], yi[sl, None] + oy[None, :]
        inside = np.hypot(px - x[sl, None], py - y[sl, None]) <= r
        on = (px >= 0) & (px < nx) & (py >= 0) & (py < ny)
        hit = np.where(on, mask[np.clip(py, 0, ny - 1), np.clip(px, 0, nx - 1)], False)
        out[sl] = (hit & inside).sum(1)
    out[~ok] = 0
    return out
