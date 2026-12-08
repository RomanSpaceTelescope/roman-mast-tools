#!/usr/bin/env python
"""Grating spectra in the wings of saturated stars (issue #167).

Saturated WFI stars show two faint, radial streaks that are not in the
expected PSF: one at about 1 o'clock (60° counter-clockwise from the
detector +x axis) and one at about 3 o'clock (0°), each with a mirror image
on the other side of the star (240°, 180°). Each sits about half way between
two diffraction spikes. They behave like the ±1 orders of a weak sinusoidal
grating (e.g. a periodic ripple on one of the mirrors): the distance from
the star grows with wavelength, r = k λ, so in each filter the streak is a
small spectrum of the star whose radial extent follows the filter band.

This tool finds every saturated star in the L2 SCA files it is given, and
for each star and each of the four arms (A1 60°, A2 240°, B1 0°, B2 180°;
`--angles` to change) extracts the 1-D radial profile along the arm: flux in
a strip ±`--width` px across the arm minus the median of two side strips
(`--bg-in`…`--bg-out` px on either side), per radial pixel. Profiles are
divided by the star's halo level (median of the annulus 20-30 px per µm of
the filter pivot, sky subtracted), so stars of different brightness can be
combined: one SCA average per arm and per feature (both arms pooled), an
inverse-variance weighted mean clipped at 4σ around the median. The radius
scale k (px/µm) comes from the red edge of each feature: the radius where
the all-SCA profile falls to half its in-band level, divided by the band's
red half-maximum wavelength (bootstrap error over stars); the weighted mean
over filters sets the λ = r / k axis of the plots. The arm angles are also
measured on each SCA's stacked image (reported, not used).

    # 1043 EP3 pass 1, exposure 2 of every filter, straight from MAST
    roman-psf-grating --program 1043 --execution-plan 3 --pass 1 --exposure 2 \\
        --out-dir grating_1043

    # Local L2 files (e.g. downloaded by roman-asdf), a few SCAs
    roman-psf-grating --l2-dir /data/roman/01043/l2 --program 1043 \\
        --exposure 2 --scas 1,10 --out-dir grating_test

    # Redo the combination and plots from a finished run (no data read)
    roman-psf-grating --replot grating_1043

Outputs in --out-dir:
    grating_stars.csv          one row per star: position, saturated pixels,
                               halo level, per-arm coverage / in-band
                               strength / SNR (sum over the feature's edges), flags
    grating_sca_summary.csv    one row per filter x SCA: stars found / used /
                               detected (SNR >= 3), arm angles measured on
                               the stack, feature strength, edges, k
    grating_sca_spectra.csv    SCA-averaged profiles per filter, SCA, arm
                               (A1, A2, B1, B2) and feature (A, B): r, λ,
                               weighted mean, error, median, number of stars
    grating_dispersion.csv     edges (px) and k (px/µm) per feature and filter
    spectra_{FILTER}.npz       every star's profiles (for --replot)
    grating_mosaic_{FILTER}.png   18 SCA panels in focal-plane layout: each
                               star's spectrum (thin) + the SCA average
    sca/grating_{FILTER}_sca{NN}.png   one SCA: stacked residual image with
                               the arms marked + each arm's spectra
    stars/grating_{FILTER}_sca{NN}_stars.png   the brightest stars one by
                               one (stamp + spectrum)
    grating_all_filters.png    all-SCA average per filter vs wavelength,
                               raw and divided by the filter throughput
    grating_dispersion.png     feature edges (px) vs band edges (µm), profiles
    grating_stats.png          stars found / used / detected per SCA

Saturated stars = connected groups of >= `--min-sat` SATURATED pixels.
Their centre is refined by point symmetry of the unsaturated wings. Pixels
with a bad DQ bit (roman_fits.STACK_BAD_BITS or SATURATED) and pixels near
another saturated star are not used. A star's arm is used when at least half
of its in-band radii are covered; bins far off the SCA average (other stars,
spikes of neighbours) are dropped before the final average.
"""

import argparse
import csv
import functools
import json
import types
import os
import re
import sys
import threading
from concurrent.futures import ThreadPoolExecutor, as_completed

import numpy as np

import roman_cmdlog

# Arms: name -> nominal angle (deg, counter-clockwise from detector +x, y up).
# A = "1 o'clock" feature and its mirror, B = "3 o'clock" feature and mirror.
ARMS = {'A1': 60.0, 'A2': 240.0, 'B1': 0.0, 'B2': 180.0}
FEATURES = {'A': ('A1', 'A2'), 'B': ('B1', 'B2')}
FEATURE_COLORS = {'A': '#e8743b', 'B': '#3b8fe8'}
BG_BOX = 20                 # px: length of the end-of-spectrum background box (bg_mode 'box')
K_DEFAULT = 375.0           # px per µm, starting guess for feature A (1028 EP14 P17 F129 edges)
K_DEFAULT_B = 592.0         # same for feature B (1028 F129: centre at r = 763 px)
R_RANGE = (0.4, 1.35)       # extracted radii: these x k x the band edges
R_LIMITS = (12, 1500)       # never inside / beyond these radii (px)
NORM_ANNULUS = (20.0, 30.0)  # halo annulus, px per µm of pivot wavelength
SATURATED = 2
SATELLITE_RATIO = 20        # a saturated group this many times smaller, within 3 r_sat + 10 px
                            # of a bigger one, belongs to it (find_saturated)
N_SCA = 18
ANGLE_SEARCH = 4.0          # ± deg searched around each arm in the stacked image
ANGLE_STEP = 0.25
CLIP_SIGMA = 4.0
STAR_PLOTS = 24             # stars per SCA in the stars/ pages
CHECK_PLOTS = 2            # strip-check pages per SCA file (check/)
STAMP_HALF = 300            # stacked-image half size (px) in the SCA pages

_NAME_RE = re.compile(r'r?(\d{19})_(\d{4})_wfi(\d{2})_(\w+?)(?:_cal)?(?:\.asdf)?$')
_MISSIONS_LOCK = threading.Lock()


def _log(msg):
    print(f'[psf_grating] {msg}', file=sys.stderr, flush=True)


def _bad_bits():
    from roman_fits import STACK_BAD_BITS
    return int(STACK_BAD_BITS) | SATURATED


# ---------------------------------------------------------------------------
# Filter bands
# ---------------------------------------------------------------------------

_trapz = getattr(np, 'trapezoid', None) or getattr(np, 'trapz')


@functools.lru_cache(maxsize=None)
def band(filt):
    """(lam_lo, lam_hi, pivot) in µm: half-maximum edges and pivot of the
    WFI system throughput (roman_ice's embedded stpsf WFI01 table)."""
    from roman_ice import throughput
    lam, s = throughput(filt)
    half = s >= 0.5 * s.max()
    idx = np.flatnonzero(half)
    lo, hi = lam[idx[0]], lam[idx[-1]]
    on = s > 0
    piv = float(np.sqrt(_trapz(s[on] * lam[on], lam[on])
                        / _trapz(s[on] / lam[on], lam[on])))
    return float(lo), float(hi), piv


def r_grid(filt, k=K_DEFAULT, r_max=None, r_min=None, k_out=None, r_min_frac=None):
    """Radii (px, 1-px steps) extracted for a filter: R_RANGE around the band
    at the starting k (k_out for the outer end: the larger feature k), inside
    R_LIMITS; r_max (px) extends the outer end, r_min (px) sets the inner one,
    r_min_frac replaces R_RANGE[0] (inner end = r_min_frac x k x the blue edge,
    so it scales with the filter)."""
    lo, hi, _ = band(filt)
    r0 = max(R_LIMITS[0], int(np.floor((r_min_frac or R_RANGE[0]) * k * lo)))
    r1 = int(np.ceil(R_RANGE[1] * (k_out or k) * hi))
    r1 = min(max(R_LIMITS[1], int(r_max or 0)), max(r1, int(r_max or 0)))
    if r_min:
        r0 = max(R_LIMITS[0], int(r_min))
    return np.arange(r0, r1 + 1, dtype=float)


def in_band(r, filt, k):
    lo, hi, _ = band(filt)
    return (r >= k * lo) & (r <= k * hi)


# ---------------------------------------------------------------------------
# Stars
# ---------------------------------------------------------------------------

def find_saturated(dq, min_sat=4):
    """Saturated stars: 8-connected groups of >= min_sat SATURATED pixels.
    Returns a list of (y, x, n_sat) sorted by n_sat, largest first."""
    from scipy import ndimage
    sat = (dq & SATURATED) > 0
    lab, n = ndimage.label(sat, structure=np.ones((3, 3), bool))
    if n == 0:
        return []
    sizes = np.bincount(lab.ravel())[1:]
    keep = np.flatnonzero(sizes >= min_sat) + 1
    if keep.size == 0:
        return []
    cms = ndimage.center_of_mass(sat, lab, keep)
    out = sorted(((float(y), float(x), int(sizes[i - 1])) for (y, x), i in zip(cms, keep)),
                 key=lambda t: -t[2])
    # saturated pieces of a much brighter star's inner PSF (rings, spike
    # roots; 1055 F087: 8 groups of 6-26 px at ~30 px from a 1450 px core)
    # are part of that star: not stars of their own, and not masked
    kept = []
    for y, x, n in out:
        if not any(nb >= SATELLITE_RATIO * n
                   and np.hypot(y - yb, x - xb) < 3 * np.sqrt(nb / np.pi) + 10
                   for yb, xb, nb in kept):
            kept.append((y, x, n))
    return kept


def refine_center(img, good, y, x, r_in, r_out=None, max_shift=2.0):
    """Centre from point symmetry of the wings: minimise the squared
    difference between I(c + v) and I(c − v) over an annulus r_in..r_out
    (unsaturated pixels only, log intensity so the bright inner wings don't
    dominate). Falls back to (y, x) when it does not converge."""
    from scipy import ndimage, optimize
    r_out = r_out or r_in + 15
    g = np.mgrid[-r_out:r_out + 1, -r_out:r_out + 1].reshape(2, -1).astype(float)
    rr = np.hypot(*g)
    g = g[:, (rr >= r_in) & (rr <= r_out)]

    def sample(cy, cx, sgn):
        pts = np.array([cy + sgn * g[0], cx + sgn * g[1]])
        v = ndimage.map_coordinates(img, pts, order=1, mode='constant', cval=np.nan)
        w = ndimage.map_coordinates(good, pts, order=1, mode='constant', cval=0.0)
        return v, w

    def cost(p):
        a, wa = sample(y + p[0], x + p[1], 1)
        b, wb = sample(y + p[0], x + p[1], -1)
        ok = (wa > 0.99) & (wb > 0.99) & (a > 0) & (b > 0)
        if ok.sum() < 20:
            return 1e9
        d = np.log(a[ok]) - np.log(b[ok])
        return float(np.mean(d * d))

    try:
        res = optimize.minimize(cost, [0.0, 0.0], method='Nelder-Mead',
                                options={'xatol': 0.02, 'fatol': 1e-6, 'maxiter': 200})
        dy, dx = res.x
        if res.fun < 1e8 and abs(dy) <= max_shift and abs(dx) <= max_shift:
            return y + dy, x + dx, True
    except Exception:       # noqa: BLE001 — a failed fit keeps the blob centroid
        pass
    return y, x, False


SPIKE_CENTER_MIN = 200       # saturated px from which the centre comes from the spikes
N_SPIKES = 12


def spike_center(img, good, y, x, r_sat, n_spikes=N_SPIKES, max_shift=10.0):
    """Centre of a bright star from its diffraction spikes: the n_spikes
    brightest azimuthal peaks at r_sat + 30 ... r_sat + 400 px, each fitted
    as a line (centroid across it vs r, angle refined twice), then the
    point closest to all the lines (least squares). The saturated core can
    be lopsided by several px (1055 F087, n_sat 1450: 0.85 px; 1083 F106,
    40k px: ~3-5 px), and a 1-5 px strip only works around the true PSF
    centre. Returns (y, x, rms of the line offsets, n lines) or None."""
    from scipy.signal import find_peaks
    from scipy import ndimage
    rr = np.arange(r_sat + 30, r_sat + 400, 1.0)
    phis = np.arange(0.0, 360.0, 0.2)
    ph = np.radians(phis)
    X = x + rr[None, :] * np.cos(ph)[:, None]
    Y = y + rr[None, :] * np.sin(ph)[:, None]
    pts = np.array([Y.ravel(), X.ravel()])
    v = ndimage.map_coordinates(img, pts, order=1, mode='constant', cval=0.0)
    w = ndimage.map_coordinates(good, pts, order=1, mode='constant', cval=0.0)
    v = np.where(w > 0.999, v, np.nan).reshape(X.shape)
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        prof = np.nanmedian(v, axis=1)
    if np.isfinite(prof).mean() < 0.7:
        return None
    prof = np.nan_to_num(prof, nan=np.nanmedian(prof))
    base = ndimage.median_filter(prof, 51, mode='wrap')
    pk, pr = find_peaks(prof - base, distance=25, prominence=0)
    if pk.size < n_spikes // 2:
        return None
    angles = phis[pk[np.argsort(pr['prominences'])[::-1][:n_spikes]]]
    d = np.arange(-4.0, 4.01, 0.25)
    lines = []
    for phi in angles:
        off = np.nan
        for _ in range(2):
            vv = sample_arm(img, good, y, x, phi, rr, d)
            cen = np.full(rr.size, np.nan)
            for j, row in enumerate(vv):
                if np.isfinite(row).mean() < 0.8:
                    continue
                k = int(np.nanargmax(row))
                m = (np.abs(d - d[k]) <= 1.5) & np.isfinite(row)
                wt = np.clip(row[m] - np.nanmin(row), 0, None)
                if wt.sum() > 0:
                    cen[j] = (wt * d[m]).sum() / wt.sum()
            ok = np.isfinite(cen)
            if ok.sum() < 20:
                off = np.nan
                break
            pfit = np.polyfit(rr[ok], cen[ok], 1)
            phi, off = phi + np.degrees(np.arctan(pfit[0])), np.polyval(pfit, 0.0)
        if np.isfinite(off):
            lines.append((phi, off))
    if len(lines) < 6:
        return None
    M = np.array([[-np.sin(np.radians(a)), np.cos(np.radians(a))] for a, _ in lines])
    b = np.array([o for _, o in lines])
    sol, *_ = np.linalg.lstsq(M, b, rcond=None)
    rms = float(np.std(b - M @ sol))
    if np.hypot(*sol) > max_shift:
        return None
    return y + sol[1], x + sol[0], rms, len(lines)


def halo_level(img, good, y, x, r1, r2, sky):
    """Median of the good pixels in the annulus r1..r2 around (y, x), sky
    subtracted."""
    R = int(np.ceil(r2)) + 1
    y0, x0 = int(round(y)), int(round(x))
    H, W = img.shape
    ys = slice(max(0, y0 - R), min(H, y0 + R + 1))
    xs = slice(max(0, x0 - R), min(W, x0 + R + 1))
    sub, gsub = img[ys, xs], good[ys, xs]
    yy, xx = np.mgrid[ys, xs]
    rr = np.hypot(yy - y, xx - x)
    m = (rr >= r1) & (rr <= r2) & (gsub > 0)
    if m.sum() < 20:
        return np.nan
    return float(np.median(sub[m]) - sky)


def sample_arm(img, good, y, x, phi_deg, r, d):
    """Values on the (r, d) grid along an arm: r along the arm, d across it
    (both px). Bilinear, NaN where any of the four neighbours is bad."""
    from scipy import ndimage
    ph = np.radians(phi_deg)
    ux, uy = np.cos(ph), np.sin(ph)
    R, D = np.meshgrid(r, d, indexing='ij')
    X = x + R * ux - D * uy
    Y = y + R * uy + D * ux
    pts = np.array([Y.ravel(), X.ravel()])
    v = ndimage.map_coordinates(img, pts, order=1, mode='constant', cval=0.0)
    w = ndimage.map_coordinates(good, pts, order=1, mode='constant', cval=0.0)
    v = np.where(w > 0.999, v, np.nan).reshape(R.shape)
    return v


def ring_profile(img, good, y, x, r, step=1.0):
    """(median, robust sigma, n valid) per radius over the full circle around
    the star, sampled every `step` deg (bilinear, bad pixels out): the halo +
    sky under the arms. Spikes and streaks are a small fraction of a ring,
    so the median ignores them."""
    from scipy import ndimage
    import warnings
    ph = np.radians(np.arange(0.0, 360.0, step))
    X = x + r[:, None] * np.cos(ph)[None, :]
    Y = y + r[:, None] * np.sin(ph)[None, :]
    pts = np.array([Y.ravel(), X.ravel()])
    v = ndimage.map_coordinates(img, pts, order=1, mode='constant', cval=0.0)
    w = ndimage.map_coordinates(good, pts, order=1, mode='constant', cval=0.0)
    v = np.where(w > 0.999, v, np.nan).reshape(X.shape)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        med = np.nanmedian(v, axis=1)
        sig = np.nanmedian(np.abs(v - med[:, None]), axis=1) * 1.4826
    return med, sig, np.isfinite(v).sum(axis=1)


def extract_arm(img, good, y, x, phi, r, width=4, bg_in=5, bg_out=9,
                bg_mode='ring', bg_box=BG_BOX, ring=None):
    """(flux, err, frac) per radius: strip |d| <= width summed, minus a
    background times the strip width; frac = covered fraction of the strip.

    bg_mode 'box': one level per arm = the mean of the strip itself over the
    last `bg_box` radii (beyond the feature, a clean stretch with no
    neighbouring spikes at that distance); the noise is the strip's pixel
    scatter (MAD) in that box.
    bg_mode 'ring': per radius, the median of the whole circle around the
    star (`ring` = ring_profile(...), computed once per star); noise from
    the ring's scatter.
    bg_mode 'side': per radius, the median of the side strips bg_in <=
    |d| <= bg_out; noise from the side strips' scatter."""
    import warnings
    d = np.arange(-bg_out, bg_out + 1, dtype=float)
    v = sample_arm(img, good, y, x, phi, r, d)
    on = np.abs(d) <= width
    bgm = (np.abs(d) >= bg_in) & (np.abs(d) <= bg_out)
    n_on = on.sum()
    von, vbg = v[:, on], v[:, bgm]
    frac = np.isfinite(von).mean(axis=1)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        if bg_mode == 'ring':
            if ring is None:
                ring = ring_profile(img, good, y, x, r)
            bg, mad, nring = ring
            flux = (np.nanmean(von, axis=1) - bg) * n_on
            sig = _running_nanmedian(mad, 9)
            err = sig * np.sqrt(n_on + n_on ** 2 * (np.pi / 2) / np.maximum(nring, 1))
            nphi = 360
            bad = (frac < 0.6) | (nring < 0.5 * nphi)
        elif bg_mode == 'box':
            box = von[-bg_box:]
            fin = np.isfinite(box)
            ok = fin.mean() >= 0.6
            bg = np.nanmean(box) if ok else np.nan
            sig = (np.nanmedian(np.abs(box - np.nanmedian(box))) * 1.4826
                   if ok else np.nan)
            nbox = max(int(fin.sum()), 1)
            flux = (np.nanmean(von, axis=1) - bg) * n_on
            err = np.full(r.size, sig * np.sqrt(n_on + n_on ** 2 / nbox))
            bad = frac < 0.6
        else:
            nbg = np.isfinite(vbg).sum(axis=1)
            bg = np.nanmedian(vbg, axis=1)
            mad = np.nanmedian(np.abs(vbg - bg[:, None]), axis=1) * 1.4826
            flux = (np.nanmean(von, axis=1) - bg) * n_on
            # pixel noise: running median of the per-radius scatter (9 radii)
            sig = _running_nanmedian(mad, 9)
            err = sig * np.sqrt(n_on + n_on ** 2 * (np.pi / 2) / np.maximum(nbg, 1))
            bad = (frac < 0.6) | (nbg < 6)
    flux[bad] = np.nan
    err[bad] = np.nan
    return flux, err, frac


HALO_FIT_MARGIN = 0.1        # out-of-band radii for --halo-term: beyond (1 + this) k λ_red
                             # (and inside (1 - this) k λ_blue for 'outside')


def subtract_halo_term(flux, err, r, halo_shape, filt, k, mode, clip=3.0, iters=5):
    """flux - alpha * halo_shape, alpha fitted (inverse-variance, clipped) on
    radii outside the filter band: beyond the red edge ('red') or on both
    sides ('outside'). Light left by the background that follows the halo
    (the arms sit between the spikes, where the PSF is not round) scales
    like the halo; grating light from in-band wavelengths does not reach
    those radii. Returns (flux, alpha, alpha_err)."""
    lo, hi, _ = band(filt)
    m = r > (1 + HALO_FIT_MARGIN) * k * hi
    if mode == 'outside':
        m |= r < (1 - HALO_FIT_MARGIN) * k * lo
    m &= np.isfinite(flux) & np.isfinite(err) & (err > 0) & np.isfinite(halo_shape)
    if m.sum() < 5:
        return flux, np.nan, np.nan
    f, e, h = flux[m], err[m], halo_shape[m]
    keep = np.ones(f.size, bool)
    for _ in range(iters):
        wgt = 1.0 / e[keep] ** 2
        den = np.sum(wgt * h[keep] ** 2)
        if den <= 0:
            return flux, np.nan, np.nan
        alpha = np.sum(wgt * f[keep] * h[keep]) / den
        new = np.abs(f - alpha * h) < clip * e
        if new.sum() < 5 or (new == keep).all():
            break
        keep = new
    return flux - alpha * halo_shape, float(alpha), float(1.0 / np.sqrt(den))


def _running_nanmedian(a, n):
    import warnings
    pad = n // 2
    ap = np.pad(a, pad, mode='edge')
    win = np.lib.stride_tricks.sliding_window_view(ap, n)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        return np.nanmedian(win, axis=1)


def star_box(img, good, stars, i, yc, xc, r_max):
    """(ya, xa, sub image, good mask) of the box around star i, with the
    discs around the other saturated stars zeroed in the mask (radius
    2.5 sqrt(n_sat) + 6 px)."""
    R = int(r_max) + 12
    H, W = good.shape
    ya, yb = max(0, int(yc) - R), min(H, int(yc) + R + 1)
    xa, xb = max(0, int(xc) - R), min(W, int(xc) + R + 1)
    g = good[ya:yb, xa:xb].copy()
    for j, (yj, xj, nj) in enumerate(stars):
        if j == i:
            continue
        rm = 2.5 * np.sqrt(nj) + 6
        cy, cx = yj - ya, xj - xa
        y1, y2 = max(0, int(cy - rm)), min(g.shape[0], int(cy + rm) + 2)
        x1, x2 = max(0, int(cx - rm)), min(g.shape[1], int(cx + rm) + 2)
        if y1 >= y2 or x1 >= x2:
            continue
        yy, xx = np.mgrid[y1:y2, x1:x2]
        g[y1:y2, x1:x2][np.hypot(yy - cy, xx - cx) <= rm] = 0.0
    return ya, xa, img[ya:yb, xa:xb], g


# ---------------------------------------------------------------------------
# One SCA file
# ---------------------------------------------------------------------------

def measure_file(data, dq, *, filt, sca, label, cfg, star_png=None, check_png=None):
    """Everything for one SCA file. Returns a dict with the star table rows,
    the per-star profiles (n_star, n_arm, n_r), the arm angles and the
    stacked residual image. `star_png`: path of the stars page to draw
    (brightest cfg['star_plots'] stars), or None. `check_png`: path pattern
    with {star} for the strip-check pages (cfg['check_plots'] stars spread
    over the brightness ranking of the brightest quarter (≥ 10) of the stars
    with all four arms covered)."""
    import warnings
    k = cfg['k']
    kf = {feat: start_k(cfg, feat) for feat in FEATURES}
    r = r_grid(filt, min(kf.values()), cfg.get('r_max'), cfg.get('r_min'), max(kf.values()),
               cfg.get('r_min_frac'))
    lo, hi, piv = band(filt)
    good = (np.isfinite(data) & ((dq & cfg['bad_bits']) == 0)).astype(np.float32)
    img = np.where(good > 0, data, 0.0).astype(np.float32)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        sky = float(np.median(img[::4, ::4][good[::4, ::4] > 0]))
    blobs = find_saturated(dq, cfg['min_sat'])
    norm_r1, norm_r2 = NORM_ANNULUS[0] * piv, NORM_ANNULUS[1] * piv
    ib = in_band(r, filt, k)
    ibf = {feat: in_band(r, filt, kf[feat]) for feat in FEATURES}
    rmax = r[-1] + cfg['bg_out'] + 2
    # 1. centres and halo levels
    rows, cen = [], []
    stars = list(blobs)
    for i, (y, x, nsat) in enumerate(blobs):
        r_sat = np.sqrt(nsat / np.pi)
        flags = []
        yc, xc, ok = refine_center(img, good, y, x, r_in=r_sat + 3)
        if not ok:
            flags.append('center_blob')
        sc = None
        if cfg.get('spike_center_min', SPIKE_CENTER_MIN) and nsat >= cfg.get('spike_center_min',
                                                                           SPIKE_CENTER_MIN):
            for _ in range(2):      # once more around the new centre
                s_ = spike_center(img, good, yc, xc, r_sat)
                if s_ is None or s_[2] > 1.5:
                    break
                sc = (s_[0] - yc, s_[1] - xc, s_[2], s_[3])
                yc, xc = s_[0], s_[1]
            flags.append('spike_center' if sc else 'spike_center_failed')
        stars[i] = (yc, xc, nsat)
        r1 = max(norm_r1, r_sat + 3)
        if r1 > norm_r1:
            flags.append('norm_shifted')
        halo = halo_level(img, good, yc, xc, r1, r1 + (norm_r2 - norm_r1), sky)
        if not np.isfinite(halo) or halo <= 0:
            flags.append('no_halo')
        rows.append({'label': label, 'filter': filt, 'sca': sca, 'star': i,
                     'x': round(xc, 2), 'y': round(yc, 2), 'x_blob': round(x, 2),
                     'y_blob': round(y, 2), 'n_sat': nsat, 'r_sat': round(r_sat, 2),
                     'halo': halo, 'sky': sky, 'flags': flags,
                     'spike_rms': round(sc[2], 3) if sc else np.nan,
                     'spike_lines': sc[3] if sc else 0})
        cen.append((yc, xc, halo))
    order = [i for i in np.argsort([-(c[2] if np.isfinite(c[2]) else -1) for c in cen])
             if 'no_halo' not in rows[i]['flags']]
    angles = {arm: float(cfg.get('angles', ARMS).get(arm, phi)) for arm, phi in ARMS.items()}
    stack = stack_image(img, good, cen, rows, sky)
    angle_snr = {}
    per_sca = (cfg.get('angles_by_sca') or {}).get(str(sca))
    if per_sca:                 # --angles-file: this SCA's all-filter angles
        angles.update({arm: float(per_sca[arm]) for arm in ARMS})
    elif cfg.get('fit_angles', True) and stack is not None:
        # best-fit angle of each feature on this SCA's stacked residual image
        # (symmetrised: A2 = A1 + 180°; nominal / --angles kept when the peak
        # is < 5 sigma)
        zsym = _symmetrised(stack['image'])
        for feat, (a1, a2) in FEATURES.items():
            fit, snr = stack_angle(zsym, angles[a1], *edge_range(filt, kf[feat]))
            angle_snr[a1] = angle_snr[a2] = snr
            if np.isfinite(fit):
                angles[a2] = angles[a2] + (fit - angles[a1])
                angles[a1] = float(fit)
    # 2. profiles
    # 3. profiles
    flux = np.full((len(blobs), len(ARMS), r.size), np.nan, np.float32)
    err = np.full_like(flux, np.nan)
    stamps = {}
    want_stamp = set(order[:cfg.get('star_plots', 0)]) if star_png else set()
    for i, (yc, xc, halo) in enumerate(cen):
        ya, xa, sub, g = star_box(img, good, stars, i, yc, xc, rmax)
        cov = []
        ring = (ring_profile(sub, g, yc - ya, xc - xa, r)
                if cfg.get('bg_mode', 'box') == 'ring' or cfg.get('halo_term', 'none') != 'none'
                else None)
        for a, arm in enumerate(ARMS):
            f, e, _ = extract_arm(sub, g, yc - ya, xc - xa, angles[arm], r,
                                  cfg['width'], cfg['bg_in'], cfg['bg_out'],
                                  cfg.get('bg_mode', 'box'), cfg.get('bg_box', BG_BOX), ring)
            if cfg.get('halo_term', 'none') != 'none':
                # halo shape per radius = ring median - sky, times the strip width
                hshape = (ring[0] - sky) * (2 * cfg['width'] + 1)
                f, al, al_e = subtract_halo_term(f, e, r, hshape, filt, kf[arm[0]], cfg['halo_term'])
                rows[i][f'halo_alpha_{arm}'] = round(al, 5) if np.isfinite(al) else np.nan
                rows[i][f'halo_alpha_err_{arm}'] = round(al_e, 5) if np.isfinite(al_e) else np.nan
            flux[i, a], err[i, a] = f, e
            fb = ibf[arm[0]]
            c = float(np.isfinite(f[fb]).mean()) if fb.any() else 0.0
            rows[i][f'cov_{arm}'] = round(c, 3)
            cov.append(c)
        if max(cov) < 0.5:
            rows[i]['flags'].append('no_arm')
        if i in want_stamp:
            stamps[i] = _star_stamp(img, good, yc, xc, sky, halo, int(r[-1]) + 4)
    for rw in rows:
        rw['flags'] = ';'.join(rw['flags'])
    out = {'filter': filt, 'sca': sca, 'label': label, 'r': r, 'sky': sky,
           'band': (lo, hi, piv), 'rows': rows, 'flux': flux, 'err': err,
           'angles': angles, 'angle_snr': angle_snr,
           'stack': stack}
    picks = []
    for xy in (cfg.get('check_at') or []) if check_png else []:
        dist = [np.hypot(c[1] - xy[0], c[0] - xy[1]) for c in cen]
        if dist and min(dist) < 30:          # the saturated star nearest the position
            picks.append(int(np.argmin(dist)))
    if check_png and cfg.get('check_plots', 0) > 0:
        full = [i for i in order if 'no_arm' not in rows[i]['flags']
                and min(rows[i].get(f'cov_{a}', 0) for a in ARMS) > 0.8]
        full = full[:max(10, len(full) // 4)]   # fainter halos: the page is all noise
        n = min(cfg['check_plots'], len(full))
        picks += ([full[int(j)] for j in np.unique(np.linspace(0, len(full) - 1, n).round())]
                  if n else [])
    for i in dict.fromkeys(picks):
        try:
            plot_strip_check(check_png.format(star=i), img, good, stars, i, sky,
                             out, cfg, ib)
        except Exception as e:      # noqa: BLE001
            _log(f'check plot star {i}: {type(e).__name__}: {e}')
    if star_png and stamps:
        try:
            plot_star_page(star_png, out, [i for i in order if i in stamps], stamps, kf)
        except Exception as e:      # noqa: BLE001 — a plot must not lose the data
            _log(f'{star_png}: {type(e).__name__}: {e}')
    return out


def _star_stamp(img, good, yc, xc, sky, halo, half):
    """Halo-normalised stamp, bad pixels NaN, 2x2 binned (float16)."""
    H, W = img.shape
    y0, x0 = int(round(yc)), int(round(xc))
    st = np.full((2 * half + 2, 2 * half + 2), np.nan, np.float32)
    ya, yb = max(0, y0 - half), min(H, y0 + half + 2)
    xa, xb = max(0, x0 - half), min(W, x0 + half + 2)
    st[ya - (y0 - half):yb - (y0 - half), xa - (x0 - half):xb - (x0 - half)] = \
        np.where(good[ya:yb, xa:xb] > 0, img[ya:yb, xa:xb] - sky, np.nan) / halo
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        b = np.nanmean(st.reshape(half + 1, 2, half + 1, 2), axis=(1, 3))
    return b.astype(np.float16), (yc - (y0 - half), xc - (x0 - half))


def stack_image(img, good, cen, rows, sky, n=40, half=STAMP_HALF):
    """Median of the halo-normalised stamps of the n brightest stars with a
    halo, minus a clipped mean per ring (so spikes and the grating arms stand
    out), divided by the ring scatter."""
    import warnings
    order = np.argsort([-(c[2] if np.isfinite(c[2]) and c[2] > 0 else -1) for c in cen])
    stamps = []
    H, W = img.shape
    for i in order:
        yc, xc, halo = cen[i]
        if len(stamps) >= n or not np.isfinite(halo) or halo <= 0:
            break
        y0, x0 = int(round(yc)), int(round(xc))
        st = np.full((2 * half + 1, 2 * half + 1), np.nan, np.float32)
        ya, yb = max(0, y0 - half), min(H, y0 + half + 1)
        xa, xb = max(0, x0 - half), min(W, x0 + half + 1)
        cut = np.where(good[ya:yb, xa:xb] > 0, img[ya:yb, xa:xb] - sky, np.nan)
        st[ya - (y0 - half):yb - (y0 - half), xa - (x0 - half):xb - (x0 - half)] = cut / halo
        stamps.append(st)
    if not stamps:
        return None
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        med = np.nanmedian(np.array(stamps), axis=0)
    z = _ring_residual(med)
    return {'image': z.astype(np.float32), 'n': len(stamps)}


# ---------------------------------------------------------------------------
# Reading
# ---------------------------------------------------------------------------

def read_arrays(missions, filename, retries=2):
    """(data float32, dq uint32, filter) of one L2 file; only the data and dq
    blocks are fetched (MAST URLs expire after 60 s)."""
    import time
    last = None
    for attempt in range(retries + 1):
        try:
            af = missions.read_product(filename)
            try:
                r = af.tree['roman']
                filt = str(r['meta']['instrument']['optical_element']).upper()
                data = np.array(r['data'], dtype=np.float32)
                dq = np.array(r['dq'], dtype=np.uint32)
            finally:
                af.close()
            return data, dq, filt
        except Exception as e:      # expired URL, dropped connection, 5xx
            last = e
            if attempt < retries:
                _log(f'{filename}: {type(e).__name__}: {e}; retrying')
                time.sleep(5.0 * (attempt + 1))
    raise RuntimeError(f'could not read {filename}: {last}')


def list_files(args):
    """[(filename, filter, sca, label)] from the shared list_data flags."""
    import roman_mast
    res = roman_mast.list_data_from_args(args)
    scas = parse_scas(args.scas)
    out = []
    for exp in res.exposures:
        filt = str(exp.optical_element or '').upper()
        if filt in ('DARK', '') or not filt.startswith('F'):
            continue
        if args.filters and filt not in args.filters:
            continue
        for sca, fn in zip(exp.scas, exp.filenames):
            if scas and sca not in scas:
                continue
            label = f'{exp.visit_id}_{exp.exposure:04d}_{filt.lower()}'
            out.append((fn, filt, int(sca), label))
    return res, out


def parse_scas(s):
    if not s:
        return None
    out = set()
    for part in str(s).split(','):
        part = part.strip()
        if '-' in part:
            a, b = part.split('-')
            out.update(range(int(a), int(b) + 1))
        elif part:
            out.add(int(part))
    return out


# ---------------------------------------------------------------------------
# Combining
# ---------------------------------------------------------------------------

def normalised(flux, err, rows):
    """Profiles and errors divided by each star's halo level."""
    halo = np.array([rw['halo'] for rw in rows], float)
    ok = np.isfinite(halo) & (halo > 0)
    h = np.where(ok, halo, np.nan)[:, None, None]
    return flux / h, err / h


def combine(nf, ne, use, clip=CLIP_SIGMA, iters=3):
    """Inverse-variance weighted mean over stars (axis 0), clipped at `clip`
    times max(error, star-to-star scatter) around the median. nf, ne:
    (n_star, n_r); use: (n_star,) bool. Returns mean, err (x sqrt(chi2r)
    when > 1), median, n and the kept mask, per radius."""
    import warnings
    f = np.where(use[:, None], nf, np.nan)
    e = np.where(use[:, None], ne, np.nan)
    keep = np.isfinite(f) & np.isfinite(e) & (e > 0)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        for _ in range(iters):
            fk = np.where(keep, f, np.nan)
            med = np.nanmedian(fk, axis=0)
            scat = 1.4826 * np.nanmedian(np.abs(fk - med), axis=0)
            sig = np.maximum(np.where(keep, e, np.inf), np.where(np.isfinite(scat), scat, 0.0))
            new = keep & (np.abs(f - med) < clip * sig)
            if (new == keep).all():
                break
            keep = new
        w = np.where(keep, 1.0 / np.where(keep, e, 1.0) ** 2, 0.0)
        sw = w.sum(axis=0)
        mean = np.where(sw > 0, (w * np.where(keep, f, 0.0)).sum(axis=0)
                        / np.where(sw > 0, sw, 1.0), np.nan)
        med = np.nanmedian(np.where(keep, f, np.nan), axis=0)
        n = keep.sum(axis=0)
        chi2 = np.where(n > 1, (w * np.where(keep, f - mean, 0.0) ** 2).sum(axis=0)
                        / np.maximum(n - 1, 1), 1.0)
        err = np.where(sw > 0, 1.0 / np.sqrt(np.where(sw > 0, sw, 1.0)), np.nan) \
            * np.sqrt(np.maximum(chi2, 1.0))
    return mean, err, med, n, keep


# ---------------------------------------------------------------------------
# Dispersion
# ---------------------------------------------------------------------------

def _smooth(y, n=5):
    """NaN-aware running mean over n radii."""
    fin = np.isfinite(y)
    ker = np.ones(n)
    num = np.convolve(np.where(fin, y, 0.0), ker, mode='same')
    den = np.convolve(fin.astype(float), ker, mode='same')
    with np.errstate(all='ignore'):
        return np.where(den >= n / 2, num / den, np.nan)


EDGE_BASELINE_UM = (0.012, 0.035)   # µm outside the band's half-max edges: the 'local' zero level


def edges(r, prof, filt, k0, baseline='zero'):
    """(r_blue, r_red): radii where the smoothed profile falls to half its
    in-band median, walking inward and outward from its in-band maximum
    (linear interpolation; None when it never does or the median is <= 0).

    baseline='local': half-way between the in-band median and the level just
    outside each edge (median of the smoothed profile EDGE_BASELINE_UM × k0
    px outside that side's plain half-level edge) instead, so a
    pedestal left by the background (1028 F087 SCA 18 B: 0.24 / 0.12 of the
    in-band level) doesn't push the edges outward. Falls back to zero when
    that side has no finite profile."""
    p = _smooth(prof)
    ib = in_band(r, filt, k0) & np.isfinite(p)
    if ib.sum() < 5:
        return None, None
    plateau = np.median(p[ib])
    if not plateau > 0:
        return None, None
    if baseline == 'step':
        return _edges_step(r, prof, filt, k0)
    base = {-1: 0.0, 1: 0.0}
    if baseline == 'local':
        # windows anchored on the plain half-level edges, not on the band at k0:
        # a k0 a few % off (one k for every SCA) put the red window inside the band
        e0 = edges(r, prof, filt, k0)
        a, b = (k0 * v for v in EDGE_BASELINE_UM)
        for step, e in zip((-1, 1), e0):
            if e is None:
                continue
            sel = (r > e - b) & (r < e - a) if step < 0 else (r > e + a) & (r < e + b)
            v = p[sel & np.isfinite(p)]
            if v.size:
                base[step] = float(np.median(v))
    elif baseline != 'zero':
        raise ValueError(f'baseline must be zero, local or step, not {baseline!r}')
    i0 = np.flatnonzero(ib)[np.nanargmax(p[ib])]
    out = []
    for step in (-1, 1):
        half = 0.5 * (plateau + base[step])
        i = i0
        hit = None
        while 0 <= i + step < r.size:
            j = i + step
            if np.isfinite(p[j]) and p[j] < half:
                pi, pj = p[i], p[j]
                hit = float(r[i] + (r[j] - r[i]) * (pi - half) / (pi - pj)) \
                    if np.isfinite(pi) and pi != pj else float(r[j])
                break
            i = j
        out.append(hit)
    return out[0], out[1]


EDGE_STEP_HALF_UM = 0.040   # µm (× k0 px) either side of an edge for the step fit


def _edges_step(r, prof, filt, k0):
    """edges(baseline='step'): per side, fit an error-function step from a
    flat outside level to a sloped inside line, base + (p0 + p1·(r − e) −
    base)·Φ(±(r − e)/w), over ±EDGE_STEP_HALF_UM·k0 px around the 'local'
    edge; the edge is e, the step's 50 % point. A spectrum sloped across the
    band (1028 F087: 1.25 at the blue edge, 0.8 at the red) puts one half
    level low on the blue step and high on the red one, so both edges read
    bluer. Falls back to the 'local' edge when the fit fails or leaves the
    window."""
    from scipy.optimize import curve_fit
    from scipy.special import erf
    e0 = edges(r, prof, filt, k0, baseline='local')
    half = EDGE_STEP_HALF_UM * k0
    out = []
    for s, e in zip((1, -1), e0):
        if e is None:
            out.append(None)
            continue
        sel = np.isfinite(prof) & (np.abs(r - e) < half)
        x, y = r[sel], prof[sel]
        inner = y[s * (x - e) > 10]
        if x.size < 15 or inner.size < 5:
            out.append(e)
            continue

        def f(x, base, p0, p1, ee, w):
            return base + (p0 + p1 * (x - ee) - base) * 0.5 * (1 + erf(s * (x - ee) / (w * np.sqrt(2))))
        try:
            p, _ = curve_fit(f, x, y, p0=[0.0, float(np.median(inner)), 0.0, e, 2.0], maxfev=20000)
            ok = abs(p[3] - e) < 0.5 * half and 0.2 < abs(p[4]) < half
            out.append(float(p[3]) if ok else e)
        except (RuntimeError, ValueError):
            out.append(e)
    return out[0], out[1]


def dispersion(c, name, filt, k0, n_boot=30, sca=None, seed=1):
    """Red/blue half-level radii of an arm or feature's mean profile and
    k = r_red / λ_red (λ_red: the band's red half-maximum), with bootstrap
    errors over stars. Returns a dict."""
    lo, hi, piv = band(filt)
    mean, err, _, n = mean_profile(c, name, sca)
    rb, rr = edges(c['r'], mean, filt, k0)
    out = {'r_blue_px': rb, 'r_red_px': rr,
           'k_px_per_um': rr / hi if rr else None,
           'k_blue_px_per_um': rb / lo if rb else None}
    if not rr or n_boot <= 0:
        return out
    rng = np.random.default_rng(seed)
    m = np.flatnonzero(np.ones(c['sca'].size, bool) if sca is None else c['sca'] == sca)
    ai = _arms_idx(name)
    reds, blues = [], []
    for _ in range(n_boot):
        pick = rng.choice(m, m.size)
        f = np.concatenate([c['nf'][pick, a] for a in ai])
        e = np.concatenate([c['ne'][pick, a] for a in ai])
        u = np.concatenate([c['use'][pick, a] for a in ai])
        mb, *_ = combine(f, e, u, iters=1)
        b1, r1 = edges(c['r'], mb, filt, k0)
        if r1:
            reds.append(r1)
        if b1:
            blues.append(b1)
    if len(reds) > n_boot // 2:
        out['r_red_err'] = float(np.std(reds))
        out['k_err'] = float(np.std(reds) / hi)
    if len(blues) > n_boot // 2:
        out['r_blue_err'] = float(np.std(blues))
    return out


def start_k(cfg, feat):
    """Starting k (px/µm) of a feature: cfg['k'] for A, cfg['k_b'] for B
    (older parts without k_b: cfg['k'])."""
    return float(cfg.get('k_b') or cfg['k']) if feat == 'B' else float(cfg['k'])


def edge_range(filt, k):
    lo, hi, _ = band(filt)
    return k * lo, k * hi


def angle_profile(z, phi0, r0, r1, search=ANGLE_SEARCH, step=ANGLE_STEP):
    """(trials, S/N profile) of an arm in a stacked residual image z (σ
    units, star at the centre): the mean of z along the arm (r0..r1, ±1 px)
    at trial angles phi0 + trials, minus the median of the trials more than
    2.5° away, over their scatter; None when the arm is too short or leaves
    the stack."""
    from scipy import ndimage
    z = np.asarray(z, np.float32)
    H = z.shape[0] // 2
    r1 = min(r1, H - 2)
    if r1 <= r0 + 3:
        return None
    r = np.arange(r0, r1 + 1.0)
    trials = np.arange(-search, search + 1e-9, step)
    zz = np.where(np.isfinite(z), z, 0.0)
    ww = np.isfinite(z).astype(np.float32)
    prof = np.full(trials.size, np.nan)
    for i, dp in enumerate(trials):
        ph = np.radians(phi0 + dp)
        R, D = np.meshgrid(r, (-1.0, 0.0, 1.0), indexing='ij')
        X = H + R * np.cos(ph) - D * np.sin(ph)
        Y = H + R * np.sin(ph) + D * np.cos(ph)
        v = ndimage.map_coordinates(zz, [Y.ravel(), X.ravel()], order=1)
        w = ndimage.map_coordinates(ww, [Y.ravel(), X.ravel()], order=1)
        if w.sum() > 0.5 * w.size:
            prof[i] = v.sum() / w.sum()
    if not np.isfinite(prof).all():
        return None
    tail = np.abs(trials) >= 2.5
    base, noise = np.median(prof[tail]), np.std(prof[tail]) + 1e-9
    return trials, (prof - base) / noise


def profile_peak(phi0, trials, snr_prof, min_snr=5.0):
    """(angle, snr) at the peak of an S/N profile (parabolic sub-step);
    angle nan when the peak is < min_snr or on the search edge."""
    i = int(np.argmax(snr_prof))
    snr = float(snr_prof[i])
    if snr < min_snr or i in (0, trials.size - 1):
        return np.nan, round(snr, 1)
    y0, y1, y2 = snr_prof[i - 1], snr_prof[i], snr_prof[i + 1]
    den = y0 - 2 * y1 + y2
    off = 0.5 * (y0 - y2) / den if den < 0 else 0.0
    step = trials[1] - trials[0]
    return round(float(phi0 + trials[i] + off * step), 2), round(snr, 1)


def stack_angle(z, phi0, r0, r1, search=ANGLE_SEARCH, step=ANGLE_STEP):
    """Angle (deg) of an arm in a stacked residual image: the peak of
    angle_profile; (nan, snr) when the peak is < 5σ."""
    p = angle_profile(z, phi0, r0, r1, search, step)
    if p is None:
        return np.nan, np.nan
    return profile_peak(phi0, *p)


def _symmetrised(z):
    """An arm and its mirror are one line through the star: average the
    stack with its 180° rotation."""
    import warnings
    z = np.asarray(z, np.float32)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        return np.nanmean([z, z[::-1, ::-1]], axis=0)


ANGLES_JSON = 'angles.json'
SCA_ANGLE_MIN_SNR = {'A': 5.0, 'B': 8.0}


def fit_sca_angles(args):
    """One A and one B angle per SCA over every file (all filters) in
    parts/: the S/N profiles of the symmetrised stacks (each over its
    filter's band radii) summed over files / sqrt(n). Writes angles.json
    for the --angles-file pass; a feature below SCA_ANGLE_MIN_SNR keeps
    the nominal / --angles value (the two features need not share an
    offset)."""
    cfg = _config(args)
    base = cfg['angles']
    parts = os.path.join(_work(args), 'parts')
    paths = sorted(os.path.join(parts, p) for p in os.listdir(parts)
                   if re.match(r'part_\d+\.npz$', p)) if os.path.isdir(parts) else []
    if not paths:
        sys.exit(f'no parts/part_*.npz in {_work(args)}')
    acc = {}                                    # (sca, feature) -> [sum, n, filters]
    per_file = []                               # the per-file fits, for the report
    for p in paths:
        d = load_npz(p)
        for j, f in enumerate(d['files']):
            if not f.get('n_stack'):
                continue
            for feat, (a1, _) in FEATURES.items():
                snr = (f.get('angle_snr') or {}).get(a1)
                if snr is not None and np.isfinite(snr) and snr >= 5 and d['cfg'].get('fit_angles', True):
                    per_file.append({'sca': int(f['sca']), 'filter': d['filter'],
                                     'label': f['label'], 'feature': feat,
                                     'angle': f['angles'][a1], 'snr': snr})
            zs = _symmetrised(d['stacks'][j])
            for feat, (a1, _) in FEATURES.items():
                pr = angle_profile(zs, base[a1], *edge_range(d['filter'], start_k(d['cfg'], feat)))
                if pr is None:
                    continue
                a = acc.setdefault((int(f['sca']), feat), [0.0, 0, set(), pr[0]])
                a[0] = a[0] + pr[1]
                a[1] += 1
                a[2].add(d['filter'])
    out = {}
    for (sca, feat), (tot, n, filts, trials) in sorted(acc.items()):
        a1, a2 = FEATURES[feat]
        ang, snr = profile_peak(base[a1], trials, tot / np.sqrt(n), SCA_ANGLE_MIN_SNR[feat])
        e = out.setdefault(str(sca), {})
        fitted = bool(np.isfinite(ang))
        e[a1] = float(ang) if fitted else base[a1]
        e[a2] = base[a2] + (e[a1] - base[a1])
        e[f'snr_{feat}'], e[f'fitted_{feat}'] = snr, fitted
        e[f'n_files_{feat}'], e[f'filters_{feat}'] = n, sorted(filts, key=_filter_key)
    path = os.path.join(_work(args), ANGLES_JSON)
    with open(path + '.tmp', 'w') as fh:
        json.dump(out, fh, indent=1)
    os.replace(path + '.tmp', path)
    if os.path.abspath(_work(args)) != os.path.abspath(args.out_dir):
        os.makedirs(args.out_dir, exist_ok=True)
        with open(os.path.join(args.out_dir, ANGLES_JSON), 'w') as fh:   # plain copy
            json.dump(out, fh, indent=1)
    for sca, e in out.items():
        _log(f'SCA {int(sca):02d}: A1 {e["A1"]:.2f} (S/N {e["snr_A"]}), '
             f'B1 {e["B1"]:.2f} (S/N {e["snr_B"]}{"" if e["fitted_B"] else ", nominal"})')
    _log(f'wrote {path} ({len(out)} SCAs)')
    angle_report(args.out_dir, out, per_file, base)


def angle_report(out_dir, sca_angles, per_file, base):
    """grating_angles_sca.csv (per SCA: all-filter fit, S/N, per-file fits'
    mean, scatter and error of the mean), grating_angles_files.csv,
    grating_angles_fpa.png (focal-plane maps of A1 and B1 minus nominal)
    and grating_angles_filters.png (per-file fits vs filter, per SCA)."""
    rows = []
    for sca in sorted(int(s) for s in sca_angles):
        e = sca_angles[str(sca)]
        row = {'sca': sca}
        for feat, (a1, _) in FEATURES.items():
            pf = np.array([q['angle'] for q in per_file
                           if q['sca'] == sca and q['feature'] == feat])
            row.update({f'{a1}': e[a1], f'd{a1}': round(e[a1] - base[a1], 2),
                        f'snr_{feat}': e[f'snr_{feat}'], f'fitted_{feat}': e[f'fitted_{feat}'],
                        f'n_file_fits_{feat}': pf.size,
                        f'{a1}_files_mean': round(float(pf.mean()), 2) if pf.size else np.nan,
                        f'{a1}_files_std': round(float(pf.std(ddof=1)), 2) if pf.size > 1 else np.nan,
                        f'{a1}_err': (round(float(pf.std(ddof=1) / np.sqrt(pf.size)), 2)
                                      if pf.size > 1 else np.nan)})
        rows.append(row)
    _write_csv(os.path.join(out_dir, 'grating_angles_sca.csv'), rows)
    if per_file:
        _write_csv(os.path.join(out_dir, 'grating_angles_files.csv'), per_file)
    try:
        plot_angles_fpa(os.path.join(out_dir, 'grating_angles_fpa.png'), rows, base)
        if per_file:
            plot_angles_filters(os.path.join(out_dir, 'grating_angles_filters.png'),
                                rows, per_file, base)
    except Exception as e:      # noqa: BLE001
        _log(f'angle plots: {type(e).__name__}: {e}')


# ---------------------------------------------------------------------------
# Run
# ---------------------------------------------------------------------------


def _config(args):
    cfg = {'min_sat': args.min_sat, 'width': args.width, 'bg_in': args.bg_in,
           'bg_out': args.bg_out, 'bg_mode': args.bg_mode, 'bg_box': args.bg_box,
           'k': args.k, 'k_b': args.k_b, 'r_max': args.r_max, 'r_min': args.r_min,
           'r_min_frac': args.r_min_frac, 'bad_bits': _bad_bits(),
           'star_plots': args.star_plots, 'check_plots': args.check_plots, 'halo_term': args.halo_term,
           'spike_center_min': args.spike_center_min,
           'check_at': [tuple(float(v) for v in xy.split(',')) for xy in (args.check_at or [])], 'angles': dict(ARMS),
           'fit_angles': not args.no_fit_angles}
    if getattr(args, 'angles_file', None):
        with open(args.angles_file) as fh:
            cfg['angles_by_sca'] = {sca: {arm: e[arm] for arm in ARMS}
                                    for sca, e in json.load(fh).items()}
    if args.angles:
        vals = [float(v) for v in args.angles.split(',')]
        if len(vals) != len(ARMS):
            sys.exit(f'--angles needs {len(ARMS)} values ({",".join(ARMS)})')
        cfg['angles'] = dict(zip(ARMS, vals))
    return cfg


def _measure_item(res, item, cfg, args, multi):
    fn, filt, sca, label = item
    data, dq, _ = read_arrays(res.missions, fn)
    tag = f'{label}_sca{sca:02d}' if multi else f'{filt}_sca{sca:02d}'
    png = (os.path.join(args.out_dir, 'stars', f'grating_{tag}_stars.png')
           if args.star_plots else None)
    chk = (os.path.join(args.out_dir, 'check', f'check_{tag}_star{{star}}.png')
           if args.check_plots or args.check_at else None)
    out = measure_file(data, dq, filt=filt, sca=sca, label=label, cfg=cfg, star_png=png,
                       check_png=chk)
    if out['stack'] is not None:
        out['stack']['image'] = out['stack']['image'].astype(np.float16)
    return out


def _listed(args):
    res, files = list_files(args)
    if not files:
        sys.exit('no L2 SCA files matched')
    files = sorted(files, key=lambda f: (f[3], f[2], f[0]))   # same order in every task
    os.makedirs(args.out_dir, exist_ok=True)
    for sub, n in (('stars', args.star_plots), ('check', args.check_plots or args.check_at)):
        if n:
            os.makedirs(os.path.join(args.out_dir, sub), exist_ok=True)
    multi = len({f[3] for f in files}) > len({f[1] for f in files})
    return res, files, multi


FILES_JSON = 'files.json'


def _work(args):
    """Where the files written by rename go (files.json, parts, angles.json):
    --work-dir, else --out-dir. A Mountpoint-S3 out-dir can't rename."""
    return getattr(args, 'work_dir', None) or args.out_dir


def _parts_dir(args):
    """parts/ for the first array pass, parts_sca_angles/ for the
    --angles-file pass (so neither skips the other's files)."""
    return os.path.join(_work(args),
                        'parts_sca_angles' if getattr(args, 'angles_file', None) else 'parts')


def _write_file_list(args, files, multi):
    os.makedirs(_work(args), exist_ok=True)
    path = os.path.join(_work(args), FILES_JSON)
    with open(path + '.tmp', 'w') as fh:
        json.dump({'files': files, 'multi': multi}, fh)
    os.replace(path + '.tmp', path)
    _log(f'wrote {path} ({len(files)} files)')


def _connect_retry(args, tries=8):
    """MAST login for an array task, backing off (with jitter) on 429s."""
    import random
    import time
    import roman_mast
    for attempt in range(tries):
        try:
            return roman_mast.connect(server=getattr(args, 'server', None))
        except Exception as e:      # noqa: BLE001
            if attempt == tries - 1:
                raise
            wait = 10 * (attempt + 1) + random.uniform(0, 20)
            _log(f'MAST login failed ({type(e).__name__}); retrying in {wait:.0f} s')
            time.sleep(wait)


def run_array_task(args):
    """One SLURM array task = one SCA file (index $SLURM_ARRAY_TASK_ID in the
    sorted file list); its profiles go to parts/part_NNNNN.npz."""
    cfg = _config(args)
    if args.l2_dir:                 # local files: listing costs no MAST query
        res, files, multi = _listed(args)
    else:                           # the list --count saved: 100s of tasks must not all query MAST
        path = os.path.join(_work(args), FILES_JSON)
        if not os.path.exists(path):
            sys.exit(f'{path} missing: run the same command with --count first')
        with open(path) as fh:
            saved = json.load(fh)
        files, multi = [tuple(f) for f in saved['files']], saved['multi']
        res = types.SimpleNamespace(missions=_connect_retry(args))
        for sub, n in (('stars', args.star_plots), ('check', args.check_plots or args.check_at)):
            if n:
                os.makedirs(os.path.join(args.out_dir, sub), exist_ok=True)
    idx = args.task if args.task is not None else int(os.environ.get('SLURM_ARRAY_TASK_ID', -1))
    if not 0 <= idx < len(files):
        sys.exit(f'array task {idx} outside 0..{len(files) - 1}')
    fn, filt, sca, label = files[idx]
    parts = _parts_dir(args)
    done = os.path.join(parts, f'part_{idx:05d}.npz')
    if os.path.exists(done):
        _log(f'task {idx}: part exists, skipping')
        return
    out = _measure_item(res, files[idx], cfg, args, multi)
    os.makedirs(parts, exist_ok=True)
    path = os.path.join(parts, f'part_{idx:05d}.npz')
    save_npz(path + '.tmp.npz', [out], cfg)
    os.replace(path + '.tmp.npz', path)
    _log(f'task {idx}/{len(files)}: {filt} SCA {sca:02d} {label}: '
         f'{len(out["rows"])} saturated stars')


def merge_parts(args):
    """Join parts/part_*.npz into spectra_{filter}.npz (what a single run
    writes), then report. With --angles-file: the parts_sca_angles/ pass."""
    parts = _parts_dir(args)
    paths = sorted(os.path.join(parts, p) for p in os.listdir(parts)
                   if re.match(r'part_\d+\.npz$', p)) if os.path.isdir(parts) else []
    if not paths:
        sys.exit(f'no parts/part_*.npz in {args.out_dir}')
    by_filt = {}
    for p in paths:
        d = load_npz(p)
        by_filt.setdefault(d['filter'], []).append(d)
    for filt, ds in by_filt.items():
        pairs = sorted(((f['sca'], f['label'], i, j) for i, d in enumerate(ds)
                        for j, f in enumerate(d['files'])))
        # each part holds one file; its rows/flux are the whole part
        ds = [ds[i] for _, _, i, _ in pairs]
        rows = [rw for d in ds for rw in d['rows']]
        files = [f for d in ds for f in d['files']]
        np.savez_compressed(
            os.path.join(args.out_dir, f'spectra_{filt}.npz'), r=ds[0]['r'],
            flux=np.concatenate([d['flux'] for d in ds]).astype(np.float32),
            err=np.concatenate([d['err'] for d in ds]).astype(np.float32),
            stacks=np.concatenate([d['stacks'] for d in ds]).astype(np.float16),
            rows=json.dumps(rows, default=float), files=json.dumps(files),
            cfg=json.dumps(ds[0]['cfg']), filter=filt)
        _log(f'merged {len(ds)} part(s) -> spectra_{filt}.npz ({len(rows)} stars)')
    report(args.out_dir, args)


def run(args):
    cfg = _config(args)
    res, files, multi = _listed(args)
    _log(f'{len(files)} SCA file(s), {len({f[1] for f in files})} filter(s)')
    if args.count:
        _write_file_list(args, files, multi)
        print(len(files))
        return

    def work(item):
        return _measure_item(res, item, cfg, args, multi)

    results, done = {}, 0
    with ThreadPoolExecutor(max_workers=max(1, args.workers)) as pool:
        futs = {pool.submit(work, it): it for it in files}
        for fut in as_completed(futs):
            fn, filt, sca, label = futs[fut]
            done += 1
            try:
                out = fut.result()
            except Exception as e:      # noqa: BLE001 — one bad file doesn't stop the run
                _log(f'[{done}/{len(files)}] {fn}: FAILED {type(e).__name__}: {e}')
                continue
            _log(f'[{done}/{len(files)}] {filt} SCA {sca:02d}: '
                 f'{len(out["rows"])} saturated stars')
            results.setdefault(filt, []).append(out)
    for filt, outs in results.items():
        save_npz(os.path.join(args.out_dir, f'spectra_{filt}.npz'), outs, cfg)
    report(args.out_dir, args)


def save_npz(path, outs, cfg):
    outs = sorted(outs, key=lambda o: (o['sca'], o['label']))
    r = outs[0]['r']
    flux = np.concatenate([o['flux'] for o in outs])
    err = np.concatenate([o['err'] for o in outs])
    rows = [rw for o in outs for rw in o['rows']]
    files = [{'sca': o['sca'], 'label': o['label'], 'sky': o['sky'],
              'angles': o['angles'], 'angle_snr': o.get('angle_snr', {}),
              'n_stack': (o['stack'] or {}).get('n', 0)} for o in outs]
    blank = np.full((2 * STAMP_HALF + 1,) * 2, np.nan, np.float16)
    stacks = np.array([o['stack']['image'] if o['stack'] else blank for o in outs])
    keep = dict(cfg)
    np.savez_compressed(path, r=r, flux=flux.astype(np.float32), err=err.astype(np.float32),
                        stacks=stacks.astype(np.float16),
                        rows=json.dumps(rows, default=float), files=json.dumps(files),
                        cfg=json.dumps(keep), filter=outs[0]['filter'])
    _log(f'wrote {path} ({len(rows)} stars, {len(outs)} SCA files)')


def load_npz(path):
    z = np.load(path, allow_pickle=False)
    return {'r': z['r'], 'flux': z['flux'].astype(float), 'err': z['err'].astype(float),
            'stacks': z['stacks'], 'rows': json.loads(str(z['rows'])),
            'files': json.loads(str(z['files'])), 'cfg': json.loads(str(z['cfg'])),
            'filter': str(z['filter'])}


FILTER_ORDER = ('F062', 'F087', 'F106', 'F129', 'F146', 'F158', 'F184', 'F213')


def _filter_key(f):
    return FILTER_ORDER.index(f) if f in FILTER_ORDER else 99


def prepare(d):
    """Halo-normalised profiles of one filter, with the arms each star can
    use and outlier bins (vs its SCA's stars) set to NaN."""
    rows = d['rows']
    halo = np.array([rw['halo'] if rw['halo'] is not None else np.nan for rw in rows], float)
    h = np.where(np.isfinite(halo) & (halo > 0), halo, np.nan)[:, None, None]
    nf, ne = d['flux'] / h, d['err'] / h
    sca = np.array([rw['sca'] for rw in rows], int)
    usable = np.array(['no_halo' not in rw['flags'] and 'no_arm' not in rw['flags']
                       for rw in rows], bool)
    cov = np.array([[rw.get(f'cov_{a}', 0.0) for a in ARMS] for rw in rows],
                   float).reshape(-1, len(ARMS))
    use = usable[:, None] & (cov >= 0.5)
    clean = nf.copy()
    for s in np.unique(sca):
        m = np.flatnonzero(sca == s)
        for a in range(len(ARMS)):
            *_, keep = combine(nf[m, a], ne[m, a], use[m, a])
            sub = clean[m, a]
            sub[use[m, a][:, None] & ~keep] = np.nan
            clean[m, a] = sub
    return {'r': d['r'], 'nf': clean, 'ne': ne, 'use': use, 'sca': sca, 'rows': rows}


def _arms_idx(name):
    arms = FEATURES.get(name, (name,))
    return [list(ARMS).index(a) for a in arms]


def mean_profile(c, name, sca=None):
    """(mean, err, median, n) over the stars (of one SCA, or all) for an arm
    or a feature (both arms pooled)."""
    m = np.ones(c['sca'].size, bool) if sca is None else c['sca'] == sca
    ai = _arms_idx(name)
    f = np.concatenate([c['nf'][m, a] for a in ai])
    e = np.concatenate([c['ne'][m, a] for a in ai])
    u = np.concatenate([c['use'][m, a] for a in ai])
    mean, err, med, n, _ = combine(f, e, u)
    return mean, err, med, n


def star_feature(c, name):
    """Per star: mean of its used arms' profiles for a feature (n_star, n_r)."""
    import warnings
    ai = _arms_idx(name)
    stack = np.array([np.where(c['use'][:, a][:, None], c['nf'][:, a], np.nan) for a in ai])
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        return np.nanmean(stack, axis=0)


def star_strength(c, name, rng):
    """Sum of the normalised profile (arm or feature) over the radii rng =
    (r0, r1) per star, and its error; partial coverage (>= 50 %) is scaled
    up, arms with less are left out."""
    ib = (c['r'] >= rng[0]) & (c['r'] <= rng[1])
    ai = _arms_idx(name)
    s = np.zeros(c['sca'].size)
    v = np.zeros(c['sca'].size)
    narm = np.zeros(c['sca'].size)
    for a in ai:
        f = c['nf'][:, a][:, ib]
        e = c['ne'][:, a][:, ib]
        fin = np.isfinite(f) & np.isfinite(e)
        frac = fin.sum(axis=1) / max(ib.sum(), 1)
        ok = c['use'][:, a] & (frac >= 0.5)
        sa = np.where(fin, f, 0.0).sum(axis=1) / np.maximum(frac, 1e-9)
        va = np.where(fin, e ** 2, 0.0).sum(axis=1) / np.maximum(frac, 1e-9) ** 2
        s += np.where(ok, sa, 0.0)
        v += np.where(ok, va, 0.0)
        narm += ok
    with np.errstate(all='ignore'):
        s = np.where(narm > 0, s / narm, np.nan)
        e = np.where(narm > 0, np.sqrt(v) / narm, np.nan)
    return s, e


def report(out_dir, args):
    """Combine the saved per-star profiles, fit k, write tables and plots."""
    paths = sorted((p for p in os.listdir(out_dir) if re.match(r'spectra_F\w+\.npz$', p)),
                   key=lambda p: _filter_key(p[8:-4]))
    if not paths:
        sys.exit(f'no spectra_*.npz in {out_dir}')
    data, combos = {}, {}
    for p in paths:
        d = load_npz(os.path.join(out_dir, p))
        data[d['filter']] = d
        combos[d['filter']] = prepare(d)
        d['path'] = os.path.join(out_dir, p)
        del d['flux'], d['err']     # in combos (halo units); --traces reads them again
    # dispersion: half-level edges and k per feature and filter (all SCAs)
    disp_rows, k_feat, ranges = [], {}, {}
    for feat in FEATURES:
        ks, es = [], []
        for filt, c in combos.items():
            lo, hi, piv = band(filt)
            dd = dispersion(c, feat, filt, _k0(args, feat))
            disp_rows.append(dict({'feature': feat, 'filter': filt, 'lam_lo_um': lo,
                                   'lam_hi_um': hi, 'pivot_um': piv,
                                   'n_star_arms': int(sum(c['use'][:, a].sum()
                                                          for a in _arms_idx(feat)))}, **dd))
            if dd['r_blue_px'] and dd['r_red_px']:
                ranges[(filt, feat)] = (dd['r_blue_px'], dd['r_red_px'])
            if dd.get('k_err') and dd['k_err'] < 0.05 * dd['k_px_per_um']:
                ks.append(dd['k_px_per_um'])
                es.append(dd['k_err'])
        if ks:
            w = 1.0 / np.square(es)
            k_feat[feat] = float(np.sum(w * np.array(ks)) / np.sum(w))
            spread = float(np.std(ks, ddof=1)) if len(ks) > 1 else None
        else:
            k_feat[feat], spread = _k0(args, feat), None
            _log(f'feature {feat}: no filter has a red edge to 5 %; using k = {k_feat[feat]}')
        disp_rows.append({'feature': feat, 'filter': 'all', 'k_px_per_um': k_feat[feat],
                          'k_err': 1.0 / np.sqrt(np.sum(1.0 / np.square(es))) if ks else None,
                          'k_scatter': spread, 'n_filters': len(ks)})
    _log('k (px/um, red edges): ' + ', '.join(f'{f} {v:.2f}' for f, v in k_feat.items()))
    for filt in combos:
        for feat in FEATURES:
            ranges.setdefault((filt, feat), edge_range(filt, k_feat[feat]))
    star_rows, sca_rows, spec_rows = [], [], []
    names = list(ARMS) + list(FEATURES)
    for filt, c in combos.items():
        d = data[filt]
        r = c['r']
        strength = {nm: star_strength(c, nm, ranges[(filt, nm[0])]) for nm in names}
        for i, rw in enumerate(c['rows']):
            out = dict(rw)
            for nm in names:
                s, e = strength[nm][0][i], strength[nm][1][i]
                if nm in ARMS:
                    out[f'used_{nm}'] = int(c['use'][i, list(ARMS).index(nm)])
                out[f'strength_{nm}'] = s
                out[f'snr_{nm}'] = s / e if np.isfinite(s) and e > 0 else None
            star_rows.append(out)
        files = {}
        for j, fi in enumerate(d['files']):
            files.setdefault(fi['sca'], dict(fi, stack_index=j))
        for sca in sorted(np.unique(c['sca'])):
            m = c['sca'] == sca
            idx = np.flatnonzero(m)
            fi = files.get(int(sca), {})
            srow = {'filter': filt, 'sca': int(sca), 'n_saturated': int(m.sum()),
                    'n_usable': int(c['use'][m].any(axis=1).sum()),
                    'n_no_arm': sum('no_arm' in c['rows'][i]['flags'] for i in idx),
                    'n_no_halo': sum('no_halo' in c['rows'][i]['flags'] for i in idx)}
            for a, arm in enumerate(ARMS):
                srow[f'angle_{arm}'] = fi.get('angles', {}).get(arm, ARMS[arm])
                if fi.get('stack_index') is not None:
                    ang, snr = stack_angle(d['stacks'][fi['stack_index']], ARMS[arm],
                                           *edge_range(filt, k_feat[arm[0]]))
                    srow[f'stack_angle_{arm}'] = ang
                    srow[f'stack_angle_snr_{arm}'] = snr
                srow[f'n_used_{arm}'] = int(c['use'][m, a].sum())
            for nm in names:
                k = k_feat[nm[0]]
                mean, err, med, n = mean_profile(c, nm, sca)
                ib = (r >= ranges[(filt, nm[0])][0]) & (r <= ranges[(filt, nm[0])][1])
                if nm in FEATURES:
                    snr = strength[nm][0][m] / strength[nm][1][m]
                    srow[f'n_detected_{nm}'] = int(np.sum(np.nan_to_num(snr) >= 3))
                    srow[f'strength_{nm}'] = float(np.nansum(mean[ib]))
                    srow[f'strength_err_{nm}'] = float(np.sqrt(np.nansum(err[ib] ** 2)))
                    dd = dispersion(c, nm, filt, _k0(args, nm), n_boot=0, sca=sca)
                    srow[f'r_blue_{nm}'] = dd['r_blue_px']
                    srow[f'r_red_{nm}'] = dd['r_red_px']
                    srow[f'k_{nm}'] = dd['k_px_per_um']
                for j in range(r.size):
                    spec_rows.append({'filter': filt, 'sca': int(sca), 'arm': nm,
                                      'r_px': r[j], 'lam_um': r[j] / k, 'mean': mean[j],
                                      'err': err[j], 'median': med[j], 'n': int(n[j])})
            sca_rows.append(srow)
        for nm in FEATURES:
            mean, err, med, n = mean_profile(c, nm)
            for j in range(r.size):
                spec_rows.append({'filter': filt, 'sca': 0, 'arm': nm, 'r_px': r[j],
                                  'lam_um': r[j] / k_feat[nm], 'mean': mean[j],
                                  'err': err[j], 'median': med[j], 'n': int(n[j])})
    _write_csv(os.path.join(out_dir, 'grating_stars.csv'), star_rows)
    if getattr(args, 'traces', None) is not None:
        for filt, c in combos.items():
            write_traces(os.path.join(out_dir, 'traces', f'grating_traces_{filt}.csv.gz'),
                         data[filt], c, k_feat, ranges, star_rows, args.traces)
    _write_csv(os.path.join(out_dir, 'grating_sca_summary.csv'), sca_rows)
    _write_csv(os.path.join(out_dir, 'grating_sca_spectra.csv'), spec_rows)
    _write_csv(os.path.join(out_dir, 'grating_dispersion.csv'), disp_rows)
    make_plots(out_dir, data, combos, k_feat, disp_rows, sca_rows, ranges)
    _print_summary(sca_rows, k_feat)


TRACE_MARGIN = 0.25     # trace table: radii this x the feature width beyond its edges
TRACE_COLS = ('label', 'filter', 'sca', 'star', 'x_star', 'y_star', 'n_sat', 'halo', 'sky',
              'arm', 'feature', 'angle_deg', 'r_px', 'lam_um', 'in_band', 'x_sca', 'y_sca',
              'flux', 'err', 'flux_halo', 'err_halo', 'clipped')


def write_traces(path, d, c, k_feat, ranges, star_rows, min_snr=0.0):
    """One row per star x arm x radius around each feature (its edges ±
    TRACE_MARGIN x its width): star centre and trace point in 0-based SCA
    pixels (x = column), λ = r / k, the strip flux (DN/s per radial px,
    background subtracted) and its error, the same in halo units, and
    whether the SCA-mean clip dropped the bin. Only used arms of stars whose
    feature SNR >= min_snr."""
    import gzip
    filt = d['filter']
    if 'flux' not in d:
        d = dict(d, **{k: v for k, v in load_npz(d['path']).items() if k in ('flux', 'err')})
    angles = {(f['sca'], f['label']): f['angles'] for f in d['files']}
    srows = [s for s in star_rows if s['filter'] == filt]
    r = c['r']
    n = 0
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with gzip.open(path + '.tmp', 'wt', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(TRACE_COLS)
        for feat, arms in FEATURES.items():
            r0, r1 = ranges[(filt, feat)]
            pad = TRACE_MARGIN * (r1 - r0)
            win = np.flatnonzero((r >= r0 - pad) & (r <= r1 + pad))
            if not win.size:
                continue
            lam = r[win] / k_feat[feat]
            inb = ((r[win] >= r0) & (r[win] <= r1)).astype(int)
            for i, rw in enumerate(c['rows']):
                snr = srows[i].get(f'snr_{feat}') if i < len(srows) else None
                if min_snr and not (snr is not None and np.isfinite(snr) and snr >= min_snr):
                    continue
                for arm in arms:
                    a = list(ARMS).index(arm)
                    if not c['use'][i, a]:
                        continue
                    f, e = d['flux'][i, a, win], d['err'][i, a, win]
                    fin = np.isfinite(f)
                    if not fin.any():
                        continue
                    phi = float(angles.get((rw['sca'], rw['label']), ARMS).get(arm, ARMS[arm]))
                    ux, uy = np.cos(np.radians(phi)), np.sin(np.radians(phi))
                    xs, ys = rw['x'] + r[win] * ux, rw['y'] + r[win] * uy
                    halo = float(rw['halo']) if rw['halo'] is not None else np.nan
                    clipped = fin & ~np.isfinite(c['nf'][i, a, win])
                    head = [rw['label'], filt, rw['sca'], rw['star'], rw['x'], rw['y'],
                            rw['n_sat'], _fmt(halo), _fmt(rw['sky']), arm, feat, round(phi, 3)]
                    for j in np.flatnonzero(fin):
                        w.writerow(head + [int(r[win][j]), round(float(lam[j]), 5), int(inb[j]),
                                           round(float(xs[j]), 2), round(float(ys[j]), 2),
                                           _fmt(f[j]), _fmt(e[j]), _fmt(f[j] / halo),
                                           _fmt(e[j] / halo), int(clipped[j])])
                        n += 1
    os.replace(path + '.tmp', path)
    _log(f'wrote {path} ({n} rows)')


def _k0(args, feat):
    return args.k_b if feat == 'B' and getattr(args, 'k_b', None) else args.k


def _print_summary(sca_rows, k_feat):
    by = {}
    for s in sca_rows:
        b = by.setdefault(s['filter'], [0, 0, 0, 0])
        b[0] += s['n_saturated']
        b[1] += s['n_usable']
        b[2] += s['n_detected_A']
        b[3] += s['n_detected_B']
    print(f'{"filter":<7}{"saturated":>10}{"usable":>8}{"A snr>=3":>10}{"B snr>=3":>10}')
    tot = [0, 0, 0, 0]
    for f in sorted(by, key=_filter_key):
        b = by[f]
        tot = [t + v for t, v in zip(tot, b)]
        print(f'{f:<7}{b[0]:>10}{b[1]:>8}{b[2]:>10}{b[3]:>10}')
    print(f'{"total":<7}{tot[0]:>10}{tot[1]:>8}{tot[2]:>10}{tot[3]:>10}')
    print('k (px/um): ' + ', '.join(f'{f} {v:.2f}' for f, v in k_feat.items()))


def _write_csv(path, rows):
    if not rows:
        return
    cols = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in rows:
            w.writerow({k: _fmt(r.get(k)) for k in cols})
    _log(f'wrote {path} ({len(rows)} rows)')


def _fmt(v):
    if v is None:
        return ''
    if isinstance(v, (float, np.floating)):
        return '' if not np.isfinite(v) else f'{float(v):.6g}'
    if isinstance(v, np.integer):
        return int(v)
    return v


# ---------------------------------------------------------------------------
# Plots
# ---------------------------------------------------------------------------

def _figure(figsize):
    """A pyplot-free Figure (thread safe; star pages are drawn in workers)."""
    from matplotlib.figure import Figure
    return Figure(figsize=figsize)


def _save(fig, path, dpi=110):
    fig.savefig(path, dpi=dpi)
    _log(f'wrote {path}')


def _bin(y, n=3):
    """Mean of n consecutive radii (display only)."""
    import warnings
    m = (y.shape[-1] // n) * n
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        return np.nanmean(y[..., :m].reshape(*y.shape[:-1], m // n, n), axis=-1)


def _ring_residual(img):
    """img minus a clipped mean per 1-px ring about the centre, divided by
    the ring scatter: spikes and arms stand out in units of the noise."""
    h = img.shape[0] // 2
    yy, xx = np.mgrid[-h:img.shape[0] - h, -h:img.shape[1] - h]
    ri = np.hypot(yy, xx).astype(int)
    ok = np.isfinite(img)
    nb = ri.max() + 1
    keep = ok
    sc = np.ones(nb)
    resid = np.zeros_like(img, dtype=float)
    for _ in range(3):
        cc = np.bincount(ri[keep], minlength=nb)
        prof = np.bincount(ri[keep], img[keep], minlength=nb) / np.maximum(cc, 1)
        resid = np.where(ok, img - prof[ri], np.nan)
        a = np.where(ok, np.abs(resid), 0.0)
        sc = np.bincount(ri[keep], a[keep], minlength=nb) / np.maximum(cc, 1)
        keep = ok & (a < 3 * sc[ri])
    sc = 1.2533 * sc
    with np.errstate(all='ignore'):
        return resid / np.where(sc[ri] > 0, sc[ri], np.nan)


def _arm_lines(ax, angles, r0, r1, scale=1.0, centre=(0.0, 0.0), **kw):
    for arm, phi in angles.items():
        ph = np.radians(phi)
        feat = arm[0]
        xs = centre[0] + np.array([r0, r1]) * np.cos(ph) / scale
        ys = centre[1] + np.array([r0, r1]) * np.sin(ph) / scale
        ax.plot(xs, ys, color=FEATURE_COLORS[feat], lw=1.0, **kw)


def plot_strip_check(path, img, good, stars, i, sky, out, cfg, ib):
    """Where the strips sit on one star and what they extract: the
    ring-residual image with each arm's strip outlined; per arm that same
    image resampled along the arm (r along, d across; strip edges in orange, side strips
    dotted in 'side' mode) and the extracted profile (the background box
    green in 'box' mode)."""
    from matplotlib.patches import Polygon
    yc, xc, nsat = stars[i]
    halo = out['rows'][i]['halo']
    r, filt, angles = out['r'], out['filter'], out['angles']
    r_ext = float(r[0])         # where the pipeline's extraction starts
    w, bg_in, bg_out = cfg['width'], cfg['bg_in'], cfg['bg_out']
    mode, bg_box = cfg.get('bg_mode', 'ring'), cfg.get('bg_box', BG_BOX)
    rmax = r[-1] + bg_out + 2
    ya, xa, sub, gd = star_box(img, good, stars, i, yc, xc, rmax)
    # closer in than the extraction: from the first radius where any arm's
    # strip has data (the saturated core and its edge are masked)
    r = np.arange(float(R_LIMITS[0]), r[-1] + 1.0)
    dd = np.arange(-w, w + 1, dtype=float)
    has = np.zeros(r.size, bool)
    for phi in angles.values():
        has |= np.isfinite(sample_arm(img, good, yc, xc, phi, r, dd)).any(axis=1)
    r = r[int(np.argmax(has)):] if has.any() else r
    # ... but not inside the halo annulus's outer edge or the core + 3 px:
    # closer in, the PSF core dominates and the profile is all noise
    r_min = max(NORM_ANNULUS[1] * band(filt)[2], np.sqrt(nsat / np.pi) + 3)
    r = r[r >= r_min] if (r >= r_min).sum() > 5 else r
    hterm = cfg.get('halo_term', 'none')
    ring = (ring_profile(sub, gd, yc - ya, xc - xa, r)
            if mode == 'ring' or hterm != 'none' else None)
    fig = _figure((16, 9))
    gs = fig.add_gridspec(4, 3, width_ratios=[1.3, 1.5, 1.5], hspace=0.45, wspace=0.25)
    ax = fig.add_subplot(gs[:, 0])
    half = int(r[-1]) + 4
    y0, x0 = int(round(yc)), int(round(xc))
    H, W = img.shape
    ys, ye, xs, xe = max(0, y0 - half), min(H, y0 + half), max(0, x0 - half), min(W, x0 + half)
    z = np.where(good[ys:ye, xs:xe] > 0, img[ys:ye, xs:xe] - sky, np.nan) / halo
    zres = _ring_residual(z)
    ax.imshow(zres, origin='lower', cmap='magma', vmin=-3, vmax=6,
              extent=(xs - .5, xe - .5, ys - .5, ye - .5))
    bands = [(-w, w, '-')]
    if mode == 'side':
        bands += [(bg_in, bg_out, ':'), (-bg_out, -bg_in, ':')]
    for arm, phi in angles.items():
        c = FEATURE_COLORS[arm[0]]
        ux, uy = np.cos(np.radians(phi)), np.sin(np.radians(phi))
        for d0, d1, ls in bands:
            pts = [(xc + a * ux - d * uy, yc + a * uy + d * ux) for a, d in
                   [(r[0], d0), (r[-1], d0), (r[-1], d1), (r[0], d1)]]
            ax.add_patch(Polygon(pts, fill=False, ec=c, ls=ls, lw=1))
        ax.text(xc + r[-1] * ux, yc + r[-1] * uy, arm, color='w', fontsize=8)
    ax.set_xlim(xs, xe)
    ax.set_ylim(ys, ye)
    bgtxt = {'ring': 'background = ring median per radius',
             'box': f'background = strip mean over the last {bg_box} px (green)',
             'side': f'background = side strips {bg_in}-{bg_out} px (dotted)'}[mode]
    ax.set_title(f'{out["label"]} {filt} SCA{out["sca"]:02d} star {i}\n'
                 f'x={xc:.0f} y={yc:.0f} n_sat={nsat}; A1 {angles["A1"]:.2f}° B1 '
                 f'{angles["B1"]:.2f}°\nresidual from ring mean; strip ±{w} px; {bgtxt}'
                 + ('' if hterm == 'none' else f'; halo term fitted ({hterm})'),
                 fontsize=8)
    d = np.arange(-bg_out, bg_out + 1, dtype=float)
    for a, (arm, phi) in enumerate(angles.items()):
        # the left panel's residual image, sampled along the arm
        v = sample_arm(np.nan_to_num(zres), np.isfinite(zres).astype(np.float32),
                       yc - ys, xc - xs, phi, r, d)
        axr = fig.add_subplot(gs[a, 1])
        axr.imshow(v.T, origin='lower', aspect='auto', cmap='magma', vmin=-3, vmax=6,
                   extent=(r[0], r[-1], d[0] - .5, d[-1] + .5))
        for dd in (-w, w):
            axr.axhline(dd, color='tab:orange', lw=.8)
        if mode == 'side':
            for dd in (-bg_out, -bg_in, bg_in, bg_out):
                axr.axhline(dd, color='w', lw=.6, ls=':')
        axr.set_ylabel(f'{arm}  d (px)', fontsize=8)
        f, e, _ = extract_arm(sub, gd, yc - ya, xc - xa, phi, r, w, bg_in, bg_out,
                              mode, bg_box, ring)
        if hterm != 'none':
            f, _, _ = subtract_halo_term(f, e, r, (ring[0] - sky) * (2 * w + 1), filt,
                                         start_k(cfg, arm[0]), hterm)
        axp = fig.add_subplot(gs[a, 2])
        if mode == 'box':
            axp.axvspan(r[-bg_box], r[-1], color='tab:green', alpha=0.15)
        axp.errorbar(r, f / halo, e / halo, color='k', lw=.8, elinewidth=.4)
        axp.axhline(0, color='0.5', lw=.5)
        axp.axvline(r_ext, color='0.5', lw=.6, ls='--')
        # y range from the extracted radii: the inner points are much noisier
        yv = (f / halo)[(r >= r_ext) & np.isfinite(f)]
        if yv.size > 5:
            lo_, hi_ = np.percentile(yv, [1, 99])
            pad = 0.25 * (hi_ - lo_) + 1e-3
            axp.set_ylim(min(lo_, 0) - pad, hi_ + pad)
        axp.set_ylabel('flux / halo', fontsize=8)
        if a == 0:
            axr.set_title('left image along the arm (σ): r along (x), d across (y)', fontsize=9)
            axp.set_title('extracted profile (y range from r ≥ dashed line = the '
                          'pipeline\'s inner radius)', fontsize=8)
        if a == 3:
            axr.set_xlabel('r (px)')
            axp.set_xlabel('r (px)')
    fig.savefig(path, dpi=90, bbox_inches='tight')


def plot_angles_fpa(path, rows, base):
    """Focal-plane maps (WFI layout, roman_phot) of each SCA's fitted A1
    and B1 angle minus nominal (detector frame, counter-clockwise from +x):
    colour = offset, a line at the fitted angle with the offset drawn x10,
    text = offset ± error of the per-file fits, S/N of the all-filter fit;
    hatched = kept nominal (below the S/N threshold)."""
    from roman_phot import _WFI_SCA_LAYOUT
    from matplotlib.patches import Rectangle
    import matplotlib as mpl
    size = 40.88
    by = {r['sca']: r for r in rows}
    fig = _figure((15, 6.2))
    for p, (feat, (a1, _)) in enumerate(FEATURES.items()):
        ax = fig.add_axes((0.03 + 0.48 * p, 0.06, 0.40, 0.80))
        vals = [by[s][f'd{a1}'] for s in by if by[s][f'fitted_{feat}']]
        lim = max(0.5, float(np.nanmax(np.abs(vals)))) if vals else 1.0
        norm = mpl.colors.Normalize(-lim, lim)
        cmap = mpl.colormaps['RdBu_r']
        for sca, (cx, cy, _) in _WFI_SCA_LAYOUT.items():
            r = by.get(sca)
            fitted = bool(r and r[f'fitted_{feat}'])
            fc = cmap(norm(r[f'd{a1}'])) if fitted else '0.85'
            ax.add_patch(Rectangle((cx - size / 2, cy - size / 2), size, size, fc=fc,
                                   ec='k', lw=0.8, hatch=None if fitted else '//'))
            ax.text(cx - size / 2 + 1.5, cy + size / 2 - 2, f'{sca}', fontsize=8,
                    va='top', ha='left')
            if r is None:
                continue
            phi = np.radians(base[a1] + 10 * r[f'd{a1}'])
            L = 0.42 * size
            ax.plot([cx - L * np.cos(phi), cx + L * np.cos(phi)],
                    [cy - L * np.sin(phi), cy + L * np.sin(phi)], color='k', lw=1.4)
            phn = np.radians(base[a1])
            ax.plot([cx - L * np.cos(phn), cx + L * np.cos(phn)],
                    [cy - L * np.sin(phn), cy + L * np.sin(phn)], color='0.4', lw=0.7, ls=':')
            err = r[f'{a1}_err']
            et = f' ± {err:.2f}' if np.isfinite(err) else ''
            ax.text(cx, cy - size / 2 + 2, f'{r[f"d{a1}"]:+.2f}°{et}\nS/N {r[f"snr_{feat}"]:.0f}',
                    fontsize=7.5, ha='center', va='bottom')
        ax.set_xlim(-140, 140)
        ax.set_ylim(-110, 70)
        ax.set_aspect('equal')
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title(f'feature {feat}: {a1} − {base[a1]:g}° (detector frame, CCW from +x)',
                     fontsize=10)
        cax = fig.add_axes((0.44 + 0.48 * p, 0.12, 0.012, 0.66))
        fig.colorbar(mpl.cm.ScalarMappable(norm, cmap), cax=cax, label='offset (deg)')
    fig.suptitle('Grating arm angles per SCA, fitted over all filters (solid: fitted angle with '
                 'the offset x10; dotted: nominal; hatched: below S/N threshold, nominal kept). '
                 'Error = scatter of the per-file fits / √n.', fontsize=9)
    _save(fig, path)


def plot_angles_filters(path, rows, per_file, base):
    """Per-file angle fits vs filter, one panel per SCA (focal-plane
    layout); the all-filter fit as a line. An angle that changes with
    filter is not a single grating line."""
    fig = _figure((16, 9))
    axes = _fp_axes(fig, top=0.92, fill=0.78)
    by = {r['sca']: r for r in rows}
    fx = {f: i for i, f in enumerate(FILTER_ORDER)}
    for sca, ax in axes.items():
        for feat, (a1, _) in FEATURES.items():
            q = [x for x in per_file if x['sca'] == sca and x['feature'] == feat]
            ax.plot([fx.get(x['filter'], 8) + (0.1 if feat == 'B' else -0.1) for x in q],
                    [x['angle'] - base[a1] for x in q], 'o', ms=3,
                    color=FEATURE_COLORS[feat], label=feat)
            r = by.get(sca)
            if r and r[f'fitted_{feat}']:
                ax.axhline(r[f'd{a1}'], color=FEATURE_COLORS[feat], lw=1)
        ax.axhline(0, color='0.6', lw=0.5, ls=':')
        ax.set_ylim(-4, 4)
        ax.set_xticks(range(len(FILTER_ORDER)))
        ax.set_xticklabels([f[1:] for f in FILTER_ORDER], fontsize=6)
        ax.tick_params(labelsize=6)
        ax.set_title(f'SCA {sca}', fontsize=8, pad=2)
    axes[min(axes)].legend(fontsize=6, loc='upper left')
    fig.suptitle('Per-file arm angle fits minus nominal (deg) vs filter (only fits at >= 5σ); '
                 'line = all-filter fit', fontsize=10)
    _save(fig, path)


def compare_epochs(dirs, out_dir):
    """Spectra from pass to pass: each DIR is a finished run (one pass,
    its exposures averaged), given in time order. Per filter and feature:
    the SCA means of every epoch on a common λ = r / k axis (k = median of
    the epochs' fitted k), the change from the first epoch, the feature
    strength per SCA vs epoch, and the all-SCA profiles. Halo units: a
    throughput change (ice) that dims streak and halo alike cancels."""
    import pandas as pd
    from matplotlib import colormaps
    os.makedirs(out_dir, exist_ok=True)
    labels = [os.path.basename(os.path.normpath(d)) for d in dirs]
    if len(labels) > 1:             # drop what every folder name shares
        pre = os.path.commonprefix(labels)
        suf = os.path.commonprefix([l[::-1] for l in labels])[::-1]
        short = [l[len(pre):len(l) - len(suf)] or l for l in labels]
        if len(set(short)) == len(short):
            labels = short
    spec, summ, kk = [], [], {'A': [], 'B': []}
    for lab, d in zip(labels, dirs):
        sp = pd.read_csv(os.path.join(d, 'grating_sca_spectra.csv'))
        sp = sp[sp['arm'].isin(list(FEATURES))].assign(epoch=lab)
        spec.append(sp)
        summ.append(pd.read_csv(os.path.join(d, 'grating_sca_summary.csv')).assign(epoch=lab))
        disp = pd.read_csv(os.path.join(d, 'grating_dispersion.csv'))
        for feat in FEATURES:
            v = disp[(disp['feature'] == feat) & (disp['filter'] == 'all')]['k_px_per_um']
            if len(v) and np.isfinite(v.iloc[0]):
                kk[feat].append(float(v.iloc[0]))
    spec, summ = pd.concat(spec), pd.concat(summ)
    k = {f: float(np.median(v)) if v else K_DEFAULT for f, v in kk.items()}
    ref = labels[0]
    cmap = colormaps['viridis']
    col = {lab: cmap(i / max(len(labels) - 1, 1) * 0.92) for i, lab in enumerate(labels)}
    filts = sorted(spec['filter'].unique(), key=_filter_key)
    rows = []
    for filt in filts:
        lo, hi, _ = band(filt)
        for feat in FEATURES:
            sub = spec[(spec['filter'] == filt) & (spec['arm'] == feat)]
            for kind in ('spectra', 'change'):
                fig = _figure((16, 9))
                axes = _fp_axes(fig, top=0.9, fill=0.78)
                for sca, ax in list(axes.items()) + [(0, None)]:
                    if ax is None:
                        continue
                    s0 = sub[(sub['sca'] == sca) & (sub['epoch'] == ref)].set_index('r_px')
                    for lab in labels:
                        q = sub[(sub['sca'] == sca) & (sub['epoch'] == lab)].set_index('r_px')
                        if q.empty:
                            continue
                        lam = q.index.values / k[feat]
                        if kind == 'spectra':
                            y = q['mean'].values
                        else:
                            y = (q['mean'] - s0['mean'].reindex(q.index)).values
                        ax.plot(lam, _smooth(y, 5), color=col[lab], lw=0.9)
                    ax.axvspan(lo, hi, color='0.92', zorder=0)
                    ax.axhline(0, color='0.6', lw=0.5)
                    ax.set_title(f'SCA {sca}', fontsize=8, pad=2)
                    ax.tick_params(labelsize=6)
                from matplotlib.lines import Line2D
                fig.legend([Line2D([], [], color=col[l]) for l in labels], labels, loc='upper right',
                           fontsize=7, ncol=len(labels) // 2 + 1)
                what = ('SCA mean per epoch' if kind == 'spectra'
                        else f'SCA mean minus epoch {ref}')
                fig.suptitle(f'{filt} feature {feat}: {what} (halo units, smoothed 5 px) vs '
                             f'λ = r / {k[feat]:.1f} px/µm; grey = band', fontsize=10, x=0.4)
                _save(fig, os.path.join(out_dir, f'grating_epochs_{kind}_{filt}_{feat}.png'))
    # strengths
    for _, r_ in summ.iterrows():
        for feat in FEATURES:
            rows.append({'epoch': r_['epoch'], 'filter': r_['filter'], 'sca': int(r_['sca']),
                         'feature': feat, 'strength': r_.get(f'strength_{feat}'),
                         'strength_err': r_.get(f'strength_err_{feat}'),
                         'n_used': r_.get(f'n_used_{FEATURES[feat][0]}')})
    st = pd.DataFrame(rows)
    st0 = st[st['epoch'] == ref].set_index(['filter', 'sca', 'feature'])
    idx = pd.MultiIndex.from_frame(st[['filter', 'sca', 'feature']])
    st['ratio_to_first'] = st['strength'].values / st0['strength'].reindex(idx).values
    st['ratio_err'] = np.abs(st['ratio_to_first']) * np.hypot(
        st['strength_err'].values / st['strength'].values,
        st0['strength_err'].reindex(idx).values / st0['strength'].reindex(idx).values)
    st.to_csv(os.path.join(out_dir, 'grating_epochs_strength.csv'), index=False)
    _log(f'wrote {os.path.join(out_dir, "grating_epochs_strength.csv")} ({len(st)} rows)')
    fcol = {f: colormaps['turbo'](0.08 + 0.84 * i / max(len(filts) - 1, 1)) for i, f in enumerate(filts)}
    x = np.arange(len(labels))
    for feat in FEATURES:
        fig = _figure((16, 9))
        axes = _fp_axes(fig, top=0.9, fill=0.78)
        for sca, ax in axes.items():
            for filt in filts:
                q = st[(st['sca'] == sca) & (st['filter'] == filt) & (st['feature'] == feat)]
                q = q.set_index('epoch').reindex(labels)
                ax.errorbar(x, q['ratio_to_first'], q['ratio_err'], color=fcol[filt], lw=0.8,
                            marker='o', ms=2, elinewidth=0.5, label=filt)
            ax.axhline(1, color='0.5', lw=0.5, ls='--')
            ax.set_ylim(0.5, 1.5)
            ax.set_xticks(x)
            ax.set_xticklabels(labels, rotation=90, fontsize=6)
            ax.tick_params(labelsize=6)
            ax.set_title(f'SCA {sca}', fontsize=8, pad=2)
        axes[min(axes)].legend(fontsize=5, ncol=2, loc='lower left')
        fig.suptitle(f'feature {feat}: SCA strength (sum over the band) relative to epoch {ref}, '
                     'per filter', fontsize=10, x=0.4)
        _save(fig, os.path.join(out_dir, f'grating_epochs_strength_{feat}.png'))
    # all-SCA profiles
    fig = _figure((18, 9))
    gs = fig.add_gridspec(2, len(filts), left=0.04, right=0.99, bottom=0.08, top=0.9, wspace=0.3)
    for row, feat in enumerate(FEATURES):
        for j, filt in enumerate(filts):
            ax = fig.add_subplot(gs[row, j])
            for lab in labels:
                q = spec[(spec['filter'] == filt) & (spec['arm'] == feat) & (spec['sca'] == 0)
                         & (spec['epoch'] == lab)]
                ax.plot(q['r_px'] / k[feat], q['mean'], color=col[lab], lw=0.9, label=lab)
            lo, hi, _ = band(filt)
            ax.axvspan(lo, hi, color='0.92', zorder=0)
            ax.axhline(0, color='0.6', lw=0.5)
            ax.set_title(f'{filt} {feat}', fontsize=9)
            ax.tick_params(labelsize=6)
    fig.axes[0].legend(fontsize=5)
    fig.suptitle('All-SCA mean per epoch (halo units) vs λ', fontsize=10)
    _save(fig, os.path.join(out_dir, 'grating_epochs_all_scas.png'))


def plot_star_page(path, out, order, stamps, k):
    """Brightest stars of one SCA file: ring-residual stamp with the arms
    marked + the four arms' profiles (halo units) vs radius."""
    sca = out['sca']
    lo, hi, _ = out['band']
    r = out['r']
    n = len(order)
    ncol = 4
    nrow = int(np.ceil(n / ncol))
    fig = _figure((22, 3.6 * nrow + 0.8))
    gs = fig.add_gridspec(nrow, 2 * ncol, width_ratios=[1, 1.5] * ncol,
                          left=0.03, right=0.99, top=1 - 0.6 / (3.6 * nrow + 0.8),
                          bottom=0.4 / (3.6 * nrow + 0.8), wspace=0.3, hspace=0.35)
    angles = out['angles']
    for j, i in enumerate(order):
        rw = out['rows'][i]
        st, (cy, cx) = stamps[i]
        z = _ring_residual(st.astype(np.float32))
        ax = fig.add_subplot(gs[j // ncol, 2 * (j % ncol)])
        hh = st.shape[0]
        ax.imshow(z, origin='lower', cmap='magma', vmin=-2, vmax=6,
                  extent=[-hh, hh, -hh, hh], interpolation='nearest')
        for feat, arms in FEATURES.items():
            _arm_lines(ax, {a: angles[a] for a in arms}, k[feat] * lo, k[feat] * hi,
                       ls='-', alpha=0.5)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title(f'#{i}  x={rw["x"]:.0f} y={rw["y"]:.0f}  nsat={rw["n_sat"]}', fontsize=8)
        ax2 = fig.add_subplot(gs[j // ncol, 2 * (j % ncol) + 1])
        for feat in FEATURES:
            ax2.axvspan(k[feat] * lo, k[feat] * hi, color=FEATURE_COLORS[feat], alpha=0.12,
                        zorder=0)
        for a, arm in enumerate(ARMS):
            y = out['flux'][i, a] / rw['halo'] if rw['halo'] and rw['halo'] > 0 else \
                out['flux'][i, a] * np.nan
            ax2.plot(_bin(r, 2), _bin(y, 2), lw=0.8, color=FEATURE_COLORS[arm[0]],
                     ls='-' if arm[1] == '1' else '--', label=arm)
        ax2.axhline(0, color='0.5', lw=0.5)
        prof = out['flux'][i] / rw['halo'] if rw['halo'] and rw['halo'] > 0 else None
        if prof is not None and np.isfinite(prof).sum() > 10:
            p2, p98 = np.nanpercentile(prof, [2, 98])
            pad = 0.15 * (p98 - p2) + 1e-6
            ax2.set_ylim(min(p2, 0) - pad, p98 + pad)     # neighbours' spikes leave the box
        ax2.tick_params(labelsize=7)
        if j == 0:
            ax2.legend(fontsize=7, ncol=2)
        if j // ncol == nrow - 1:
            ax2.set_xlabel('r (px)', fontsize=8)
    fig.suptitle(f'{out["label"]} SCA {sca:02d}: brightest saturated stars '
                 f'(stamp: residual from the ring mean, σ units; profiles: halo units per px; '
                 'shaded = band at k = ' + ', '.join(f'{f} {v:.0f}' for f, v in k.items()) + ' px/µm)', fontsize=10)
    _save(fig, path, dpi=80)


def _fp_axes(fig, left=0.03, right=0.99, bottom=0.05, top=0.90, fill=0.80):
    """One axes per SCA at its WFI focal-plane position (roman_phot layout)."""
    from roman_phot import _WFI_SCA_LAYOUT
    size = 40.88
    xs = [v[0] for v in _WFI_SCA_LAYOUT.values()]
    ys = [v[1] for v in _WFI_SCA_LAYOUT.values()]
    x0, x1 = min(xs) - size / 2, max(xs) + size / 2
    y0, y1 = min(ys) - size / 2, max(ys) + size / 2
    sx = (right - left) / (x1 - x0)
    sy = (top - bottom) / (y1 - y0)
    axes = {}
    for sca, (cx, cy, _) in _WFI_SCA_LAYOUT.items():
        w, h = size * fill * sx, size * fill * sy
        axes[sca] = fig.add_axes((left + (cx - x0) * sx - w / 2,
                                  bottom + (cy - y0) * sy - h / 2, w, h))
    return axes


def _nbin(filt):
    """Radial bin (px) for the plotted means: ~2 px per µm of pivot, so the
    bins are about the same width in λ in every filter."""
    return max(1, int(round(2 * band(filt)[2])))


def _binned(x, mean, err, n):
    """Binned x, mean and error (errors of n radii added in quadrature / n)."""
    if n <= 1:
        return x, mean, err
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        return _bin(x, n), _bin(mean, n), np.sqrt(_bin(err ** 2, n) / n)


def _ylim(curves):
    """y range for binned mean curves: a little below 0 to 1.5x the median
    of their maxima (single noisy curves may leave the box)."""
    tops = [np.nanmax(y) for y in curves if np.isfinite(y).any()]
    lows = [np.nanmin(y) for y in curves if np.isfinite(y).any()]
    p = max(np.median(tops) if tops else 0.0, 1e-6)
    lo = max(min(np.median(lows) if lows else 0.0, -0.1 * p), -0.6 * p)
    return lo - 0.15 * p, 1.5 * p


def plot_mosaic(path, filt, c, k_feat, max_stars=80):
    """18 SCA panels in focal-plane layout: each star's feature profile
    (thin, 3-px bins) and the SCA weighted mean (thick, ±1σ band)."""
    lo, hi, _ = band(filt)
    fig = _figure((22, 13.5))
    axes = _fp_axes(fig)
    nb = _nbin(filt)
    curves = {}
    for sca in axes:
        for feat in FEATURES:
            mean, err, _, _ = mean_profile(c, feat, sca)
            curves[(sca, feat)] = _binned(c['r'] / k_feat[feat], mean, err, nb)
    ylo, yhi = _ylim([v[1] for v in curves.values()])
    per_star = {f: star_feature(c, f) for f in FEATURES}
    halo = np.array([rw['halo'] or 0 for rw in c['rows']], float)
    for sca, ax in axes.items():
        m = np.flatnonzero(c['sca'] == sca)
        ax.axvspan(lo, hi, color='0.92', zorder=0)
        ax.axhline(0, color='0.6', lw=0.5)
        if m.size == 0:
            ax.text(0.5, 0.5, 'no data', transform=ax.transAxes, ha='center')
        nuse = {}
        for feat in FEATURES:
            lam = c['r'] / k_feat[feat]
            ai = _arms_idx(feat)
            u = m[c['use'][m][:, ai].any(axis=1)]
            nuse[feat] = u.size
            top = u[np.argsort(-np.nan_to_num(halo[u]))][:max_stars]
            if top.size:
                ax.plot(_bin(lam, 3 * nb), _bin(per_star[feat][top], 3 * nb).T, lw=0.4,
                        alpha=0.18, color=FEATURE_COLORS[feat])
            x, mean, err = curves[(sca, feat)]
            ax.fill_between(x, mean - err, mean + err, color=FEATURE_COLORS[feat],
                            alpha=0.3, lw=0)
            ax.plot(x, mean, lw=1.6, color=FEATURE_COLORS[feat])
        ax.set_ylim(ylo, yhi)
        ax.set_xlim(c['r'][0] / min(k_feat.values()), c['r'][-1] / max(k_feat.values()))
        ax.tick_params(labelsize=7)
        ax.set_title(f'SCA {sca:02d}   A: {nuse.get("A", 0)}  B: {nuse.get("B", 0)} stars',
                     fontsize=9)
    from matplotlib.lines import Line2D
    handles = [Line2D([], [], color=FEATURE_COLORS[f], lw=1.6,
                      label=f'{f} ({ARMS[FEATURES[f][0]]:.0f}°/{ARMS[FEATURES[f][1]]:.0f}°) '
                            f'SCA mean, k={k_feat[f]:.1f} px/µm') for f in FEATURES]
    handles += [Line2D([], [], color='0.4', lw=0.5, alpha=0.6,
                       label=f'single stars ({3 * nb}-px bins; means: {nb}-px bins)')]
    fig.legend(handles=handles, loc='upper right', fontsize=9, ncol=3, frameon=False)
    fig.suptitle(f'{filt}: grating spectra in saturated-star wings, per SCA '
                 f'(x: λ = r / k in µm; y: flux per radial px / halo level; grey = filter band)',
                 x=0.03, ha='left', fontsize=12)
    _save(fig, path)


def plot_sca(path, filt, c, d, sca, k_feat):
    """One SCA: stacked residual image with the arms + each arm's profiles."""
    lo, hi, _ = band(filt)
    fi = [i for i, f in enumerate(d['files']) if f['sca'] == sca]
    fig = _figure((19, 8.5))
    gs = fig.add_gridspec(2, 3, width_ratios=[1.25, 1, 1], left=0.04, right=0.99,
                          bottom=0.08, top=0.9, wspace=0.22, hspace=0.3)
    ax = fig.add_subplot(gs[:, 0])
    angles = {a: ARMS[a] for a in ARMS}
    if fi:
        f0 = d['files'][fi[0]]
        angles = f0['angles']
        img = d['stacks'][fi[0]].astype(np.float32)
        H = img.shape[0] // 2
        rr = int(min(H, c['r'][-1] + 20))
        ax.imshow(img[H - rr:H + rr + 1, H - rr:H + rr + 1], origin='lower', cmap='magma',
                  vmin=-2, vmax=6, extent=[-rr - .5, rr + .5, -rr - .5, rr + .5],
                  interpolation='nearest')
        for feat in FEATURES:
            sub = {a: v for a, v in angles.items() if a[0] == feat}
            _arm_lines(ax, sub, k_feat[feat] * lo, k_feat[feat] * hi, ls=':', alpha=0.9)
        ax.set_title(f'median of {f0["n_stack"]} brightest stars, minus ring mean (σ units)',
                     fontsize=9)
        ax.set_xlabel('Δx (px)')
        ax.set_ylabel('Δy (px)')
    halo = np.array([rw['halo'] or 0 for rw in c['rows']], float)
    m = np.flatnonzero(c['sca'] == sca)
    nb = _nbin(filt)
    curves = {}
    for arm in ARMS:
        mean, err, med, n = mean_profile(c, arm, sca)
        x, mb, eb = _binned(c['r'] / k_feat[arm[0]], mean, err, nb)
        curves[arm] = (x, mb, eb, _bin(med, nb) if nb > 1 else med)
    ylo, yhi = _ylim([v[1] for v in curves.values()])
    for a, arm in enumerate(ARMS):
        axp = fig.add_subplot(gs[a // 2, 1 + a % 2])
        k = k_feat[arm[0]]
        lam = c['r'] / k
        u = m[c['use'][m, a]]
        top = u[np.argsort(-np.nan_to_num(halo[u]))][:120]
        axp.axvspan(lo, hi, color='0.92', zorder=0)
        axp.axhline(0, color='0.6', lw=0.5)
        if top.size:
            axp.plot(_bin(lam, 3 * nb), _bin(c['nf'][top, a], 3 * nb).T, lw=0.4,
                     alpha=0.2, color=FEATURE_COLORS[arm[0]])
        x, mean, err, med = curves[arm]
        axp.fill_between(x, mean - err, mean + err, color=FEATURE_COLORS[arm[0]],
                         alpha=0.3, lw=0)
        axp.plot(x, mean, lw=1.8, color=FEATURE_COLORS[arm[0]], label='weighted mean')
        axp.plot(x, med, lw=0.9, color='k', ls='--', label='median')
        axp.set_ylim(ylo, yhi)
        axp.set_title(f'arm {arm} at {angles[arm]:.1f}°: {u.size} stars', fontsize=10)
        axp.set_xlabel('λ = r / k (µm)')
        if a % 2 == 0:
            axp.set_ylabel('flux per radial px / halo')
        if a == 0:
            axp.legend(fontsize=8)
    fig.suptitle(f'{filt} SCA {sca:02d}: {m.size} saturated stars, '
                 f'{int(c["use"][m].any(axis=1).sum())} with a usable arm '
                 f'(thin = single stars, {3 * nb}-px bins; means in {nb}-px bins; '
                 f'grey = filter band)', fontsize=12)
    _save(fig, path, dpi=90)


def powerlaw_fit(lam, y, err, clip=3.0, iters=5):
    """y = A (lam / 1 µm)^-p by weighted least squares in log-log over the
    positive points, clipped at `clip` sigma; (A, p, p_err, n used)."""
    ok = np.isfinite(lam) & np.isfinite(y) & np.isfinite(err) & (y > 0) & (err > 0)
    if ok.sum() < 5:
        return np.nan, np.nan, np.nan, 0
    x, ly, w = np.log(lam[ok]), np.log(y[ok]), (y[ok] / err[ok]) ** 2
    keep = np.ones(x.size, bool)
    for _ in range(iters):
        A = np.column_stack([np.ones(keep.sum()), x[keep]])
        c, *_ = np.linalg.lstsq(A * np.sqrt(w[keep])[:, None], ly[keep] * np.sqrt(w[keep]),
                                rcond=None)
        res = (ly - (c[0] + c[1] * x)) * np.sqrt(w)
        s = 1.4826 * np.median(np.abs(res[keep]))
        new = np.abs(res) < clip * max(s, 1e-9)
        if new.sum() < 5 or (new == keep).all():
            break
        keep = new
    A = np.column_stack([np.ones(keep.sum()), x[keep]]) * np.sqrt(w[keep])[:, None]
    cov = np.linalg.pinv(A.T @ A) * max(s, 1e-9) ** 2
    return float(np.exp(c[0])), float(-c[1]), float(np.sqrt(cov[1, 1])), int(keep.sum())


def plot_all_filters(path, combos, k_feat):
    """All-SCA average per filter vs wavelength; divided by the filter
    throughput (grating efficiency x stellar SED, up to normalisation) with
    a power law A λ^-p fitted over all filters; and the ratio to that power
    law (features stand out of the smooth trend). Writes the fits to
    grating_powerlaw.csv next to the plot."""
    from matplotlib import colormaps
    from roman_ice import throughput
    filts = sorted(combos, key=_filter_key)
    cmap = colormaps['viridis']
    cols = {f: cmap(i / max(len(filts) - 1, 1) * 0.9) for i, f in enumerate(filts)}
    fig = _figure((22, 9))
    gs = fig.add_gridspec(2, 3, left=0.05, right=0.99, bottom=0.08, top=0.9,
                          hspace=0.3, wspace=0.2)
    fits = []
    for row, feat in enumerate(FEATURES):
        ax1 = fig.add_subplot(gs[row, 0])
        ax2 = fig.add_subplot(gs[row, 1])
        ax3 = fig.add_subplot(gs[row, 2])
        curves = {}
        for f in filts:
            c = combos[f]
            lam = c['r'] / k_feat[feat]
            mean, err, _, _ = mean_profile(c, feat)
            ax1.fill_between(lam, mean - err, mean + err, color=cols[f], alpha=0.25, lw=0)
            ax1.plot(lam, mean, color=cols[f], lw=1.3, label=f)
            tl, tt = throughput(f)
            t = np.interp(lam, tl, tt / tt.max(), left=0, right=0)
            ok = t > 0.5
            with np.errstate(all='ignore'):
                curves[f] = (lam[ok], (mean / t)[ok], (err / t)[ok])
            ax2.plot(*curves[f][:2], color=cols[f], lw=1.3, label=f)
        allc = [np.concatenate([v[j] for v in curves.values()]) for j in range(3)] \
            if curves else [np.array([])] * 3
        A, pw, pw_err, n = powerlaw_fit(*allc)
        fits.append({'feature': feat, 'A_at_1um': A, 'p': pw, 'p_err': pw_err, 'n_points': n,
                     'filters': ' '.join(filts)})
        if np.isfinite(pw):
            lg = np.linspace(min(allc[0]), max(allc[0]), 200)
            ax2.plot(lg, A * lg ** -pw, color='k', lw=1.2, ls='--',
                     label=f'A λ^-p, p = {pw:.2f} ± {pw_err:.2f}')
            for f, (lam, y, e) in curves.items():
                with np.errstate(all='ignore'):
                    ax3.plot(lam, y / (A * lam ** -pw), color=cols[f], lw=1.3, label=f)
            ax3.axhline(1, color='0.4', lw=0.8, ls='--')
        for ax in (ax1, ax2, ax3):
            ax.set_xlabel('λ = r / k (µm)')
        for ax in (ax1, ax2):
            ax.axhline(0, color='0.6', lw=0.5)
        ax1.set_ylabel('flux per radial px / halo')
        ax2.set_ylabel('… / throughput (T > 50 % of peak)')
        ax3.set_ylabel('… / power law')
        ax1.set_title(f'feature {feat} (arms {", ".join(FEATURES[feat])}), '
                      f'k = {k_feat[feat]:.1f} px/µm, all SCAs', fontsize=10)
        ax2.set_title(f'feature {feat} divided by the filter throughput', fontsize=10)
        ax3.set_title(f'feature {feat}: ratio to the power law (p = {pw:.2f})', fontsize=10)
        ax1.legend(fontsize=8, ncol=4)
        ax2.legend(fontsize=8)
    fig.suptitle('Grating spectra: weighted mean over all stars and SCAs per filter. '
                 'Halo levels are measured at 20-30 px per µm of the pivot, so the '
                 'scale between filters is approximate (and so is p).', fontsize=11)
    _save(fig, path)
    _write_csv(os.path.join(os.path.dirname(path), 'grating_powerlaw.csv'), fits)


def plot_dispersion(path, combos, k_feat, disp_rows):
    """Half-level edges of each feature vs the band edges (a grating: r = k λ
    through the origin), and the all-SCA profiles with the edges marked."""
    filts = sorted(combos, key=_filter_key)
    fig = _figure((17, 8))
    gs = fig.add_gridspec(1, 3, width_ratios=[1, 1.2, 1.2], left=0.05, right=0.98,
                          bottom=0.09, top=0.88, wspace=0.25)
    ax = fig.add_subplot(gs[0])
    lmax = 0.0
    for j, feat in enumerate(FEATURES):
        rr = [dr for dr in disp_rows if dr['feature'] == feat and dr['filter'] != 'all']
        col = FEATURE_COLORS[feat]
        red = [dr for dr in rr if dr.get('r_red_px')]
        blue = [dr for dr in rr if dr.get('r_blue_px')]
        ax.errorbar([dr['lam_hi_um'] for dr in red], [dr['r_red_px'] for dr in red],
                    yerr=[dr.get('r_red_err') or 0 for dr in red], fmt='o', ms=7,
                    color=col, label=f'{feat}: red edge')
        ax.errorbar([dr['lam_lo_um'] for dr in blue], [dr['r_blue_px'] for dr in blue],
                    yerr=[dr.get('r_blue_err') or 0 for dr in blue], fmt='s', ms=6,
                    mfc='none', color=col, label=f'{feat}: blue edge')
        lmax = max([lmax] + [dr['lam_hi_um'] for dr in rr])
        x = np.array([0.0, lmax * 1.05])
        ax.plot(x, k_feat[feat] * x, color=col, lw=0.8, ls='--',
                label=f'{feat}: r = {k_feat[feat]:.1f} px/µm × λ')
    for dr in disp_rows:
        if dr['filter'] != 'all' and dr['feature'] == 'A' and dr.get('r_red_px'):
            ax.annotate(dr['filter'], (dr['lam_hi_um'], dr['r_red_px']), fontsize=7,
                        xytext=(5, -10), textcoords='offset points')
    ax.set_xlim(0, lmax * 1.05)
    ax.set_ylim(0, None)
    ax.set_xlabel('band edge λ (µm, half maximum of the throughput)')
    ax.set_ylabel('feature edge r (px, half of the in-band level)')
    ax.set_title('feature edges vs band edges (k from the red edges)', fontsize=10)
    ax.legend(fontsize=8)
    for j, feat in enumerate(FEATURES):
        axp = fig.add_subplot(gs[1 + j])
        for i, f in enumerate(filts):
            c = combos[f]
            mean, err, _, _ = mean_profile(c, feat)
            dr = next((x for x in disp_rows if x['feature'] == feat and x['filter'] == f), {})
            sm = _smooth(mean)
            pk = np.nanmax(sm) if np.isfinite(sm).any() else 1.0
            pk = pk if pk > 0 else 1.0
            axp.plot(c['r'], mean / pk + i, color='0.75', lw=0.6)
            axp.plot(c['r'], sm / pk + i, color='0.15', lw=1.0)
            lo, hi, _ = band(f)
            axp.plot([k_feat[feat] * lo, k_feat[feat] * hi], [i - 0.12] * 2,
                     color='0.6', lw=3, solid_capstyle='butt')
            for key in ('r_blue_px', 'r_red_px'):
                if dr.get(key):
                    axp.plot([dr[key]] * 2, [i - 0.2, i + 0.8], color=FEATURE_COLORS[feat],
                             lw=1.2)
            axp.text(c['r'][-1] + 3, i, f, fontsize=8, va='bottom')
        axp.set_xlabel('r (px)')
        axp.set_yticks([])
        axp.set_title(f'feature {feat}: all-SCA profile (peak = 1, offset); '
                      'grey bar = band × k, ticks = edges', fontsize=10)
    fig.suptitle('Radius scale: a grating puts wavelength λ at r = k λ', fontsize=12)
    _save(fig, path)


def plot_stats(path, sca_rows):
    """Filter x SCA tables: saturated stars, usable stars, stars with the
    feature at SNR >= 3."""
    filts = sorted({s['filter'] for s in sca_rows}, key=_filter_key)
    keys = [('n_saturated', 'saturated stars (>= min-sat px)'),
            ('n_usable', 'usable (halo + an arm on the SCA)'),
            ('n_detected_A', 'feature A at SNR >= 3'),
            ('n_detected_B', 'feature B at SNR >= 3')]
    fig = _figure((17, 2.2 + 0.45 * len(filts) * 2))
    gs = fig.add_gridspec(2, 2, left=0.05, right=0.99, bottom=0.06, top=0.9,
                          hspace=0.35, wspace=0.08)
    by = {(s['filter'], s['sca']): s for s in sca_rows}
    for j, (key, title) in enumerate(keys):
        ax = fig.add_subplot(gs[j // 2, j % 2])
        M = np.array([[by.get((f, s), {}).get(key, np.nan) for s in range(1, N_SCA + 1)]
                      for f in filts], float)
        ax.imshow(M, cmap='Blues', aspect='auto', vmin=0, vmax=np.nanmax(M) * 1.15 or 1)
        for (yi, xi), v in np.ndenumerate(M):
            if np.isfinite(v):
                ax.text(xi, yi, f'{int(v)}', ha='center', va='center', fontsize=7,
                        color='white' if v > 0.6 * np.nanmax(M) else 'black')
        ax.set_xticks(range(N_SCA))
        ax.set_xticklabels([str(s) for s in range(1, N_SCA + 1)], fontsize=8)
        ax.set_yticks(range(len(filts)))
        ax.set_yticklabels(filts if j % 2 == 0 else [], fontsize=8)
        tot = int(np.nansum(M))
        ax.set_title(f'{title}: {tot} in total', fontsize=10)
        ax.set_xlabel('SCA')
    fig.suptitle('Stars per filter and SCA', fontsize=12)
    _save(fig, path)


def make_plots(out_dir, data, combos, k_feat, disp_rows, sca_rows, ranges):
    os.makedirs(os.path.join(out_dir, 'sca'), exist_ok=True)
    for filt, c in combos.items():
        plot_mosaic(os.path.join(out_dir, f'grating_mosaic_{filt}.png'), filt, c, k_feat)
        for sca in sorted(np.unique(c['sca'])):
            plot_sca(os.path.join(out_dir, 'sca', f'grating_{filt}_sca{sca:02d}.png'),
                     filt, c, data[filt], int(sca), k_feat)
    plot_all_filters(os.path.join(out_dir, 'grating_all_filters.png'), combos, k_feat)
    plot_dispersion(os.path.join(out_dir, 'grating_dispersion.png'), combos, k_feat,
                    disp_rows)
    plot_stats(os.path.join(out_dir, 'grating_stats.png'), sca_rows)


@roman_cmdlog.logged('roman-psf-grating')
def main(argv=None):
    import roman_mast
    ap = argparse.ArgumentParser(
        description=__doc__.split('\n\n')[0],
        formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    roman_mast.add_list_data_args(ap)
    ap.add_argument('--scas', default=None, help='SCAs, e.g. 1,10 or 1-6 (default all)')
    ap.add_argument('--filters', default=None,
                    help='Comma-separated filters to keep (client-side), e.g. F062,F158')
    ap.add_argument('--out-dir', required=True, help='Output folder')
    ap.add_argument('--workers', type=int, default=2,
                    help='SCA files read and measured at once (threads; ~0.6 GB each)')
    ap.add_argument('--min-sat', type=int, default=4,
                    help='Minimum SATURATED pixels for a star (default 4)')
    ap.add_argument('--width', type=int, default=4,
                    help='Half width (px) of the strip along each arm (default 4)')
    ap.add_argument('--bg-mode', choices=('ring', 'box', 'side'), default='ring',
                    help="Background: 'ring' = median of the full circle around the star at "
                         "each radius (default); 'box' = mean of the strip over the last --bg-box "
                         "radii; 'side' = median of side strips at each radius")
    ap.add_argument('--spike-center-min', type=int, default=SPIKE_CENTER_MIN,
                    help='Stars with at least this many saturated px get their centre from where '
                         f'the diffraction spikes cross (default {SPIKE_CENTER_MIN}; 0 = off)')
    ap.add_argument('--halo-term', choices=('none', 'red', 'outside'), default='none',
                    help="Also subtract alpha x the star's halo profile (ring median - sky) "
                         "from each arm, alpha fitted on radii outside the band: 'red' = "
                         "beyond 1.1 x k x the red edge, 'outside' = also inside 0.9 x k x "
                         "the blue edge (the inner bumps then pull alpha; default none)")
    ap.add_argument('--bg-box', type=int, default=BG_BOX,
                    help=f'Length (px) of the end-of-spectrum background box (default {BG_BOX})')
    ap.add_argument('--bg-in', type=int, default=5,
                    help='Inner offset (px) of the background side strips (default 5)')
    ap.add_argument('--bg-out', type=int, default=9,
                    help='Outer offset (px) of the background side strips (default 9)')
    ap.add_argument('--k', type=float, default=K_DEFAULT,
                    help=f'Starting radius scale of feature A, px per µm (default {K_DEFAULT}): sets '
                         'the extracted radii and the band used to measure the arm angles')
    ap.add_argument('--r-max', type=float, default=None, metavar='PX',
                    help='Extract every arm out to at least this radius (px), e.g. 300 to '
                         'look for features beyond the default band window')
    ap.add_argument('--k-b', type=float, default=K_DEFAULT_B,
                    help=f'Starting radius scale of feature B, px per µm (default {K_DEFAULT_B})')
    ap.add_argument('--r-min', type=float, default=None, metavar='PX',
                    help='Start every arm at this radius (px) instead of 0.4 x k x the blue edge')
    ap.add_argument('--r-min-frac', type=float, default=None, metavar='F',
                    help=f'Start each filter\'s arms at F x k x its blue half-max edge (default '
                         f'{R_RANGE[0]}): an inner radius that scales with the filter, e.g. 0.85 to '
                         'skip the inner k ~ 105 px/µm streaks (--r-min wins when both are given)')
    ap.add_argument('--angles', default=None, metavar='A1,A2,B1,B2',
                    help='Arm angles in deg, counter-clockwise from detector +x '
                         '(default ' + ','.join(f'{v:g}' for v in ARMS.values()) + ')')
    ap.add_argument('--no-fit-angles', action='store_true',
                    help='Extract along the nominal / --angles values instead of the best-fit '
                         'angle of each arm on each SCA file (default: fit, searching ±4° '
                         'around them on the stacked residual image)')
    ap.add_argument('--star-plots', type=int, default=STAR_PLOTS,
                    help=f'Brightest stars per SCA file drawn in stars/ (default '
                         f'{STAR_PLOTS}; 0 = none; not redrawn by --replot)')
    ap.add_argument('--check-plots', type=int, default=CHECK_PLOTS,
                    help=f'Strip-check pages per SCA file in check/ (default {CHECK_PLOTS}; '
                         'stars spread over the brightest quarter; 0 = none)')
    ap.add_argument('--check-at', action='append', metavar='X,Y',
                    help='Also draw a check page for the saturated star nearest this detector '
                         'position (0-based px, within 30 px; repeatable; every file with --scas)')
    ap.add_argument('--work-dir', default=None, metavar='DIR',
                    help='Folder for the files written by rename: files.json, parts/, '
                         'angles.json (default --out-dir). Use local or scratch disk when '
                         '--out-dir is on a Mountpoint-S3 mount, which cannot rename; the merged '
                         'spectra, tables and plots still go to --out-dir')
    ap.add_argument('--slurm-array', action='store_true',
                    help='SLURM array task: measure only file number $SLURM_ARRAY_TASK_ID '
                         '(see --count) and save it to --out-dir/parts/')
    ap.add_argument('--task', type=int, default=None,
                    help='File index for --slurm-array when not under SLURM')
    ap.add_argument('--count', action='store_true',
                    help='Print the number of SCA files (the --array size is 0..N-1) and exit')
    ap.add_argument('--merge', action='store_true',
                    help='Join the --slurm-array parts into spectra_*.npz, then combine + plot')
    ap.add_argument('--fit-sca-angles', action='store_true',
                    help='After the --slurm-array pass: fit one A and one B angle per SCA over '
                         f'all filters in --out-dir/parts/, write {ANGLES_JSON} and exit')
    ap.add_argument('--angles-file', default=None, metavar='JSON',
                    help=f'Per-SCA angles ({ANGLES_JSON} from --fit-sca-angles) used for every '
                         'file of that SCA instead of a per-file fit; --slurm-array / --merge '
                         'then use --out-dir/parts_sca_angles/')
    ap.add_argument('--compare', nargs='+', metavar='DIR', default=None,
                    help='Compare finished runs (one per pass, in time order): spectra per SCA '
                         'per epoch, change from the first, strength vs epoch; writes to --out-dir')
    ap.add_argument('--traces', type=float, nargs='?', const=0.0, default=None,
                    metavar='MIN_SNR',
                    help='Also write traces/grating_traces_{FILTER}.csv.gz: one row per star, arm '
                         'and radius around each feature (star centre and trace point in SCA '
                         'pixels, λ, flux and error in DN/s and halo units); only stars whose '
                         'feature SNR >= MIN_SNR (default all used arms). Works with --replot')
    ap.add_argument('--replot', action='store_true',
                    help='Only combine + plot from the spectra_*.npz in --out-dir')
    args = ap.parse_args(argv)
    if args.filters:
        args.filters = {f.strip().upper() for f in args.filters.split(',') if f.strip()}
    if args.compare:
        compare_epochs(args.compare, args.out_dir)
        return
    if args.replot:
        report(args.out_dir, args)
        return
    if args.fit_sca_angles:
        fit_sca_angles(args)
        return
    if args.merge:
        merge_parts(args)
        return
    if args.program is None and not args.visit_id and not args.l2_dir:
        ap.error('give --program / --visit-id (MAST) or --l2-dir')
    (run_array_task if args.slurm_array else run)(args)


if __name__ == '__main__':
    main()
