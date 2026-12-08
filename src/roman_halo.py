#!/usr/bin/env python
"""Remove the halos of saturated stars from L2 SCA images (issue #170).

Each saturated star's halo, diffraction spikes and grating streaks are
modelled empirically, star by star, in polar coordinates about the star
and subtracted down to the local background. No PSF model is assumed, so
the same code works in every filter and at any brightness. The point is
cosmetic (mosaics, finding charts, faint sources next to bright stars);
the per-star profiles it writes are a first look at how well one common
bright-PSF model could do the same job.

Per star (brightest first; `--iterations` passes, each star refitted on the
image minus every other star's model):

1. Centre from point symmetry of the unsaturated wings (roman-psf-grating).
   Saturated blobs within 3 r_sat of a star ten times larger are fragments
   of it (spikes, rings), not stars.
2. Local background: a plane fitted (clipped least squares) to the ring
   r_cap..r_cap + 40 px; r_cap = `--extent` x the saturated radius
   (r_sat = sqrt(n_sat / pi)), at most `--r-max`.
3. Polar image: bilinear samples on rings 1 px apart, `--arc-px` px apart
   along each ring, in radial bands (r_b = 1.5 r_a) with their own number
   of angles. Bad DQ and other stars' saturated cores are left out.
4. Model = ring profile + angular term. Ring profile: clipped median of each
   ring. Angular term: polar image minus the ring profile, median-filtered
   along r only (`--smooth-r` px, `--smooth-frac` x r near the core), so
   radial features (spikes, grating streaks) stay sharp in the model and
   compact sources do not get in. Compact sources (samples `--src-sigma`
   above a full-length radial median, singly or in a ~3 x 4 px box, and
   above the model's own level there, so ripples along a spike are not
   taken for sources) are masked `--src-grow` px around and the model is
   refitted, twice. The angular term is shrunk by A^2 / (A^2 + s^2), s its
   noise, so where there is no structure it adds no noise.
5. The model is tapered to zero over the last 20 % of r_cap, mapped back to
   the pixels between the inner radius (first ring with half its samples
   good) and r_cap, and subtracted.

    # 1055 (M13) SCA 9, one F213 exposure, from MAST
    roman-halo --program 1055 --execution-plan 1 --pass 1 --observation 1 \\
        --exposure 1 --scas 9 --out-dir halo_1055

    # Local L2 files (e.g. from roman-asdf)
    roman-halo --l2-dir /data/roman/01055/l2 --program 1055 --scas 9 --out-dir halo_1055

Outputs in --out-dir (tag = {visit_id}_{exposure}_{filter}_sca{NN}):
    {tag}_halo.fits     CLEAN (data - model; core pixels NaN unless
                        --core-fill keep), MODEL (DN/s), MASK (1 modelled,
                        2 core not modelled), with the SCA's SIP WCS
    {tag}_halo.png      before / model / after for the whole SCA
    {tag}_stars.png     the brightest stars: before / after stamps and the
                        ring-median profile before and after (sky sigma)
    halo_stars.csv      one row per star: centre, saturated pixels, radii,
                        background plane, halo level, residual statistics
                        before and after per radial zone
    halo_profiles.csv   per star, ring medians (DN/s above the background)
                        before and after in log-spaced radius bins
    halo_profiles.png   every star's profile divided by its level at
                        10 r_sat (does one shape fit all stars?)
"""

import argparse
import csv
import os
import sys
import warnings
from concurrent.futures import ThreadPoolExecutor, as_completed

import numpy as np

import roman_cmdlog

SATURATED = 2
DEFAULTS = {
    'min_sat': 4,          # saturated pixels for a star
    'extent': 60.0,        # r_cap = extent x r_sat
    'r_min': 40.0,         # r_cap at least this (px)
    'r_max': 3000.0,       # r_cap at most this (px)
    'arc_px': 0.5,         # sample spacing along a ring (px)
    'smooth_r': 21,        # radial median window (px), at large r
    'smooth_theta': 1,     # angular median window (samples)
    'smooth_frac': 0.1,    # radial window at most this x the radius
    'src_sigma': 3.0,      # compact sources: this far above the model
    'src_grow': 3.0,       # ... masked out to this many px around
    'iterations': 2,
    'floor': 0.05,         # r_halo: ring median below this x sky sigma
    'frag_radius': 3.0,    # fragments: within this x r_sat of a star
    'frag_ratio': 10.0,    # ... and this many times smaller
    'core_fill': 'nan',
}
BG_WIDTH = 40              # background ring width (px) beyond r_cap
TAPER = 0.2                # model tapered to 0 over the last 20 % of r_cap
BAND_RATIO = 1.5           # polar bands: r_b = 1.5 r_a
CLIP = 3.0
ZONES = (('inner', 1.0, 3.0), ('mid', 3.0, 10.0), ('outer', 10.0, 30.0))  # x r_sat
STAR_PLOTS = 6


def _log(msg):
    print(f'[halo] {msg}', file=sys.stderr, flush=True)


def _bad_bits():
    from roman_fits import STACK_BAD_BITS
    return int(STACK_BAD_BITS) | SATURATED


# ---------------------------------------------------------------------------
# Small robust statistics
# ---------------------------------------------------------------------------

def _clipped_median(a, axis=-1, clip=CLIP, iters=3):
    """Median and 1.4826 MAD along `axis` after `iters` rounds of clipping at
    `clip` sigma (NaN = missing)."""
    a = np.array(a, dtype=np.float32, copy=True)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        for _ in range(iters):
            med = np.nanmedian(a, axis=axis, keepdims=True)
            mad = 1.4826 * np.nanmedian(np.abs(a - med), axis=axis, keepdims=True)
            a[np.abs(a - med) > clip * np.maximum(mad, 1e-12)] = np.nan
        med = np.nanmedian(a, axis=axis)
        mad = 1.4826 * np.nanmedian(np.abs(a - np.expand_dims(med, axis)), axis=axis)
    return med, mad


def sky_stats(img, good, step=4):
    """Clipped median and pixel sigma of the whole SCA (every `step`th px)."""
    v = img[::step, ::step][good[::step, ::step] > 0]
    med, mad = _clipped_median(v[None, :], axis=1)
    return float(med[0]), float(mad[0])


def _nan_median_filter(a, size, fill_block):
    """Median filter that tolerates NaN: NaNs are first filled with the
    median of their (fill_block) block, then any left with 0. Axis 1 wraps
    (angle), axis 0 does not (radius)."""
    from scipy import ndimage
    a = np.asarray(a, np.float32)
    bad = ~np.isfinite(a)
    if bad.any():
        by, bx = fill_block
        ny, nx = -(-a.shape[0] // by), -(-a.shape[1] // bx)
        pad = np.full((ny * by, nx * bx), np.nan, np.float32)
        pad[:a.shape[0], :a.shape[1]] = a
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)
            blk = np.nanmedian(pad.reshape(ny, by, nx, bx), axis=(1, 3))
        blk = np.nan_to_num(blk, nan=0.0)
        up = np.repeat(np.repeat(blk, by, 0), bx, 1)[:a.shape[0], :a.shape[1]]
        a = np.where(bad, up, a)
    # median_filter takes one mode for every axis: wrap the angle by hand
    p = size[1] // 2 + 1
    a = np.concatenate([a[:, -p:], a, a[:, :p]], axis=1)
    return ndimage.median_filter(a, size=size, mode='nearest')[:, p:-p]


# ---------------------------------------------------------------------------
# Stars
# ---------------------------------------------------------------------------

def find_stars(dq, min_sat, frag_radius=DEFAULTS['frag_radius'],
               frag_ratio=DEFAULTS['frag_ratio']):
    """Saturated stars [(y, x, n_sat)], largest first, with the saturated
    fragments of bigger stars (spike and ring pieces) folded into them."""
    from roman_psf_grating import find_saturated
    blobs = find_saturated(dq, min_sat)
    stars = []
    for y, x, n in blobs:
        frag = False
        for ys, xs, ns in stars:
            if ns >= frag_ratio * n and \
                    np.hypot(y - ys, x - xs) <= frag_radius * np.sqrt(ns / np.pi):
                frag = True
                break
        if not frag:
            stars.append((y, x, n))
    return stars


def fit_plane(img, good, yc, xc, r1, r2):
    """(b0, by, bx, n): background plane b0 + by dy + bx dx fitted to the
    good pixels in the ring r1..r2 (clipped at 3 sigma, 3 rounds)."""
    H, W = img.shape
    R = int(np.ceil(r2)) + 1
    ya, yb = max(0, int(yc) - R), min(H, int(yc) + R + 1)
    xa, xb = max(0, int(xc) - R), min(W, int(xc) + R + 1)
    step = max(1, int(r2 // 400))
    yy, xx = np.mgrid[ya:yb:step, xa:xb:step]
    rr = np.hypot(yy - yc, xx - xc)
    m = (rr >= r1) & (rr <= r2) & (good[ya:yb:step, xa:xb:step] > 0)
    if m.sum() < 50:
        return np.nan, 0.0, 0.0, int(m.sum())
    v = img[ya:yb:step, xa:xb:step][m].astype(float)
    A = np.column_stack([np.ones(v.size), (yy[m] - yc) / max(r2, 1), (xx[m] - xc) / max(r2, 1)])
    keep = np.ones(v.size, bool)
    coef = np.array([np.median(v), 0.0, 0.0])
    for _ in range(3):
        if keep.sum() < 50:
            break
        coef, *_ = np.linalg.lstsq(A[keep], v[keep], rcond=None)
        res = v - A @ coef
        s = 1.4826 * np.median(np.abs(res[keep] - np.median(res[keep])))
        keep = np.abs(res) <= CLIP * max(s, 1e-12)
    # A full ring constrains the slope; a ring cut by the SCA edge less so,
    # but the plane is only used between r_cap and the star.
    return float(coef[0]), float(coef[1] / max(r2, 1)), float(coef[2] / max(r2, 1)), int(keep.sum())


def _bands(r_in, r_cap):
    """Radial bands [(r_a, r_b)] from r_in to r_cap, r_b = 1.5 r_a."""
    out, a = [], float(r_in)
    while a < r_cap:
        b = min(r_cap, max(a + 8.0, a * BAND_RATIO))
        out.append((a, b))
        a = b
    return out


def _polar(img, good, yc, xc, r, n_theta):
    """Samples (n_r, n_theta) on rings r about (yc, xc); NaN where any of
    the four bilinear neighbours is bad or off the SCA."""
    from scipy import ndimage
    th = (np.arange(n_theta) + 0.5) * (2 * np.pi / n_theta)
    Y = yc + r[:, None] * np.sin(th)[None, :]
    X = xc + r[:, None] * np.cos(th)[None, :]
    pts = np.array([Y.ravel(), X.ravel()])
    v = ndimage.map_coordinates(img, pts, order=1, mode='constant', cval=0.0)
    w = ndimage.map_coordinates(good, pts, order=1, mode='constant', cval=0.0)
    return np.where(w > 0.999, v, np.nan).reshape(Y.shape).astype(np.float32)


def model_star(img, good, sky_sigma, yc, xc, n_sat, cfg, shape):
    """Halo model of one star. Returns (box, model, info): box =
    (ya, yb, xa, xb) of the SCA, model = float32 array of that box (0
    outside the modelled annulus), info = dict of radii, background and
    profile."""
    from scipy import ndimage
    H, W = shape
    r_sat = float(np.sqrt(n_sat / np.pi))
    r_cap = float(min(cfg['r_max'], max(cfg['r_min'], cfg['extent'] * r_sat)))
    b0, by, bx, nbg = fit_plane(img, good, yc, xc, r_cap, r_cap + BG_WIDTH)
    if not np.isfinite(b0):
        # the ring is off the SCA: fall back to a ring just inside r_cap
        b0, by, bx, nbg = fit_plane(img, good, yc, xc, 0.85 * r_cap, r_cap)
    info = {'r_sat': r_sat, 'r_cap': r_cap, 'bg0': b0, 'bg_dy': by, 'bg_dx': bx,
            'n_bg': nbg}
    if not np.isfinite(b0):
        return None, None, dict(info, status='no_background')
    # inner radius: the first ring (from r_sat) with half its samples good
    r_try = np.arange(max(1.0, np.floor(r_sat)), min(r_cap, 4 * r_sat + 20) + 1)
    pt = _polar(img, good, yc, xc, r_try, 360)
    okfrac = np.isfinite(pt).mean(axis=1)
    i_ok = np.flatnonzero(okfrac >= 0.5)
    if i_ok.size == 0:
        return None, None, dict(info, status='no_inner_radius')
    r_in = float(r_try[i_ok[0]])
    info['r_in'] = r_in
    R = int(np.ceil(r_cap)) + 2
    ya, yb = max(0, int(yc) - R), min(H, int(yc) + R + 1)
    xa, xb = max(0, int(xc) - R), min(W, int(xc) + R + 1)
    yy, xx = np.mgrid[ya:yb, xa:xb]
    dy = (yy - yc).astype(np.float32)
    dx = (xx - xc).astype(np.float32)
    del yy, xx
    rr = np.hypot(dy, dx)
    tt = np.mod(np.arctan2(dy, dx), 2 * np.pi).astype(np.float32)
    plane = (b0 + by * dy + bx * dx).astype(np.float32)
    del dy, dx
    # the image minus the plane, so the polar samples are halo only
    sub = img[ya:yb, xa:xb] - plane
    gsub = good[ya:yb, xa:xb]
    model = np.zeros(rr.shape, np.float32)
    prof_r, prof_v = [], []
    wt = int(cfg['smooth_theta'])
    for ra, rb in _bands(r_in, r_cap):
        n_th = int(np.clip(np.ceil(2 * np.pi * rb / cfg['arc_px'] / 8) * 8, 64, 65536))
        # radial window: smooth_r at large r, ~smooth_frac of the radius
        # inside (spikes are modulated along r near the core)
        wr = int(min(cfg['smooth_r'], max(5, cfg['smooth_frac'] * ra)))
        wr += 1 - wr % 2
        # margin of half a window each side: the filter's edge stays outside
        mg = max(wr, int(cfg['smooth_r'])) // 2 + 1
        r = np.arange(ra - mg, rb + mg + 1, 1.0)
        r = r[r >= max(1.0, r_in - 1)]
        P = _polar(sub, gsub, yc - ya, xc - xa, r, n_th)
        arc = 2 * np.pi * r / n_th
        fill = (wr, max(8, 4 * wt))
        prof, sig = _clipped_median(P, axis=1)
        As = _nan_median_filter(P - prof[:, None], (wr, wt), fill)
        # Compact sources (positive outliers from the radially smoothed
        # model: single samples src_sigma above it, or a ~3 x 4 px box of
        # them for faint galaxies; grown by `src_grow` px) are left out and
        # the model refitted, twice (the second round finds the outskirts
        # of extended galaxies). Spikes are ripples along r near the core,
        # and the halo has lobes near the core, both smaller than the halo
        # itself, so a sample only counts as a source where its excess is
        # also above the model's own level (a galaxy on the faint halo is;
        # a ripple on a spike or a lobe is not).
        gt = int(np.clip(np.ceil(2.0 / max(float(np.median(arc)), 1e-3)), 1, 50))
        bt = 2 * gt + 1
        n_box = 3 * np.minimum(bt, np.maximum(1.0, bt * arc))
        gg = float(cfg['src_grow'])
        grow = np.ones((2 * int(np.ceil(gg)) + 1,
                        2 * int(np.clip(np.ceil(gg / max(float(np.median(arc)), 1e-3)), 1, 80)) + 1),
                       bool)
        # Detection uses the full radial window (smooth_r) even where the
        # model's is shorter, so sources wider than the short window show.
        wd = max(wr, int(cfg['smooth_r']) | 1)
        P0, src = P, np.zeros(P.shape, bool)
        for _ in range(2):
            Ad = As if wd == wr else _nan_median_filter(P - prof[:, None], (wd, wt), fill)
            res = P - prof[:, None] - Ad
            box = ndimage.uniform_filter(np.nan_to_num(res, nan=0.0), (3, bt), mode='nearest')
            level = np.abs(prof[:, None] + Ad)
            # thresholds in units of the ring's scatter (not the pixel
            # noise): near small stars the halo's own lobes would pass
            with np.errstate(invalid='ignore'):
                hi = ((res > cfg['src_sigma'] * sig[:, None]) & (res > level)) | \
                    ((box > cfg['src_sigma'] * sig[:, None] / np.sqrt(n_box)[:, None])
                     & (box > level))
            if not hi.any():
                break
            src |= ndimage.binary_dilation(hi, structure=grow)
            P = np.where(src, np.nan, P0)
            prof, sig = _clipped_median(P, axis=1)
            As = _nan_median_filter(P - prof[:, None], (wr, wt), fill)
        # noise of the filtered term: independent samples along the ring
        # only when they are >= 1 px apart
        n_eff = wr * np.minimum(wt, np.maximum(1.0, wt * arc))
        # (the ring's own scatter includes the real angular structure, so
        # shrinking with it pulls the model toward the ring median)
        s2 = (1.2533 * np.nan_to_num(_ring_noise(P), nan=0.0)) ** 2 / n_eff
        As = As * As ** 2 / (As ** 2 + s2[:, None] + 1e-30)
        prof = np.nan_to_num(_fill_nan_1d(prof), nan=0.0)
        M = prof[:, None] + As
        sel = (rr >= ra) & (rr < rb) if rb < r_cap else (rr >= ra) & (rr <= rb)
        if not sel.any():
            continue
        ir = rr[sel] - r[0]
        it = tt[sel] * (n_th / (2 * np.pi)) - 0.5 + 1.0   # +1: wrap column below
        Mx = np.concatenate([M[:, -1:], M, M[:, :1]], axis=1)
        model[sel] = ndimage.map_coordinates(Mx, np.array([ir, it]), order=1, mode='nearest')
        core = (r >= ra) & (r < rb)
        prof_r.append(r[core])
        prof_v.append(prof[core])
    taper = np.clip((r_cap - rr) / (TAPER * r_cap), 0.0, 1.0)
    taper = taper * taper * (3 - 2 * taper)   # smoothstep
    model *= taper
    model[rr < r_in] = 0.0
    info['profile_r'] = np.concatenate(prof_r) if prof_r else np.array([])
    info['profile'] = np.concatenate(prof_v) if prof_v else np.array([])
    info['status'] = 'ok'
    info['r_halo'] = r_cap
    # r_halo: where the (smoothed) ring profile falls below floor x sigma
    if info['profile'].size:
        sm = _running_median(info['profile'], 9)
        below = np.flatnonzero(sm < cfg['floor'] * sky_sigma)
        info['r_halo'] = float(info['profile_r'][below[0]]) if below.size else float(r_cap)
    return (ya, yb, xa, xb), model, info


def _ring_noise(P):
    """Per-ring pixel noise from differences between neighbouring rings
    (1.4826 MAD / sqrt 2, running median over 9 rings): the angular
    structure of the halo (spikes, lobes) cancels, the noise does not."""
    d = np.diff(P, axis=0)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        md = np.nanmedian(d, axis=1, keepdims=True)
        s = 1.4826 * np.nanmedian(np.abs(d - md), axis=1) / np.sqrt(2)
    s = np.concatenate([s[:1], s]) if s.size else np.full(P.shape[0], np.nan)
    return _running_median(_fill_nan_1d(s), 9)


def _fill_nan_1d(y):
    y = np.asarray(y, float)
    ok = np.isfinite(y)
    if ok.all() or not ok.any():
        return y
    x = np.arange(y.size)
    return np.interp(x, x[ok], y[ok])


def _running_median(a, n):
    pad = n // 2
    ap = np.pad(np.asarray(a, float), pad, mode='edge')
    win = np.lib.stride_tricks.sliding_window_view(ap, n)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        return np.nanmedian(win, axis=1)


# ---------------------------------------------------------------------------
# One SCA
# ---------------------------------------------------------------------------

def remove_halos(data, dq, cfg=None, log=None):
    """Model and subtract every saturated star's halo in one SCA image.

    Returns a dict: 'clean' (data - model; core pixels NaN with
    core_fill='nan', the plane background with 'sky', untouched with
    'keep'), 'model' (float32, DN/s), 'mask' (uint8: 1 modelled, 2 core),
    'stars' (list of info dicts, brightest first), 'sky', 'sigma'.
    """
    cfg = dict(DEFAULTS, **(cfg or {}))
    data = np.asarray(data, np.float32)
    good = (np.isfinite(data) & ((dq & _bad_bits()) == 0)).astype(np.float32)
    img = np.where(good > 0, data, 0.0).astype(np.float32)
    sky, sigma = sky_stats(img, good)
    stars = find_stars(dq, cfg['min_sat'], cfg['frag_radius'], cfg['frag_ratio'])
    from roman_psf_grating import refine_center
    cen = []
    for y, x, n in stars:
        r_sat = np.sqrt(n / np.pi)
        yc, xc, ok = refine_center(img, good, y, x, r_in=r_sat + 3,
                                   max_shift=max(2.0, 0.2 * r_sat))
        cen.append((yc, xc, n, ok))
    total = np.zeros(data.shape, np.float32)
    models = [None] * len(cen)
    infos = [None] * len(cen)
    for it in range(max(1, int(cfg['iterations']))):
        for i, (yc, xc, n, ok) in enumerate(cen):
            if models[i] is not None:
                (ya, yb, xa, xb), m = models[i]
                total[ya:yb, xa:xb] -= m
            box, m, info = model_star(img - total, good, sigma, yc, xc, n, cfg, data.shape)
            info.update({'star': i, 'x': xc, 'y': yc, 'n_sat': n,
                         'center_ok': bool(ok), 'iteration': it + 1})
            infos[i] = info
            if box is None:
                models[i] = None
                continue
            ya, yb, xa, xb = box
            total[ya:yb, xa:xb] += m
            models[i] = (box, m)
        if log:
            log(f'iteration {it + 1}: {sum(m is not None for m in models)}/{len(cen)} '
                'stars modelled')
    mask = np.zeros(data.shape, np.uint8)
    core = np.zeros(data.shape, bool)
    for (yc, xc, n, ok), mi, info in zip(cen, models, infos):
        if mi is None:
            continue
        (ya, yb, xa, xb), m = mi
        mask[ya:yb, xa:xb][m != 0] |= 1
        r_in = info['r_in']
        R = int(np.ceil(r_in)) + 1
        y1, y2 = max(0, int(yc) - R), min(data.shape[0], int(yc) + R + 1)
        x1, x2 = max(0, int(xc) - R), min(data.shape[1], int(xc) + R + 1)
        yy, xx = np.mgrid[y1:y2, x1:x2]
        core[y1:y2, x1:x2] |= np.hypot(yy - yc, xx - xc) < r_in
    mask[core] = 2
    clean = data - total
    if cfg['core_fill'] == 'nan':
        clean[core] = np.nan
    elif cfg['core_fill'] == 'sky':
        clean[core] = sky
    models.clear()
    return {'clean': clean, 'model': total, 'mask': mask, 'stars': infos,
            'img': img, 'good': good, 'sky': sky, 'sigma': sigma}


def star_stats(res, info, data_before):
    """Residual statistics of one star, before and after, per radial zone
    (ZONES, in units of r_sat, inside r_cap): rms of the ring medians and
    the fraction of pixels above 3 sigma, both in sky-sigma units; plus the
    ring-median profile in log-spaced bins."""
    from scipy import ndimage
    sigma = res['sigma']
    yc, xc = info['y'], info['x']
    r_cap = info['r_cap']
    H, W = data_before.shape
    R = int(np.ceil(r_cap)) + 1
    ya, yb = max(0, int(yc) - R), min(H, int(yc) + R + 1)
    xa, xb = max(0, int(xc) - R), min(W, int(xc) + R + 1)
    step = max(1, int(r_cap // 600))
    yy, xx = np.mgrid[ya:yb:step, xa:xb:step]
    dy, dx = yy - yc, xx - xc
    rr = np.hypot(dy, dx)
    plane = info['bg0'] + info['bg_dy'] * dy + info['bg_dx'] * dx
    g = res['good'][ya:yb:step, xa:xb:step] > 0
    before = data_before[ya:yb:step, xa:xb:step] - plane
    after = res['clean'][ya:yb:step, xa:xb:step] - plane
    ok = g & np.isfinite(after) & (rr >= info['r_in']) & (rr <= r_cap)
    out = {}
    r_sat = max(info['r_sat'], 1.0)
    for name, z1, z2 in ZONES:
        m = ok & (rr >= max(info['r_in'], z1 * r_sat)) & (rr < min(r_cap, z2 * r_sat))
        if m.sum() < 30:
            continue
        ri = rr[m].astype(int)
        for tag, im in (('before', before), ('after', after)):
            v = im[m]
            # ring medians, 1 px rings
            meds = ndimage.median(v, ri, np.unique(ri))
            out[f'{name}_ring_rms_{tag}'] = float(np.sqrt(np.mean(np.square(meds)))) / sigma
            out[f'{name}_frac3_{tag}'] = float(np.mean(v > 3 * sigma))
        out[f'{name}_npix'] = int(m.sum())
    edges = np.unique(np.round(np.geomspace(max(info['r_in'], 1.0), r_cap, 40)).astype(int))
    prof = []
    for r1, r2 in zip(edges[:-1], edges[1:]):
        m = ok & (rr >= r1) & (rr < r2)
        if m.sum() < 10:
            continue
        prof.append((0.5 * (r1 + r2), float(np.median(before[m])), float(np.median(after[m])),
                     int(m.sum())))
    return out, prof


# ---------------------------------------------------------------------------
# Reading, writing
# ---------------------------------------------------------------------------

def list_files(args):
    """[(filename, filter, sca, label)] from the shared list_data flags."""
    from roman_psf_grating import list_files as _lf
    return _lf(args)


def read_sca(missions, sca, filename):
    """(data, dq, header) of one L2 file; header = the SIP WCS (or None)."""
    from roman_fits import _stream_one_sca, close_streams, get_sip_wcs
    _, dm = _stream_one_sca(sca, filename, missions)
    if dm is None:
        raise RuntimeError(f'could not read {filename}')
    try:
        data = np.array(dm.data[...], dtype=np.float32)
        dq = np.array(dm.dq[...], dtype=np.uint32)
        sip = get_sip_wcs(dm)
        from astropy.io import fits
        hdr = fits.Header(sip) if sip is not None else fits.Header()
    finally:
        close_streams({sca: dm})
    return data, dq, hdr


def write_fits(path, res, hdr, meta):
    from astropy.io import fits
    ph = fits.PrimaryHDU()
    for k, v in meta.items():
        ph.header[k] = v
    hdus = [ph]
    for name, arr in (('CLEAN', res['clean']), ('MODEL', res['model']),
                      ('MASK', res['mask'])):
        h = fits.ImageHDU(arr, header=hdr.copy(), name=name)
        hdus.append(h)
    fits.HDUList(hdus).writeto(path, overwrite=True)
    _log(f'wrote {path}')


# ---------------------------------------------------------------------------
# Plots
# ---------------------------------------------------------------------------

def _figure(figsize):
    from matplotlib.figure import Figure
    fig = Figure(figsize=figsize)
    fig.patch.set_facecolor('#111111')
    return fig


def _dark(ax):
    ax.set_facecolor('#111111')
    for s in ax.spines.values():
        s.set_color('#888888')
    ax.tick_params(colors='#cccccc', labelsize=7)
    ax.xaxis.label.set_color('#cccccc')
    ax.yaxis.label.set_color('#cccccc')
    ax.title.set_color('#eeeeee')


def _stretch(a, sky, sigma):
    return np.arcsinh((a - sky) / (3 * sigma))


def _binned(a, n):
    H, W = a.shape
    h, w = H // n * n, W // n * n
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        return np.nanmean(a[:h, :w].reshape(h // n, n, w // n, n), axis=(1, 3))


def plot_sca(path, title, data, res, n=4):
    sky, sigma = res['sky'], res['sigma']
    fig = _figure((15, 5.6))
    panels = (('before', data), ('model', res['model'] + sky), ('after', res['clean']))
    for k, (name, a) in enumerate(panels):
        ax = fig.add_axes([0.01 + k * 0.33, 0.04, 0.31, 0.84])
        b = _binned(np.where(res['good'] > 0, a, np.nan) if name == 'before' else a, n)
        ax.imshow(_stretch(b, sky, sigma / np.sqrt(n * n / 4)), origin='lower', cmap='gray',
                  vmin=-1.5, vmax=4, interpolation='nearest')
        ax.set_xticks([])
        ax.set_yticks([])
        _dark(ax)
        ax.set_title(name, fontsize=10)
        if name == 'after':
            for info in res['stars']:
                if info and info.get('status') == 'ok':
                    ax.add_patch(_circle(info['x'] / n, info['y'] / n, info['r_halo'] / n))
    fig.suptitle(title, color='#eeeeee', fontsize=11)
    fig.savefig(path, dpi=100, facecolor=fig.get_facecolor())
    _log(f'wrote {path}')


def _circle(x, y, r):
    from matplotlib.patches import Circle
    return Circle((x, y), r, fill=False, ec='#e8743b', lw=0.6, ls='--')


def plot_stars(path, title, data, res, infos, profs, n_max=STAR_PLOTS):
    sky, sigma = res['sky'], res['sigma']
    use = [i for i, info in enumerate(infos) if info and info.get('status') == 'ok'][:n_max]
    if not use:
        return
    fig = _figure((13, 3.4 * len(use) + 0.6))
    hh = 1.0 / (len(use) + 0.2)
    for row, i in enumerate(use):
        info = infos[i]
        half = int(min(max(info['r_halo'] * 1.1, 4 * info['r_sat'] + 20), info['r_cap']))
        yc, xc = info['y'], info['x']
        y0, x0 = int(round(yc)), int(round(xc))
        H, W = data.shape
        ya, yb, xa, xb = max(0, y0 - half), min(H, y0 + half), max(0, x0 - half), min(W, x0 + half)
        n = max(1, half // 300)
        y_ax = 1 - (row + 1) * hh + 0.02
        for k, (name, a) in enumerate((('before', data), ('after', res['clean']))):
            ax = fig.add_axes([0.01 + k * 0.27, y_ax, 0.25, hh * 0.86])
            st = a[ya:yb, xa:xb]
            if name == 'before':
                st = np.where(res['good'][ya:yb, xa:xb] > 0, st, np.nan)
            b = _binned(st, n)
            ax.imshow(_stretch(b, sky, sigma / n), origin='lower', cmap='gray', vmin=-1.5,
                      vmax=4, interpolation='nearest',
                      extent=(xa, xa + b.shape[1] * n, ya, ya + b.shape[0] * n))
            ax.set_xticks([])
            ax.set_yticks([])
            _dark(ax)
            ax.set_title(f'{name}: star {i} at ({xc:.0f}, {yc:.0f}), n_sat {info["n_sat"]}'
                         if k == 0 else f'{name} (±{half} px)', fontsize=8)
        ax = fig.add_axes([0.6, y_ax + 0.03 * hh, 0.38, hh * 0.78])
        _dark(ax)
        p = np.array(profs[i]) if profs[i] else np.zeros((0, 4))
        if p.size:
            ax.plot(p[:, 0], p[:, 1] / sigma, color='#888888', lw=1.2, label='before')
            ax.plot(p[:, 0], p[:, 2] / sigma, color='#e8743b', lw=1.4, label='after')
        ax.axhline(0, color='#555555', lw=0.6)
        for s in (-0.1, 0.1):
            ax.axhline(s, color='#555555', lw=0.5, ls=':')
        ax.set_xscale('log')
        ax.set_yscale('symlog', linthresh=0.1)
        ax.set_xlabel('radius (px)', fontsize=7)
        ax.set_ylabel('ring median − background (sky σ)', fontsize=7)
        ax.axvline(info['r_halo'], color='#3b8fe8', lw=0.6, ls='--')
        ax.legend(fontsize=7, facecolor='#222222', labelcolor='#cccccc', edgecolor='#444444')
    fig.suptitle(title + '  (dotted: ±0.1 σ; blue: r_halo)', color='#eeeeee', fontsize=10)
    fig.savefig(path, dpi=90, facecolor=fig.get_facecolor())
    _log(f'wrote {path}')


def plot_profiles(path, prof_rows, star_rows):
    """Every star's before-profile / its level at 10 r_sat vs r / r_sat."""
    by = {}
    for p in prof_rows:
        by.setdefault((p['tag'], p['star']), []).append(p)
    meta = {(s['tag'], s['star']): s for s in star_rows}
    filts = sorted({s['filter'] for s in star_rows})
    if not by:
        return
    fig = _figure((5.5 * len(filts), 4.6))
    import matplotlib.cm as cm
    for k, f in enumerate(filts):
        ax = fig.add_axes([0.06 + k / len(filts), 0.12, 0.85 / len(filts), 0.78])
        _dark(ax)
        keys = [key for key in by if meta[key]['filter'] == f]
        nsat = np.array([meta[key]['n_sat'] for key in keys], float)
        lo, hi = np.log10(max(nsat.min(), 1)), np.log10(max(nsat.max(), 2))
        for key, ns in zip(keys, nsat):
            s = meta[key]
            p = np.array([[q['r'], q['before']] for q in by[key]], float)
            x = p[:, 0] / s['r_sat']
            ref = np.interp(10.0, x, p[:, 1], left=np.nan, right=np.nan)
            if not np.isfinite(ref) or ref <= 0:
                continue
            c = cm.plasma(0.15 + 0.8 * (np.log10(ns) - lo) / max(hi - lo, 1e-6))
            ax.plot(x, p[:, 1] / ref, color=c, lw=0.8, alpha=0.8)
        xs = np.geomspace(1, 60, 50)
        ax.plot(xs, (xs / 10) ** -3, color='#ffffff', lw=0.8, ls=':', label='r⁻³')
        ax.set_xscale('log')
        ax.set_yscale('log')
        ax.set_ylim(1e-3, 3e2)
        ax.set_xlabel('r / r_sat', fontsize=8)
        ax.set_ylabel('ring median / value at 10 r_sat', fontsize=8)
        ax.set_title(f'{f}: {len(keys)} stars (colour: log n_sat)', fontsize=9)
        ax.legend(fontsize=7, facecolor='#222222', labelcolor='#cccccc', edgecolor='#444444')
    fig.savefig(path, dpi=100, facecolor=fig.get_facecolor())
    _log(f'wrote {path}')


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

STAR_FIELDS = ['tag', 'label', 'filter', 'sca', 'star', 'x', 'y', 'n_sat', 'r_sat',
               'center_ok', 'status', 'r_in', 'r_halo', 'r_cap', 'bg0', 'bg_dy',
               'bg_dx', 'sky', 'sigma', 'level_10rsat']
for _z, _, _ in ZONES:
    STAR_FIELDS += [f'{_z}_npix', f'{_z}_ring_rms_before', f'{_z}_ring_rms_after',
                    f'{_z}_frac3_before', f'{_z}_frac3_after']


def process(item, missions, cfg, out_dir, star_plots, save_fits=True):
    fn, filt, sca, label = item
    tag = f'{label}_sca{sca:02d}'
    data, dq, hdr = read_sca(missions, sca, fn)
    res = remove_halos(data, dq, cfg, log=lambda m: _log(f'{tag}: {m}'))
    sigma = res['sigma']
    star_rows, prof_rows, profs = [], [], []
    for info in res['stars']:
        row = {'tag': tag, 'label': label, 'filter': filt, 'sca': sca, 'sky': res['sky'],
               'sigma': sigma}
        for key in ('star', 'x', 'y', 'n_sat', 'r_sat', 'center_ok', 'status', 'r_in',
                    'r_halo', 'r_cap', 'bg0', 'bg_dy', 'bg_dx'):
            row[key] = info.get(key)
        prof = []
        if info.get('status') == 'ok':
            stats, prof = star_stats(res, info, data)
            row.update(stats)
            pr = np.array(prof) if prof else None
            if pr is not None:
                row['level_10rsat'] = float(np.interp(10 * info['r_sat'], pr[:, 0], pr[:, 1],
                                                      left=np.nan, right=np.nan))
            for r, b, a, npx in prof:
                prof_rows.append({'tag': tag, 'filter': filt, 'sca': sca,
                                  'star': info['star'], 'r': round(r, 1), 'before': b,
                                  'after': a, 'npix': npx})
        profs.append(prof)
        star_rows.append(row)
    title = f'{tag}: {len(res["stars"])} saturated stars, sky σ {sigma:.3g} DN/s'
    plot_sca(os.path.join(out_dir, f'{tag}_halo.png'), title, data, res)
    if star_plots:
        plot_stars(os.path.join(out_dir, f'{tag}_stars.png'), tag, data, res,
                   res['stars'], profs, star_plots)
    if save_fits:
        meta = {'FILENAME': os.path.basename(fn)[:68], 'FILTER': filt, 'SCA': sca,
                'NHALO': (len(res['stars']), 'saturated stars modelled'),
                'HALOEXT': (cfg['extent'], 'r_cap = HALOEXT x r_sat'),
                'HALOITER': (cfg['iterations'], 'passes over the stars')}
        write_fits(os.path.join(out_dir, f'{tag}_halo.fits'), res, hdr, meta)
    return star_rows, prof_rows


def _write_csv(path, rows, fields):
    with open(path, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction='ignore')
        w.writeheader()
        for r in rows:
            w.writerow({k: (round(v, 5) if isinstance(v, float) else v) for k, v in r.items()})
    _log(f'wrote {path}')


def run(args):
    cfg = {k: getattr(args, k) for k in DEFAULTS if hasattr(args, k)}
    res, files = list_files(args)
    if not files:
        sys.exit('no L2 SCA files matched')
    _log(f'{len(files)} SCA file(s)')
    os.makedirs(args.out_dir, exist_ok=True)
    stars, profs = [], []
    with ThreadPoolExecutor(max_workers=max(1, args.workers)) as pool:
        futs = {pool.submit(process, it, res.missions, cfg, args.out_dir, args.star_plots,
                            not args.no_fits): it for it in files}
        for k, fut in enumerate(as_completed(futs), 1):
            it = futs[fut]
            try:
                s, p = fut.result()
            except Exception as e:      # noqa: BLE001 — one bad file doesn't stop the run
                _log(f'[{k}/{len(files)}] {it[0]}: FAILED {type(e).__name__}: {e}')
                continue
            _log(f'[{k}/{len(files)}] {it[1]} SCA {it[2]:02d}: {len(s)} stars')
            stars += s
            profs += p
    stars.sort(key=lambda r: (r['tag'], r['star']))
    _write_csv(os.path.join(args.out_dir, 'halo_stars.csv'), stars, STAR_FIELDS)
    _write_csv(os.path.join(args.out_dir, 'halo_profiles.csv'), profs,
               ['tag', 'filter', 'sca', 'star', 'r', 'before', 'after', 'npix'])
    plot_profiles(os.path.join(args.out_dir, 'halo_profiles.png'), profs,
                  [s for s in stars if s.get('status') == 'ok'])
    _print_summary(stars)


def _print_summary(stars):
    ok = [s for s in stars if s.get('status') == 'ok']
    print(f'{len(ok)}/{len(stars)} stars modelled')
    for name, _, _ in ZONES:
        b = [s.get(f'{name}_ring_rms_before') for s in ok if s.get(f'{name}_ring_rms_before') is not None]
        a = [s.get(f'{name}_ring_rms_after') for s in ok if s.get(f'{name}_ring_rms_after') is not None]
        fb = [s.get(f'{name}_frac3_before') for s in ok if s.get(f'{name}_frac3_before') is not None]
        fa = [s.get(f'{name}_frac3_after') for s in ok if s.get(f'{name}_frac3_after') is not None]
        if b:
            print(f'  {name:6s}: ring-median rms {np.median(b):8.3f} -> {np.median(a):6.3f} sky σ '
                  f'(median over {len(b)} stars); pixels > 3σ {100 * np.median(fb):5.1f} % -> '
                  f'{100 * np.median(fa):4.1f} %')


@roman_cmdlog.logged('roman-halo')
def main(argv=None):
    import roman_mast
    ap = argparse.ArgumentParser(
        description=__doc__.split('\n\n')[0],
        formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    roman_mast.add_list_data_args(ap)
    ap.add_argument('--scas', default=None, help='SCAs, e.g. 9 or 1-6 (default all)')
    ap.add_argument('--filters', default=None,
                    help='Comma-separated filters to keep (client-side), e.g. F062,F158')
    ap.add_argument('--out-dir', required=True, help='Output folder')
    ap.add_argument('--workers', type=int, default=1,
                    help='SCA files at once (threads; default 1)')
    ap.add_argument('--min-sat', type=int, default=DEFAULTS['min_sat'],
                    help=f'Minimum SATURATED pixels for a star (default {DEFAULTS["min_sat"]})')
    ap.add_argument('--extent', type=float, default=DEFAULTS['extent'],
                    help=f'Model out to this x the saturated radius (default '
                         f'{DEFAULTS["extent"]:g})')
    ap.add_argument('--r-min', type=float, default=DEFAULTS['r_min'],
                    help=f'... but at least this many px (default {DEFAULTS["r_min"]:g})')
    ap.add_argument('--r-max', type=float, default=DEFAULTS['r_max'],
                    help=f'... and at most this many px (default {DEFAULTS["r_max"]:g})')
    ap.add_argument('--arc-px', type=float, default=DEFAULTS['arc_px'],
                    help=f'Sample spacing along a ring, px (default {DEFAULTS["arc_px"]:g})')
    ap.add_argument('--smooth-r', type=int, default=DEFAULTS['smooth_r'],
                    help=f'Radial median window, px (default {DEFAULTS["smooth_r"]}; '
                         'shorter at small radii)')
    ap.add_argument('--smooth-frac', type=float, default=DEFAULTS['smooth_frac'],
                    help=f'... and at most this x the radius (default {DEFAULTS["smooth_frac"]:g})')
    ap.add_argument('--src-sigma', type=float, default=DEFAULTS['src_sigma'],
                    help=f'Samples this many σ above the smoothed model are compact '
                         f'sources, left out of the fit (default {DEFAULTS["src_sigma"]:g})')
    ap.add_argument('--src-grow', type=float, default=DEFAULTS['src_grow'],
                    help=f'... and this many px around them (default {DEFAULTS["src_grow"]:g})')
    ap.add_argument('--smooth-theta', type=int, default=DEFAULTS['smooth_theta'],
                    help=f'Angular median window, samples (default {DEFAULTS["smooth_theta"]})')
    ap.add_argument('--iterations', type=int, default=DEFAULTS['iterations'],
                    help=f'Passes over the stars (default {DEFAULTS["iterations"]})')
    ap.add_argument('--floor', type=float, default=DEFAULTS['floor'],
                    help=f'r_halo = where the ring median falls below this x sky σ '
                         f'(default {DEFAULTS["floor"]:g}; reported only)')
    ap.add_argument('--core-fill', choices=('nan', 'sky', 'keep'), default=DEFAULTS['core_fill'],
                    help='Pixels inside the inner radius in CLEAN: NaN (default), the sky '
                         'level, or the data unchanged')
    ap.add_argument('--star-plots', type=int, default=STAR_PLOTS,
                    help=f'Brightest stars per SCA file drawn (default {STAR_PLOTS}; 0 = none)')
    ap.add_argument('--no-fits', action='store_true', help='Do not write the FITS files')
    args = ap.parse_args(argv)
    if args.filters:
        args.filters = {f.strip().upper() for f in args.filters.split(',') if f.strip()}
    if args.program is None and not args.visit_id and not args.l2_dir:
        ap.error('give --program / --visit-id (MAST) or --l2-dir')
    run(args)


if __name__ == '__main__':
    main()
