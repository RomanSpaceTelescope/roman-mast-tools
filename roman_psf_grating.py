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
K_DEFAULT = 107.0           # px per µm, starting guess (feature A, 1043 EP3, 8 filters)
R_RANGE = (0.6, 1.35)       # extracted radii: these x k x the band edges
R_LIMITS = (12, 420)        # never inside / beyond these radii (px)
NORM_ANNULUS = (20.0, 30.0)  # halo annulus, px per µm of pivot wavelength
SATURATED = 2
N_SCA = 18
ANGLE_SEARCH = 4.0          # ± deg searched around each arm in the stacked image
ANGLE_STEP = 0.25
CLIP_SIGMA = 4.0
STAR_PLOTS = 24             # stars per SCA in the stars/ pages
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


def r_grid(filt, k=K_DEFAULT):
    """Radii (px, 1-px steps) extracted for a filter: R_RANGE around the band
    at the starting k, inside R_LIMITS."""
    lo, hi, _ = band(filt)
    r0 = max(R_LIMITS[0], int(np.floor(R_RANGE[0] * k * lo)))
    r1 = min(R_LIMITS[1], int(np.ceil(R_RANGE[1] * k * hi)))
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
    out = [(float(y), float(x), int(sizes[i - 1])) for (y, x), i in zip(cms, keep)]
    return sorted(out, key=lambda t: -t[2])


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


def extract_arm(img, good, y, x, phi, r, width=3, bg_in=5, bg_out=9):
    """(flux, err, frac) per radius: strip |d| <= width summed, minus the
    median of the side strips bg_in <= |d| <= bg_out times the strip width;
    err from the side strips' scatter; frac = covered fraction of the strip."""
    d = np.arange(-bg_out, bg_out + 1, dtype=float)
    v = sample_arm(img, good, y, x, phi, r, d)
    on = np.abs(d) <= width
    bgm = (np.abs(d) >= bg_in) & (np.abs(d) <= bg_out)
    n_on = on.sum()
    von, vbg = v[:, on], v[:, bgm]
    frac = np.isfinite(von).mean(axis=1)
    nbg = np.isfinite(vbg).sum(axis=1)
    with np.errstate(all='ignore'):
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)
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

def measure_file(data, dq, *, filt, sca, label, cfg, star_png=None):
    """Everything for one SCA file. Returns a dict with the star table rows,
    the per-star profiles (n_star, n_arm, n_r), the arm angles and the
    stacked residual image. `star_png`: path of the stars page to draw
    (brightest cfg['star_plots'] stars), or None."""
    import warnings
    k = cfg['k']
    r = r_grid(filt, k)
    lo, hi, piv = band(filt)
    good = (np.isfinite(data) & ((dq & cfg['bad_bits']) == 0)).astype(np.float32)
    img = np.where(good > 0, data, 0.0).astype(np.float32)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        sky = float(np.median(img[::4, ::4][good[::4, ::4] > 0]))
    blobs = find_saturated(dq, cfg['min_sat'])
    norm_r1, norm_r2 = NORM_ANNULUS[0] * piv, NORM_ANNULUS[1] * piv
    ib = in_band(r, filt, k)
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
                     'halo': halo, 'sky': sky, 'flags': flags})
        cen.append((yc, xc, halo))
    order = [i for i in np.argsort([-(c[2] if np.isfinite(c[2]) else -1) for c in cen])
             if 'no_halo' not in rows[i]['flags']]
    angles = {arm: float(cfg.get('angles', ARMS).get(arm, phi)) for arm, phi in ARMS.items()}
    # 2. profiles
    # 3. profiles
    flux = np.full((len(blobs), len(ARMS), r.size), np.nan, np.float32)
    err = np.full_like(flux, np.nan)
    stamps = {}
    want_stamp = set(order[:cfg.get('star_plots', 0)]) if star_png else set()
    for i, (yc, xc, halo) in enumerate(cen):
        ya, xa, sub, g = star_box(img, good, stars, i, yc, xc, rmax)
        cov = []
        for a, arm in enumerate(ARMS):
            f, e, _ = extract_arm(sub, g, yc - ya, xc - xa, angles[arm], r,
                                  cfg['width'], cfg['bg_in'], cfg['bg_out'])
            flux[i, a], err[i, a] = f, e
            c = float(np.isfinite(f[ib]).mean()) if ib.any() else 0.0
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
           'angles': angles,
           'stack': stack_image(img, good, cen, rows, sky)}
    if star_png and stamps:
        try:
            plot_star_page(star_png, out, [i for i in order if i in stamps], stamps, k)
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


def edges(r, prof, filt, k0):
    """(r_blue, r_red): radii where the smoothed profile falls to half its
    in-band median, walking inward and outward from its in-band maximum
    (linear interpolation; None when it never does or the median is <= 0)."""
    p = _smooth(prof)
    ib = in_band(r, filt, k0) & np.isfinite(p)
    if ib.sum() < 5:
        return None, None
    plateau = np.median(p[ib])
    if not plateau > 0:
        return None, None
    half = plateau / 2
    i0 = np.flatnonzero(ib)[np.nanargmax(p[ib])]
    out = []
    for step in (-1, 1):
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


def edge_range(filt, k):
    lo, hi, _ = band(filt)
    return k * lo, k * hi


def stack_angle(z, phi0, r0, r1, search=ANGLE_SEARCH, step=ANGLE_STEP):
    """Angle (deg) of an arm in a stacked residual image z (σ units, star at
    the centre): the peak of the mean of z along the arm (r0..r1, ±1 px)
    over trial angles phi0 ± search; (nan, snr) when the peak is < 5σ above
    the trials more than 2.5° away."""
    from scipy import ndimage
    z = np.asarray(z, np.float32)
    H = z.shape[0] // 2
    r1 = min(r1, H - 2)
    if r1 <= r0 + 3:
        return np.nan, np.nan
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
    tail = np.abs(trials) >= 2.5
    if not np.isfinite(prof).all():
        return np.nan, np.nan
    base, noise = np.median(prof[tail]), np.std(prof[tail]) + 1e-9
    i = int(np.argmax(prof))
    snr = float((prof[i] - base) / noise)
    if snr < 5 or i in (0, trials.size - 1):
        return np.nan, round(snr, 1)
    y0, y1, y2 = prof[i - 1], prof[i], prof[i + 1]
    den = y0 - 2 * y1 + y2
    off = 0.5 * (y0 - y2) / den if den < 0 else 0.0
    return round(float(phi0 + trials[i] + off * step), 2), round(snr, 1)


# ---------------------------------------------------------------------------
# Run
# ---------------------------------------------------------------------------


def run(args):
    cfg = {'min_sat': args.min_sat, 'width': args.width, 'bg_in': args.bg_in,
           'bg_out': args.bg_out, 'k': args.k, 'bad_bits': _bad_bits(),
           'star_plots': args.star_plots, 'angles': dict(ARMS)}
    if args.angles:
        vals = [float(v) for v in args.angles.split(',')]
        if len(vals) != len(ARMS):
            sys.exit(f'--angles needs {len(ARMS)} values ({",".join(ARMS)})')
        cfg['angles'] = dict(zip(ARMS, vals))
    res, files = list_files(args)
    if not files:
        sys.exit('no L2 SCA files matched')
    _log(f'{len(files)} SCA file(s), {len({f[1] for f in files})} filter(s)')
    os.makedirs(args.out_dir, exist_ok=True)
    if args.star_plots:
        os.makedirs(os.path.join(args.out_dir, 'stars'), exist_ok=True)
    multi = len({f[3] for f in files}) > len({f[1] for f in files})

    def work(item):
        fn, filt, sca, label = item
        data, dq, _ = read_arrays(res.missions, fn)
        tag = f'{label}_sca{sca:02d}' if multi else f'{filt}_sca{sca:02d}'
        png = (os.path.join(args.out_dir, 'stars', f'grating_{tag}_stars.png')
               if args.star_plots else None)
        out = measure_file(data, dq, filt=filt, sca=sca, label=label, cfg=cfg, star_png=png)
        if out['stack'] is not None:
            out['stack']['image'] = out['stack']['image'].astype(np.float16)
        return out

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
              'angles': o['angles'],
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
    # dispersion: half-level edges and k per feature and filter (all SCAs)
    disp_rows, k_feat, ranges = [], {}, {}
    for feat in FEATURES:
        ks, es = [], []
        for filt, c in combos.items():
            lo, hi, piv = band(filt)
            dd = dispersion(c, feat, filt, args.k)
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
            k_feat[feat], spread = args.k, None
            _log(f'feature {feat}: no filter has a red edge to 5 %; using k = {args.k}')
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
                    dd = dispersion(c, nm, filt, args.k, n_boot=0, sca=sca)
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
    _write_csv(os.path.join(out_dir, 'grating_sca_summary.csv'), sca_rows)
    _write_csv(os.path.join(out_dir, 'grating_sca_spectra.csv'), spec_rows)
    _write_csv(os.path.join(out_dir, 'grating_dispersion.csv'), disp_rows)
    make_plots(out_dir, data, combos, k_feat, disp_rows, sca_rows, ranges)
    _print_summary(sca_rows, k_feat)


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
        _arm_lines(ax, angles, k * lo, k * hi, ls='-', alpha=0.5)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title(f'#{i}  x={rw["x"]:.0f} y={rw["y"]:.0f}  nsat={rw["n_sat"]}', fontsize=8)
        ax2 = fig.add_subplot(gs[j // ncol, 2 * (j % ncol) + 1])
        ax2.axvspan(k * lo, k * hi, color='0.9', zorder=0)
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
                 f'grey = band at k={k:.0f} px/µm)', fontsize=10)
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


def plot_all_filters(path, combos, k_feat):
    """All-SCA average per filter vs wavelength, and divided by the filter
    throughput (grating efficiency x stellar SED, up to normalisation)."""
    from matplotlib import colormaps
    from roman_ice import throughput
    filts = sorted(combos, key=_filter_key)
    cmap = colormaps['viridis']
    cols = {f: cmap(i / max(len(filts) - 1, 1) * 0.9) for i, f in enumerate(filts)}
    fig = _figure((16, 9))
    gs = fig.add_gridspec(2, 2, left=0.06, right=0.98, bottom=0.08, top=0.9,
                          hspace=0.3, wspace=0.18)
    for row, feat in enumerate(FEATURES):
        ax1 = fig.add_subplot(gs[row, 0])
        ax2 = fig.add_subplot(gs[row, 1])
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
                ax2.plot(lam[ok], (mean / t)[ok], color=cols[f], lw=1.3, label=f)
        for ax in (ax1, ax2):
            ax.axhline(0, color='0.6', lw=0.5)
            ax.set_xlabel('λ = r / k (µm)')
        ax1.set_ylabel('flux per radial px / halo')
        ax2.set_ylabel('… / throughput (T > 50 % of peak)')
        ax1.set_title(f'feature {feat} (arms {", ".join(FEATURES[feat])}), '
                      f'k = {k_feat[feat]:.1f} px/µm, all SCAs', fontsize=10)
        ax2.set_title(f'feature {feat} divided by the filter throughput', fontsize=10)
        ax1.legend(fontsize=8, ncol=4)
    fig.suptitle('Grating spectra: weighted mean over all stars and SCAs per filter. '
                 'Halo levels are measured at 20-30 px per µm of the pivot, so the '
                 'scale between filters is approximate.', fontsize=11)
    _save(fig, path)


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
    ap.add_argument('--width', type=int, default=3,
                    help='Half width (px) of the strip along each arm (default 3)')
    ap.add_argument('--bg-in', type=int, default=5,
                    help='Inner offset (px) of the background side strips (default 5)')
    ap.add_argument('--bg-out', type=int, default=9,
                    help='Outer offset (px) of the background side strips (default 9)')
    ap.add_argument('--k', type=float, default=K_DEFAULT,
                    help=f'Starting radius scale, px per µm (default {K_DEFAULT}): sets '
                         'the extracted radii and the band used to measure the arm angles')
    ap.add_argument('--angles', default=None, metavar='A1,A2,B1,B2',
                    help='Arm angles in deg, counter-clockwise from detector +x '
                         '(default ' + ','.join(f'{v:g}' for v in ARMS.values()) + ')')
    ap.add_argument('--star-plots', type=int, default=STAR_PLOTS,
                    help=f'Brightest stars per SCA file drawn in stars/ (default '
                         f'{STAR_PLOTS}; 0 = none; not redrawn by --replot)')
    ap.add_argument('--replot', action='store_true',
                    help='Only combine + plot from the spectra_*.npz in --out-dir')
    args = ap.parse_args(argv)
    if args.filters:
        args.filters = {f.strip().upper() for f in args.filters.split(',') if f.strip()}
    if args.replot:
        report(args.out_dir, args)
        return
    if args.program is None and not args.visit_id and not args.l2_dir:
        ap.error('give --program / --visit-id (MAST) or --l2-dir')
    run(args)


if __name__ == '__main__':
    main()
