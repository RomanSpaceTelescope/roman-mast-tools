"""roman-crowd-check: does roman-phot's photometry hold up in a crowded field?

Issue #200. One SCA of a finished roman-phot exposure folder, plus its L2
file (MAST or --l2-dir), and four checks:

1. Model and residual image. Every point source and bright star of the
   catalog is drawn with its own ePSF fit (flux_psf at x_psf, y_psf) on the
   background-subtracted image; residual = data - model. Cut-outs at the
   densest, a typical and the sparsest part of the SCA (data | model |
   residual | residual / err), the stacked residual profile of the stars
   (fraction of a star's flux left at each radius: rings mean a wrong ePSF),
   the residual / err distribution on star cores and the residual peaks that
   no point source explains (missed or mis-classified stars).
2. Neighbour-subtracted refit. roman-phot fits each star on its own in a
   7x7 box and only zero-weights pixels of other segments, so a neighbour's
   wing inside the box adds to the star. Here every star is refitted on the
   image minus all other stars' models (Gauss-Seidel passes over groups of
   stars whose boxes don't overlap), the DAOPHOT ALLSTAR idea. The change
   from the catalog magnitude vs the neighbour light in the box says how
   much crowding moved the catalog fluxes.
3. ePSF from neighbour-subtracted stars. roman-phot keeps only stars with
   no detection inside the 25 px stamp: at ~100k detections per SCA (1008
   LMC) that leaves 9-19 stars and a bad ePSF. Here the stamps come from
   the image minus every other star's model, so any bright star whose core
   is clear can be used. Built twice (refit, subtract, rebuild), then all
   stars refitted with it. ePSF metrics, residual statistics and the PSF ->
   aperture flux scale (aperture flux on the neighbour-subtracted image)
   for the catalog ePSF and the rebuilt one.
4. Artificial stars (--ast N): N stars with a known magnitude put into the
   L2 image at random positions (with photon noise), roman-phot's full SCA
   pipeline run on the result, the stars matched back: recovery fraction,
   magnitude bias and scatter, and pull (dmag / quoted error) vs magnitude
   and vs local crowding. The injected PSF is --ast-psf (rebuilt ePSF by
   default: a PSF the pipeline did not build itself, so a wrong ePSF shows
   up as a bias).

Writes `<exp>_sca<NN>_crowd_*.png/.csv/.json` to --out-dir (default
`<exposure folder>/crowd_check/`). Nothing is changed in the roman-phot
outputs. docs/reference/crowded-photometry.md.
"""
import argparse
import json
import os
import sys
import time

import numpy as np

import roman_cmdlog

STAMP_HALF = 12            # model drawn over 25x25 px (the ePSF stamp)
FIT_HALF = 3               # refit box: 7x7, as roman-phot
REFIT_PASSES = 3
REFIT_MAX_SHIFT = 1.5      # px from the catalog ePSF position
CUT_SIZE = 128             # cut-out size (px)
DENSITY_BOX = 256          # crowding map: catalogued sources per box
PROFILE_SNR = (100.0, 2000.0)
PROFILE_RING = (13.0, 16.0)  # px: each star's local residual level, taken out of its profile
SKY_BOX = 64               # residual sky re-estimated on the star-subtracted image
PROFILE_MAX_STARS = 3000
REBUILD_SNR_MIN = 50.0
REBUILD_MAX_STARS = 200
REBUILD_MIN_SEP = 13.0     # px between rebuild stars (stamps don't hold each other's core)
REBUILD_CYCLES = 2
CAL_SNR_MIN = 50.0
MISSED_NSIGMA = 5.0        # residual peaks (PSF-smoothed) above this are counted
AST_MIN_SEP = 25.0         # px between injected stars
AST_MATCH_PIX = 1.0
AST_EDGE = 16


def _log(msg):
    print(f'[roman-crowd-check] {msg}', file=sys.stderr, flush=True)


# ---------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------

def find_exposure(path):
    """(folder, exp_label) of a roman-phot exposure folder (or a file in it)."""
    import glob
    folder = path if os.path.isdir(path) else os.path.dirname(path)
    hits = sorted(glob.glob(os.path.join(folder, '*_point_sources.csv')))
    if not hits:
        raise SystemExit(f'no *_point_sources.csv in {folder}')
    return folder, os.path.basename(hits[0])[:-len('_point_sources.csv')]


_CAT_COLS = ('x', 'y', 'sca', 'class', 'snr', 'snr_psf', 'mag_ab', 'mag_err', 'mag_aper',
             'flux_corrected', 'flux_aper', 'flux_psf', 'flux_psf_err', 'x_psf', 'y_psf',
             'psf_box', 'psf_masked_frac', 'psf_fit_flag', 'flux_method', 'ap_corr',
             'local_bkg_per_pix', 'psf_chi2r', 'ra', 'dec')


def read_rows(path, sca, cols=_CAT_COLS):
    """Columns of `path` (CSV) for the rows of one SCA, in 200k-row chunks
    (1008 point tables are ~80 MB per SCA, 1.4 GB per exposure)."""
    import csv
    if not os.path.exists(path):
        return {}
    with open(path, newline='') as fh:
        rd = csv.reader(fh)
        head = next(rd)
        use = [c for c in cols if c in head]
        idx = [head.index(c) for c in use]
        i_sca = head.index('sca') if 'sca' in head else None
        out = {c: [] for c in use}
        for row in rd:
            if i_sca is not None and row[i_sca] != str(sca):
                try:
                    if int(float(row[i_sca])) != sca:
                        continue
                except ValueError:
                    continue
            for c, i in zip(use, idx):
                out[c].append(row[i])
    res = {}
    for c, v in out.items():
        try:
            res[c] = np.array([float(s) if s not in ('', 'nan', '--') else np.nan for s in v])
        except ValueError:
            res[c] = np.array(v, dtype=object).astype(str)
    return res


def load_catalog(folder, label, sca):
    """Point sources + bright stars of one SCA, joined (column 'kind')."""
    parts = []
    for kind, suffix in (('point', 'point_sources'), ('bright', 'bright_stars')):
        t = read_rows(os.path.join(folder, f'{label}_{suffix}.csv'), sca)
        if not t or len(t.get('x', [])) == 0:
            continue
        t['kind'] = np.full(len(t['x']), kind)
        parts.append(t)
    if not parts:
        raise SystemExit(f'no point sources for SCA {sca} in {folder}')
    keys = set(parts[0])
    for p in parts[1:]:
        keys &= set(p)
    cat = {k: np.concatenate([np.asarray(p[k]) for p in parts]) for k in keys}
    for k in ('x_psf', 'y_psf', 'flux_psf', 'flux_aper', 'psf_box'):
        if k not in cat:
            cat[k] = np.full(len(cat['x']), np.nan)
    others = {}
    for suffix in ('artifacts', 'extended_sources'):
        t = read_rows(os.path.join(folder, f'{label}_{suffix}.csv'), sca,
                      ('x', 'y', 'x_centroid', 'y_centroid', 'sca'))
        xc, yc = ('x', 'y') if 'x' in t else ('x_centroid', 'y_centroid')
        if t and xc in t:
            others[suffix] = (np.asarray(t[xc], float), np.asarray(t[yc], float))
    return cat, others


def load_summary(folder, label, sca):
    import csv
    path = os.path.join(folder, f'{label}_summary.csv')
    if not os.path.exists(path):
        return {}
    for row in csv.DictReader(open(path, newline='')):
        if str(row.get('sca', '')).strip() in (str(sca), f'{sca:02d}'):
            return row
    return {}


def load_epsf(path):
    """(array, oversampling) of an ePSF FITS (roman-phot's or any with OVERSAMP)."""
    from astropy.io import fits
    with fits.open(path) as h:
        arr = np.asarray(h[0].data, float)
        os_ = int(h[0].header.get('OVERSAMP', 4))
    return arr, os_


def load_l2(label, sca, *, l2_dir=None, server=None):
    """roman_phot._arrays_from_dm of the SCA's cal file (MAST or a local folder)."""
    import glob
    import roman_catalog_force as rcf
    fname = rcf.cal_filename(label, sca)
    missions = None
    if l2_dir:
        from roman_mast import LocalMissions
        if os.path.isfile(l2_dir):
            files = [l2_dir]
        else:
            files = glob.glob(os.path.join(l2_dir, '**', '*_cal.asdf'), recursive=True)
        missions = LocalMissions({os.path.basename(p): os.path.abspath(p) for p in files})
    a = rcf.stream_sca(fname, sca, server=server, missions=missions)
    if a is None:
        raise SystemExit(f'could not read {fname}')
    return a


def prepare(a):
    """MJy/sr data and err (as roman-phot uses them) and roman-phot's background."""
    from roman_pointext_demo import build_masks_and_background
    conv = a['photcal'] or 1.0
    data = a['data'] * conv
    err = a['err'] * conv if a['err'] is not None else None
    if err is None:
        from astropy.stats import sigma_clipped_stats
        good = (a['dq'] == 0) if a['dq'] is not None else np.isfinite(data)
        _, _, rms = sigma_clipped_stats(data[good], sigma=5)
        err = np.sqrt(np.maximum(data, 0.0) + float(rms) ** 2).astype(np.float32)
    img = {'data': data, 'err': err, 'dq': a['dq'], 'detector': a['detector'],
           'filter': a['filter_name'], 'start_time': a['start_time'],
           'pixel_area': a['pixel_area']}
    bkgd = build_masks_and_background(img, sat_dilate=8, hot_pixels=True, crowded=True)
    return data, err, bkgd


# ---------------------------------------------------------------------------
# Model image and per-star boxes
# ---------------------------------------------------------------------------

def _box_index(x, y, half, shape):
    ny, nx = shape
    k = np.arange(-half, half + 1)
    oy, ox = (v.ravel() for v in np.meshgrid(k, k, indexing='ij'))
    px = np.round(x).astype(int)[:, None] + ox[None, :]
    py = np.round(y).astype(int)[:, None] + oy[None, :]
    inside = (px >= 0) & (px < nx) & (py >= 0) & (py < ny)
    return np.clip(px, 0, nx - 1), np.clip(py, 0, ny - 1), inside


def render(shape, x, y, flux, sampler, *, half=STAMP_HALF, out=None, sign=1.0, chunk=4000):
    """Sum of flux * ePSF at (x, y) on an image of `shape` (float64), added to `out`."""
    ny, nx = shape
    if out is None:
        out = np.zeros(shape)
    flat = out.reshape(-1)
    x, y, flux = (np.asarray(v, float) for v in (x, y, flux))
    good = np.isfinite(x) & np.isfinite(y) & np.isfinite(flux) & (flux != 0)
    x, y, flux = x[good], y[good], flux[good]
    for s in range(0, len(x), chunk):
        sl = slice(s, s + chunk)
        px, py, inside = _box_index(x[sl], y[sl], half, shape)
        v = sampler(px - x[sl, None], py - y[sl, None]) * flux[sl, None]
        flat += sign * np.bincount((py * nx + px)[inside], weights=v[inside], minlength=ny * nx)
    return out


def model_from_catalog(cat, sampler, shape, scale):
    """(x, y, flux) of every modelled star in ePSF units, and the mask of rows
    drawn. Rows without an ePSF fit use their aperture flux / scale."""
    x = np.where(np.isfinite(cat['x_psf']), cat['x_psf'], cat['x'])
    y = np.where(np.isfinite(cat['y_psf']), cat['y_psf'], cat['y'])
    f = np.asarray(cat['flux_psf'], float).copy()
    ok = np.isfinite(f) & (f > 0)
    if 'psf_fit_flag' in cat:
        ok &= np.asarray(cat['psf_fit_flag']).astype(str) != 'failed'
    s = scale if np.isfinite(scale) and scale > 0 else 1.0
    fa = np.asarray(cat['flux_aper'], float)
    if not np.isfinite(fa).any():
        fa = np.asarray(cat.get('flux_corrected', np.full(len(x), np.nan)), float)
    alt = ~ok & np.isfinite(fa) & (fa > 0)
    f = np.where(ok, f, np.where(alt, fa / s, np.nan))
    drawn = np.isfinite(f) & np.isfinite(x) & np.isfinite(y)
    return x, y, f, drawn


def box_sums(img, x, y, half):
    px, py, inside = _box_index(x, y, half, img.shape)
    return np.where(inside, img[py, px], 0.0).sum(1)


def own_box_sum(x, y, flux, sampler, half):
    px, py, inside = _box_index(x, y, half, (10 ** 9, 10 ** 9))
    return (sampler(px - x[:, None], py - y[:, None]) * inside).sum(1) * flux


# ---------------------------------------------------------------------------
# Neighbour-subtracted refit (Gauss-Seidel over non-overlapping groups)
# ---------------------------------------------------------------------------

def colour_groups(x, y, cell=2 * FIT_HALF + 1):
    """Group label per star so that two stars in one group are >= `cell` px
    apart in x or y: their fit boxes never share a pixel. Cell parity (4)
    times rank inside the cell."""
    cx = np.floor(np.asarray(x) / cell).astype(np.int64)
    cy = np.floor(np.asarray(y) / cell).astype(np.int64)
    parity = (cx % 2) + 2 * (cy % 2)
    key = cy * 10 ** 6 + cx
    order = np.lexsort((np.arange(len(x)), key))
    rank = np.zeros(len(x), int)
    ks = key[order]
    start = np.r_[0, np.flatnonzero(np.diff(ks)) + 1]
    counts = np.diff(np.r_[start, len(ks)])
    rank[order] = np.arange(len(ks)) - np.repeat(start, counts)
    return 4 * rank + parity


def _fit_on_residual(resid, err, mask, x, y, flux, sampler, x_ref, y_ref, n_iter=2):
    """Flux (+ shift) of stars on resid + own model, 7x7 box, no sky term."""
    import roman_epsf
    px, py, inside = _box_index(x, y, FIT_HALF, resid.shape)
    e = err[py, px].astype(float)
    use = inside & ~mask[py, px] & np.isfinite(resid[py, px]) & np.isfinite(e) & (e > 0)
    w = np.where(use, 1.0 / np.where(use, e, 1.0) ** 2, 0.0)
    own = sampler(px - x[:, None], py - y[:, None]) * flux[:, None]
    d = np.where(use, resid[py, px] + own, 0.0)
    x0, y0 = x.copy(), y.copy()
    h = 0.05
    for _ in range(n_iter):
        dx, dy = px - x0[:, None], py - y0[:, None]
        p = sampler(dx, dy)
        gx = (sampler(dx - h, dy) - sampler(dx + h, dy)) / (2 * h)
        gy = (sampler(dx, dy - h) - sampler(dx, dy + h)) / (2 * h)
        sol, _, ok = roman_epsf._solve(np.stack([p, gx, gy], axis=-1), w, d)
        with np.errstate(invalid='ignore', divide='ignore'):
            sx = np.clip(np.nan_to_num(sol[:, 1] / sol[:, 0]), -0.5, 0.5)
            sy = np.clip(np.nan_to_num(sol[:, 2] / sol[:, 0]), -0.5, 0.5)
        x0 = np.clip(x0 + np.where(ok, sx, 0.0), x_ref - REFIT_MAX_SHIFT, x_ref + REFIT_MAX_SHIFT)
        y0 = np.clip(y0 + np.where(ok, sy, 0.0), y_ref - REFIT_MAX_SHIFT, y_ref + REFIT_MAX_SHIFT)
    p = sampler(px - x0[:, None], py - y0[:, None])
    sol, cov, ok = roman_epsf._solve(p[..., None], w, d)
    f = sol[:, 0]
    with np.errstate(invalid='ignore', divide='ignore'):
        chi2r = (w * (d - p * np.nan_to_num(f)[:, None]) ** 2).sum(1) / np.maximum(use.sum(1) - 1, 1)
    ok &= np.isfinite(f) & (use.sum(1) >= 5)
    return dict(flux=f, flux_err=np.sqrt(cov[:, 0, 0]), x=x0, y=y0, chi2r=chi2r, ok=ok)


def refit_all(data_sub, err, mask, x, y, flux, fit, sampler, *, passes=REFIT_PASSES, quiet=False):
    """Refit the stars `fit` (bool) with every other star subtracted.

    Stars not in `fit` (bright stars fitted in a big box, failed fits) stay
    at their catalog model. Returns (x, y, flux, flux_err, chi2r, ok, resid).
    """
    x, y, flux = x.copy(), y.copy(), flux.copy()
    x_ref, y_ref = x.copy(), y.copy()
    resid = data_sub - render(data_sub.shape, x, y, flux, sampler)
    n = len(x)
    flux_err = np.full(n, np.nan)
    chi2r = np.full(n, np.nan)
    ok = np.zeros(n, bool)
    idx = np.flatnonzero(fit)
    groups = colour_groups(x[idx], y[idx])
    for p in range(passes):
        t0 = time.time()
        for g in np.unique(groups):
            s = idx[groups == g]
            r = _fit_on_residual(resid, err, mask, x[s], y[s], flux[s], sampler,
                                 x_ref[s], y_ref[s])
            new_f = np.where(r['ok'] & (r['flux'] > 0), r['flux'], 0.0)
            new_x = np.where(r['ok'], r['x'], x[s])
            new_y = np.where(r['ok'], r['y'], y[s])
            render(resid.shape, x[s], y[s], flux[s], sampler, out=resid, sign=+1.0)
            render(resid.shape, new_x, new_y, new_f, sampler, out=resid, sign=-1.0)
            x[s], y[s], flux[s] = new_x, new_y, new_f
            flux_err[s], chi2r[s], ok[s] = r['flux_err'], r['chi2r'], r['ok'] & (r['flux'] > 0)
        if not quiet:
            _log(f'  refit pass {p + 1}/{passes}: {ok[idx].sum()}/{len(idx)} stars, '
                 f'{time.time() - t0:.0f} s')
    return x, y, flux, flux_err, chi2r, ok, resid


# ---------------------------------------------------------------------------
# Diagnostics
# ---------------------------------------------------------------------------

def density_map(x, y, shape, box=DENSITY_BOX):
    ny, nx = shape
    h, _, _ = np.histogram2d(np.asarray(y), np.asarray(x),
                             bins=[np.arange(0, ny + box, box), np.arange(0, nx + box, box)])
    return h


def pick_cutouts(dens, shape, box=DENSITY_BOX, size=CUT_SIZE):
    """Centres (x, y) of the densest, a 75th-percentile, a median and the
    sparsest density box (edges left out)."""
    ny, nx = shape
    inner = dens[1:-1, 1:-1] if min(dens.shape) > 2 else dens
    off = 1 if min(dens.shape) > 2 else 0
    flat = inner.ravel()
    order = np.argsort(flat)
    picks = []
    for name, q in (('densest', 1.0), ('75th pct', 0.75), ('median', 0.5), ('sparsest', 0.0)):
        k = order[min(int(round(q * (len(order) - 1))), len(order) - 1)]
        by, bx = np.unravel_index(k, inner.shape)
        cx = int(np.clip((bx + off + 0.5) * box, size, nx - size))
        cy = int(np.clip((by + off + 0.5) * box, size, ny - size))
        picks.append((name, cx, cy, float(flat[k])))
    return picks


def radial_profile(resid, x, y, flux, sampler, rmax=STAMP_HALF, max_stars=PROFILE_MAX_STARS,
                   chunk=1000, seed=0, ring=PROFILE_RING):
    """Median over stars of the residual and of the model in 1-px annuli, each
    divided by the star's flux: (r, resid_frac, model_frac, cum_resid, cum_model).
    The median residual in the `ring` (px) around each star is taken out
    first, so unresolved light and sky errors don't pile up with radius.
    At most `max_stars` stars (random, fixed seed)."""
    x, y, flux = (np.asarray(v, float) for v in (x, y, flux))
    if len(x) > max_stars:
        k = np.sort(np.random.default_rng(seed).choice(len(x), max_stars, replace=False))
        x, y, flux = x[k], y[k], flux[k]
    edges = np.arange(0, rmax + 1.0)
    nb = len(edges) - 1
    res_s = np.full((len(x), nb), np.nan)
    mod_s = np.full((len(x), nb), np.nan)
    for s0 in range(0, len(x), chunk):
        sl = slice(s0, s0 + chunk)
        half = int(np.ceil(ring[1])) if ring else rmax
        px, py, inside = _box_index(x[sl], y[sl], half, resid.shape)
        rr = np.hypot(px - x[sl, None], py - y[sl, None])
        rb = np.digitize(rr, edges) - 1
        res = np.where(inside, resid[py, px], np.nan)
        if ring:
            with np.errstate(all='ignore'):
                lev = np.nanmedian(np.where((rr >= ring[0]) & (rr <= ring[1]), res, np.nan), axis=1)
            res = res - np.nan_to_num(lev)[:, None]
        res = res / flux[sl, None]
        mod = sampler(px - x[sl, None], py - y[sl, None])
        for b in range(nb):
            m = (rb == b) & np.isfinite(res)
            has = m.any(1)
            res_s[sl, b] = np.where(has, np.where(m, res, 0.0).sum(1), np.nan)
            mod_s[sl, b] = np.where(has, np.where(m, mod, 0.0).sum(1), np.nan)
    with np.errstate(all='ignore'):
        out_res = np.nanmedian(res_s, axis=0)
        out_mod = np.nanmedian(mod_s, axis=0)
    r = edges[:-1] + 0.5
    good = np.isfinite(out_res)
    r, out_res, out_mod = r[good], out_res[good], out_mod[good]
    return r, out_res, out_mod, np.cumsum(out_res), np.cumsum(out_mod)


def residual_sky_map(resid, mask, box=SKY_BOX):
    """Smooth sky correction from a star-subtracted image: median of the
    unmasked residual in box x box blocks, 3x3 median-filtered, bilinear to
    full resolution. Light that the model doesn't explain (unresolved stars,
    the background fit's bias in a crowded field) goes into it."""
    from scipy import ndimage
    ny, nx = resid.shape
    by, bx = -(-ny // box), -(-nx // box)
    pad = np.full((by * box, bx * box), np.nan, np.float32)
    pad[:ny, :nx] = np.where(mask, np.nan, resid)
    with np.errstate(all='ignore'):
        blk = np.nanmedian(pad.reshape(by, box, bx, box).transpose(0, 2, 1, 3).reshape(by, bx, -1),
                           axis=2)
    del pad
    if not np.isfinite(blk).any():
        return np.zeros(resid.shape, np.float32)
    blk = np.where(np.isfinite(blk), blk, np.nanmedian(blk))
    blk = ndimage.median_filter(blk, size=3, mode='nearest')
    yc = (np.arange(ny) + 0.5) / box - 0.5
    xc = (np.arange(nx) + 0.5) / box - 0.5
    out = np.empty(resid.shape, np.float32)
    for s0 in range(0, ny, 512):
        yy, xx = np.meshgrid(yc[s0:s0 + 512], xc, indexing='ij')
        out[s0:s0 + 512] = ndimage.map_coordinates(blk, [yy, xx], order=1, mode='nearest')
    return out


def core_chi(resid, err, mask, x, y, half=1):
    """residual / err on the 3x3 core pixels of the given stars."""
    px, py, inside = _box_index(x, y, half, resid.shape)
    use = inside & ~mask[py, px]
    v = resid[py, px] / err[py, px]
    v = v[use]
    return v[np.isfinite(v)]


def chi_stats(v):
    if len(v) == 0:
        return dict(n=0, median=np.nan, rstd=np.nan, frac_gt5=np.nan)
    med = float(np.median(v))
    return dict(n=int(len(v)), median=med,
                rstd=float(1.4826 * np.median(np.abs(v - med))),
                frac_gt5=float(np.mean(np.abs(v) > 5)))


def missed_peaks(resid, err, bad, x_known, y_known, sampler, nsigma=MISSED_NSIGMA,
                 match=2.0, others=None):
    """Peaks of the PSF-matched residual above nsigma (in units of err, or of
    the matched map's robust scatter when that is larger) that no modelled star
    explains (> `match` px from every modelled star). Returns (x, y, snr,
    near) where near names the nearest non-modelled catalog row type within
    `match` px ('artifacts', 'extended_sources' or '')."""
    from scipy import ndimage
    from scipy.spatial import cKDTree
    k = np.arange(-2, 3)
    kern = sampler(*np.meshgrid(k.astype(float), k.astype(float)))
    kern = (kern / kern.sum()).astype(np.float32)
    good = ~bad & np.isfinite(resid) & np.isfinite(err) & (err > 0)
    num = ndimage.correlate(np.where(good, resid, 0.0).astype(np.float32), kern, mode='constant')
    var = ndimage.correlate(np.where(good, err, 0.0).astype(np.float32) ** 2, kern ** 2,
                            mode='constant')
    with np.errstate(invalid='ignore', divide='ignore'):
        snr = num / np.sqrt(var)
    del num, var
    snr[~good | ~np.isfinite(snr)] = 0.0
    # in a crowded field the residual noise is mostly unresolved stars, which
    # err doesn't count: scale to the matched-filter map's own robust scatter
    v = snr[good][::7]
    emp = 1.4826 * np.median(np.abs(v - np.median(v))) if len(v) else 1.0
    if np.isfinite(emp) and emp > 1.0:
        snr /= emp
    peak = (snr == ndimage.maximum_filter(snr, size=5)) & (snr > nsigma)
    yy, xx = np.nonzero(peak)
    s = snr[yy, xx]
    if len(xx) and len(x_known):
        d, _ = cKDTree(np.column_stack([x_known, y_known])).query(np.column_stack([xx, yy]))
        keep = d > match
        xx, yy, s = xx[keep], yy[keep], s[keep]
    near = np.full(len(xx), '', dtype=object)
    for name, (ox, oy) in (others or {}).items():
        if len(ox) and len(xx):
            d, _ = cKDTree(np.column_stack([ox, oy])).query(np.column_stack([xx, yy]))
            near[(d <= match) & (near == '')] = name
    return xx, yy, s, near.astype(str)


def aperture_on(img, x, y, r):
    """Plain sum over the disk of radius r (exact-ish: 5x5 sub-pixel sampling)."""
    half = int(np.ceil(r)) + 1
    px, py, inside = _box_index(x, y, half, img.shape)
    sub = (np.arange(5) + 0.5) / 5 - 0.5
    sx, sy = np.meshgrid(sub, sub)
    frac = np.zeros(px.shape)
    for a, b in zip(sx.ravel(), sy.ravel()):
        frac += np.hypot(px + a - x[:, None], py + b - y[:, None]) <= r
    frac /= 25.0
    v = np.where(inside, img[py, px], 0.0)
    return (np.where(np.isfinite(v), v, 0.0) * frac).sum(1)


def pick_rebuild_stars(x, y, flux, snr, ok, bad, shape, *, max_stars=REBUILD_MAX_STARS,
                       min_sep=REBUILD_MIN_SEP, snr_min=REBUILD_SNR_MIN):
    """Brightest clean stars, mutually >= min_sep px apart, stamps on the SCA."""
    from scipy.spatial import cKDTree
    ny, nx = shape
    h = STAMP_HALF + 2
    cand = np.flatnonzero(ok & (snr >= snr_min) & (x > h) & (y > h) & (x < nx - h) & (y < ny - h))
    r = 3
    yy, xx = np.mgrid[-r:r + 1, -r:r + 1]
    disk = (xx ** 2 + yy ** 2) <= r * r
    clean = np.array([not bad[int(round(y[i])) - r:int(round(y[i])) + r + 1,
                              int(round(x[i])) - r:int(round(x[i])) + r + 1][disk].any()
                      for i in cand], bool) if len(cand) else np.zeros(0, bool)
    cand = cand[clean]
    cand = cand[np.argsort(-snr[cand])]
    chosen = []
    grid = {}                      # cell (min_sep px) -> chosen positions in it
    cap = int(max_stars) if max_stars and max_stars > 0 else None   # 0/None: no cap
    for i in cand:
        cx, cy = int(x[i] // min_sep), int(y[i] // min_sep)
        if any((x[i] - px) ** 2 + (y[i] - py) ** 2 < min_sep ** 2
               for gx in (cx - 1, cx, cx + 1) for gy in (cy - 1, cy, cy + 1)
               for px, py in grid.get((gx, gy), ())):
            continue
        chosen.append(i)
        grid.setdefault((cx, cy), []).append((x[i], y[i]))
        if cap is not None and len(chosen) >= cap:
            break
    return np.array(chosen, int)


def epsf_quality_row(name, arr, os_, info=None):
    import roman_epsf
    m = roman_epsf.epsf_metrics(arr, os_)
    row = dict(epsf=name, oversampling=os_, fwhm_pix=m['fwhm_pix'], ee50_pix=m['ee50_pix'],
               ee80_pix=m['ee80_pix'], ellipticity=m['ellipticity'])
    if info:
        row['n_stars'] = info.get('n_stars')
    return row


# ---------------------------------------------------------------------------
# Artificial stars
# ---------------------------------------------------------------------------

def poisson_slope(data, err, bad):
    """k in err^2 = rn^2 + k * data (DN/s units): the photon-noise variance
    per unit signal, from the bright pixels' err."""
    good = ~bad & np.isfinite(data) & np.isfinite(err) & (data > 0)
    d, e2 = data[good].astype(float), err[good].astype(float) ** 2
    if len(d) < 1000:
        return 0.0
    lo, hi = np.percentile(d, [20, 99.5])
    bins = np.linspace(lo, hi, 30)
    i = np.digitize(d, bins)
    xs, ys = [], []
    for b in range(1, len(bins)):
        m = i == b
        if m.sum() > 50:
            xs.append(np.median(d[m]))
            ys.append(np.median(e2[m]))
    if len(xs) < 3:
        return 0.0
    k = np.polyfit(xs, ys, 1)[0]
    return float(max(k, 0.0))


def ast_positions(n, shape, rng, *, min_sep=AST_MIN_SEP, edge=AST_EDGE, bad=None):
    from scipy.spatial import cKDTree
    ny, nx = shape
    pts = []
    tries = 0
    while len(pts) < n and tries < 50 * n:
        tries += 1
        x, y = rng.uniform(edge, nx - edge), rng.uniform(edge, ny - edge)
        if bad is not None and bad[int(round(y)), int(round(x))]:
            continue
        if pts and cKDTree(np.array(pts)).query([x, y])[0] < min_sep:
            continue
        pts.append((x, y))
    p = np.array(pts)
    return p[:, 0], p[:, 1]


def _rss_mb():
    try:
        for line in open('/proc/self/status'):
            if line.startswith('VmRSS'):
                return int(line.split()[1]) / 1024
    except OSError:
        pass
    return float('nan')


def _release_memory():
    """gc + glibc malloc_trim: hand freed heap back to the OS before the
    artificial-star roman-phot run (it needs ~1.7 GB on a 100k-source SCA)."""
    import gc
    gc.collect()
    try:
        import ctypes
        ctypes.CDLL('libc.so.6').malloc_trim(0)
    except (OSError, AttributeError):
        pass


def crop_arrays(a, box):
    """Copy of the L2 array dict cut to box = (x0, x1, y0, y1) (0-based,
    end exclusive), with the SIP header's CRPIX moved to match."""
    x0, x1, y0, y1 = box
    b = dict(a)
    for k in ('data', 'err', 'dq', 'dumo'):
        if a.get(k) is not None:
            b[k] = np.ascontiguousarray(a[k][y0:y1, x0:x1])
    if a.get('wcs_hdr') is not None:
        h = a['wcs_hdr'].copy()
        h['CRPIX1'] = h['CRPIX1'] - x0
        h['CRPIX2'] = h['CRPIX2'] - y0
        if 'NAXIS1' in h:
            h['NAXIS1'] = x1 - x0
        if 'NAXIS2' in h:
            h['NAXIS2'] = y1 - y0
        b['wcs_hdr'] = h
    return b


def run_ast(a, x, y, mags, *, psf, zp, seed, phot_kwargs, quiet=True):
    """Inject stars at (x, y) (true AB mags `mags`, PSF sampler `psf`) into
    the L2 arrays, run roman-phot's SCA pipeline, return (inputs, result dict)."""
    import roman_phot
    from roman_pointext_demo import build_bad_pixel_mask
    rng = np.random.default_rng(seed)
    conv = a['photcal'] or 1.0
    bad = build_bad_pixel_mask(a['dq'], data=a['data'])
    m = np.asarray(mags, float)
    flux_mjy = 10.0 ** (-0.4 * (m - zp))           # total flux, MJy/sr image units
    inj = render(a['data'].shape, x, y, flux_mjy / conv, psf)   # DN/s
    k = poisson_slope(a['data'], a['err'], bad) if a['err'] is not None else 0.0
    noise = rng.normal(size=inj.shape) * np.sqrt(np.maximum(inj, 0.0) * k)
    data = (a['data'] + inj + noise).astype(np.float32)
    err = None
    if a['err'] is not None:
        err = np.sqrt(a['err'].astype(float) ** 2 + np.maximum(inj, 0.0) * k).astype(np.float32)
    del inj, noise
    a['data'] = a['err'] = None     # the injected copies replace them (memory)
    sca = int(a['detector'][-2:]) if str(a['detector'])[-2:].isdigit() else 0
    res = roman_phot.phot_one_sca_from_arrays(
        data, a['dq'], a['detector'], sca, phot_kwargs=phot_kwargs, quiet=quiet,
        conversion_megajanskys=a['photcal'], filter_name=a['filter_name'],
        start_time=a['start_time'], pixel_area=a['pixel_area'], wcs_hdr=a['wcs_hdr'],
        err=err)
    inputs = dict(x=x, y=y, mag_in=m, flux_in=flux_mjy, poisson_k=k)
    return inputs, res


def match_ast(inputs, res, cat_xy, nbr_img=None):
    """Nearest output row within AST_MATCH_PIX of each injected star."""
    from scipy.spatial import cKDTree
    x, y = inputs['x'], inputs['y']
    n = len(x)
    out = dict(x=x, y=y, mag_in=inputs['mag_in'], recovered=np.zeros(n, bool),
               out_table=np.full(n, '', dtype=object), mag_out=np.full(n, np.nan),
               mag_err=np.full(n, np.nan), mag_aper=np.full(n, np.nan),
               flux_method=np.full(n, '', dtype=object), sep=np.full(n, np.nan))
    best = np.full(n, np.inf)
    for name in ('point_table', 'bright_star_table', 'ext_table'):
        t = res.get(name) if res else None
        if t is None or len(t) == 0:
            continue
        xc = 'x' if 'x' in t.colnames else 'x_centroid'
        yc = 'y' if 'y' in t.colnames else 'y_centroid'
        tx, ty = np.asarray(t[xc], float), np.asarray(t[yc], float)
        good = np.isfinite(tx) & np.isfinite(ty)
        if not good.any():
            continue
        d, j = cKDTree(np.column_stack([tx[good], ty[good]])).query(np.column_stack([x, y]))
        jj = np.flatnonzero(good)[np.minimum(j, good.sum() - 1)]
        take = (d <= AST_MATCH_PIX) & (d < best)
        best[take] = d[take]
        out['sep'][take] = d[take]
        out['recovered'][take] = True
        out['out_table'][take] = name.replace('_table', '')
        for col, key in (('mag_ab', 'mag_out'), ('mag_err', 'mag_err'), ('mag_aper', 'mag_aper'),
                         ('flux_method', 'flux_method')):
            if col in t.colnames:
                vals = np.asarray(t[col])[jj]
                out[key][take] = vals[take]
    out['out_table'] = out['out_table'].astype(str)
    out['flux_method'] = out['flux_method'].astype(str)
    # pre-existing catalog star within 1.5 px: a blend, flag it
    if len(cat_xy[0]):
        d, _ = cKDTree(np.column_stack(cat_xy)).query(np.column_stack([x, y]))
        out['near_cat_pix'] = d
    if nbr_img is not None:
        out['nbr_frac'] = nbr_img
    with np.errstate(invalid='ignore'):
        out['dmag'] = out['mag_out'] - out['mag_in']
        out['pull'] = out['dmag'] / out['mag_err']
    return out


# ---------------------------------------------------------------------------
# Plots
# ---------------------------------------------------------------------------

def _stretch_limits(img):
    v = img[np.isfinite(img)]
    if len(v) == 0:
        return -1, 1
    lo, hi = np.percentile(v, [1, 99.7])
    return lo, hi


def plot_cutouts(path, data_sub, model, resid, err, picks, cat_xy, title, missed=None,
                 model_label='model (catalog ePSF fits)'):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from astropy.visualization import AsinhStretch, ImageNormalize
    h = CUT_SIZE // 2
    fig, axes = plt.subplots(len(picks), 4, figsize=(13, 3.25 * len(picks)))
    axes = np.atleast_2d(axes)
    for row, (name, cx, cy, n) in enumerate(picks):
        sl = (slice(cy - h, cy + h), slice(cx - h, cx + h))
        d = data_sub[sl]
        lo, hi = _stretch_limits(d)
        norm = ImageNormalize(vmin=lo, vmax=hi, stretch=AsinhStretch(0.05))
        rlo, rhi = np.nanpercentile(resid[sl], [1, 99]) if np.isfinite(resid[sl]).any() else (-1, 1)
        rl = max(abs(rlo), abs(rhi))
        panels = ((d, 'data − sky', dict(norm=norm, cmap='gray')),
                  (model[sl], model_label, dict(norm=norm, cmap='gray')),
                  (resid[sl], 'residual', dict(vmin=-rl, vmax=rl, cmap='RdBu_r')),
                  (resid[sl] / err[sl], 'residual / err', dict(vmin=-5, vmax=5, cmap='RdBu_r')))
        for col, (im, lab, kw) in enumerate(panels):
            ax = axes[row, col]
            ax.imshow(im, origin='lower', interpolation='nearest',
                      extent=(cx - h - 0.5, cx + h - 0.5, cy - h - 0.5, cy + h - 0.5), **kw)
            if col == 0:
                ax.set_ylabel(f'{name}\n{n:.0f} sources / {DENSITY_BOX}² px\ny (px)')
                inb = ((cat_xy[0] > cx - h) & (cat_xy[0] < cx + h)
                       & (cat_xy[1] > cy - h) & (cat_xy[1] < cy + h))
                ax.plot(cat_xy[0][inb], cat_xy[1][inb], 'o', mfc='none', mec='#e8a33d',
                        ms=3, mew=0.5)
            if col == 2 and missed is not None:
                mx, my = missed
                inb = (mx > cx - h) & (mx < cx + h) & (my > cy - h) & (my < cy + h)
                ax.plot(mx[inb], my[inb], 's', mfc='none', mec='k', ms=5, mew=0.6)
            ax.set_xlim(cx - h - 0.5, cx + h - 0.5)
            ax.set_ylim(cy - h - 0.5, cy + h - 0.5)
            if row == 0:
                ax.set_title(lab, fontsize=10)
            ax.tick_params(labelsize=7)
    fig.suptitle(title + '\norange circles: catalogued point sources + bright stars; '
                 'black squares: residual peaks > 5σ no point source explains', fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def plot_profile(path, profiles, title):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    for name, (r, res, mod, cres, cmod) in profiles.items():
        axes[0].plot(r, res * 100, 'o-', ms=3, label=name)
        axes[1].plot(r, cres * 100, 'o-', ms=3, label=name)
    for ax in axes:
        ax.axhline(0, color='k', lw=0.7)
        ax.set_xlabel('radius from star (px)')
        ax.grid(alpha=0.3)
    axes[0].set_ylabel('residual in 1-px annulus (% of star flux)')
    axes[1].set_ylabel('cumulative residual (% of star flux)')
    axes[0].legend(fontsize=8)
    axes[0].set_title('median over stars; 0 = ePSF matches the stars', fontsize=9)
    axes[1].set_title('> 0: light the model misses (too narrow / too faint)', fontsize=9)
    fig.suptitle(title, fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def _binned(xv, yv, bins):
    i = np.digitize(xv, bins)
    c, med, lo, hi, n = [], [], [], [], []
    for b in range(1, len(bins)):
        m = (i == b) & np.isfinite(yv)
        if m.sum() < 5:
            continue
        c.append(0.5 * (bins[b - 1] + bins[b]))
        q = np.percentile(yv[m], [16, 50, 84])
        lo.append(q[0]); med.append(q[1]); hi.append(q[2]); n.append(int(m.sum()))
    return np.array(c), np.array(med), np.array(lo), np.array(hi), np.array(n)


def plot_refit(path, mag, dmag_ns, nbr, dmag_rb, title):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.3))
    ok = np.isfinite(mag) & np.isfinite(dmag_ns)
    ax = axes[0]
    ax.plot(mag[ok], dmag_ns[ok] * 1000, ',', color='0.6', alpha=0.4)
    c, med, lo, hi, _ = _binned(mag[ok], dmag_ns[ok] * 1000, np.arange(np.floor(np.nanmin(mag[ok])),
                                                                      np.ceil(np.nanmax(mag[ok])) + 0.5, 0.5))
    ax.errorbar(c, med, yerr=[med - lo, hi - med], fmt='o-', color='C0', ms=4,
                label='neighbour-subtracted, catalog ePSF')
    if dmag_rb is not None:
        okr = np.isfinite(mag) & np.isfinite(dmag_rb)
        c, med, lo, hi, _ = _binned(mag[okr], dmag_rb[okr] * 1000, np.arange(
            np.floor(np.nanmin(mag[okr])), np.ceil(np.nanmax(mag[okr])) + 0.5, 0.5))
        ax.errorbar(c + 0.1, med, yerr=[med - lo, hi - med], fmt='s-', color='C3', ms=4,
                    label='neighbour-subtracted, rebuilt ePSF')
    ax.axhline(0, color='k', lw=0.7)
    ax.set_ylim(-400, 400)
    ax.set_xlabel('catalog mag_ab')
    ax.set_ylabel('refit − catalog (mmag)')
    ax.legend(fontsize=8)
    ax = axes[1]
    okn = ok & np.isfinite(nbr) & (nbr > 0)
    lnb = np.log10(np.clip(nbr[okn], 1e-4, None))
    ax.plot(lnb, dmag_ns[okn] * 1000, ',', color='0.6', alpha=0.4)
    c, med, lo, hi, n = _binned(lnb, dmag_ns[okn] * 1000, np.arange(-4, 1.51, 0.25))
    ax.errorbar(c, med, yerr=[med - lo, hi - med], fmt='o-', color='C0', ms=4)
    ax.axhline(0, color='k', lw=0.7)
    ax.set_ylim(-400, 400)
    ax.set_xlabel('log10 neighbour model flux / own flux in the 7x7 fit box')
    ax.set_ylabel('refit − catalog (mmag), catalog ePSF')
    ax.set_title('< 0: catalog flux was too faint, > 0: neighbour light was counted', fontsize=9)
    ax = axes[2]
    ax.hist(np.log10(np.clip(nbr[np.isfinite(nbr)], 1e-4, None)), bins=60, color='C0')
    ax.set_xlabel('log10 neighbour / own flux in the 7x7 box')
    ax.set_ylabel('stars')
    for ax in axes:
        ax.grid(alpha=0.3)
    fig.suptitle(title, fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def plot_chi(path, chis, dens, resid_map, title):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.3))
    ax = axes[0]
    bins = np.linspace(-10, 10, 101)
    g = np.exp(-0.5 * (0.5 * (bins[1:] + bins[:-1])) ** 2) / np.sqrt(2 * np.pi)
    for name, v in chis.items():
        if len(v):
            ax.hist(np.clip(v, -10, 10), bins=bins, density=True, histtype='step', lw=1.3,
                    label=f'{name} (rstd {1.4826 * np.median(np.abs(v - np.median(v))):.2f})')
    ax.plot(0.5 * (bins[1:] + bins[:-1]), g, 'k--', lw=0.8, label='N(0, 1)')
    ax.set_yscale('log')
    ax.set_ylim(1e-5, 1)
    ax.set_xlabel(f'residual / err on 3x3 star cores (SNR {PROFILE_SNR[0]:.0f}–'
                  f'{PROFILE_SNR[1]:.0f}; clipped at ±10)')
    ax.legend(fontsize=7)
    im = axes[1].imshow(dens, origin='lower', cmap='viridis',
                        extent=(0, dens.shape[1] * DENSITY_BOX, 0, dens.shape[0] * DENSITY_BOX))
    fig.colorbar(im, ax=axes[1], label=f'catalogued sources per {DENSITY_BOX}² px')
    axes[1].set_title('crowding', fontsize=9)
    lim = np.nanpercentile(np.abs(resid_map), 98) if np.isfinite(resid_map).any() else 1
    im = axes[2].imshow(resid_map, origin='lower', cmap='RdBu_r', vmin=-lim, vmax=lim,
                        extent=(0, resid_map.shape[1] * 64, 0, resid_map.shape[0] * 64))
    fig.colorbar(im, ax=axes[2], label='median residual (MJy/sr)')
    axes[2].set_title('residual sky (64 px boxes): > 0 unresolved light, < 0 over-subtracted',
                      fontsize=9)
    fig.suptitle(title, fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def plot_ast(path, ast, title):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.3))
    m = ast['mag_in']
    bins = np.arange(np.floor(m.min()), np.ceil(m.max()) + 0.25, 0.5)
    # crowding at the position, independent of the injected star's brightness
    crowd = ast.get('nbr_flux', ast.get('nbr_frac'))
    groups = [('all', np.ones(len(m), bool))]
    if crowd is not None and np.isfinite(crowd).sum() > 30:
        q1, q2 = np.nanpercentile(crowd, [33.3, 66.7])
        groups += [('least crowded third (catalog light in 7x7 box)', crowd <= q1),
                   ('most crowded third', crowd > q2)]
    point = ast['recovered'] & np.isin(ast['out_table'], ('point', 'bright_star'))
    for k, (name, sel) in enumerate(groups):
        i = np.digitize(m[sel], bins)
        c, f, fp = [], [], []
        for b in range(1, len(bins)):
            mm = i == b
            if mm.sum() >= 5:
                c.append(0.5 * (bins[b - 1] + bins[b]))
                f.append(ast['recovered'][sel][mm].mean())
                fp.append(point[sel][mm].mean())
        axes[0].plot(c, f, 'o-', ms=3, color=f'C{k}', label=f'{name}: any table')
        axes[0].plot(c, fp, 's--', ms=3, color=f'C{k}', alpha=0.6, label=f'{name}: as a point source')
        ok = sel & point & np.isfinite(ast['dmag'])
        cc, med, lo, hi, _ = _binned(m[ok], ast['dmag'][ok] * 1000, bins)
        axes[1].errorbar(cc + 0.05 * k, med, yerr=[med - lo, hi - med], fmt='o-', ms=3,
                         color=f'C{k}', label=name)
    axes[0].set_xlabel('injected mag')
    axes[0].set_ylabel('recovered within 1 px')
    axes[0].set_ylim(0, 1.05)
    axes[0].legend(fontsize=7)
    axes[1].axhline(0, color='k', lw=0.7)
    axes[1].set_ylim(-500, 500)
    axes[1].set_xlabel('injected mag')
    axes[1].set_ylabel('recovered − injected (mmag), median and 16–84 %')
    axes[1].legend(fontsize=7)
    ok = point & np.isfinite(ast['pull'])
    if ok.any():
        v = ast['pull'][ok]
        med = np.median(v)
        axes[2].hist(np.clip(v, -10, 10), bins=np.linspace(-10, 10, 81), density=True,
                     color='C0', alpha=0.7,
                     label=f'median {med:.2f}, rstd {1.4826 * np.median(np.abs(v - med)):.2f}')
        xx = np.linspace(-10, 10, 200)
        axes[2].plot(xx, np.exp(-0.5 * xx ** 2) / np.sqrt(2 * np.pi), 'k--', lw=0.8, label='N(0, 1)')
        axes[2].legend(fontsize=8)
    axes[2].set_xlabel('(recovered − injected) / quoted mag_err')
    for ax in axes:
        ax.grid(alpha=0.3)
    fig.suptitle(title, fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def _write_csv(path, cols):
    import csv
    keys = list(cols)
    n = len(next(iter(cols.values()))) if cols else 0
    with open(path, 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(keys)
        for i in range(n):
            row = []
            for k in keys:
                v = cols[k][i]
                if isinstance(v, (float, np.floating)):
                    row.append('' if not np.isfinite(v) else f'{float(v):.6g}')
                elif isinstance(v, (bool, np.bool_)):
                    row.append(int(v))
                else:
                    row.append(v)
            w.writerow(row)


def _json_default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, (np.bool_,)):
        return bool(o)
    return str(o)


def _binned_rows(xv, yv, bins, name):
    c, med, lo, hi, n = _binned(xv, yv, bins)
    return [dict(quantity=name, bin=float(a), median=float(b), p16=float(l), p84=float(h), n=int(k))
            for a, b, l, h, k in zip(c, med, lo, hi, n)]


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def build_parser():
    p = argparse.ArgumentParser(
        prog='roman-crowd-check',
        description='Visual and quantitative checks of roman-phot photometry on one SCA of a '
                    'crowded field: model/residual images, neighbour-subtracted refit, ePSF '
                    'rebuilt from neighbour-subtracted stars, artificial stars (issue #200).')
    p.add_argument('exposure_dir', help='roman-phot exposure folder (or a file in it)')
    p.add_argument('--sca', type=int, default=None, help='SCA number (1-18)')
    p.add_argument('--l2-dir', default=None,
                   help='local *_cal.asdf folder or file (default: stream from MAST)')
    p.add_argument('--server', default=None, help='MAST server (default production)')
    p.add_argument('--out-dir', default=None,
                   help='output folder (default <exposure folder>/crowd_check)')
    p.add_argument('--epsf', default=None,
                   help='ePSF FITS to model the catalog with (default: the exposure\'s own '
                        '{exp}_sca{NN}_epsf.fits; needed when roman-phot built none)')
    p.add_argument('--refit-passes', type=int, default=REFIT_PASSES,
                   help=f'Gauss-Seidel passes of the neighbour-subtracted refit '
                        f'(default {REFIT_PASSES}; 0 = no refit, no rebuild)')
    p.add_argument('--no-rebuild', action='store_true',
                   help='skip the ePSF rebuilt from neighbour-subtracted stars')
    p.add_argument('--rebuild-stars', type=int, default=REBUILD_MAX_STARS,
                   help=f'stars for the rebuilt ePSF (default {REBUILD_MAX_STARS})')
    p.add_argument('--ast', type=int, default=0, metavar='N',
                   help='inject N artificial stars and run roman-phot\'s SCA pipeline on the '
                        'result (~3 min and ~1.7 GB for a 100k-source SCA; default 0 = off)')
    p.add_argument('--ast-psf', default='rebuilt',
                   help='PSF of the injected stars: rebuilt (default; the catalog ePSF when '
                        'there is no rebuild), catalog, or an ePSF FITS file')
    p.add_argument('--ast-mags', nargs=2, type=float, default=None, metavar=('BRIGHT', 'FAINT'),
                   help='injected magnitude range (default: catalog 2nd percentile to 99th + 0.5)')
    p.add_argument('--ast-box', nargs=4, type=int, default=None, metavar=('X0', 'X1', 'Y0', 'Y1'),
                   help='run the artificial-star test on this part of the SCA only (0-based px, '
                        'end exclusive): roman-phot\'s memory scales with the area, e.g. '
                        '0 2048 0 2048 needs ~1/4')
    p.add_argument('--ast-seed', type=int, default=1)
    p.add_argument('--ast-phot-args', default='',
                   help='extra roman-phot flags for the artificial-star run, e.g. '
                        '"--epsf-lib LIB" (defaults: roman-phot\'s, depth and dumo off)')
    p.add_argument('--repeat', nargs=2, metavar=('STARS_A', 'STARS_B'), default=None,
                   help='instead of a check: compare two {exp}_sca{NN}_crowd_stars.csv tables of '
                        'back-to-back exposures (same pointing) and write the repeatability of '
                        'each method; exposure_dir is then the output prefix')
    p.add_argument('--repeat-snr', type=float, default=50.0,
                   help='minimum SNR in both exposures for --repeat (default 50)')
    p.add_argument('--quiet', action='store_true')
    return p


@roman_cmdlog.logged('roman-crowd-check')
def main(argv=None):
    args = build_parser().parse_args(argv)
    if args.repeat:
        repeat(args.repeat, args.exposure_dir, snr_min=args.repeat_snr, quiet=args.quiet)
        return 0
    if args.sca is None:
        raise SystemExit('--sca is required')
    import roman_epsf
    folder, label = find_exposure(args.exposure_dir)
    sca = args.sca
    tag = f'{label}_sca{sca:02d}'
    out_dir = args.out_dir or os.path.join(folder, 'crowd_check')
    os.makedirs(out_dir, exist_ok=True)
    pre = os.path.join(out_dir, f'{tag}_crowd')
    report = dict(exposure=label, sca=sca, exposure_dir=os.path.abspath(folder))
    t_start = time.time()

    summ = load_summary(folder, label, sca)
    zp = float(summ.get('zp_ab') or 'nan')
    scale = float(summ.get('psf_flux_scale') or 'nan')
    report['catalog'] = {k: summ.get(k) for k in (
        'n_point', 'n_bright_stars', 'n_artifact', 'n_extended', 'epsf_n_stars', 'epsf_fwhm',
        'epsf_ee50', 'epsf_ee80', 'psf_flux_scale', 'n_psf_scale_stars', 'psf_fit_chi2r',
        'crowd_frac', 'zp_ab', 'epsf_reason')}
    epsf_path = args.epsf or os.path.join(folder, f'{tag}_epsf.fits')
    if not os.path.exists(epsf_path):
        raise SystemExit(f'no ePSF {epsf_path}: roman-phot built none for this SCA '
                         f'({summ.get("epsf_reason", "")}); pass --epsf FILE')
    epsf_arr, epsf_os = load_epsf(epsf_path)
    sampler = roman_epsf.epsf_sampler(epsf_arr, epsf_os)
    report['epsf_file'] = os.path.abspath(epsf_path)

    _log(f'{tag}: reading the catalog')
    cat, others = load_catalog(folder, label, sca)
    n_cat = len(cat['x'])
    _log(f'  {n_cat} point sources + bright stars; zp_ab {zp:.3f}, psf_flux_scale {scale:.3f}')

    _log(f'{tag}: reading the L2 file' + (f' from {args.l2_dir}' if args.l2_dir else ' from MAST'))
    a = load_l2(label, sca, l2_dir=args.l2_dir, server=args.server)
    data, err, bkgd = prepare(a)
    data_sub = np.asarray(bkgd['data_sub'], float)
    bad = bkgd['bad_mask'] if bkgd.get('hot_mask') is None else (bkgd['bad_mask'] | bkgd['hot_mask'])
    mask, _ = roman_epsf.psf_fit_mask(a['dq'], bad)
    rms_med = float(bkgd['rms_med'])
    del data, bkgd, bad       # ~1 GB of background products: the crowded SCAs run near the limit
    shape = data_sub.shape
    filt = a['filter_name']
    title = f'{label} SCA {sca:02d} ({filt})'

    # ---- 1. model + residual with the catalog fluxes ----
    x, y, f, drawn = model_from_catalog(cat, sampler, shape, scale)
    _log(f'{tag}: drawing {drawn.sum()} stars')
    model = render(shape, x[drawn], y[drawn], f[drawn], sampler)
    resid = data_sub - model
    snr = np.asarray(cat.get('snr_psf', cat.get('snr')), float)
    snr = np.where(np.isfinite(snr), snr, np.asarray(cat.get('snr', snr), float))
    kind = np.asarray(cat['kind']).astype(str)
    box = np.asarray(cat['psf_box'], float)
    masked_frac = np.asarray(cat.get('psf_masked_frac', np.zeros(n_cat)), float)
    # refitted: every star whose core is not masked (saturated stars keep the
    # catalog's big-box fit)
    small = drawn & ((box == 2 * FIT_HALF + 1) | ~np.isfinite(box)) & ~(masked_frac > 0.2)
    prof_sel = small & (snr >= PROFILE_SNR[0]) & (snr <= PROFILE_SNR[1])
    prof_sel &= ~(masked_frac >= 0.01) & (kind == 'point')
    dens = density_map(x[drawn], y[drawn], shape)
    picks = pick_cutouts(dens, shape)
    known_x, known_y = x[drawn], y[drawn]
    mx, my, msnr, mnear = missed_peaks(resid, err, mask, known_x, known_y, sampler, others=others)
    report['missed_peaks'] = dict(
        n=int(len(mx)), per_1000_stars=float(1000 * len(mx) / max(drawn.sum(), 1)),
        **{f'near_{k}': int((mnear == k).sum()) for k in ('artifacts', 'extended_sources', '')})
    _log(f'  {len(mx)} residual peaks > {MISSED_NSIGMA}σ with no point source '
         f'({report["missed_peaks"]["near_artifacts"]} on artifact rows, '
         f'{report["missed_peaks"]["near_extended_sources"]} on extended rows)')
    plot_cutouts(f'{pre}_cutouts.png', data_sub, model, resid, err, picks,
                 (known_x, known_y), title + ': catalog as measured by roman-phot', (mx, my))
    _write_csv(f'{pre}_missed.csv', dict(x=mx, y=my, snr=msnr, near=mnear))
    profiles = {'catalog fluxes, catalog ePSF':
                radial_profile(resid, x[prof_sel], y[prof_sel], f[prof_sel], sampler)}
    chis = {'catalog': core_chi(resid, err, mask, x[prof_sel], y[prof_sel])}
    report['core_chi'] = {'catalog': chi_stats(chis['catalog'])}
    nbr = (box_sums(model, x, y, FIT_HALF) - own_box_sum(x, y, f, sampler, FIT_HALF))
    with np.errstate(invalid='ignore', divide='ignore'):
        nbr = nbr / own_box_sum(x, y, f, sampler, FIT_HALF)
    report['neighbour_frac_quantiles'] = {
        q: float(np.nanpercentile(nbr[small], q)) for q in (10, 50, 90)} if small.any() else {}

    def _resid_sky(r):
        b = 64
        ny, nx = r.shape
        rr = np.where(mask, np.nan, r)[:ny // b * b, :nx // b * b]
        return np.nanmedian(rr.reshape(ny // b, b, nx // b, b).transpose(0, 2, 1, 3)
                            .reshape(ny // b, nx // b, -1), axis=2)
    rsky = _resid_sky(resid)
    report['residual_sky'] = dict(median=float(np.nanmedian(rsky)),
                                  rms_bkg=rms_med)

    star_cols = dict(x=x, y=y, ra=np.asarray(cat.get('ra', np.full(n_cat, np.nan)), float),
                     dec=np.asarray(cat.get('dec', np.full(n_cat, np.nan)), float), kind=kind,
                     refit=small, mag_ab=np.asarray(cat['mag_ab'], float),
                     mag_err=np.asarray(cat.get('mag_err', np.full(n_cat, np.nan)), float),
                     snr=snr, flux_psf=f, nbr_frac=nbr)
    r_ap = 2.5 * 1.5   # roman-phot's default aperture (2.5 x 1.5 px)
    apc = np.asarray(cat.get('ap_corr', np.full(n_cat, np.nan)), float)

    # catalog scale re-measured on the neighbour-subtracted image (catalog ePSF)
    resid_cat = resid
    cal = small & (snr >= CAL_SNR_MIN)
    img_ns = resid_cat.copy()
    render(shape, x[cal], y[cal], f[cal], sampler, out=img_ns)   # only the cal stars themselves
    sc_ns_cat, n_sc = flux_scale_isolated(img_ns, x, y, f, apc, cal, r_ap, sampler)
    del img_ns, resid, resid_cat, model
    report['flux_scale'] = dict(catalog=scale, catalog_epsf_neighbour_subtracted=sc_ns_cat,
                                n_stars=n_sc)
    ep_rows = [epsf_quality_row('catalog', epsf_arr, epsf_os, dict(n_stars=summ.get('epsf_n_stars')))]

    # ---- 2. neighbour-subtracted refit, catalog ePSF ----
    dmag_ns = np.full(n_cat, np.nan)
    dmag_rb = None
    rb_arr = None
    if args.refit_passes > 0 and small.any():
        _log(f'{tag}: neighbour-subtracted refit of {small.sum()} stars (catalog ePSF)')
        xr, yr, fr, fer, chir, okr, resid_ns = refit_all(
            data_sub, err, mask, x, y, np.where(drawn, f, 0.0), small, sampler,
            passes=args.refit_passes, quiet=args.quiet)
        with np.errstate(invalid='ignore', divide='ignore'):
            dmag_ns = np.where(okr, -2.5 * np.log10(fr / f), np.nan)
        star_cols.update(x_ns=xr, y_ns=yr, flux_ns=fr, dmag_ns=dmag_ns, chi2r_ns=chir,
                         mag_ns=star_cols['mag_ab'] + dmag_ns)
        profiles['neighbour-subtracted, catalog ePSF'] = radial_profile(
            resid_ns, xr[prof_sel & okr], yr[prof_sel & okr], fr[prof_sel & okr], sampler)
        chis['refit, catalog ePSF'] = core_chi(resid_ns, err, mask, xr[prof_sel & okr],
                                               yr[prof_sel & okr])
        report['core_chi']['refit_catalog_epsf'] = chi_stats(chis['refit, catalog ePSF'])
        report['refit_catalog_epsf'] = _dmag_report(dmag_ns, snr, nbr, small)
        # ---- 3. ePSF rebuilt from neighbour-subtracted stars ----
        if not args.no_rebuild:
            cur = dict(x=xr, y=yr, f=fr, ok=okr, resid=resid_ns, sampler=sampler)
            sky_tot = None
            snr_ns = np.where(okr, fr / fer, np.nan)
            for cyc in range(REBUILD_CYCLES):
                sel = pick_rebuild_stars(cur['x'], cur['y'], cur['f'], snr_ns, cur['ok'] & small,
                                         mask, shape, max_stars=args.rebuild_stars)
                if len(sel) < roman_epsf.EPSF_MIN_STARS:
                    _log(f'  only {len(sel)} rebuild stars: no rebuilt ePSF')
                    break
                # the sky under the crowd, re-estimated without the stars
                sky = residual_sky_map(cur['resid'], mask)
                img = cur['resid'] - sky
                # cur['resid'] already has the earlier cycles' sky removed
                sky = sky if sky_tot is None else sky + sky_tot
                render(shape, cur['x'][sel], cur['y'][sel], cur['f'][sel], cur['sampler'], out=img)
                _log(f'{tag}: rebuild {cyc + 1}/{REBUILD_CYCLES}: ePSF from {len(sel)} '
                     f'neighbour-subtracted stars')
                rb_arr, rb_info = roman_epsf.build_epsf(img, cur['x'][sel], cur['y'][sel],
                                                        err=err, bad=mask)
                del img
                cur['resid'] = resid_ns = None
                rb_os = rb_info['oversampling']
                rb_sampler = roman_epsf.epsf_sampler(rb_arr, rb_os)
                # start from the catalog positions + the refit fluxes rescaled to the new model
                xr2, yr2, fr2, fer2, chir2, okr2, resid_rb = refit_all(
                    data_sub - sky, err, mask, cur['x'], cur['y'], np.where(drawn, cur['f'], 0.0),
                    small, rb_sampler, passes=args.refit_passes, quiet=args.quiet)
                report.setdefault('sky_correction', []).append(dict(
                    cycle=cyc + 1, median=float(np.median(sky)),
                    p5=float(np.percentile(sky, 5)), p95=float(np.percentile(sky, 95))))
                sky_tot = sky_last = sky
                cur = dict(x=xr2, y=yr2, f=fr2, ok=okr2, resid=resid_rb, sampler=rb_sampler)
                snr_ns = np.where(okr2, fr2 / fer2, np.nan)
                ep_rows.append(epsf_quality_row(f'rebuilt {cyc + 1}', rb_arr, rb_os, rb_info))
            if rb_arr is not None:
                from astropy.io import fits
                fits.PrimaryHDU(rb_arr.astype(np.float32), header=fits.Header(
                    [('OVERSAMP', rb_os), ('NSTARS', rb_info['n_stars']),
                     ('COMMENT', 'roman-crowd-check: ePSF from neighbour-subtracted stars')])
                ).writeto(f'{pre}_epsf_rebuilt.fits', overwrite=True)
                resid_rb = cur['resid']
                xr2, yr2, fr2, okr2 = cur['x'], cur['y'], cur['f'], cur['ok']
                # scale of the rebuilt ePSF, then magnitudes on the catalog's zeropoint
                cal2 = okr2 & small & (snr_ns >= CAL_SNR_MIN)
                img_ns = resid_rb.copy()
                render(shape, xr2[cal2], yr2[cal2], fr2[cal2], rb_sampler, out=img_ns)
                sc_rb, n_rb = flux_scale_isolated(img_ns, xr2, yr2, fr2, apc, cal2, r_ap,
                                                  rb_sampler)
                del img_ns
                report['flux_scale']['rebuilt_epsf_neighbour_subtracted'] = sc_rb
                s_cat = scale if np.isfinite(scale) else 1.0
                with np.errstate(invalid='ignore', divide='ignore'):
                    dmag_rb = np.where(okr2, -2.5 * np.log10(sc_rb * fr2 / (s_cat * f)), np.nan)
                star_cols.update(flux_rb=fr2, dmag_rb=dmag_rb, mag_rb=star_cols['mag_ab'] + dmag_rb)
                profiles['neighbour-subtracted, rebuilt ePSF'] = radial_profile(
                    resid_rb, xr2[prof_sel & okr2], yr2[prof_sel & okr2],
                    fr2[prof_sel & okr2], rb_sampler)
                chis['refit, rebuilt ePSF'] = core_chi(resid_rb, err, mask,
                                                       xr2[prof_sel & okr2], yr2[prof_sel & okr2])
                report['core_chi']['refit_rebuilt_epsf'] = chi_stats(chis['refit, rebuilt ePSF'])
                report['refit_rebuilt_epsf'] = _dmag_report(dmag_rb, snr, nbr, small)
                model_rb = data_sub - sky_last - resid_rb
                del sky_last
                mx2, my2, msnr2, mnear2 = missed_peaks(resid_rb, err, mask, known_x, known_y,
                                                       rb_sampler, others=others)
                report['missed_peaks_rebuilt'] = dict(
                    n=int(len(mx2)), per_1000_stars=float(1000 * len(mx2) / max(drawn.sum(), 1)),
                    **{f'near_{k}': int((mnear2 == k).sum())
                       for k in ('artifacts', 'extended_sources', '')})
                _write_csv(f'{pre}_missed_rebuilt.csv', dict(x=mx2, y=my2, snr=msnr2, near=mnear2))
                plot_cutouts(f'{pre}_cutouts_rebuilt.png', data_sub, model_rb, resid_rb, err,
                             picks, (known_x, known_y),
                             title + ': neighbour-subtracted refit with the rebuilt ePSF '
                             '(+ sky re-estimated without the stars)', (mx2, my2),
                             model_label='model (rebuilt ePSF, refitted)')
                del model_rb
                rsky_rb = _resid_sky(resid_rb)
                report['residual_sky']['median_rebuilt'] = float(np.nanmedian(rsky_rb))
        del resid_ns
    report['epsf'] = ep_rows
    plot_profile(f'{pre}_profile.png', profiles, title + ': stacked residual of '
                 f'{prof_sel.sum()} stars (SNR {PROFILE_SNR[0]:.0f}–{PROFILE_SNR[1]:.0f})')
    plot_chi(f'{pre}_chi.png', chis, dens, rsky, title)
    if args.refit_passes > 0 and small.any():
        plot_refit(f'{pre}_refit.png', np.asarray(cat['mag_ab'], float),
                   np.where(small, dmag_ns, np.nan), np.where(small, nbr, np.nan),
                   None if dmag_rb is None else np.where(small, dmag_rb, np.nan),
                   title + ': how much the neighbours moved the catalog magnitudes')
    _write_csv(f'{pre}_stars.csv', star_cols)
    _write_csv(f'{pre}_epsf.csv', {k: [r.get(k) for r in ep_rows] for k in
                                   ('epsf', 'n_stars', 'oversampling', 'fwhm_pix', 'ee50_pix',
                                    'ee80_pix', 'ellipticity')})
    del data_sub

    # ---- 4. artificial stars ----
    if args.ast > 0:
        import shlex
        import roman_phot
        if args.ast_psf == 'catalog' or (args.ast_psf == 'rebuilt' and rb_arr is None):
            ast_sampler, ast_name = sampler, 'catalog ePSF'
        elif args.ast_psf == 'rebuilt':
            ast_sampler, ast_name = roman_epsf.epsf_sampler(rb_arr, rb_os), 'rebuilt ePSF'
        else:
            arr, o = load_epsf(args.ast_psf)
            ast_sampler, ast_name = roman_epsf.epsf_sampler(arr, o), os.path.basename(args.ast_psf)
        if args.ast_mags:
            lo, hi = args.ast_mags
        else:
            mags = np.asarray(cat['mag_ab'], float)
            mags = mags[np.isfinite(mags)]
            lo, hi = np.percentile(mags, 2), np.percentile(mags, 99) + 0.5
        rng = np.random.default_rng(args.ast_seed + 1000)
        mag_in = rng.uniform(lo, hi, args.ast)
        pargs = roman_phot.build_parser().parse_args(
            ['--no-depth', '--no-dumo', '--no-zodi', '--no-rbt'] + shlex.split(args.ast_phot_args))
        phot_kwargs = roman_phot.phot_kwargs_from_args(pargs)
        box = tuple(args.ast_box) if args.ast_box else (0, shape[1], 0, shape[0])
        bx0, bx1, by0, by1 = box
        ax_, ay_ = ast_positions(args.ast, (by1 - by0, bx1 - bx0),
                                 np.random.default_rng(args.ast_seed), bad=mask[by0:by1, bx0:bx1])
        ax_, ay_ = ax_ + bx0, ay_ + by0          # SCA pixels
        mag_in = mag_in[:len(ax_)]
        # crowding at each injected position from the catalog model: neighbour
        # flux in the 7x7 box / the injected star's own (before roman-phot runs:
        # its ~1.7 GB has to fit next to this process)
        own = own_box_sum(ax_, ay_, 10.0 ** (-0.4 * (mag_in - zp))
                          / (scale if np.isfinite(scale) else 1.0), sampler, FIT_HALF)
        model_cat = render(shape, known_x, known_y, f[drawn], sampler)
        nb_flux = box_sums(model_cat, ax_, ay_, FIT_HALF)
        nb = nb_flux / own
        del model_cat, err, mask, cat, star_cols, others
        if args.ast_box:
            a = crop_arrays(a, box)
        _release_memory()
        _log(f'{tag}: {len(ax_)} artificial stars ({ast_name}, mag {lo:.2f}–{hi:.2f}), '
             f'running roman-phot on ' + (f'x {bx0}-{bx1}, y {by0}-{by1}' if args.ast_box
                                          else 'the SCA') + f' (this process: {_rss_mb():.0f} MB)')
        t0 = time.time()
        inputs, res = run_ast(a, ax_ - bx0, ay_ - by0, mag_in, psf=ast_sampler, zp=zp,
                              seed=args.ast_seed, phot_kwargs=phot_kwargs, quiet=args.quiet)
        _log(f'  roman-phot took {time.time() - t0:.0f} s')
        ast = match_ast(inputs, res, (known_x - bx0, known_y - by0), nb)
        ast['nbr_flux'] = nb_flux
        ast['x'], ast['y'] = ast['x'] + bx0, ast['y'] + by0
        diag = (res or {}).get('diag', {}) or {}
        report['ast'] = dict(
            n=int(len(ast['x'])), psf=ast_name, mags=[float(lo), float(hi)], box=list(box),
            poisson_k=inputs['poisson_k'], seed=args.ast_seed,
            run_epsf_n_stars=diag.get('epsf_n_stars'), run_psf_flux_scale=diag.get('psf_flux_scale'),
            recovered=float(np.mean(ast['recovered'])),
            recovered_point=float(np.mean(ast['recovered']
                                          & np.isin(ast['out_table'], ('point', 'bright_star')))),
            bins=_binned_rows(ast['mag_in'][np.isfinite(ast['dmag'])],
                              ast['dmag'][np.isfinite(ast['dmag'])],
                              np.arange(np.floor(lo), np.ceil(hi) + 0.5, 0.5), 'dmag'))
        okp = np.isfinite(ast['pull'])
        if okp.any():
            v = ast['pull'][okp]
            report['ast']['pull_median'] = float(np.median(v))
            report['ast']['pull_rstd'] = float(1.4826 * np.median(np.abs(v - np.median(v))))
        # recovery and bias in the crowding thirds (catalog light at the position)
        q = np.nanpercentile(nb_flux, [33.3, 66.7])
        for lab, m in (('least_crowded_third', nb_flux <= q[0]), ('most_crowded_third', nb_flux > q[1])):
            ok_ = m & np.isfinite(ast['dmag'])
            report['ast'][lab] = dict(recovered=float(np.mean(ast['recovered'][m])),
                                      dmag_median=float(np.median(ast['dmag'][ok_])) if ok_.any() else None)
        _write_csv(f'{pre}_ast.csv', {k: v for k, v in ast.items()})
        plot_ast(f'{pre}_ast.png', ast, title + f': {len(ast["x"])} artificial stars '
                 f'({ast_name}) through roman-phot')
    report['seconds'] = round(time.time() - t_start, 1)
    with open(f'{pre}_report.json', 'w') as fh:
        json.dump(report, fh, indent=1, default=_json_default)
    _print_report(report)
    return 0


def flux_scale_isolated(img_ns, x, y, f, apc, sel, r_ap, sampler):
    """ap_corr * aperture / ePSF flux on an image holding only the `sel` stars
    (everything else subtracted): the PSF -> aperture scale without the
    neighbours' light in the aperture."""
    use = sel & np.isfinite(apc) & np.isfinite(f) & (f > 0)
    if use.sum() < 10:
        return float('nan'), int(use.sum())
    ap = aperture_on(img_ns, x[use], y[use], r_ap)
    return float(np.median(apc[use] * ap / f[use])), int(use.sum())


def _dmag_report(dmag, snr, nbr, sel):
    out = {}
    for name, m in (('snr_gt_50', sel & (snr > 50)), ('snr_10_50', sel & (snr > 10) & (snr <= 50))):
        v = dmag[m & np.isfinite(dmag)]
        if len(v):
            out[name] = dict(n=int(len(v)), median_mmag=float(1000 * np.median(v)),
                             rstd_mmag=float(1000 * 1.4826 * np.median(np.abs(v - np.median(v)))))
        nb = nbr[m & np.isfinite(dmag)]
        if len(v) > 20:
            q = np.nanpercentile(nb, [33.3, 66.7])
            for lab, mm in (('least_crowded_third', nb <= q[0]), ('most_crowded_third', nb > q[1])):
                if mm.any():
                    out[name][lab + '_median_mmag'] = float(1000 * np.median(v[mm]))
    return out


REPEAT_MATCH_ARCSEC = 0.1
REPEAT_METHODS = (('mag_ab', 'catalog (roman-phot)'), ('mag_ns', 'neighbour-subtracted, catalog ePSF'),
                  ('mag_rb', 'neighbour-subtracted, rebuilt ePSF'))


def repeat(paths, out_prefix, *, snr_min=50.0, quiet=False):
    """Back-to-back repeatability of the same stars in two `_crowd_stars.csv`
    tables (two exposures, same pointing): robust std of the magnitude
    difference / sqrt(2) per method, vs magnitude and vs crowding, against
    the quoted errors. Writes {out_prefix}_repeat.csv/.png/.json."""
    import csv
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    tabs = []
    for p in paths[:2]:
        rows = list(csv.DictReader(open(p, newline='')))
        t = {}
        for k in rows[0]:
            try:
                t[k] = np.array([float(r[k]) if r[k] != '' else np.nan for r in rows])
            except ValueError:
                t[k] = np.array([r[k] for r in rows])
        tabs.append(t)
    a, b = tabs
    ca = SkyCoord(a['ra'] * u.deg, a['dec'] * u.deg)
    cb = SkyCoord(b['ra'] * u.deg, b['dec'] * u.deg)
    j, sep, _ = ca.match_to_catalog_sky(cb)
    ok = (sep.arcsec < REPEAT_MATCH_ARCSEC) & np.isfinite(a['ra'])
    ia, ib = np.flatnonzero(ok), j[ok]
    snr = np.minimum(a['snr'][ia], b['snr'][ib])
    nbr = np.nanmax(np.c_[a['nbr_frac'][ia], b['nbr_frac'][ib]], axis=1)
    mag = 0.5 * (a['mag_ab'][ia] + b['mag_ab'][ib])
    refit = (a.get('refit', np.ones(len(a['ra'])))[ia] > 0) & (b.get('refit', np.ones(len(b['ra'])))[ib] > 0)
    sel = refit & (snr >= snr_min)
    with np.errstate(invalid='ignore'):
        expect = np.hypot(a['mag_err'][ia], b['mag_err'][ib]) / np.sqrt(2)
    out = dict(inputs=[os.path.abspath(p) for p in paths[:2]], n_matched=int(ok.sum()),
               snr_min=snr_min, n_used=int(sel.sum()))
    rstd = lambda v: float(1.4826 * np.median(np.abs(v - np.median(v)))) if len(v) > 5 else np.nan  # noqa: E731
    out['expected_mmag'] = 1000 * float(np.nanmedian(expect[sel]))
    q = np.nanpercentile(nbr[sel], [33.3, 66.7]) if sel.any() else (np.nan, np.nan)
    rows = []
    for col, name in REPEAT_METHODS:
        if col not in a or col not in b:
            continue
        d = (a[col][ia] - b[col][ib]) / np.sqrt(2)
        good = sel & np.isfinite(d)
        res = dict(method=name, column=col, n=int(good.sum()), rstd_mmag=1000 * rstd(d[good]),
                   offset_mmag=1000 * float(np.median(d[good])) * np.sqrt(2) if good.any() else np.nan)
        for lab, m in (('least_crowded_third', nbr <= q[0]), ('most_crowded_third', nbr > q[1])):
            res[f'{lab}_rstd_mmag'] = 1000 * rstd(d[good & m])
        out[col] = res
        for lo in np.arange(np.floor(np.nanmin(mag[good])) if good.any() else 0,
                            np.ceil(np.nanmax(mag[good])) if good.any() else 0, 0.5):
            m = good & (mag >= lo) & (mag < lo + 0.5)
            if m.sum() > 20:
                rows.append(dict(method=col, mag=lo + 0.25, n=int(m.sum()),
                                 rstd_mmag=1000 * rstd(d[m]),
                                 expected_mmag=1000 * float(np.nanmedian(expect[m]))))
    _write_csv(f'{out_prefix}_repeat.csv', {k: [r[k] for r in rows] for k in
                                             ('method', 'mag', 'n', 'rstd_mmag', 'expected_mmag')})
    with open(f'{out_prefix}_repeat.json', 'w') as fh:
        json.dump(out, fh, indent=1, default=_json_default)
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.3))
    for k, (col, name) in enumerate(REPEAT_METHODS):
        rr = [r for r in rows if r['method'] == col]
        if rr:
            axes[0].plot([r['mag'] for r in rr], [r['rstd_mmag'] for r in rr], 'o-', ms=3,
                         color=f'C{k}', label=name)
    rr = [r for r in rows if r['method'] == 'mag_ab']
    axes[0].plot([r['mag'] for r in rr], [r['expected_mmag'] for r in rr], 'k--', lw=1,
                 label='expected from mag_err')
    axes[0].set_yscale('log')
    axes[0].set_xlabel('mag_ab')
    axes[0].set_ylabel('robust std of Δmag / √2 (mmag)')
    axes[0].legend(fontsize=8)
    lb = np.log10(np.clip(nbr, 1e-4, None))
    for k, (col, name) in enumerate(REPEAT_METHODS):
        if col not in a:
            continue
        d = (a[col][ia] - b[col][ib]) / np.sqrt(2)
        good = sel & np.isfinite(d)
        edges = np.arange(-3, 1.01, 0.25)
        i = np.digitize(lb, edges)
        cc, vv = [], []
        for bb in range(1, len(edges)):
            m = good & (i == bb)
            if m.sum() > 20:
                cc.append(0.5 * (edges[bb - 1] + edges[bb]))
                vv.append(1000 * rstd(d[m]))
        axes[1].plot(cc, vv, 'o-', ms=3, color=f'C{k}', label=name)
    axes[1].axhline(out['expected_mmag'], color='k', ls='--', lw=1, label='expected (median)')
    axes[1].set_yscale('log')
    axes[1].set_xlabel('log10 neighbour / own flux in the 7x7 box (larger of the two)')
    axes[1].set_ylabel('robust std of Δmag / √2 (mmag)')
    axes[1].legend(fontsize=8)
    for ax in axes:
        ax.grid(alpha=0.3, which='both')
    fig.suptitle(f'back-to-back repeatability, SNR ≥ {snr_min:.0f}: '
                 f'{os.path.basename(paths[0])[:30]} vs {os.path.basename(paths[1])[:30]}',
                 fontsize=10)
    fig.tight_layout()
    fig.savefig(f'{out_prefix}_repeat.png', dpi=110)
    plt.close(fig)
    if not quiet:
        print(f"matched {out['n_matched']} stars, {out['n_used']} with SNR >= {snr_min:.0f}; "
              f"expected {out['expected_mmag']:.1f} mmag")
        for col, name in REPEAT_METHODS:
            if col in out:
                r = out[col]
                print(f"  {name:38s} {r['rstd_mmag']:7.1f} mmag  (least crowded third "
                      f"{r['least_crowded_third_rstd_mmag']:.1f}, most "
                      f"{r['most_crowded_third_rstd_mmag']:.1f}); offset {r['offset_mmag']:+.1f}")
    return out


def _print_report(r):
    c = r.get('catalog', {})
    print(f"\n{r['exposure']} SCA {r['sca']:02d}")
    print(f"  catalog: {c.get('n_point')} point, ePSF from {c.get('epsf_n_stars')} stars "
          f"(EE80 {c.get('epsf_ee80')}), psf_flux_scale {c.get('psf_flux_scale')}")
    for e in r.get('epsf', []):
        print(f"  ePSF {e['epsf']:12s} n={e.get('n_stars')}  FWHM {e['fwhm_pix']:.2f}  "
              f"EE50 {e['ee50_pix']:.2f}  EE80 {e['ee80_pix']:.2f} px")
    for k, v in r.get('flux_scale', {}).items():
        print(f"  flux scale {k}: {v}")
    for k, v in r.get('core_chi', {}).items():
        print(f"  core resid/err {k}: median {v['median']:.2f}, rstd {v['rstd']:.2f}, "
              f"|chi|>5 {v['frac_gt5']:.3f}")
    for k in ('missed_peaks', 'missed_peaks_rebuilt'):
        if k in r:
            m = r[k]
            print(f"  {k}: {m.get('n')} residual peaks > {MISSED_NSIGMA:.0f} sigma with no "
                  f"point source ({m.get('per_1000_stars', 0):.0f} per 1000 stars; "
                  f"{m.get('near_artifacts')} on artifact rows, "
                  f"{m.get('near_extended_sources')} on extended rows)")
    for k in ('refit_catalog_epsf', 'refit_rebuilt_epsf'):
        if k in r:
            print(f"  {k}: {json.dumps(r[k], default=_json_default)}")
    if 'ast' in r:
        a = r['ast']
        print(f"  artificial stars: {a['n']} ({a['psf']}), recovered {a['recovered']:.3f}, "
              f"as point {a['recovered_point']:.3f}, pull median {a.get('pull_median')}, "
              f"rstd {a.get('pull_rstd')}")


if __name__ == '__main__':
    sys.exit(main())
