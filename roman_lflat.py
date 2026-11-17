#!/usr/bin/env python
"""Large-scale flat field (L-flat) from stars seen at many detector positions.

A dithered star field puts the same star on different pixels and SCAs. If
the flat field were right, every detection would read the same magnitude;
what changes smoothly with detector position is the large-scale flat error.
`roman-lflat fit` measures it from roman-phot-style exposure folders
(roman-phot, or MAST's own catalogs via `roman-l4 fetch`), per filter:

    m_meas - 2.5 log10 PAM  =  m_star  +  L_sca(x, y)  [+ zp_exposure]

L_sca = Legendre polynomial of total degree `--degree` (default 4) on each
SCA's 4088 x 4088 science pixels; its constant term is the SCA's offset, so
detector-to-detector steps come out too (the stars that cross a chip gap tie
SCAs together). The star magnitudes are eliminated exactly (no unknown per
star), so 10^5 stars cost nothing. Weighted least squares, 1/(err^2 +
`--floor`^2), iterative clipping. Gauge: mean L over the detections = 0
(an overall zeropoint is not the flat's business).

Pixel area (PAM)
----------------
The L2 pipeline divides by a flat and multiplies by one PHOTMJSR per SCA;
the AREA reference is not applied (L4 metadata: ref_file.area INCOMPLETE)
and the catalogs turn MJy/sr into flux with one pixel area per SCA. A star's
measured flux then reads S / PAM, with S the surface-brightness response
(what a mosaic needs to be flat) and PAM = true pixel solid angle / the
nominal one. So the fit is done on m - 2.5 log10 PAM (as above) and the
product is S itself: divide the L2 data by S and both the sky and the
stars come out right in a mosaic. PAM comes from the catalogs themselves: a
cubic (x, y) -> tangent-plane fit to every point source of each exposure x
SCA, Jacobian determinant (no download; the same gwcs the pipeline used).
`--no-pam` fits the point-source response R = S / PAM instead.

Exposure zeropoints
-------------------
With dithers that only translate (one roll), a linear gradient across the
whole focal plane changes every star by the same amount per exposure, so it
is degenerate with free per-exposure zeropoints. In space the zeropoint
should not change between back-to-back dithers, so the default is none
(`--zp none`); `--zp visit|exposure` fits them (the tilt is then poorly
constrained: the solver reports the near-null modes). `--zp program` = one
per program, for several programs fitted together (no tilt degeneracy:
the dithers within a program still pin it). The per-exposure
median residual is always written, as a check.

Outputs (`OUT`, default `<program>/analysis/lflat/`), per filter F:

    lflat_F.json           coefficients per SCA (S and PAM), fit info, stats
    lflat_F.fits           S per SCA binned (`--bin`, default 32 px),
                           HDUs SCA01..SCA18 (+ PAM01..)
    lflat_F_scas.csv       per SCA: offset, range, rms, stars, chi2r
    lflat_F_exposures.csv  per exposure: median residual before/after
    lflat_F_cells.csv      per SCA x 256-px cell: binned star offsets, model
    lflat_F_{model,data,resid,pam,err}.png   focal-plane maps

`roman-lflat merge LFLAT.json [--pflat DIR --base-flat crds|DIR]` writes one
full-resolution correction per SCA, flatcorr_scaNN.fits (multiply the L2
data by it), combining the L-flat with new per-pixel flats: small scales
from the new P-flat, large scales from the L-flat (see `merge_sca`).
`roman-mosaic --flat-correction PATH` applies either one before resampling.
"""

import argparse
import csv
import glob
import json
import os
import re
import sys
import time

import numpy as np

import roman_cmdlog

NPIX = 4088                     # L2 science pixels per side
_LABEL_RE = re.compile(r'^(?P<visit_id>\d{19})_(?P<exposure>\d{4})_(?P<filter>[a-z0-9]+)$')
_SCA_RE = re.compile(r'(?:wfi|sca|_)(\d{2})(?:[_.]|$)', re.I)
ARCSEC = np.pi / (180 * 3600)


def _log(msg):
    print(f'[roman_lflat] {msg}', file=sys.stderr, flush=True)


# ---------------------------------------------------------------------------
# Legendre basis on the SCA
# ---------------------------------------------------------------------------

PAM_TOL = 0.15     # max |pixel area / nominal - 1| of a detection


def terms(degree):
    """(i, j) exponent pairs of P_i(u) P_j(v), total degree <= `degree`;
    (0, 0) first."""
    return [(i, d - i) for d in range(degree + 1) for i in range(d, -1, -1)]


def _unit(p):
    return 2.0 * np.asarray(p, float) / (NPIX - 1) - 1.0


def _legendre_1d(t, n):
    """P_0..P_n at t, shape (n + 1, len(t))."""
    t = np.asarray(t, float)
    out = np.empty((n + 1,) + t.shape)
    out[0] = 1.0
    if n >= 1:
        out[1] = t
    for k in range(2, n + 1):
        out[k] = ((2 * k - 1) * t * out[k - 1] - (k - 1) * out[k - 2]) / k
    return out


def basis(x, y, degree):
    """Design columns (len(x), n_terms) at detector pixels x, y (0-based)."""
    pu, pv = _legendre_1d(_unit(x), degree), _legendre_1d(_unit(y), degree)
    return np.stack([pu[i] * pv[j] for i, j in terms(degree)], axis=1)


def evaluate(coef, degree, x=None, y=None, *, grid=None):
    """Polynomial at points (x, y), or on a regular grid `grid` = (xs, ys)
    (1-D pixel coordinates) -> array (len(ys), len(xs))."""
    coef = np.asarray(coef, float)
    if grid is None:
        return basis(x, y, degree) @ coef
    xs, ys = grid
    pu, pv = _legendre_1d(_unit(xs), degree), _legendre_1d(_unit(ys), degree)
    out = np.zeros((len(ys), len(xs)))
    for c, (i, j) in zip(coef, terms(degree)):
        if c:
            out += c * np.outer(pv[j], pu[i])
    return out


# ---------------------------------------------------------------------------
# Reading roman-phot / roman-l4 exposure folders
# ---------------------------------------------------------------------------

def exposure_dirs(paths):
    """{exp_label: folder} under program folders, exposures/ folders or
    exposure folders."""
    out = {}
    for p in paths:
        p = os.path.normpath(os.path.expanduser(p))
        if _LABEL_RE.match(os.path.basename(p)):
            cands = [p]
        elif os.path.isdir(os.path.join(p, 'exposures')):
            cands = glob.glob(os.path.join(p, 'exposures', '*'))
        else:
            cands = glob.glob(os.path.join(p, '*'))
        for d in sorted(cands):
            lab = os.path.basename(d)
            if (_LABEL_RE.match(lab) and os.path.isfile(os.path.join(d, f'{lab}_summary.csv'))
                    and os.path.isfile(os.path.join(d, f'{lab}_point_sources.csv'))):
                out[lab] = d
    return out


def _read_columns(path, want):
    """{column: np.array} for the columns of `want` that the CSV has
    (strings; converted by the caller)."""
    try:
        import pandas as pd
        head = pd.read_csv(path, nrows=0).columns
        use = [c for c in want if c in head]
        df = pd.read_csv(path, usecols=use, dtype=str, keep_default_na=False)
        return {c: df[c].to_numpy() for c in use}
    except ImportError:
        with open(path, newline='') as f:
            r = csv.reader(f)
            head = next(r)
            idx = {c: head.index(c) for c in want if c in head}
            cols = {c: [] for c in idx}
            for row in r:
                for c, i in idx.items():
                    cols[c].append(row[i])
        return {c: np.array(v) for c, v in cols.items()}


def _num(a):
    out = np.full(len(a), np.nan)
    for k, v in enumerate(a):
        try:
            out[k] = float(v)
        except (TypeError, ValueError):
            pass
    return out


def _fnum(a):
    try:
        return np.asarray(a, dtype=float)
    except (TypeError, ValueError):
        return _num(a)


def summary_info(path):
    """{sca: {zp_ab, pixel_area_sr, flat, ...}} from an exposure summary."""
    cols = _read_columns(path, ['sca', 'zp_ab', 'pixel_area_sr', 'flat', 'photom',
                                'crds_context', 'zp_correction_dmag', 'psf_flux_scale',
                                'zp_correction_table'])
    out = {}
    for k in range(len(cols.get('sca', []))):
        try:
            sca = int(float(cols['sca'][k]))
        except ValueError:
            continue
        d = {c: cols[c][k] for c in cols if c != 'sca'}
        for c in ('zp_ab', 'pixel_area_sr', 'psf_flux_scale'):
            try:
                d[c] = float(d.get(c, 'nan'))
            except ValueError:
                d[c] = float('nan')
        # roman-phot: zp_ab = -2.5 log10(1e6 omega) + 8.90 (MJy/sr data) + the WFI
        # zero-point correction (zp_correction_dmag, absent = 0). The nominal area must
        # be derived without it: with it the area is off by -20..+6 % per SCA
        # (1006 F106; without it, equal to L4's pixel_area_sr to 0.006 %).
        if not np.isfinite(d.get('pixel_area_sr', np.nan)) and np.isfinite(d['zp_ab']) \
                and abs(d['zp_ab'] - 31.4) > 1e-6 and d['zp_ab'] > 20:
            try:
                dz = float(d.get('zp_correction_dmag', 0.0))
            except ValueError:
                dz = 0.0
            if not np.isfinite(dz):
                dz = 0.0
            d['pixel_area_sr'] = 10 ** ((8.90 - (d['zp_ab'] - dz)) / 2.5) / 1e6
        out[sca] = d
    return out


def metadata_info(path):
    if not os.path.isfile(path):
        return {}
    cols = _read_columns(path, ['exp_start', 'pa_v3_deg', 'ra_deg', 'dec_deg'])
    return {c: v[0] for c, v in cols.items() if len(v)}


_WANT = ['sca', 'x', 'y', 'ra', 'dec', 'flux_corrected', 'flux_corrected_err', 'class',
         'psf_masked_frac', 'psf_flag', 'ext_flag', 'bs_flag', 'flux_method', 'psf_fit_flag',
         'flux_psf_dumo', 'flux_psf_dumo_err', 'flux_aper_dumo', 'flux_aper_dumo_err',
         'flux_aper', 'flux_aper_err']
FLUXES = ('corrected', 'psf_dumo', 'aper_dumo', 'aper')


def read_exposure(label, folder, flux='corrected'):
    """Point-source detections of one exposure (dict of arrays) + per-SCA
    summary info + metadata. `flux`: 'corrected' = the catalog's flux_corrected;
    'psf_dumo' = flux_psf_dumo x the SCA's psf_flux_scale (what flux_corrected does
    to flux_psf); 'aper_dumo' = flux_aper_dumo (aperture correction already in); 'aper' = flux_aper,
    the same aperture flux without dumo (the control for aper_dumo).
    The dumo columns come from roman-phot's data+dumo re-measurement (roman_dumo.py);
    exposures without them raise ValueError (load() skips them)."""
    cols = _read_columns(os.path.join(folder, f'{label}_point_sources.csv'), _WANT)
    n = len(cols['sca'])
    d = {'sca': _fnum(cols['sca']).astype(int)}
    for c in ('x', 'y', 'ra', 'dec', 'flux_corrected', 'flux_corrected_err'):
        d[c] = _fnum(cols[c])
    bad = np.zeros(n, bool)
    if 'class' in cols:
        bad |= (cols['class'] != 'point') & (cols['class'] != '')
    if 'psf_masked_frac' in cols:
        bad |= _fnum(np.where(cols['psf_masked_frac'] == '', 'nan',
                              cols['psf_masked_frac'])) > 0.01   # saturated core
    for c in ('psf_flag', 'ext_flag', 'bs_flag'):
        if c in cols:
            bad |= (cols[c] != '') & (cols[c] != 'unmeasured') & (cols[c] != 'False') \
                & (cols[c] != '0') & (cols[c] != 'nan')
    if 'psf_fit_flag' in cols:
        bad |= np.isin(cols['psf_fit_flag'], ['failed', 'extrapolated'])
    d['flagged'] = bad
    m = _LABEL_RE.match(label)
    summ = summary_info(os.path.join(folder, f'{label}_summary.csv'))
    if flux != 'corrected':
        key = {'psf_dumo': 'flux_psf_dumo', 'aper_dumo': 'flux_aper_dumo', 'aper': 'flux_aper'}[flux]
        if key not in cols:
            raise ValueError(f'no {key} column (exposure measured without dumo)')
        f, fe = _fnum(cols[key]), _fnum(cols[key + '_err'])
        if flux == 'psf_dumo':
            sc = np.array([summ.get(int(k), {}).get('psf_flux_scale', np.nan) for k in d['sca']])
            f, fe = f * sc, fe * sc
        d['flux_corrected'], d['flux_corrected_err'] = f, fe
    return d, summ, \
        metadata_info(os.path.join(folder, f'{label}_metadata.csv')), m.group('filter').upper()


# ---------------------------------------------------------------------------
# Pixel area from the catalog astrometry
# ---------------------------------------------------------------------------

def _tangent(ra, dec, ra0, dec0):
    """Gnomonic projection (arcsec) about (ra0, dec0)."""
    r, d, r0, d0 = map(np.radians, (ra, dec, ra0, dec0))
    cosc = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(r - r0)
    xi = np.cos(d) * np.sin(r - r0) / cosc
    eta = (np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(r - r0)) / cosc
    return np.degrees(xi) * 3600, np.degrees(eta) * 3600


def fit_astrometry(x, y, ra, dec, degree=3, clip=5.0):
    """Legendre fits (x, y) -> (xi, eta) arcsec about the stars' median
    position. Returns (cx, cy, rms_arcsec, n) or None."""
    ok = np.isfinite(x) & np.isfinite(y) & np.isfinite(ra) & np.isfinite(dec)
    if ok.sum() < 5 * len(terms(degree)):
        return None
    x, y, ra, dec = x[ok], y[ok], ra[ok], dec[ok]
    xi, eta = _tangent(ra, dec, np.median(ra), np.median(dec))
    A = basis(x, y, degree)
    keep = np.ones(len(x), bool)
    for _ in range(3):
        cx = np.linalg.lstsq(A[keep], xi[keep], rcond=None)[0]
        cy = np.linalg.lstsq(A[keep], eta[keep], rcond=None)[0]
        r = np.hypot(xi - A @ cx, eta - A @ cy)
        s = 1.4826 * np.median(r[keep]) + 1e-6
        new = r < clip * s
        if new.sum() == keep.sum():
            break
        keep = new
    return cx, cy, float(np.sqrt(np.mean(r[keep] ** 2))), int(keep.sum())


def _dlegendre_1d(t, n):
    """dP_k/dt, shape (n + 1, len(t))."""
    p = _legendre_1d(t, n)
    out = np.zeros_like(p)
    for k in range(1, n + 1):
        # P'_k = k (t P_k - P_{k-1}) / (t^2 - 1), or the recurrence
        # P'_k = P'_{k-2} + (2k - 1) P_{k-1} (stable at t = +-1)
        out[k] = (out[k - 2] if k >= 2 else 0.0) + (2 * k - 1) * p[k - 1]
    return out


def pixel_area(cx, cy, degree, x=None, y=None, *, grid=None):
    """Pixel solid angle (arcsec^2) from the astrometric fit: |det J|."""
    du = 2.0 / (NPIX - 1)
    if grid is None:
        u, v = _unit(x), _unit(y)
        pu, pv = _legendre_1d(u, degree), _legendre_1d(v, degree)
        dpu, dpv = _dlegendre_1d(u, degree), _dlegendre_1d(v, degree)
        cols_x = [dpu[i] * pv[j] * du for i, j in terms(degree)]
        cols_y = [pu[i] * dpv[j] * du for i, j in terms(degree)]
        jx = np.stack(cols_x, 1)
        jy = np.stack(cols_y, 1)
        a, b = jx @ cx, jy @ cx           # dxi/dx, dxi/dy
        c, d = jx @ cy, jy @ cy           # deta/dx, deta/dy
        return np.abs(a * d - b * c)
    xs, ys = grid
    X, Y = np.meshgrid(xs, ys)
    return pixel_area(cx, cy, degree, X.ravel(), Y.ravel()).reshape(X.shape)


# ---------------------------------------------------------------------------
# Selection and matching
# ---------------------------------------------------------------------------

def _xyz(ra, dec):
    r, d = np.radians(ra), np.radians(dec)
    return np.column_stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)])


def load(dirs, *, filters=None, snr_min=50.0, snr_max=None, edge=30.0, isolation=12.0,
         iso_frac=0.05, astrom_degree=3, pam=True, flux='corrected'):
    """Detections of every exposure, grouped by filter: {filter: dict of
    arrays} with exposure index, SCA, x, y, mag, err, log10 PAM, and the
    exposure table."""
    from scipy.spatial import cKDTree
    per_filter = {}
    for label, folder in sorted(dirs.items()):
        try:
            d, summ, meta, filt = read_exposure(label, folder, flux)
        except Exception as e:                       # noqa: BLE001
            _log(f'{label}: unreadable ({type(e).__name__}: {e}); skipped')
            continue
        if filters and filt not in filters:
            continue
        acc = per_filter.setdefault(filt, {'rows': [], 'exposures': [], 'astrom': {}})
        e = len(acc['exposures'])
        m = _LABEL_RE.match(label)
        acc['exposures'].append(dict(exp_label=label, visit_id=m.group('visit_id'),
                                     exposure=int(m.group('exposure')), filter=filt,
                                     exp_start=meta.get('exp_start', ''),
                                     pa_v3_deg=meta.get('pa_v3_deg', ''),
                                     summary=summ))
        nsel = 0
        for sca in np.unique(d['sca']):
            s = d['sca'] == sca
            x, y, ra, dec = d['x'][s], d['y'][s], d['ra'][s], d['dec'][s]
            f, fe = d['flux_corrected'][s], d['flux_corrected_err'][s]
            ast = fit_astrometry(x, y, ra, dec, astrom_degree)
            if ast is None:
                continue
            acc['astrom'][(e, int(sca))] = ast
            ok = (np.isfinite(f) & np.isfinite(fe) & (f > 0) & (fe > 0) & ~d['flagged'][s]
                  & (x >= edge) & (x <= NPIX - 1 - edge) & (y >= edge) & (y <= NPIX - 1 - edge))
            with np.errstate(divide='ignore', invalid='ignore'):
                snr = f / fe
            ok &= snr >= snr_min
            if snr_max:
                ok &= snr <= snr_max
            if isolation > 0 and ok.any():
                # no other detection within `isolation` px brighter than
                # iso_frac x the star's flux
                xy = np.column_stack([np.nan_to_num(x, nan=-1e6), np.nan_to_num(y, nan=-1e6)])
                fl = np.where(np.isfinite(f), f, np.inf)    # unmeasured = bright
                idx = np.flatnonzero(ok)
                nbs = cKDTree(xy).query_ball_point(xy[idx], isolation)
                for k, nb in zip(idx, nbs):
                    if np.sum(fl[nb] > iso_frac * f[k]) > 1:   # itself + another
                        ok[k] = False
            i = np.flatnonzero(ok)
            if not len(i):
                continue
            zp = summ.get(int(sca), {}).get('zp_ab', np.nan)
            if not np.isfinite(zp):
                # magnitudes of different SCAs can't be compared without it
                _log(f'{label} SCA {int(sca):02d}: no zp_ab in the summary; left out')
                continue
            omega = pixel_area(ast[0], ast[1], astrom_degree, x[i], y[i]) * ARCSEC ** 2
            nom = summ.get(int(sca), {}).get('pixel_area_sr', np.nan)
            if pam and np.isfinite(nom):
                # a failed sky->pixel fit gives a pixel area of 0 (log10 -> -inf,
                # the whole solve turns NaN; 1006 F062: 7 of 1674 exposure x SCAs)
                # or wild values. Real pixel areas stay within a few % of nominal.
                good = np.isfinite(omega) & (omega > 0) & (np.abs(omega / nom - 1) < PAM_TOL)
                if good.mean() < 0.95:
                    _log(f'{label} SCA {int(sca):02d}: pixel-area fit failed '
                         f'({100 * (1 - good.mean()):.0f}% of {len(i)} stars outside '
                         f'+-{100 * PAM_TOL:.0f}% of nominal); SCA left out')
                    continue
                i, omega = i[good], omega[good]
            acc['rows'].append(dict(exp=np.full(len(i), e), sca=np.full(len(i), int(sca)),
                                    x=x[i], y=y[i], ra=ra[i], dec=dec[i],
                                    mag=zp - 2.5 * np.log10(f[i]),
                                    err=1.0857 * fe[i] / f[i], omega=omega,
                                    omega_nom=np.full(len(i), nom)))
            nsel += len(i)
        _log(f'{label}: {nsel} stars selected')
    out = {}
    for filt, acc in per_filter.items():
        if not acc['rows']:
            continue
        cat = {k: np.concatenate([r[k] for r in acc['rows']]) for k in acc['rows'][0]}
        nom = cat['omega_nom']
        if not np.all(np.isfinite(nom)):
            # no per-SCA nominal area in the summaries: one common value
            good = np.isfinite(nom)
            fill = np.nanmedian(nom) if good.any() else np.median(cat['omega'])
            _log(f'{filt}: no nominal pixel area for {np.sum(~good)} detection(s); '
                 f'using {fill:.4e} sr')
            nom = np.where(good, nom, fill)
        cat['log_pam'] = np.log10(cat['omega'] / nom) if pam else np.zeros(len(nom))
        out[filt] = dict(cat=cat, exposures=acc['exposures'], astrom=acc['astrom'])
    return out


def match(cat, radius=0.2, min_det=3, max_stars=None, seed=0):
    """Star index per detection (-1 = dropped: fewer than `min_det`, or
    not in a random subset of `max_stars` stars)."""
    from roman_catalog import match_detections
    src = match_detections(_xyz(cat['ra'], cat['dec']), cat['exp'], radius)
    n = np.bincount(src)
    src = np.where(n[src] >= min_det, src, -1)
    good = np.unique(src[src >= 0])
    if max_stars and len(good) > max_stars:
        pick = np.random.default_rng(seed).choice(good, max_stars, replace=False)
        src = np.where(np.isin(src, pick), src, -1)
    _, inv = np.unique(src[src >= 0], return_inverse=True)
    out = np.full(len(src), -1)
    out[src >= 0] = inv
    return out


# ---------------------------------------------------------------------------
# The fit
# ---------------------------------------------------------------------------

def _design(cat, scas, degree, zp_index, n_zp):
    """Sparse design matrix (n_det, n_sca * n_terms + n_zp)."""
    from scipy import sparse
    nt = len(terms(degree))
    col_sca = {s: k * nt for k, s in enumerate(scas)}
    B = basis(cat['x'], cat['y'], degree)
    n = len(cat['x'])
    rows = np.repeat(np.arange(n), nt)
    cols = (np.array([col_sca[s] for s in cat['sca']])[:, None] + np.arange(nt)).ravel()
    vals = B.ravel()
    if n_zp:
        rows = np.concatenate([rows, np.arange(n)])
        cols = np.concatenate([cols, len(scas) * nt + zp_index])
        vals = np.concatenate([vals, np.ones(n)])
    return sparse.csr_matrix((vals, (rows, cols)), shape=(n, len(scas) * nt + n_zp))


def _solve(A, y, w, star, n_star, constraints, rcond=1e-10):
    """Weighted LSQ for y = s_star + A p with the star means eliminated.
    Returns p, pinv(N), star means, eigenvalue info."""
    from scipy import sparse
    n = A.shape[0]
    G = sparse.csr_matrix((np.ones(n), (star, np.arange(n))), shape=(n_star, n))
    Aw = A.multiply(w[:, None]).tocsr()
    Wi = np.asarray(G @ w).ravel()
    B = (G @ Aw).tocsr()                          # n_star x n_par, sum_d w a (sparse)
    N = (A.T @ Aw).toarray() - (B.T @ sparse.diags(1.0 / Wi) @ B).toarray()
    wy = G @ (w * y)
    b = Aw.T @ y - B.T @ (wy / Wi)
    # gauge constraints as stiff penalties (scaled to N)
    scale = np.trace(N) / len(N)
    for c in constraints:
        N += 1e3 * scale * np.outer(c, c)
    ev, V = np.linalg.eigh(N)
    keep = ev > rcond * ev.max()
    Ninv = (V[:, keep] / ev[keep]) @ V[:, keep].T
    p = Ninv @ b
    s = (wy - B @ p) / Wi
    small = np.sort(ev)[:4] / ev.max()
    return p, Ninv, s, dict(n_null=int((~keep).sum()), smallest_ev=small.tolist())


def fit_filter(data, *, degree=4, zp='none', floor=0.005, clip=4.0, n_iter=5, radius=0.2,
               min_det=3, stars=None, quiet=False):
    """Fit one filter. `stars`: boolean mask over the matched star indices
    to fit with (cross-validation); None = all."""
    cat = data['cat']
    if 'star' not in cat:
        cat['star'] = match(cat, radius, min_det)
    use = cat['star'] >= 0
    if stars is not None:
        use &= stars[np.maximum(cat['star'], 0)]
    scas = sorted(np.unique(cat['sca'][use]).tolist())
    nt = len(terms(degree))
    exps = data['exposures']
    if zp == 'exposure':
        zkey = np.arange(len(exps))
    elif zp == 'visit':
        vids = sorted({e['visit_id'] for e in exps})
        zkey = np.array([vids.index(e['visit_id']) for e in exps])
    elif zp == 'program':
        # one per program (visit_id digits 1-5): several programs taken
        # weeks apart that share stars (1028 + 1008 on the LMC)
        progs = sorted({e['visit_id'][:5] for e in exps})
        zkey = np.array([progs.index(e['visit_id'][:5]) for e in exps])
    else:
        zkey = None
    n_zp = 0 if zkey is None else int(zkey.max()) + 1
    y = cat['mag'] - 2.5 * cat['log_pam']
    sig2 = cat['err'] ** 2 + floor ** 2
    keep = use.copy()
    info = {}
    for it in range(n_iter):
        idx = np.flatnonzero(keep)
        _, star = np.unique(cat['star'][idx], return_inverse=True)
        ns = int(star.max()) + 1
        sub = {k: cat[k][idx] for k in ('x', 'y', 'sca')}
        zi = zkey[cat['exp'][idx]] if n_zp else None
        A = _design(sub, scas, degree, zi, n_zp)
        cons = []
        c0 = np.zeros(A.shape[1])
        # mean model over the detections = 0 (in A's column sums)
        c0[:len(scas) * nt] = np.asarray(A.sum(axis=0)).ravel()[:len(scas) * nt] / len(idx)
        cons.append(c0)
        if n_zp:
            cz = np.zeros(A.shape[1])
            cz[len(scas) * nt:] = 1.0 / n_zp
            cons.append(cz)
        p, Ninv, s, ev = _solve(A, y[idx], 1.0 / sig2[idx], star, ns, cons)
        r = y[idx] - s[star] - A @ p
        # star means use all detections; a star's own residuals shrink by
        # (1 - w_i / W) -> chi2 per dof with n_det - n_star - n_par dof
        z = r / np.sqrt(sig2[idx])
        dof = max(1, len(idx) - ns - A.shape[1] + len(cons))
        chi2r = float(np.sum(z ** 2) / dof)
        rs = 1.4826 * np.median(np.abs(z))
        bad = np.abs(z) > clip * max(rs, 1.0)
        new = keep.copy()
        new[idx[bad]] = False
        # stars left with < 2 detections carry no information
        cnt = np.bincount(cat['star'][new], minlength=cat['star'].max() + 1)
        new &= cnt[np.maximum(cat['star'], 0)] >= 2
        info = dict(iteration=it + 1, n_det=int(len(idx)), n_star=ns, n_par=int(A.shape[1]),
                    chi2r=chi2r, robust_z=float(rs), n_clipped=int(bad.sum()), **ev)
        if not quiet:
            _log(f'  iter {it + 1}: {len(idx)} detections, {ns} stars, chi2r {chi2r:.2f}, '
                 f'robust z {rs:.2f}, clipped {bad.sum()}')
        if new.sum() == keep.sum():
            break
        keep = new
    cov = Ninv * max(chi2r, 1.0)
    coef = {s: p[k * nt:(k + 1) * nt] for k, s in enumerate(scas)}
    coef_cov = {s: cov[k * nt:(k + 1) * nt, k * nt:(k + 1) * nt] for k, s in enumerate(scas)}
    zps = p[len(scas) * nt:] if n_zp else None
    resid = np.full(len(y), np.nan)
    model = np.full(len(y), np.nan)
    model[idx] = A[:, :len(scas) * nt] @ p[:len(scas) * nt]
    resid[idx] = r
    return dict(scas=scas, degree=degree, coef=coef, coef_cov=coef_cov, zp_mode=zp, zps=zps,
                zkey=zkey, used=keep, idx=idx, model=model, resid=resid,
                star_mean=s, star_of=star, y=y, sig2=sig2, info=info, floor=floor)


def offsets_without_model(cat, used, y, sig2):
    """Detection - weighted star mean with no flat model (the 'before')."""
    idx = np.flatnonzero(used)
    _, star = np.unique(cat['star'][idx], return_inverse=True)
    w = 1.0 / sig2[idx]
    mean = np.bincount(star, w * y[idx]) / np.bincount(star, w)
    out = np.full(len(y), np.nan)
    out[idx] = y[idx] - mean[star]
    return out


def _rstd(a):
    a = a[np.isfinite(a)]
    return float(1.4826 * np.median(np.abs(a - np.median(a)))) if len(a) else float('nan')


def holdout(data, fit_kw, seed=1):
    """Fit on half of the stars, measure the other half's repeatability with
    and without that model; and the two halves' model difference."""
    cat = data['cat']
    nstar = int(cat['star'].max()) + 1
    rng = np.random.default_rng(seed)
    half = rng.random(nstar) < 0.5
    res = {}
    fits = []
    for name, sel in (('A', half), ('B', ~half)):
        f = fit_filter(data, stars=sel, quiet=True, **fit_kw)
        fits.append(f)
        other = (cat['star'] >= 0) & ~sel[np.maximum(cat['star'], 0)]
        on = other & np.isin(cat['sca'], f['scas'])
        y = f['y'].copy()
        m = np.zeros(len(y))
        for s in f['scas']:
            k = on & (cat['sca'] == s)
            m[k] = evaluate(f['coef'][s], f['degree'], cat['x'][k], cat['y'][k])
        before = offsets_without_model(cat, on, y, f['sig2'])
        after = offsets_without_model(cat, on, y - m, f['sig2'])
        res[f'held_out_{name}'] = dict(rstd_before=_rstd(before[on]),
                                       rstd_after=_rstd(after[on]),
                                       rms_before=float(np.sqrt(np.nanmean(before[on] ** 2))),
                                       rms_after=float(np.sqrt(np.nanmean(after[on] ** 2))),
                                       n_det=int(on.sum()))
    # model difference between halves on a grid (mag), per SCA rms / 2
    g = np.linspace(0, NPIX - 1, 33)
    diffs = {}
    for s in sorted(set(fits[0]['scas']) & set(fits[1]['scas'])):
        d = (evaluate(fits[0]['coef'][s], fits[0]['degree'], grid=(g, g))
             - evaluate(fits[1]['coef'][s], fits[1]['degree'], grid=(g, g)))
        diffs[int(s)] = float(np.sqrt(np.mean(d ** 2)) / 2)
    res['half_difference_rms_mag'] = diffs
    return res


# ---------------------------------------------------------------------------
# Products
# ---------------------------------------------------------------------------

def mean_astrometry(astrom, sca):
    """Median astrometric coefficients over the exposures of one SCA."""
    cs = [(a[0], a[1]) for (e, s), a in astrom.items() if s == sca]
    if not cs:
        return None
    return np.median([c[0] for c in cs], 0), np.median([c[1] for c in cs], 0)


def pam_grid(data, sca, grid, astrom_degree=3):
    ac = mean_astrometry(data['astrom'], sca)
    if ac is None:
        return None
    om = pixel_area(ac[0], ac[1], astrom_degree, grid=grid) * ARCSEC ** 2
    noms = [e['summary'].get(sca, {}).get('pixel_area_sr', np.nan) for e in data['exposures']]
    nom = np.nanmedian(noms) if np.isfinite(noms).any() else np.nanmedian(data['cat']['omega_nom'])
    return om / nom


def _err_grid(fit, sca, grid):
    """1-sigma model error (mag) on a grid from the coefficient covariance."""
    xs, ys = grid
    X, Y = np.meshgrid(xs, ys)
    B = basis(X.ravel(), Y.ravel(), fit['degree'])
    C = fit['coef_cov'][sca]
    return np.sqrt(np.maximum(np.einsum('ij,jk,ik->i', B, C, B), 0)).reshape(X.shape)


def cell_table(data, fit, before, cell=256):
    cat = data['cat']
    rows = []
    nb = NPIX // cell + (NPIX % cell > 0)
    for s in fit['scas']:
        k = fit['used'] & (cat['sca'] == s)
        ix = np.minimum((cat['x'][k] // cell).astype(int), nb - 1)
        iy = np.minimum((cat['y'][k] // cell).astype(int), nb - 1)
        b, a, m = before[k], fit['resid'][k], fit['model'][k]
        for cy in range(nb):
            for cx in range(nb):
                j = (ix == cx) & (iy == cy)
                if not j.any():
                    continue
                xc, yc = min((cx + 0.5) * cell, NPIX - 1), min((cy + 0.5) * cell, NPIX - 1)
                rows.append(dict(sca=s, cell_x=cx, cell_y=cy, x_center=xc, y_center=yc,
                                 n=int(j.sum()), data_mag=float(np.median(b[j])),
                                 model_mag=float(evaluate(fit['coef'][s], fit['degree'],
                                                          [xc], [yc])[0]),
                                 resid_mag=float(np.median(a[j])),
                                 resid_err=float(1.2533 * _rstd(a[j]) / np.sqrt(j.sum()))
                                 if j.sum() > 2 else float('nan')))
    return rows


def _write_csv(path, rows):
    if not rows:
        return
    keys = list(rows[0])
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, keys)
        w.writeheader()
        for r in rows:
            w.writerow({k: (f'{v:.6g}' if isinstance(v, float) else v) for k, v in r.items()})


def _cells_map(rows, key, sca, nb, scale=1.0):
    a = np.full((nb, nb), np.nan)
    for r in rows:
        if r['sca'] == sca:
            a[r['cell_y'], r['cell_x']] = r[key] * scale
    return a


def mag_zp_correction(data):
    """Was the WFI zp correction (roman-phot's zp_correction_dmag, in zp_ab)
    in the magnitudes the L-flat was fitted on? Counted over the (exposure,
    SCA) pairs that gave stars. roman-mosaic reads `applied`: True = the
    L-flat is relative to the zp-corrected SCAs, so the mosaic applies the
    per-SCA k and the L-flat; False (e.g. MAST L4 catalogs) = the L-flat
    holds the SCA steps itself, only the filter level of k is applied."""
    cat = data['cat']
    pairs = {(int(e), int(s)) for e, s in zip(cat['exp'], cat['sca'])}
    n_with, tables = 0, set()
    for e, s in pairs:
        d = data['exposures'][e]['summary'].get(s, {})
        try:
            dz = float(d.get('zp_correction_dmag', 0.0))
        except (TypeError, ValueError):
            dz = 0.0
        if np.isfinite(dz) and dz != 0.0:
            n_with += 1
            if d.get('zp_correction_table'):
                tables.add(str(d['zp_correction_table']))
    return dict(applied=bool(pairs) and n_with > len(pairs) / 2,
                n_sca_exposures=len(pairs), n_with_correction=n_with,
                tables=sorted(tables))


def write_products(filt, data, fit, before, out_dir, *, bin_=32, cv=None, title='',
                   args=None, astrom_degree=3, plots=True):
    from astropy.io import fits as afits
    os.makedirs(out_dir, exist_ok=True)
    cat = data['cat']
    deg = fit['degree']
    ctrs = np.arange(bin_ / 2 - 0.5, NPIX, bin_)
    ctrs = ctrs[ctrs <= NPIX - 1]
    grid = (ctrs, ctrs)
    scas_out, sca_rows, maps = {}, [], {}
    hdus = [afits.PrimaryHDU()]
    h0 = hdus[0].header
    h0['FILTER'] = filt
    h0['LFDEGREE'] = (deg, 'Legendre total degree per SCA')
    h0['LFBIN'] = (bin_, 'Binning of the maps (detector px)')
    h0['LFPAM'] = (bool(args.pam) if args else True, 'S includes pixel area (sky response)')
    h0['COMMENT'] = 'SCAnn = S: divide the L2 data by S (multiply by 1/S).'
    h0['COMMENT'] = 'Pixel centres x, y = (i + 0.5) * LFBIN - 0.5 (0-based).'
    for s in fit['scas']:
        L = evaluate(fit['coef'][s], deg, grid=grid)          # mag
        S = 10 ** (-0.4 * L)                                  # flux factor
        E = _err_grid(fit, s, grid)
        pam = pam_grid(data, s, grid, astrom_degree)
        maps[s] = dict(L=L, S=S, E=E, pam=pam)
        hd = afits.ImageHDU(S.astype(np.float32), name=f'SCA{s:02d}')
        hd.header['SCA'] = s
        hdus.append(hd)
        if pam is not None:
            hdus.append(afits.ImageHDU(pam.astype(np.float32), name=f'PAM{s:02d}'))
        k = fit['used'] & (cat['sca'] == s)
        ast = mean_astrometry(data['astrom'], s)
        scas_out[int(s)] = dict(coef_mag=fit['coef'][s].tolist(),
                                coef_err_mag=np.sqrt(np.diag(fit['coef_cov'][s])).tolist(),
                                astrom_xi=ast[0].tolist() if ast else None,
                                astrom_eta=ast[1].tolist() if ast else None)
        sca_rows.append(dict(sca=int(s), n_det=int(k.sum()),
                             n_star=int(len(np.unique(cat['star'][k]))),
                             offset_pct=float(np.mean(S) * 100 - 100),
                             offset_err_pct=float(np.sqrt(fit['coef_cov'][s][0, 0]) * 92.1),
                             min_pct=float(S.min() * 100 - 100),
                             max_pct=float(S.max() * 100 - 100),
                             rms_within_pct=float(np.std(S / S.mean()) * 100),
                             model_err_med_pct=float(np.median(E) * 92.1),
                             pam_min_pct=float(np.nanmin(pam) * 100 - 100) if pam is not None
                             else float('nan'),
                             pam_max_pct=float(np.nanmax(pam) * 100 - 100) if pam is not None
                             else float('nan'),
                             rstd_before_mmag=1000 * _rstd(before[k]),
                             rstd_after_mmag=1000 * _rstd(fit['resid'][k]),
                             flat=next((e['summary'].get(s, {}).get('flat', '')
                                        for e in data['exposures'] if e['summary'].get(s)), '')))
    afits.HDUList(hdus).writeto(os.path.join(out_dir, f'lflat_{filt}.fits'), overwrite=True)
    _write_csv(os.path.join(out_dir, f'lflat_{filt}_scas.csv'), sca_rows)

    # exposures: median residual before / after (zeropoint check)
    erows = []
    for e, ex in enumerate(data['exposures']):
        k = fit['used'] & (cat['exp'] == e)
        zp = (float(fit['zps'][fit['zkey'][e]]) if fit['zps'] is not None else float('nan'))
        erows.append(dict(exp_label=ex['exp_label'], visit_id=ex['visit_id'],
                          exposure=ex['exposure'], exp_start=ex['exp_start'],
                          n_det=int(k.sum()),
                          median_before_mmag=1000 * float(np.median(before[k])) if k.any()
                          else float('nan'),
                          median_after_mmag=1000 * float(np.median(fit['resid'][k])) if k.any()
                          else float('nan'),
                          zp_fit_mmag=1000 * zp))
    _write_csv(os.path.join(out_dir, f'lflat_{filt}_exposures.csv'), erows)
    cells = cell_table(data, fit, before)
    _write_csv(os.path.join(out_dir, f'lflat_{filt}_cells.csv'), cells)

    used = fit['used']
    stats = dict(rstd_before_mmag=1000 * _rstd(before[used]),
                 rstd_after_mmag=1000 * _rstd(fit['resid'][used]),
                 rms_before_mmag=1000 * float(np.sqrt(np.mean(before[used] ** 2))),
                 rms_after_mmag=1000 * float(np.sqrt(np.mean(fit['resid'][used] ** 2))))
    meta = dict(filter=filt, degree=deg, npix=NPIX, basis='legendre total degree, '
                'u = 2 x / (NPIX - 1) - 1 (x 0-based), terms in order of `terms`',
                terms=terms(deg), quantity=('S = surface-brightness response '
                                            '(sky and stars in a mosaic): divide data by S'
                                            if (args is None or args.pam) else
                                            'R = point-source response (no PAM)'),
                L_mag='L = -2.5 log10 S = sum coef * P_i(u) P_j(v)',
                pam=bool(args.pam) if args else True, astrom_degree=astrom_degree,
                zp_mode=fit['zp_mode'], mag_zp_correction=mag_zp_correction(data),
                floor_mag=fit['floor'], fit=fit['info'], stats=stats,
                cross_validation=cv, n_exposures=len(data['exposures']),
                exposures=[e['exp_label'] for e in data['exposures']],
                exp_start=min((e['exp_start'] for e in data['exposures'] if e['exp_start']),
                              default=''),
                flats={str(r['sca']): r['flat'] for r in sca_rows},
                scas=scas_out, created=time.strftime('%Y-%m-%dT%H:%M:%S'),
                command=' '.join(sys.argv))
    with open(os.path.join(out_dir, f'lflat_{filt}.json'), 'w') as f:
        json.dump(meta, f, indent=1, default=float)
    if plots:
        _plots(filt, maps, cells, out_dir, bin_, title)
    return meta, sca_rows


def _plots(filt, maps, cells, out_dir, bin_, title):
    from roman_phot import make_bkg_mosaic_png
    nb = NPIX // 256 + 1
    model = {s: (m['S'] - 1) * 100 for s, m in maps.items()}
    vlim = float(np.nanpercentile(np.abs(np.concatenate([v.ravel() for v in model.values()])),
                                  99.5))
    common = dict(stretch_mode='symmetric', quiet=True, light=True, unit='%', cmap='RdBu_r')
    make_bkg_mosaic_png(model, os.path.join(out_dir, f'lflat_{filt}_model.png'),
                        superpixel=bin_, title=f'{title} L-flat S - 1 (model)',
                        cbar_label='S - 1 (%): data reads this much high', vlim=vlim, **common)
    data = {s: -_cells_map(cells, 'data_mag', s, nb) * 92.1 for s in maps}
    make_bkg_mosaic_png(data, os.path.join(out_dir, f'lflat_{filt}_data.png'), superpixel=256,
                        title=f'{title} star offsets, median per 256 px (no model)',
                        cbar_label='star flux - star mean (%)', vlim=vlim, **common)
    res = {s: -_cells_map(cells, 'resid_mag', s, nb) * 92.1 for s in maps}
    make_bkg_mosaic_png(res, os.path.join(out_dir, f'lflat_{filt}_resid.png'), superpixel=256,
                        title=f'{title} star offsets after the L-flat',
                        cbar_label='star flux - star mean (%)', vlim=vlim, **common)
    pam = {s: (m['pam'] - 1) * 100 for s, m in maps.items() if m['pam'] is not None}
    if pam:
        make_bkg_mosaic_png(pam, os.path.join(out_dir, f'lflat_{filt}_pam.png'),
                            superpixel=bin_, title=f'{title} pixel area / nominal - 1',
                            cbar_label='PAM - 1 (%)', **common)
    err = {s: m['E'] * 92.1 for s, m in maps.items()}
    make_bkg_mosaic_png(err, os.path.join(out_dir, f'lflat_{filt}_err.png'), superpixel=bin_,
                        title=f'{title} L-flat 1-sigma error', cbar_label='error (%)',
                        stretch_mode='percentile', quiet=True, light=True, unit='%',
                        cmap='viridis')


# ---------------------------------------------------------------------------
# Applying: full-resolution maps and the merge with a new P-flat
# ---------------------------------------------------------------------------

def load_lflat(path):
    with open(path) as f:
        return json.load(f)


def lflat_full(meta, sca, *, step=1):
    """S on the full 4088^2 grid (float32), or None for an SCA it lacks."""
    s = meta['scas'].get(str(int(sca)))
    if s is None:
        return None
    g = np.arange(0, NPIX, step, dtype=float)
    return (10 ** (-0.4 * evaluate(s['coef_mag'], meta['degree'], grid=(g, g)))).astype(np.float32)


def read_flat(path):
    """2-D flat array from a FITS or ASDF file, trimmed to 4088^2 science
    pixels; plus its DQ when there is one."""
    dq = None
    if path.lower().endswith('.asdf'):
        import asdf
        with asdf.open(path, lazy_load=False, memmap=False) as af:
            node = af.tree.get('roman', af.tree)
            data = np.asarray(node['data'], dtype=np.float32)
            if 'dq' in node:
                dq = np.asarray(node['dq'])
    else:
        from astropy.io import fits as afits
        with afits.open(path) as h:
            data = next(np.asarray(x.data, np.float32) for x in h
                        if x.data is not None and np.ndim(x.data) == 2)
            for x in h:
                if x.name.upper() == 'DQ' and x.data is not None:
                    dq = np.asarray(x.data)
    if data.shape == (NPIX + 8, NPIX + 8):
        data = data[4:-4, 4:-4]
        dq = dq[4:-4, 4:-4] if dq is not None and dq.shape == (NPIX + 8, NPIX + 8) else dq
    if data.shape != (NPIX, NPIX):
        raise ValueError(f'{path}: flat shape {data.shape}, expected {NPIX}^2 (or 4096^2)')
    return data, (dq if dq is not None and dq.shape == data.shape else None)


def large_scale(flat, degree, dq=None, *, sample=8, clip=4.0):
    """Robust Legendre fit (the L-flat's own basis) to a flat: the large
    scales that the L-flat replaces."""
    ys = np.arange(0, NPIX, sample)
    sub = flat[::sample, ::sample]
    X, Y = np.meshgrid(ys, ys)
    ok = np.isfinite(sub) & (sub > 0)
    if dq is not None:
        ok &= dq[::sample, ::sample] == 0
    x, y, v = X[ok], Y[ok], np.log(sub[ok])
    A = basis(x, y, degree)
    keep = np.ones(len(v), bool)
    for _ in range(5):
        c = np.linalg.lstsq(A[keep], v[keep], rcond=None)[0]
        r = v - A @ c
        s = 1.4826 * np.median(np.abs(r[keep]))
        new = np.abs(r) < clip * s
        if new.sum() == keep.sum():
            break
        keep = new
    g = np.arange(NPIX, dtype=float)
    return np.exp(evaluate(c, degree, grid=(g, g))).astype(np.float32)


def find_sca_file(path, sca):
    """The file for `sca` in a folder (name contains wfiNN / scaNN / _NN)."""
    if os.path.isfile(path):
        return path
    for f in sorted(glob.glob(os.path.join(path, '*'))):
        m = _SCA_RE.search(os.path.basename(f))
        if m and int(m.group(1)) == int(sca) and f.lower().endswith(('.fits', '.fits.gz',
                                                                      '.asdf')):
            return f
    return None


def crds_flat(name):
    """Local path of a CRDS reference file by name (downloads once)."""
    from roman_crowdphot import crds_file
    return crds_file(name.replace('crds://', ''))


def merge_sca(meta, sca, *, pflat=None, base=None, pflat_dq=None, base_dq=None):
    """Correction C for one SCA: multiply the L2 data by C.

    The L2 data were divided by `base` (the flat the pipeline used). The
    corrected data should be divided by the merged flat
    F = hf(pflat) * LS(base) * S, i.e.
        C = base / F = hf(base) / hf(pflat) / S,
    with hf(f) = f / LS(f), LS = the robust Legendre fit of the L-flat's
    degree. The new per-pixel flat only brings scales the L-flat can't
    model; the large scales (and the SCA's level) come from the stars.
    Without a P-flat, C = 1 / S."""
    S = lflat_full(meta, sca)
    if S is None:
        return None, {}
    deg = int(meta['degree'])
    info = {}
    C = 1.0 / S
    if pflat is not None:
        if base is None:
            raise ValueError('merging a new P-flat needs the flat the L2 data were made with '
                             '(--base-flat)')
        hf_new = pflat / large_scale(pflat, deg, pflat_dq)
        hf_base = base / large_scale(base, deg, base_dq)
        ratio = np.where(np.isfinite(hf_new) & (hf_new > 0) & np.isfinite(hf_base)
                         & (hf_base > 0), hf_base / hf_new, 1.0).astype(np.float32)
        info.update(hf_ratio_rstd_pct=100 * _rstd(ratio[::4, ::4].ravel()),
                    hf_ratio_bad_px=int(np.sum(ratio == 1.0)))
        C = C * ratio
    info.update(lflat_min_pct=float(S.min() * 100 - 100), lflat_max_pct=float(S.max() * 100 - 100),
                c_median=float(np.median(C[::8, ::8])))
    return C.astype(np.float32), info


def write_correction(path, C, header):
    from astropy.io import fits as afits
    h = afits.PrimaryHDU(C)
    for k, v in header.items():
        h.header[k] = v
    h.writeto(path, overwrite=True)


def merge(meta, out_dir, *, pflat=None, base_flat=None, scas=None):
    os.makedirs(out_dir, exist_ok=True)
    rows = []
    want = sorted(int(s) for s in meta['scas']) if not scas else sorted(scas)
    for sca in want:
        t0 = time.time()
        pf = pdq = bf = bdq = None
        pname = bname = ''
        if pflat:
            p = find_sca_file(pflat, sca)
            if p is None:
                _log(f'SCA {sca:02d}: no P-flat file in {pflat}; skipped')
                continue
            pf, pdq = read_flat(p)
            pname = os.path.basename(p)
        if pflat and base_flat:
            if base_flat == 'crds':
                name = meta.get('flats', {}).get(str(sca), '')
                if not name:
                    raise ValueError(f'SCA {sca}: the L-flat JSON does not name the CRDS flat; '
                                     'give --base-flat DIR')
                b = crds_flat(name)
            else:
                b = find_sca_file(base_flat, sca)
                if b is None:
                    _log(f'SCA {sca:02d}: no base flat in {base_flat}; skipped')
                    continue
            bf, bdq = read_flat(b)
            bname = os.path.basename(b)
        C, info = merge_sca(meta, sca, pflat=pf, base=bf, pflat_dq=pdq, base_dq=bdq)
        if C is None:
            _log(f'SCA {sca:02d}: not in the L-flat; skipped')
            continue
        write_correction(os.path.join(out_dir, f'flatcorr_sca{sca:02d}.fits'), C,
                         {'SCA': sca, 'FILTER': meta['filter'], 'LFDEGREE': meta['degree'],
                          'PFLAT': pname[:60], 'BASEFLAT': bname[:60],
                          'COMMENT': 'Multiply the L2 data (and err) by this array.'})
        rows.append(dict(sca=sca, pflat=pname, base_flat=bname, seconds=round(time.time() - t0, 1),
                         **info))
        _log(f'SCA {sca:02d}: {json.dumps(info)}')
        del C, pf, bf
    _write_csv(os.path.join(out_dir, 'flatcorr_summary.csv'), rows)
    with open(os.path.join(out_dir, 'flatcorr.json'), 'w') as f:
        json.dump(dict(filter=meta['filter'], lflat=meta.get('created'), pflat=pflat,
                       base_flat=base_flat, scas=[r['sca'] for r in rows]), f, indent=1)
    return rows


class FlatCorrection:
    """Per-SCA multiplicative correction for roman-mosaic: an L-flat JSON
    (1 / S, evaluated on the fly) or a `merge` folder (flatcorr_scaNN.fits)."""

    def __init__(self, path):
        self.path = path
        if os.path.isdir(path):
            self.meta = None
            self.files = {int(m.group(1)): f for f in glob.glob(
                os.path.join(path, 'flatcorr_sca*.fits'))
                for m in [re.search(r'flatcorr_sca(\d{2})\.fits$', f)] if m}
            if not self.files:
                raise ValueError(f'{path}: no flatcorr_scaNN.fits')
            js = os.path.join(path, 'flatcorr.json')
            self.filter = json.load(open(js)).get('filter') if os.path.isfile(js) else None
            self.scas = sorted(self.files)
        else:
            self.meta = load_lflat(path)
            self.filter = self.meta.get('filter')
            self.scas = sorted(int(s) for s in self.meta['scas'])

    def __call__(self, sca):
        """C (float32 4088^2) for `sca`, or None."""
        if self.meta is not None:
            S = lflat_full(self.meta, sca)
            return None if S is None else (1.0 / S).astype(np.float32)
        f = self.files.get(int(sca))
        if f is None:
            return None
        from astropy.io import fits as afits
        with afits.open(f) as h:
            return np.asarray(h[0].data, np.float32)

    def describe(self):
        kind = 'L-flat' if self.meta is not None else 'merged flat correction'
        return f'{kind} {self.path} (filter {self.filter}, SCAs {self.scas})'


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def _fit_cmd(args):
    dirs = exposure_dirs(args.paths)
    if not dirs:
        _log('no exposure folders with _summary.csv + _point_sources.csv')
        return 1
    filters = {f.upper() for f in args.filters.split(',')} if args.filters else None
    _log(f'{len(dirs)} exposure folder(s)')
    t0 = time.time()
    data = load(dirs, filters=filters, snr_min=args.snr_min, snr_max=args.snr_max,
                edge=args.edge, isolation=args.isolation, pam=args.pam, flux=args.flux)
    _log(f'read in {time.time() - t0:.0f} s')
    out_dir = args.out_dir or os.path.join(
        os.path.dirname(os.path.dirname(next(iter(dirs.values())))), 'analysis', 'lflat')
    fit_kw = dict(degree=args.degree, zp=args.zp, floor=args.floor, clip=args.clip,
                  radius=args.match_radius, min_det=args.min_det)
    for filt, d in sorted(data.items()):
        _log(f'{filt}: {len(d["cat"]["x"])} detections in {len(d["exposures"])} exposure(s); '
             'matching')
        d['cat']['star'] = match(d['cat'], args.match_radius, args.min_det, args.max_stars)
        nst = int(d['cat']['star'].max()) + 1
        _log(f'{filt}: {nst} stars with >= {args.min_det} detections'
             + (f' (random subset, --max-stars)' if args.max_stars and nst >= args.max_stars else ''))
        if nst < 10:
            _log(f'{filt}: too few stars; skipped')
            continue
        fit = fit_filter(d, **fit_kw)
        before = offsets_without_model(d['cat'], fit['used'], fit['y'], fit['sig2'])
        cv = None if args.no_holdout else holdout(d, fit_kw)
        meta, rows = write_products(filt, d, fit, before, out_dir, bin_=args.bin, cv=cv,
                                    title=args.title or filt, args=args, plots=not args.no_plots)
        st = meta['stats']
        _log(f'{filt}: star scatter (robust) {st["rstd_before_mmag"]:.1f} -> '
             f'{st["rstd_after_mmag"]:.1f} mmag; SCA offsets '
             + ' '.join(f'{r["sca"]}:{r["offset_pct"]:+.2f}' for r in rows))
        if cv:
            for k in ('held_out_A', 'held_out_B'):
                _log(f'{filt}: {k}: {cv[k]["rstd_before"] * 1000:.1f} -> '
                     f'{cv[k]["rstd_after"] * 1000:.1f} mmag')
        print(f'L-flat {filt}: {os.path.join(out_dir, f"lflat_{filt}.json")}')
    return 0


@roman_cmdlog.logged('roman-lflat')
def main(argv=None):
    ap = argparse.ArgumentParser(prog='roman-lflat', description=__doc__.split('\n\n')[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter,
                                 epilog='\n\n'.join(__doc__.split('\n\n')[1:]))
    sub = ap.add_subparsers(dest='cmd', required=True)
    f = sub.add_parser('fit', help='Fit the L-flat from dithered star photometry')
    f.add_argument('paths', nargs='+', metavar='PROGRAM_DIR',
                   help='roman-phot / roman-l4 program, exposures/ or exposure folder(s)')
    f.add_argument('--filters', default=None, help='Only these filters (F158,F062)')
    f.add_argument('--degree', type=int, default=4,
                   help='Legendre total degree per SCA (default 4: 15 terms)')
    f.add_argument('--zp', choices=('none', 'program', 'visit', 'exposure'), default='none',
                   help='Free zeropoints (default none; see the help text)')
    f.add_argument('--snr-min', type=float, default=50.0)
    f.add_argument('--snr-max', type=float, default=None,
                   help='Leave out the brightest (non-linearity, saturation)')
    f.add_argument('--edge', type=float, default=30.0,
                   help='Stars within this many px of the SCA edge left out (default 30)')
    f.add_argument('--isolation', type=float, default=12.0,
                   help='No other detection > 5%% of the flux within this many px (default 12)')
    f.add_argument('--floor', type=float, default=0.005, help='Error floor, mag (default 0.005)')
    f.add_argument('--clip', type=float, default=4.0)
    f.add_argument('--match-radius', type=float, default=0.2, metavar='ARCSEC')
    f.add_argument('--min-det', type=int, default=3)
    f.add_argument('--max-stars', type=int, default=150000,
                   help='Fit a random subset of this many stars (memory; default 150000, 0 = all)')
    f.add_argument('--no-pam', dest='pam', action='store_false',
                   help='Fit the point-source response (no pixel-area correction)')
    f.add_argument('--flux', choices=FLUXES, default='corrected',
                   help="Star flux: corrected (the catalog's flux_corrected, default), psf_dumo "
                        '(roman-phot flux_psf_dumo x psf_flux_scale) or aper_dumo '
                        '(flux_aper_dumo), aper (flux_aper: the no-dumo control); exposures without the '
                        'columns are skipped')
    f.add_argument('--bin', type=int, default=32, help='Binning of the FITS maps (default 32)')
    f.add_argument('--no-holdout', action='store_true', help='Skip the split-half check')
    f.add_argument('--no-plots', action='store_true')
    f.add_argument('--title', default=None)
    f.add_argument('--out-dir', default=None, help='Default <program>/analysis/lflat')

    m = sub.add_parser('merge', help='Full-resolution corrections: L-flat (+ new P-flat)')
    m.add_argument('lflat', help='lflat_F.json from fit')
    m.add_argument('--pflat', default=None,
                   help='New per-pixel flats: a folder (one file per SCA, name with wfiNN / '
                        'scaNN) or one file with --scas N')
    m.add_argument('--base-flat', default=None,
                   help="Flat the L2 data were made with: 'crds' (the files named in the "
                        'catalogs, downloaded) or a folder like --pflat. Needed with --pflat.')
    m.add_argument('--scas', default=None, help="Only these SCAs ('1,10', '1-18')")
    m.add_argument('--out-dir', required=True)
    args = ap.parse_args(argv)
    if args.cmd == 'fit':
        return _fit_cmd(args)
    from roman_mast import parse_int_spec
    if args.pflat and not args.base_flat:
        ap.error('--pflat needs --base-flat (crds or a folder)')
    meta = load_lflat(args.lflat)
    rows = merge(meta, args.out_dir, pflat=args.pflat, base_flat=args.base_flat,
                 scas=parse_int_spec(args.scas) if args.scas else None)
    print(f'{len(rows)} correction(s) in {args.out_dir}')
    return 0 if rows else 1


if __name__ == '__main__':
    sys.exit(main())
