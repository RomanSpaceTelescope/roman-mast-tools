"""roman-dia: transient search by detection in difference images.

Built for the M13 time series of program 1055 (issue #163, plan in
notebooks/m13_dia_detect_plan.md): many exposures of one field on the same
few pointings, spread over hours. Instead of measuring a star list in every
exposure and searching the light curves (where a wrong PSF or a wrong
catalogue entry makes fake events), it looks for changes in difference images
first and measures only what changed. A static star subtracts to noise
wherever a catalogue would have put it.

Steps (one sub-command each; RUN is the run folder):

  plan    RUN  list the SCA files (MAST or --l2-dir) and group them by
               pointing: exposures whose V1 axis and roll repeat to
               --pointing-tol land on the same pixels. One task per
               (SCA, pointing group).
  diff    RUN  per task: stream the group's exposures; for each one the
               reference is the median of the other members (leave-one-out,
               so the exposure's own signal and noise are not in it), fitted
               per --tile with scale, offset and a shift term (reference
               gradients); S = difference / predicted noise; S filtered with
               the PSF (matched filter, normalised to unit noise by its own
               MAD); every peak with |significance| >= --nsigma (dips and
               brightenings) is kept with its position, a fixed-position PSF
               fit of the change (with and without shift terms), the
               reference flux there, DQ bits and stamps of D, R and S.
               --task/--ntasks or --slurm-array split the tasks.
  events  RUN  per SCA: detections on the sky (each group's astrometry tied
               to the first group's by the reference stars), vetoes, sky
               clusters, candidates (>= --min-det same-sign detections within
               --window hours from >= 2 detector positions).
  forced  RUN  per task again: the change at every candidate position in
               every exposure (light curves at fixed sky positions, plus S
               stamps). Reads the saved differences when diff ran with
               --save-diff, else streams the group again.
  report  RUN  per SCA: light curves, dip / brightening / periodic class,
               duration, depth, attribution (--catalog, --gaia), one PNG per
               candidate (light curve by dither position + S stamps in time
               order), one table over all SCAs.
  inject-plan RUN NEW  injection list (dips and flares on reference stars of
               RUN) for a validation run in NEW; diff/events in NEW then
               report what was recovered (injection_recovery.csv).

Why it works on undersampled, dithered data: exposures consecutive in time
sit at different pointings (different pixels). A real event lasting more
than a few minutes is seen at the same sky position on different detector
pixels; a detector artefact (hot pixel, persistence) stays on one pixel and
moves on the sky. That is the main artefact test and needs no model.

Limit: an event covering about half or more of a pointing's exposures gets
into its median reference and is partly subtracted (long-period variables
need a different reference).
"""

import argparse
import json
import math
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from pathlib import Path

import numpy as np

import roman_cmdlog

# roman_crowdphot.BAD_DQ_BITS (DO_NOT_USE, NON_SCIENCE, DEAD, HOT, WARM) plus
# GW_AFFECTED_DATA: the guide-window strip is exactly 0 with only that bit
# set (M13 lesson 1).
BAD_DQ_BITS = 1 | 1048576 | 1024 | 2048 | 4096 | 16
PIXEL_SCALE = 0.11            # arcsec per native pixel
SAT_LEVEL = 5000.0            # DN/s: brighter reference pixels are not used (x1.9 jumps)
# Approximate optical PSF FWHM (arcsec) per WFI filter, before pixel
# integration; the matched filter only needs it roughly.
OPTICAL_FWHM = {'F062': 0.058, 'F087': 0.073, 'F106': 0.087, 'F129': 0.106,
                'F146': 0.105, 'F158': 0.128, 'F184': 0.146, 'F213': 0.169}
# Pixel box (FWHM-equivalent 0.68 px) and the extra blur measured on M13
# SCA02 (sigma 0.375 px = FWHM 0.88 px) add in quadrature.
EXTRA_FWHM_PX = (0.68, 0.88)
DET_COLS = ('x', 'y', 'ra', 'dec', 'sig', 'df', 'df_err', 'df_psf', 'df_psf_err',
            'sig_fit', 'f_ref', 'ref_max', 'opp_sig', 'nbad', 'dq')
FORCED_COLS = ('cand', 'x', 'y', 'df', 'df_err', 'df_psf', 'df_psf_err', 'sig_fit',
               'f_ref', 'nbad', 'dq', 'zp', 'zp_n')
N_COMP = 30                   # comparison stars per candidate for the local zeropoint


def _log(msg):
    print(f'[roman-dia] {msg}', flush=True)


# --------------------------------------------------------------------------
# PSF
# --------------------------------------------------------------------------

class PSF:
    """Point-spread function for the matched filter and the forced fits.

    Either a pixel-integrated Gaussian of `fwhm` native pixels, or an image
    `stamp` (centred, `oversample` samples per native pixel, e.g. an ePSF).
    `stamp(dx, dy, half)` is the PSF on the native (2*half+1)^2 grid with its
    centre at (dx, dy) from the middle pixel, normalised to sum 1. Errors in
    the PSF cost sensitivity and scale the change and the reference flux
    alike, so their ratio (fractional change) is not affected.
    """

    def __init__(self, fwhm=None, stamp=None, oversample=1):
        self.fwhm = fwhm
        self.image = None if stamp is None else np.asarray(stamp, float)
        self.oversample = int(oversample)
        if self.image is None and not fwhm:
            raise ValueError('PSF needs fwhm or stamp')
        if self.image is not None and not fwhm:
            self.fwhm = _stamp_fwhm(self.image) / self.oversample

    @classmethod
    def for_filter(cls, filt, fwhm=None, path=None, oversample=1):
        if path:
            p = str(path)
            if p.endswith('.npy'):
                img = np.load(p)
            else:
                from astropy.io import fits
                img = fits.getdata(p)
            return cls(fwhm=fwhm, stamp=img, oversample=oversample)
        if not fwhm:
            opt = OPTICAL_FWHM.get(str(filt).upper(), 0.105) / PIXEL_SCALE
            fwhm = math.sqrt(opt ** 2 + sum(e ** 2 for e in EXTRA_FWHM_PX))
        return cls(fwhm=fwhm)

    @property
    def kernel_half(self):
        return max(2, int(math.ceil(1.5 * self.fwhm)))

    def stamp(self, dx=0.0, dy=0.0, half=3):
        return _psf_stamp(self, round(float(dx), 2), round(float(dy), 2), int(half))

    def describe(self):
        if self.image is None:
            return f'gaussian FWHM {self.fwhm:.2f} px'
        return f'stamp {self.image.shape} x{self.oversample} (FWHM ~{self.fwhm:.2f} px)'


def _stamp_fwhm(img):
    img = np.clip(img, 0, None)
    if img.sum() <= 0:
        return 1.5
    peak = img.max()
    return 2.0 * math.sqrt((img > 0.5 * peak).sum() / math.pi)


@lru_cache(maxsize=8192)
def _psf_stamp(psf, dx, dy, half):
    if psf.image is None:
        from scipy.special import erf
        s = psf.fwhm / 2.3548 * math.sqrt(2.0)
        e = np.arange(-half - 0.5, half + 1.0)
        cx = 0.5 * np.diff(erf((e - dx) / s))
        cy = 0.5 * np.diff(erf((e - dy) / s))
        st = np.outer(cy, cx)
    else:
        from scipy.ndimage import map_coordinates
        n = psf.oversample
        cy0 = (psf.image.shape[0] - 1) / 2.0
        cx0 = (psf.image.shape[1] - 1) / 2.0
        k = np.arange(-half, half + 1, dtype=float)
        yy, xx = np.meshgrid(cy0 + (k - dy) * n, cx0 + (k - dx) * n, indexing='ij')
        st = map_coordinates(psf.image, [yy, xx], order=3, mode='constant', cval=0.0)
    tot = st.sum()
    st = st / tot if tot > 0 else st
    st.setflags(write=False)
    return st


# --------------------------------------------------------------------------
# Plan: SCA files grouped by pointing
# --------------------------------------------------------------------------

def _mjd(t):
    if t is None or t == '' or t == 'None':
        return float('nan')
    try:
        from astropy.time import Time
        return float(Time(t if not isinstance(t, str) else t.replace(' ', 'T'),
                          scale='utc').mjd)
    except Exception:
        return float('nan')


def exposure_rows(exposures, scas):
    """One row per (exposure, SCA file) from roman_mast Exposure objects."""
    rows = []
    for e in exposures:
        for fn in e.filenames:
            name = os.path.basename(str(fn))
            sca = next((s for s in scas if f'_wfi{s:02d}_' in name.lower()), None)
            if sca is None:
                continue
            ra = e.ra_v1 if e.ra_v1 is not None else e.ra
            dec = e.dec_v1 if e.dec_v1 is not None else e.dec
            rows.append(dict(
                sca=sca, filename=name, label=f'{e.visit_id}_{int(e.exposure):04d}',
                visit_id=e.visit_id, exposure=int(e.exposure),
                observation=e.observation, visit=e.visit,
                filter=e.optical_element, start=str(e.exposure_start_time),
                mjd=_mjd(e.exposure_start_time),
                exptime=None if e.exposure_time is None else float(e.exposure_time),
                ra_v1=None if ra is None else float(ra),
                dec_v1=None if dec is None else float(dec),
                pa_v3=None if e.pa_v3 is None else float(e.pa_v3)))
    return rows


def group_rows(rows, by='pointing', tol_arcsec=0.015, tol_pa_deg=0.001, min_members=3):
    """Group one SCA's rows into pointing groups.

    by='pointing': friends-of-friends on the V1 axis (within tol_arcsec) and
    roll (within tol_pa_deg); exposures that repeat a pointing land on the
    same pixels. by='visit-exposure': same visit number and exposure number
    in every observation (1055's layout). Groups smaller than min_members
    are dropped (no median reference). Returns lists of rows, in time order.
    """
    rows = sorted(rows, key=lambda r: (r['mjd'] if np.isfinite(r['mjd']) else 0, r['label']))
    if by == 'visit-exposure':
        keyed = {}
        for r in rows:
            k = r['visit_id'][:11] + r['visit_id'][-3:] + f"_{r['exposure']}"
            keyed.setdefault(k, []).append(r)
        groups = list(keyed.values())
    else:
        n = len(rows)
        parent = list(range(n))

        def find(i):
            while parent[i] != i:
                parent[i] = parent[parent[i]]
                i = parent[i]
            return i
        ok = [r['ra_v1'] is not None and r['dec_v1'] is not None for r in rows]
        if not all(ok):
            raise ValueError('--group-by pointing needs V1 RA/Dec for every exposure; '
                             'use --group-by visit-exposure')
        dec0 = np.deg2rad(np.median([r['dec_v1'] for r in rows]))
        xy = np.array([[r['ra_v1'] * math.cos(dec0) * 3600, r['dec_v1'] * 3600] for r in rows])
        pa = np.array([r['pa_v3'] if r['pa_v3'] is not None else 0.0 for r in rows])
        from scipy.spatial import cKDTree
        for i, j in cKDTree(xy).query_pairs(tol_arcsec):
            dpa = abs((pa[i] - pa[j] + 180) % 360 - 180)
            if dpa <= tol_pa_deg and rows[i]['filter'] == rows[j]['filter']:
                parent[find(i)] = find(j)
        keyed = {}
        for i, r in enumerate(rows):
            keyed.setdefault(find(i), []).append(r)
        groups = list(keyed.values())
    groups = [g for g in groups if len(g) >= min_members]
    groups.sort(key=lambda g: (g[0]['mjd'] if np.isfinite(g[0]['mjd']) else 0, g[0]['label']))
    return groups


def make_plan(rows, scas, *, by, tol_arcsec, min_members, box=None, l2_dir=None,
              query=None):
    groups = []
    dropped = 0
    for sca in scas:
        mine = [r for r in rows if r['sca'] == sca]
        gs = group_rows(mine, by=by, tol_arcsec=tol_arcsec, min_members=min_members)
        dropped += len(mine) - sum(len(g) for g in gs)
        for k, g in enumerate(gs):
            groups.append(dict(task=len(groups), sca=sca, gid=k, n=len(g), members=g))
    return dict(version=1, created=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
                group_by=by, pointing_tol_arcsec=tol_arcsec, min_members=min_members,
                box=box, l2_dir=l2_dir, query=query or {}, scas=list(scas),
                n_dropped=dropped, groups=groups)


def load_plan(run):
    with open(Path(run) / 'plan.json') as fh:
        return json.load(fh)


# --------------------------------------------------------------------------
# Reading exposures
# --------------------------------------------------------------------------

class CropWCS:
    """The exposure's gwcs on a cropped array: pixel (x, y) of the crop."""

    def __init__(self, wcs, x0=0, y0=0):
        self.wcs, self.x0, self.y0 = wcs, x0, y0

    def to_sky(self, x, y):
        ra, dec = self.wcs(np.asarray(x, float) + self.x0, np.asarray(y, float) + self.y0)
        return np.asarray(ra, float), np.asarray(dec, float)

    def to_pix(self, ra, dec):
        x, y = self.wcs.invert(np.asarray(ra, float), np.asarray(dec, float))
        return np.asarray(x, float) - self.x0, np.asarray(y, float) - self.y0


def _arr(a, dtype):
    a = getattr(a, 'value', a)
    return np.asarray(a, dtype=dtype)


def read_member(member, missions, *, box=None, dumo='clip', retries=3):
    """Stream one SCA file → dict(data, err, dq, wcs, mjd) (data NaN where bad).

    data = L2 data (+ dumo per `dumo`: 'clip' = roman_dumo.uniform_delta's
    default, 'keep' = plain data + dumo, 'off' = optimal fit only), cropped to
    `box` = (x0, x1, y0, y1). bad = BAD_DQ_BITS | not finite | err <= 0.
    """
    import roman_fits
    sca = int(member['sca'])
    extra = ('dumo',) if dumo != 'off' else ()
    dm = None
    for attempt in range(retries):
        _, dm = roman_fits._stream_one_sca(sca, member['filename'], missions,
                                            extra_attrs=extra)
        if dm is not None:
            break
        time.sleep(2 ** attempt)
    if dm is None:
        raise RuntimeError(f"could not read {member['filename']}")
    try:
        x0 = y0 = 0
        sl = (slice(None), slice(None))
        if box:
            x0, x1, y0, y1 = (int(v) for v in box)
            sl = (slice(y0, y1), slice(x0, x1))
        data = _arr(dm.data, np.float32)[sl].copy()
        err = _arr(dm.err, np.float32)[sl].copy()
        dq = _arr(dm.dq, np.uint32)[sl].copy()
        if dumo != 'off':
            dm_dumo = getattr(dm, 'dumo', None)
            if dm_dumo is not None:
                import roman_dumo
                delta, _, _ = roman_dumo.uniform_delta(
                    data, _arr(dm_dumo, np.float32)[sl], dq, err,
                    jumps='keep' if dumo == 'keep' else 'clip')
                data += delta
        meta = dm.meta
        t0 = _mjd(str(getattr(meta.exposure, 'start_time', '')))
        t1 = _mjd(str(getattr(meta.exposure, 'end_time', '')))
        mjd = 0.5 * (t0 + t1) if np.isfinite(t1) else t0
        wcs = CropWCS(meta.wcs, x0, y0)
    finally:
        try:
            dm.close()
        except Exception:
            pass
    bad = ((dq & BAD_DQ_BITS) != 0) | ~np.isfinite(data) | ~np.isfinite(err) | (err <= 0)
    data[bad] = np.nan
    err[bad] = np.nan
    return dict(data=data, err=err, dq=dq, wcs=wcs, mjd=mjd if np.isfinite(mjd) else member.get('mjd'),
                x0=x0, y0=y0)


def missions_for(plan):
    import roman_mast
    if plan.get('l2_dir'):
        return roman_mast.LocalMissions(roman_mast.find_local_l2(plan['l2_dir']))
    return roman_mast.connect()


# --------------------------------------------------------------------------
# Leave-one-out median reference
# --------------------------------------------------------------------------

def loo_median(stack, rows=256):
    """Median of the other members for every member: (n, ny, nx) float32.

    `stack` is (n, ny, nx) with NaN where a pixel is bad. One sort per strip
    of rows serves every member: removing member j's value from the sorted
    list shifts the indices above its rank by one. Pixels where no other
    member is valid are NaN.
    """
    n, ny, nx = stack.shape
    out = np.empty_like(stack, dtype=np.float32)
    for r0 in range(0, ny, rows):
        c = stack[:, r0:r0 + rows]
        s = np.sort(c, axis=0)                           # NaN last
        nvalid = np.isfinite(c).sum(axis=0)
        for j in range(n):
            vj = np.isfinite(c[j])
            with np.errstate(invalid='ignore'):
                r = (c < c[j]).sum(axis=0)               # first index of c[j] in s
            m = nvalid - vj
            a = (m - 1) // 2
            b = m // 2
            ia = np.clip(a + (vj & (a >= r)), 0, n - 1)
            ib = np.clip(b + (vj & (b >= r)), 0, n - 1)
            va = np.take_along_axis(s, ia[None], axis=0)[0]
            vb = np.take_along_axis(s, ib[None], axis=0)[0]
            ref = 0.5 * (va + vb)
            ref[m <= 0] = np.nan
            out[j, r0:r0 + rows] = ref
    return out


def _median_var_factor(m):
    """Variance of a median of m values / variance of their mean."""
    return np.where(m > 2, np.pi / 2.0, 1.0)


# --------------------------------------------------------------------------
# Difference image of one exposure
# --------------------------------------------------------------------------

def _grow(mask, r):
    if r <= 0 or not mask.any():
        return mask
    from scipy.ndimage import binary_dilation
    return binary_dilation(mask, iterations=int(r))


def _robust_std(v):
    v = v[np.isfinite(v)]
    if v.size == 0:
        return float('nan')
    return 1.4826 * float(np.median(np.abs(v - np.median(v))))


def fit_tiles(img, ref, gx, gy, w, valid, tile=512, shift=True, nsub=40000, seed=0,
              var_ref=None):
    """Per tile: img ≈ z·ref + c (+ sx·dref/dx + sy·dref/dy), clipped weighted fit.

    The reference is noisy (a median of a few exposures), and on sky pixels
    its spread is mostly that noise, so a plain fit pulls z low (errors in
    variables: -0.5 % on a sparse synthetic field). With `var_ref` the
    normal equations are corrected for it: sum w*var_ref comes off the
    ref x ref term and half of it off each gradient's own term (central
    differences of independent pixels).

    Returns (params (nty, ntx, 4) = z, c, sx, sy; model image; tile edges).
    """
    ny, nx = img.shape
    ty = list(range(0, ny, tile)) + [ny]
    tx = list(range(0, nx, tile)) + [nx]
    if len(ty) > 2 and ty[-1] - ty[-2] < tile // 2:
        ty.pop(-2)
    if len(tx) > 2 and tx[-1] - tx[-2] < tile // 2:
        tx.pop(-2)
    par = np.zeros((len(ty) - 1, len(tx) - 1, 4))
    par[..., 0] = 1.0
    model = np.full(img.shape, np.nan, np.float32)
    rng = np.random.default_rng(seed)
    for i in range(len(ty) - 1):
        for k in range(len(tx) - 1):
            sl = (slice(ty[i], ty[i + 1]), slice(tx[k], tx[k + 1]))
            v = valid[sl]
            idx = np.flatnonzero(v)
            p = np.array([1.0, 0.0, 0.0, 0.0])
            if idx.size >= 200:
                if idx.size > nsub:
                    idx = rng.choice(idx, nsub, replace=False)
                y = img[sl].ravel()[idx].astype(float)
                cols = [ref[sl].ravel()[idx], np.ones(idx.size)]
                if shift:
                    cols += [gx[sl].ravel()[idx], gy[sl].ravel()[idx]]
                A = np.column_stack(cols).astype(float)
                ww = w[sl].ravel()[idx].astype(float)
                vr = (var_ref[sl].ravel()[idx].astype(float) if var_ref is not None
                      else np.zeros(idx.size))
                corr = np.zeros(A.shape[1])
                corr[0] = 1.0
                if shift:
                    corr[2:] = 0.5
                keep = np.ones(idx.size, bool)
                sol = p[:A.shape[1]].copy()
                for _ in range(5):
                    Ak, wk = A[keep], ww[keep]
                    ATA = Ak.T @ (Ak * wk[:, None])
                    ATA -= np.diag(corr * float((wk * vr[keep]).sum()))
                    try:
                        sol = np.linalg.solve(ATA, Ak.T @ (wk * y[keep]))
                    except np.linalg.LinAlgError:
                        break
                    res = (y - A @ sol) * np.sqrt(ww)
                    sd = _robust_std(res[keep])
                    if not np.isfinite(sd) or sd <= 0:
                        break
                    new = np.abs(res) < 4 * sd
                    if new.sum() < 100 or (new == keep).all():
                        break
                    keep = new
                p[:len(sol)] = sol
            par[i, k] = p
            model[sl] = p[0] * ref[sl] + p[1] + (p[2] * gx[sl] + p[3] * gy[sl] if shift else 0)
    return par, model, (ty, tx)


def group_noise(stack, err):
    """(valid count, sum of err^2 over valid members) per pixel, once per group."""
    nvalid = np.zeros(stack.shape[1:], np.int16)
    sum_e2 = np.zeros(stack.shape[1:], np.float32)
    for j in range(stack.shape[0]):
        ok = np.isfinite(stack[j])
        nvalid += ok
        sum_e2 += np.where(ok, err[j], 0) ** 2
    return nvalid, sum_e2


def difference(j, stack, err, refs, cfg, noise=None):
    """Difference image of member j against its leave-one-out reference.

    Returns dict D (DN/s), sig (predicted noise), R (scaled reference + sky
    used in the model), Rraw (reference, NaN where none), gx/gy (reference
    gradients), valid, tile params, s_mad (robust std of D/sig, ~1 when the
    noise model holds).
    """
    img = stack[j]
    R = refs[j]
    n = stack.shape[0]
    nvalid, sum_e2 = noise if noise is not None else group_noise(stack, err)
    okj = np.isfinite(img)
    m = nvalid - okj
    with np.errstate(invalid='ignore', divide='ignore'):
        oth = sum_e2 - np.where(okj, err[j], 0) ** 2
        var_r = (_median_var_factor(m) * oth / np.maximum(m, 1) ** 2).astype(np.float32)
    var_r[m <= 0] = np.nan
    del oth
    hole = ~np.isfinite(R)
    with np.errstate(invalid='ignore'):
        sat = R > cfg['sat_level']
    masked = _grow(hole | sat, cfg['grow'])
    gy, gx = np.gradient(np.where(np.isfinite(R), R, 0).astype(np.float32))
    valid = np.isfinite(img) & np.isfinite(R) & np.isfinite(var_r) & ~masked
    with np.errstate(invalid='ignore', divide='ignore'):
        w = 1.0 / (err[j] ** 2 + var_r)
    w[~valid] = 0
    par, model, edges = fit_tiles(img, np.nan_to_num(R), gx, gy, w, valid, tile=cfg['tile'],
                                  shift=cfg['shift'], seed=cfg.get('seed', 0) + j,
                                  var_ref=np.where(valid, var_r, 0))
    D = (img - model).astype(np.float32)
    zmap = np.empty_like(D)
    ty, tx = edges
    for i in range(len(ty) - 1):
        for k in range(len(tx) - 1):
            zmap[ty[i]:ty[i + 1], tx[k]:tx[k + 1]] = par[i, k, 0]
    with np.errstate(invalid='ignore'):
        sig = np.sqrt(err[j] ** 2 + zmap ** 2 * var_r).astype(np.float32)
    D[~valid] = np.nan
    S = np.where(valid, D / np.where(valid, sig, 1), np.nan)
    sub = S[valid]
    if sub.size > 1_000_000:
        sub = np.random.default_rng(j).choice(sub, 1_000_000, replace=False)
    s_mad = _robust_std(sub)
    return dict(D=D, sig=sig, R=(zmap * np.nan_to_num(R)).astype(np.float32), Rraw=R, gx=gx, gy=gy,
                valid=valid, masked=masked, par=par, edges=edges, s_mad=s_mad, n_ref=n - 1)


def empirical_noise(S, smooth=3, rows=256):
    """Per-pixel noise factor from the group: robust std of S over members.

    `S` is (n, ny, nx) of D/sig (NaN where invalid). Where err underestimates
    the noise (bright-star cores: false jump splits, saturating ramps), S
    scatters more than 1 between the members at that pixel. 1.4826 x MAD
    over the members, median-smoothed over smooth x smooth pixels and never
    below 1, rescales sig. A real event in 2-3 of 10 exposures moves the MAD
    little. Needs >= 5 members; returns None otherwise.
    """
    import warnings
    from scipy.ndimage import median_filter
    n = S.shape[0]
    if n < 5:
        return None
    k = np.ones(S.shape[1:], np.float32)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        for r0 in range(0, S.shape[1], rows):
            c = S[:, r0:r0 + rows].astype(np.float32)
            med = np.nanmedian(c, axis=0)
            mad = 1.4826 * np.nanmedian(np.abs(c - med), axis=0)
            mad[np.isfinite(c).sum(axis=0) < 5] = np.nan
            k[r0:r0 + rows] = mad
    k = np.where(np.isfinite(k), k, 1.0)
    if smooth > 1:
        k = median_filter(k, size=smooth)
    return np.maximum(k, 1.0).astype(np.float32)


# --------------------------------------------------------------------------
# Detection and forced fits
# --------------------------------------------------------------------------

def matched_filter(ex, psf):
    """Significance map: D/sig filtered with the PSF, unit noise (own MAD)."""
    from scipy.ndimage import correlate
    valid = ex['valid']
    S = np.where(valid, ex['D'] / np.where(valid, ex['sig'], 1), 0).astype(np.float32)
    K = psf.stamp(0, 0, psf.kernel_half).astype(np.float32)
    num = correlate(S, K, mode='constant')
    den2 = correlate(valid.astype(np.float32), K * K, mode='constant')
    good = valid & (den2 > 0.5 * float((K * K).sum()))
    with np.errstate(invalid='ignore', divide='ignore'):
        M = np.where(good, num / np.sqrt(np.where(good, den2, 1)), 0).astype(np.float32)
    sub = M[good]
    if sub.size > 1_000_000:
        sub = np.random.default_rng(1).choice(sub, 1_000_000, replace=False)
    scale = _robust_std(sub)
    if np.isfinite(scale) and scale > 0:
        M /= scale
    return M, good, S, scale


def find_peaks(M, good, nsigma, max_peaks=20000):
    from scipy.ndimage import maximum_filter
    A = np.abs(M)
    pk = good & (A >= nsigma) & (A == maximum_filter(A, size=3))
    yy, xx = np.nonzero(pk)
    if yy.size > max_peaks:
        o = np.argsort(-A[yy, xx])[:max_peaks]
        yy, xx = yy[o], xx[o]
    ny, nx = M.shape
    fx = xx.astype(float)
    fy = yy.astype(float)
    inner = (xx > 0) & (xx < nx - 1) & (yy > 0) & (yy < ny - 1)
    for arr, d0, d1 in ((fx, (0, -1), (0, 1)), (fy, (-1, 0), (1, 0))):
        i = inner
        c = A[yy[i], xx[i]]
        lo = A[yy[i] + d0[0], xx[i] + d0[1]]
        hi = A[yy[i] + d1[0], xx[i] + d1[1]]
        den = lo - 2 * c + hi
        with np.errstate(invalid='ignore', divide='ignore'):
            off = np.where(den < 0, 0.5 * (lo - hi) / den, 0.0)
        arr[i] += np.clip(off, -0.5, 0.5)
    return fx, fy, M[yy, xx]


def forced_fit(ex, x, y, psf, *, half=3, shift=True, dq=None):
    """Fixed-position PSF fit of the change at (x, y) (array pixels).

    Returns dict: df/df_err (PSF + shift terms), df_psf/df_psf_err (PSF
    only), sig_fit = df/df_err, f_ref = PSF flux of the reference there
    (annulus 6-10 px as its local sky), nbad (masked pixels in the box),
    dq (OR of the exposure's DQ within 2 px).
    """
    D, sig, R, valid = ex['D'], ex['sig'], ex['R'], ex['valid']
    ny, nx = D.shape
    ix, iy = int(round(x)), int(round(y))
    nan = float('nan')
    out = dict(df=nan, df_err=nan, df_psf=nan, df_psf_err=nan, sig_fit=nan, f_ref=nan,
               nbad=(2 * half + 1) ** 2, dq=0)
    if not (0 <= ix < nx and 0 <= iy < ny):
        return out
    P = psf.stamp(x - ix, y - iy, half)
    y0, y1 = max(iy - half, 0), min(iy + half + 1, ny)
    x0, x1 = max(ix - half, 0), min(ix + half + 1, nx)
    P = P[y0 - iy + half:y1 - iy + half, x0 - ix + half:x1 - ix + half]
    sl = (slice(y0, y1), slice(x0, x1))
    v = valid[sl]
    out['nbad'] = int(v.size - v.sum())
    if dq is not None:
        out['dq'] = int(np.bitwise_or.reduce(
            dq[max(iy - 2, 0):iy + 3, max(ix - 2, 0):ix + 3].ravel(), initial=0))
    if v.sum() < 6 or P[v].sum() < 0.5:
        return out
    d = D[sl][v].astype(float)
    w = 1.0 / sig[sl][v].astype(float) ** 2
    p = P[v]
    spp = (w * p * p).sum()
    out['df_psf'] = float((w * p * d).sum() / spp)
    out['df_psf_err'] = float(1.0 / math.sqrt(spp))
    if shift:
        A = np.column_stack([p, ex['gx'][sl][v], ex['gy'][sl][v]]).astype(float)
        ATA = A.T @ (A * w[:, None])
        try:
            cov = np.linalg.inv(ATA)
            sol = cov @ (A.T @ (w * d))
            out['df'] = float(sol[0])
            out['df_err'] = float(math.sqrt(max(cov[0, 0], 0)))
        except np.linalg.LinAlgError:
            out['df'], out['df_err'] = out['df_psf'], out['df_psf_err']
    else:
        out['df'], out['df_err'] = out['df_psf'], out['df_psf_err']
    if out['df_err'] > 0:
        out['sig_fit'] = out['df'] / out['df_err']
    # reference flux: PSF fit of R minus the annulus median
    Rr = ex['R']
    ya, yb = max(iy - 10, 0), min(iy + 11, ny)
    xa, xb = max(ix - 10, 0), min(ix + 11, nx)
    yy, xx = np.mgrid[ya:yb, xa:xb]
    rr = np.hypot(xx - x, yy - y)
    ann = (rr >= 6) & (rr <= 10) & valid[ya:yb, xa:xb]
    sky = float(np.median(Rr[ya:yb, xa:xb][ann])) if ann.sum() >= 10 else 0.0
    rp = Rr[sl][v].astype(float) - sky
    out['f_ref'] = float((p * rp).sum() / (p * p).sum())
    return out


def _stamp(img, x, y, half, fill=np.nan):
    ny, nx = img.shape
    ix, iy = int(round(x)), int(round(y))
    st = np.full((2 * half + 1, 2 * half + 1), fill, np.float32)
    y0, y1 = max(iy - half, 0), min(iy + half + 1, ny)
    x0, x1 = max(ix - half, 0), min(ix + half + 1, nx)
    if y1 > y0 and x1 > x0:
        st[y0 - iy + half:y1 - iy + half, x0 - ix + half:x1 - ix + half] = img[y0:y1, x0:x1]
    return st


def detect(ex, psf, cfg, dq=None, wcs=None, x0=0, y0=0):
    """Peaks of the matched-filter map with their measurements (dict of arrays)."""
    M, good, S, scale = matched_filter(ex, psf)
    fx, fy, sigv = find_peaks(M, good, cfg['nsigma'], cfg['max_peaks'])
    n = fx.size
    cols = {k: np.full(n, np.nan) for k in DET_COLS}
    cols['nbad'] = np.zeros(n, np.int32)
    cols['dq'] = np.zeros(n, np.uint32)
    from scipy.ndimage import maximum_filter, minimum_filter
    Rraw = ex.get('Rraw', ex['R'])
    Rmax = maximum_filter(np.where(np.isfinite(Rraw), Rraw, np.inf), size=11) if n else None
    Mmax = maximum_filter(M, size=7) if n else None
    Mmin = minimum_filter(M, size=7) if n else None
    for i in range(n):
        f = forced_fit(ex, fx[i], fy[i], psf, half=cfg['fit_half'], shift=cfg['shift'], dq=dq)
        for k in ('df', 'df_err', 'df_psf', 'df_psf_err', 'sig_fit', 'f_ref', 'nbad', 'dq'):
            cols[k][i] = f[k]
    if n:
        iy, ix = np.round(fy).astype(int), np.round(fx).astype(int)
        cols['ref_max'] = Rmax[iy, ix]
        cols['opp_sig'] = np.where(sigv > 0, -Mmin[iy, ix], Mmax[iy, ix])
    cols['sig'] = sigv.astype(float)
    cols['x'] = fx + x0
    cols['y'] = fy + y0
    if wcs is not None and n:
        cols['ra'], cols['dec'] = wcs.to_sky(fx, fy)
    out = {k: np.asarray(v) for k, v in cols.items()}
    h = cfg['stamp_half']
    if h > 0:
        out['stamp_d'] = np.array([_stamp(ex['D'], a, b, h) for a, b in zip(fx, fy)],
                                  np.float16).reshape(n, 2 * h + 1, 2 * h + 1)
        out['stamp_r'] = np.array([_stamp(ex['R'], a, b, h) for a, b in zip(fx, fy)],
                                  np.float16).reshape(n, 2 * h + 1, 2 * h + 1)
        out['stamp_s'] = np.array([_stamp(S, a, b, h) for a, b in zip(fx, fy)],
                                  np.float16).reshape(n, 2 * h + 1, 2 * h + 1)
    return out, dict(mf_scale=scale, n_pos=int((sigv > 0).sum()), n_neg=int((sigv < 0).sum()))


def reference_stars(R, valid, psf, wcs, *, sat_level=SAT_LEVEL, nmax=2000, x0=0, y0=0):
    """Bright unsaturated isolated peaks of a reference image (astrometry, injections)."""
    from scipy.ndimage import maximum_filter, zoom
    Rf = np.where(np.isfinite(R), R, np.nan)
    ny, nx = R.shape
    b = 64
    by, bx = max(ny // b, 1), max(nx // b, 1)
    blk = Rf[:by * b, :bx * b].reshape(by, b, bx, b)
    with np.errstate(all='ignore'):
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)
            bg = np.nanmedian(blk, axis=(1, 3))
    bg = np.where(np.isfinite(bg), bg, np.nanmedian(bg) if np.isfinite(bg).any() else 0)
    bgi = zoom(bg, (ny / by, nx / bx), order=1)[:ny, :nx]
    bgi = np.pad(bgi, ((0, ny - bgi.shape[0]), (0, nx - bgi.shape[1])), mode='edge')
    Rb = np.nan_to_num(Rf - bgi, nan=0.0)
    pk = (Rb == maximum_filter(Rb, size=5)) & (Rb > 0) & valid
    yy, xx = np.nonzero(pk)
    if yy.size == 0:
        return {}
    v = Rb[yy, xx]
    noise = _robust_std(Rb[valid]) if valid.any() else 1.0
    keep = (v > 10 * noise) & (np.nan_to_num(R[yy, xx]) < sat_level)
    yy, xx, v = yy[keep], xx[keep], v[keep]
    from scipy.spatial import cKDTree
    iso = np.ones(yy.size, bool)
    if yy.size > 1:
        t = cKDTree(np.column_stack([xx, yy]))
        for i, nb in enumerate(t.query_ball_point(np.column_stack([xx, yy]), 6.0)):
            if any(v[k] > 0.2 * v[i] for k in nb if k != i):
                iso[i] = False
    o = np.argsort(-v)[:nmax]
    yy, xx, v, iso = yy[o], xx[o], v[o], iso[o]
    fx, fy = xx.astype(float), yy.astype(float)
    for arr, d in ((fx, (0, 1)), (fy, (1, 0))):
        inner = (xx > 0) & (xx < nx - 1) & (yy > 0) & (yy < ny - 1)
        c = Rb[yy[inner], xx[inner]]
        lo = Rb[yy[inner] - d[0], xx[inner] - d[1]]
        hi = Rb[yy[inner] + d[0], xx[inner] + d[1]]
        den = lo - 2 * c + hi
        with np.errstate(invalid='ignore', divide='ignore'):
            off = np.where(den < 0, 0.5 * (lo - hi) / den, 0.0)
        arr[inner] += np.clip(off, -0.5, 0.5)
    half = 3
    flux = np.empty(fx.size)
    for i in range(fx.size):
        P = psf.stamp(fx[i] - xx[i], fy[i] - yy[i], half)
        st = _stamp(Rb, fx[i], fy[i], half, fill=0.0)
        flux[i] = float((P * st).sum() / (P * P).sum())
    ra, dec = wcs.to_sky(fx, fy)
    return dict(x=(fx + x0).tolist(), y=(fy + y0).tolist(), ra=ra.tolist(), dec=dec.tolist(),
                flux=flux.tolist(), peak=v.tolist(), iso=iso.tolist())


# --------------------------------------------------------------------------
# One task: a pointing group
# --------------------------------------------------------------------------

def _sca_dir(run, sca):
    return Path(run) / f'sca{int(sca):02d}'


def _inject(member, arr, wcs, injections, psf, mjd):
    """Add the injected events active at mjd (PSF-shaped, depth x star flux)."""
    if injections is None or not len(injections):
        return 0
    act = [r for r in injections if r['sca'] == member['sca']
           and r['t0'] <= mjd <= r['t0'] + r['dur_h'] / 24.0]
    if not act:
        return 0
    x, y = wcs.to_pix(np.array([r['ra'] for r in act]), np.array([r['dec'] for r in act]))
    half = 7
    ny, nx = arr.shape
    n = 0
    for r, xi, yi in zip(act, x, y):
        ix, iy = int(round(xi)), int(round(yi))
        if not (half <= ix < nx - half and half <= iy < ny - half):
            continue
        P = psf.stamp(xi - ix, yi - iy, half)
        arr[iy - half:iy + half + 1, ix - half:ix + half + 1] += \
            np.float32(r['sign'] * r['depth'] * r['flux']) * P.astype(np.float32)
        n += 1
    return n


def _load_group(task, plan, reader, workers):
    members = task['members']

    def one(m):
        t0 = time.perf_counter()
        r = reader(m)
        r['read_s'] = time.perf_counter() - t0
        return r
    with ThreadPoolExecutor(max_workers=max(1, workers)) as pool:
        return list(pool.map(one, members))


def _finish_exposure(j, m, r, ex, task, plan, cfg, psf, out_dir, mode, positions, ref0, kmap,
                     x0, y0, shape, n_inj, t2):
    """Detections (diff) or forced rows (forced) of one exposure → files."""
    sca = task['sca']
    cy, cx = (np.array(shape) - 1) / 2.0
    ra_c, dec_c = r['wcs'].to_sky(np.array([cx]), np.array([cy]))
    info = dict(label=m['label'], filename=m['filename'], sca=sca, task=task['task'],
                gid=task['gid'], group_n=len(task['members']), visit_id=m['visit_id'],
                exposure=m['exposure'], observation=m['observation'], visit=m['visit'],
                mjd=r['mjd'], ra_c=float(ra_c[0]), dec_c=float(dec_c[0]),
                x0=x0, y0=y0, shape=list(shape), n_ref=ex.get('n_ref'),
                s_mad=ex.get('s_mad'), valid_frac=float(ex['valid'].mean()),
                tiles=np.round(ex['par'], 6).tolist() if 'par' in ex else None,
                injected=n_inj, read_s=round(r.get('read_s', 0), 2))
    if kmap is not None:
        v = ex['valid']
        info['noise_k_median'] = float(np.median(kmap[v])) if v.any() else None
        info['noise_k_frac_gt1.5'] = float((kmap[v] > 1.5).mean()) if v.any() else None
    if mode == 'diff':
        if ref0 is not None:
            info['_ref_stars'] = reference_stars(ref0, ex['valid'], psf, r['wcs'],
                                                 sat_level=cfg['sat_level'], x0=x0, y0=y0)
        det, dinfo = detect(ex, psf, cfg, dq=r['dq'], wcs=r['wcs'], x0=x0, y0=y0)
        info.update(dinfo)
        info['n_det'] = int(det['x'].size)
        np.savez_compressed(out_dir / f"{m['label']}.npz", **det)
        if cfg.get('save_diff'):
            dd = _sca_dir(plan_run(cfg), sca) / 'diffimg'
            dd.mkdir(parents=True, exist_ok=True)
            sig = ex['sig'] / kmap if kmap is not None else ex['sig']
            np.savez(dd / f"{m['label']}.npz", D=ex['D'].astype(np.float16),
                     sig=sig.astype(np.float16), R=ex['R'].astype(np.float32),
                     Rraw=ex.get('Rraw', ex['R']).astype(np.float32),
                     valid=np.packbits(ex['valid']), dq=r['dq'], shape=np.array(ex['D'].shape),
                     tiles=ex['par'], mjd=r['mjd'])
            _save_wcs(r['wcs'].wcs, dd / f"{m['label']}_wcs.asdf")
    else:
        rows = forced_rows(ex, r, positions, psf, cfg, x0, y0)
        np.savez_compressed(out_dir / f"{m['label']}.npz", **rows)
        info['n_forced'] = int(rows['cand'].size)
    info['proc_s'] = round(time.perf_counter() - t2, 2)
    with open(out_dir / f"{m['label']}.json", 'w') as fh:
        json.dump({k: v for k, v in info.items() if not k.startswith('_')}, fh, indent=1,
                  default=float)
    _log(f"sca{sca:02d} group {task['gid']} {m['label']}: S MAD {info['s_mad'] or 0:.3f}, "
         + (f"{info.get('n_det', 0)} peaks (+{info.get('n_pos', 0)}/-{info.get('n_neg', 0)})"
            if mode == 'diff' else f"{info.get('n_forced', 0)} positions")
         + f", {info['proc_s']:.1f} s")
    return info


def run_task(task, plan, cfg, reader, psf, out_dir, *, mode='diff', positions=None,
             injections=None):
    """diff: detections per exposure; forced: changes at `positions` (sky)."""
    t_start = time.perf_counter()
    members = task['members']
    labels = [m['label'] for m in members]
    sca = task['sca']
    loaded = _load_group(task, plan, reader, cfg['workers'])
    t_read = time.perf_counter() - t_start
    n_inj = []
    for m, r in zip(members, loaded):
        n_inj.append(_inject(m, r['data'], r['wcs'], injections, psf, r['mjd']))
    stack = np.stack([r['data'] for r in loaded]).astype(np.float32)
    err = np.stack([r['err'] for r in loaded]).astype(np.float32)
    for r in loaded:
        r.pop('data')
        r.pop('err')
    x0, y0 = loaded[0]['x0'], loaded[0]['y0']
    t1 = time.perf_counter()
    refs = loo_median(stack)
    noise = group_noise(stack, err)
    t_ref = time.perf_counter() - t1
    out_dir.mkdir(parents=True, exist_ok=True)
    kmap = None
    if cfg.get('empirical_noise', True):
        S = np.empty(stack.shape, np.float16)
        for j in range(stack.shape[0]):
            ex = difference(j, stack, err, refs, cfg, noise)
            with np.errstate(invalid='ignore', divide='ignore'):
                S[j] = np.where(ex['valid'], ex['D'] / ex['sig'], np.nan)
        del ex
        kmap = empirical_noise(S)
        del S
    summary = []
    ref_stars = None
    for j, (m, r) in enumerate(zip(members, loaded)):
        t2 = time.perf_counter()
        ex = difference(j, stack, err, refs, cfg, noise)
        if kmap is not None:
            ex['sig'] = ex['sig'] * kmap
        summary.append(_finish_exposure(j, m, r, ex, task, plan, cfg, psf, out_dir, mode,
                                        positions, refs[0] if j == 0 else None, kmap,
                                        x0, y0, stack.shape[1:], n_inj[j], t2))
        if j == 0 and mode == 'diff':
            ref_stars = summary[-1].pop('_ref_stars')
    if mode == 'diff':
        gpath = _sca_dir(plan_run(cfg), sca) / 'groups'
        gpath.mkdir(parents=True, exist_ok=True)
        with open(gpath / f"group_{task['gid']:03d}.json", 'w') as fh:
            json.dump(dict(task=task['task'], gid=task['gid'], sca=sca, labels=labels,
                           ref_stars=ref_stars or {}, read_s=round(t_read, 1),
                           ref_s=round(t_ref, 1),
                           total_s=round(time.perf_counter() - t_start, 1)), fh)
    return summary


def plan_run(cfg):
    return cfg['run']


def forced_rows(ex, r, positions, psf, cfg, x0=0, y0=0):
    """Changes at the candidate sky positions in one exposure.

    `positions` may carry comparison stars (comp_ra, comp_dec: the group's
    isolated reference stars). Their change / reference flux, median over
    the N_COMP nearest to each candidate (none within 5 px), is the local
    zeropoint `zp`: the light curve is df - zp * f_ref. It takes out what
    the per-tile scale fit leaves (~0.2-0.3 % per exposure on sparse tiles).
    """
    n = 0 if positions is None else len(positions['cand'])
    out = {k: np.full(n, np.nan) for k in FORCED_COLS}
    out['cand'] = np.asarray(positions['cand'] if n else [], dtype='U32')
    out['nbad'] = np.zeros(n, np.int32)
    out['dq'] = np.zeros(n, np.uint32)
    out['zp_n'] = np.zeros(n, np.int32)
    h = cfg['stamp_half']
    stamps = np.full((n, 2 * h + 1, 2 * h + 1), np.nan, np.float16) if h > 0 else None
    if n:
        x, y = r['wcs'].to_pix(positions['ra'], positions['dec'])
        valid = ex['valid']
        S = np.where(valid, ex['D'] / np.where(valid, ex['sig'], 1), np.nan)
        for i in range(n):
            f = forced_fit(ex, x[i], y[i], psf, half=cfg['fit_half'], shift=cfg['shift'],
                           dq=r['dq'])
            for k in ('df', 'df_err', 'df_psf', 'df_psf_err', 'sig_fit', 'f_ref', 'nbad', 'dq'):
                out[k][i] = f[k]
            if stamps is not None:
                stamps[i] = _stamp(S, x[i], y[i], h)
        out['x'] = x + x0
        out['y'] = y + y0
        cra = positions.get('comp_ra')
        if cra is not None and len(cra):
            cx, cy = r['wcs'].to_pix(cra, positions['comp_dec'])
            frac = np.full(cx.size, np.nan)
            for i in range(cx.size):
                f = forced_fit(ex, cx[i], cy[i], psf, half=cfg['fit_half'], shift=cfg['shift'])
                if f['nbad'] == 0 and f['f_ref'] > 0:
                    frac[i] = f['df'] / f['f_ref']
            ok = np.isfinite(frac)
            if ok.sum() >= 5:
                from scipy.spatial import cKDTree
                cxy = np.column_stack([cx[ok], cy[ok]])
                fr = frac[ok]
                tree = cKDTree(cxy)
                kq = min(N_COMP + 3, len(fr))
                d, k = tree.query(np.column_stack([x, y]), k=kq)
                d, k = np.atleast_2d(d), np.atleast_2d(k)
                for i in range(n):
                    use = k[i][d[i] > 5.0][:N_COMP]
                    if use.size >= 5:
                        out['zp'][i] = float(np.median(fr[use]))
                        out['zp_n'][i] = int(use.size)
    if stamps is not None:
        out['stamp_s'] = stamps
    return out


def tasks_for(plan, args):
    tasks = plan['groups']
    if getattr(args, 'sca', None):
        keep = set(int(s) for s in str(args.sca).split(','))
        tasks = [t for t in tasks if t['sca'] in keep]
    if getattr(args, 'groups', None):
        keep = set(int(g) for g in str(args.groups).split(','))
        tasks = [t for t in tasks if t['gid'] in keep]
    ntasks = args.ntasks
    task = args.task
    if args.slurm_array:
        task = int(os.environ['SLURM_ARRAY_TASK_ID'])
        ntasks = int(os.environ.get('SLURM_ARRAY_TASK_COUNT', ntasks or 1))
    if task is not None:
        tasks = tasks[task::max(ntasks or 1, 1)]
    return tasks


def _cfg(args, run):
    return dict(run=str(run), nsigma=args.nsigma, max_peaks=args.max_peaks,
                sat_level=args.sat_level, grow=args.grow, tile=args.tile,
                shift=not args.no_shift_terms, fit_half=3,
                stamp_half=max(0, args.stamp_size // 2), workers=args.workers,
                save_diff=getattr(args, 'save_diff', False), seed=0,
                empirical_noise=not getattr(args, 'no_empirical_noise', False))


def _psf_from(args, plan):
    filt = None
    for g in plan['groups']:
        filt = g['members'][0].get('filter')
        break
    return PSF.for_filter(filt, fwhm=args.psf_fwhm, path=args.psf, oversample=args.psf_oversample)


def _reader(plan, args):
    import threading
    missions = {}
    lock = threading.Lock()
    box = plan.get('box')

    def read(m):
        with lock:
            if 'm' not in missions:
                missions['m'] = missions_for(plan)
        return read_member(m, missions['m'], box=box, dumo=args.dumo)
    return read


def cmd_diff(args, reader=None):
    run = Path(args.run)
    plan = load_plan(run)
    cfg = _cfg(args, run)
    psf = _psf_from(args, plan)
    inj = load_injections(run)
    reader = reader or _reader(plan, args)
    tasks = tasks_for(plan, args)
    _log(f'{len(tasks)} task(s), PSF {psf.describe()}'
         + (f', {len(inj)} injections' if inj else ''))
    with open(run / 'diff_config.json', 'w') as fh:
        json.dump(dict(cfg, psf=psf.describe(), dumo=args.dumo), fh, indent=1)
    for t in tasks:
        out = _sca_dir(run, t['sca']) / 'diff'
        done = all((out / f"{m['label']}.npz").exists() for m in t['members'])
        if done and not args.overwrite and not args.from_saved:
            _log(f"sca{t['sca']:02d} group {t['gid']}: done, skipped")
            continue
        saved = _sca_dir(run, t['sca']) / 'diffimg'
        if args.from_saved:
            if all((saved / f"{m['label']}.npz").exists() for m in t['members']):
                from_saved(t, cfg, psf, saved, out, 'diff')
            else:
                _log(f"sca{t['sca']:02d} group {t['gid']}: no saved differences, skipped")
            continue
        run_task(t, plan, cfg, reader, psf, out, mode='diff', injections=inj)
    return 0


def cmd_forced(args, reader=None):
    run = Path(args.run)
    plan = load_plan(run)
    cfg = _cfg(args, run)
    psf = _psf_from(args, plan)
    inj = load_injections(run)
    tasks = tasks_for(plan, args)
    reader = reader or _reader(plan, args)
    for t in tasks:
        cdir = _sca_dir(run, t['sca']) / 'events'
        cands = _read_csv(cdir / 'candidates.csv')
        if not cands:
            _log(f"sca{t['sca']:02d}: no candidates (run events first?)")
            continue
        offs = {int(r['gid']): (float(r['dxi']), float(r['deta']))
                for r in _read_csv(cdir / 'group_offsets.csv')}
        pos = _positions_for_group(cands, offs.get(t['gid'], (0.0, 0.0)))
        pos.update(_comparison_stars(run, t))
        out = _sca_dir(run, t['sca']) / 'forced'
        done = all((out / f"{m['label']}.json").exists() for m in t['members'])
        if done and not args.overwrite:
            continue
        saved = _sca_dir(run, t['sca']) / 'diffimg'
        if saved.exists() and all((saved / f"{m['label']}.npz").exists() for m in t['members']):
            from_saved(t, cfg, psf, saved, out, 'forced', pos)
        else:
            run_task(t, plan, cfg, reader, psf, out, mode='forced', positions=pos,
                     injections=inj)
    return 0


def _comparison_stars(run, task, flux_range=(100.0, SAT_LEVEL)):
    """The group's isolated, unsaturated reference stars (diff saved them)."""
    p = _sca_dir(run, task['sca']) / 'groups' / f"group_{task['gid']:03d}.json"
    if not p.exists():
        return {}
    st = json.load(open(p)).get('ref_stars') or {}
    if not st:
        return {}
    fl = np.asarray(st['flux'])
    ok = np.asarray(st['iso'], bool) & (fl >= flux_range[0]) & (fl <= flux_range[1])
    return dict(comp_ra=np.asarray(st['ra'])[ok], comp_dec=np.asarray(st['dec'])[ok])


def _positions_for_group(cands, offset):
    """Candidate sky positions moved into a group's own astrometric frame.

    events measured each group's offset (tangent-plane px) against group 0
    and put the candidates in group 0's frame; add the offset back so the
    position lands on the same star in this group's pixels.
    """
    ra = np.array([float(c['ra']) for c in cands])
    dec = np.array([float(c['dec']) for c in cands])
    if offset != (0.0, 0.0) and len(ra):
        ra0, dec0 = float(np.median(ra)), float(np.median(dec))
        xi, eta = _tangent(ra, dec, ra0, dec0)
        ra, dec = _untangent(xi + offset[0], eta + offset[1], ra0, dec0)
    return dict(cand=[c['cand'] for c in cands], ra=ra, dec=dec)


def _saved_group(task, saved, cfg):
    """[(member, ex, r)] rebuilt from diff --save-diff files (+ empirical noise)."""
    items = []
    for m in task['members']:
        z = np.load(saved / f"{m['label']}.npz")
        shape = tuple(int(v) for v in z['shape'])
        valid = np.unpackbits(z['valid'])[:shape[0] * shape[1]].reshape(shape).astype(bool)
        R = z['R'].astype(np.float32)
        gy, gx = np.gradient(R)
        D = z['D'].astype(np.float32)
        sig = z['sig'].astype(np.float32)
        with np.errstate(invalid='ignore', divide='ignore'):
            Sv = (D / sig)[valid]
        ex = dict(D=D, sig=sig, R=R, Rraw=z['Rraw'] if 'Rraw' in z.files else R, gx=gx, gy=gy,
                  valid=valid, par=z['tiles'] if 'tiles' in z.files else np.zeros((1, 1, 4)),
                  s_mad=_robust_std(Sv), n_ref=len(task['members']) - 1)
        info = json.load(open(saved.parent / 'diff' / f"{m['label']}.json"))
        r = dict(wcs=_SavedWCS(saved / f"{m['label']}_wcs.asdf", info['x0'], info['y0']),
                 dq=z['dq'], mjd=float(z['mjd']) if 'mjd' in z.files else info['mjd'],
                 x0=info['x0'], y0=info['y0'])
        items.append((m, ex, r))
    kmap = None
    if cfg.get('empirical_noise', True) and items:
        S = np.stack([np.where(ex['valid'], ex['D'] / ex['sig'], np.nan).astype(np.float16)
                      for _, ex, _ in items])
        kmap = empirical_noise(S)
        if kmap is not None:
            for _, ex, _ in items:
                ex['sig'] = ex['sig'] * kmap
    return items, kmap


def from_saved(task, cfg, psf, saved, out, mode, positions=None):
    """diff (redetect) or forced on the differences diff --save-diff kept."""
    out.mkdir(parents=True, exist_ok=True)
    items, kmap = _saved_group(task, saved, cfg)
    cfg = dict(cfg, save_diff=False)
    ref_stars = None
    for j, (m, ex, r) in enumerate(items):
        info = _finish_exposure(j, m, r, ex, task, None, cfg, psf, out, mode, positions,
                                ex['Rraw'] if (j == 0 and mode == 'diff') else None, kmap,
                                r['x0'], r['y0'], ex['D'].shape, 0, time.perf_counter())
        if j == 0 and mode == 'diff':
            ref_stars = info.pop('_ref_stars', None)
    if mode == 'diff':
        gpath = _sca_dir(plan_run(cfg), task['sca']) / 'groups'
        gpath.mkdir(parents=True, exist_ok=True)
        with open(gpath / f"group_{task['gid']:03d}.json", 'w') as fh:
            json.dump(dict(task=task['task'], gid=task['gid'], sca=task['sca'],
                           labels=[m['label'] for m in task['members']],
                           ref_stars=ref_stars or {}, from_saved=True), fh)


def _save_wcs(wcs, path):
    """gwcs → small ASDF file (pickle for objects ASDF can't write, e.g. tests)."""
    try:
        import asdf
        asdf.AsdfFile({'wcs': wcs}).write_to(path)
    except Exception:
        import pickle
        with open(str(path) + '.pkl', 'wb') as fh:
            pickle.dump(wcs, fh)


class _SavedWCS:
    """The exposure's gwcs saved by diff --save-diff (read on first use)."""

    def __init__(self, path, x0, y0):
        self.path, self.x0, self.y0, self._w = path, x0, y0, None

    def _load(self):
        if self._w is None:
            pkl = Path(str(self.path) + '.pkl')
            if pkl.exists():
                import pickle
                with open(pkl, 'rb') as fh:
                    self._w = CropWCS(pickle.load(fh), self.x0, self.y0)
            else:
                import asdf
                with asdf.open(self.path, lazy_load=False) as af:
                    self._w = CropWCS(af['wcs'], self.x0, self.y0)
        return self._w

    def to_pix(self, ra, dec):
        return self._load().to_pix(ra, dec)

    def to_sky(self, x, y):
        return self._load().to_sky(x, y)


# --------------------------------------------------------------------------
# Events: sky clustering, vetoes, candidates
# --------------------------------------------------------------------------

def _read_csv(path):
    import csv
    if not Path(path).exists():
        return []
    with open(path) as fh:
        return list(csv.DictReader(fh))


def _write_csv(path, rows, cols=None):
    import csv
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if cols is None:
        cols = []
        for r in rows:
            for k in r:
                if k not in cols:
                    cols.append(k)
    with open(path, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction='ignore')
        w.writeheader()
        for r in rows:
            w.writerow({k: _fmt(r.get(k)) for k in cols})


def _fmt(v):
    if isinstance(v, (float, np.floating)):
        return '' if not np.isfinite(v) else f'{float(v):.7g}'
    if isinstance(v, np.integer):
        return int(v)
    return v


def load_detections(run, sca):
    """All detections of one SCA: (dict of arrays, exposure table rows)."""
    ddir = _sca_dir(run, sca) / 'diff'
    infos = sorted((json.load(open(p)) for p in ddir.glob('*.json')),
                   key=lambda r: (r['mjd'], r['label']))
    cols = {k: [] for k in DET_COLS + ('exp', 'gid', 'mjd', 'obs')}
    for k, info in enumerate(infos):
        z = np.load(ddir / f"{info['label']}.npz")
        n = z['x'].size
        for c in DET_COLS:
            cols[c].append(z[c])
        cols['exp'].append(np.full(n, k))
        cols['gid'].append(np.full(n, info['gid']))
        cols['mjd'].append(np.full(n, info['mjd']))
        cols['obs'].append(np.full(n, info['observation'] if info['observation'] is not None else -1))
    det = {k: (np.concatenate(v) if v else np.zeros(0)) for k, v in cols.items()}
    return det, infos


def _tangent(ra, dec, ra0, dec0):
    """Local plane in native pixels (0.11"), xi east, eta north."""
    c = math.cos(math.radians(dec0))
    dra = (np.asarray(ra) - ra0 + 180.0) % 360.0 - 180.0
    return (dra * c * 3600.0 / PIXEL_SCALE, (np.asarray(dec) - dec0) * 3600.0 / PIXEL_SCALE)


def _untangent(xi, eta, ra0, dec0):
    c = math.cos(math.radians(dec0))
    return (ra0 + np.asarray(xi) * PIXEL_SCALE / 3600.0 / c,
            dec0 + np.asarray(eta) * PIXEL_SCALE / 3600.0)


def _components(points, radius):
    """Friends-of-friends labels for (n, 2) points."""
    n = len(points)
    if n == 0:
        return np.zeros(0, int)
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    from scipy.spatial import cKDTree
    pairs = cKDTree(points).query_pairs(radius, output_type='ndarray')
    g = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(n, n)) \
        if len(pairs) else coo_matrix((n, n))
    return connected_components(g, directed=False)[1]


def group_offsets(run, sca, ra0, dec0, *, match_px=2.0, min_match=10):
    """Offset (px, tangent plane) of each group's reference stars vs group 0's."""
    gdir = _sca_dir(run, sca) / 'groups'
    groups = {}
    for p in sorted(gdir.glob('group_*.json')):
        g = json.load(open(p))
        groups[int(g['gid'])] = g['ref_stars']
    rows = []
    if not groups:
        return rows
    from scipy.spatial import cKDTree
    g0 = min(groups)
    ref = groups[g0]
    if not ref:
        return [dict(gid=g, dxi=0.0, deta=0.0, n_match=0, rms=np.nan, ok=0) for g in groups]
    iso0 = np.asarray(ref['iso'], bool)
    p0 = np.column_stack(_tangent(np.asarray(ref['ra'])[iso0], np.asarray(ref['dec'])[iso0],
                                  ra0, dec0))
    tree = cKDTree(p0) if len(p0) else None
    for gid, st in sorted(groups.items()):
        row = dict(gid=gid, dxi=0.0, deta=0.0, n_match=0, rms=np.nan, ok=0)
        if st and tree is not None:
            iso = np.asarray(st['iso'], bool)
            p = np.column_stack(_tangent(np.asarray(st['ra'])[iso], np.asarray(st['dec'])[iso],
                                         ra0, dec0))
            if len(p):
                d, k = tree.query(p, distance_upper_bound=match_px)
                ok = np.isfinite(d)
                if ok.sum() >= min_match:
                    dd = p[ok] - p0[k[ok]]
                    off = np.median(dd, axis=0)
                    row.update(dxi=float(off[0]), deta=float(off[1]), n_match=int(ok.sum()),
                               rms=float(np.sqrt(np.mean(np.sum((dd - off) ** 2, axis=1)))),
                               ok=1)
                else:
                    row['n_match'] = int(ok.sum())
        rows.append(row)
    return rows


def find_events(det, infos, *, offsets=None, ra0=None, dec0=None, radius=1.5, min_det=3,
                window_h=2.0, min_positions=2, min_sig_fit=2.0, pix_radius=0.75,
                bad_exposure_z=5.0, sat_level=SAT_LEVEL, zones=None, dipole_frac=0.6):
    """Cluster detections on the sky and pick candidates. Pure function.

    Returns (candidates list of dicts, per-detection dict of flags/labels,
    bad_pixels list, exposure rows with bad flag).
    """
    n = det['x'].size
    if ra0 is None:
        ra0, dec0 = float(np.nanmedian(det['ra'])), float(np.nanmedian(det['dec']))
    xi, eta = _tangent(det['ra'], det['dec'], ra0, dec0)
    if offsets:
        shift = np.array([offsets.get(int(g), (0.0, 0.0)) for g in det['gid']]).reshape(-1, 2)
        xi = xi - shift[:, 0]
        eta = eta - shift[:, 1]
    # bad exposures: outlier peak counts or noise model
    npk = np.array([i.get('n_det', 0) for i in infos], float)
    smad = np.array([i.get('s_mad', 1.0) for i in infos], float)
    med = np.median(npk) if npk.size else 0
    sd = _robust_std(npk) if npk.size > 2 else 0
    sd = max(sd, math.sqrt(max(med, 1)))
    bad_exp = (npk - med) / sd > bad_exposure_z
    bad_exp |= ~(np.abs(smad - 1) < 0.5)
    exp_rows = []
    for k, i in enumerate(infos):
        exp_rows.append(dict(exp=k, label=i['label'], gid=i['gid'], mjd=i['mjd'],
                             observation=i.get('observation'), n_det=int(npk[k]),
                             n_pos=i.get('n_pos'), n_neg=i.get('n_neg'), s_mad=smad[k],
                             mf_scale=i.get('mf_scale'), bad=int(bad_exp[k])))
    flags = dict(bad_exp=bad_exp[det['exp'].astype(int)] if n else np.zeros(0, bool))
    with np.errstate(invalid='ignore'):
        strong = (np.abs(det['sig_fit']) >= min_sig_fit) & np.isfinite(det['ra'])
    use = strong & ~flags['bad_exp']
    # pixel-fixed: detector-pixel clusters whose detections sit at >= 2 sky
    # positions (>= 2 detections each) or >= 3 sky positions
    bad_pix = np.zeros(n, bool)
    bad_pixels = []
    idx = np.flatnonzero(use)
    if idx.size:
        plab = _components(np.column_stack([det['x'][idx], det['y'][idx]]), pix_radius)
        order = np.argsort(plab)
        bounds = np.flatnonzero(np.diff(plab[order])) + 1
        for grp in np.split(order, bounds):
            if grp.size < 3:
                continue
            ii = idx[grp]
            slab = _components(np.column_stack([xi[ii], eta[ii]]), 2 * radius)
            counts = np.bincount(slab)
            if (counts >= 2).sum() >= 2 or counts.size >= 3:
                bad_pix[ii] = True
                bad_pixels.append(dict(x=float(np.mean(det['x'][ii])),
                                       y=float(np.mean(det['y'][ii])),
                                       n_det=int(ii.size), n_sky=int(counts.size),
                                       n_exp=int(np.unique(det['exp'][ii]).size)))
    flags['bad_pixel'] = bad_pix
    use &= ~bad_pix
    # sky clusters
    idx = np.flatnonzero(use)
    clab = np.full(n, -1)
    if idx.size:
        clab[idx] = _components(np.column_stack([xi[idx], eta[idx]]), radius)
    flags['cluster'] = clab
    zone_list = zones or []
    cands = []
    win = window_h / 24.0
    if idx.size:
        order = idx[np.argsort(clab[idx], kind='stable')]
        bounds = np.flatnonzero(np.diff(clab[order])) + 1
        for grp in np.split(order, bounds):
            if grp.size < min_det:
                continue
            best_any = None
            for sign in (-1, 1):
                ii = grp[np.sign(det['sig'][grp]) == sign]
                if ii.size < min_det:
                    continue
                ii = ii[np.argsort(det['mjd'][ii], kind='stable')]
                t = det['mjd'][ii]
                best = None
                for a in range(ii.size):
                    b = np.searchsorted(t, t[a] + win, side='right')
                    w = ii[a:b]
                    if w.size < min_det:
                        continue
                    npos = np.unique(_components(np.column_stack([det['x'][w], det['y'][w]]),
                                                 0.5)).size
                    if npos < min_positions:
                        continue
                    score = (w.size, float(np.abs(det['sig_fit'][w]).sum()))
                    if best is None or score > best[0]:
                        best = (score, w, npos)
                if best is None:
                    continue
                if best_any is None or best[0] > best_any[1][0]:
                    best_any = (sign, best)
            if best_any is None:
                continue
            sign, (score, w, npos) = best_any
            wt = np.abs(det['sig_fit'][w])
            cxi = float((xi[w] * wt).sum() / wt.sum())
            ceta = float((eta[w] * wt).sum() / wt.sum())
            other = grp[np.sign(det['sig'][grp]) == -sign]
            ra_c, dec_c = _untangent(cxi, ceta, ra0, dec0)
            obs = sorted(set(int(o) for o in det['obs'][w]))
            with np.errstate(invalid='ignore', divide='ignore'):
                frac = det['df'][w] / det['f_ref'][w]
            near = bool(np.any(det['ref_max'][w] > sat_level))
            dip = np.mean(det['opp_sig'][w] > dipole_frac * np.abs(det['sig'][w]))
            zone = ''
            for z in zone_list:
                zxi, zeta = _tangent(z['ra'], z['dec'], ra0, dec0)
                if math.hypot(cxi - zxi, ceta - zeta) <= z['radius_arcsec'] / PIXEL_SCALE:
                    zone = z.get('name', 'zone')
                    break
            cands.append(dict(
                ra=float(ra_c), dec=float(dec_c), xi=cxi, eta=ceta,
                x=float(np.median(det['x'][w])), y=float(np.median(det['y'][w])),
                sign=int(sign), kind='dip' if sign < 0 else 'brightening',
                n_det=int(w.size), n_cluster=int(grp.size), n_other_sign=int(other.size),
                n_positions=int(npos), n_groups=int(np.unique(det['gid'][w]).size),
                n_obs=len(obs), observations=' '.join(map(str, obs)),
                t_first=float(det['mjd'][w].min()), t_last=float(det['mjd'][w].max()),
                max_sig=float(np.max(np.abs(det['sig'][w]))),
                sum_sig_fit=float(np.abs(det['sig_fit'][w]).sum()),
                med_df=float(np.median(det['df'][w])), med_frac=float(np.nanmedian(frac)),
                f_ref=float(np.nanmedian(det['f_ref'][w])),
                spread_px=float(np.sqrt(np.mean((xi[w] - cxi) ** 2 + (eta[w] - ceta) ** 2))),
                near_bright=int(near), dipole_frac=float(dip), one_observation=int(len(obs) == 1),
                both_signs=int(other.size >= min_det), zone=zone))
    cands.sort(key=lambda c: -c['sum_sig_fit'])
    return cands, flags, bad_pixels, exp_rows


def load_zones(path):
    if not path:
        return []
    out = []
    for r in _read_csv(path):
        out.append(dict(ra=float(r['ra']), dec=float(r['dec']),
                        radius_arcsec=float(r.get('radius_arcsec') or r.get('radius') or 5),
                        name=r.get('name', 'zone')))
    return out


def cmd_events(args):
    run = Path(args.run)
    plan = load_plan(run)
    scas = sorted(set(g['sca'] for g in plan['groups']))
    if args.sca:
        scas = [s for s in scas if s in set(int(v) for v in str(args.sca).split(','))]
    zones = load_zones(args.zones)
    inj = load_injections(run)
    for sca in scas:
        det, infos = load_detections(run, sca)
        if not infos:
            _log(f'sca{sca:02d}: no diff outputs')
            continue
        ra0 = float(np.median([i['ra_c'] for i in infos]))
        dec0 = float(np.median([i['dec_c'] for i in infos]))
        offs = group_offsets(run, sca, ra0, dec0)
        off_map = {r['gid']: (r['dxi'], r['deta']) for r in offs if r['ok']}
        cands, flags, bad_pixels, exp_rows = find_events(
            det, infos, offsets=off_map, ra0=ra0, dec0=dec0, radius=args.radius,
            min_det=args.min_det, window_h=args.window, min_positions=args.min_positions,
            min_sig_fit=args.min_sig_fit, bad_exposure_z=args.bad_exposure_z,
            sat_level=args.sat_level, zones=zones)
        for k, c in enumerate(cands):
            c['cand'] = f's{sca:02d}_c{k:05d}'
            c['sca'] = sca
        edir = _sca_dir(run, sca) / 'events'
        cols = ['cand', 'sca', 'ra', 'dec', 'x', 'y', 'kind', 'sign', 'n_det', 'n_positions',
                'n_groups', 'n_obs', 'observations', 't_first', 't_last', 'max_sig',
                'sum_sig_fit', 'med_df', 'med_frac', 'f_ref', 'spread_px', 'n_cluster',
                'n_other_sign', 'both_signs', 'near_bright', 'dipole_frac', 'one_observation',
                'zone', 'xi', 'eta']
        _write_csv(edir / 'candidates.csv', cands, cols)
        _write_csv(edir / 'group_offsets.csv', offs,
                   ['gid', 'dxi', 'deta', 'n_match', 'rms', 'ok'])
        _write_csv(edir / 'exposures.csv', exp_rows)
        _write_csv(edir / 'bad_pixels.csv', bad_pixels, ['x', 'y', 'n_det', 'n_sky', 'n_exp'])
        drows = []
        for i in range(det['x'].size):
            drows.append(dict(exp=int(det['exp'][i]), gid=int(det['gid'][i]),
                              mjd=det['mjd'][i], x=det['x'][i], y=det['y'][i],
                              ra=det['ra'][i], dec=det['dec'][i], sig=det['sig'][i],
                              sig_fit=det['sig_fit'][i], df=det['df'][i], f_ref=det['f_ref'][i],
                              cluster=int(flags['cluster'][i]),
                              bad_pixel=int(flags['bad_pixel'][i]),
                              bad_exp=int(flags['bad_exp'][i])))
        _write_csv(edir / 'detections.csv', drows)
        summ = dict(sca=sca, n_exposures=len(infos), n_detections=int(det['x'].size),
                    n_bad_exposures=int(sum(r['bad'] for r in exp_rows)),
                    n_bad_pixels=len(bad_pixels), n_candidates=len(cands),
                    n_dip=sum(c['sign'] < 0 for c in cands),
                    n_brightening=sum(c['sign'] > 0 for c in cands),
                    n_clean=sum(1 for c in cands if not (c['near_bright'] or c['zone']
                                                         or c['dipole_frac'] > 0.5)),
                    group_offset_max_px=max([math.hypot(r['dxi'], r['deta']) for r in offs]
                                            or [0.0]),
                    settings=dict(radius=args.radius, min_det=args.min_det, window_h=args.window,
                                  min_positions=args.min_positions, min_sig_fit=args.min_sig_fit))
        if inj:
            rec = injection_recovery([r for r in inj if r['sca'] == sca], cands, ra0, dec0,
                                     radius=max(args.radius, 1.5))
            _write_csv(edir / 'injection_recovery.csv', rec)
            summ['injection'] = _recovery_summary(rec)
        with open(edir / 'summary.json', 'w') as fh:
            json.dump(summ, fh, indent=1, default=float)
        _log(f"sca{sca:02d}: {summ['n_detections']} detections in {len(infos)} exposures, "
             f"{summ['n_bad_exposures']} bad exposures, {len(bad_pixels)} bad pixels, "
             f"{len(cands)} candidates ({summ['n_dip']} dips, {summ['n_brightening']} "
             f"brightenings, {summ['n_clean']} without flags)")
        if inj:
            _log(f"sca{sca:02d} injections: {summ['injection']}")
    return 0


# --------------------------------------------------------------------------
# Injections
# --------------------------------------------------------------------------

def load_injections(run):
    rows = _read_csv(Path(run) / 'inject.csv')
    out = []
    for r in rows:
        out.append(dict(id=r['id'], sca=int(r['sca']), ra=float(r['ra']), dec=float(r['dec']),
                        flux=float(r['flux']), depth=float(r['depth']), dur_h=float(r['dur_h']),
                        t0=float(r['t0']), sign=int(r['sign'])))
    return out


def plan_injections(stars, t_range, *, n=200, depths=(0.005, 0.01, 0.02, 0.05),
                    durations=(0.25, 1.0, 4.0), signs=(-1, 1), flux_range=(200, 5000),
                    min_sep_px=12.0, seed=0):
    """Injection list: events on isolated reference stars, spread over the run."""
    rng = np.random.default_rng(seed)
    ok = [s for s in stars if s['iso'] and flux_range[0] <= s['flux'] <= flux_range[1]]
    rng.shuffle(ok)
    chosen = []
    from scipy.spatial import cKDTree
    pts = []
    for s in ok:
        p = (s['xi'], s['eta'])
        if pts and cKDTree(pts).query(p)[0] < min_sep_px:
            continue
        pts.append(p)
        chosen.append(s)
        if len(chosen) >= n:
            break
    combos = [(d, t, g) for d in depths for t in durations for g in signs]
    out = []
    t_lo, t_hi = t_range
    for k, s in enumerate(chosen):
        d, dur, sign = combos[k % len(combos)]
        span = max((t_hi - t_lo) - dur / 24.0, 0.0)
        t0 = t_lo + rng.uniform(0, span)
        out.append(dict(id=f"inj{k:04d}", sca=s['sca'], ra=s['ra'], dec=s['dec'], flux=s['flux'],
                        depth=d, dur_h=dur, t0=t0, sign=sign))
    return out


def injection_recovery(inj, cands, ra0, dec0, radius=1.5):
    rows = []
    cxi = np.array([c['xi'] for c in cands]) if cands else np.zeros(0)
    ceta = np.array([c['eta'] for c in cands]) if cands else np.zeros(0)
    for r in inj:
        xi, eta = _tangent(r['ra'], r['dec'], ra0, dec0)
        hit = None
        for k in np.flatnonzero(np.hypot(cxi - xi, ceta - eta) <= radius):
            c = cands[k]
            t1 = r['t0'] + r['dur_h'] / 24.0
            if c['sign'] == r['sign'] and c['t_last'] >= r['t0'] - 0.02 and c['t_first'] <= t1 + 0.02:
                hit = c
                break
        rows.append(dict(r, recovered=int(hit is not None),
                         cand=hit['cand'] if hit else '', n_det=hit['n_det'] if hit else 0,
                         med_frac=hit['med_frac'] if hit else np.nan))
    return rows


def _recovery_summary(rec):
    out = {}
    for r in rec:
        k = f"{r['depth']:g}x{r['dur_h']:g}h"
        a = out.setdefault(k, [0, 0])
        a[0] += r['recovered']
        a[1] += 1
    return {k: f'{v[0]}/{v[1]}' for k, v in sorted(out.items())}


def cmd_inject_plan(args):
    src, dst = Path(args.run), Path(args.new_run)
    plan = load_plan(src)
    dst.mkdir(parents=True, exist_ok=True)
    stars = []
    for sca in sorted(set(g['sca'] for g in plan['groups'])):
        gdir = _sca_dir(src, sca) / 'groups'
        files = sorted(gdir.glob('group_*.json'))
        if not files:
            continue
        st = json.load(open(files[0]))['ref_stars']
        if not st:
            continue
        ra0, dec0 = float(np.median(st['ra'])), float(np.median(st['dec']))
        xi, eta = _tangent(st['ra'], st['dec'], ra0, dec0)
        for k in range(len(st['ra'])):
            stars.append(dict(sca=sca, ra=st['ra'][k], dec=st['dec'][k], flux=st['flux'][k],
                              iso=st['iso'][k], xi=xi[k] + 1e5 * sca, eta=eta[k]))
    mjds = [m['mjd'] for g in plan['groups'] for m in g['members'] if m.get('mjd')]
    inj = plan_injections(stars, (min(mjds), max(mjds)), n=args.n,
                          depths=tuple(float(v) for v in args.depths.split(',')),
                          durations=tuple(float(v) for v in args.durations.split(',')),
                          flux_range=(args.flux_min, args.flux_max), seed=args.seed)
    _write_csv(dst / 'inject.csv', inj,
               ['id', 'sca', 'ra', 'dec', 'flux', 'depth', 'dur_h', 't0', 'sign'])
    with open(dst / 'plan.json', 'w') as fh:
        json.dump(plan, fh, indent=1)
    _log(f'{len(inj)} injections → {dst / "inject.csv"}; plan copied. Next: roman-dia diff {dst}')
    return 0


# --------------------------------------------------------------------------
# Report
# --------------------------------------------------------------------------

DITHER_ALIASES_H = ((0.38, 0.45), (0.70, 0.95))


def load_forced(run, sca):
    fdir = _sca_dir(run, sca) / 'forced'
    infos = sorted((json.load(open(p)) for p in fdir.glob('*.json')),
                   key=lambda r: (r['mjd'], r['label']))
    data = []
    for k, info in enumerate(infos):
        z = np.load(fdir / f"{info['label']}.npz")
        data.append((info, {c: z[c] for c in z.files}))
    return data


def light_curves(forced):
    """{cand: dict of arrays over exposures (time order)} from load_forced output."""
    lcs = {}
    for k, (info, z) in enumerate(forced):
        for i, c in enumerate(z['cand']):
            lc = lcs.setdefault(str(c), {key: [] for key in
                                         ('mjd', 'df', 'df_raw', 'zp', 'df_err', 'sig_fit',
                                          'f_ref', 'x', 'y', 'gid', 'obs', 'nbad', 'dq', 'exp',
                                          'label')})
            lc['mjd'].append(info['mjd'])
            for key in ('df_err', 'sig_fit', 'f_ref', 'x', 'y', 'nbad', 'dq'):
                lc[key].append(z[key][i])
            zp = float(z['zp'][i]) if 'zp' in z else float('nan')
            lc['df_raw'].append(z['df'][i])
            lc['zp'].append(zp)
            lc['df'].append(z['df'][i] - (zp * z['f_ref'][i] if np.isfinite(zp) else 0.0))
            lc['gid'].append(info['gid'])
            lc['obs'].append(info.get('observation') or -1)
            lc['exp'].append(k)
            lc['label'].append(info['label'])
    return {c: {k: np.asarray(v) for k, v in lc.items()} for c, lc in lcs.items()}


def classify(lc, cand, *, sig_thresh=3.0):
    """Summary numbers + class for one candidate's forced light curve."""
    t = lc['mjd']
    df, err = lc['df'], lc['df_err']
    good = np.isfinite(df) & np.isfinite(err) & (err > 0)
    out = dict(n_exp=int(good.sum()))
    if good.sum() < 10:
        out.update(cls='too_few')
        return out
    t, df, err, s = t[good], df[good], err[good], (df / err)[good]
    f_ref = float(np.nanmedian(lc['f_ref'][good]))
    out['f_ref'] = f_ref
    out['chi2r'] = float(np.mean(s ** 2))
    out['n_sig_neg'] = int((s < -sig_thresh).sum())
    out['n_sig_pos'] = int((s > sig_thresh).sum())
    # event span: running median of significance (5 exposures in time) beyond 2
    k = 5
    pad = np.pad(s, (k // 2, k // 2), mode='edge')
    run_med = np.median(np.lib.stride_tricks.sliding_window_view(pad, k), axis=1)
    sign = int(cand.get('sign', -1))
    on = (sign * run_med) > 2
    dur = 0.0
    depth = np.nan
    if on.any():
        peak = int(np.argmax(sign * run_med))
        a = b = peak
        while a > 0 and on[a - 1]:
            a -= 1
        while b < on.size - 1 and on[b + 1]:
            b += 1
        dur = float((t[b] - t[a]) * 24.0)
        inside = df[a:b + 1][(sign * s[a:b + 1]) > 2]
        depth = float(np.median(inside if inside.size else df[a:b + 1]))
        out['t_start'] = float(t[a])
        out['t_end'] = float(t[b])
    out['duration_h'] = dur
    out['depth_dn'] = depth
    out['depth_frac'] = depth / f_ref if f_ref and np.isfinite(f_ref) and f_ref > 0 else np.nan
    # periodicity on the candidate only
    period = power = fap = np.nan
    try:
        from astropy.timeseries import LombScargle
        th = (t - t[0]) * 24.0
        if th[-1] > 1.0:
            ls = LombScargle(th, df, err)
            freq, pw = ls.autopower(minimum_frequency=1 / 8.75, maximum_frequency=1 / 0.25,
                                    samples_per_peak=10)
            i = int(np.argmax(pw))
            period, power = float(1 / freq[i]), float(pw[i])
            fap = float(ls.false_alarm_probability(pw[i]))
    except Exception:
        pass
    out.update(ls_period_h=period, ls_power=power, ls_fap=fap)
    alias = any(lo <= period <= hi for lo, hi in DITHER_ALIASES_H) if np.isfinite(period) else False
    out['ls_alias'] = int(alias)
    # per-dither-position dependence: scatter of group medians vs within-group
    gids = lc['gid'][good]
    meds = [np.median(s[gids == g]) for g in np.unique(gids) if (gids == g).sum() >= 3]
    out['group_med_sig_rms'] = float(np.std(meds)) if len(meds) > 2 else np.nan
    if out['n_sig_neg'] >= 3 and out['n_sig_pos'] >= 3:
        cls = 'variable'
    elif sign < 0:
        cls = 'dip'
    else:
        cls = 'brightening'
    if np.isfinite(power) and power > 0.3 and fap < 1e-4 and not alias:
        cls = 'periodic'
    out['cls'] = cls
    return out


def attribute(cands, catalog=None, gaia=None, max_px=3.0):
    """Nearest catalogue / Gaia source to each candidate's centroid of change."""
    for c in cands:
        for name, cat in (('cat', catalog), ('gaia', gaia)):
            if cat is None or not len(cat['ra']):
                continue
            ra0, dec0 = c['ra'], c['dec']
            xi, eta = _tangent(cat['ra'], cat['dec'], ra0, dec0)
            d = np.hypot(xi, eta)
            k = int(np.argmin(d))
            if d[k] <= max_px:
                c[f'{name}_id'] = cat['id'][k]
                c[f'{name}_sep_px'] = float(d[k])
                if 'mag' in cat:
                    c[f'{name}_mag'] = cat['mag'][k]
                c[f'{name}_offset_flag'] = int(d[k] > 0.5)
            else:
                c[f'{name}_id'] = ''
                c[f'{name}_offset_flag'] = 1
    return cands


def read_catalog(path):
    rows = _read_csv(path)
    if not rows:
        return None
    keys = {k.lower(): k for k in rows[0]}
    ra_k = keys.get('ra') or keys.get('ra_deg') or keys.get('ra_icrs')
    de_k = keys.get('dec') or keys.get('dec_deg') or keys.get('de_icrs')
    if not ra_k or not de_k:
        raise ValueError(f'{path}: needs ra and dec columns')
    id_k = next((keys[k] for k in ('id', 'source_id', 'roman_source_id', 'name') if k in keys), None)
    mag_k = next((keys[k] for k in ('mag', 'mag_ab', 'flux') if k in keys), None)
    out = dict(ra=np.array([float(r[ra_k]) for r in rows]),
               dec=np.array([float(r[de_k]) for r in rows]),
               id=[r[id_k] if id_k else str(i) for i, r in enumerate(rows)])
    if mag_k:
        out['mag'] = [r[mag_k] for r in rows]
    return out


def plot_candidate(path, cand, lc, forced_stamps, info):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    t0 = lc['mjd'].min()
    th = (lc['mjd'] - t0) * 24
    good = np.isfinite(lc['df']) & np.isfinite(lc['df_err'])
    fr = info.get('f_ref') or np.nanmedian(lc['f_ref'])
    y = lc['df'] / fr if fr and fr > 0 else lc['df']
    ye = lc['df_err'] / fr if fr and fr > 0 else lc['df_err']
    fig = plt.figure(figsize=(12, 8.5))
    gs = fig.add_gridspec(3, 2, height_ratios=[1.3, 1, 1.1], width_ratios=[3, 1])
    ax = fig.add_subplot(gs[0, :])
    cmap = plt.get_cmap('tab20')
    gids = lc['gid']
    ax.errorbar(th[good], y[good], ye[good], fmt='none', ecolor='0.8', lw=0.5, zorder=1)
    ax.scatter(th[good], y[good], c=[cmap(int(g) % 20) for g in gids[good]], s=10, zorder=2)
    ax.axhline(0, color='k', lw=0.5)
    ts, te = (cand['t_first'] - t0) * 24, (cand['t_last'] - t0) * 24
    ax.axvspan(ts, te, color='orange', alpha=0.2, label='detected window')
    if np.isfinite(info.get('t_start', np.nan)):
        ax.axvspan((info['t_start'] - t0) * 24, (info['t_end'] - t0) * 24, color='red',
                   alpha=0.1, label='event span (forced)')
    ax.set_xlabel(f'hours since MJD {t0:.4f}')
    ax.set_ylabel('change / reference flux' if fr and fr > 0 else 'change (DN/s)')
    ax.legend(loc='best', fontsize=8)
    ax.set_title(f"{cand['cand']}  {cand['kind']} → {info.get('cls')}  RA {cand['ra']:.6f} "
                 f"Dec {cand['dec']:.6f}  F_ref {fr:.0f} DN/s  n_det {cand['n_det']} "
                 f"positions {cand['n_positions']}  depth {info.get('depth_frac', np.nan):.3g}  "
                 f"dur {info.get('duration_h', 0):.2f} h", fontsize=9)
    # change vs dither position (detector pixel offset from the median)
    ax2 = fig.add_subplot(gs[1, 0])
    dx = lc['x'] - np.nanmedian(lc['x'])
    dy = lc['y'] - np.nanmedian(lc['y'])
    sc = ax2.scatter(dx[good], dy[good], c=(lc['df'] / lc['df_err'])[good], cmap='coolwarm',
                     vmin=-5, vmax=5, s=14)
    fig.colorbar(sc, ax=ax2, label='change / error')
    ax2.set_xlabel('detector x offset (px)')
    ax2.set_ylabel('detector y offset (px)')
    ax2.set_title('change at each dither position (a detector artefact is tied to one)',
                  fontsize=8)
    ax3 = fig.add_subplot(gs[1, 1])
    phase = lc['x'] - np.round(lc['x'])
    ax3.scatter(phase[good], y[good], s=5, c='0.3')
    ax3.set_xlabel('pixel phase x')
    ax3.set_title('change vs pixel phase', fontsize=8)
    # stamps in time order around the event
    if forced_stamps is not None and len(forced_stamps):
        sel = np.flatnonzero((lc['mjd'] >= cand['t_first'] - 0.05) &
                             (lc['mjd'] <= cand['t_last'] + 0.05))
        if sel.size > 16:
            sel = sel[np.linspace(0, sel.size - 1, 16).astype(int)]
        nst = max(sel.size, 1)
        sub = gs[2, :].subgridspec(1, max(nst, 8))
        for i, k in enumerate(sel):
            a = fig.add_subplot(sub[0, i])
            a.imshow(np.asarray(forced_stamps[k], float), origin='lower', cmap='coolwarm',
                     vmin=-5, vmax=5)
            a.set_xticks([])
            a.set_yticks([])
            a.set_title(f"{th[k]:.2f}h g{gids[k]}", fontsize=6)
        fig.text(0.01, 0.02, 'S = difference / noise at the candidate, time order (colour ±5σ); '
                 'g = pointing group', fontsize=7)
    fig.tight_layout()
    fig.savefig(path, dpi=90)
    plt.close(fig)


def cmd_report(args):
    run = Path(args.run)
    plan = load_plan(run)
    scas = sorted(set(g['sca'] for g in plan['groups']))
    if args.sca:
        scas = [s for s in scas if s in set(int(v) for v in str(args.sca).split(','))]
    catalog = read_catalog(args.catalog) if args.catalog else None
    all_rows = []
    for sca in scas:
        edir = _sca_dir(run, sca) / 'events'
        cands = _read_csv(edir / 'candidates.csv')
        for c in cands:
            for k in ('ra', 'dec', 't_first', 't_last', 'med_frac', 'f_ref', 'sum_sig_fit'):
                c[k] = float(c[k]) if c[k] != '' else np.nan
            for k in ('sign', 'n_det', 'n_positions', 'near_bright', 'one_observation'):
                c[k] = int(float(c[k]))
        forced = load_forced(run, sca)
        if not forced:
            _log(f'sca{sca:02d}: no forced outputs (run forced first); '
                 'reporting detections only')
        lcs = light_curves(forced) if forced else {}
        stamps = {}
        for k, (info, z) in enumerate(forced):
            if 'stamp_s' in z:
                for i, c in enumerate(z['cand']):
                    stamps.setdefault(str(c), []).append(z['stamp_s'][i])
        gaia = None
        if args.gaia and cands:
            gaia = _gaia_for(cands)
        attribute(cands, catalog, gaia)
        figdir = run / 'report' / f'sca{sca:02d}'
        figdir.mkdir(parents=True, exist_ok=True)
        for c in cands:
            lc = lcs.get(c['cand'])
            info = classify(lc, c) if lc is not None else dict(cls='no_lc')
            c.update({f'lc_{k}' if k in ('n_exp',) else k: v for k, v in info.items()})
            if lc is not None and len(lc['mjd']) and not args.no_plots:
                plot_candidate(figdir / f"{c['cand']}.png", c, lc,
                               np.asarray(stamps.get(c['cand'], [])), info)
            all_rows.append(c)
        _write_csv(figdir / 'candidates_report.csv', cands)
        _write_lightcurves(figdir / 'lightcurves.csv', lcs)
        _log(f'sca{sca:02d}: {len(cands)} candidates reported → {figdir}')
    _write_csv(run / 'report' / 'candidates_all.csv', all_rows)
    _log(f"{len(all_rows)} candidates over {len(scas)} SCA(s) → {run / 'report' / 'candidates_all.csv'}")
    return 0


def _write_lightcurves(path, lcs):
    rows = []
    for c, lc in lcs.items():
        for i in range(lc['mjd'].size):
            rows.append(dict(cand=c, label=lc['label'][i], mjd=lc['mjd'][i], gid=int(lc['gid'][i]),
                             observation=int(lc['obs'][i]), x=lc['x'][i], y=lc['y'][i],
                             df=lc['df'][i], df_raw=lc['df_raw'][i], zp=lc['zp'][i],
                             df_err=lc['df_err'][i], f_ref=lc['f_ref'][i],
                             nbad=int(lc['nbad'][i]), dq=int(lc['dq'][i])))
    _write_csv(path, rows)


def _gaia_for(cands):
    try:
        import roman_phot
        ra = np.array([c['ra'] for c in cands])
        dec = np.array([c['dec'] for c in cands])
        ra0, dec0 = float(np.median(ra)), float(np.median(dec))
        r = float(np.max(np.hypot((ra - ra0) * math.cos(math.radians(dec0)), dec - dec0))) + 0.002
        t = roman_phot.query_gaia_region(ra0, dec0, r)
        return dict(ra=np.asarray(t['ra'], float), dec=np.asarray(t['dec'], float),
                    id=[str(v) for v in t['source_id']],
                    mag=[float(v) for v in t['phot_g_mean_mag']])
    except Exception as e:
        _log(f'Gaia query failed ({type(e).__name__}: {e}); no Gaia match')
        return None


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------

def cmd_plan(args):
    import roman_mast
    run = Path(args.run)
    run.mkdir(parents=True, exist_ok=True)
    from roman_mast import parse_int_spec
    scas = parse_int_spec(args.scas) if args.scas else None
    if scas is None and args.detector:
        scas = [int(str(args.detector).lower().replace('wfi', ''))]
    if scas is None:
        raise SystemExit('--scas or --detector is required')
    if len(scas) == 1 and not args.detector:
        args.detector = f'WFI{scas[0]:02d}'
    if not args.product_type and not args.l2_dir:
        args.product_type = 'l2'
    res = roman_mast.list_data_from_args(args)
    rows = exposure_rows(res.exposures, scas)
    if args.max_exposures:
        rows = sorted(rows, key=lambda r: r['mjd'])[:args.max_exposures]
    box = [int(v) for v in args.box] if args.box else None
    query = {k: getattr(args, k) for k in ('program', 'visit_id', 'exclude_visit_id',
                                           'optical_element', 'observation', 'detector')}
    plan = make_plan(rows, scas, by=args.group_by, tol_arcsec=args.pointing_tol,
                     min_members=args.min_members, box=box, l2_dir=args.l2_dir, query=query)
    if args.max_groups:
        keep = []
        for sca in scas:
            gs = [g for g in plan['groups'] if g['sca'] == sca]
            if len(gs) > args.max_groups:
                pick = np.linspace(0, len(gs) - 1, args.max_groups).round().astype(int)
                gs = [gs[i] for i in sorted(set(pick))]
            keep += gs
        for i, g in enumerate(keep):
            g['task'] = i
        plan['groups'] = keep
    with open(run / 'plan.json', 'w') as fh:
        json.dump(plan, fh, indent=1, default=str)
    sizes = [g['n'] for g in plan['groups']]
    _log(f"{len(rows)} SCA files → {len(plan['groups'])} pointing groups on SCA(s) "
         f"{','.join(map(str, scas))} (members {min(sizes) if sizes else 0}–"
         f"{max(sizes) if sizes else 0}; {plan['n_dropped']} files in groups < "
         f"{args.min_members} dropped) → {run / 'plan.json'}")
    _log(f"next: roman-dia diff {run}  (or sbatch --array=0-{len(plan['groups']) - 1} "
         f"slurm/run_tool.sbatch roman-dia diff {run} --slurm-array)")
    return 0


def _add_task_args(p):
    p.add_argument('--task', type=int, default=None, help='This task (0-based) of --ntasks.')
    p.add_argument('--ntasks', type=int, default=None)
    p.add_argument('--slurm-array', action='store_true',
                   help='--task/--ntasks from SLURM_ARRAY_TASK_ID/_COUNT.')
    p.add_argument('--sca', default=None, help='Only these SCAs (comma-separated).')
    p.add_argument('--groups', default=None, help='Only these pointing groups (gid, comma-separated).')
    p.add_argument('--workers', type=int, default=3, help='Download threads (default 3).')
    p.add_argument('--overwrite', action='store_true', help='Redo finished tasks.')


def _add_diff_args(p):
    p.add_argument('--nsigma', type=float, default=4.0,
                   help='Matched-filter peak threshold, both signs (default 4).')
    p.add_argument('--max-peaks', type=int, default=20000,
                   help='Keep at most this many peaks per exposure (most significant).')
    p.add_argument('--sat-level', type=float, default=SAT_LEVEL,
                   help='Reference pixels above this (DN/s) are masked (default 5000).')
    p.add_argument('--grow', type=int, default=2,
                   help='Grow the saturated / no-reference mask by this many px.')
    p.add_argument('--tile', type=int, default=512, help='Scale/offset fit tile (px).')
    p.add_argument('--no-shift-terms', action='store_true',
                   help='No reference-gradient (shift) terms in the tile and forced fits.')
    p.add_argument('--no-empirical-noise', action='store_true',
                   help='Use err alone (no per-pixel factor from the scatter of the '
                        "group's members).")
    p.add_argument('--stamp-size', type=int, default=21,
                   help='Stamp size saved per detection (D, R, S); 0 = none.')
    p.add_argument('--dumo', choices=('clip', 'keep', 'off'), default='clip',
                   help="data + dumo: 'clip' (roman_dumo default: cosmic rays keep the "
                        "optimal fit), 'keep' (plain data + dumo), 'off'.")
    p.add_argument('--psf', default=None,
                   help='PSF stamp (.npy or FITS, centred) instead of a Gaussian.')
    p.add_argument('--psf-oversample', type=int, default=1,
                   help='Samples per native pixel of --psf.')
    p.add_argument('--psf-fwhm', type=float, default=None,
                   help='Gaussian PSF FWHM in native px (default from the filter).')


@roman_cmdlog.logged('roman-dia')
def main(argv=None):
    import roman_mast
    ap = argparse.ArgumentParser(prog='roman-dia', description=__doc__.split('\n\n')[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter,
                                 epilog='\n\n'.join(__doc__.split('\n\n')[1:]))
    sub = ap.add_subparsers(dest='cmd', required=True)

    p = sub.add_parser('plan', help='List SCA files and group them by pointing.')
    p.add_argument('run', help='Run folder.')
    roman_mast.add_list_data_args(p)
    p.add_argument('--scas', default=None, help='SCAs, e.g. 2 or 1-18 (default: --detector).')
    p.add_argument('--group-by', choices=('pointing', 'visit-exposure'), default='pointing',
                   help='pointing (default): V1 axis + roll repeat within --pointing-tol; '
                        'visit-exposure: same visit and exposure number in every observation.')
    p.add_argument('--pointing-tol', type=float, default=0.015,
                   help='arcsec, friends-of-friends link (default 0.015 = 0.14 px; 1055 '
                        'repeats to ~0.005"; 0.03 chains groups to 0.036").')
    p.add_argument('--min-members', type=int, default=3,
                   help='Smallest pointing group kept (default 3).')
    p.add_argument('--box', nargs=4, type=int, metavar=('X0', 'X1', 'Y0', 'Y1'), default=None,
                   help='Only this pixel box of each SCA (less memory; tests).')
    p.add_argument('--max-groups', type=int, default=None,
                   help='Keep this many pointing groups per SCA, spread evenly (tests).')
    p.add_argument('--max-exposures', type=int, default=None, help=argparse.SUPPRESS)

    p = sub.add_parser('diff', help='Difference images + detections, per pointing group.')
    p.add_argument('run')
    _add_task_args(p)
    _add_diff_args(p)
    p.add_argument('--from-saved', action='store_true',
                   help='Redo the detection from the differences a --save-diff run kept '
                        '(no streaming; e.g. new --nsigma or noise settings).')
    p.add_argument('--save-diff', action='store_true',
                   help='Keep D, noise and reference per exposure (~170 MB per full SCA '
                        'file) so forced can skip the second streaming pass.')

    p = sub.add_parser('events', help='Sky clusters, vetoes, candidates (per SCA).')
    p.add_argument('run')
    p.add_argument('--sca', default=None)
    p.add_argument('--radius', type=float, default=1.5, help='Sky cluster radius (px).')
    p.add_argument('--min-det', type=int, default=3,
                   help='Same-sign detections within --window (default 3).')
    p.add_argument('--window', type=float, default=2.0, help='Window (hours, default 2).')
    p.add_argument('--min-positions', type=int, default=2,
                   help='Distinct detector positions (> 0.5 px apart) among them (default 2).')
    p.add_argument('--min-sig-fit', type=float, default=2.0,
                   help='|change / error| of the fixed-position fit with shift terms '
                        'a detection needs to count (default 2: a change of one star of a '
                        'close pair looks partly like a shift; 3 lost the M13 SCA02 eclipse).')
    p.add_argument('--bad-exposure-z', type=float, default=5.0,
                   help='Exposures with a peak count this many robust sigmas high are left out.')
    p.add_argument('--sat-level', type=float, default=SAT_LEVEL)
    p.add_argument('--zones', default=None,
                   help='CSV ra,dec,radius_arcsec,name of known artefact zones (flagged).')

    p = sub.add_parser('forced', help='Changes at the candidates in every exposure.')
    p.add_argument('run')
    _add_task_args(p)
    _add_diff_args(p)

    p = sub.add_parser('report', help='Light curves, classes, attribution, plots.')
    p.add_argument('run')
    p.add_argument('--sca', default=None)
    p.add_argument('--catalog', default=None,
                   help='CSV with ra, dec (+ id, mag) to name the varying source.')
    p.add_argument('--gaia', action='store_true', help='Match to Gaia DR3 (MAST query).')
    p.add_argument('--no-plots', action='store_true')

    p = sub.add_parser('inject-plan', help='Injection list for a validation run.')
    p.add_argument('run', help='Run with finished diff outputs (reference stars).')
    p.add_argument('new_run', help='New run folder (plan copied, inject.csv written).')
    p.add_argument('--n', type=int, default=200)
    p.add_argument('--depths', default='0.005,0.01,0.02,0.05')
    p.add_argument('--durations', default='0.25,1,4', help='hours')
    p.add_argument('--flux-min', type=float, default=200.0)
    p.add_argument('--flux-max', type=float, default=5000.0)
    p.add_argument('--seed', type=int, default=0)

    args = ap.parse_args(argv)
    return dict(plan=cmd_plan, diff=cmd_diff, events=cmd_events, forced=cmd_forced,
                report=cmd_report)[args.cmd](args) if args.cmd != 'inject-plan' \
        else cmd_inject_plan(args)


if __name__ == '__main__':
    sys.exit(main())
