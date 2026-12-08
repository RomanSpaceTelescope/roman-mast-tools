#!/usr/bin/env python
"""roman-stack-depth: does stacking reach the depth it should?

Random-aperture noise on empty sky, the same way for single exposures and for
a roman-mosaic, so the two compare directly:

    roman-stack-depth exposures EXPOSURES_DIR --filter F158 --out-dir OUT
    roman-stack-depth mosaic MOSAIC_DIR --out-dir OUT
    roman-stack-depth report --out-dir OUT

`exposures` streams the L2 `_cal` SCAs of a few roman-phot exposures from MAST
(labels from the roman-phot folders). `mosaic` reads the mosaic's full-res
tiles (SCI/ERR/NEXP). Each unit (exposure SCA or mosaic tile) gets
`--n-apertures` circular apertures of `--r-ap` arcsec on pixels a source mask
leaves free, a local sky from a masked annulus, and the flux in µJy from the
pixels' own units and solid angle (L2: DN/s x conversion_megajanskys, area from
the SIP WCS at each aperture; mosaic: MJy/sr on the TAN grid). Nothing uses
roman-phot's zp_ab. Mosaic apertures are kept only where NEXP is the same over
the whole aperture and grouped by it.

The noise is the robust (1.4826 x MAD) scatter of the aperture fluxes, so
correlated noise from resampling and faint undetected sources are included.
`report` compares sigma(N) with sigma_1/sqrt(N), sigma_1 = median single-
exposure noise, and with the noise the ERR arrays predict for the same
apertures (measured/predicted > 1 = errors too small).

sigma_1/sqrt(N) is only a rough reference when exposures differ in depth
(1084 F158: 294 s and 601 s), since each NEXP value has its own mix. With the
mosaic folder's CSVs (`--mosaic-dir`, default the parent of OUT) report also
predicts every aperture's noise from the input SCAs that actually cover it
(sigma_i from each input's mosaic weight, calibrated on the measured single
exposures) and gives meas_over_cov = scatter of flux / that prediction, plus
the >3-sigma tail fractions (a positive tail growing with N = faint sources).

Per-unit samples land in OUT/parts/ (reruns skip finished units); report
writes depth_vs_nexp.csv, depth_exposures.csv, depth_vs_nexp.png and (with
the coverage prediction) depth_money.png.
"""

import argparse
import glob
import os
import re
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

import numpy as np

import roman_cmdlog

AB_UJY = 23.9          # AB mag of 1 µJy
MAD_SIGMA = 1.4826
_LABEL_RE = re.compile(r'^(?P<visit>\d{19})_(?P<exp>\d{4})_(?P<filt>f\d{3})$')


# ---------------------------------------------------------------------------
# measurement
# ---------------------------------------------------------------------------

def _disk(r):
    n = int(np.ceil(r))
    yy, xx = np.mgrid[-n:n + 1, -n:n + 1]
    return (xx ** 2 + yy ** 2 <= r ** 2).astype(np.float64)


def _ring(r_in, r_out):
    n = int(np.ceil(r_out))
    yy, xx = np.mgrid[-n:n + 1, -n:n + 1]
    rr = xx ** 2 + yy ** 2
    return ((rr > r_in ** 2) & (rr <= r_out ** 2)).astype(np.float64)


def _conv(a, k):
    from scipy.signal import fftconvolve
    return fftconvolve(a, k, mode='same')


def source_mask(img, bad, grow):
    """Pixels on or near sources: 3x3-smoothed image > 3 MAD above a 64-px
    block-median sky, grown by `grow` px. `bad` pixels count as masked."""
    from scipy import ndimage
    work = np.where(bad, np.nan, img)
    ny, nx = img.shape
    b = 64
    py, px = (-ny) % b, (-nx) % b
    pad = np.pad(work, ((0, py), (0, px)), constant_values=np.nan)
    blocks = pad.reshape(pad.shape[0] // b, b, pad.shape[1] // b, b)
    with np.errstate(all='ignore'):
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)
            sky_b = np.nanmedian(blocks, axis=(1, 3))
    sky_b = np.where(np.isfinite(sky_b), sky_b, np.nanmedian(sky_b))
    sky = np.repeat(np.repeat(sky_b, b, 0), b, 1)[:ny, :nx]
    resid = np.where(bad, 0.0, img - sky)
    sm = ndimage.uniform_filter(resid, 3)
    good = ~bad
    v = sm[good]
    med = np.median(v)
    mad = MAD_SIGMA * np.median(np.abs(v - med))
    src = (sm - med > 3 * mad) & good
    src = ndimage.binary_opening(src, np.ones((2, 2)))
    if grow > 0:
        src = ndimage.binary_dilation(src, _disk(grow) > 0)
    return src | bad


def random_apertures(img, bad, r_ap, *, n, rng, err=None, nexp=None,
                     ann=(3.0, 5.0)):
    """Random empty-sky apertures on one image.

    img in surface brightness; bad = unusable pixels. Returns a dict of
    arrays (x, y, flux = aperture sum - npix x masked annulus mean, in img
    units x px; err_pred = sqrt(sum err^2) when err is given; nexp when given;
    pix_sigma = per-pixel MAD noise of the unmasked image), fluxes not yet in
    µJy. Apertures must be fully unmasked, with >= half the annulus usable
    and (with nexp) one NEXP value over the aperture.
    """
    from scipy import ndimage
    mask = source_mask(img, bad, grow=r_ap + 3)
    d0 = np.where(mask, 0.0, img).astype(np.float64)
    good = (~mask).astype(np.float64)
    kd, kr = _disk(r_ap), _ring(ann[0] * r_ap, ann[1] * r_ap)
    npix = kd.sum()
    s_ap = _conv(d0, kd)
    n_bad = _conv(mask.astype(np.float64), kd)
    s_ann = _conv(d0, kr)
    n_ann = _conv(good, kr)
    ok = (n_bad < 0.5) & (n_ann > 0.5 * kr.sum())
    edge = int(np.ceil(ann[1] * r_ap)) + 1
    ok[:edge], ok[-edge:], ok[:, :edge], ok[:, -edge:] = False, False, False, False
    if nexp is not None:
        fp = kd > 0
        lo = ndimage.minimum_filter(nexp, footprint=fp)
        hi = ndimage.maximum_filter(nexp, footprint=fp)
        ok &= (lo == hi) & (nexp > 0)
    yy, xx = np.nonzero(ok)
    if len(yy) == 0:
        return None
    pick = rng.choice(len(yy), size=min(n, len(yy)), replace=False)
    y, x = yy[pick], xx[pick]
    flux = s_ap[y, x] - npix * s_ann[y, x] / n_ann[y, x]
    v = img[~mask]
    pix_sigma = MAD_SIGMA * np.median(np.abs(v - np.median(v)))
    out = dict(x=x, y=y, flux=flux, npix=np.full(len(x), npix),
               pix_sigma=np.full(len(x), pix_sigma),
               mask_frac=np.full(len(x), mask.mean()))
    if err is not None:
        e2 = np.where(mask | ~np.isfinite(err), 0.0, err.astype(np.float64) ** 2)
        out['err_pred'] = np.sqrt(np.clip(_conv(e2, kd)[y, x], 0, None))
    if nexp is not None:
        out['nexp'] = nexp[y, x].astype(int)
    return out


def encircled_energy(epsf_path, r_ap_px):
    """Fraction of an roman-phot ePSF (OVERSAMP x oversampled, box-normalised)
    inside r_ap_px native pixels of its centre."""
    from astropy.io import fits
    with fits.open(epsf_path) as h:
        im = np.asarray(h[0].data, float)
        ov = int(h[0].header.get('OVERSAMP', 1))
    ny, nx = im.shape
    yy, xx = np.mgrid[:ny, :nx]
    r = np.hypot(xx - (nx - 1) / 2, yy - (ny - 1) / 2) / ov
    return float(im[r <= r_ap_px].sum() / im.sum())


def _pixel_area_arcsec2(w, x, y):
    """Solid angle of pixels (x, y) from an astropy WCS (with SIP), arcsec^2."""
    r0 = np.array(w.all_pix2world(x, y, 0))
    rx = np.array(w.all_pix2world(x + 1, y, 0))
    ry = np.array(w.all_pix2world(x, y + 1, 0))
    c = np.cos(np.radians(r0[1]))
    dxa, dxd = (rx[0] - r0[0]) * c, rx[1] - r0[1]
    dya, dyd = (ry[0] - r0[0]) * c, ry[1] - r0[1]
    return np.abs(dxa * dyd - dxd * dya) * 3600.0 ** 2


ARCSEC2_SR = (np.pi / 180 / 3600) ** 2


def _write_part(path, cols):
    import pandas as pd
    tmp = path + '.tmp'
    pd.DataFrame(cols).to_csv(tmp, index=False)
    os.replace(tmp, path)


# ---------------------------------------------------------------------------
# exposures (L2 from MAST)
# ---------------------------------------------------------------------------

def find_exposures(exp_dir, filt):
    labs = []
    for p in sorted(glob.glob(os.path.join(exp_dir, '*'))):
        lab = os.path.basename(p)
        m = _LABEL_RE.match(lab)
        if m and os.path.isdir(p) and m['filt'] == filt.lower():
            labs.append(lab)
    return labs


def cal_filename(label, sca):
    m = _LABEL_RE.match(label)
    return f'r{m["visit"]}_{m["exp"]}_wfi{sca:02d}_{m["filt"]}_cal.asdf'


_MISSIONS = {}


def _missions(server, fresh=False):
    import threading
    lock = _MISSIONS.setdefault('_lock', threading.Lock())
    with lock:
        if fresh or server not in _MISSIONS:
            from roman_mast import connect
            _MISSIONS[server] = connect(server=server)
        return _MISSIONS[server]


def measure_exposure_sca(label, sca, *, exp_dir, r_ap_arcsec, n, seed, server,
                         retries=2):
    import roman_fits
    import roman_phot
    from astropy.wcs import WCS
    from roman_mast import close_streams

    fn = cal_filename(label, sca)
    dm = None
    for attempt in range(retries + 1):
        try:
            ms = _missions(server, fresh=attempt > 0 and attempt == retries)
            _, dm = roman_fits._stream_one_sca(sca, fn, ms, {})
        except Exception as exc:
            print(f'[stack_depth] {fn}: {type(exc).__name__}: {exc}', file=sys.stderr)
            dm = None
        if dm is not None:
            break
        time.sleep(2.0 * (attempt + 1))
    if dm is None:
        return None
    try:
        a = roman_phot._arrays_from_dm(dm, sca)
    finally:
        close_streams({sca: dm})
        del dm
    if a['wcs_hdr'] is None:
        return None
    from roman_fits import STACK_BAD_BITS
    conv = a['photcal'] or 1.0           # DN/s -> MJy/sr ('flux' step not run)
    img = a['data'] * conv
    err = a['err'] * conv if a['err'] is not None else None
    bad = ~np.isfinite(img)
    if a['dq'] is not None:
        bad |= (a['dq'] & STACK_BAD_BITS) != 0
    w = WCS(a['wcs_hdr'])
    ny, nx = img.shape
    scale = np.sqrt(_pixel_area_arcsec2(w, np.array([nx / 2]), np.array([ny / 2]))[0])
    r_ap = r_ap_arcsec / scale
    rng = np.random.default_rng([seed, sca, int(_LABEL_RE.match(label)['exp'])])
    res = random_apertures(img, bad, r_ap, n=n, rng=rng, err=err)
    if res is None:
        return None
    area = _pixel_area_arcsec2(w, res['x'].astype(float), res['y'].astype(float))
    to_ujy = area * ARCSEC2_SR * 1e12     # MJy/sr x px -> µJy
    ee = np.nan
    ep = os.path.join(exp_dir, label, f'{label}_sca{sca:02d}_epsf.fits')
    if os.path.exists(ep):
        ee = encircled_energy(ep, r_ap)
    cols = dict(label=label, sca=sca, x=res['x'], y=res['y'],
                flux_ujy=res['flux'] * to_ujy,
                err_pred_ujy=res.get('err_pred', np.full(len(area), np.nan)) * to_ujy,
                pix_sigma_ujy=res['pix_sigma'] * to_ujy, npix=res['npix'],
                r_ap_px=r_ap, ee=ee, mask_frac=res['mask_frac'],
                sky_mjysr=float(np.nanmedian(img[~bad])))
    return cols


def cmd_exposures(args):
    labs = args.labels or find_exposures(args.exposures_dir, args.filter)
    if not labs:
        sys.exit(f'no {args.filter} exposure folders in {args.exposures_dir}')
    if not args.labels and args.n_exp and args.n_exp < len(labs):
        idx = np.unique(np.linspace(0, len(labs) - 1, args.n_exp).round().astype(int))
        labs = [labs[i] for i in idx]
    parts = os.path.join(args.out_dir, 'parts')
    os.makedirs(parts, exist_ok=True)
    todo = [(l, s) for l in labs for s in args.scas
            if not os.path.exists(os.path.join(parts, f'exp_{l}_sca{s:02d}.csv'))]
    print(f'[stack_depth] {len(labs)} exposure(s), {len(todo)} SCA file(s) to measure')
    with ThreadPoolExecutor(args.workers) as pool:
        futs = {pool.submit(measure_exposure_sca, l, s, exp_dir=args.exposures_dir,
                            r_ap_arcsec=args.r_ap, n=args.n_apertures, seed=args.seed,
                            server=args.server): (l, s) for l, s in todo}
        for i, f in enumerate(as_completed(futs), 1):
            l, s = futs[f]
            try:
                cols = f.result()
            except Exception as exc:
                print(f'[stack_depth] {l} SCA {s}: {type(exc).__name__}: {exc}',
                      file=sys.stderr)
                continue
            if cols is None:
                print(f'[stack_depth] {l} SCA {s}: no measurement', file=sys.stderr)
                continue
            _write_part(os.path.join(parts, f'exp_{l}_sca{s:02d}.csv'), cols)
            sig = MAD_SIGMA * np.median(np.abs(cols['flux_ujy'] - np.median(cols['flux_ujy'])))
            print(f'[stack_depth] {i}/{len(todo)} {l} SCA {s:02d}: '
                  f'sigma {sig:.4f} uJy ({len(cols["flux_ujy"])} apertures)')


# ---------------------------------------------------------------------------
# mosaic tiles
# ---------------------------------------------------------------------------

def measure_tile(path, *, r_ap_arcsec, n, seed, epsf_ee):
    from astropy.io import fits
    from astropy.wcs import WCS
    with fits.open(path, memmap=False) as h:
        sci = np.asarray(h[0].data, np.float32)
        err = np.asarray(h['ERR'].data, np.float32)
        nexp = np.asarray(h['NEXP'].data, np.int16)
        w = WCS(h[0].header)
    if not (nexp > 0).any():
        return None
    area = float(np.abs(np.linalg.det(w.pixel_scale_matrix)) * 3600.0 ** 2)
    r_ap = r_ap_arcsec / np.sqrt(area)
    bad = ~np.isfinite(sci) | (nexp <= 0)
    tid = int(re.sub(r'\D', '', os.path.basename(path)[-12:]) or 0)
    res = random_apertures(sci, bad, r_ap, n=n, rng=np.random.default_rng([seed, tid]),
                           err=err, nexp=nexp)
    if res is None:
        return None
    to_ujy = area * ARCSEC2_SR * 1e12
    ee = epsf_ee(r_ap) if epsf_ee else np.nan
    return dict(tile=os.path.basename(path), x=res['x'], y=res['y'],
                nexp=res['nexp'], flux_ujy=res['flux'] * to_ujy,
                err_pred_ujy=res['err_pred'] * to_ujy,
                pix_sigma_ujy=res['pix_sigma'] * to_ujy, npix=res['npix'],
                r_ap_px=r_ap, ee=ee, mask_frac=res['mask_frac'])


def cmd_mosaic(args):
    tiles = sorted(glob.glob(os.path.join(args.mosaic_dir, 'tiles', '*.fits')))
    if not tiles:
        sys.exit(f'no tiles/*.fits in {args.mosaic_dir}')
    epsf_ee = None
    if args.mosaic_phot_dir:
        eps = sorted(glob.glob(os.path.join(args.mosaic_phot_dir, '*_sca*_epsf.fits')))
        if eps:
            epsf_ee = lambda r: float(np.median([encircled_energy(p, r) for p in eps]))
    parts = os.path.join(args.out_dir, 'parts')
    os.makedirs(parts, exist_ok=True)
    todo = [t for t in tiles if not os.path.exists(
        os.path.join(parts, 'mos_' + os.path.basename(t)[:-5] + '.csv'))]
    print(f'[stack_depth] {len(tiles)} tile(s), {len(todo)} to measure')
    with ThreadPoolExecutor(args.workers) as pool:
        futs = {pool.submit(measure_tile, t, r_ap_arcsec=args.r_ap, n=args.n_apertures,
                            seed=args.seed, epsf_ee=epsf_ee): t for t in todo}
        for i, f in enumerate(as_completed(futs), 1):
            t = futs[f]
            try:
                cols = f.result()
            except Exception as exc:
                print(f'[stack_depth] {t}: {type(exc).__name__}: {exc}', file=sys.stderr)
                continue
            name = os.path.basename(t)[:-5]
            if cols is None:
                print(f'[stack_depth] {i}/{len(todo)} {name}: empty')
                continue
            _write_part(os.path.join(parts, f'mos_{name}.csv'), cols)
            print(f'[stack_depth] {i}/{len(todo)} {name}: {len(cols["x"])} apertures, '
                  f'NEXP {cols["nexp"].min()}-{cols["nexp"].max()}')


# ---------------------------------------------------------------------------
# report
# ---------------------------------------------------------------------------

def _rsig(v):
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    return MAD_SIGMA * np.median(np.abs(v - np.median(v))) if len(v) else np.nan


def _depth(sig_ujy, ee=1.0):
    return AB_UJY - 2.5 * np.log10(5 * sig_ujy / ee)


def coverage_prediction(M, exp_rows, mosaic_dir):
    """Noise each mosaic aperture should have from the inputs that cover it.

    Places every used input SCA of mosaic_inputs.csv on the grid: the first
    exposure's outline (mosaic_footprint.csv) rotated by the member's dpa_deg
    about its centre, moved so its bounding box starts at the input's x0, y0.
    Each input's sigma_i comes from its mosaic weight, via a power law fitted
    to the measured single-exposure SCAs (weight ~ 1/sigma^2 up to the
    exposure-to-exposure correlated part). sigma = sqrt(sum w^2 sigma_i^2) /
    sum w, as the mosaic combines inputs with one scalar weight per SCA.
    Adds n_cover (inputs over the aperture centre), n_long (inputs with more
    than the median exposure time) and sigma_cov_ujy to M; apertures where
    n_cover != nexp (outline approximate) get NaN. Returns (M, fit) or
    (M, None) when the mosaic CSVs are missing.
    """
    import pandas as pd
    from matplotlib.path import Path
    paths = {k: os.path.join(mosaic_dir, f'mosaic_{k}.csv')
             for k in ('inputs', 'members', 'footprint')}
    tiles = sorted(glob.glob(os.path.join(mosaic_dir, 'tiles', '*.fits')))
    if not all(os.path.exists(p) for p in paths.values()) or not tiles:
        return M, None
    from astropy.io import fits
    tsize = fits.getheader(tiles[0])['NAXIS1']     # tiles x{i}y{j} start at i, j x tsize
    I = pd.read_csv(paths['inputs'], dtype={'visit_id': str})
    I = I[I.used.astype(bool)]
    mem = pd.read_csv(paths['members'], dtype={'visit_id': str})
    I = I.merge(mem[['visit_id', 'exposure', 'exptime', 'dpa_deg']],
                on=['visit_id', 'exposure'])
    F = pd.read_csv(paths['footprint'])
    X = exp_rows.assign(visit_id=exp_rows.label.str[:19],
                        exposure=exp_rows.label.str[20:24].astype(int))
    X = X.merge(I.rename(columns={'in_sca': 'sca'})[['visit_id', 'exposure', 'sca', 'weight']],
                on=['visit_id', 'exposure', 'sca'])
    if len(X) < 3:
        return M, None
    b = np.polyfit(np.log(X.weight), np.log(X.sigma_ujy), 1)
    resid = np.log(X.sigma_ujy) - np.polyval(b, np.log(X.weight))
    I['sig'] = np.exp(np.polyval(b, np.log(I.weight)))
    t_long = I.exptime > I.exptime.median()

    ij = M.tile.str.extract(r'x(\d+)y(\d+)\.fits$').astype(float)
    pts = np.c_[M.x + tsize * ij[0], M.y + tsize * ij[1]]
    w_sum, w2s2, n, n_long = (np.zeros(len(M)) for _ in range(4))
    for r, lng in zip(I.itertuples(), t_long):
        p = F.loc[F.sca == r.in_sca, ['x', 'y']].to_numpy(float)
        if not len(p):
            continue
        a, c = np.radians(r.dpa_deg), p.mean(0)
        p = (p - c) @ np.array([[np.cos(a), np.sin(a)], [-np.sin(a), np.cos(a)]]) + c
        p = p - np.floor(p.min(0)) + [r.x0, r.y0]
        inside = Path(p).contains_points(pts)
        w_sum[inside] += r.weight
        w2s2[inside] += r.weight ** 2 * r.sig ** 2
        n[inside] += 1
        n_long[inside] += lng
    M = M.copy()
    M['n_cover'], M['n_long'] = n.astype(int), n_long.astype(int)
    with np.errstate(invalid='ignore', divide='ignore'):
        M['sigma_cov_ujy'] = np.where(n == M.nexp, np.sqrt(w2s2) / w_sum, np.nan)
    exptime = (mem.assign(label=mem.visit_id + '_' + mem.exposure.map('{:04d}'.format))
               .set_index('label').exptime)
    fit = dict(slope=b[0], scatter=float(np.std(resid)), n_sca=len(X),
               match=float(np.mean(n == M.nexp)), exptime=exptime)
    return M, fit


def cmd_report(args):
    import pandas as pd
    parts = os.path.join(args.out_dir, 'parts')
    ef = sorted(glob.glob(os.path.join(parts, 'exp_*.csv')))
    mf = sorted(glob.glob(os.path.join(parts, 'mos_*.csv')))
    if not ef or not mf:
        sys.exit(f'need both exposure ({len(ef)}) and mosaic ({len(mf)}) parts in {parts}')
    E = pd.concat([pd.read_csv(p) for p in ef], ignore_index=True)
    M = pd.concat([pd.read_csv(p) for p in mf], ignore_index=True)

    eg = E.groupby(['label', 'sca'])
    exp_rows = eg.apply(lambda g: pd.Series(dict(
        n_ap=len(g), sigma_ujy=_rsig(g.flux_ujy),
        sigma_pred_ujy=np.median(g.err_pred_ujy),
        sigma_white_ujy=np.median(g.pix_sigma_ujy * np.sqrt(g.npix)),
        ee=g.ee.iloc[0], r_ap_px=g.r_ap_px.iloc[0], sky_mjysr=g.sky_mjysr.iloc[0],
        mask_frac=g.mask_frac.iloc[0])), include_groups=False).reset_index()
    exp_rows['depth_ap'] = _depth(exp_rows.sigma_ujy)
    exp_rows['depth_ps'] = _depth(exp_rows.sigma_ujy, exp_rows.ee)
    exp_rows.to_csv(os.path.join(args.out_dir, 'depth_exposures.csv'), index=False)
    s1 = float(np.median(exp_rows.sigma_ujy))
    s1_pred = float(np.median(exp_rows.sigma_pred_ujy))
    # exposures can differ in depth (1084: two exposure times); the stack's
    # mix per pixel is unknown, so bracket it with the deepest/shallowest
    per_exp = exp_rows.groupby('label').sigma_ujy.median()
    s_lo, s_hi = float(per_exp.min()), float(per_exp.max())
    ee1 = float(np.nanmedian(exp_rows.ee))
    mosaic_dir = args.mosaic_dir or os.path.dirname(os.path.abspath(args.out_dir))
    M, cov = coverage_prediction(M, exp_rows, mosaic_dir)

    rows = []
    for n_, g in M.groupby('nexp'):
        if len(g) < args.min_apertures:
            continue
        s = _rsig(g.flux_ujy)
        # bootstrap error of the robust sigma
        rng = np.random.default_rng(0)
        bs = [_rsig(rng.choice(g.flux_ujy.values, len(g))) for _ in range(100)]
        row = dict(nexp=int(n_), n_ap=len(g), sigma_ujy=s, sigma_ujy_err=np.std(bs),
                   sigma_pred_ujy=float(np.median(g.err_pred_ujy)),
                   sigma_white_ujy=float(np.median(g.pix_sigma_ujy * np.sqrt(g.npix))),
                   sigma_expected_ujy=s1 / np.sqrt(n_),
                   sigma_expected_deep_ujy=s_lo / np.sqrt(n_),
                   sigma_expected_shallow_ujy=s_hi / np.sqrt(n_))
        if cov is not None:
            c = g[np.isfinite(g.sigma_cov_ujy)]
            if len(c) >= args.min_apertures:
                # flux in units of each aperture's own expected noise: removes
                # the mix of exposure times / SCAs behind each NEXP value
                z = c.flux_ujy / c.sigma_cov_ujy
                zs = (z - np.median(z)) / _rsig(z)
                row.update(n_ap_cov=len(c), sigma_cov_ujy=float(np.median(c.sigma_cov_ujy)),
                           meas_over_cov=_rsig(z), long_frac=float((c.n_long / c.nexp).mean()),
                           median_z=float(np.median(z)), frac_hi3=float((zs > 3).mean()),
                           frac_lo3=float((zs < -3).mean()))
        rows.append(row)
    T = pd.DataFrame(rows)
    eem = float(np.nanmedian(M.ee))
    T['meas_over_expected'] = T.sigma_ujy / T.sigma_expected_ujy
    T['meas_over_pred'] = T.sigma_ujy / T.sigma_pred_ujy
    T['depth_ap'] = _depth(T.sigma_ujy)
    T['depth_ap_expected'] = _depth(T.sigma_expected_ujy)
    T['depth_ps'] = _depth(T.sigma_ujy, eem)
    T['depth_ps_expected'] = _depth(T.sigma_expected_ujy, ee1)
    T['gain_mag'] = T.depth_ap - _depth(s1)
    T['gain_expected_mag'] = 1.25 * np.log10(T.nexp)
    ee_ps = eem if np.isfinite(eem) else ee1     # mosaic EE needs --mosaic-phot-dir
    if 'sigma_cov_ujy' in T:
        T['depth_ps_cov'] = _depth(T.sigma_cov_ujy, ee_ps)
        # measured depth on the same apertures, from the normalised scatter
        T['shortfall_cov_mag'] = 2.5 * np.log10(T.meas_over_cov)
    T.to_csv(os.path.join(args.out_dir, 'depth_vs_nexp.csv'), index=False)

    # slope of log sigma vs log N (weighted by apertures), N >= 2
    t2 = T[T.nexp >= 2]
    slope = (np.polyfit(np.log10(t2.nexp), np.log10(t2.sigma_ujy), 1, w=np.sqrt(t2.n_ap))[0]
             if len(t2) >= 3 else np.nan)

    print(f'\nr_ap = {args.r_ap:.3f}"  single-exposure SCAs: {len(exp_rows)}')
    print(f'single exposure: sigma_1 = {s1:.4f} uJy (SCA spread '
          f'{exp_rows.sigma_ujy.quantile(.16):.4f}-{exp_rows.sigma_ujy.quantile(.84):.4f}), '
          f'ERR-predicted {s1_pred:.4f}, 5-sigma depth {_depth(s1):.2f} (aperture), '
          f'{_depth(s1, ee1):.2f} (point source, EE {ee1:.2f})')
    print(f'per exposure: sigma {s_lo:.4f}-{s_hi:.4f} uJy ({len(per_exp)} exposures)')
    print(f'mosaic: slope d log sigma / d log N = {slope:.3f} (expected -0.5), '
          f'point-source EE {eem:.2f}')
    pd.set_option('display.width', 200)
    print(T[['nexp', 'n_ap', 'sigma_ujy', 'sigma_expected_ujy', 'meas_over_expected',
             'meas_over_pred', 'depth_ap', 'depth_ap_expected', 'depth_ps',
             'gain_mag', 'gain_expected_mag']].round(3).to_string(index=False))
    if cov is None:
        print(f'[stack_depth] no mosaic_inputs/members/footprint CSVs + tiles in {mosaic_dir}: '
              'skipping the per-aperture coverage prediction (--mosaic-dir)')
    else:
        t2 = T[(T.nexp >= 2) & np.isfinite(T.sigma_cov_ujy)]
        slope_cov = np.polyfit(np.log10(t2.nexp), np.log10(t2.sigma_cov_ujy), 1,
                               w=np.sqrt(t2.n_ap_cov))[0] if len(t2) >= 3 else np.nan
        print(f'\ncoverage prediction ({mosaic_dir}): sigma_i ~ weight^{cov["slope"]:.2f} '
              f'from {cov["n_sca"]} SCAs (scatter {100 * cov["scatter"]:.1f} %), '
              f'outlines reproduce NEXP for {100 * cov["match"]:.0f} % of apertures; '
              f'predicted slope {slope_cov:.3f}')
        print(T[['nexp', 'n_ap_cov', 'sigma_cov_ujy', 'meas_over_cov', 'shortfall_cov_mag',
                 'long_frac', 'median_z', 'frac_hi3', 'frac_lo3']].round(4).to_string(index=False))
        _plot_money(T, exp_rows, ee_ps, os.path.join(args.out_dir, 'depth_money.png'),
                    exptime=cov['exptime'])
    _plot(T, exp_rows, s1, (s_lo, s_hi), slope, os.path.join(args.out_dir, 'depth_vs_nexp.png'))


def _plot(T, X, s1, s_range, slope, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    c_meas, c_pred, c_exp = '#2a6fdb', '#d9822b', '#555555'
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.6), constrained_layout=True)
    n = np.geomspace(1, T.nexp.max() * 1.2, 50)

    a = ax[0]
    a.errorbar(T.nexp, T.sigma_ujy, T.sigma_ujy_err, fmt='o', ms=5, color=c_meas,
               label=f'mosaic, measured (slope {slope:.2f})')
    a.plot(T.nexp, T.sigma_pred_ujy, 's', mfc='none', ms=5, color=c_pred,
           label='mosaic, from ERR array')
    a.plot(np.ones(len(X)), X.sigma_ujy, '.', color=c_meas, alpha=.4,
           label='single exposure SCAs')
    a.fill_between(n, s_range[0] / np.sqrt(n), s_range[1] / np.sqrt(n), color=c_exp,
                   alpha=.15, lw=0, label='deepest-shallowest exposure / √N')
    a.plot(n, s1 / np.sqrt(n), '-', color=c_exp, lw=1.5, label=r'$\sigma_1/\sqrt{N}$')
    a.set(xscale='log', yscale='log', xlabel='exposures covering (NEXP)',
          ylabel='random-aperture noise (µJy)', title='Noise vs coverage')
    a.legend(fontsize=8)

    a = ax[1]
    a.plot(T.nexp, T.depth_ap, 'o', ms=5, color=c_meas, label='mosaic, measured')
    a.fill_between(n, _depth(s_range[1]) + 1.25 * np.log10(n),
                   _depth(s_range[0]) + 1.25 * np.log10(n), color=c_exp, alpha=.15, lw=0)
    a.plot(n, AB_UJY - 2.5 * np.log10(5 * s1) + 1.25 * np.log10(n), '-', color=c_exp,
           lw=1.5, label='single exposure + 1.25 log N')
    a.set(xscale='log', xlabel='NEXP', ylabel='5σ depth in aperture (AB)',
          title='Depth vs coverage')
    a.legend(fontsize=8)

    a = ax[2]
    a.plot(T.nexp, T.meas_over_expected, 'o', ms=5, color=c_meas,
           label='measured / (σ₁/√N)')
    a.plot(T.nexp, T.meas_over_pred, 's', mfc='none', ms=5, color=c_pred,
           label='measured / ERR-predicted')
    if 'meas_over_cov' in T:
        a.plot(T.nexp, T.meas_over_cov, 'D', ms=4, color='#1b9e77',
               label='measured / covering exposures')
        ax[0].plot(T.nexp, T.sigma_cov_ujy, 'D', mfc='none', ms=4, color='#1b9e77',
                   label='mosaic, from covering exposures')
        ax[0].legend(fontsize=8)
    a.axhline(1, color=c_exp, lw=1)
    a.set(xscale='log', xlabel='NEXP', ylabel='noise ratio', title='Shortfall')
    a.legend(fontsize=8)
    for a in ax:
        a.grid(alpha=.25, which='both')
    fig.savefig(path, dpi=130)
    plt.close(fig)
    print(f'[stack_depth] plot -> {path}')


def _plot_money(T, X, ee, path, exptime=None):
    """One panel: 5-sigma point-source depth vs NEXP, measured against what
    the exposures covering each aperture predict (sigma_i / sqrt-N with the
    actual mix of exposure times and SCAs). Single-exposure SCAs are coloured
    by exposure time when `exptime` (label -> s) is given."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    t = T[np.isfinite(T.get('meas_over_cov', np.nan))]
    meas = t.depth_ps_cov - t.shortfall_cov_mag
    fig, a = plt.subplots(figsize=(6.5, 4.5), constrained_layout=True)
    d1 = _depth(X.sigma_ujy, ee)
    texp = X.label.str[:24].map(exptime).round() if exptime is not None else None
    if texp is None or texp.isna().all():
        a.plot(np.ones(len(X)), d1, '.', color='#7aa6e0', alpha=.5,
               label='single exposures (each SCA)')
    else:
        colors = ['#d9822b', '#7b3294', '#1b9e77', '#555555']
        for k, (tt, g) in enumerate(d1.groupby(texp)):
            nx, ns = X.label[g.index].nunique(), X.sca[g.index].nunique()
            a.plot(np.ones(len(g)), g, '.', color=colors[min(k, 3)], alpha=.6,
                   label=f'single exposures, {tt:.0f} s ({nx} exp. × {ns} SCAs)')
    a.plot(t.nexp, t.depth_ps_cov, 'o', mfc='none', ms=6, color='#555555',
           label='expected from the covering exposures (√N)')
    a.plot(t.nexp, meas, 'o', ms=5, color='#1f5fbf', label='mosaic, measured')
    i = int(np.argmax(t.nexp.values))
    a.annotate(f'{t.nexp.iloc[i]} exposures: {meas.iloc[i]:.2f} AB\n'
               f'({-t.shortfall_cov_mag.iloc[i]:+.2f} mag vs expected)',
               (t.nexp.iloc[i], meas.iloc[i]), (0.35, 0.9), textcoords='axes fraction',
               fontsize=9, arrowprops=dict(arrowstyle='-', color='0.5'))
    a.set(xscale='log', xlabel='exposures covering the aperture (NEXP)',
          ylabel=f'5σ point-source depth (AB, EE {ee:.2f})',
          title='Stacking depth: measured vs √N from the actual exposures')
    a.grid(alpha=.3, lw=.5)
    a.legend(fontsize=8, loc='lower right', frameon=False)
    for s in ('top', 'right'):
        a.spines[s].set_visible(False)
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(f'[stack_depth] plot -> {path}')


# ---------------------------------------------------------------------------

def _common(p):
    p.add_argument('--out-dir', required=True)
    p.add_argument('--r-ap', type=float, default=0.25,
                   help='aperture radius, arcsec (default 0.25 = ~2.3 native px)')
    p.add_argument('--n-apertures', type=int, default=3000, help='per SCA / tile')
    p.add_argument('--workers', type=int, default=4)
    p.add_argument('--seed', type=int, default=1)


@roman_cmdlog.logged('roman-stack-depth')
def main(argv=None):
    ap = argparse.ArgumentParser(prog='roman-stack-depth', description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    p = sub.add_parser('exposures', help='random apertures on single-exposure L2 SCAs')
    p.add_argument('exposures_dir', help='roman-phot exposures folder (one subfolder per exposure)')
    p.add_argument('--filter', required=True)
    p.add_argument('--n-exp', type=int, default=3,
                   help='exposures to use, spread over the list (0 = all)')
    p.add_argument('--labels', nargs='+', help='exact exposure labels instead')
    p.add_argument('--scas', type=int, nargs='+', default=list(range(1, 19)))
    p.add_argument('--server', default=None)
    _common(p)
    p = sub.add_parser('mosaic', help='random apertures on roman-mosaic tiles')
    p.add_argument('mosaic_dir')
    p.add_argument('--mosaic-phot-dir', help='roman-phot --mosaic-dir output (ePSFs for EE)')
    _common(p)
    p = sub.add_parser('report', help='compare, write CSVs and plot')
    p.add_argument('--out-dir', required=True)
    p.add_argument('--r-ap', type=float, default=0.25, help='for the printout only')
    p.add_argument('--min-apertures', type=int, default=200,
                   help='skip NEXP values with fewer apertures')
    p.add_argument('--mosaic-dir',
                   help='roman-mosaic folder (mosaic_inputs/members/footprint.csv + tiles/) '
                        'for the per-aperture prediction from the covering exposures '
                        '(default: the parent of --out-dir)')
    args = ap.parse_args(argv)
    os.makedirs(args.out_dir, exist_ok=True)
    {'exposures': cmd_exposures, 'mosaic': cmd_mosaic, 'report': cmd_report}[args.cmd](args)


if __name__ == '__main__':
    main()
