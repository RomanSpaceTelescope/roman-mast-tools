"""Shared helpers for the tutorial notebooks in this directory.

Every notebook streams its SCAs once through the same roman_mast /
roman_fits path roman-phot uses, caches them as .npz under
notebooks/cache/, and runs the photometry through roman_phot's own
functions, so the tables a notebook shows are the ones roman-phot writes.
"""
import sys
import warnings
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

CACHE_DIR = HERE / 'cache'

# roman_phot switches matplotlib to Agg when imported (it renders PNGs in
# worker processes). Import it now and, inside a Jupyter kernel, switch back
# to inline so plt.show() still draws.
import roman_phot  # noqa: E402,F401
if 'ipykernel' in sys.modules:
    try:
        get_ipython().run_line_magic('matplotlib', 'inline')   # noqa: F821
    except NameError:
        pass


def quiet():
    """Context manager hiding the pipeline's diagnostic prints ([D1], [classify] ...)."""
    import contextlib
    import io
    return contextlib.redirect_stdout(io.StringIO())

# Fields found on production MAST (2026-09-28) that the notebooks use.
# 1020: high latitude (b = +42 deg), 307 s, 7 filters: many resolved galaxies.
# 1035 / 1031: one pointing near the NEP (b = +31 deg), F158, 26 exposures in
#   70 min on 2026-09-21 (1035) and revisits on 09-23 and 09-27 (1031).
FIELDS = {
    '1020_F158': dict(visit_id='0102001002001005001', exposure=1),
    '1020_F062': dict(visit_id='0102001002001001001', exposure=1),
    '1020_F129': dict(visit_id='0102001002001004001', exposure=1),
    '1035_F158': dict(visit_id='0103502010001001001', exposure=1),
    # 1028: one LMC pointing (RA 80.40, Dec -69.43), F146, 60 s, 2026-09-15..21
    '1028_LMC': dict(visit_id='0102801001001003001', exposure=1),
}


def cache_path(visit_id, exposure, sca, cache_dir=None):
    cache_dir = Path(cache_dir or CACHE_DIR)
    return cache_dir / f'{visit_id}_{int(exposure):04d}_sca{int(sca):02d}.npz'


def load_scas(visit_id, exposure, scas, *, cache_dir=None, server=None, max_workers=4):
    """{sca: arrays dict} for one exposure, streamed from MAST only for SCAs
    not already cached (anonymous MAST access; a token is used if set)."""
    scas = [int(s) for s in np.atleast_1d(scas)]
    out, todo = {}, []
    for s in scas:
        p = cache_path(visit_id, exposure, s, cache_dir)
        if p.exists():
            out[s] = _read_npz(p)
        else:
            todo.append(s)
    if todo:
        from roman_mast import list_data
        from roman_fits import stream_materialized, close_streams
        from roman_phot import _arrays_from_dm
        # Production MAST (2026-09-28) drops the visit_id criterion when it is
        # combined with exposure (an observation_id wildcard) and returns its
        # 5000-row cap, so select(1) is some other exposure. Query the visit
        # alone and pick the exposure here.
        res = list_data(visit_id=visit_id, sca_only=True, server=server)
        exps = [e for e in res.exposures
                if str(e.visit_id) == str(visit_id) and int(e.exposure) == int(exposure)]
        if not exps:
            raise RuntimeError(f'MAST returned nothing for {visit_id} exp {exposure}')
        dm_dict = stream_materialized(exps[0], res.missions, scas=todo,
                                      max_workers=min(max_workers, len(todo)))
        try:
            for s, dm in dm_dict.items():
                a = _arrays_from_dm(dm, s)
                p = cache_path(visit_id, exposure, s, cache_dir)
                p.parent.mkdir(parents=True, exist_ok=True)
                np.savez(p, data=a['data'], err=a['err'], dq=a['dq'].astype(np.uint32),
                         detector=a['detector'], filter=a['filter_name'],
                         start_time=a['start_time'], photcal=a['photcal'],
                         pixel_area=a['pixel_area'] if a['pixel_area'] is not None else np.nan,
                         wcs_hdr=a['wcs_hdr'].tostring() if a['wcs_hdr'] is not None else '',
                         visit_id=visit_id, exposure=int(exposure), sca=s)
                out[s] = _read_npz(p)
        finally:
            close_streams(dm_dict)
    return {s: out[s] for s in scas}


def load_sca(visit_id, exposure, sca, **kw):
    return load_scas(visit_id, exposure, [sca], **kw)[int(sca)]


def _read_npz(path):
    from astropy.io import fits
    z = dict(np.load(path, allow_pickle=False))
    for k in ('detector', 'filter', 'start_time', 'wcs_hdr', 'visit_id'):
        z[k] = str(z.get(k, ''))   # older caches have no visit_id
    for k in ('photcal', 'pixel_area'):
        z[k] = float(z[k])
    z['wcs_hdr'] = fits.Header.fromstring(z['wcs_hdr']) if z['wcs_hdr'] else None
    z['path'] = str(path)
    return z


def params(**overrides):
    """roman-phot's default processing parameters with overrides applied."""
    from roman_phot import DEFAULT_PHOT_PARAMS
    p = dict(DEFAULT_PHOT_PARAMS)
    p.update(apply_stpsf=False)   # aperture corrections are slow and don't change classes
    p.update(overrides)
    return p


def run_sca(z, par=None, *, cutout=None, keep_intermediates=True, quiet=True):
    """Run roman-phot's point/extended photometry on one cached SCA.

    `cutout=(y0, x0, size)` runs on a sub-image (faster, less memory).
    Returns dict(point, extended, bright, artifact, diag, [merged, bkgd,
    segm_p, segm_e, stars], data, err, dq, wcs_hdr) with everything in MJy/sr.
    """
    import contextlib, io
    from roman_phot import _run_pointext_photometry, _add_radec
    par = params() if par is None else dict(par)
    par['keep_intermediates'] = keep_intermediates
    data, err, dq = z['data'], z['err'], z['dq']
    wcs_hdr = z['wcs_hdr']
    if cutout is not None:
        y0, x0, size = cutout
        sl = (slice(y0, y0 + size), slice(x0, x0 + size))
        data, err, dq = data[sl], err[sl], dq[sl]
        if wcs_hdr is not None:
            wcs_hdr = wcs_hdr.copy()
            wcs_hdr['CRPIX1'] -= x0
            wcs_hdr['CRPIX2'] -= y0
    cal = z['photcal']
    data = (data * cal).astype(np.float32)
    err = (err * cal).astype(np.float32)
    sink = io.StringIO() if quiet else None
    with warnings.catch_warnings(), \
            (contextlib.redirect_stdout(sink) if quiet else contextlib.nullcontext()):
        warnings.simplefilter('ignore')
        pt, ext, diag = _run_pointext_photometry(
            data, err, dq, z['detector'], z['filter'], z['start_time'],
            z['pixel_area'], par)
    out = dict(point=pt, extended=ext, bright=diag.pop('bright_star_table', None),
               artifact=diag.pop('artifact_table', None), data=data, err=err, dq=dq,
               wcs_hdr=wcs_hdr, cutout=cutout)
    diag.pop('bkg_model', None)
    out.update(diag.pop('intermediates', {}) or {})
    out['diag'] = diag
    for k in ('point', 'extended', 'bright', 'artifact'):
        _add_radec(out[k], wcs_hdr)
    return out


def stamp(img, x, y, half=15, fill=np.nan):
    """(2*half+1)^2 cutout centred on (x, y), padded with `fill` at edges."""
    ny, nx = img.shape
    out = np.full((2 * half + 1, 2 * half + 1), fill, dtype=float)
    if not (np.isfinite(x) and np.isfinite(y)):
        return out
    xi, yi = int(round(x)), int(round(y))
    y0, y1 = max(yi - half, 0), min(yi + half + 1, ny)
    x0, x1 = max(xi - half, 0), min(xi + half + 1, nx)
    if y1 <= y0 or x1 <= x0:          # entirely off the image
        return out
    out[y0 - (yi - half):y1 - (yi - half), x0 - (xi - half):x1 - (xi - half)] = img[y0:y1, x0:x1]
    return out


def gaia_stars(z, radius_deg=0.25, g_limit=21.5, cache_dir=None):
    """Gaia DR3 sources with a proper motion (i.e. stars) around the SCA,
    cached as ECSV. The radius is generous because commissioning WCSs can be
    off by arcminutes (1020 WFI04: ~3')."""
    from astropy.table import Table, vstack
    from astropy.wcs import WCS
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    cache_dir = Path(cache_dir or CACHE_DIR)
    p = Path(z['path']).with_suffix('').name
    cp = cache_dir / f'gaia_{p}_r{radius_deg:g}.ecsv'
    if cp.exists():
        return Table.read(cp)
    from astroquery.mast import Catalogs
    ny, nx = z['data'].shape
    c = WCS(z['wcs_hdr']).pixel_to_world(nx / 2, ny / 2)
    pages, off = [], 0
    while True:
        page = Catalogs.query_region(
            SkyCoord(c.ra, c.dec), radius=radius_deg * u.deg, collection='gaiadr3',
            catalog='gaiadr3.gaia_source', limit=5000, offset=off,
            select_cols=['source_id', 'ra', 'dec', 'pmra', 'pmdec', 'phot_g_mean_mag'],
            phot_g_mean_mag=f'<{g_limit}')
        pages.append(page)
        if len(page) < 5000:
            break
        off += 5000
    g = vstack(pages)
    g = g[np.isfinite(np.asarray(g['pmra'], float))]
    g.write(cp, overwrite=True)
    return g


def gaia_truth(z, x, y, g=None, match_px=2.0, search_px=3000, quiet=False):
    """Match detections (x, y) to Gaia stars through the SCA WCS plus a
    fitted affine correction. Returns (is_gaia_star bool array, info dict).

    The offset is found from a histogram of all detection-Gaia pair offsets
    (robust to arcminute-scale WCS errors), then refined with a 6-parameter
    affine fit on the matched pairs."""
    from astropy.wcs import WCS
    from scipy.spatial import cKDTree
    g = gaia_stars(z) if g is None else g
    gx, gy = WCS(z['wcs_hdr']).world_to_pixel_values(np.asarray(g['ra']), np.asarray(g['dec']))
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    xo, yo = x[ok], y[ok]
    # brightest detections carry the signal; cap the pair count
    lim = 2 * search_px
    sub = slice(None) if len(xo) < 3000 else np.random.default_rng(0).choice(len(xo), 3000, replace=False)
    # crowded fields (LMC: ~1e5 Gaia stars) -> the 3000 brightest are plenty
    gb = np.argsort(np.asarray(g['phot_g_mean_mag'], float))[:3000]
    dx = (xo[sub][:, None] - gx[gb][None, :]).ravel()
    dy = (yo[sub][:, None] - gy[gb][None, :]).ravel()
    H, xe, ye = np.histogram2d(dx, dy, bins=lim // 10, range=[[-search_px, search_px]] * 2)
    i, j = np.unravel_index(H.argmax(), H.shape)
    sx, sy = xe[i] + 5, ye[j] + 5
    tree = cKDTree(np.column_stack([xo, yo]))
    A = np.array([[1.0, 0, sx], [0, 1.0, sy]])
    for r in (15.0, 5.0, match_px, match_px):
        px = A[0, 0] * gx + A[0, 1] * gy + A[0, 2]
        py = A[1, 0] * gx + A[1, 1] * gy + A[1, 2]
        d, ii = tree.query(np.column_stack([px, py]), distance_upper_bound=r)
        hit = np.isfinite(d)
        if hit.sum() < 6:
            break
        G = np.column_stack([gx[hit], gy[hit], np.ones(hit.sum())])
        A = np.linalg.lstsq(G, np.column_stack([xo[ii[hit]], yo[ii[hit]]]), rcond=None)[0].T
    is_star = np.zeros(len(x), bool)
    idx = np.flatnonzero(ok)
    is_star[idx[ii[hit]]] = True
    resid = d[hit]
    info = dict(offset_px=(float(A[0, 2] + (A[0, 0] - 1) * 2044 + A[0, 1] * 2044),
                           float(A[1, 2] + A[1, 0] * 2044 + (A[1, 1] - 1) * 2044)),
                affine=A, n_gaia=len(g), n_matched=int(hit.sum()),
                rms_px=float(np.sqrt(np.mean(resid ** 2))) if len(resid) else np.nan,
                gaia_xy=np.column_stack([A[0, 0] * gx + A[0, 1] * gy + A[0, 2],
                                         A[1, 0] * gx + A[1, 1] * gy + A[1, 2]]))
    if not quiet:
        print(f"Gaia: {info['n_gaia']} stars queried, {info['n_matched']} matched, "
              f"WCS offset at SCA centre ~ ({info['offset_px'][0]:.0f}, {info['offset_px'][1]:.0f}) px, "
              f"match rms {info['rms_px']:.2f} px")
    return is_star, info
