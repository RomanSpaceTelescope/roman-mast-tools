#!/usr/bin/env python
"""Measured spectral energy distributions (SEDs) for the stars of a roman-catalog
catalog, from public surveys matched through the Gaia DR3 source_id.

Why: the ice fit (roman-ice, --ice-prior) band-averages the thin-film change
over each filter weighted by the stars' spectrum. Inside a band the change
varies with wavelength (fringes), so a red star and a blue star see different
changes. Until now the spectrum came from the stars' own Roman magnitudes
(log-linear between band pivots). Real spectra fix the shape inside F062 and
F087, where the ice term depends most on the SED.

Sources per star (all through the Gaia archive, one TAP query per survey with
the source_ids uploaded; cached in OUT/cache/):

    Gaia DR3 XP spectra   BP/RP mean spectra, 336-1020 nm (used 400-950 nm,
                          gaiaxpy with truncation: faint spectra ring without),
                          G <~ 17.65. With gaiaxpy installed every star with
                          XP coefficients (has_xp_continuous), else only the
                          ones with archive-sampled spectra (has_xp_sampled,
                          a subset). Downloaded through the Gaia DataLink
                          service in batches (--xp-batch).
    Gaia DR3 GSP-Phot     teff, logg, [M/H], A_G, E(BP-RP), distance (diagnostic)
    2MASS J, H, Ks        Vega -> AB (+0.91, +1.39, +1.85), error < 0.1 mag
    AllWISE W1            Vega -> AB (+2.699), error < 0.1 mag: the slope past Ks
    Pan-STARRS1 grizy     AB, error < 0.1 mag, used where there is no XP
    Roman (the catalog)   {f}_mag (AB), F146 left out (see roman_ice.SED_FILTERS)

Each star's SED is built from two pieces, log F_nu linear in log lambda
between the points:

    optical (< 1 um)  XP spectrum (to 0.95 um), else PS1, else Roman F062/F087
    near-IR (> 1 um)  2MASS (+ W1) when at least 2 of J/H/Ks are good,
                      else Roman F106-F213

A Roman part that can't be put on the other part's scale (no Roman band
inside the other part) is dropped and the other part extrapolated
(piece 'extrap').

Every piece is absolute (AB), but the Roman magnitudes can carry zeropoint
errors (the fallback zp 27.5, F146), so when Roman fills one piece and the
other piece is independent, the Roman points are shifted by the median
offset at the Roman pivots the other piece covers (the shift is in
`roman_shift`). Only the shape inside each band matters to the ice fit.

Outputs (OUT = PROGRAM_DIR/analysis/seds/ by default, prefix = the catalog's):

    {prefix}_seds.npz          lam_um (grid), roman_source_id, gaia_source_id,
                               fnu_ujy (n_star x n_lam float32, F_nu in uJy),
                               optical / nir (piece per star)
    {prefix}_sed_sources.csv   per star: survey photometry, GSP-Phot parameters,
                               pieces used, synthetic Roman magnitudes from
                               the SED (syn_{f}) and catalog - synthetic
                               (dmag_{f}; a zeropoint check where the SED at f
                               does not come from Roman: indep_{f})
    {prefix}_seds.png          coverage per magnitude, SEDs per colour, zeropoint check

Usage
-----
    roman-seds PHOT/01043                                  # the catalog's stars
    roman-seds PHOT/01043 --stars analysis/trend/01043_aper_dumo_star_colors.csv
    roman-ice TREND.csv --ice-sed measured --ice-seds PHOT/01043/analysis/seds/01043_seds.npz

roman-ice --ice-sed measured averages the SEDs of the trend's stars (per
colour group with roman-trend's trend_color table), each normalized inside the
band, so every star counts once as in the trend's median.
"""

import argparse
import glob
import io
import os
import sys
import time
import zipfile

import numpy as np

import roman_cmdlog

AB_UJY = 23.9                    # AB mag of 1 uJy
# F_nu [uJy] = F_lambda [W m^-2 nm^-1] x lambda_nm^2 x 1e-9 / c x 1e32
FLAM_NM_TO_UJY = 1e-9 / 2.99792458e8 * 1e32
XP_UM = (0.400, 0.950)           # XP range used (the ends are noisy; the red edge turns up)
XP_GRID_NM = np.arange(336.0, 1021.0, 2.0)
XP_MIN_SNR = 3.0
# common SED grid: 2 nm through the XP range, 10 nm in the near-IR
LAM_UM = np.concatenate([np.arange(0.380, 1.020, 0.002), np.arange(1.020, 2.501, 0.010)])

# survey bands: (column, error column, pivot um, Vega->AB offset)
TMASS = {'J': ('j_m', 'j_msigcom', 1.235, 0.91), 'H': ('h_m', 'h_msigcom', 1.662, 1.39),
         'Ks': ('ks_m', 'ks_msigcom', 2.159, 1.85)}
WISE = {'W1': ('w1mpro', 'w1mpro_error', 3.368, 2.699)}
PS1 = {b: (f'{b}_mean_psf_mag', f'{b}_mean_psf_mag_error', lam, 0.0)
       for b, lam in (('g', 0.481), ('r', 0.617), ('i', 0.752), ('z', 0.866), ('y', 0.962))}
MAX_ERR = 0.1
SPLIT_UM = 1.0                   # optical | near-IR
TAP_BATCH = 20000
DATALINK = 'https://gea.esac.esa.int/data-server/data'
DATALINK_MAX_IDS = 50              # anonymous DataLink limit per request

_QUERIES = {
    'gaia': """SELECT u.source_id, g.phot_g_mean_mag, g.phot_bp_mean_mag, g.phot_rp_mean_mag,
 g.has_xp_continuous, g.has_xp_sampled, ap.teff_gspphot, ap.logg_gspphot, ap.mh_gspphot,
 ap.ag_gspphot, ap.ebpminrp_gspphot, ap.distance_gspphot
FROM tap_upload.ids AS u JOIN gaiadr3.gaia_source AS g ON g.source_id = u.source_id
LEFT JOIN gaiadr3.astrophysical_parameters AS ap ON ap.source_id = u.source_id""",
    'tmass': """SELECT u.source_id, tm.j_m, tm.j_msigcom, tm.h_m, tm.h_msigcom, tm.ks_m,
 tm.ks_msigcom, tm.ph_qual
FROM tap_upload.ids AS u
JOIN gaiadr3.tmass_psc_xsc_best_neighbour AS tb ON tb.source_id = u.source_id
JOIN gaiadr3.tmass_psc_xsc_join AS tj ON tj.clean_tmass_psc_xsc_oid = tb.clean_tmass_psc_xsc_oid
JOIN gaiadr1.tmass_original_valid AS tm ON tm.designation = tj.original_psc_source_id""",
    'ps1': """SELECT u.source_id, """ + ', '.join(
        f'ps.{c}, ps.{e}' for c, e, _, _ in PS1.values()) + """
FROM tap_upload.ids AS u
JOIN gaiadr3.panstarrs1_best_neighbour AS pb ON pb.source_id = u.source_id
JOIN gaiadr2.panstarrs1_original_valid AS ps ON ps.obj_id = pb.original_ext_source_id""",
    'wise': """SELECT u.source_id, aw.w1mpro, aw.w1mpro_error
FROM tap_upload.ids AS u
JOIN gaiadr3.allwise_best_neighbour AS ab ON ab.source_id = u.source_id
JOIN gaiadr1.allwise_original_valid AS aw ON aw.allwise_oid = ab.allwise_oid""",
}


def _log(msg):
    print(f'[roman_seds] {msg}', file=sys.stderr, flush=True)


# ---------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------

def read_catalog(path, stars=None, classes=('star',)):
    """roman-catalog stars: roman_source_id, gaia_source_id, class and the
    Roman {f}_mag / {f}_mag_err columns. stars: CSV with roman_source_id
    (roman-trend star_colors.csv, a --sources list) to keep only those."""
    import pandas as pd
    import roman_catalog_plots as cp
    cat, _, out = cp.find_catalog(path)
    head = pd.read_csv(cat, nrows=0, comment='#').columns if cat.endswith('.csv') else None
    keep = lambda c: (c in ('roman_source_id', 'gaia_source_id', 'class', 'ra', 'dec')  # noqa: E731
                      or (c[:1] == 'f' and (c.endswith('_mag') or c.endswith('_mag_err'))
                          and c.split('_')[0][1:].isdigit()))
    if head is not None:        # source_ids as text: 19 digits don't survive float64
        t = pd.read_csv(cat, usecols=[c for c in head if keep(c)], comment='#',
                        dtype={'gaia_source_id': str, 'roman_source_id': str})
    else:
        from astropy.table import Table
        tt = Table.read(cat)
        t = tt[[c for c in tt.colnames if keep(c)]].to_pandas()
    n0 = len(t)
    if stars:
        ids = pd.read_csv(stars, usecols=['roman_source_id'])['roman_source_id']
        t = t[t['roman_source_id'].isin(set(ids))]
        _log(f'{len(t)} of {n0} catalog sources are in {stars} ({len(set(ids))} ids)')
    elif classes and 'class' in t:
        t = t[t['class'].isin(classes)]
        _log(f'{len(t)} of {n0} catalog sources with class {"/".join(classes)}')
    t = t.reset_index(drop=True)
    t['gaia_source_id'] = pd.array(
        [int(v) if str(v).strip().isdigit() else None
         for v in (t['gaia_source_id'] if 'gaia_source_id' in t else [None] * len(t))],
        dtype='Int64')
    return t, cat, out


def catalog_prefix(cat):
    base = os.path.basename(cat)
    return base.rsplit('_catalog', 1)[0] if '_catalog' in base else os.path.splitext(base)[0]


# ---------------------------------------------------------------------------
# Gaia archive
# ---------------------------------------------------------------------------

def query_archive(ids, cache_dir, *, refresh=False, queries=None, workers=1):
    """{name: DataFrame} for `queries` (default _QUERIES; one row per matched
    source_id), cached as CSV per query in cache_dir (+ the ids already asked
    for in .ids). workers > 1: upload batches run in that many threads."""
    import pandas as pd
    from concurrent.futures import ThreadPoolExecutor
    os.makedirs(cache_dir, exist_ok=True)
    ids = np.unique(np.asarray(ids, np.int64))
    out = {}
    for name, q in (queries or _QUERIES).items():
        path = os.path.join(cache_dir, f'gaia_{name}.csv')
        done = os.path.exists(path) and not refresh
        parts = [pd.read_csv(path)] if done else []
        todo = np.setdiff1d(ids, _ids_done(path)) if done else ids
        if len(todo):
            t0 = time.time()
            batches = [todo[i:i + TAP_BATCH] for i in range(0, len(todo), TAP_BATCH)]
            with ThreadPoolExecutor(max(1, min(workers, len(batches)))) as ex:
                new = list(ex.map(lambda b: _tap(q, b), batches))
            _log(f'Gaia archive {name}: {sum(len(p) for p in new)} of {len(todo)} matched '
                 f'({time.time() - t0:.0f} s)')
            parts += new
        df = (pd.concat(parts, ignore_index=True).drop_duplicates('source_id') if parts
              else pd.DataFrame({'source_id': pd.Series([], 'int64')}))
        df.to_csv(path, index=False)
        np.savetxt(path + '.ids', np.union1d(_ids_done(path) if done else [], ids), fmt='%d')
        out[name] = df
    return out


def _ids_done(path):
    p = path + '.ids'
    return np.loadtxt(p, dtype=np.int64, ndmin=1) if os.path.exists(p) else np.array([], np.int64)


def _tap(query, ids, tries=3):
    from astropy.table import Table
    from astroquery.gaia import Gaia
    for k in range(tries):
        try:
            job = Gaia.launch_job_async(query, upload_resource=Table({'source_id': ids}),
                                        upload_table_name='ids', verbose=False)
            return job.get_results().to_pandas()
        except Exception as e:          # archive hiccups: retry
            if k == tries - 1:
                raise
            _log(f'Gaia TAP failed ({str(e).splitlines()[0][:120]}), retrying')
            time.sleep(10 * (k + 1))


def _datalink(ids, kind, tries=3, timeout=900):
    """Raw bytes of a Gaia DataLink request (CSV, or a zip of CSVs)."""
    import urllib.parse
    import urllib.request
    data = urllib.parse.urlencode({
        'RETRIEVAL_TYPE': kind, 'ID': ','.join(str(int(i)) for i in ids),
        'DATA_STRUCTURE': 'DATAMODEL_GAIA' if kind == 'XP_CONTINUOUS' else 'DATAMODEL_STANDARD',
        'FORMAT': 'csv', 'RELEASE': 'Gaia DR3'}).encode()
    for k in range(tries):
        try:
            return urllib.request.urlopen(DATALINK, data, timeout=timeout).read()
        except Exception as e:
            if k == tries - 1:
                raise
            _log(f'Gaia DataLink {kind} failed ({e}), retrying')
            time.sleep(15 * (k + 1))


def _csv_bytes(b):
    """One CSV text from a DataLink reply (plain, or a zip of per-source CSVs)."""
    if b[:2] != b'PK':
        return [b]
    z = zipfile.ZipFile(io.BytesIO(b))
    return [z.read(n) for n in z.namelist() if n.endswith('.csv')]


def xp_spectra(gaia, cache_dir, *, batch=50, mode='auto', workers=4):
    """{source_id: (flux, flux_error)} on XP_GRID_NM (W m^-2 nm^-1).

    mode auto: gaiaxpy if importable (every has_xp_continuous star), else the
    archive's sampled spectra (has_xp_sampled only); 'none' skips XP."""
    if mode == 'none' or gaia.empty:
        return {}
    try:
        import gaiaxpy          # noqa: F401
        have_xpy = True
    except ImportError:
        have_xpy = False
    if mode == 'continuous' and not have_xpy:
        raise SystemExit('[roman_seds] --xp continuous needs gaiaxpy (pip install gaiaxpy)')
    use_cont = have_xpy and mode in ('auto', 'continuous')
    col = 'has_xp_continuous' if use_cont else 'has_xp_sampled'
    flag = gaia[col].astype(str).str.lower().isin(('true', '1'))
    ids = np.sort(gaia.loc[flag, 'source_id'].to_numpy(np.int64))
    if not use_cont:
        n_cont = int(gaia['has_xp_continuous'].astype(str).str.lower().isin(('true', '1')).sum())
        _log(f'gaiaxpy not installed: XP for the {len(ids)} stars with archive-sampled '
             f'spectra only ({n_cont} have XP coefficients; pip install gaiaxpy for them)')
    xp_dir = os.path.join(cache_dir, 'xp')
    os.makedirs(xp_dir, exist_ok=True)
    kind = 'XP_CONTINUOUS' if use_cont else 'XP_SAMPLED'
    t0 = time.time()
    # cache: one npz per downloaded batch (+ the ids asked for, found or not)
    out, asked = {}, set()
    for p in sorted(glob.glob(os.path.join(xp_dir, f'{kind.lower()}_*.npz'))):
        z = np.load(p)
        asked.update(int(v) for v in (z['requested'] if 'requested' in z else z['source_id']))
        for sid, f, e in zip(z['source_id'], z['flux'], z['flux_error']):
            out[int(sid)] = (f, e)
    need = np.array([i for i in ids if int(i) not in asked], np.int64)
    todo = [need[i:i + batch] for i in range(0, len(need), batch)]
    if todo:
        _log(f'XP {kind.lower()}: {len(ids)} stars, {len(need)} to download in {len(todo)} '
             f'batches ({workers} at a time; ~2-5 s per star, cached)')

    def fetch(c):             # network in threads; gaiaxpy in this thread only
        return c, _datalink(c, kind)
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(max(1, workers)) as ex:
        for k, (c, raw) in enumerate(ex.map(fetch, todo)):
            p = os.path.join(xp_dir, f'{kind.lower()}_{c[0]}_{c[-1]}_{len(c)}.npz')
            sid, flux, err = _calibrate(raw, xp_dir, p) if use_cont else _sampled(raw)
            np.savez_compressed(p, source_id=sid, flux=flux, flux_error=err, requested=c)
            for i, f, e in zip(sid, flux, err):
                out[int(i)] = (f, e)
            _log(f'XP {kind.lower()}: batch {k + 1} of {len(todo)} ({time.time() - t0:.0f} s)')
    keep = set(int(i) for i in ids)
    return {k: v for k, v in out.items() if k in keep}


def _calibrate(raw, tmp_dir, tag):
    """gaiaxpy calibrate on a DataLink XP_CONTINUOUS CSV -> (ids, flux, err)."""
    from gaiaxpy import calibrate
    texts = _csv_bytes(raw)
    path = os.path.join(tmp_dir, f'_{os.path.basename(tag)}.csv')
    with open(path, 'wb') as fh:
        fh.write(texts[0])
        for t in texts[1:]:
            fh.write(t.split(b'\n', 1)[1])
    # truncation drops the poorly constrained basis functions: no ringing in
    # faint (G ~ 17.5) spectra
    df, _ = calibrate(path, sampling=XP_GRID_NM, truncation=True, save_file=False)
    import gzip
    with open(path, 'rb') as fh, gzip.open(tag[:-4] + '.csv.gz', 'wb') as gz:
        gz.write(fh.read())          # the coefficients, to recalibrate offline
    os.remove(path)
    return (df['source_id'].to_numpy(np.int64), np.vstack(df['flux'].to_numpy()),
            np.vstack(df['flux_error'].to_numpy()))


def _sampled(raw):
    """DataLink XP_SAMPLED (long CSV: source_id, wavelength, flux, flux_error)."""
    import pandas as pd
    parts = [pd.read_csv(io.BytesIO(t)) for t in _csv_bytes(raw)]
    if not parts:
        return np.array([], np.int64), np.zeros((0, XP_GRID_NM.size)), np.zeros((0, XP_GRID_NM.size))
    d = pd.concat(parts, ignore_index=True)
    ids, flux, err = [], [], []
    for s, g in d.groupby('source_id'):
        g = g.sort_values('wavelength')
        ids.append(int(s))
        flux.append(np.interp(XP_GRID_NM, g['wavelength'], g['flux']))
        err.append(np.interp(XP_GRID_NM, g['wavelength'], g['flux_error']))
    return np.array(ids, np.int64), np.array(flux), np.array(err)


# ---------------------------------------------------------------------------
# SEDs
# ---------------------------------------------------------------------------

def _mag_points(row, bands):
    """[(pivot um, AB mag)] of the good bands in a survey dict."""
    pts = []
    for col, ecol, lam, off in bands.values():
        m, e = row.get(col), row.get(ecol)
        if m is not None and e is not None and np.isfinite(m) and np.isfinite(e) and e < MAX_ERR:
            pts.append((lam, float(m) + off))
    return pts


def roman_points(row, filters):
    import roman_ice
    pts = []
    for f in filters:
        m, e = row.get(f'{f.lower()}_mag'), row.get(f'{f.lower()}_mag_err')
        if m is not None and np.isfinite(m) and (e is None or not np.isfinite(e) or e < MAX_ERR):
            pts.append((roman_ice.PIVOT_UM[f], float(m)))
    return pts


def _interp_log(lam_um, x_um, y):
    """log F_nu (y) at lam_um, linear in log lambda, ends extended with the slope
    over the outermost 0.05 dex (clipped to |slope| <= 10)."""
    lx, lt = np.log10(x_um), np.log10(np.asarray(lam_um, float))
    out = np.interp(lt, lx, y)
    for side in (0, 1):
        if len(lx) < 2:
            break
        m = (lx <= lx[0] + 0.05) if side == 0 else (lx >= lx[-1] - 0.05)
        if m.sum() < 2:
            m = np.zeros(len(lx), bool)
            m[[0, 1] if side == 0 else [-2, -1]] = True
        s = np.clip(np.polyfit(lx[m], y[m], 1)[0], -10, 10)
        e = 0 if side == 0 else -1
        sel = lt < lx[0] if side == 0 else lt > lx[-1]
        out[sel] = y[e] + s * (lt[sel] - lx[e])
    return out


def build_sed(row, xp=None, filters=None):
    """(log10 F_nu [uJy] on LAM_UM, optical piece, near-IR piece, Roman shift).

    xp: (flux, flux_error) on XP_GRID_NM, or None."""
    import roman_ice
    filters = filters or roman_ice.SED_FILTERS
    rom = roman_points(row, filters)
    rom_opt = [p for p in rom if p[0] < SPLIT_UM]
    rom_nir = [p for p in rom if p[0] >= SPLIT_UM]
    # optical piece
    opt_x = opt_y = None
    if xp is not None:
        f, e = xp
        lam = XP_GRID_NM / 1e3
        m = (lam >= XP_UM[0]) & (lam <= XP_UM[1]) & (f > 0) & (f > XP_MIN_SNR * e)
        if m.sum() > 50:
            opt = 'xp'
            opt_x = lam[m]
            opt_y = np.log10(f[m] * XP_GRID_NM[m] ** 2 * FLAM_NM_TO_UJY)
    if opt_x is None:
        ps = [p for p in _mag_points(row, PS1)]
        opt, pts = ('ps1', ps) if len(ps) >= 2 else ('roman', rom_opt)
        opt_x = np.array([p[0] for p in pts])
        opt_y = (AB_UJY - np.array([p[1] for p in pts])) / 2.5
    # near-IR piece
    tm = _mag_points(row, TMASS)
    nir, pts = ('2mass', tm + _mag_points(row, WISE)) if len(tm) >= 2 else ('roman', rom_nir)
    nir_x = np.array([p[0] for p in pts])
    nir_y = (AB_UJY - np.array([p[1] for p in pts])) / 2.5
    # one piece from Roman, the other independent: put Roman on the other's scale
    shift = 0.0
    if (opt == 'roman') != (nir == 'roman') and len(opt_x) and len(nir_x):
        other_x = nir_x if opt == 'roman' else opt_x
        other_y = nir_y if opt == 'roman' else opt_y
        inside = [(lx, (AB_UJY - m) / 2.5) for lx, m in rom
                  if other_x.min() <= lx <= other_x.max()]
        if inside:
            d = [np.interp(np.log10(lx), np.log10(other_x), other_y) - y for lx, y in inside]
            shift = float(np.median(d))
            if opt == 'roman':
                opt_y = opt_y + shift
            else:
                nir_y = nir_y + shift
        else:       # can't be put on the same scale: extrapolate the measured part
            if opt == 'roman':
                opt, opt_x, opt_y = 'extrap', np.array([]), np.array([])
            else:
                nir, nir_x, nir_y = 'extrap', np.array([]), np.array([])
    x = np.concatenate([np.asarray(opt_x, float), np.asarray(nir_x, float)])
    y = np.concatenate([np.asarray(opt_y, float), np.asarray(nir_y, float)])
    if len(x) < 2:
        return None, opt, nir, shift
    o = np.argsort(x, kind='stable')
    x, y = x[o], y[o]
    keep = np.r_[True, np.diff(x) > 0]
    return _interp_log(LAM_UM, x[keep], y[keep]), opt, nir, -2.5 * shift


def synthetic_mags(logfnu, filters):
    """AB magnitude of each SED (rows of log10 F_nu in uJy on LAM_UM) per filter."""
    import roman_ice
    out = {}
    for f in filters:
        grid, w = roman_ice.band_weights(f)
        F = 10.0 ** np.array([np.interp(grid, LAM_UM, r) for r in np.atleast_2d(logfnu)])
        out[f] = AB_UJY - 2.5 * np.log10(F @ w)
    return out


def band_source(opt, nir, filt):
    """Piece that covers filter filt (by pivot)."""
    import roman_ice
    return opt if roman_ice.PIVOT_UM[filt] < SPLIT_UM else nir


def build_all(cat, arch, xp, filters=None):
    """(sources DataFrame, log10 F_nu array) for every catalog star."""
    import pandas as pd
    import roman_ice
    filters = filters or roman_ice.SED_FILTERS
    t = cat.copy()
    for name, df in arch.items():
        if df.empty:
            continue
        df = df.rename(columns={'source_id': 'gaia_source_id'})
        df['gaia_source_id'] = df['gaia_source_id'].astype('Int64')
        t = t.merge(df, on='gaia_source_id', how='left')
    rows = t.to_dict('records')
    logf = np.full((len(t), LAM_UM.size), np.nan, np.float32)
    opt, nir, shift = [], [], []
    for i, r in enumerate(rows):
        g = r.get('gaia_source_id')
        s = xp.get(int(g)) if g is not None and not pd.isna(g) else None
        y, o, n, sh = build_sed(r, s, filters)
        if y is not None:
            logf[i] = y
        opt.append(o if y is not None else 'none')
        nir.append(n if y is not None else 'none')
        shift.append(sh)
    t['optical'], t['nir'], t['roman_shift'] = opt, nir, shift
    t['has_xp'] = t['optical'].eq('xp')
    ok = np.isfinite(logf).all(axis=1)
    all_f = [f for f in roman_ice.PIVOT_UM if f'{f.lower()}_mag' in t]
    syn = synthetic_mags(np.where(ok[:, None], logf, 0.0), all_f)
    for f in all_f:
        s = np.where(ok, syn[f], np.nan)
        t[f'syn_{f.lower()}'] = s
        t[f'dmag_{f.lower()}'] = t[f'{f.lower()}_mag'] - s
        piece = np.array([band_source(o, n, f) for o, n in zip(opt, nir)])
        # F146 sits between pivots of either piece: independent when the near-IR is
        t[f'indep_{f.lower()}'] = ok & ~np.isin(piece, ('roman', 'none', 'extrap'))
    return t, logf


# ---------------------------------------------------------------------------
# Plots
# ---------------------------------------------------------------------------

def plot_seds(t, logf, path, *, title=''):
    import matplotlib.pyplot as plt
    # importing gaiaxpy turns on text.usetex (needs a LaTeX install)
    with plt.rc_context({'text.usetex': False}):
        _plot_seds(plt, t, logf, path, title=title)


def _plot_seds(plt, t, logf, path, *, title=''):
    import roman_catalog_plots as cp
    import roman_ice
    fig, axes = cp._grid(plt, 3, panel=(5.2, 3.8), ncols=3)
    ok = np.isfinite(logf).all(axis=1)
    # coverage per Roman magnitude
    ax = axes[0]
    mcol = next((c for c in ('f158_mag', 'f129_mag', 'f106_mag', 'f087_mag', 'f062_mag')
                 if c in t and t[c].notna().any()), None)
    if mcol:
        bins = np.arange(np.floor(t[mcol].min()), np.ceil(t[mcol].max()) + 0.5, 0.5)
        for lab, m, c in (('all stars', np.ones(len(t), bool), '0.7'),
                          ('Gaia match', t['gaia_source_id'].notna().to_numpy(), 'C0'),
                          ('2MASS near-IR', t['nir'].eq('2mass').to_numpy(), 'C2'),
                          ('PS1 optical', t['optical'].eq('ps1').to_numpy(), 'C3'),
                          ('Gaia XP spectrum', t['has_xp'].to_numpy(), 'C1')):
            ax.hist(t.loc[m, mcol], bins=bins, histtype='step', lw=1.5, color=c,
                    label=f'{lab} ({int(m.sum())})')
        ax.set_xlabel(mcol.split('_')[0].upper() + ' (AB)')
        ax.set_ylabel('stars')
        ax.legend(fontsize=8)
    ax.set_title('SED sources per magnitude')
    # SEDs per colour tercile, normalized at 1.58 um
    ax = axes[1]
    i158 = np.argmin(np.abs(LAM_UM - 1.577))
    if ok.any():
        norm = logf[ok] - logf[ok][:, [i158]]
        col = norm[:, np.argmin(np.abs(LAM_UM - 0.62))] - norm[:, np.argmin(np.abs(LAM_UM - 2.1))]
        # col = log F_nu(0.62) - log F_nu(2.1): large = blue
        edges = np.quantile(col, [1, 2 / 3, 1 / 3, 0])
        for k, (c, lab) in enumerate(zip(('C0', 'C1', 'C3'), ('bluest', 'middle', 'reddest'))):
            m = (col <= edges[k]) & (col >= edges[k + 1])
            if not m.any():
                continue
            lo, med, hi = np.percentile(norm[m], [16, 50, 84], axis=0)
            ax.fill_between(LAM_UM, lo, hi, color=c, alpha=0.2, lw=0)
            ax.plot(LAM_UM, med, color=c, lw=1.5, label=f'{lab} third ({int(m.sum())})')
        for f, lam in roman_ice.PIVOT_UM.items():
            ax.axvline(lam, color='0.5', lw=0.5, ls=':')
        ax.set_xscale('log')
        ax.set_xlabel('wavelength (um)')
        ax.set_ylabel('log10 F_nu / F_nu(1.58 um)')
        ax.legend(fontsize=8)
    ax.set_title('Median SED (16-84 %)')
    # zeropoint check: catalog - synthetic where the SED is independent
    ax = axes[2]
    fs = [f for f in roman_ice.PIVOT_UM if f'dmag_{f.lower()}' in t]
    for k, f in enumerate(fs):
        m = t[f'indep_{f.lower()}'].to_numpy(bool) & t[f'dmag_{f.lower()}'].notna().to_numpy()
        if m.sum() < 3:
            continue
        d = t.loc[m, f'dmag_{f.lower()}'].to_numpy()
        q = np.percentile(d, [16, 50, 84])
        ax.errorbar(roman_ice.PIVOT_UM[f], q[1], yerr=[[q[1] - q[0]], [q[2] - q[1]]], fmt='o',
                    color='C0', capsize=3)
        ax.annotate(f'{f}\n{q[1]:+.3f}\nN={m.sum()}', (roman_ice.PIVOT_UM[f], q[2]),
                    fontsize=7, ha='center', va='bottom')
    ax.axhline(0, color='0.5', lw=0.8)
    lo, hi = ax.get_ylim()
    ax.set_ylim(min(lo, -0.1), hi + 0.25 * (hi - lo))
    ax.set_xscale('log')
    ax.set_xlabel('pivot (um)')
    ax.set_ylabel('catalog - synthetic from SED (mag)')
    ax.set_title('Zeropoint check (SED not from Roman)')
    for a in axes[3:]:
        a.set_visible(False)
    fig.suptitle(title or 'Measured SEDs')
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Reading the SED file (roman-ice --ice-sed measured)
# ---------------------------------------------------------------------------

def load_seds(path):
    """(lam_um, {roman_source_id: row index}, log10 F_nu array, optical, nir) from
    a roman-seds .npz; rows without a usable SED are left out."""
    z = np.load(path, allow_pickle=False)
    logf = z['logfnu'].astype(float) if 'logfnu' in z else np.log10(z['fnu_ujy'].astype(float))
    ok = np.isfinite(logf).all(axis=1)
    ids = z['roman_source_id'][ok].astype(str)
    return (z['lam_um'], {s: i for i, s in enumerate(ids)}, logf[ok],
            z['optical'][ok].astype(str), z['nir'][ok].astype(str))


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def run(path, *, stars=None, out_dir=None, xp_mode='auto', xp_batch=DATALINK_MAX_IDS,
        xp_workers=4, refresh=False,
        plot=True, classes=('star',)):
    import pandas as pd
    import roman_ice
    cat, cat_path, prog_out = read_catalog(path, stars, classes)
    prefix = catalog_prefix(cat_path)
    if out_dir is None:
        prog = os.path.dirname(os.path.dirname(os.path.abspath(cat_path)))
        out_dir = (os.path.join(prog, 'analysis', 'seds')
                   if os.path.basename(os.path.dirname(os.path.abspath(cat_path))) == 'catalog'
                   else os.path.dirname(os.path.abspath(cat_path)))
    os.makedirs(out_dir, exist_ok=True)
    cache = os.path.join(out_dir, 'cache')
    ids = cat['gaia_source_id'].dropna().astype('int64').to_numpy()
    _log(f'{len(cat)} stars, {len(ids)} with a Gaia DR3 source_id')
    arch = query_archive(ids, cache, refresh=refresh) if len(ids) else {}
    gaia = arch.get('gaia', pd.DataFrame())
    if not gaia.empty:          # the cache can hold stars of earlier runs
        gaia = gaia[gaia['source_id'].isin(set(ids))]
    xp = (xp_spectra(gaia, cache, batch=xp_batch, mode=xp_mode, workers=xp_workers)
          if len(ids) else {})
    t, logf = build_all(cat, arch, xp)
    ok = np.isfinite(logf).all(axis=1)
    _log(f'SEDs for {ok.sum()} of {len(t)} stars: optical ' + ', '.join(
        f'{k} {v}' for k, v in t.loc[ok, 'optical'].value_counts().items()) + '; near-IR '
        + ', '.join(f'{k} {v}' for k, v in t.loc[ok, 'nir'].value_counts().items()))
    out = lambda s: os.path.join(out_dir, f'{prefix}_{s}')    # noqa: E731
    np.savez_compressed(
        out('seds.npz'), lam_um=LAM_UM, roman_source_id=_ustr(t['roman_source_id']),
        gaia_source_id=t['gaia_source_id'].fillna(-1).astype('int64').to_numpy(),
        logfnu=logf, optical=_ustr(t['optical']), nir=_ustr(t['nir']))
    t.to_csv(out('sed_sources.csv'), index=False, float_format='%.5g')
    _log(f'wrote {out("seds.npz")}, {out("sed_sources.csv")}')
    for f in roman_ice.PIVOT_UM:
        c = f'dmag_{f.lower()}'
        if c in t:
            m = t[f'indep_{f.lower()}'] & t[c].notna()
            if m.sum() >= 3:
                d = t.loc[m, c]
                _log(f'{f}: catalog - synthetic {d.median():+.3f} mag '
                     f'(1.48 MAD {1.4826 * (d - d.median()).abs().median():.3f}, N {int(m.sum())})')
    if plot:
        plot_seds(t, logf, out('seds.png'), title=f'{prefix}: measured SEDs')
        _log(f'wrote {out("seds.png")}')
    return t, logf


def _ustr(col):
    """Fixed-width unicode array (np.load without pickle can't read objects)."""
    return np.array([str(v) for v in col], dtype=str)


def build_parser():
    ap = argparse.ArgumentParser(
        prog='roman-seds',
        description='Measured SEDs (Gaia XP + 2MASS/AllWISE/PS1 via the Gaia DR3 match, '
                    'Roman magnitudes as fallback) for the stars of a roman-catalog catalog, '
                    'for roman-ice --ice-sed measured.',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument('path', help='roman-catalog catalog file, its catalog/ folder or the '
                                 'program folder')
    ap.add_argument('--stars', default=None, metavar='CSV',
                    help='Only these stars: a CSV with roman_source_id (roman-trend '
                         '{prefix}_star_colors.csv or a --sources list); default: every '
                         'catalog source with class star')
    ap.add_argument('--out-dir', default=None,
                    help='Output folder (default PROGRAM/analysis/seds)')
    ap.add_argument('--xp', dest='xp_mode', choices=('auto', 'continuous', 'sampled', 'none'),
                    default='auto',
                    help='Gaia XP spectra: continuous = every star with XP coefficients '
                         '(needs gaiaxpy), sampled = archive-sampled ones only, auto = '
                         'continuous when gaiaxpy is installed')
    ap.add_argument('--xp-batch', type=int, default=DATALINK_MAX_IDS,
                    help='Stars per Gaia DataLink request (cached per batch; the archive '
                         'allows 50 without a login)')
    ap.add_argument('--xp-workers', type=int, default=4,
                    help='Gaia DataLink requests at a time')
    ap.add_argument('--refresh', action='store_true', help='Ignore the cached archive tables')
    ap.add_argument('--no-plot', action='store_true')
    return ap


@roman_cmdlog.logged('roman-seds')
def main(argv=None):
    import matplotlib
    matplotlib.use('Agg')
    args = build_parser().parse_args(argv)
    run(args.path, stars=args.stars, out_dir=args.out_dir, xp_mode=args.xp_mode,
        xp_batch=args.xp_batch, xp_workers=args.xp_workers,
        refresh=args.refresh, plot=not args.no_plot)
    return 0


if __name__ == '__main__':
    sys.exit(main())
