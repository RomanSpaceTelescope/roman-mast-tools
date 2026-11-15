#!/usr/bin/env python
"""Fill the gaps in a roman-catalog program catalog with forced photometry.

roman-catalog merges what roman-phot detected in each exposure, so a source
has a flux only where it was detected: a faint star seen in F158 has no F062
flux, a source near the threshold drops in and out between repeats. This
second pass runs once the whole program is processed. It takes the finished
catalog, works out which exposure + SCA covers each source, re-streams those
SCAs from MAST (one more download of each), and measures every catalog source
at its catalog position, detected there or not:

  - aperture: roman-phot's point-source aperture, sky annulus and aperture
    correction, on roman-phot's own background-subtracted image
  - ePSF: a flux-only fit of the exposure's own ePSF ({exp}_sca{NN}_epsf.fits)
    at the fixed position, scaled like roman-phot's ePSF fluxes
    (psf_flux_scale in its summary) and then tied to the blind ePSF fluxes
    of the same stars in the same file (a fixed position reads ~0.5 % low)

Stars take the ePSF flux (aperture where the fit fails); galaxies take the
aperture flux times their own Kron/aperture ratio from the exposures where
they were detected, so both land on the scale of the blind catalog. The gaps
in the per-exposure columns are filled with these, and per-filter forced
means (every covering exposure, detected or not) are added.

Both measurements are also made on data + dumo, the uniform-weight ramp fit
in every L2 file (roman_dumo; cosmic rays on JUMP_DET pixels handled as in
roman-phot, `--dumo-jumps`). The filled catalog then has the four means
{filter}_forced_{aper,psf,aper_dumo,psf_dumo}_flux (every source, aperture
not Kron-scaled), and the long table flux_aper_dumo / flux_psf_dumo.
`--no-dumo` skips it (one array fewer to download).

Each SCA file is one unit with its own output file, so units run in
parallel threads (`--workers`) or spread over a SLURM array (`--task`,
`--slurm-array`), with no shared state; `--merge` then builds the tables.

Usage
-----
    roman-catalog /data/phot/01062                      # first: the blind catalog
    roman-catalog-force /data/phot/01062 --plan         # what would be streamed
    roman-catalog-force /data/phot/01062                # stream, measure, merge

    # SLURM: one array over the SCA files, then the merge
    roman-catalog-force /data/phot/01062 --plan         # prints N units
    sbatch --array=0-63 slurm/run_tool.sbatch roman-catalog-force /data/phot/01062 --slurm-array
    sbatch --dependency=afterany:JOBID slurm/run_tool.sbatch roman-catalog-force \\
        /data/phot/01062 --merge

    # Outputs in PROGRAM_DIR/catalog/forced/ (prefix = the catalog's):
    #   {prefix}_catalog_forced.csv   the catalog, gaps filled + {filter}_forced_* means
    #   {prefix}_forced.csv           one row per (source, covering exposure)
    #   {prefix}_forced_scas.csv      per SCA file: WCS shift, checks vs the blind fluxes
    #   parts/                        one file per SCA file (resume: done ones are skipped)
"""

import argparse
import glob
import json
import os
import sys
import threading
import time
from dataclasses import dataclass, field

import numpy as np

import roman_cmdlog

AB_UJY_ZP = 23.9
_PIX_ARCSEC = 0.11
_MISSIONS_LOCK = threading.Lock()

# roman-phot's defaults (roman_phot.DEFAULT_PHOT_PARAMS); --fwhm/--aper/... there.
FWHM_PIX = 1.5
AP_RADIUS_FWHM = 2.5
ANN_INNER_FWHM = 10.0
ANN_OUTER_FWHM = 15.0

MAX_SHIFT_PIX = 2.0         # blind-vs-catalog pairs used for the per-SCA shift
MIN_SHIFT_PAIRS = 5
SOURCE_MASK_NSIGMA = 3.0    # pixels above this many sky rms belong to a source
CHECK_SNR_MIN = 50.0        # blind detections used for the forced/blind checks
KRON_SNR_MIN = 10.0         # galaxy detections used for the Kron/aperture ratio
MIN_PSF_CAL_STARS = 10      # stars needed to tie the forced ePSF flux to the blind one


def _log(msg):
    print(f'[roman_catalog_force] {msg}', file=sys.stderr)


# ---------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------

def _read(path, names=None):
    from roman_catalog import _read_csv
    return _read_csv(path, names)


def _arr(t, name, dtype=float, fill=np.nan):
    """Column `name` of an astropy Table as a plain array (masked -> fill)."""
    if name not in t.colnames:
        return np.full(len(t), fill, dtype=dtype)
    c = t[name]
    return np.asarray(c.filled(fill) if hasattr(c, 'filled') else c, dtype=dtype)


def _index_of(keys, query):
    """Position of each `query` value in `keys` (-1 where absent)."""
    keys, query = np.asarray(keys), np.asarray(query)
    if len(keys) == 0:
        return np.full(len(query), -1, np.int64)
    order = np.argsort(keys, kind='stable')
    pos = np.clip(np.searchsorted(keys[order], query), 0, len(keys) - 1)
    return np.where(keys[order][pos] == query, order[pos], -1)


def find_catalog(cat_dir, name=None):
    """{prefix}_catalog.csv in `cat_dir` (the only one, unless `name` is given)."""
    if name:
        path = os.path.join(cat_dir, f'{name}_catalog.csv')
        return (name, path) if os.path.exists(path) else (None, None)
    paths = sorted(p for p in glob.glob(os.path.join(cat_dir, '*_catalog.csv')))
    if len(paths) != 1:
        return None, None
    return os.path.basename(paths[0])[:-len('_catalog.csv')], paths[0]


@dataclass
class Inputs:
    prefix: str
    catalog: object                 # astropy Table (the roman-catalog table)
    exps: list                      # roman_catalog.ExposureCatalogs, in exposures-table order
    det: dict                       # detection arrays: src, exp, sca, kind, catalog_id, ...
    psf_scale: dict = field(default_factory=dict)   # (exp, sca) -> roman-phot psf_flux_scale
    epsf_source: dict = field(default_factory=dict)  # (exp, sca) -> 'exposure' / 'library'

    @property
    def ra(self):
        return _arr(self.catalog, 'ra')

    @property
    def dec(self):
        return _arr(self.catalog, 'dec')


DET_CHUNK_BYTES = 200_000_000   # astropy parses ~5x the text size: read the detections in pieces


def _read_detections(det_path, source_ids, exp_labels):
    """Detection arrays (src/exp = row in the catalog / exposures table) of
    {prefix}_detections.csv, read DET_CHUNK_BYTES of text at a time (whole,
    the 2.4 GB 1043 file took 11 GB to parse); rows of unknown sources or
    exposures dropped."""
    from astropy.table import Table
    names = ['roman_source_id', 'exp_label', 'sca', 'kind', 'catalog_id', 'x', 'y',
             'flux', 'flux_err', 'flux_method']
    with open(det_path) as f:
        header = f.readline().strip().split(',')
    keep_names = [n for n in names if n in header]
    if os.path.getsize(det_path) > DET_CHUNK_BYTES:
        from astropy.io import ascii
        chunks = ascii.read(det_path, format='csv', include_names=keep_names, guess=False,
                            fast_reader={'chunk_size': DET_CHUNK_BYTES,
                                         'chunk_generator': True})
    else:
        chunks = [Table.read(det_path, format='ascii.csv', include_names=keep_names,
                             fast_reader=True)]
    pieces = []
    for t in chunks:
        d = dict(src=_index_of(source_ids, np.asarray(t['roman_source_id'], str)),
                 exp=_index_of(exp_labels, np.asarray(t['exp_label'], str)))
        keep = (d['src'] >= 0) & (d['exp'] >= 0)
        d = {k: v[keep] for k, v in d.items()}
        d['sca'] = _arr(t, 'sca', int, -1)[keep]
        d['catalog_id'] = _arr(t, 'catalog_id', np.int64, -1)[keep]
        d['kind'] = np.asarray(_arr(t, 'kind', 'U12', ''), str)[keep]
        d['method'] = np.asarray(_arr(t, 'flux_method', 'U4', ''), str)[keep]
        for k in ('x', 'y', 'flux', 'flux_err'):
            d[k] = _arr(t, k)[keep]
        pieces.append(d)
        del t
    det = {}
    for k in list(pieces[0]):
        det[k] = np.concatenate([p.pop(k) for p in pieces])
    return det


def load_inputs(program_dir, cat_dir, prefix, cat_path):
    from astropy.table import Table
    import roman_catalog
    det_path = os.path.join(cat_dir, f'{prefix}_detections.csv')
    exp_path = os.path.join(cat_dir, f'{prefix}_exposures.csv')
    if not os.path.exists(det_path) or not os.path.exists(exp_path):
        raise SystemExit(f'[roman_catalog_force] need {prefix}_detections.csv and '
                         f'{prefix}_exposures.csv next to the catalog (roman-catalog '
                         f'without --no-detections)')
    cat = Table.read(cat_path, format='ascii.csv', fast_reader=True)
    labels = [str(v) for v in _read(exp_path, ['exp_label'])['exp_label']]
    if not os.path.isdir(program_dir):
        raise SystemExit(f'[roman_catalog_force] program folder {program_dir!r} does not exist '
                         f'(relative to {os.getcwd()})')
    found = {e.label: e for e in roman_catalog.find_exposures([program_dir])}
    missing = [lab for lab in labels if lab not in found]
    if missing:
        _log(f'WARNING {len(missing)} catalog exposure(s) have no roman-phot folder under '
             f'{program_dir}; they are left out: {", ".join(missing[:4])}'
             f'{" ..." if len(missing) > 4 else ""}')
    exps = [found[lab] for lab in labels if lab in found]
    det = _read_detections(det_path, np.asarray(cat['roman_source_id'], str),
                           np.array([e.label for e in exps]))
    inp = Inputs(prefix=prefix, catalog=cat, exps=exps, det=det)
    for i, e in enumerate(exps):
        s = _read(os.path.join(e.path, f'{e.label}_summary.csv'),
                  ['sca', 'psf_flux_scale', 'epsf_source'])
        src = _arr(s, 'epsf_source', 'U16', '')
        for sca, scale, es in zip(_arr(s, 'sca', int, -1), _arr(s, 'psf_flux_scale'), src):
            inp.psf_scale[(i, int(sca))] = float(scale)
            inp.epsf_source[(i, int(sca))] = str(es) or 'exposure'
    return inp


# ---------------------------------------------------------------------------
# Plan: which SCA file covers which source
# ---------------------------------------------------------------------------

@dataclass
class Unit:
    exp: int
    sca: int
    idx: np.ndarray                 # catalog rows on this SCA (by the sky->pixel map)

    def name(self, exps):
        return f'{exps[self.exp].label}_sca{self.sca:02d}'


def cal_filename(exp_label, sca):
    """MAST per-SCA cal filename of a roman-phot exposure label."""
    return f'r{exp_label[:19]}_{exp_label[20:24]}_wfi{sca:02d}_{exp_label[25:]}_cal.asdf'


def _pixel_maps(e):
    """sca -> roman_ext_vet._PixelMap fitted to the exposure's point sources."""
    import roman_ext_vet
    path = os.path.join(e.path, f'{e.label}_point_sources.csv')
    if not os.path.exists(path):
        return {}
    t = _read(path, ['sca', 'x', 'y', 'ra', 'dec'])
    sca = _arr(t, 'sca', int, -1)
    x, y, ra, dec = (_arr(t, k) for k in ('x', 'y', 'ra', 'dec'))
    ok = np.isfinite(x) & np.isfinite(y) & np.isfinite(ra) & np.isfinite(dec)
    maps = {}
    for s in np.unique(sca[ok]):
        m = ok & (sca == s)
        pm = roman_ext_vet._PixelMap.fit(x[m], y[m], ra[m], dec[m])
        if pm is not None:
            maps[int(s)] = pm
    return maps


def plan(inp, *, scas=None, filters=None, margin=-4.0):
    """One Unit per (exposure, SCA) with at least one catalog source on it.

    The cubic sky->pixel maps (good to ~0.1 px) only pick the files; the
    positions come from each file's own WCS. A negative margin keeps
    sources just off the edge (they are flagged `edge` when measured).
    """
    import roman_ext_vet
    from types import SimpleNamespace
    ra, dec = inp.ra, inp.dec
    xyz = roman_ext_vet._unit(ra, dec)
    filters = {f.lower() for f in filters} if filters else None
    units = []
    for i, e in enumerate(inp.exps):
        if filters and e.filter not in filters:
            continue
        maps = _pixel_maps(e)
        if scas:
            maps = {s: m for s, m in maps.items() if s in scas}
        sca, _, _ = roman_ext_vet.project(SimpleNamespace(maps=maps), xyz, ra, dec, margin)
        for s in np.unique(sca[sca >= 0]):
            units.append(Unit(exp=i, sca=int(s), idx=np.flatnonzero(sca == s)))
    return units


# ---------------------------------------------------------------------------
# Measuring one SCA file
# ---------------------------------------------------------------------------

def _missions(server, fresh=False):
    import roman_phot
    with _MISSIONS_LOCK:
        return roman_phot._worker_missions(server, fresh=fresh)


def stream_sca(filename, sca, *, server=None, missions=None, retries=2, dumo=False):
    """roman_phot._arrays_from_dm of one SCA file (MAST, or `missions` = LocalMissions);
    `dumo` fetches the dumo array too."""
    import roman_fits
    import roman_phot
    from roman_mast import close_streams
    dm = None
    for attempt in range(retries + 1):
        try:
            m = missions or _missions(server, fresh=(attempt > 0 and attempt == retries))
            _, dm = roman_fits._stream_one_sca(sca, filename, m, {},
                                               extra_attrs=('dumo',) if dumo else ())
        except Exception as exc:
            _log(f'{filename}: {type(exc).__name__}: {exc}')
            dm = None
        if dm is not None:
            break
        if attempt < retries:
            time.sleep(2.0 * (attempt + 1))
    if dm is None:
        return None
    try:
        return roman_phot._arrays_from_dm(dm, sca, dumo=dumo)
    finally:
        close_streams({sca: dm})
        del dm


def _nearest_median(xq, yq, x, y, v, k=8, default=1.0):
    """Median of `v` over the k nearest (x, y) to each query point."""
    from scipy.spatial import cKDTree
    ok = np.isfinite(x) & np.isfinite(y) & np.isfinite(v)
    if ok.sum() == 0:
        return np.full(len(xq), default)
    k = int(min(k, ok.sum()))
    _, j = cKDTree(np.column_stack([x[ok], y[ok]])).query(np.column_stack([xq, yq]), k=k)
    return np.median(np.asarray(v[ok])[np.reshape(j, (len(xq), k))], axis=1)


def _disk_fraction(mask, x, y, r):
    """Fraction of the pixels within r of (x, y) that are set in `mask` (off-image counts)."""
    ny, nx = mask.shape
    k = np.arange(-int(np.ceil(r)), int(np.ceil(r)) + 1)
    oy, ox = (a.ravel() for a in np.meshgrid(k, k, indexing='ij'))
    xi, yi = np.round(x).astype(int), np.round(y).astype(int)
    px, py = xi[:, None] + ox[None, :], yi[:, None] + oy[None, :]
    inside_r = np.hypot(px - x[:, None], py - y[:, None]) <= r
    on = (px >= 0) & (px < nx) & (py >= 0) & (py < ny)
    bad = np.where(on, mask[np.clip(py, 0, ny - 1), np.clip(px, 0, nx - 1)], True)
    return (bad & inside_r).sum(1) / np.maximum(inside_r.sum(1), 1)


def measure_sca(a, ra, dec, *, blind, ap_corr_tab, epsf, psf_scale, zp, grid=None,
                fwhm=FWHM_PIX, dumo_opts=None):
    """Forced aperture + ePSF fluxes at (ra, dec) on one SCA's arrays.

    `blind` (dict of arrays, one per unit source; NaN where not detected
    here): the source's blind point-detection x, y, aperture flux and final
    flux (uJy), used for the per-SCA position shift and the checks.
    `ap_corr_tab` (x, y, ap_corr) from the point catalog. `epsf` (array,
    oversampling) or None. Fluxes come out in uJy. Returns (columns, info).
    With `dumo_opts` (roman_dumo.uniform_delta keywords) and a['dumo'], the
    same two measurements on data + dumo: flux_aper_dumo, flux_psf_dumo.
    """
    from astropy.wcs import WCS
    from scipy import ndimage
    import roman_epsf
    from roman_photometry import aperture_photometry_robust
    from roman_pointext_demo import build_masks_and_background

    t0 = time.time()
    conv = a['photcal'] or 1.0
    data = a['data'] * conv
    err = a['err'] * conv if a['err'] is not None else None
    if err is None:                     # as roman-phot does without an ERR array
        from astropy.stats import sigma_clipped_stats
        good = (a['dq'] == 0) if a['dq'] is not None else np.isfinite(data)
        _, _, rms = sigma_clipped_stats(data[good], sigma=5)
        err = np.sqrt(np.maximum(data, 0.0) + float(rms) ** 2).astype(np.float32)
    img = {'data': data, 'err': err, 'dq': a['dq'], 'detector': a['detector'],
           'filter': a['filter_name'], 'start_time': a['start_time'],
           'pixel_area': a['pixel_area']}
    bkgd = build_masks_and_background(img, sat_dilate=8, hot_pixels=True, crowded=True)
    delta = dumo_info = None
    if dumo_opts is not None and a.get('dumo') is not None:
        import roman_dumo
        delta, jump, replaced = roman_dumo.uniform_delta(data, a['dumo'] * conv, a['dq'], err,
                                                         signal=bkgd['data_sub'], **dumo_opts)
        dumo_info = roman_dumo.summary(data, delta, jump, replaced, good=~bkgd['full_bad'])
        del jump, replaced
    del data, img
    data_sub = bkgd['data_sub']
    ny, nx = data_sub.shape
    t_bkg = time.time() - t0

    x, y = WCS(a['wcs_hdr']).world_to_pixel_values(np.asarray(ra, float),
                                                     np.asarray(dec, float))
    x, y = np.atleast_1d(x).astype(float), np.atleast_1d(y).astype(float)
    # The catalog position is a mean over exposures; take out this SCA's
    # median offset to its own blind point detections (WCS differences).
    with np.errstate(invalid='ignore'):
        ddx, ddy = blind['x'] - x, blind['y'] - y
        pair = np.isfinite(ddx) & (np.hypot(ddx, ddy) < MAX_SHIFT_PIX)
    shift = (float(np.median(ddx[pair])), float(np.median(ddy[pair]))) \
        if pair.sum() >= MIN_SHIFT_PAIRS else (0.0, 0.0)
    x, y = x + shift[0], y + shift[1]

    r_ap = AP_RADIUS_FWHM * fwhm
    on = (x > -0.5) & (x < nx - 0.5) & (y > -0.5) & (y < ny - 0.5)
    edge = ~((x >= r_ap) & (x <= nx - 1 - r_ap) & (y >= r_ap) & (y <= ny - 1 - r_ap))
    n = len(x)
    cols = {k: np.full(n, np.nan) for k in ('x', 'y', 'bad_frac', 'flux_aper', 'flux_aper_err',
                                            'ap_corr', 'flux_psf', 'flux_psf_err', 'psf_chi2r',
                                            'psf_masked')}
    if delta is not None:
        cols.update({k: np.full(n, np.nan) for k in _PART_DUMO})
    cols['on'] = on
    cols['edge'] = edge
    cols['psf_ok'] = np.zeros(n, bool)
    cols['x'], cols['y'] = x, y
    to_ujy = 10.0 ** ((AB_UJY_ZP - zp) / 2.5) if np.isfinite(zp) else np.nan

    # Sources (detected or not) in the sky annulus and next to a PSF fit:
    # everything above SOURCE_MASK_NSIGMA x the sky rms, as segments.
    above = (data_sub > SOURCE_MASK_NSIGMA * bkgd['rms_med']) & ~bkgd['full_bad']
    above = ndimage.binary_opening(above)          # single noise pixels out
    segm, _ = ndimage.label(above)
    src_mask = ndimage.binary_dilation(above, iterations=3)
    del above

    m = np.flatnonzero(on)
    if len(m):
        pos = np.column_stack([x[m], y[m]])
        ph = aperture_photometry_robust(
            data_sub, err, pos, np.zeros(len(m), int), r_aperture=r_ap,
            r_annulus_in=ANN_INNER_FWHM * fwhm, r_annulus_out=ANN_OUTER_FWHM * fwhm,
            bad_mask=bkgd['full_bad'], global_source_mask=src_mask)
        apc = _nearest_median(x[m], y[m], *ap_corr_tab)
        cols['ap_corr'][m] = apc
        cols['flux_aper'][m] = np.asarray(ph['flux_bkgsub'], float) * apc * to_ujy
        cols['flux_aper_err'][m] = np.asarray(ph['flux_err'], float) * apc * to_ujy
        cols['bad_frac'][m] = _disk_fraction(bkgd['full_bad'], x[m], y[m], r_ap)
        u_sub = data_sub + delta if delta is not None else None
        del delta
        if u_sub is not None:
            ph = aperture_photometry_robust(
                u_sub, err, pos, np.zeros(len(m), int), r_aperture=r_ap,
                r_annulus_in=ANN_INNER_FWHM * fwhm, r_annulus_out=ANN_OUTER_FWHM * fwhm,
                bad_mask=bkgd['full_bad'], global_source_mask=src_mask)
            cols['flux_aper_dumo'][m] = np.asarray(ph['flux_bkgsub'], float) * apc * to_ujy
            cols['flux_aper_dumo_err'][m] = np.asarray(ph['flux_err'], float) * apc * to_ujy
        if (epsf is not None or grid is not None) and np.isfinite(psf_scale):
            bad = bkgd['bad_mask'] if bkgd.get('hot_mask') is None else (
                bkgd['bad_mask'] | bkgd['hot_mask'])
            mask, saturated = roman_epsf.psf_fit_mask(a['dq'], bad)
            xi = np.clip(np.round(x[m]).astype(int), 0, nx - 1)
            yi = np.clip(np.round(y[m]).astype(int), 0, ny - 1)
            for img_, suffix in ((data_sub, ''), (u_sub, '_dumo')):
                if img_ is None:
                    continue
                r = roman_epsf.psf_photometry(
                    x[m], y[m], img_, err, mask, None if epsf is None else epsf[0],
                    None if epsf is None else epsf[1], labels=segm[yi, xi], segm=segm,
                    saturated=saturated, fixed=True,
                    psf_for=None if grid is None else grid.at)
                # data: as before (psf_ok says whether to use it); data +
                # dumo: NaN unless both fits worked.
                ok = (np.ones(len(m), bool) if not suffix
                      else r['ok'] & cols['psf_ok'][m])
                cols[f'flux_psf{suffix}'][m] = np.where(ok, psf_scale * r['flux'] * to_ujy,
                                                        np.nan)
                cols[f'flux_psf{suffix}_err'][m] = np.where(
                    ok, psf_scale * r['flux_err'] * to_ujy, np.nan)
                if not suffix:
                    cols['psf_chi2r'][m] = r['chi2r']
                    cols['psf_masked'][m] = r['masked']
                    cols['psf_ok'][m] = r['ok']
        del u_sub

    # Checks against the blind fluxes of the same stars in the same file.
    info = dict(shift_x=shift[0], shift_y=shift[1], n_shift_pairs=int(pair.sum()),
                n_sources=int(n), n_on=int(on.sum()), t_background=round(t_bkg, 2),
                psf_scale=psf_scale, zp_ab=zp, **(dumo_info or {}))
    with np.errstate(invalid='ignore', divide='ignore'):
        clean = pair & ~edge & (cols['bad_frac'] == 0) & (blind['snr'] >= CHECK_SNR_MIN)
        for name, forced, ref in (('aper', cols['flux_aper'], blind['flux_aper']),
                                  ('psf', cols['flux_psf'], blind['flux_psf'])):
            q = forced / ref
            q = q[clean & np.isfinite(q) & (ref > 0)]
            info[f'n_check_{name}'] = int(len(q))
            info[f'{name}_ratio_med'] = float(np.median(q)) if len(q) else np.nan
            info[f'{name}_ratio_rms'] = (float(1.4826 * np.median(np.abs(q - np.median(q))))
                                         if len(q) else np.nan)
        # data + dumo vs data, same stars, both forced.
        if 'flux_aper_dumo' in cols:
            for name in ('aper', 'psf'):
                ref = cols[f'flux_{name}']
                q = cols[f'flux_{name}_dumo'] / ref
                q = q[clean & np.isfinite(q) & (ref > 0)]
                info[f'{name}_dumo_ratio_med'] = float(np.median(q)) if len(q) else np.nan
    return cols, info


# ---------------------------------------------------------------------------
# Running units
# ---------------------------------------------------------------------------

_PART_COLS = ('src', 'detected', 'det_kind', 'x', 'y', 'edge', 'bad_frac', 'ap_corr',
              'flux_aper', 'flux_aper_err', 'flux_psf', 'flux_psf_err', 'psf_ok', 'psf_chi2r',
              'psf_masked')


def _part_paths(parts_dir, unit_name):
    return (os.path.join(parts_dir, f'{unit_name}.csv'),
            os.path.join(parts_dir, f'{unit_name}.json'))


def _point_table(e, sca):
    """The exposure's point catalog rows on one SCA (source_id, x, y, ap_corr, ...)."""
    t = _read(os.path.join(e.path, f'{e.label}_point_sources.csv'),
              ['sca', 'source_id', 'x', 'y', 'ap_corr', 'flux_aper', 'flux_corrected', 'snr'])
    m = _arr(t, 'sca', int, -1) == sca
    out = {k: _arr(t, k)[m] for k in ('x', 'y', 'ap_corr', 'snr')}
    out['source_id'] = _arr(t, 'source_id', np.int64, -1)[m]
    # flux_aper exists when roman-phot replaced flux_corrected by the ePSF flux.
    out['flux_aper'] = (_arr(t, 'flux_aper') if 'flux_aper' in t.colnames
                        else _arr(t, 'flux_corrected'))[m]
    return out


def _blind_for_unit(inp, u, pts):
    """Blind point-detection values of this unit's sources in its exposure+SCA
    (NaN where the source has no point detection there): x, y, aperture flux
    and final flux in uJy, aperture SNR."""
    det = inp.det
    m = (det['exp'] == u.exp) & (det['sca'] == u.sca) & (det['kind'] == 'point')
    out = {k: np.full(len(u.idx), np.nan) for k in ('x', 'y', 'flux_aper', 'flux_psf', 'snr')}
    k = _index_of(u.idx, det['src'][m])
    ok = k >= 0
    if not ok.any():
        return out
    k = k[ok]
    for name in ('x', 'y'):
        out[name][k] = det[name][m][ok]
    psf = det['method'][m][ok] == 'psf'
    out['flux_psf'][k[psf]] = det['flux'][m][ok][psf]
    zp = inp.exps[u.exp].zp.get(u.sca, np.nan)
    j = _index_of(pts['source_id'], det['catalog_id'][m][ok])
    hit = j >= 0
    out['flux_aper'][k[hit]] = pts['flux_aper'][j[hit]] * 10.0 ** ((AB_UJY_ZP - zp) / 2.5)
    out['snr'][k[hit]] = pts['snr'][j[hit]]
    return out


def run_unit(inp, u, parts_dir, *, server=None, missions=None, grid_lib=None, dumo_opts=None):
    """Stream one SCA file, measure its sources, write its part files. Returns info.
    `dumo_opts` (roman_dumo.uniform_delta keywords, or None to skip): measure
    data + dumo too."""
    from astropy.table import Table
    e = inp.exps[u.exp]
    name = u.name(inp.exps)
    fn = cal_filename(e.label, u.sca)
    t0 = time.time()
    a = stream_sca(fn, u.sca, server=server, missions=missions, dumo=dumo_opts is not None)
    if a is None or a['wcs_hdr'] is None:
        _log(f'{name}: could not stream {fn}')
        return None
    t_stream = time.time() - t0
    pts = _point_table(e, u.sca)
    blind = _blind_for_unit(inp, u, pts)
    epsf = grid = None
    if inp.epsf_source.get((u.exp, u.sca)) == 'library' and grid_lib:
        import roman_epsf_lib
        grid = roman_epsf_lib.load_grid(grid_lib, e.filter.upper(), u.sca)
    epsf_path = os.path.join(e.path, f'{e.label}_sca{u.sca:02d}_epsf.fits')
    if grid is None and os.path.exists(epsf_path):
        from astropy.io import fits
        with fits.open(epsf_path) as h:
            epsf = (np.asarray(h[0].data, float), int(h[0].header['OVERSAMP']))
    cols, info = measure_sca(a, inp.ra[u.idx], inp.dec[u.idx], blind=blind,
                             ap_corr_tab=(pts['x'], pts['y'], pts['ap_corr']), epsf=epsf,
                             psf_scale=inp.psf_scale.get((u.exp, u.sca), np.nan),
                             zp=e.zp.get(u.sca, np.nan), grid=grid, dumo_opts=dumo_opts)
    del a
    det = inp.det
    m = det['exp'] == u.exp
    j = _index_of(det['src'][m], u.idx)           # a detection of each source, if any
    cols['src'] = u.idx
    cols['detected'] = j >= 0
    cols['det_kind'] = np.where(j >= 0, det['kind'][m][np.maximum(j, 0)], '')
    on = cols['on']
    tab = Table({k: (np.asarray(cols[k])[on].astype(np.int8) if k in ('detected', 'edge',
                                                                          'psf_ok')
                     else np.asarray(cols[k])[on]) for k in _PART_COLS + _PART_DUMO
                 if k in cols})
    info.update(exp_label=e.label, filter=e.filter, sca=u.sca,
                n_gaps=int((~cols['detected'] & on).sum()),
                epsf=('library' if grid is not None else 'exposure' if epsf is not None
                      else 'none'),
                t_stream=round(t_stream, 2), t_total=round(time.time() - t0, 2))
    csv_path, json_path = _part_paths(parts_dir, name)
    tab.write(csv_path + '.tmp', format='ascii.csv', overwrite=True)
    os.replace(csv_path + '.tmp', csv_path)
    with open(json_path + '.tmp', 'w') as f:
        json.dump(info, f, indent=1, default=float)
    os.replace(json_path + '.tmp', json_path)      # written last = unit done
    return info


# ---------------------------------------------------------------------------
# Merge
# ---------------------------------------------------------------------------

def _group_median(keys, values, n):
    """Median of `values` per integer key in [0, n) (NaN for keys with none)."""
    out = np.full(n, np.nan)
    if len(keys) == 0:
        return out
    order = np.argsort(keys, kind='stable')
    k, v = keys[order], values[order]
    uniq, start = np.unique(k, return_index=True)
    out[uniq] = [np.median(g) for g in np.split(v, start[1:])]
    return out


def _choose(tab, star, max_bad, star_flux='psf'):
    """Final forced flux per row: ePSF for stars (aperture where the fit
    failed; `star_flux='aper'`: aperture, ePSF where the aperture is
    masked), aperture x the source's Kron/aperture ratio for galaxies."""
    import roman_epsf
    psf_good = (tab['psf_ok'] & np.isfinite(tab['flux_psf'])
                & (tab['psf_masked'] <= roman_epsf.PSF_EXTRAP_MASKED))
    aper_good = np.isfinite(tab['flux_aper']) & (tab['bad_frac'] <= max_bad)
    if star_flux == 'aper':
        psf_good = psf_good & ~aper_good
    n = len(psf_good)
    flux, err = np.full(n, np.nan), np.full(n, np.nan)
    method = np.zeros(n, np.int8)                   # index into METHODS
    use = star & psf_good
    flux[use], err[use], method[use] = tab['flux_psf'][use], tab['flux_psf_err'][use], 1
    use = star & ~psf_good & aper_good
    flux[use], err[use], method[use] = tab['flux_aper'][use], tab['flux_aper_err'][use], 2
    use = ~star & aper_good & np.isfinite(tab['kron_ratio'])
    k = tab['kron_ratio'][use]
    flux[use], err[use] = tab['flux_aper'][use] * k, tab['flux_aper_err'][use] * k
    method[use] = 3
    ok = np.isfinite(flux) & np.isfinite(err) & (err > 0) & ~tab['edge']
    return flux, err, method, ok


METHODS = np.array(['', 'psf', 'aper', 'aper_kron'])
WRITE_CHUNK = 500_000       # rows of {prefix}_forced.csv formatted at a time


def _peak_gb():
    """Peak resident memory of this process so far, in GB."""
    import resource
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6


_PART_FLOATS = ('x', 'y', 'bad_frac', 'ap_corr', 'flux_aper', 'flux_aper_err', 'flux_psf',
                'flux_psf_err', 'psf_chi2r', 'psf_masked')
_PART_COLS = _PART_FLOATS + ('src', 'detected', 'edge', 'psf_ok', 'det_kind')
# data + dumo (roman_dumo), in parts measured with it.
_PART_DUMO = ('flux_aper_dumo', 'flux_aper_dumo_err', 'flux_psf_dumo', 'flux_psf_dumo_err')


def read_parts(inp, parts_dir):
    """(column arrays over every finished unit, list of unit infos).

    Compact: src int32, exp int16, sca int8, det_kind an int8 index into
    tab['det_kinds']. The parts are joined one column at a time, each
    column's pieces dropped as soon as it is joined, so the peak is the
    table plus one column rather than twice the table."""
    labels = {e.label: i for i, e in enumerate(inp.exps)}
    kinds = {'': 0}
    infos, parts = [], []
    has_dumo = False
    for jp in sorted(glob.glob(os.path.join(parts_dir, '*.json'))):
        cp = jp[:-5] + '.csv'
        if not os.path.exists(cp):
            continue
        with open(jp) as f:
            info = json.load(f)
        if info['exp_label'] not in labels:
            continue
        t = _read(cp, _PART_COLS + _PART_DUMO)
        n = len(t)
        part = {k: _arr(t, k) for k in _PART_FLOATS}
        if 'flux_aper_dumo' in t.colnames:
            has_dumo = True
            part.update({k: _arr(t, k) for k in _PART_DUMO})
        part['src'] = _arr(t, 'src', np.int64, -1).astype(np.int32)
        for k in ('detected', 'edge', 'psf_ok'):
            part[k] = _arr(t, k, int, 0).astype(bool)
        uk, inv = np.unique(_arr(t, 'det_kind', 'U12', ''), return_inverse=True)
        code = np.array([kinds.setdefault(str(s), len(kinds)) for s in uk], np.int8)
        part['det_kind'] = code[inv.ravel()] if n else np.zeros(0, np.int8)
        del t
        part['exp'] = np.full(n, labels[info['exp_label']], np.int16)
        part['sca'] = np.full(n, int(info['sca']), np.int8)
        # A fixed-position ePSF fit reads low by the position error (0.5 %
        # at SNR > 50 on 1062); tie it to this file's blind ePSF fluxes.
        ratio = info.get('psf_ratio_med', np.nan)
        cal = (1.0 / ratio if np.isfinite(ratio) and ratio > 0
               and info.get('n_check_psf', 0) >= MIN_PSF_CAL_STARS else 1.0)
        info['psf_cal'] = cal
        for k in ('flux_psf', 'flux_psf_err', 'flux_psf_dumo', 'flux_psf_dumo_err'):
            if k in part:
                part[k] = part[k] * cal
        infos.append(info)
        parts.append(part)
    if not parts:
        return None, infos
    if has_dumo:                    # parts measured without it: NaN
        for p in parts:
            for k in _PART_DUMO:
                p.setdefault(k, np.full(len(p['src']), np.nan))
    tab = {}
    for k in list(parts[0]):
        tab[k] = np.concatenate([p.pop(k) for p in parts])
    tab['det_kinds'] = np.array(sorted(kinds, key=kinds.get))
    return tab, infos


def _write_forced_csv(path, order, cols):
    """Write rows `order` of `cols` (name -> (array, labels or None)) as CSV,
    WRITE_CHUNK rows at a time; `labels[array]` gives a coded column's text.
    Same text as astropy's ascii.csv writer (repr floats, True/False)."""
    import csv
    names = list(cols)
    with open(path, 'w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(names)
        for a in range(0, len(order), WRITE_CHUNK):
            idx = order[a:a + WRITE_CHUNK]
            out = []
            for name in names:
                v, labels = cols[name]
                v = v[idx]
                if labels is not None:
                    v = labels[v]
                if v.dtype.kind == 'f':
                    out.append([repr(x) for x in v.tolist()])
                else:
                    out.append(v.tolist())
            w.writerows(zip(*out))


def merge(inp, parts_dir, out_dir, *, max_bad=0.1, star_flux='psf', fmt='csv', quiet=False):
    """Read every part; write the long table, the per-SCA table and the filled catalog.
    Returns (filled catalog, path of {prefix}_forced.csv, unit infos). Drops
    `inp.det` once the Kron ratios are measured, to save memory."""
    from astropy.table import Table
    import roman_catalog
    from roman_catalog import _mag
    tab, infos = read_parts(inp, parts_dir)
    if tab is None:
        _log(f'no finished units in {parts_dir}')
        return None
    if not quiet:
        _log(f'read {len(tab["src"])} forced measurements from {len(infos)} SCA files '
             f'(peak {_peak_gb():.1f} GB)')
    cat = inp.catalog.copy()
    n_src, n_exp = len(cat), len(inp.exps)
    star = np.asarray(cat['class'], str) != 'galaxy'
    src, exp = tab['src'], tab['exp']

    # Galaxies: one Kron/aperture ratio per source, from the exposures where
    # the blind catalog has its Kron flux (extended detection, SNR >= 10).
    det = inp.det
    with np.errstate(invalid='ignore', divide='ignore'):
        ext = np.flatnonzero((det['kind'] == 'extended')
                             & (det['flux'] / det['flux_err'] >= KRON_SNR_MIN))
    j = _index_of(det['src'][ext] * n_exp + det['exp'][ext],
                  src.astype(np.int64) * n_exp + exp)
    hit = np.flatnonzero((j >= 0) & (tab['flux_aper'] > 0) & (tab['bad_frac'] <= max_bad)
                         & ~tab['edge'])
    with np.errstate(invalid='ignore', divide='ignore'):
        r = det['flux'][ext][j[hit]] / tab['flux_aper'][hit]
    keep = np.isfinite(r)
    kron = _group_median(src[hit][keep], r[keep], n_src)
    del det, ext, j, hit, r, keep
    # The detections are not needed past this point (9.3 M rows on 1043).
    inp.det = None
    tab['kron_ratio'] = kron[src]
    flux, err, method, ok = _choose(tab, star[src], max_bad, star_flux)
    del star

    # Rows grouped by exposure once, instead of an (exp == i) mask per exposure.
    by_exp = np.argsort(exp, kind='stable')
    bounds = np.searchsorted(exp[by_exp], np.arange(n_exp + 1))

    # Per-exposure columns: blind where detected, forced where not.
    n_fill = np.zeros(n_src, int)
    filt_fill = {}
    for i, e in enumerate(inp.exps):
        key = e.key
        if f'{key}_flux' not in cat.colnames:
            continue
        rows = by_exp[bounds[i]:bounds[i + 1]]
        rows = rows[~tab['detected'][rows] & ok[rows]]
        s = src[rows]
        col = _arr(cat, f'{key}_flux')
        colerr = _arr(cat, f'{key}_flux_err')
        gap = ~np.isfinite(col[s])
        col[s[gap]] = flux[rows][gap]
        colerr[s[gap]] = err[rows][gap]
        cat[f'{key}_flux'] = col
        cat[f'{key}_flux_err'] = colerr
        cat[f'{key}_flux'].unit = cat[f'{key}_flux_err'].unit = 'uJy'
        n_fill[s[gap]] += 1
        filt_fill.setdefault(e.filter, np.zeros(n_src, int))[s[gap]] += 1
    cat['n_filled'] = n_fill

    # Per-filter forced means: every covering exposure, detected or not.
    filters = np.array(list(dict.fromkeys(e.filter for e in inp.exps)))
    exp_filt = _index_of(filters, np.array([e.filter for e in inp.exps])).astype(np.int8)
    n_filt = np.zeros(n_src, int)
    for fi, f in enumerate(filters):
        rows = np.concatenate([by_exp[bounds[i]:bounds[i + 1]]
                               for i in np.flatnonzero(exp_filt == fi)])
        rows = np.sort(rows[ok[rows]])          # same summation order as a full-row mask
        s, fl = src[rows], flux[rows]
        w = 1.0 / err[rows] ** 2
        sw = np.bincount(s, w, minlength=n_src)
        swf = np.bincount(s, w * fl, minlength=n_src)
        nobs = np.bincount(s, minlength=n_src).astype(int)
        with np.errstate(invalid='ignore', divide='ignore'):
            mean = np.where(sw > 0, swf / sw, np.nan)
            merr = np.where(sw > 0, 1.0 / np.sqrt(sw), np.nan)
            chi2 = np.bincount(s, w * (fl - np.nan_to_num(mean[s])) ** 2, minlength=n_src)
            chi2nu = np.where(nobs > 1, chi2 / np.maximum(nobs - 1, 1), np.nan)
        del rows, s, fl, w
        mag, mag_err = _mag(mean, merr)
        cat[f'{f}_forced_flux'] = mean
        cat[f'{f}_forced_flux_err'] = merr
        cat[f'{f}_forced_flux'].unit = cat[f'{f}_forced_flux_err'].unit = 'uJy'
        cat[f'{f}_forced_mag'] = mag
        cat[f'{f}_forced_mag_err'] = mag_err
        cat[f'{f}_forced_nobs'] = nobs
        cat[f'{f}_forced_chi2nu'] = chi2nu
        cat[f'{f}_nfilled'] = filt_fill.get(f, np.zeros(n_src, int))
        n_filt += nobs > 0
    cat['n_filters_forced'] = n_filt
    # The four measurements on their own (data / data + dumo, aperture /
    # ePSF), every covering exposure, every source (aperture not Kron-scaled).
    if 'flux_aper_dumo' in tab:
        import roman_epsf
        from roman_catalog import _ivar_mean
        aper_ok = (tab['bad_frac'] <= max_bad) & ~tab['edge']
        psf_ok = (tab['psf_ok'] & (tab['psf_masked'] <= roman_epsf.PSF_EXTRAP_MASKED)
                  & ~tab['edge'])
        for fi, f in enumerate(filters):
            in_f = exp_filt[exp] == fi
            for v, good in (('aper', aper_ok), ('psf', psf_ok), ('aper_dumo', aper_ok),
                            ('psf_dumo', psf_ok)):
                fl, fe = tab[f'flux_{v}'], tab[f'flux_{v}_err']
                with np.errstate(invalid='ignore'):
                    m = in_f & good & np.isfinite(fl) & np.isfinite(fe) & (fe > 0)
                mean, merr, nobs, chi2nu = _ivar_mean(src, n_src, m, fl, fe)
                mag, mag_err = _mag(mean, merr)
                cat[f'{f}_forced_{v}_flux'] = mean
                cat[f'{f}_forced_{v}_flux_err'] = merr
                cat[f'{f}_forced_{v}_flux'].unit = cat[f'{f}_forced_{v}_flux_err'].unit = 'uJy'
                cat[f'{f}_forced_{v}_mag'] = mag
                cat[f'{f}_forced_{v}_mag_err'] = mag_err
                cat[f'{f}_forced_{v}_nobs'] = nobs
    cat['kron_ratio'] = kron

    os.makedirs(out_dir, exist_ok=True)
    p = inp.prefix
    # One row per (source, covering exposure), sorted, written in chunks: the
    # text columns come from the per-source / per-exposure arrays per chunk.
    order = np.lexsort((exp, src))
    mag, mag_err = _mag(flux, err)
    with np.errstate(invalid='ignore', divide='ignore'):
        snr = flux / err
    cols = {'roman_source_id': (src, np.asarray(cat['roman_source_id'], str)),
            'exp_label': (exp, np.array([e.label for e in inp.exps])),
            'filter': (exp, filters[exp_filt]),
            'sca': (tab['sca'], None)}
    for k in ('x', 'y', 'detected', 'det_kind', 'edge', 'bad_frac', 'ap_corr', 'flux_aper',
              'flux_aper_err', 'flux_psf', 'flux_psf_err', 'psf_ok', 'psf_chi2r', 'psf_masked',
              'kron_ratio') + (_PART_DUMO if 'flux_aper_dumo' in tab else ()):
        cols[k] = (tab[k], tab['det_kinds'] if k == 'det_kind' else None)
    cols.update(flux=(flux, None), flux_err=(err, None), snr=(snr, None),
                mag_ab=(mag, None), mag_err=(mag_err, None),
                flux_method=(method, METHODS), in_mean=(ok, None))
    forced_path = os.path.join(out_dir, f'{p}_forced.csv')
    _write_forced_csv(forced_path, order, cols)
    del cols, order, mag, mag_err, snr
    if not quiet:
        _log(f'wrote {forced_path} (peak {_peak_gb():.1f} GB)')

    infos = sorted(infos, key=lambda d: (d['exp_label'], d['sca']))
    lead = ['exp_label', 'filter', 'sca']
    keys = lead + [k for k in infos[0] if k not in lead]
    Table({k: [d.get(k, np.nan) for d in infos] for k in keys}).write(
        os.path.join(out_dir, f'{p}_forced_scas.csv'), format='ascii.csv', overwrite=True)
    cat_path = os.path.join(out_dir, f'{p}_catalog_forced.{fmt}')
    roman_catalog.write_table(cat, cat_path, fmt, quiet=True)
    if not quiet:
        gaps = ~tab['detected']
        _log(f'{len(src)} forced measurements in {len(infos)} SCA files, '
             f'{int(gaps.sum())} where the source was not detected '
             f'({int((gaps & ok).sum())} usable)')
        _log(f'{int(n_fill.sum())} per-exposure gaps filled for {int((n_fill > 0).sum())} '
             f'of {n_src} sources -> {cat_path}')
        for name in ('aper', 'psf'):
            r = np.array([d.get(f'{name}_ratio_med', np.nan) for d in infos], float)
            r = r[np.isfinite(r)]
            if len(r):
                _log(f'forced/blind {name} flux, same stars (SNR >= {CHECK_SNR_MIN:.0f}): '
                     f'median {np.median(r):.4f} (SCA files {r.min():.4f}-{r.max():.4f})'
                     + ('; forced ePSF fluxes divided by it' if name == 'psf' else ''))
        for name in ('aper', 'psf'):
            r = np.array([d.get(f'{name}_dumo_ratio_med', np.nan) for d in infos], float)
            r = r[np.isfinite(r)]
            if len(r):
                _log(f'data+dumo / data {name} flux, same stars: median {np.median(r):.4f} '
                     f'(SCA files {r.min():.4f}-{r.max():.4f})')
    return cat, forced_path, infos


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def build_parser():
    ap = argparse.ArgumentParser(
        prog='roman-catalog-force',
        description='Forced aperture + ePSF photometry of every roman-catalog source in '
                    'every exposure that covers it (re-streams those SCAs once), filling '
                    'the gaps where roman-phot did not detect it.',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument('path', metavar='PROGRAM_DIR',
                    help='roman-phot program folder (with exposures/ and the roman-catalog '
                         'output in catalog/)')
    ap.add_argument('--catalog-dir', default=None,
                    help='roman-catalog output folder (default PROGRAM_DIR/catalog)')
    ap.add_argument('--name', default=None,
                    help='Catalog prefix (default: the only *_catalog.csv there)')
    ap.add_argument('--out-dir', default=None, help='Default: CATALOG_DIR/forced')
    sel = ap.add_argument_group('what to measure')
    sel.add_argument('--filter', default=None, help='Only exposures in these filters')
    sel.add_argument('--scas', default=None, help='Only these SCAs (e.g. 9,10 or 1-6)')
    sel.add_argument('--max-bad', type=float, default=0.1, metavar='FRAC',
                     help='Aperture fluxes with more of the aperture masked are not used')
    sel.add_argument('--star-flux', choices=('psf', 'aper'), default='psf',
                     help='Forced flux of stars: the ePSF fit at the fixed position, tied '
                          'per SCA file to the blind ePSF fluxes (aperture where it fails), '
                          'or the aperture flux (ePSF where the aperture is masked)')
    sel.add_argument('--no-dumo', action='store_true',
                     help='Skip the second measurement on data + dumo (the uniform-weight '
                          'ramp fit in every L2 file; one array fewer to download)')
    sel.add_argument('--dumo-jumps', choices=['clip', 'keep', 'data'], default='clip',
                     help="JUMP_DET pixels in data + dumo, as roman-phot's --dumo-jumps")
    sel.add_argument('--dumo-cr-nsigma', type=float, default=5.0, metavar='N',
                     help="--dumo-jumps clip threshold, as roman-phot's")
    sel.add_argument('--dumo-cr-frac', type=float, default=0.2, metavar='FRAC',
                     help="--dumo-jumps clip signal fraction, as roman-phot's")
    sel.add_argument('--epsf-lib', default=None, metavar='DIR',
                     help='ePSF library, for exposures roman-phot ran with --epsf-lib '
                          '(default: their {exp}_sca{NN}_epsf.fits, the middle zone)')
    run = ap.add_argument_group('running')
    run.add_argument('--plan', action='store_true',
                     help='Print the SCA files that would be streamed, then exit')
    run.add_argument('--merge', action='store_true',
                     help='Only merge the finished units (after a SLURM array)')
    run.add_argument('--redo', action='store_true', help='Measure finished units again')
    run.add_argument('--workers', type=int, default=2,
                     help='SCA files in parallel (threads, ~1.5 GB each while the '
                          'background is fitted)')
    run.add_argument('--task', type=int, default=None,
                     help='Run only unit TASK of every NTASKS (round robin), no merge')
    run.add_argument('--ntasks', type=int, default=1)
    run.add_argument('--slurm-array', action='store_true',
                     help='--task/--ntasks from SLURM_ARRAY_TASK_ID/_COUNT')
    run.add_argument('--server', default=None, help='MAST server (as roman-phot)')
    run.add_argument('--l2-dir', default=None, metavar='DIR',
                     help='Read the *_cal.asdf files from this folder (recursive) '
                          'instead of MAST')
    ap.add_argument('--format', choices=['csv', 'fits', 'parquet'], default='csv',
                    help='Format of the filled catalog')
    ap.add_argument('--quiet', action='store_true')
    return ap


@roman_cmdlog.logged('roman-catalog-force')
def main(argv=None):
    from roman_mast import parse_int_spec
    args = build_parser().parse_args(argv)
    cat_dir = args.catalog_dir or os.path.join(args.path, 'catalog')
    prefix, cat_path = find_catalog(cat_dir, args.name)
    if prefix is None:
        _log(f'no (single) *_catalog.csv in {cat_dir}; run roman-catalog first or pass --name')
        return 1
    out_dir = args.out_dir or os.path.join(cat_dir, 'forced')
    parts_dir = os.path.join(out_dir, 'parts')
    os.makedirs(parts_dir, exist_ok=True)
    t0 = time.time()
    inp = load_inputs(args.path, cat_dir, prefix, cat_path)
    _log(f'{prefix}: {len(inp.catalog)} sources, {len(inp.exps)} exposures, '
         f'{len(inp.det["src"])} detections ({time.time() - t0:.1f}s, '
         f'peak {_peak_gb():.1f} GB)')
    if args.merge:
        return 0 if merge(inp, parts_dir, out_dir, max_bad=args.max_bad,
                          star_flux=args.star_flux, fmt=args.format,
                          quiet=args.quiet) is not None else 1

    scas = set(parse_int_spec(args.scas)) if args.scas else None
    filters = [f.strip() for f in args.filter.split(',')] if args.filter else None
    units = plan(inp, scas=scas, filters=filters)
    n_pairs = sum(len(u.idx) for u in units)
    _log(f'{len(units)} SCA files cover {n_pairs} source x exposure pairs')
    if args.plan:
        n_exp = len(inp.exps)
        det_key = inp.det['src'] * n_exp + inp.det['exp']
        for k, u in enumerate(units):
            n_gap = int((_index_of(det_key, u.idx * n_exp + u.exp) < 0).sum())
            print(f'{k:5d}  {cal_filename(inp.exps[u.exp].label, u.sca)}  '
                  f'{len(u.idx):7d} sources  {n_gap:7d} not detected')
        print(f'{len(units)} units (SLURM: --array=0-{len(units) - 1})')
        return 0

    if args.slurm_array:
        args.task = int(os.environ['SLURM_ARRAY_TASK_ID'])
        args.ntasks = int(os.environ.get('SLURM_ARRAY_TASK_COUNT') or
                          int(os.environ['SLURM_ARRAY_TASK_MAX'])
                          - int(os.environ.get('SLURM_ARRAY_TASK_MIN', 0)) + 1)
    todo = units if args.task is None else units[args.task::args.ntasks]
    if not args.redo:
        todo = [u for u in todo
                if not os.path.exists(_part_paths(parts_dir, u.name(inp.exps))[1])]
    _log(f'{len(todo)} SCA file(s) to measure ({len(units) - len(todo)} done or other tasks\')')

    missions = None
    if args.l2_dir:
        from roman_mast import LocalMissions
        files = glob.glob(os.path.join(args.l2_dir, '**', '*_cal.asdf'), recursive=True)
        missions = LocalMissions({os.path.basename(p): os.path.abspath(p) for p in files})
    failed = []
    if todo:
        import roman_phot
        from concurrent.futures import ThreadPoolExecutor, as_completed
        t1 = time.time()
        with roman_phot._quiet_fds(args.quiet):
            if missions is None:
                _missions(args.server)
            with ThreadPoolExecutor(max_workers=max(1, args.workers)) as pool:
                dumo_opts = (None if args.no_dumo else
                             dict(jumps=args.dumo_jumps, nsigma=args.dumo_cr_nsigma,
                                  frac=args.dumo_cr_frac))
                futs = {pool.submit(run_unit, inp, u, parts_dir, server=args.server,
                                    missions=missions, grid_lib=args.epsf_lib,
                                    dumo_opts=dumo_opts): u
                        for u in todo}
                for n, f in enumerate(as_completed(futs), 1):
                    u = futs[f]
                    try:
                        info = f.result()
                    except Exception as exc:
                        import traceback
                        traceback.print_exc()
                        _log(f'{u.name(inp.exps)}: {type(exc).__name__}: {exc}')
                        info = None
                    if info is None:
                        failed.append(u.name(inp.exps))
                    elif not args.quiet:
                        dt = time.time() - t1
                        _log(f'[{n}/{len(todo)}] {u.name(inp.exps)}: {info["n_on"]} sources, '
                             f'{info["n_gaps"]} not detected, shift '
                             f'({info["shift_x"]:+.3f}, {info["shift_y"]:+.3f}) px, '
                             f'forced/blind aper {info["aper_ratio_med"]:.4f} '
                             f'psf {info["psf_ratio_med"]:.4f}  ({info["t_total"]:.0f} s; '
                             f'~{(len(todo) - n) * dt / n / 60:.0f} min left)')
    for name in failed:
        _log(f'FAILED: {name}')
    if args.task is None:
        merge(inp, parts_dir, out_dir, max_bad=args.max_bad, star_flux=args.star_flux,
              fmt=args.format, quiet=args.quiet)
    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main())
