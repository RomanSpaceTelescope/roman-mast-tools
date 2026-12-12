#!/usr/bin/env python
"""MAST's own (L4) per-SCA source catalogs as roman-phot-style exposure folders.

The Roman pipeline (romancal's source catalog step) writes one catalog per
L2 SCA file, `r{visit_id}_{exp}_wfi{NN}_{filter}_cat.parquet`: PSF,
aperture, Kron and isophotal fluxes in nJy, a point/extended flag and fit
flags. This tool downloads them (cached), and rewrites each exposure the way
roman-phot lays out its outputs, so that roman-catalog, roman-trend and the
rest run on MAST's photometry unchanged:

    <root>/<program>/l2/r..._cat.parquet                 cache (as roman-asdf)
    <root>/<program>/l4/exposures/<exp_label>/
        {exp_label}_point_sources.csv     is_extended False
        {exp_label}_extended_sources.csv  is_extended True (Kron flux)
        {exp_label}_summary.csv           per SCA: counts, zp_ab = 31.4 (nJy) + the WFI
                                          zp correction (--no-zp-correction: none)
        {exp_label}_metadata.csv          start time, PA_V3, V1 pointing

psf_chi2r in the point tables is the L4 `psf_gof`, so roman-trend's ePSF
fit-quality cut (outliers above the chi2r locus) works the same way.

Then <root>/<program>/l4 is a program folder like a roman-phot one:

    roman-l4 fetch --program 1043 --pass 1 --execution-plan 3     # MAST -> l4/
    roman-l4 fetch /data/phot/01043 --scas 1,10   # the exposures roman-phot measured
    roman-catalog /data/phot/01043/l4 --select EP3                # -> l4/catalog/
    roman-trend /data/phot/01043/l4                               # -> l4/analysis/trend/
    roman-l4 compare /data/phot/01043/l4 /data/phot/01043         # MAST vs roman-phot

`convert` rewrites the exposure folders from the cache (no MAST), e.g. with
another star flux (`--star-flux aper04`: the 0.4" aperture divided by the
file's encircled-energy fraction; `--out-dir` keeps it next to the default). `compare` matches MAST and roman-phot
detections exposure by exposure and SCA by SCA: counts, completeness,
magnitude offsets and scatter, class agreement.

`merge` goes the other way: it puts the L4 catalogs inside roman-phot
exposure folders, as roman-phot itself now does for MAST and --l2-dir runs
(`--no-l4` skips): the parquets in <exp>/l4/, an l4_* block (L4 label,
separation, class, PSF / aperture / Kron AB magnitudes, flags) on every
roman-phot catalog row that matches an L4 source on the sky (one to one,
0.1"; extended rows 0.3"), {exp_label}_l4.csv with every L4 source and the
roman-phot row it matched, and l4_* per-SCA columns in the summary:

    roman-l4 merge /data/phot/01043                 # older roman-phot outputs

`stats` (roman_l4_stats.py) reads those merged folders and measures how the
two catalogs differ, per filter: completeness both ways and class agreement
vs magnitude, star offsets (PSF / aperture / Kron) vs magnitude, color, SCA
and position on the SCA, astrometric offsets, error ratios, repeatability of
back-to-back exposures against the quoted errors, flag effects and depth:

    roman-l4 stats /data/phot/01043                 # -> analysis/l4_stats/

Rows with a non-zero `warning_flags` or (stars, `--star-flux psf`)
`psf_flags` are kept, with NaN fluxes (roman-catalog still matches them,
roman-trend skips them); `--keep-flagged` keeps their fluxes.

The L4 point sources include hot pixels and cosmic rays: on 1043 a third of
them have DAOFind sharpness 1.25-1.3 and FWHM 0.23" (one pixel), and
roman-phot has no source there. Point rows with sharpness above
`--max-sharpness` (default 1.2) go to {exp_label}_artifacts.csv, which
roman-catalog ignores. Stars matched to roman-phot are 0.5-1.0, but F062
stars reach 1.0-1.07 from 1043 EP3 pass 6 on.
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

NJY_ZP = 31.4                   # AB mag of 1 nJy: the L4 fluxes' zeropoint
# Subfolder of a roman-phot exposure folder that holds the L4 parquets
# (roman-phot and `roman-l4 merge`). Outputs made before issue #242 have
# them in <exp>/l2/; that folder is still looked in (and is where
# `roman-asdf EXPOSURE_DIR --kinds cat_sca` puts them).
EXP_L4_DIR = 'l4'
OLD_EXP_L4_DIRS = ('l2',)
_CAT_RE = re.compile(r'^r(?P<visit_id>\d{19})_(?P<exposure>\d{4})_wfi(?P<sca>\d{2})_'
                     r'(?P<filter>[a-z0-9]+)_cat\.parquet$')
# --star-flux choice -> (flux column, error column, roman-catalog flux_method)
STAR_FLUXES = {
    'psf': ('psf_flux', 'psf_flux_err', 'psf'),
    'aper01': ('aper01_flux', 'aper01_flux_err', 'aper'),
    'aper02': ('aper02_flux', 'aper02_flux_err', 'aper'),
    'aper04': ('aper04_flux', 'aper04_flux_err', 'aper'),
    'aper08': ('aper08_flux', 'aper08_flux_err', 'aper'),
    'aper16': ('aper16_flux', 'aper16_flux_err', 'aper'),
    'kron': ('kron_flux', 'kron_flux_err', 'kron'),
    'segment': ('segment_flux', 'segment_flux_err', 'segm'),
}
_APER_INDEX = {'aper01': 0, 'aper02': 1, 'aper04': 2, 'aper08': 3, 'aper16': 4}
# L4 columns read (all that the CSVs carry)
_READ = ('label', 'x_centroid', 'y_centroid', 'x_psf', 'y_psf', 'ra', 'dec', 'is_extended',
         'warning_flags', 'psf_flags', 'image_flags', 'psf_gof', 'sharpness', 'roundness1',
         'nn_distance', 'fwhm', 'segment_area', 'psf_flux', 'psf_flux_err', 'aper04_flux',
         'aper04_flux_err', 'kron_flux', 'kron_flux_err', 'segment_flux', 'segment_flux_err',
         'aper01_flux', 'aper01_flux_err', 'aper02_flux', 'aper02_flux_err', 'aper08_flux',
         'aper08_flux_err', 'aper16_flux', 'aper16_flux_err')
# Extra L4 columns copied to the CSVs as l4_<name> (for compare / by-hand cuts)
_EXTRA = ('psf_flux', 'psf_flux_err', 'aper04_flux', 'kron_flux', 'segment_flux',
          'psf_flags', 'warning_flags', 'image_flags', 'psf_gof', 'sharpness', 'roundness1',
          'nn_distance', 'fwhm', 'segment_area')
# Parquet key-value metadata -> summary / metadata columns
_META_KEYS = {
    'exp_start': 'roman.meta.exposure.start_time',
    'exp_end': 'roman.meta.exposure.end_time',
    'exposure_time': 'roman.meta.exposure.exposure_time',
    'pa_v3_deg': 'roman.meta.pointing.pa_v3',
    'ra_deg': 'roman.meta.pointing.ra_v1',
    'dec_deg': 'roman.meta.pointing.dec_v1',
    'target_ra': 'roman.meta.pointing.target_ra',
    'target_dec': 'roman.meta.pointing.target_dec',
    'exposure_type': 'roman.meta.exposure.type',
    'ma_table_name': 'roman.meta.exposure.ma_table_name',
}
_SCA_META_KEYS = {
    'romancal': 'source_catalog.versions.romancal',
    'crds_context': 'roman.meta.ref_file.crds.context',
    'photom': 'roman.meta.ref_file.photom',
    'flat': 'roman.meta.ref_file.flat',
    'epsf_ref': 'roman.meta.ref_file.epsf',
    'apcorr_ref': 'roman.meta.ref_file.apcorr',
    'catalog_date': 'source_catalog.date',
    'ee_fractions': 'source_catalog.ee_fractions',
    'pixel_area_sr': 'roman.meta.photometry.pixel_area',
}


def _log(msg):
    print(f'[roman_l4] {msg}', file=sys.stderr, flush=True)


def exp_label(visit_id, exposure, filt):
    return f'{visit_id}_{int(exposure):04d}_{filt.lower()}'


# ---------------------------------------------------------------------------
# Reading one L4 parquet
# ---------------------------------------------------------------------------

def read_l4(path):
    """(columns dict of numpy arrays, flat metadata dict) of one L4 catalog.

    pyarrow only: astropy's parquet reader needs pandas, and the embedded
    astropy YAML has python/tuple tags; the flat key-value metadata
    (`roman.meta.*`, `source_catalog.*`) carries what is needed."""
    import pyarrow.parquet as pq
    pf = pq.ParquetFile(path)
    names = [n for n in _READ if n in pf.schema_arrow.names]
    tbl = pf.read(columns=names)
    cols = {}
    for n in names:
        c = tbl.column(n)
        if c.null_count:
            c = c.fill_null(False if n == 'is_extended' else
                            0 if 'flags' in n or n == 'label' else float('nan'))
        cols[n] = c.to_numpy()
    meta = {k.decode(): v.decode(errors='replace')
            for k, v in (pf.metadata.metadata or {}).items()
            if not k.startswith((b'ARROW:', b'table_meta_yaml'))}
    return cols, meta


def ee_fractions(meta):
    """The L4 aperture encircled-energy fractions (0.1/0.2/0.4/0.8/1.6"), or None."""
    s = meta.get('source_catalog.ee_fractions')
    if not s:
        return None
    try:
        v = np.array(s.strip('[]').split(), float)
    except ValueError:
        return None
    return v if len(v) == 5 else None


def star_flux(cols, meta, which):
    """(flux, err, method) for the --star-flux choice; aperture fluxes are
    divided by the file's EE fraction (total flux, like roman-phot's ap_corr)."""
    f, e, method = STAR_FLUXES[which]
    flux = np.asarray(cols[f], float).copy()
    err = np.asarray(cols[e], float).copy()
    if which in _APER_INDEX:
        ee = ee_fractions(meta)
        if ee is not None and ee[_APER_INDEX[which]] > 0:
            flux /= ee[_APER_INDEX[which]]
            err /= ee[_APER_INDEX[which]]
    return flux, err, method


# ---------------------------------------------------------------------------
# Writing the roman-phot-style exposure folder
# ---------------------------------------------------------------------------

def _fmt(v):
    if isinstance(v, (bool, np.bool_)):
        return 'True' if v else 'False'
    if isinstance(v, (float, np.floating)):
        return '' if np.isnan(v) else repr(float(v))
    return str(v)


def _write_csv(path, header, columns):
    """columns: list of equal-length arrays/lists, in header order."""
    tmp = f'{path}.tmp-{os.getpid()}'
    with open(tmp, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(header)
        for row in zip(*columns):
            w.writerow([_fmt(v) for v in row])
    os.replace(tmp, path)


def convert_exposure(label, files, out_dir, *, star='psf', keep_flagged=False,
                     max_sharpness=1.2, zp_corr=None):
    """Write the four roman-phot-style CSVs of one exposure from its L4
    parquets ({sca: path}). Returns the summary rows.

    zp_corr: roman_zp_correct spec; the WFI flux-scale correction is added to
    each SCA's zp_ab (31.4 nJy) and so to every mag_ab, as in roman-phot."""
    import roman_zp_correct
    os.makedirs(out_dir, exist_ok=True)
    filt = label.rsplit('_', 1)[-1].upper()
    point, ext, art, summary = [], [], [], []
    meta0 = None
    for sca in sorted(files):
        cols, meta = read_l4(files[sca])
        meta0 = meta0 or meta
        n = len(cols['label'])
        is_ext = np.asarray(cols['is_extended'], bool)
        warn = np.asarray(cols.get('warning_flags', np.zeros(n)), int)
        psff = np.asarray(cols.get('psf_flags', np.zeros(n)), int)
        ok = np.isfinite(np.asarray(cols['ra'], float)) & np.isfinite(np.asarray(cols['dec'], float))
        sflux, serr, method = star_flux(cols, meta, star)
        bad_star = (warn != 0) | ((psff != 0) if star == 'psf' else False)
        if not keep_flagged:
            sflux = np.where(bad_star, np.nan, sflux)
            serr = np.where(bad_star, np.nan, serr)
        use_psf_xy = star == 'psf'
        x = np.where(use_psf_xy & np.isfinite(cols['x_psf']), cols['x_psf'], cols['x_centroid'])
        y = np.where(use_psf_xy & np.isfinite(cols['y_psf']), cols['y_psf'], cols['y_centroid'])
        kflux = np.asarray(cols['kron_flux'], float)
        kerr = np.asarray(cols['kron_flux_err'], float)
        if not keep_flagged:
            kflux = np.where(warn != 0, np.nan, kflux)
            kerr = np.where(warn != 0, np.nan, kerr)
        extra = [np.asarray(cols[c]) if c in cols else np.full(n, np.nan) for c in _EXTRA]
        sharp = np.asarray(cols.get('sharpness', np.full(n, np.nan)), float)
        artifact = ~is_ext & ok & (sharp > max_sharpness) if max_sharpness else np.zeros(n, bool)
        dmag, table = roman_zp_correct.lookup(zp_corr, filt, f'WFI{sca:02d}')
        zp = NJY_ZP + dmag
        for sel, out, f, e in ((~is_ext & ok & ~artifact, point, sflux, serr),
                               (is_ext & ok, ext, kflux, kerr), (artifact, art, sflux, serr)):
            i = np.flatnonzero(sel)
            fi, ei = f[i], e[i]
            with np.errstate(divide='ignore', invalid='ignore'):
                snr = np.where(ei > 0, fi / ei, np.nan)
                mag = np.where(fi > 0, zp - 2.5 * np.log10(fi), np.nan)
            out.append([np.full(len(i), sca), cols['label'][i], x[i], y[i],
                        np.asarray(cols['ra'], float)[i], np.asarray(cols['dec'], float)[i],
                        fi, ei, snr, mag] + [a[i] for a in extra])
        sm = {k: meta.get(v, '') for k, v in _SCA_META_KEYS.items()}
        summary.append(dict(sca=sca, detector=f'WFI{sca:02d}', zp_ab=zp,
                            zp_correction_dmag=dmag, zp_correction_table=table,
                            psf_flux_scale=1.0, n_sources=int(ok.sum()),
                            n_point=int((~is_ext & ok & ~artifact).sum()),
                            n_extended=int((is_ext & ok).sum()), n_artifact=int(artifact.sum()),
                            n_warning=int((warn != 0).sum()), n_psf_flagged=int((psff != 0).sum()),
                            star_flux=star, **sm))

    def _cat(parts):
        return [np.concatenate([p[k] for p in parts]) if parts else np.array([])
                for k in range(10 + len(_EXTRA))]

    ex = [f'l4_{c}' for c in _EXTRA]
    pc = _cat(point)
    _write_csv(os.path.join(out_dir, f'{label}_point_sources.csv'),
               ['sca', 'source_id', 'x', 'y', 'ra', 'dec', 'flux_corrected',
                'flux_corrected_err', 'snr', 'mag_ab', 'flux_method', 'psf_chi2r',
                'psf_fit_flag'] + ex,
               pc[:10] + [[method] * len(pc[0]), pc[10 + _EXTRA.index('psf_gof')],
                          [''] * len(pc[0])] + pc[10:])
    ac = _cat(art)
    _write_csv(os.path.join(out_dir, f'{label}_artifacts.csv'),
               ['sca', 'source_id', 'x', 'y', 'ra', 'dec', 'flux_corrected',
                'flux_corrected_err', 'snr', 'mag_ab'] + ex, ac)
    ec = _cat(ext)
    _write_csv(os.path.join(out_dir, f'{label}_extended_sources.csv'),
               ['sca', 'label', 'x_centroid', 'y_centroid', 'ra', 'dec', 'flux_kron',
                'flux_kron_err', 'snr', 'mag_ab'] + ex, ec)
    # summary last: roman-catalog takes an exposure without one as unfinished
    keys = list(summary[0])
    _write_csv(os.path.join(out_dir, f'{label}_metadata.csv'),
               ['exp_label', *_META_KEYS],
               [[label]] + [[(meta0 or {}).get(v, '')] for v in _META_KEYS.values()])
    _write_csv(os.path.join(out_dir, f'{label}_summary.csv'), keys,
               [[r[k] for r in summary] for k in keys])
    return summary


def cached_catalogs(cache_dir, *, wanted=None, scas=None):
    """{exp_label: {sca: path}} for the L4 parquets in `cache_dir`.
    wanted: set of (visit_id, exposure) to keep (None = all)."""
    out = {}
    for p in sorted(glob.glob(os.path.join(cache_dir, '*_cat.parquet'))):
        m = _CAT_RE.match(os.path.basename(p))
        if not m:
            continue
        key = (m['visit_id'], int(m['exposure']))
        if wanted is not None and key not in wanted:
            continue
        if scas and int(m['sca']) not in scas:
            continue
        lab = exp_label(m['visit_id'], m['exposure'], m['filter'])
        out.setdefault(lab, {})[int(m['sca'])] = p
    return out


def convert(cache_dir, l4_dir, *, wanted=None, scas=None, star='psf', keep_flagged=False,
            max_sharpness=1.2, quiet=False, zp_corr=None):
    """Every cached exposure (or the `wanted` ones) -> l4_dir/exposures/<label>/."""
    groups = cached_catalogs(cache_dir, wanted=wanted, scas=scas)
    t0 = time.time()
    for i, (lab, files) in enumerate(sorted(groups.items()), 1):
        rows = convert_exposure(lab, files, os.path.join(l4_dir, 'exposures', lab),
                                star=star, keep_flagged=keep_flagged,
                                max_sharpness=max_sharpness, zp_corr=zp_corr)
        if not quiet:
            _log(f'[{i}/{len(groups)}] {lab}: {len(files)} SCA(s), '
                 f'{sum(r["n_point"] for r in rows)} point / '
                 f'{sum(r["n_extended"] for r in rows)} extended / '
                 f'{sum(r["n_artifact"] for r in rows)} too sharp')
    _log(f'{len(groups)} exposure folder(s) in {os.path.join(l4_dir, "exposures")} '
         f'({time.time() - t0:.0f}s)')
    with open(os.path.join(l4_dir, 'l4_settings.json'), 'w') as f:
        json.dump(dict(star_flux=star, keep_flagged=keep_flagged, max_sharpness=max_sharpness,
                       cache=cache_dir, zp_ab=NJY_ZP,
                       zp_correction=zp_corr['table'] if zp_corr else None), f, indent=1)
    return groups


# ---------------------------------------------------------------------------
# MAST vs roman-phot
# ---------------------------------------------------------------------------

def _read_cat(path, cols):
    """Selected columns of a roman-phot-style CSV as {name: array} (no pandas:
    .venv-scratch has none)."""
    from astropy.table import Table
    with open(path) as f:
        header = f.readline().strip().split(',')
    keep = [c for c in cols if c in header]
    t = Table.read(path, format='ascii.csv', include_names=keep, fast_reader=True)
    out = {}
    for c in keep:
        v = t[c]
        out[c] = np.asarray(v.filled(np.nan) if hasattr(v, 'filled') and v.dtype.kind == 'f'
                            else v)
    return out


def _side(exp_dir, label, kinds):
    """Detections of one exposure folder: ra, dec, sca, mag, err, kind (str)."""
    from roman_catalog import _read_csv
    zp = {}
    sp = os.path.join(exp_dir, f'{label}_summary.csv')
    if os.path.exists(sp):
        s = _read_csv(sp, ['sca', 'zp_ab'])
        zp = {int(a): float(b) for a, b in zip(s['sca'], s['zp_ab'])}
    parts = []
    for suffix, kind, fcol, ecol in (('point_sources', 'point', 'flux_corrected',
                                      'flux_corrected_err'),
                                     ('bright_stars', 'bright_star', 'flux_corrected',
                                      'flux_corrected_err'),
                                     ('extended_sources', 'extended', 'flux_kron',
                                      'flux_kron_err')):
        p = os.path.join(exp_dir, f'{label}_{suffix}.csv')
        if kind not in kinds or not os.path.exists(p):
            continue
        t = _read_cat(p, ['ra', 'dec', 'sca', fcol, ecol])
        if 'ra' not in t or not len(t['ra']):
            continue
        sca = np.asarray(t['sca'], int)
        f = np.asarray(t.get(fcol, np.full(len(sca), np.nan)), float)
        e = np.asarray(t.get(ecol, np.full(len(sca), np.nan)), float)
        z = np.array([zp.get(int(s), np.nan) for s in sca])
        with np.errstate(divide='ignore', invalid='ignore'):
            mag = np.where(f > 0, z - 2.5 * np.log10(f), np.nan)
            err = 1.0857 * e / f
        parts.append(dict(ra=np.asarray(t['ra'], float), dec=np.asarray(t['dec'], float),
                          sca=sca, mag=mag, err=err, kind=np.full(len(sca), kind)))
    if not parts:
        return None
    return {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}


def _xyz(ra, dec):
    r, d = np.radians(ra), np.radians(dec)
    return np.column_stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)])


def match_sides(a, b, radius_arcsec):
    """Nearest neighbour of each a row among b rows (same SCA not required:
    the sky decides). Returns (index into b or -1, separation arcsec)."""
    from scipy.spatial import cKDTree
    if b is None or not len(b['ra']):
        return np.full(len(a['ra']), -1), np.full(len(a['ra']), np.nan)
    tree = cKDTree(_xyz(b['ra'], b['dec']))
    chord = 2 * np.sin(np.radians(radius_arcsec / 3600) / 2)
    d, j = tree.query(_xyz(a['ra'], a['dec']), distance_upper_bound=chord)
    hit = np.isfinite(d)
    sep = np.where(hit, np.degrees(2 * np.arcsin(np.minimum(d, 2) / 2)) * 3600, np.nan)
    return np.where(hit, j, -1), sep


def _rsig(x):
    x = x[np.isfinite(x)]
    return 1.4826 * np.median(np.abs(x - np.median(x))) if len(x) > 2 else np.nan


def compare(l4_dir, phot_dir, out_dir, *, radius=0.1, snr_min=50.0, kinds=('point',),
            quiet=False):
    """Per exposure x SCA: MAST L4 vs roman-phot detections. Writes
    l4_vs_phot_scas.csv, l4_vs_phot_mag.csv, l4_vs_phot_matches.csv(.gz)
    and l4_vs_phot.png to out_dir; returns the per-SCA rows."""
    from roman_catalog import _exposure_dirs
    os.makedirs(out_dir, exist_ok=True)
    l4 = {os.path.basename(d): d for d in _exposure_dirs([l4_dir])}
    ph = {os.path.basename(d): d for d in _exposure_dirs([phot_dir])}
    common = sorted(set(l4) & set(ph))
    if not common:
        raise SystemExit(f'[roman_l4] no exposure in both {l4_dir} and {phot_dir}')
    _log(f'{len(common)} exposure(s) in both ({len(l4)} MAST L4, {len(ph)} roman-phot)')
    all_kinds = ('point', 'bright_star', 'extended')
    rows, matches = [], []
    for lab in common:
        a = _side(l4[lab], lab, all_kinds)          # MAST: point + extended
        b = _side(ph[lab], lab, all_kinds)          # roman-phot: point, bright, extended
        if a is None or b is None:
            continue
        filt = lab.split('_')[-1]
        for sca in sorted(set(a['sca']) & set(b['sca'])):
            ia, ib = np.flatnonzero(a['sca'] == sca), np.flatnonzero(b['sca'] == sca)
            sa = {k: v[ia] for k, v in a.items()}
            sb = {k: v[ib] for k, v in b.items()}
            j, sep = match_sides(sa, sb, radius)
            hit = j >= 0
            # stars of both: L4 point vs roman-phot point (or bright star)
            star_a = np.isin(sa['kind'], kinds)
            jj = np.where(hit, j, 0)
            star_b = hit & np.isin(sb['kind'][jj], ['point', 'bright_star'])
            both = star_a & star_b
            dm = sa['mag'] - sb['mag'][jj]
            with np.errstate(divide='ignore', invalid='ignore'):
                snr_a = 1.0857 / sa['err']
                snr_b = 1.0857 / sb['err'][jj]
                snr_pb = 1.0857 / sb['err']
            hi = both & (snr_a > snr_min) & (snr_b > snr_min) & np.isfinite(dm)
            # roman-phot point sources the L4 catalog missed (reverse match)
            jb, _ = match_sides(sb, sa, radius)
            pb = np.isin(sb['kind'], ['point'])
            pb_hi = pb & (snr_pb > snr_min)
            row = dict(exp_label=lab, filter=filt, sca=int(sca),
                       n_l4=len(ia), n_l4_point=int(star_a.sum()),
                       n_phot=len(ib), n_phot_point=int(pb.sum()),
                       n_matched=int(hit.sum()), n_star_both=int(both.sum()),
                       l4_point_matched_frac=float(hit[star_a].mean()) if star_a.any() else np.nan,
                       phot_point_in_l4_frac=float((jb[pb] >= 0).mean()) if pb.any() else np.nan,
                       phot_point_hi_in_l4_frac=(float((jb[pb_hi] >= 0).mean())
                                                 if pb_hi.any() else np.nan),
                       l4_point_called_ext_by_phot=float(
                           (hit & star_a & (sb['kind'][jj] == 'extended')).sum()
                           / max(1, (hit & star_a).sum())),
                       phot_point_called_ext_by_l4=float(
                           ((jb >= 0) & pb & (sa['kind'][np.where(jb >= 0, jb, 0)] == 'extended'))
                           .sum() / max(1, ((jb >= 0) & pb).sum())),
                       n_hi=int(hi.sum()),
                       dmag_median=float(np.median(dm[hi])) if hi.any() else np.nan,
                       dmag_rsigma=float(_rsig(dm[hi])),
                       sep_median_mas=float(np.nanmedian(sep[hit]) * 1e3) if hit.any() else np.nan)
            rows.append(row)
            k = np.flatnonzero(both & np.isfinite(dm))
            matches.append(dict(exp_label=np.full(len(k), lab), filter=np.full(len(k), filt),
                                sca=np.full(len(k), sca), ra=sa['ra'][k], dec=sa['dec'][k],
                                mag_l4=sa['mag'][k], err_l4=sa['err'][k],
                                mag_phot=sb['mag'][jj[k]], err_phot=sb['err'][jj[k]],
                                kind_phot=sb['kind'][jj[k]], sep_mas=sep[k] * 1e3))
            if not quiet:
                _log(f'{lab} SCA {sca:2d}: L4 {row["n_l4"]} ({row["n_l4_point"]} point), '
                     f'roman-phot {row["n_phot"]}; matched {row["n_matched"]}; '
                     f'Δmag (L4 − phot, SNR>{snr_min:g}) {row["dmag_median"]:+.4f} '
                     f'± {row["dmag_rsigma"]:.4f} (n {row["n_hi"]})')
    if not rows:
        raise SystemExit('[roman_l4] nothing to compare (no common SCA)')
    keys = list(rows[0])
    _write_csv(os.path.join(out_dir, 'l4_vs_phot_scas.csv'), keys,
               [[r[k] for r in rows] for k in keys])
    m = {k: np.concatenate([x[k] for x in matches]) for k in matches[0]}
    mk = list(m)
    _write_csv(os.path.join(out_dir, 'l4_vs_phot_matches.csv'), mk, [m[k] for k in mk])
    mag_rows = _mag_table(m, snr_min)
    if mag_rows:
        kk = list(mag_rows[0])
        _write_csv(os.path.join(out_dir, 'l4_vs_phot_mag.csv'), kk,
                   [[r[k] for r in mag_rows] for k in kk])
    _plot(m, rows, os.path.join(out_dir, 'l4_vs_phot.png'), snr_min)
    _log(f'wrote {out_dir}/l4_vs_phot_{{scas,mag,matches}}.csv + l4_vs_phot.png')
    return rows


def _mag_table(m, snr_min):
    """Per filter x 0.5-mag bin of the roman-phot magnitude: matched stars'
    median Δmag, its robust scatter, and the scatter expected from the two
    quoted errors."""
    out = []
    for f in sorted(set(m['filter'])):
        s = m['filter'] == f
        mp = m['mag_phot'][s]
        if not np.isfinite(mp).any():
            continue
        edges = np.arange(np.floor(np.nanmin(mp) * 2) / 2, np.nanmax(mp) + 0.5, 0.5)
        dm = m['mag_l4'][s] - mp
        exp_err = np.hypot(m['err_l4'][s], m['err_phot'][s])
        for lo in edges[:-1]:
            b = (mp >= lo) & (mp < lo + 0.5) & np.isfinite(dm)
            if b.sum() < 5:
                continue
            out.append(dict(filter=f, mag_lo=round(float(lo), 2), n=int(b.sum()),
                            dmag_median=float(np.median(dm[b])), dmag_rsigma=float(_rsig(dm[b])),
                            expected_sigma=float(np.median(exp_err[b]))))
    return out


def _plot(m, rows, path, snr_min):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    filters = sorted(set(m['filter']))
    fig, axes = plt.subplots(2, len(filters), figsize=(4.2 * len(filters), 7.0),
                             squeeze=False)
    for c, f in enumerate(filters):
        s = m['filter'] == f
        mp, dm = m['mag_phot'][s], m['mag_l4'][s] - m['mag_phot'][s]
        ax = axes[0, c]
        ax.plot(mp, dm, ',', color='0.3', alpha=0.5, rasterized=True)
        med = [r for r in _mag_table({k: v[s] for k, v in m.items()}, snr_min)]
        if med:
            x = [r['mag_lo'] + 0.25 for r in med]
            y = np.array([r['dmag_median'] for r in med])
            e = np.array([r['dmag_rsigma'] for r in med])
            ax.plot(x, y, 'o-', color='C3', ms=3, label='median')
            ax.fill_between(x, y - e, y + e, color='C3', alpha=0.2, label='robust σ')
        good = np.isfinite(dm)
        if good.any():
            lo, hi = np.nanpercentile(dm[good], [2, 98])
            pad = max(0.05, 0.2 * (hi - lo))
            ax.set_ylim(lo - pad, hi + pad)
        ax.axhline(0, color='k', lw=0.6)
        ax.set_title(f'{f.upper()}: matched stars')
        ax.set_xlabel('roman-phot mag (AB)')
        ax.set_ylabel('MAST L4 − roman-phot (mag)')
        ax.legend(fontsize=7, loc='upper left')
        ax = axes[1, c]
        rs = [r for r in rows if r['filter'] == f]
        scas = [r['sca'] for r in rs]
        for key, lab, mk in (('l4_point_matched_frac', 'L4 point found by roman-phot', 'o'),
                             ('phot_point_in_l4_frac', 'roman-phot point found in L4', 's'),
                             ('phot_point_hi_in_l4_frac', f'... SNR > {snr_min:g}', '^')):
            ax.plot(scas, [r[key] for r in rs], mk, ms=4, alpha=0.7, label=lab, ls='none')
        ax.set_ylim(0, 1.05)
        ax.set_xlabel('SCA')
        ax.set_ylabel('fraction (each point = one exposure)')
        ax.set_xticks(sorted(set(scas)))
        ax.legend(fontsize=7, loc='lower left')
    fig.suptitle('MAST L4 source catalogs vs roman-phot', fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


# ---------------------------------------------------------------------------
# L4 next to roman-phot's own catalogs (roman-phot, `roman-l4 merge`)
# ---------------------------------------------------------------------------

# roman-phot catalogs that get the l4_* columns: (file suffix, kind, id column)
PHOT_TABLES = (('point_sources', 'point', 'source_id'),
               ('bright_stars', 'bright_star', 'source_id'),
               ('extended_sources', 'extended', 'label'),
               ('artifacts', 'artifact', 'label'))
# Columns added to every roman-phot row (blank / NaN / -1 without a match).
# Magnitudes are AB from the L4 nJy fluxes; mag_aper = 0.4" aperture divided
# by the file's encircled-energy fraction (a total magnitude, like roman-phot's
# ap_corr); fluxes in nJy as MAST gives them. Flags are kept, not applied.
MERGE_COLUMNS = ('l4_label', 'l4_sep_mas', 'l4_class', 'l4_mag_psf', 'l4_mag_psf_err',
                 'l4_mag_aper', 'l4_mag_aper_err', 'l4_mag_kron', 'l4_mag_kron_err',
                 'l4_psf_flux', 'l4_aper04_flux', 'l4_kron_flux', 'l4_warning_flags',
                 'l4_psf_flags', 'l4_image_flags', 'l4_psf_gof', 'l4_sharpness', 'l4_fwhm')
_INT_COLUMNS = ('l4_label', 'l4_warning_flags', 'l4_psf_flags', 'l4_image_flags')
# {exp_label}_l4.csv: every L4 row, with the roman-phot row it matched
L4_TABLE_COLUMNS = ('sca', 'label', 'x', 'y', 'ra', 'dec', 'class', 'mag_psf', 'mag_psf_err',
                    'mag_aper', 'mag_aper_err', 'mag_kron', 'mag_kron_err', 'psf_flux',
                    'psf_flux_err', 'aper04_flux', 'aper04_flux_err', 'kron_flux',
                    'kron_flux_err', 'segment_flux', 'warning_flags', 'psf_flags',
                    'image_flags', 'psf_gof', 'sharpness', 'roundness1', 'fwhm',
                    'segment_area', 'phot_table', 'phot_id', 'phot_sep_mas', 'phot_mag_ab')
# Per-SCA columns added to roman-phot's {exp_label}_summary.csv
SUMMARY_COLUMNS = ('l4_n_sources', 'l4_n_matched', 'l4_matched_frac', 'l4_point_matched_frac',
                   'l4_n_dmag', 'l4_dmag_psf', 'l4_dmag_psf_rsigma', 'l4_dmag_aper',
                   'l4_dmag_aper_rsigma', 'l4_romancal', 'l4_file')
MATCH_RADIUS = 0.1          # arcsec, point-like rows (median separation 2-5 mas on 1043)
EXT_MATCH_RADIUS = 0.3      # arcsec, extended rows (segment vs Kron centroids)


def l4_filename(visit_id, exposure, sca, filt):
    """The MAST L4 catalog name of one SCA file."""
    return f'r{visit_id}_{int(exposure):04d}_wfi{int(sca):02d}_{filt.lower()}_cat.parquet'


def _mag(flux, err):
    flux, err = np.asarray(flux, float), np.asarray(err, float)
    with np.errstate(divide='ignore', invalid='ignore'):
        mag = np.where(flux > 0, NJY_ZP - 2.5 * np.log10(flux), np.nan)
        merr = np.where(flux > 0, 1.0857 * err / flux, np.nan)
    return mag, merr


def l4_rows(path):
    """One L4 parquet as {L4_TABLE_COLUMNS name: array} (no phot_* yet) +
    its flat metadata. Rows without a sky position are dropped."""
    cols, meta = read_l4(path)
    n = len(cols['label'])

    def c(name, fill=np.nan, dtype=float):
        return np.asarray(cols[name], dtype) if name in cols else np.full(n, fill, dtype)

    ok = np.isfinite(c('ra')) & np.isfinite(c('dec'))
    aper, aper_err, _ = star_flux(cols, meta, 'aper04') if 'aper04_flux' in cols else (
        np.full(n, np.nan), np.full(n, np.nan), None)
    out = dict(label=c('label', -1, np.int64), x=c('x_centroid'), y=c('y_centroid'),
               ra=c('ra'), dec=c('dec'),
               **{'class': np.where(c('is_extended', False, bool), 'extended', 'point')})
    out['mag_psf'], out['mag_psf_err'] = _mag(c('psf_flux'), c('psf_flux_err'))
    out['mag_aper'], out['mag_aper_err'] = _mag(aper, aper_err)
    out['mag_kron'], out['mag_kron_err'] = _mag(c('kron_flux'), c('kron_flux_err'))
    for k in ('psf_flux', 'psf_flux_err', 'aper04_flux', 'aper04_flux_err', 'kron_flux',
              'kron_flux_err', 'segment_flux', 'psf_gof', 'sharpness', 'roundness1', 'fwhm',
              'segment_area'):
        out[k] = c(k)
    for k in ('warning_flags', 'psf_flags', 'image_flags'):
        out[k] = c(k, 0, np.int64)
    return {k: v[ok] for k, v in out.items()}, meta


def match_l4(ra, dec, radius, l4):
    """One-to-one match of roman-phot rows (ra, dec; `radius` arcsec, a
    scalar or one per row) to the L4 rows of the same SCA file: each row
    takes its nearest L4 source within its radius, and an L4 source claimed
    by several rows stays with the closest. Returns (L4 index or -1, sep arcsec)."""
    ra, dec = np.asarray(ra, float), np.asarray(dec, float)
    radius = np.broadcast_to(np.asarray(radius, float), ra.shape)
    n = len(ra)
    j, sep = np.full(n, -1), np.full(n, np.nan)
    ok = np.isfinite(ra) & np.isfinite(dec)
    if not ok.any() or not len(l4['ra']):
        return j, sep
    jj, ss = match_sides(dict(ra=ra[ok], dec=dec[ok]), l4, float(radius[ok].max()))
    j[ok], sep[ok] = jj, ss
    j[~(sep <= radius)] = -1
    hit = np.flatnonzero(j >= 0)
    hit = hit[np.argsort(sep[hit], kind='stable')]
    _, first = np.unique(j[hit], return_index=True)
    keep = np.zeros(n, bool)
    keep[hit[first]] = True
    j[~keep] = -1
    sep[j < 0] = np.nan
    return j, sep


def merge_values(j, sep, l4):
    """{MERGE_COLUMNS name: array} for rows matched (j, sep) to `l4` (l4_rows)."""
    n, hit = len(j), j >= 0
    jj = np.where(hit, j, 0)
    out = {}
    src = dict(l4_label='label', l4_class='class', l4_mag_psf='mag_psf',
               l4_mag_psf_err='mag_psf_err', l4_mag_aper='mag_aper',
               l4_mag_aper_err='mag_aper_err', l4_mag_kron='mag_kron',
               l4_mag_kron_err='mag_kron_err', l4_psf_flux='psf_flux',
               l4_aper04_flux='aper04_flux', l4_kron_flux='kron_flux',
               l4_warning_flags='warning_flags', l4_psf_flags='psf_flags',
               l4_image_flags='image_flags', l4_psf_gof='psf_gof',
               l4_sharpness='sharpness', l4_fwhm='fwhm')
    for name in MERGE_COLUMNS:
        if name == 'l4_sep_mas':
            out[name] = np.where(hit, sep * 1e3, np.nan)
            continue
        v = l4[src[name]][jj] if len(l4['ra']) else np.zeros(n, l4[src[name]].dtype)
        if name == 'l4_class':
            out[name] = np.where(hit, v, '').astype('U8')
        elif name in _INT_COLUMNS:
            out[name] = np.where(hit, v, -1).astype(np.int64)
        else:
            out[name] = np.where(hit, v, np.nan).astype(float)
    return out


def empty_merge_values(n):
    """MERGE_COLUMNS for n rows without an L4 match."""
    empty = {k: np.zeros(0, np.int64 if k in ('label', 'warning_flags', 'psf_flags',
                                                'image_flags') else 'U8' if k == 'class'
                         else float)
             for k in ('ra', 'label', 'class', 'mag_psf', 'mag_psf_err', 'mag_aper',
                       'mag_aper_err', 'mag_kron', 'mag_kron_err', 'psf_flux', 'aper04_flux',
                       'kron_flux', 'warning_flags', 'psf_flags', 'image_flags', 'psf_gof',
                       'sharpness', 'fwhm')}
    return merge_values(np.full(n, -1), np.full(n, np.nan), empty)


def merge_sca(phot, l4, *, radius=MATCH_RADIUS, ext_radius=EXT_MATCH_RADIUS, snr_min=50.0):
    """Match one SCA file's roman-phot rows to its L4 rows.

    phot: {kind: dict(ra, dec, id, mag, mag_err) arrays} for the PHOT_TABLES
    kinds present. Returns ({kind: merge_values dict}, l4 with phot_table /
    phot_id / phot_sep_mas / phot_mag_ab added, summary stats dict)."""
    kinds = [k for _, k, _ in PHOT_TABLES if k in phot]
    sizes = [len(phot[k]['ra']) for k in kinds]
    cat = {f: np.concatenate([np.asarray(phot[k][f], float) for k in kinds]) if kinds
           else np.zeros(0) for f in ('ra', 'dec', 'mag', 'mag_err')}
    ids = np.concatenate([np.asarray(phot[k]['id']).astype(str) for k in kinds]) if kinds \
        else np.zeros(0, 'U1')
    kind = np.concatenate([np.full(s, k) for k, s in zip(kinds, sizes)]) if kinds \
        else np.zeros(0, 'U1')
    rad = np.where(kind == 'extended', ext_radius, radius)
    j, sep = match_l4(cat['ra'], cat['dec'], rad, l4)
    vals = merge_values(j, sep, l4)
    per_kind, start = {}, 0
    for k, s in zip(kinds, sizes):
        per_kind[k] = {c: v[start:start + s] for c, v in vals.items()}
        start += s
    n4 = len(l4['ra'])
    l4 = dict(l4)
    l4['phot_table'] = np.full(n4, '', 'U12')
    l4['phot_id'] = np.full(n4, '', object)
    l4['phot_sep_mas'] = np.full(n4, np.nan)
    l4['phot_mag_ab'] = np.full(n4, np.nan)
    hit = np.flatnonzero(j >= 0)
    l4['phot_table'][j[hit]] = kind[hit]
    l4['phot_id'][j[hit]] = ids[hit]
    l4['phot_sep_mas'][j[hit]] = sep[hit] * 1e3
    l4['phot_mag_ab'][j[hit]] = cat['mag'][hit]
    # roman-phot point sources vs clean L4 point sources, both SNR > snr_min
    n_pt = int((kind == 'point').sum())
    pt = (kind == 'point') & (j >= 0)
    dpsf = dap = np.full(len(j), np.nan)
    if n4:
        jj = np.where(pt, j, 0)
        with np.errstate(divide='ignore', invalid='ignore'):
            good = (pt & (1.0857 / cat['mag_err'] > snr_min)
                    & (l4['mag_psf_err'][jj] < 1.0857 / snr_min)
                    & (l4['class'][jj] == 'point') & (l4['warning_flags'][jj] == 0))
        dpsf = np.where(good & (l4['psf_flags'][jj] == 0), l4['mag_psf'][jj] - cat['mag'], np.nan)
        dap = np.where(good, l4['mag_aper'][jj] - cat['mag'], np.nan)

    def med(x):
        return float(np.nanmedian(x)) if np.isfinite(x).any() else np.nan

    stats = dict(l4_n_sources=n4, l4_n_matched=int(len(hit)),
                 l4_matched_frac=len(hit) / n4 if n4 else np.nan,
                 l4_point_matched_frac=float(pt.sum() / n_pt) if n_pt else np.nan,
                 l4_n_dmag=int(np.isfinite(dap).sum()),
                 l4_dmag_psf=med(dpsf), l4_dmag_psf_rsigma=float(_rsig(dpsf)),
                 l4_dmag_aper=med(dap), l4_dmag_aper_rsigma=float(_rsig(dap)))
    return per_kind, l4, stats


def write_l4_table(path, parts):
    """{exp_label}_l4.csv from [(sca, l4 dict from merge_sca)]."""
    cols = [[] for _ in L4_TABLE_COLUMNS]
    for sca, l4 in parts:
        n = len(l4['ra'])
        for i, c in enumerate(L4_TABLE_COLUMNS):
            cols[i].append(np.full(n, sca) if c == 'sca' else l4[c])
    _write_csv(path, list(L4_TABLE_COLUMNS),
               [np.concatenate(c) if c else [] for c in cols])


_LOGINS = {}


def _login(server=None):
    """One MAST login per server for the whole run (merge of many folders)."""
    if server not in _LOGINS:
        from roman_mast import connect
        _LOGINS[server] = connect(server=server)
    return _LOGINS[server]


def find_or_fetch(names, dest_dir, *, search_dirs=(), missions=None, server=None, workers=8,
                  download=True, attempts=3, wait_s=15, quiet=False):
    """{sca: path} of the L4 parquets `names` ({sca: MAST filename}) in
    `dest_dir`: already there, else copied from the first of `search_dirs`
    that has it (an older <exp>/l2/, roman-l4 fetch's / roman-asdf's
    <program>/l2/ cache, the folder of a local `_cal.asdf`), else downloaded
    from MAST (`missions`, or a fresh login on `server`; not with
    download=False; `attempts` tries per file, `wait_s` x try number apart). SCAs MAST has no catalog for are
    left out."""
    import shutil
    out, todo = {}, []
    for sca, fn in sorted(names.items()):
        dest = os.path.join(dest_dir, fn)
        if os.path.exists(dest):
            out[sca] = dest
            continue
        src = next((os.path.join(d, fn) for d in search_dirs
                    if d and os.path.exists(os.path.join(d, fn))), None)
        if src:
            os.makedirs(dest_dir, exist_ok=True)
            tmp = f'{dest}.tmp-{os.getpid()}'
            shutil.copyfile(src, tmp)
            os.replace(tmp, dest)
            out[sca] = dest
        else:
            todo.append((sca, fn, dest))
    if todo and download:
        from roman_asdf import download_files
        if missions is None or getattr(missions, 'is_local', False):
            missions = _login(server)
        rows = download_files(missions, [(fn, d) for _, fn, d in todo], workers=workers,
                              attempts=attempts, wait_s=wait_s)
        state = {r['filename']: r for r in rows}
        for sca, fn, dest in todo:
            if state[fn]['state'] in ('ok', 'exists'):
                out[sca] = dest
        bad = [r for r in rows if r['state'] == 'failed']
        if bad:
            _log(f'WARNING: {len(bad)} L4 catalog download(s) failed: {bad[0]["error"]}')
    if not out and os.path.isdir(dest_dir) and not os.listdir(dest_dir):
        os.rmdir(dest_dir)          # nothing came: no empty folder left behind
    if not quiet:
        _log(f'L4 catalogs: {len(out)}/{len(names)} SCA(s) in {dest_dir}')
    return out


def _table_arrays(tbl, kind):
    """dict(ra, dec, id, mag, mag_err) of an astropy table (roman-phot's)."""
    n = len(tbl)

    def col(name, fill=np.nan, dtype=float):
        if name not in tbl.colnames:
            return np.full(n, fill, dtype)
        v = tbl[name]
        v = v.filled(fill) if hasattr(v, 'filled') else v
        return np.asarray(v, dtype)

    idc = next(i for _, k, i in PHOT_TABLES if k == kind)
    return dict(ra=col('ra'), dec=col('dec'), id=col(idc, -1, np.int64),
                mag=col('mag_ab'), mag_err=col('mag_err'))


_RESULT_KEYS = dict(point='point_table', bright_star='bright_star_table',
                    extended='ext_table', artifact='artifact_table')


def attach_to_results(results, l4_paths, *, radius=MATCH_RADIUS, ext_radius=EXT_MATCH_RADIUS,
                      quiet=False):
    """roman-phot: add MERGE_COLUMNS to every table of `results` (in place;
    SCAs without an L4 catalog get blanks, so the tables still stack) and
    return ({sca: summary stats}, [(sca, l4 rows)] for write_l4_table)."""
    stats, parts = {}, []
    for r in results:
        sca = r['sca']
        tables = {k: r[key] for k, key in _RESULT_KEYS.items() if r.get(key) is not None}
        l4 = None
        if sca in l4_paths:
            try:
                l4, meta = l4_rows(l4_paths[sca])
            except Exception as exc:        # noqa: BLE001 - a bad file: blanks, not a crash
                _log(f'WARNING: SCA {sca}: L4 catalog unreadable: {type(exc).__name__}: {exc}')
        if l4 is None:
            for t in tables.values():
                for c, v in empty_merge_values(len(t)).items():
                    t[c] = v
            continue
        per_kind, l4, st = merge_sca({k: _table_arrays(t, k) for k, t in tables.items()}, l4,
                                     radius=radius, ext_radius=ext_radius)
        for k, t in tables.items():
            for c, v in per_kind[k].items():
                t[c] = v
        st.update(l4_romancal=meta.get('source_catalog.versions.romancal', ''),
                  l4_file=os.path.basename(l4_paths[sca]))
        stats[sca] = st
        parts.append((sca, l4))
        if not quiet:
            _log(f'SCA {sca:2d}: {st["l4_n_matched"]}/{st["l4_n_sources"]} L4 sources matched; '
                 f'roman-phot point sources with an L4 match {st["l4_point_matched_frac"]:.0%}; '
                 f'L4 − roman-phot (SNR > 50, n {st["l4_n_dmag"]}): psf '
                 f'{st["l4_dmag_psf"]:+.3f}, aper {st["l4_dmag_aper"]:+.3f} mag')
    return stats, parts


def summary_values(scas, stats):
    """{SUMMARY_COLUMNS name: list} for the summary rows `scas` (counts are
    ints, '' where the SCA has no L4 catalog)."""
    out = {}
    for c in SUMMARY_COLUMNS:
        blank = '' if c in ('l4_romancal', 'l4_file') or c.startswith('l4_n_') else np.nan
        out[c] = [stats.get(int(s), {}).get(c, blank) for s in scas]
    return out


def add_summary_columns(summary, stats):
    """SUMMARY_COLUMNS on roman-phot's summary table (astropy), one per SCA row."""
    from astropy.table import MaskedColumn
    for c, v in summary_values(summary['sca'], stats).items():
        if c.startswith('l4_n_'):
            summary[c] = MaskedColumn([0 if x == '' else x for x in v], dtype=np.int64,
                                      mask=[x == '' for x in v])
        else:
            summary[c] = np.array(v, dtype=str if isinstance(v[0], str) else float)


# ---------------------------------------------------------------------------
# `roman-l4 merge`: the same for roman-phot folders written before
# ---------------------------------------------------------------------------

def _scan_csv(path, names, text=()):
    """(header, {name: array}) of selected columns, streamed (csv module:
    point-source tables reach several GB). Floats (NaN where empty), except
    the `text` columns (lists of str)."""
    from array import array
    with open(path, newline='') as f:
        rd = csv.reader(f)
        header = next(rd, [])
        idx = {n: header.index(n) for n in names if n in header}
        out = {n: [] if n in text else array('d') for n in idx}
        for row in rd:
            if not row:
                continue
            for n, i in idx.items():
                v = row[i] if i < len(row) else ''
                if n in text:
                    out[n].append(v)
                else:
                    try:
                        out[n].append(float(v))
                    except ValueError:
                        out[n].append(np.nan)
    return header, {n: (v if n in text else np.frombuffer(v, float)) for n, v in out.items()}


def _cell(v):
    """A cell as roman-phot (astropy) writes it: NaN as 'nan'."""
    if isinstance(v, (float, np.floating)):
        return 'nan' if np.isnan(v) else repr(float(v))
    return str(v)


def _rewrite_csv(path, add, *, n_rows):
    """Append the columns `add` ({name: array of n_rows}) to a CSV. Without
    earlier l4_* columns every line is kept byte for byte and the cells go
    on the end; with them (a re-run) the old cells are dropped first and the
    lines rewritten by the csv module."""
    names = list(add)
    tmp = f'{path}.tmp-{os.getpid()}'
    with open(path, newline='') as f, open(tmp, 'w', newline='') as g:
        first = f.readline()
        header = next(csv.reader([first]))
        old = [i for i, h in enumerate(header) if h in MERGE_COLUMNS or h in add]
        eol = '\r\n' if first.endswith('\r\n') else '\n'
        w = csv.writer(g, lineterminator=eol)
        if old:
            keep = [i for i in range(len(header)) if i not in set(old)]
            w.writerow([header[i] for i in keep] + names)
        else:
            g.write(first.rstrip('\r\n') + ',' + ','.join(names) + eol)
        cols = [add[n] for n in names]
        k = 0
        for line in f:
            if not line.strip():
                continue
            if k >= n_rows:
                raise ValueError(f'{path}: more rows than read before')
            extra = [_cell(c[k]) for c in cols]
            if old:
                row = next(csv.reader([line]))
                w.writerow([row[i] for i in keep] + extra)
            else:
                g.write(line.rstrip('\r\n') + ',' + ','.join(
                    f'"{e}"' if (',' in e or '"' in e) else e for e in extra) + eol)
            k += 1
        if k != n_rows:
            raise ValueError(f'{path}: {k} rows, expected {n_rows}')
    os.replace(tmp, path)


def exposure_l4_dirs(exp_dir):
    """(dest, old) for a roman-phot exposure folder: <exp_dir>/l4/, where the
    L4 parquets go, and the older folders to copy them from first
    (<exp_dir>/l2/: roman-phot / roman-l4 merge before issue #242, or
    roman-asdf --kinds cat_sca into the exposure folder)."""
    return (os.path.join(exp_dir, EXP_L4_DIR),
            [os.path.join(exp_dir, d) for d in OLD_EXP_L4_DIRS])


def merge_exposure(exp_dir, *, radius=MATCH_RADIUS, ext_radius=EXT_MATCH_RADIUS,
                   missions=None, server=None, search_dirs=(), workers=8, quiet=False,
                   fetch=True):
    """`roman-l4 merge` for one roman-phot exposure folder: L4 parquets into
    <exp_dir>/l4/ (from an older <exp_dir>/l2/, the cache or MAST), l4_*
    columns on its catalogs, {label}_l4.csv and the summary's l4_* columns. Returns the per-SCA stats, or None when
    the exposure has no summary or no L4 catalog."""
    from roman_catalog import _LABEL_RE
    exp_dir = os.path.abspath(exp_dir)
    label = os.path.basename(exp_dir)
    m = _LABEL_RE.match(label)
    sp = os.path.join(exp_dir, f'{label}_summary.csv')
    if not m or not os.path.exists(sp):
        _log(f'{label}: not a finished roman-phot exposure folder, skipped')
        return None
    _, s = _scan_csv(sp, ['sca'])
    scas = sorted({int(x) for x in s.get('sca', []) if np.isfinite(x)})
    names = {sca: l4_filename(m['visit_id'], m['exposure'], sca, m['filter']) for sca in scas}
    prog_l2 = os.path.join(os.path.dirname(os.path.dirname(exp_dir)), 'l2')
    dest, old = exposure_l4_dirs(exp_dir)
    paths = find_or_fetch(names, dest, search_dirs=(*old, prog_l2, *search_dirs),
                          missions=missions, server=server, workers=workers,
                          download=fetch, quiet=quiet)
    if not paths:
        _log(f'{label}: no L4 catalog for SCA(s) {scas}')
        return None
    l4s = {}
    for sca, p in paths.items():
        try:
            l4s[sca] = l4_rows(p)
        except Exception as exc:            # noqa: BLE001
            _log(f'WARNING {label} SCA {sca}: L4 catalog unreadable: {exc}')
    # roman-phot rows per table, grouped by SCA
    tabs = {}
    for suffix, kind, idc in PHOT_TABLES:
        p = os.path.join(exp_dir, f'{label}_{suffix}.csv')
        if os.path.exists(p):
            _, t = _scan_csv(p, ['sca', 'ra', 'dec', idc, 'mag_ab', 'mag_err'], text=(idc,))
            n = len(next(iter(t.values()), []))
            nan = np.full(n, np.nan)
            tabs[kind] = (p, n, dict(sca=t.get('sca', nan), ra=t.get('ra', nan),
                                     dec=t.get('dec', nan),
                                     id=np.array(t.get(idc, [''] * n)),
                                     mag=t.get('mag_ab', nan), mag_err=t.get('mag_err', nan)))
    add = {k: empty_merge_values(n) for k, (_, n, _) in tabs.items()}
    stats, parts = {}, []
    for sca in sorted(l4s):
        l4, meta = l4s[sca]
        sel = {k: np.flatnonzero(a['sca'] == sca) for k, (_, _, a) in tabs.items()}
        phot = {k: {c: v[sel[k]] for c, v in tabs[k][2].items()} for k in tabs}
        per_kind, l4, st = merge_sca(phot, l4, radius=radius, ext_radius=ext_radius)
        for k in tabs:
            for c, v in per_kind[k].items():
                add[k][c][sel[k]] = v
        st.update(l4_romancal=meta.get('source_catalog.versions.romancal', ''),
                  l4_file=os.path.basename(paths[sca]))
        stats[sca] = st
        parts.append((sca, l4))
    for k, (p, n, _) in tabs.items():
        _rewrite_csv(p, add[k], n_rows=n)
    # {label}_sources.csv = point rows then extended rows (roman-phot's vstack)
    src = os.path.join(exp_dir, f'{label}_sources.csv')
    if os.path.exists(src) and 'point' in tabs and 'extended' in tabs:
        n_src = sum(1 for line in open(src) if line.strip()) - 1
        n_pt, n_ex = tabs['point'][1], tabs['extended'][1]
        if n_src == n_pt + n_ex:
            _rewrite_csv(src, {c: np.concatenate([add['point'][c], add['extended'][c]])
                               for c in MERGE_COLUMNS}, n_rows=n_src)
        else:
            _log(f'WARNING {label}: {label}_sources.csv has {n_src} rows, not point + '
                 f'extended ({n_pt} + {n_ex}); left without l4_* columns')
    write_l4_table(os.path.join(exp_dir, f'{label}_l4.csv'), parts)
    # summary: l4_* columns per SCA row
    _, s = _scan_csv(sp, ['sca'])
    srows = [int(x) if np.isfinite(x) else -1 for x in s.get('sca', [])]
    _rewrite_csv(sp, summary_values(srows, stats), n_rows=len(srows))
    if not quiet:
        tot = sum(st['l4_n_sources'] for st in stats.values())
        hit = sum(st['l4_n_matched'] for st in stats.values())
        dm = [st['l4_dmag_aper'] for st in stats.values() if np.isfinite(st['l4_dmag_aper'])]
        _log(f'{label}: {len(stats)} SCA(s), {hit}/{tot} L4 sources matched'
             + (f'; median L4 aper − roman-phot {np.median(dm):+.3f} mag' if dm else ''))
    return stats


def _merge_cli(args):
    from roman_catalog import _exposure_dirs
    dirs = _exposure_dirs([os.path.expanduser(p) for p in args.paths])
    if not dirs:
        raise SystemExit(f'[roman_l4] no roman-phot exposure folder in {args.paths}')
    _log(f'{len(dirs)} roman-phot exposure folder(s)')
    n_ok = 0
    for i, d in enumerate(sorted(dirs), 1):
        if not args.quiet:
            _log(f'[{i}/{len(dirs)}] {os.path.basename(d)}')
        st = merge_exposure(d, radius=args.match_radius, ext_radius=args.ext_match_radius,
                            server=args.server, search_dirs=args.cache_dir or (),
                            workers=args.workers, quiet=args.quiet,
                            fetch=not args.no_download)
        n_ok += st is not None
    _log(f'{n_ok}/{len(dirs)} exposure folder(s) merged')
    return 0 if n_ok else 1


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def _default_root():
    return os.environ.get('ROMAN_PHOT_OUTPUT_ROOT') or os.getcwd()


def _add_convert_args(p):
    p.add_argument('--star-flux', choices=sorted(STAR_FLUXES), default='psf',
                   help='Flux of point sources (default psf). aperNN = the NN/10 arcsec '
                        "aperture divided by the file's encircled-energy fraction.")
    p.add_argument('--keep-flagged', action='store_true',
                   help='Keep fluxes of rows with warning_flags (and, with psf, psf_flags) '
                        '!= 0; by default they are NaN.')
    p.add_argument('--max-sharpness', type=float, default=1.2,
                   help='Point rows sharper than this (DAOFind sharpness; hot pixels, cosmic '
                        'rays ~1.25-1.3) go to the artifacts table (default 1.2; 0 = off)')
    import roman_zp_correct
    roman_zp_correct.add_cli_options(p, what='mag_ab values')


def _zp_corr(args):
    import roman_zp_correct
    return roman_zp_correct.from_cli(args.zp_correction, args.no_zp_correction)


def _fetch(args, ap):
    from roman_asdf import (download_files, exposure_folders, list_for_folders, plan_files)
    from roman_mast import list_data_from_args, parse_int_spec, print_summary
    exposures = set(parse_int_spec(args.exposures) or [])
    scas = set(parse_int_spec(args.scas) or [])
    args.kinds = 'cat_sca'
    args.data_level = None
    if args.l2_dir:
        ap.error('--l2-dir reads local files; roman-l4 fetch downloads from MAST')
    wanted = None
    if args.exp_dirs:
        if args.detector or args.exposure or args.days or args.start_date:
            ap.error('with roman-phot folders, use --scas / --exposures, not '
                     '--detector / --exposure / --days / --start-date')
        dest = exposure_folders(
            args.exp_dirs, filters=(args.optical_element.split(',')
                                    if args.optical_element else None),
            program=args.program, execution_plan=args.execution_plan, pass_=args.pass_,
            segment=args.segment, observation=args.observation, visit=args.visit,
            visit_id=args.visit_id, exclude_visit_id=args.exclude_visit_id,
            exposures=exposures, no_dark=args.no_dark)
        if not dest:
            print('\nNo roman-phot exposure folder matches.')
            return 1
        wanted = set(dest)
        # <root>/<program>/exposures/<label> -> <root>
        first = os.path.abspath(next(iter(dest.values())))
        root = args.output_root or os.path.dirname(os.path.dirname(os.path.dirname(first)))
        _log(f'{len(dest)} roman-phot exposure folder(s), {len({v for v, _ in dest})} visit(s)')
        results = list_for_folders(args, dest)
    else:
        root = args.output_root or _default_root()
        results = [list_data_from_args(args)]
    root = os.path.abspath(os.path.expanduser(root))
    plan = plan_files([fn for r in results for fn in r.filenames], root,
                      exposures=exposures, scas=scas)
    plan = [(fn, d) for fn, d in plan if fn.endswith('_cat.parquet')]
    if wanted is not None:
        plan = [(fn, d) for fn, d in plan
                if (fn[1:20], int(fn[21:25])) in wanted]
    if args.list:
        for r in results:
            print_summary(r, max_rows=args.max_rows)
    if not plan:
        print('\nNo L4 catalogs match.')
        return 1
    programs = sorted({os.path.basename(os.path.dirname(os.path.dirname(d))) for _, d in plan})
    have = sum(os.path.exists(d) for _, d in plan)
    _log(f'{len(plan)} L4 catalog(s) for program(s) {",".join(programs)} '
         f'({have} cached) -> {root}/<program>/l2/')
    if args.list:
        return 0
    rows = download_files(results[-1].missions, plan, workers=args.workers,
                          overwrite=args.overwrite)
    counts = {s: sum(r['state'] == s for r in rows) for s in ('ok', 'exists', 'missing', 'failed')}
    _log(f"downloaded {counts['ok']} ({sum(r['bytes'] for r in rows if r['state'] == 'ok') / 1e6:.0f}"
         f" MB), {counts['exists']} cached, {counts['missing']} not on MAST, "
         f"{counts['failed']} failed")
    got = {(r['filename'][1:20], int(r['filename'][21:25])) for r in rows
           if r['state'] in ('ok', 'exists')}
    for prog in programs:
        convert(os.path.join(root, prog, 'l2'), os.path.join(root, prog, 'l4'),
                wanted=got, scas=scas, star=args.star_flux, keep_flagged=args.keep_flagged,
                max_sharpness=args.max_sharpness, zp_corr=_zp_corr(args))
        print(f'MAST L4 program folder: {os.path.join(root, prog, "l4")}')
    return 1 if counts['failed'] else 0


@roman_cmdlog.logged('roman-l4')
def main(argv=None):
    from roman_mast import add_list_data_args, parse_int_spec
    ap = argparse.ArgumentParser(
        prog='roman-l4', description=__doc__.split('\n\n')[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog='\n\n'.join(__doc__.split('\n\n')[1:]))
    sub = ap.add_subparsers(dest='cmd', required=True)

    f = sub.add_parser('fetch', help='Download (cache) MAST L4 catalogs and convert them',
                       formatter_class=argparse.RawDescriptionHelpFormatter)
    f.add_argument('exp_dirs', nargs='*', metavar='PHOT_DIR',
                   help='roman-phot program or exposure folder(s): fetch exactly those '
                        'exposures (the search flags then narrow them by name)')
    add_list_data_args(f)
    f.add_argument('--exposures', default=None, help="Exposure numbers: '2,3', '1-4'")
    f.add_argument('--scas', default=None, help="SCAs: '1,10', '1-18' (default all)")
    f.add_argument('--output-root', default=None,
                   help='Root: cache in <root>/<program>/l2/, folders in <root>/<program>/l4/. '
                        'Default: the roman-phot root of PHOT_DIR, else '
                        '$ROMAN_PHOT_OUTPUT_ROOT, else the current folder.')
    f.add_argument('--workers', type=int, default=8, help='Concurrent downloads (default 8)')
    f.add_argument('--overwrite', action='store_true', help='Download cached files again')
    f.add_argument('--list', action='store_true', help='Show what would be fetched, then stop')
    f.add_argument('--max-rows', type=int, default=50)
    _add_convert_args(f)

    c = sub.add_parser('convert', help='Rewrite the exposure folders from the cache (no MAST)')
    c.add_argument('program_dir', help='<root>/<program> (cache in l2/, output in l4/)')
    c.add_argument('--scas', default=None, help='Only these SCAs (default all cached)')
    c.add_argument('--out-dir', default=None,
                   help='L4 program folder to write (default <program_dir>/l4); e.g. '
                        '<program_dir>/l4_aper04 to keep a second flux choice next to it')
    _add_convert_args(c)

    m = sub.add_parser('compare', help='MAST L4 vs roman-phot, per exposure and SCA')
    m.add_argument('l4_dir', help='roman-l4 program folder (<root>/<program>/l4)')
    m.add_argument('phot_dir', help='roman-phot program folder')
    m.add_argument('--out-dir', default=None,
                   help='Default: <l4_dir>/analysis/l4_vs_phot')
    m.add_argument('--match-radius', type=float, default=0.1, metavar='ARCSEC')
    m.add_argument('--snr-min', type=float, default=50.0,
                   help='Δmag statistics from stars above this SNR in both (default 50)')
    m.add_argument('--quiet', action='store_true')

    g = sub.add_parser('merge', help="Add the L4 catalogs to roman-phot exposure folders "
                                     "(what roman-phot does by default now)")
    g.add_argument('paths', nargs='+', metavar='PHOT_DIR',
                   help='roman-phot exposure folder(s), exposures/ folders or program folders')
    g.add_argument('--match-radius', type=float, default=MATCH_RADIUS, metavar='ARCSEC',
                   help=f'Point sources, bright stars, artifacts (default {MATCH_RADIUS})')
    g.add_argument('--ext-match-radius', type=float, default=EXT_MATCH_RADIUS, metavar='ARCSEC',
                   help=f'Extended sources (default {EXT_MATCH_RADIUS})')
    g.add_argument('--cache-dir', action='append', default=None, metavar='DIR',
                   help='Also look here for *_cat.parquet before downloading (repeatable; '
                        '<exp>/l2/ and <program>/l2/ are always looked in)')
    g.add_argument('--no-download', action='store_true',
                   help='Only use catalogs already on disk')
    g.add_argument('--server', default=None, help='MAST server URL (default production)')
    g.add_argument('--workers', type=int, default=8, help='Concurrent downloads (default 8)')
    g.add_argument('--quiet', action='store_true')

    import roman_l4_stats
    st = sub.add_parser('stats', help='Systematic L4 vs roman-phot statistics from roman-phot '
                                      'folders with the L4 merge (per filter, magnitude, color, '
                                      'SCA, cell, flag; astrometry, errors, repeatability, depth)',
                        description=roman_l4_stats.__doc__,
                        formatter_class=argparse.RawDescriptionHelpFormatter)
    roman_l4_stats.add_args(st)
    args = ap.parse_args(argv)

    if args.cmd == 'fetch':
        if args.list_kinds:
            ap.error('--list-kinds: roman-l4 always fetches cat_sca')
        return _fetch(args, ap)
    if args.cmd == 'merge':
        return _merge_cli(args)
    if args.cmd == 'stats':
        import roman_l4_stats
        roman_l4_stats.cli(args)
        return 0
    if args.cmd == 'convert':
        prog = os.path.normpath(args.program_dir)
        groups = convert(os.path.join(prog, 'l2'), args.out_dir or os.path.join(prog, 'l4'),
                         scas=set(parse_int_spec(args.scas) or []), star=args.star_flux,
                         keep_flagged=args.keep_flagged, max_sharpness=args.max_sharpness,
                         zp_corr=_zp_corr(args))
        return 0 if groups else 1
    out = args.out_dir or os.path.join(args.l4_dir, 'analysis', 'l4_vs_phot')
    compare(args.l4_dir, args.phot_dir, out, radius=args.match_radius, snr_min=args.snr_min,
            quiet=args.quiet)
    return 0


if __name__ == '__main__':
    sys.exit(main())
