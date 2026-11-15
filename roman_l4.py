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
    args = ap.parse_args(argv)

    if args.cmd == 'fetch':
        if args.list_kinds:
            ap.error('--list-kinds: roman-l4 always fetches cat_sca')
        return _fetch(args, ap)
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
