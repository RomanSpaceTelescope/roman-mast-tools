#!/usr/bin/env python
"""`roman-l4 stats`: how MAST's own (L4) source catalogs differ from roman-phot's.

Reads roman-phot exposure folders that already carry the L4 catalogs (what
roman-phot writes for MAST and --l2-dir runs, or `roman-l4 merge` for older
outputs): the `l4_*` columns on every roman-phot catalog row and
`{exp_label}_l4.csv` with every L4 source. No MAST, no images.

Per filter (and per SCA, cell on the SCA, color bin, flag) it measures:

- detection: how many sources each catalog has, which fraction of each
  catalog the other one finds, against magnitude (both directions), and how
  the two classify the sources they share (point / extended / saturated);
- photometry of stars (roman-phot point source or bright star matched to an
  L4 point source): L4 - roman-phot magnitude for the L4 PSF, 0.4" aperture
  (divided by the file's encircled-energy fraction) and Kron fluxes, median
  and robust scatter against magnitude, color, SCA and position on the SCA,
  with the scatter expected from both quoted errors;
- astrometry: L4 - roman-phot position on the sky (mas) and on the detector
  (pixels), against magnitude and SCA;
- errors: L4 / roman-phot quoted magnitude errors, and, from back-to-back
  exposures of one visit, each catalog's real single-exposure scatter
  against its quoted error (the same stars for every measure);
- flags: the L4 flags (DQ bits over the segment, PSF-fit bits, DO_NOT_USE at
  the centroid) and roman-phot's own (saturated star, near a bright star,
  extrapolated PSF fit), each with its share of the stars and its offsets;
- depth: the magnitude where each catalog's median SNR drops to 10 and 5;
- pixel area: romancal turns MJy/sr into nJy with the WCS pixel-area map,
  roman-phot with the SCA's nominal pixel area. The ratio at every star comes
  from a cubic sky -> pixel fit to the exposure's own point sources (as
  roman-lflat does); the `_pam` offsets put roman-phot on L4's convention
  (`--no-pam` skips it).

By default the WFI flux-scale correction that roman-phot adds to its zp_ab
(`zp_correction_dmag` in the summary) is taken off its magnitudes, so both
sides are on the same CRDS calibration and the offsets show the measurement
methods only (`--keep-zp-correction` leaves it on).

Outputs (in <program>/analysis/l4_stats/ or --out-dir):

    l4_stats_summary.csv     one row per filter: the headline numbers
    l4_stats_mag.csv         filter x measure x magnitude bin: offsets, scatter, error ratios
    l4_stats_completeness.csv  filter x direction x magnitude bin: matched fractions
    l4_stats_classes.csv     filter x roman-phot table x L4 class: counts
    l4_stats_sca.csv         filter x SCA: offsets, astrometry, matched fractions
    l4_stats_cells.csv       filter x SCA x cell: offsets
    l4_stats_color.csv       filter x measure x color bin: offsets (+ slope in summary)
    l4_stats_flags.csv       filter x flag: share and offsets
    l4_stats_repeat.csv      filter x catalog measure x magnitude bin: repeatability
    l4_stats_matches.csv     every matched star (one row per detection)
    l4_stats_{filter}.png    eight panels per filter
    l4_stats_overview.png    the headline numbers across filters
    l4_stats_report.md       the summary tables as markdown
"""

import argparse
import os
import re
import sys

import numpy as np

import roman_cmdlog

NJY_ZP = 31.4
_LABEL_RE = re.compile(r'^(?P<visit_id>\d{19})_(?P<exposure>\d{4})_(?P<filter>[a-z0-9]+)$')
# roman-phot tables read: (suffix, kind, x column, y column)
PHOT_TABLES = (('point_sources', 'point', 'x', 'y'),
               ('bright_stars', 'bright_star', 'x', 'y'),
               ('extended_sources', 'extended', 'x_centroid', 'y_centroid'),
               ('artifacts', 'artifact', 'x_centroid', 'y_centroid'))
_PHOT_COLS = ('sca', 'pam', 'ra', 'dec', 'mag_ab', 'mag_err', 'mag_aper', 'mag_aper_err', 'mag_psf',
              'mag_psf_err', 'flux_method', 'bs_flag', 'psf_fit_flag', 'psf_chi2r', 'snr',
              'l4_label', 'l4_sep_mas', 'l4_class')
_L4_COLS = ('sca', 'label', 'x', 'y', 'ra', 'dec', 'class', 'mag_psf', 'mag_psf_err', 'mag_aper',
            'mag_aper_err', 'mag_kron', 'mag_kron_err', 'warning_flags', 'psf_flags',
            'image_flags', 'psf_gof', 'sharpness', 'roundness1', 'fwhm', 'phot_table')
# L4 measure -> (L4 magnitude column, its error) compared with roman-phot mag_ab
MEASURES = {'psf': ('l4_mag_psf', 'l4_mag_psf_err'),
            'aper': ('l4_mag_aper', 'l4_mag_aper_err'),
            'kron': ('l4_mag_kron', 'l4_mag_kron_err')}
# Catalog measures for the repeatability (column, error column)
REPEAT_MEASURES = {'phot': ('mag', 'mag_err'), 'phot_aper': ('mag_aper', 'mag_aper_err'),
                   'l4_psf': ('l4_mag_psf', 'l4_mag_psf_err'),
                   'l4_aper': ('l4_mag_aper', 'l4_mag_aper_err')}
# L4 flag bits that make a star unusable for the offsets ("clean" sample):
# image_flags (L2 DQ OR-ed over the segment) DO_NOT_USE or SATURATED (HOT,
# WARM, JUMP_DET, ... are common over a whole segment and barely move the
# photometry: see l4_stats_flags.csv), and the psf_flags bits romancal itself
# rejects when it picks ePSF stars (all but n_pixels_fit_partial).
L4_BAD_IMAGE_BITS = 1 | 2
L4_BAD_PSF_BITS = 0xFFFF & ~1
# Roman DQ bits (roman_datamodels.dqflags.pixel) for naming image_flags
_DQ_FALLBACK = {1: 'DO_NOT_USE', 2: 'SATURATED', 4: 'JUMP_DET', 8: 'DROPOUT', 16: 'GW_AFFECTED_DATA',
                32: 'PERSISTENCE', 64: 'AD_FLOOR', 128: 'OUTLIER', 256: 'UNRELIABLE_ERROR',
                512: 'NON_SCIENCE', 1024: 'DEAD', 2048: 'HOT', 4096: 'WARM', 8192: 'LOW_QE',
                16384: 'TELEGRAPH', 32768: 'NONLINEAR', 65536: 'BAD_REF_PIXEL',
                131072: 'NO_FLAT_FIELD', 262144: 'NO_GAIN_VALUE', 524288: 'NO_LIN_CORR',
                1048576: 'NO_SAT_CHECK', 2097152: 'UNRELIABLE_BIAS', 4194304: 'UNRELIABLE_DARK',
                8388608: 'UNRELIABLE_SLOPE', 16777216: 'UNRELIABLE_FLAT',
                33554432: 'UNRELIABLE_RESET', 67108864: 'OTHER_BAD_PIXEL',
                134217728: 'REFERENCE_PIXEL'}


def _log(msg):
    print(f'[roman_l4_stats] {msg}', file=sys.stderr, flush=True)


def dq_names():
    try:
        from roman_datamodels.dqflags import pixel
        return {int(p.value): p.name for p in pixel if int(p.value) > 0}
    except Exception:
        return dict(_DQ_FALLBACK)


def psf_flag_names():
    try:
        from photutils.psf import PSF_FLAGS
        return {int(d.bit_value): d.name for d in PSF_FLAGS.FLAG_DEFINITIONS}
    except Exception:
        return {}


def _rsig(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return float(1.4826 * np.median(np.abs(x - np.median(x)))) if len(x) > 2 else np.nan


def _med(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return float(np.median(x)) if len(x) else np.nan


def filter_wavelength(f):
    m = re.match(r'[fF](\d+)', str(f))
    return int(m.group(1)) if m else 10 ** 6


# ---------------------------------------------------------------------------
# Reading
# ---------------------------------------------------------------------------

def _read(path, cols):
    import pandas as pd
    with open(path) as f:
        header = f.readline().strip().split(',')
    use = [c for c in cols if c in header]
    return pd.read_csv(path, usecols=use, low_memory=False)


def pixel_area_ratio(ph, summary_path, degree=3, tol=0.15):
    """Pixel area / the SCA's nominal area at every row of ph (one exposure),
    from a cubic sky -> pixel fit to its own point sources (roman_lflat's
    method; nominal area = the summary's pixel_area_sr, or derived from zp_ab).
    romancal's source catalog turns MJy/sr into nJy with the WCS pixel-area
    map; roman-phot uses the nominal area. NaN where the fit fails."""
    import roman_lflat
    out = np.full(len(ph), np.nan)
    if not os.path.exists(summary_path):
        return out
    nominal = {k: v.get('pixel_area_sr', np.nan)
               for k, v in roman_lflat.summary_info(summary_path).items()}
    sca_all = ph['sca'].to_numpy()
    for sca in np.unique(sca_all):
        rows = np.flatnonzero(sca_all == sca)
        nom = nominal.get(int(sca), np.nan)
        if not np.isfinite(nom):
            continue
        fit = ph.iloc[rows]
        pt = (fit['kind'] == 'point').to_numpy()
        ast = roman_lflat.fit_astrometry(*(fit[c].to_numpy(float)[pt]
                                           for c in ('x', 'y', 'ra', 'dec')), degree=degree)
        if ast is None:
            continue
        x, y = fit['x'].to_numpy(float), fit['y'].to_numpy(float)
        ok = np.isfinite(x) & np.isfinite(y)
        r = np.full(len(rows), np.nan)
        r[ok] = roman_lflat.pixel_area(ast[0], ast[1], degree, x[ok], y[ok]) \
            * roman_lflat.ARCSEC ** 2 / nom
        r[~(np.abs(r - 1) < tol)] = np.nan
        out[rows] = r
    return out


def load_exposure(exp_dir, *, keep_zp_correction=False, pam=True):
    """(phot rows, L4 rows) of one roman-phot exposure folder with the L4
    merge, as two DataFrames, or None when the folder has no {exp}_l4.csv.

    phot: every roman-phot row (kind = point / bright_star / extended /
    artifact) with x, y, its magnitudes (mag = mag_ab; zp correction taken
    off unless keep_zp_correction) and the l4_* columns, joined to the full
    L4 row it matched (l4_x, l4_y, l4_ra, l4_dec, flags, ...)."""
    import pandas as pd
    lab = os.path.basename(os.path.normpath(exp_dir))
    m = _LABEL_RE.match(lab)
    l4_path = os.path.join(exp_dir, f'{lab}_l4.csv')
    if not m or not os.path.exists(l4_path):
        return None
    meta = dict(exp_label=lab, visit_id=m['visit_id'], exposure=int(m['exposure']),
                filter=m['filter'].upper())
    dmag = {}
    sp = os.path.join(exp_dir, f'{lab}_summary.csv')
    if os.path.exists(sp) and not keep_zp_correction:
        s = _read(sp, ['sca', 'zp_correction_dmag'])
        if 'zp_correction_dmag' in s:
            dmag = {int(a): (float(b) if np.isfinite(b) else 0.0)
                    for a, b in zip(s['sca'], s['zp_correction_dmag'].astype(float))}
    parts = []
    for suffix, kind, xc, yc in PHOT_TABLES:
        p = os.path.join(exp_dir, f'{lab}_{suffix}.csv')
        if not os.path.exists(p):
            continue
        t = _read(p, list(_PHOT_COLS) + [xc, yc])
        if not len(t):
            continue
        t = t.rename(columns={xc: 'x', yc: 'y'})
        t['kind'] = kind
        parts.append(t)
    if not parts:
        return None
    ph = pd.concat(parts, ignore_index=True, sort=False)
    for c in ('mag_ab', 'mag_err', 'mag_aper', 'mag_aper_err', 'mag_psf', 'mag_psf_err', 'snr',
              'l4_label', 'l4_sep_mas', 'x', 'y', 'ra', 'dec'):
        if c not in ph:
            ph[c] = np.nan
        ph[c] = pd.to_numeric(ph[c], errors='coerce')
    for c in ('bs_flag', 'psf_fit_flag', 'l4_class', 'flux_method'):
        ph[c] = ph[c].astype(object).where(ph[c].notna(), '').astype(str) if c in ph else ''
    ph['sca'] = ph['sca'].astype(int)
    off = ph['sca'].map(dmag).fillna(0.0).to_numpy()
    for c in ('mag_ab', 'mag_aper', 'mag_psf'):
        ph[c] = ph[c] - off
    ph['zp_correction_dmag'] = off
    ph = ph.rename(columns={'mag_ab': 'mag'})
    l4 = _read(l4_path, _L4_COLS)
    l4['sca'] = l4['sca'].astype(int)
    l4['phot_table'] = (l4['phot_table'].astype(object).where(l4['phot_table'].notna(), '')
                        .astype(str) if 'phot_table' in l4 else '')
    for c in ('warning_flags', 'psf_flags', 'image_flags'):
        l4[c] = pd.to_numeric(l4.get(c, 0), errors='coerce').fillna(0).astype(np.int64)
    # Full L4 row of every matched roman-phot row
    lab4 = ph['l4_label'].fillna(-1).astype(np.int64)
    ph['l4_label'] = lab4
    key = l4.set_index(['sca', 'label'])
    key = key[~key.index.duplicated()]
    extra = key.reindex(pd.MultiIndex.from_arrays([ph['sca'], lab4]))
    for c in ('x', 'y', 'ra', 'dec', 'mag_psf', 'mag_psf_err', 'mag_aper', 'mag_aper_err',
              'mag_kron', 'mag_kron_err', 'warning_flags', 'psf_flags', 'image_flags', 'psf_gof',
              'sharpness', 'roundness1', 'fwhm', 'class'):
        if c in extra:
            v = extra[c].to_numpy()
            ph[f'l4_{c}'] = np.where(lab4 >= 0, v, np.nan if v.dtype.kind in 'fiu' else '')
    for c in ('l4_warning_flags', 'l4_psf_flags', 'l4_image_flags'):
        ph[c] = pd.to_numeric(ph[c], errors='coerce').fillna(-1).astype(np.int64)
    ph['l4_class'] = ph['l4_class'].fillna('').astype(str)
    if 'pam' in ph.columns and (ph['pam'].to_numpy(float) != 1).any():
        # roman-phot >= 1.0.0 already put its fluxes on the pixel-area map
        # (its `pam` column): no second correction here.
        ph['pam_phot'] = ph['pam']
        ph['pam'] = 1.0 if pam else np.nan
    else:
        ph['pam'] = pixel_area_ratio(ph, sp) if pam else np.nan
    for k, v in meta.items():
        ph[k] = v
        l4[k] = v
    return ph, l4


def load(paths, *, keep_zp_correction=False, pam=True, quiet=False):
    """All exposure folders under paths -> (phot, l4) DataFrames."""
    import pandas as pd
    from roman_catalog import _exposure_dirs
    dirs = _exposure_dirs(paths)
    if not dirs:
        raise SystemExit(f'[roman_l4_stats] no exposure folders under {paths}')
    ph, l4, skipped = [], [], []
    for d in dirs:
        r = load_exposure(d, keep_zp_correction=keep_zp_correction, pam=pam)
        if r is None:
            skipped.append(os.path.basename(d))
            continue
        ph.append(r[0])
        l4.append(r[1])
    if skipped and not quiet:
        _log(f'{len(skipped)} exposure folder(s) without {{exp}}_l4.csv skipped '
             f'(run `roman-l4 merge` on them first), e.g. {skipped[0]}')
    if not ph:
        raise SystemExit('[roman_l4_stats] no exposure folder has the L4 merge '
                         '({exp}_l4.csv); run `roman-l4 merge PROGRAM_DIR` first')
    ph = pd.concat(ph, ignore_index=True, sort=False)
    l4 = pd.concat(l4, ignore_index=True, sort=False)
    if not quiet:
        _log(f'{ph.exp_label.nunique()} exposure(s), '
             f'{ph.groupby(["exp_label", "sca"]).ngroups} SCA file(s): '
             f'{len(ph)} roman-phot rows, {len(l4)} L4 rows')
    return ph, l4


# ---------------------------------------------------------------------------
# Derived columns
# ---------------------------------------------------------------------------

def add_derived(ph, *, max_sharpness=1.2):
    """Offsets and sample flags on the roman-phot rows (in place)."""
    ph['matched'] = ph['l4_label'] >= 0
    ph['star'] = ph['kind'].isin(['point', 'bright_star'])
    ph['l4_point'] = ph['matched'] & (ph['l4_class'] == 'point')
    ph['pair'] = ph['star'] & ph['l4_point'] & np.isfinite(ph['mag'])
    for k, (c, _) in MEASURES.items():
        ph[f'd_{k}'] = ph[c] - ph['mag']
    ph['d_aper_aper'] = ph['l4_mag_aper'] - ph['mag_aper']
    # the same offsets with roman-phot put on L4's pixel-area convention
    # (point-source flux x pixel area / nominal area)
    with np.errstate(divide='ignore', invalid='ignore'):
        ph['pam_dmag'] = -2.5 * np.log10(ph['pam'])
    for meas in ('psf', 'aper', 'kron', 'aper_aper'):
        ph[f'd_{meas}_pam'] = ph[f'd_{meas}'] - ph['pam_dmag']
    cosd = np.cos(np.radians(ph['dec'].to_numpy(float)))
    ph['dra_mas'] = ((ph['l4_ra'] - ph['ra'] + 180) % 360 - 180) * cosd * 3.6e6
    ph['ddec_mas'] = (ph['l4_dec'] - ph['dec']) * 3.6e6
    ph['dx_pix'] = ph['l4_x'] - ph['x']
    ph['dy_pix'] = ph['l4_y'] - ph['y']
    with np.errstate(divide='ignore', invalid='ignore'):
        ph['snr_phot'] = 1.0857 / ph['mag_err']
        ph['snr_l4'] = 1.0857 / ph['l4_mag_aper_err']
        ph['err_ratio_psf'] = ph['l4_mag_psf_err'] / ph['mag_err']
        ph['err_ratio_aper'] = ph['l4_mag_aper_err'] / ph['mag_err']
    ph['l4_ok'] = (ph['l4_warning_flags'] == 0) & \
        ((ph['l4_image_flags'] & L4_BAD_IMAGE_BITS) == 0)
    ph['l4_psf_ok'] = (ph['l4_psf_flags'] & L4_BAD_PSF_BITS) == 0
    ph['l4_clean'] = ph['l4_ok'] & ph['l4_psf_ok']
    ph['phot_clean'] = (ph['kind'] == 'point') & (ph['bs_flag'] == '') & \
        (ph['psf_fit_flag'] == '')
    ph['clean'] = ph['pair'] & ph['l4_clean'] & ph['phot_clean']
    return ph


def add_l4_derived(l4, *, max_sharpness=1.2):
    l4['matched'] = l4['phot_table'] != ''
    l4['sharp'] = (l4['class'] == 'point') & (l4['sharpness'] > max_sharpness)
    l4['l4_kind'] = np.where(l4['class'] == 'extended', 'extended',
                             np.where(l4['sharp'], 'point_sharp', 'point'))
    with np.errstate(divide='ignore', invalid='ignore'):
        l4['snr_aper'] = 1.0857 / l4['mag_aper_err']
    return l4


def attach_color(ph, spec='auto', radius=0.15):
    """Per-row stellar color (roman-phot magnitudes) on the star rows of ph:
    color = mag(blue) - mag(red), matched on the sky (radius arcsec) through
    the blue filter's detections. Returns the (blue, red) filter names or None."""
    from roman_l4 import match_sides
    filters = sorted(ph['filter'].unique(), key=filter_wavelength)
    if spec in (None, 'none') or len(filters) < 2:
        ph['color'] = np.nan
        return None
    if spec == 'auto':
        blue, red = filters[0], filters[-1]
    else:
        blue, red = [s.strip().upper() for s in spec.split('-')]
    s = ph[ph['star'] & np.isfinite(ph['mag'])]
    a, b = s[s['filter'] == blue], s[s['filter'] == red]
    ph['color'] = np.nan
    if not len(a) or not len(b):
        _log(f'color {blue}-{red}: one of the filters has no stars; no color')
        return None
    j, _ = match_sides(dict(ra=a['ra'].to_numpy(), dec=a['dec'].to_numpy()),
                       dict(ra=b['ra'].to_numpy(), dec=b['dec'].to_numpy()), radius)
    ca = np.where(j >= 0, a['mag'].to_numpy() - b['mag'].to_numpy()[np.where(j >= 0, j, 0)],
                  np.nan)
    ok = np.isfinite(ca)
    ref = dict(ra=a['ra'].to_numpy()[ok], dec=a['dec'].to_numpy()[ok])
    if not ok.any():
        return None
    star = ph['star'].to_numpy()
    k, _ = match_sides(dict(ra=ph['ra'].to_numpy()[star], dec=ph['dec'].to_numpy()[star]),
                       ref, radius)
    col = np.full(len(ph), np.nan)
    col[np.flatnonzero(star)] = np.where(k >= 0, ca[ok][np.where(k >= 0, k, 0)], np.nan)
    ph['color'] = col
    return blue, red


# ---------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------

def _mag_edges(mag, step):
    mag = np.asarray(mag, float)
    mag = mag[np.isfinite(mag)]
    if not len(mag):
        return np.array([])
    lo, hi = np.floor(np.percentile(mag, 0.1) / step) * step, np.percentile(mag, 99.9)
    return np.arange(lo, hi + step, step)


def mag_table(ph, step=0.5, min_n=5):
    """filter x measure x bin of the roman-phot magnitude: every star pair
    whose L4 flags are clean (the PSF-fit bits only for the PSF measure)."""
    rows = []
    for f, g in ph[ph['pair']].groupby('filter'):
        edges = _mag_edges(g['mag'], step)
        for meas in list(MEASURES) + ['aper_aper']:
            # clean L4 flags; roman-phot saturated stars and PSF-fit flags kept
            # (the flags table shows them apart)
            ok = g['l4_ok'] & (g['l4_psf_ok'] if meas == 'psf' else True)
            e_l4 = g[MEASURES[meas][1]] if meas in MEASURES else g['l4_mag_aper_err']
            e_ph = g['mag_err'] if meas != 'aper_aper' else g['mag_aper_err']
            for lo in edges[:-1]:
                b = ok & (g['mag'] >= lo) & (g['mag'] < lo + step) & np.isfinite(g[f'd_{meas}'])
                if b.sum() < min_n:
                    continue
                d = g.loc[b, f'd_{meas}']
                rows.append(dict(filter=f, measure=meas, mag_lo=round(float(lo), 2), n=int(b.sum()),
                                 dmag_median=_med(d), dmag_rsigma=_rsig(d),
                                 expected_sigma=_med(np.hypot(e_l4[b], e_ph[b])),
                                 err_l4=_med(e_l4[b]), err_phot=_med(e_ph[b]),
                                 err_ratio=_med(e_l4[b] / e_ph[b]),
                                 dra_mas=_med(g.loc[b, 'dra_mas']),
                                 ddec_mas=_med(g.loc[b, 'ddec_mas']),
                                 dra_rsigma_mas=_rsig(g.loc[b, 'dra_mas']),
                                 ddec_rsigma_mas=_rsig(g.loc[b, 'ddec_mas'])))
    return rows


def completeness_table(ph, l4, step=0.5, min_n=5):
    """Matched fractions against magnitude, both ways:
    phot_in_l4  roman-phot point sources + bright stars with any L4 match (mag = roman-phot)
    phot_point_as_l4_point  ... matched to an L4 point source
    l4_in_phot  L4 point sources (sharpness <= max) with any roman-phot match (mag = L4 aperture)
    l4_sharp_in_phot  L4 point sources sharper than that (hot pixels, cosmic rays)
    l4_ext_in_phot  L4 extended sources (mag = L4 Kron)."""
    rows = []
    for f in sorted(set(ph['filter']) | set(l4['filter']), key=filter_wavelength):
        g = ph[(ph['filter'] == f) & ph['star']]
        h = l4[l4['filter'] == f]
        sets = (('phot_in_l4', g['mag'], g['matched']),
                ('phot_point_as_l4_point', g['mag'], g['l4_point']),
                ('l4_in_phot', h.loc[h.l4_kind == 'point', 'mag_aper'],
                 h.loc[h.l4_kind == 'point', 'matched']),
                ('l4_point_as_phot_star', h.loc[h.l4_kind == 'point', 'mag_aper'],
                 h.loc[h.l4_kind == 'point', 'phot_table'].isin(['point', 'bright_star'])),
                ('l4_sharp_in_phot', h.loc[h.l4_kind == 'point_sharp', 'mag_aper'],
                 h.loc[h.l4_kind == 'point_sharp', 'matched']),
                ('l4_ext_in_phot', h.loc[h.l4_kind == 'extended', 'mag_kron'],
                 h.loc[h.l4_kind == 'extended', 'matched']))
        edges = _mag_edges(pd_concat_mags(g['mag'], h['mag_aper']), step)
        for name, mag, hit in sets:
            mag, hit = mag.to_numpy(float), hit.to_numpy(bool)
            for lo in edges[:-1]:
                b = (mag >= lo) & (mag < lo + step)
                if b.sum() < min_n:
                    continue
                rows.append(dict(filter=f, direction=name, mag_lo=round(float(lo), 2),
                                 n=int(b.sum()), frac=float(hit[b].mean())))
    return rows


def pd_concat_mags(*series):
    return np.concatenate([np.asarray(s, float) for s in series])


def class_table(ph, l4, snr_min):
    """Counts per filter: roman-phot table (or none) x L4 kind (or none),
    all rows and rows with SNR > snr_min on the side that has them."""
    rows = []
    for f in sorted(set(ph['filter']), key=filter_wavelength):
        g, h = ph[ph['filter'] == f], l4[l4['filter'] == f]
        kind4 = h.set_index(['exp_label', 'sca', 'label'])['l4_kind']
        kind4 = kind4[~kind4.index.duplicated()]
        k4 = kind4.reindex(list(zip(g['exp_label'], g['sca'], g['l4_label']))).to_numpy()
        k4 = np.where(g['matched'].to_numpy(), k4, 'none').astype(str)
        for bright in (False, True):
            sel = (g['snr_phot'] > snr_min).to_numpy() if bright else np.ones(len(g), bool)
            for kp in ('point', 'bright_star', 'extended', 'artifact'):
                for kl in ('point', 'point_sharp', 'extended', 'none'):
                    n = int(((g['kind'].to_numpy() == kp) & (k4 == kl) & sel).sum())
                    rows.append(dict(filter=f, sample=f'snr>{snr_min:g}' if bright else 'all',
                                     phot=kp, l4=kl, n=n))
            un = (~h['matched']).to_numpy()
            sel4 = (h['snr_aper'] > snr_min).to_numpy() if bright else np.ones(len(h), bool)
            for kl in ('point', 'point_sharp', 'extended'):
                rows.append(dict(filter=f, sample=f'snr>{snr_min:g}' if bright else 'all',
                                 phot='none', l4=kl,
                                 n=int((un & sel4 & (h['l4_kind'].to_numpy() == kl)).sum())))
    return rows


def _offset_stats(g, prefix='', pam=False):
    out = {}
    for meas in ('psf', 'aper', 'kron', 'aper_aper'):
        d = g[f'd_{meas}']
        out[f'{prefix}d{meas}_median'] = _med(d)
        out[f'{prefix}d{meas}_rsigma'] = _rsig(d)
    if pam:
        for meas in ('psf', 'aper'):
            d = g[f'd_{meas}_pam']
            out[f'{prefix}d{meas}_pam_median'] = _med(d)
            out[f'{prefix}d{meas}_pam_rsigma'] = _rsig(d)
    return out


def sca_table(ph, l4, snr_min):
    rows = []
    for (f, sca), g in ph.groupby(['filter', 'sca']):
        hi = g[g['clean'] & (g['snr_phot'] > snr_min)]
        h = l4[(l4['filter'] == f) & (l4['sca'] == sca)]
        st = g[g['star']]
        pt4 = h[h['l4_kind'] == 'point']
        rows.append(dict(filter=f, sca=int(sca), n_files=int(g['exp_label'].nunique()),
                         n_phot_star=len(st), n_l4_point=len(pt4),
                         n_l4_sharp=int((h['l4_kind'] == 'point_sharp').sum()),
                         phot_star_in_l4=float(st['matched'].mean()) if len(st) else np.nan,
                         phot_star_hi_in_l4=(float(st.loc[st.snr_phot > snr_min, 'matched'].mean())
                                             if (st.snr_phot > snr_min).any() else np.nan),
                         l4_point_in_phot=float(pt4['matched'].mean()) if len(pt4) else np.nan,
                         l4_point_hi_in_phot=(float(pt4.loc[pt4.snr_aper > snr_min, 'matched'].mean())
                                              if (pt4.snr_aper > snr_min).any() else np.nan),
                         n_hi=len(hi), **_offset_stats(hi, pam=True),
                         dra_mas=_med(hi['dra_mas']), ddec_mas=_med(hi['ddec_mas']),
                         dra_rsigma_mas=_rsig(hi['dra_mas']), ddec_rsigma_mas=_rsig(hi['ddec_mas']),
                         dx_pix=_med(hi['dx_pix']), dy_pix=_med(hi['dy_pix']),
                         err_ratio_psf=_med(hi['err_ratio_psf']),
                         err_ratio_aper=_med(hi['err_ratio_aper'])))
    return rows


def cell_table(ph, snr_min, cell=1024, min_n=10):
    rows = []
    hi = ph[ph['clean'] & (ph['snr_phot'] > snr_min)].copy()
    hi['cx'] = (hi['x'] // cell).astype(int)
    hi['cy'] = (hi['y'] // cell).astype(int)
    for (f, sca, cx, cy), g in hi.groupby(['filter', 'sca', 'cx', 'cy']):
        if len(g) < min_n:
            continue
        rows.append(dict(filter=f, sca=int(sca), x0=int(cx * cell), y0=int(cy * cell), n=len(g),
                         **_offset_stats(g, pam=True), pam_dmag=_med(g['pam_dmag']),
                         dra_mas=_med(g['dra_mas']), ddec_mas=_med(g['ddec_mas'])))
    return rows


def _clipped_slope(x, y, nsig=3.0, iters=5):
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 10 or np.ptp(x[ok]) == 0:
        return np.nan, np.nan
    keep = ok.copy()
    for _ in range(iters):
        p = np.polyfit(x[keep], y[keep], 1)
        r = y - np.polyval(p, x)
        s = _rsig(r[keep])
        new = ok & (np.abs(r) < nsig * max(s, 1e-6))
        if new.sum() == keep.sum():
            break
        keep = new
    # slope error from the scatter of the kept points
    xs = x[keep]
    err = _rsig(r[keep]) / np.sqrt(((xs - xs.mean()) ** 2).sum()) if keep.sum() > 2 else np.nan
    return float(p[0]), float(err)


def color_table(ph, snr_min, nbins=6, min_n=10):
    """filter x measure x equal-count color bin (clean stars, SNR > snr_min),
    and the clipped straight-line slope of offset vs color per filter."""
    rows, slopes = [], {}
    hi = ph[ph['clean'] & (ph['snr_phot'] > snr_min) & np.isfinite(ph['color'])]
    for f, g in hi.groupby('filter'):
        if len(g) < 2 * min_n:
            continue
        edges = np.unique(np.percentile(g['color'], np.linspace(0, 100, nbins + 1)))
        for meas in ('psf', 'aper', 'kron'):
            slopes[(f, meas)] = _clipped_slope(g['color'], g[f'd_{meas}'])
            for lo, hi_ in zip(edges[:-1], edges[1:]):
                b = (g['color'] >= lo) & (g['color'] <= hi_)
                if b.sum() < min_n:
                    continue
                d = g.loc[b, f'd_{meas}']
                rows.append(dict(filter=f, measure=meas, color_lo=round(float(lo), 3),
                                 color_hi=round(float(hi_), 3),
                                 color_median=_med(g.loc[b, 'color']), n=int(b.sum()),
                                 dmag_median=_med(d), dmag_rsigma=_rsig(d)))
    return rows, slopes


def flag_table(ph):
    """Per filter: each flag among the matched star pairs (all magnitudes):
    how many stars carry it, their median roman-phot magnitude and offsets."""
    dq, pf = dq_names(), psf_flag_names()
    rows = []
    for f, g in ph[ph['pair']].groupby('filter'):
        n = len(g)
        subsets = [('all pairs', np.ones(n, bool)),
                   ('clean (both)', g['clean'].to_numpy()),
                   ('L4 flags all 0', ((g['l4_warning_flags'] == 0) & (g['l4_psf_flags'] == 0)
                                       & (g['l4_image_flags'] == 0)).to_numpy()),
                   ('L4 warning_flags != 0 (DO_NOT_USE at centroid)',
                    (g['l4_warning_flags'] != 0).to_numpy())]
        imf = g['l4_image_flags'].to_numpy(np.int64)
        for bit in sorted(dq):
            m = (imf & bit) != 0
            if m.any():
                subsets.append((f'L4 image_flags {dq[bit]}', m))
        psff = g['l4_psf_flags'].to_numpy(np.int64)
        for bit in sorted(set(pf) | {1 << i for i in range(16)}):
            m = (psff & bit) != 0
            if m.any():
                subsets.append((f'L4 psf_flags {pf.get(bit, bit)}', m))
        subsets.append(('roman-phot bright star (saturated)', (g['kind'] == 'bright_star').to_numpy()))
        for v in sorted(set(g['bs_flag']) - {'', 'bright_star'}):
            subsets.append((f'roman-phot bs_flag {v}', (g['bs_flag'] == v).to_numpy()))
        for v in sorted(set(g['psf_fit_flag']) - {''}):
            subsets.append((f'roman-phot psf_fit_flag {v}', (g['psf_fit_flag'] == v).to_numpy()))
        for name, m in subsets:
            s = g[m]
            rows.append(dict(filter=f, flag=name, n=int(m.sum()), frac=float(m.mean()),
                             mag_median=_med(s['mag']), **_offset_stats(s),
                             dra_mas=_med(s['dra_mas']), ddec_mas=_med(s['ddec_mas'])))
    return rows


def repeat_pairs(ph, radius=0.1):
    """Back-to-back exposure pairs of one visit and SCA: the clean star pairs
    found in both exposures. Returns a DataFrame with mean phot magnitude and,
    per REPEAT_MEASURES, the difference d_* and its quoted error e_*."""
    import pandas as pd
    from roman_l4 import match_sides
    s = ph[ph['clean']]
    out = []
    for (vid, f, sca), g in s.groupby(['visit_id', 'filter', 'sca']):
        exps = sorted(g['exposure'].unique())
        for e1, e2 in zip(exps[:-1], exps[1:]):
            a, b = g[g.exposure == e1], g[g.exposure == e2]
            j, _ = match_sides(dict(ra=a['ra'].to_numpy(), dec=a['dec'].to_numpy()),
                               dict(ra=b['ra'].to_numpy(), dec=b['dec'].to_numpy()), radius)
            hit = j >= 0
            if hit.sum() < 5:
                continue
            A, B = a[hit], b.iloc[j[hit]]
            row = dict(visit_id=vid, filter=f, sca=int(sca), exp1=int(e1), exp2=int(e2),
                       mag=0.5 * (A['mag'].to_numpy() + B['mag'].to_numpy()),
                       err_phot=np.hypot(A['mag_err'].to_numpy(), B['mag_err'].to_numpy()) / np.sqrt(2))
            for name, (c, ec) in REPEAT_MEASURES.items():
                d = A[c].to_numpy() - B[c].to_numpy()
                e = np.hypot(A[ec].to_numpy(), B[ec].to_numpy())
                # take out the exposure-to-exposure zeropoint jitter (bright stars)
                bright = row['err_phot'] < 0.01
                d = d - (_med(d[bright]) if np.isfinite(d[bright]).sum() > 5 else _med(d))
                row[f'd_{name}'], row[f'e_{name}'] = d, e
            n = int(hit.sum())
            out.append(pd.DataFrame({k: (v if np.ndim(v) else np.full(n, v)) for k, v in row.items()}))
    return pd.concat(out, ignore_index=True) if out else None


def repeat_table(rp, step=0.5, min_n=10):
    rows = []
    if rp is None:
        return rows
    for f, g in rp.groupby('filter'):
        edges = _mag_edges(g['mag'], step)
        for name in REPEAT_MEASURES:
            d, e = g[f'd_{name}'], g[f'e_{name}']
            for lo in edges[:-1]:
                b = (g['mag'] >= lo) & (g['mag'] < lo + step) & np.isfinite(d) & np.isfinite(e)
                if b.sum() < min_n:
                    continue
                rows.append(dict(filter=f, measure=name, mag_lo=round(float(lo), 2), n=int(b.sum()),
                                 sigma_single=_rsig(d[b]) / np.sqrt(2),
                                 err_quoted=_med(e[b]) / np.sqrt(2),
                                 pull_sigma=_rsig(d[b] / e[b])))
    return rows


def repeat_floor(rp):
    """Per filter x measure: single-exposure scatter of stars whose roman-phot
    error is < 10 mmag (the bright-star floor) and its pull."""
    out = {}
    if rp is None:
        return out
    for f, g in rp.groupby('filter'):
        b = g['err_phot'] < 0.01
        for name in REPEAT_MEASURES:
            d, e = g.loc[b, f'd_{name}'], g.loc[b, f'e_{name}']
            ok = np.isfinite(d) & np.isfinite(e)
            out[(f, name)] = dict(n=int(ok.sum()), floor=_rsig(d[ok]) / np.sqrt(2),
                                  quoted=_med(e[ok]) / np.sqrt(2), pull=_rsig(d[ok] / e[ok]))
    return out


def depth(mag, err, step=0.25):
    """Magnitudes where the binned median SNR (1.0857 / err) falls to 10 and 5,
    and whether each was extrapolated: a catalog that stops above that SNR
    (roman-phot's point sources end near SNR 10-15) is carried on from its
    faintest bin at d log10(SNR) / d mag = -0.4 (background-limited), as
    roman-catalog-plots does. Returns {10: mag, 5: mag, 'extrap10': bool, ...}."""
    mag, err = np.asarray(mag, float), np.asarray(err, float)
    ok = np.isfinite(mag) & np.isfinite(err) & (err > 0)
    mag, err = mag[ok], err[ok]
    res = {}
    if len(mag) < 20:
        return {10: np.nan, 5: np.nan, 'extrap10': False, 'extrap5': False}
    edges = _mag_edges(mag, step)
    c, s = [], []
    for lo in edges[:-1]:
        b = (mag >= lo) & (mag < lo + step)
        if b.sum() >= 5:
            c.append(lo + step / 2)
            s.append(np.median(1.0857 / err[b]))
    c, s = np.array(c), np.array(s)
    for t in (10, 5):
        res[f'extrap{t}'] = False
        below = np.flatnonzero((s[:-1] >= t) & (s[1:] < t))
        if len(below):
            i = below[0]
            # interpolate in log SNR
            x0, x1, y0, y1 = c[i], c[i + 1], np.log10(s[i]), np.log10(s[i + 1])
            res[t] = float(x0 + (np.log10(t) - y0) * (x1 - x0) / (y1 - y0))
        elif len(s) and s[-1] >= t:
            res[t] = float(c[-1] + (np.log10(s[-1]) - np.log10(t)) / 0.4)
            res[f'extrap{t}'] = True
        else:
            res[t] = np.nan
    return res


def cell_spread(cell_rows, f, col):
    """Robust spread (mmag) of the per-cell median offsets of one filter
    (all SCAs and cells, each cell relative to its SCA's median)."""
    v = [(r['sca'], r[col]) for r in cell_rows if r['filter'] == f and np.isfinite(r[col])]
    if len(v) < 3:
        return np.nan
    sca = np.array([a for a, _ in v])
    d = np.array([b for _, b in v])
    for s in np.unique(sca):
        d[sca == s] -= np.median(d[sca == s])
    return float(np.std(d) * 1e3)


def summary_table(ph, l4, snr_min, slopes, floors, color_filters, cell_rows=()):
    rows = []
    for f in sorted(set(ph['filter']), key=filter_wavelength):
        g, h = ph[ph['filter'] == f], l4[l4['filter'] == f]
        st = g[g['star']]
        hi = g[g['clean'] & (g['snr_phot'] > snr_min)]
        pt4 = h[h['l4_kind'] == 'point']
        dp = depth(g.loc[g.kind == 'point', 'mag'], g.loc[g.kind == 'point', 'mag_err'])
        d4a = depth(pt4['mag_aper'], pt4['mag_aper_err'])
        d4p = depth(pt4['mag_psf'], pt4['mag_psf_err'])
        nfile = g.groupby(['exp_label', 'sca']).ngroups
        r = dict(filter=f, n_exposures=int(g['exp_label'].nunique()), n_sca_files=int(nfile),
                 phot_point_per_file=float((g.kind == 'point').sum() / nfile),
                 phot_bright_per_file=float((g.kind == 'bright_star').sum() / nfile),
                 phot_ext_per_file=float((g.kind == 'extended').sum() / nfile),
                 l4_point_per_file=float(len(pt4) / nfile),
                 l4_sharp_per_file=float((h['l4_kind'] == 'point_sharp').sum() / nfile),
                 l4_ext_per_file=float((h['l4_kind'] == 'extended').sum() / nfile),
                 phot_star_in_l4=float(st['matched'].mean()) if len(st) else np.nan,
                 phot_star_hi_in_l4=(float(st.loc[st.snr_phot > snr_min, 'matched'].mean())
                                     if (st.snr_phot > snr_min).any() else np.nan),
                 phot_star_hi_as_l4_point=(float(st.loc[st.snr_phot > snr_min, 'l4_point'].mean())
                                           if (st.snr_phot > snr_min).any() else np.nan),
                 l4_point_in_phot=float(pt4['matched'].mean()) if len(pt4) else np.nan,
                 l4_point_hi_in_phot=(float(pt4.loc[pt4.snr_aper > snr_min, 'matched'].mean())
                                      if (pt4.snr_aper > snr_min).any() else np.nan),
                 l4_sharp_in_phot=(float(h.loc[h.l4_kind == 'point_sharp', 'matched'].mean())
                                   if (h.l4_kind == 'point_sharp').any() else np.nan),
                 n_hi=len(hi), **_offset_stats(hi, pam=True),
                 pam_min=float(np.nanmin(g['pam'])) if np.isfinite(g['pam']).any() else np.nan,
                 pam_max=float(np.nanmax(g['pam'])) if np.isfinite(g['pam']).any() else np.nan,
                 cell_rms_dpsf_mmag=cell_spread(cell_rows, f, 'dpsf_median'),
                 cell_rms_daper_mmag=cell_spread(cell_rows, f, 'daper_median'),
                 cell_rms_dpsf_pam_mmag=cell_spread(cell_rows, f, 'dpsf_pam_median'),
                 cell_rms_daper_pam_mmag=cell_spread(cell_rows, f, 'daper_pam_median'),
                 dra_mas=_med(hi['dra_mas']), ddec_mas=_med(hi['ddec_mas']),
                 dra_rsigma_mas=_rsig(hi['dra_mas']), ddec_rsigma_mas=_rsig(hi['ddec_mas']),
                 dx_pix=_med(hi['dx_pix']), dy_pix=_med(hi['dy_pix']),
                 err_ratio_psf=_med(hi['err_ratio_psf']), err_ratio_aper=_med(hi['err_ratio_aper']),
                 depth10_phot=dp[10], depth10_l4_aper=d4a[10], depth10_l4_psf=d4p[10],
                 depth5_phot=dp[5], depth5_l4_aper=d4a[5], depth5_l4_psf=d4p[5],
                 depth10_phot_extrap=dp['extrap10'], depth5_phot_extrap=dp['extrap5'],
                 faintest_phot_point=float(np.nanpercentile(g.loc[g.kind == 'point', 'mag'], 99))
                 if (g.kind == 'point').any() else np.nan,
                 faintest_l4_point=float(np.nanpercentile(pt4['mag_aper'], 99))
                 if len(pt4) else np.nan,
                 color=f'{color_filters[0]}-{color_filters[1]}' if color_filters else '')
        for meas in ('psf', 'aper', 'kron'):
            s, e = slopes.get((f, meas), (np.nan, np.nan))
            r[f'd{meas}_color_slope'], r[f'd{meas}_color_slope_err'] = s, e
        for name in REPEAT_MEASURES:
            fl = floors.get((f, name), {})
            r[f'floor_{name}_mmag'] = fl.get('floor', np.nan) * 1e3
            r[f'pull_{name}'] = fl.get('pull', np.nan)
        rows.append(r)
    return rows


# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------

def _write(rows, path):
    import pandas as pd
    if rows is None or (hasattr(rows, '__len__') and not len(rows)):
        return
    df = rows if isinstance(rows, pd.DataFrame) else pd.DataFrame(rows)
    df.to_csv(path, index=False, float_format='%.6g')


MATCH_COLUMNS = ('exp_label', 'filter', 'sca', 'kind', 'x', 'y', 'ra', 'dec', 'mag', 'mag_err',
                 'mag_aper', 'mag_aper_err', 'flux_method', 'bs_flag', 'psf_fit_flag', 'color',
                 'l4_label', 'l4_sep_mas', 'l4_mag_psf', 'l4_mag_psf_err', 'l4_mag_aper',
                 'l4_mag_aper_err', 'l4_mag_kron', 'l4_warning_flags', 'l4_psf_flags',
                 'l4_image_flags', 'l4_sharpness', 'l4_psf_gof', 'd_psf', 'd_aper', 'd_kron',
                 'd_aper_aper', 'pam', 'pam_dmag', 'd_psf_pam', 'd_aper_pam', 'dra_mas', 'ddec_mas', 'dx_pix', 'dy_pix', 'clean',
                 'zp_correction_dmag')


def _fmt(v, nd=3):
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return '–'
    if isinstance(v, float):
        return f'{v:.{nd}f}'
    return str(v)


def report_md(summary, path, snr_min, color_filters, keep_zp):
    """The headline numbers per filter as markdown tables."""
    S = summary
    lines = ['# MAST L4 vs roman-phot', '',
             f'Offsets are L4 − roman-phot (mag), clean stars with roman-phot SNR > {snr_min:g} '
             f'(roman-phot point source, no bright-star or PSF-fit flag; L4 point source '
             f'without DO_NOT_USE / SATURATED in the segment or a PSF-fit flag romancal '
             f'rejects); median ± robust sigma. roman-phot magnitudes '
             + ('include' if keep_zp else 'exclude') + ' the WFI zp correction.', '',
             '| filter | stars | psf | aper (0.4″/EE) | kron | aper vs roman-phot aper |',
             '| --- | --- | --- | --- | --- | --- |']
    for r in S:
        lines.append(f"| {r['filter']} | {r['n_hi']} | " + ' | '.join(
            f"{_fmt(r[f'd{m}_median'])} ± {_fmt(r[f'd{m}_rsigma'])}"
            for m in ('psf', 'aper', 'kron', 'aper_aper')) + ' |')
    lines += ['', "Pixel area: L4 fluxes use the WCS pixel-area map, roman-phot the SCA's nominal "
              'pixel area. Offsets with roman-phot put on the pixel-area map (`_pam`), and the '
              'spread of the per-cell median offsets within an SCA (mmag) before → after:', '',
              '| filter | pixel area / nominal | psf (PAM) | aper (PAM) | cell spread psf | '
              'cell spread aper |', '| --- ' * 6 + '|']
    for r in S:
        lines.append(f"| {r['filter']} | {_fmt(r['pam_min'])}–{_fmt(r['pam_max'])} | "
                     f"{_fmt(r['dpsf_pam_median'])} ± {_fmt(r['dpsf_pam_rsigma'])} | "
                     f"{_fmt(r['daper_pam_median'])} ± {_fmt(r['daper_pam_rsigma'])} | "
                     f"{_fmt(r['cell_rms_dpsf_mmag'], 1)} → {_fmt(r['cell_rms_dpsf_pam_mmag'], 1)} | "
                     f"{_fmt(r['cell_rms_daper_mmag'], 1)} → {_fmt(r['cell_rms_daper_pam_mmag'], 1)} |")
    lines += ['', 'Detection (per SCA file) and matched fractions:', '',
              '| filter | phot point | phot sat. | L4 point | L4 sharp | L4 ext | phot stars in L4 '
              f'(SNR>{snr_min:g}) | … as L4 point | L4 point in phot (SNR>{snr_min:g}) | '
              'L4 sharp in phot |', '| --- ' * 10 + '|']
    for r in S:
        lines.append(f"| {r['filter']} | {r['phot_point_per_file']:.0f} | "
                     f"{r['phot_bright_per_file']:.0f} | {r['l4_point_per_file']:.0f} | "
                     f"{r['l4_sharp_per_file']:.0f} | {r['l4_ext_per_file']:.0f} | "
                     f"{_fmt(r['phot_star_hi_in_l4'])} | {_fmt(r['phot_star_hi_as_l4_point'])} | "
                     f"{_fmt(r['l4_point_hi_in_phot'])} | {_fmt(r['l4_sharp_in_phot'])} |")
    lines += ['', 'Astrometry (L4 − roman-phot, mas; same stars), error ratio and depth '
              '(AB mag where the median SNR is 10; * = extrapolated past the faintest bin):', '',
              '| filter | ΔRA cosδ | ΔDec | Δx, Δy (px) | L4/phot err psf | L4/phot err aper | '
              'SNR10 phot | SNR10 L4 aper | SNR10 L4 psf |', '| --- ' * 9 + '|']
    for r in S:
        lines.append(f"| {r['filter']} | {_fmt(r['dra_mas'], 1)} ± {_fmt(r['dra_rsigma_mas'], 1)} | "
                     f"{_fmt(r['ddec_mas'], 1)} ± {_fmt(r['ddec_rsigma_mas'], 1)} | "
                     f"{_fmt(r['dx_pix'])}, {_fmt(r['dy_pix'])} | {_fmt(r['err_ratio_psf'], 2)} | "
                     f"{_fmt(r['err_ratio_aper'], 2)} | {_fmt(r['depth10_phot'], 2)}"
                     f"{'*' if r['depth10_phot_extrap'] else ''} | "
                     f"{_fmt(r['depth10_l4_aper'], 2)} | {_fmt(r['depth10_l4_psf'], 2)} |")
    lines += ['', 'Repeatability, back-to-back exposures (single-exposure floor of stars with '
              'roman-phot error < 10 mmag, in mmag; pull = robust sigma of Δ/quoted error):', '',
              '| filter | phot | phot aper | L4 psf | L4 aper | pull phot | pull L4 psf | '
              'pull L4 aper |', '| --- ' * 8 + '|']
    for r in S:
        lines.append(f"| {r['filter']} | {_fmt(r['floor_phot_mmag'], 1)} | "
                     f"{_fmt(r['floor_phot_aper_mmag'], 1)} | {_fmt(r['floor_l4_psf_mmag'], 1)} | "
                     f"{_fmt(r['floor_l4_aper_mmag'], 1)} | {_fmt(r['pull_phot'], 2)} | "
                     f"{_fmt(r['pull_l4_psf'], 2)} | {_fmt(r['pull_l4_aper'], 2)} |")
    if color_filters:
        lines += ['', f'Color term (mag of offset per mag of {color_filters[0]}−{color_filters[1]}, '
                  'clipped straight line):', '', '| filter | psf | aper | kron |',
                  '| --- | --- | --- | --- |']
        for r in S:
            lines.append(f"| {r['filter']} | " + ' | '.join(
                f"{_fmt(r[f'd{m}_color_slope'], 4)} ± {_fmt(r[f'd{m}_color_slope_err'], 4)}"
                for m in ('psf', 'aper', 'kron')) + ' |')
    with open(path, 'w') as fh:
        fh.write('\n'.join(lines) + '\n')


def _plot_filter(f, ph, l4, mag_rows, comp_rows, color_rows, sca_rows, cell_rows, rep_rows,
                 flag_rows, path, snr_min, color_filters, cell):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import pandas as pd
    M = pd.DataFrame(mag_rows)
    C = pd.DataFrame(comp_rows)
    fig, axes = plt.subplots(2, 4, figsize=(20, 9.5))
    g = ph[(ph['filter'] == f) & ph['pair']]
    clean = g[g['l4_ok'] & g['l4_psf_ok']]
    colors = {'psf': 'C3', 'aper': 'C0', 'kron': 'C2', 'aper_aper': 'C4'}
    # 1. offset vs magnitude
    ax = axes[0, 0]
    ax.plot(clean['mag'], clean['d_psf'], ',', color='C3', alpha=0.25, rasterized=True)
    ax.plot(clean['mag'], clean['d_aper'], ',', color='C0', alpha=0.25, rasterized=True)
    if len(M):
        for meas in ('psf', 'aper', 'kron'):
            m = M[(M['filter'] == f) & (M['measure'] == meas)]
            x = m['mag_lo'] + 0.25
            ax.plot(x, m['dmag_median'], 'o-', ms=3, color=colors[meas], label=f'L4 {meas}')
            ax.fill_between(x, m['dmag_median'] - m['dmag_rsigma'],
                            m['dmag_median'] + m['dmag_rsigma'], color=colors[meas], alpha=0.15)
    ax.axhline(0, color='k', lw=0.6)
    ax.set_ylim(-0.3, 0.3)
    ax.set_xlabel('roman-phot mag (AB)')
    ax.set_ylabel('L4 − roman-phot (mag)')
    ax.set_title('Stars: offset vs magnitude (median ± robust σ)')
    ax.legend(fontsize=7)
    # 2. completeness
    ax = axes[0, 1]
    if len(C):
        for name, lab, st in (('phot_in_l4', 'roman-phot stars found in L4', 'o-'),
                              ('phot_point_as_l4_point', '… as an L4 point source', 's--'),
                              ('l4_in_phot', 'L4 point sources found by roman-phot', '^-'),
                              ('l4_point_as_phot_star', '… as a roman-phot star', 'v--'),
                              ('l4_sharp_in_phot', 'L4 sharp (> max sharpness)', 'x:'),
                              ('l4_ext_in_phot', 'L4 extended (Kron mag)', 'd:')):
            c = C[(C['filter'] == f) & (C['direction'] == name)]
            if len(c):
                ax.plot(c['mag_lo'] + 0.25, c['frac'], st, ms=3, label=lab)
    ax.set_ylim(0, 1.05)
    ax.set_xlabel('mag (AB; own catalog)')
    ax.set_ylabel('matched fraction')
    ax.set_title('Completeness, each catalog in the other')
    ax.legend(fontsize=7, loc='lower left')
    # 3. color
    ax = axes[0, 2]
    cr = pd.DataFrame(color_rows)
    if len(cr) and (cr['filter'] == f).any():
        for meas in ('psf', 'aper'):
            c = cr[(cr['filter'] == f) & (cr['measure'] == meas)]
            ax.errorbar(c['color_median'], c['dmag_median'],
                        yerr=c['dmag_rsigma'] / np.sqrt(c['n']), fmt='o-', ms=3,
                        color=colors[meas], label=f'L4 {meas}')
        ax.set_xlabel(f'{color_filters[0]} − {color_filters[1]} (roman-phot)')
        ax.legend(fontsize=7)
    else:
        ax.text(0.5, 0.5, 'no color', ha='center', transform=ax.transAxes)
    ax.axhline(0, color='k', lw=0.6)
    ax.set_ylabel('L4 − roman-phot (mag)')
    ax.set_title(f'Offset vs color (clean, SNR > {snr_min:g})')
    # 4. per SCA
    ax = axes[0, 3]
    sr = pd.DataFrame(sca_rows)
    sr = sr[sr['filter'] == f]
    for k, meas in enumerate(('psf', 'aper')):
        ax.errorbar(sr['sca'] + (k - 0.5) * 0.2, sr[f'd{meas}_median'],
                    yerr=sr[f'd{meas}_rsigma'] / np.sqrt(sr['n_hi'].clip(lower=1)), fmt='o',
                    ms=4, color=colors[meas], label=f'L4 {meas}')
    ax.axhline(0, color='k', lw=0.6)
    ax.set_xticks(sorted(sr['sca']))
    ax.set_xlabel('SCA')
    ax.set_ylabel('L4 − roman-phot (mag)')
    ax.set_title(f'Per SCA (clean, SNR > {snr_min:g})')
    ax.legend(fontsize=7)
    # 5. position on the SCA (all SCAs pooled), psf and aper side by side
    ax = axes[1, 0]
    hi = ph[(ph['filter'] == f) & ph['clean'] & (ph['snr_phot'] > snr_min)]
    if len(hi):
        nb = int(np.ceil(4088 / cell))
        for k, (meas, lab_) in enumerate((('aper', 'L4 aper'), ('aper_pam', 'after PAM'))):
            grid = np.full((nb, nb), np.nan)
            cx = (hi['x'] // cell).clip(0, nb - 1).astype(int)
            cy = (hi['y'] // cell).clip(0, nb - 1).astype(int)
            for (i, j), d in hi[f'd_{meas}'].groupby([cy, cx]):
                if len(d) >= 10:
                    grid[i, j] = np.median(d) - _med(hi[f'd_{meas}'])
            ext = [k * (nb + 0.5), k * (nb + 0.5) + nb, 0, nb]
            im = ax.imshow(grid * 1e3, origin='lower', extent=ext, cmap='coolwarm',
                           vmin=-20, vmax=20)
            ax.text(k * (nb + 0.5) + nb / 2, nb + 0.1, lab_, ha='center', va='bottom',
                    fontsize=8)
        ax.set_xlim(0, 2 * nb + 0.5)
        ax.set_ylim(0, nb + 0.6)
        fig.colorbar(im, ax=ax, shrink=0.6, pad=0.02, label='mmag')
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title(f'Aperture offset on the SCA − median\n({cell} px cells, SCAs pooled)',
                 fontsize=10)
    # 6. astrometry
    ax = axes[1, 1]
    if len(M):
        m = M[(M['filter'] == f) & (M['measure'] == 'aper')]
        x = m['mag_lo'] + 0.25
        for c, lab, col in (('dra', 'ΔRA cosδ', 'C0'), ('ddec', 'ΔDec', 'C1')):
            ax.plot(x, m[f'{c}_mas'], 'o-', ms=3, color=col, label=f'{lab} median')
            ax.plot(x, m[f'{c}_rsigma_mas'], 's:', ms=3, color=col, label=f'{lab} robust σ')
    ax.axhline(0, color='k', lw=0.6)
    ax.set_xlabel('roman-phot mag (AB)')
    ax.set_ylabel('L4 − roman-phot (mas)')
    ax.set_title('Astrometry: L4 − roman-phot position')
    ax.legend(fontsize=7)
    # 7. errors: quoted vs real
    ax = axes[1, 2]
    rr = pd.DataFrame(rep_rows)
    if len(rr) and (rr['filter'] == f).any():
        for name, col in (('phot', 'k'), ('phot_aper', '0.5'), ('l4_psf', 'C3'), ('l4_aper', 'C0')):
            r = rr[(rr['filter'] == f) & (rr['measure'] == name)]
            ax.plot(r['mag_lo'] + 0.25, r['sigma_single'] * 1e3, 'o-', ms=3, color=col,
                    label=f'{name}: measured')
            ax.plot(r['mag_lo'] + 0.25, r['err_quoted'] * 1e3, '--', color=col, lw=1,
                    label=f'{name}: quoted')
        ax.set_yscale('log')
        ax.legend(fontsize=6, ncol=2)
    else:
        ax.text(0.5, 0.5, 'no back-to-back pairs', ha='center', transform=ax.transAxes)
    ax.set_xlabel('roman-phot mag (AB)')
    ax.set_ylabel('single-exposure scatter (mmag)')
    ax.set_title('Repeatability vs quoted error (same stars)')
    # 8. flags
    ax = axes[1, 3]
    fr = pd.DataFrame(flag_rows)
    fr = fr[(fr['filter'] == f) & (fr['n'] >= 5)]
    if len(fr):
        y = np.arange(len(fr))
        ax.errorbar(fr['dpsf_median'], y, xerr=fr['dpsf_rsigma'] / np.sqrt(fr['n']), fmt='o',
                    color='C3', ms=4, label='L4 psf')
        ax.errorbar(fr['daper_median'], y + 0.25, xerr=fr['daper_rsigma'] / np.sqrt(fr['n']),
                    fmt='s', color='C0', ms=4, label='L4 aper')
        ax.set_yticks(y + 0.12)
        ax.set_yticklabels([f"{a} ({b:.0%})" for a, b in zip(fr['flag'], fr['frac'])], fontsize=6)
        ax.invert_yaxis()
        ax.axvline(0, color='k', lw=0.6)
        lim = np.nanpercentile(np.abs(np.r_[fr['dpsf_median'], fr['daper_median']]), 90)
        ax.set_xlim(-max(0.05, 1.3 * lim), max(0.05, 1.3 * lim))
        ax.legend(fontsize=7)
    ax.set_xlabel('L4 − roman-phot (mag), all magnitudes')
    ax.set_title('Flags (share of matched stars)')
    fig.suptitle(f'{f}: MAST L4 vs roman-phot ({ph.loc[ph["filter"] == f, "exp_label"].nunique()} '
                 f'exposures, {ph.loc[ph["filter"] == f].groupby(["exp_label", "sca"]).ngroups} '
                 f'SCA files)', fontsize=12)
    fig.tight_layout()
    fig.savefig(path, dpi=100)
    plt.close(fig)


def _plot_overview(summary, path, snr_min):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import pandas as pd
    S = pd.DataFrame(summary)
    x = np.arange(len(S))
    fig, axes = plt.subplots(1, 4, figsize=(19, 4.3))
    ax = axes[0]
    for k, (m, col) in enumerate((('psf', 'C3'), ('aper', 'C0'), ('kron', 'C2'), ('aper_aper', 'C4'))):
        ax.errorbar(x + (k - 1.5) * 0.12, S[f'd{m}_median'], yerr=S[f'd{m}_rsigma'], fmt='o',
                    color=col, ms=4, capsize=2, label=f'L4 {m}' if m != 'aper_aper'
                    else 'L4 aper − phot aper')
    ax.axhline(0, color='k', lw=0.6)
    ax.set_ylabel('L4 − roman-phot (mag)')
    ax.set_title(f'Offset (clean stars, SNR > {snr_min:g}; bar = robust σ)')
    ax.legend(fontsize=7)
    ax = axes[1]
    for c, lab, mk in (('phot_star_hi_in_l4', 'roman-phot stars in L4', 'o'),
                       ('phot_star_hi_as_l4_point', '… as L4 point', 's'),
                       ('l4_point_hi_in_phot', 'L4 point in roman-phot', '^'),
                       ('l4_sharp_in_phot', 'L4 sharp in roman-phot', 'x')):
        ax.plot(x, S[c], mk, ms=6, label=lab)
    ax.set_ylim(0, 1.05)
    ax.set_title(f'Matched fraction (SNR > {snr_min:g})')
    ax.legend(fontsize=7)
    ax = axes[2]
    for c, lab, col in (('floor_phot_mmag', 'roman-phot', 'k'),
                        ('floor_phot_aper_mmag', 'roman-phot aper', '0.5'),
                        ('floor_l4_psf_mmag', 'L4 psf', 'C3'),
                        ('floor_l4_aper_mmag', 'L4 aper', 'C0')):
        ax.plot(x, S[c], 'o-', color=col, label=lab)
    ax.set_ylabel('mmag')
    ax.set_title('Bright-star repeatability floor (single exposure)')
    ax.legend(fontsize=7)
    ax = axes[3]
    for c, lab, col in (('depth10_phot', 'roman-phot', 'k'), ('depth10_l4_aper', 'L4 aper', 'C0'),
                        ('depth10_l4_psf', 'L4 psf', 'C3')):
        ax.plot(x, S[c], 'o-', color=col, label=lab)
    ax.set_ylabel('AB mag at median SNR 10')
    ax.set_title('Depth')
    ax.legend(fontsize=7)
    for ax in axes:
        ax.set_xticks(x)
        ax.set_xticklabels(S['filter'])
    fig.tight_layout()
    fig.savefig(path, dpi=100)
    plt.close(fig)


def run(paths, out_dir, *, snr_min=50.0, mag_step=0.5, cell=1024, color='auto',
        keep_zp_correction=False, max_sharpness=1.2, pam=True, plots=True, quiet=False):
    """Everything above; returns the summary rows."""
    import pandas as pd
    os.makedirs(out_dir, exist_ok=True)
    ph, l4 = load(paths, keep_zp_correction=keep_zp_correction, pam=pam, quiet=quiet)
    add_derived(ph, max_sharpness=max_sharpness)
    add_l4_derived(l4, max_sharpness=max_sharpness)
    cf = attach_color(ph, color)
    mag_rows = mag_table(ph, mag_step)
    comp_rows = completeness_table(ph, l4, mag_step)
    class_rows = class_table(ph, l4, snr_min)
    sca_rows = sca_table(ph, l4, snr_min)
    cell_rows = cell_table(ph, snr_min, cell)
    color_rows, slopes = color_table(ph, snr_min)
    flag_rows = flag_table(ph)
    rp = repeat_pairs(ph)
    rep_rows = repeat_table(rp, mag_step)
    floors = repeat_floor(rp)
    summary = summary_table(ph, l4, snr_min, slopes, floors, cf, cell_rows)
    for name, rows in (('summary', summary), ('mag', mag_rows), ('completeness', comp_rows),
                       ('classes', class_rows), ('sca', sca_rows), ('cells', cell_rows),
                       ('color', color_rows), ('flags', flag_rows), ('repeat', rep_rows)):
        _write(rows, os.path.join(out_dir, f'l4_stats_{name}.csv'))
    cols = [c for c in MATCH_COLUMNS if c in ph]
    _write(ph.loc[ph['pair'], cols], os.path.join(out_dir, 'l4_stats_matches.csv'))
    report_md(summary, os.path.join(out_dir, 'l4_stats_report.md'), snr_min, cf, keep_zp_correction)
    if plots:
        for f in sorted(set(ph['filter']), key=filter_wavelength):
            _plot_filter(f, ph, l4, mag_rows, comp_rows, color_rows, sca_rows, cell_rows, rep_rows,
                         flag_rows, os.path.join(out_dir, f'l4_stats_{f.lower()}.png'), snr_min, cf,
                         cell)
        _plot_overview(summary, os.path.join(out_dir, 'l4_stats_overview.png'), snr_min)
    if not quiet:
        for r in summary:
            _log(f"{r['filter']}: {r['n_hi']} clean stars SNR>{snr_min:g}; L4 − roman-phot "
                 f"psf {r['dpsf_median']:+.4f} ± {r['dpsf_rsigma']:.4f}, aper "
                 f"{r['daper_median']:+.4f} ± {r['daper_rsigma']:.4f}; roman-phot stars in L4 "
                 f"{r['phot_star_hi_in_l4']:.3f}, L4 points in roman-phot {r['l4_point_hi_in_phot']:.3f}")
        _log(f'wrote {out_dir}/l4_stats_*.csv, l4_stats_report.md'
             + (', l4_stats_*.png' if plots else ''))
    return summary


def default_out_dir(paths):
    """<program>/analysis/l4_stats for the first path (program folder, or
    the program folder above an exposure folder)."""
    p = os.path.normpath(paths[0])
    if _LABEL_RE.match(os.path.basename(p)):
        p = os.path.dirname(p)
    if os.path.basename(p) == 'exposures':
        p = os.path.dirname(p)
    return os.path.join(p, 'analysis', 'l4_stats')


def add_args(p):
    p.add_argument('paths', nargs='+', metavar='PHOT_DIR',
                   help='roman-phot program folder(s) or exposure folder(s) with the L4 merge '
                        '({exp}_l4.csv and l4_* columns; roman-phot writes them, or roman-l4 merge)')
    p.add_argument('--out-dir', default=None,
                   help='Output folder (default <program>/analysis/l4_stats)')
    p.add_argument('--snr-min', type=float, default=50.0,
                   help='roman-phot SNR above which stars enter the per-SCA, cell, color and '
                        'summary offsets (default 50)')
    p.add_argument('--mag-bin', type=float, default=0.5, help='Magnitude bin (default 0.5)')
    p.add_argument('--cell', type=int, default=1024, help='Cell size on the SCA, px (default 1024)')
    p.add_argument('--color', default='auto',
                   help="Star color for the color term: 'auto' (bluest − reddest filter in the "
                        "input), 'F062-F213', or 'none'")
    p.add_argument('--keep-zp-correction', action='store_true',
                   help='Leave the WFI zp correction on the roman-phot magnitudes (default: '
                        'taken off, so both sides are on the same CRDS calibration)')
    p.add_argument('--max-sharpness', type=float, default=1.2,
                   help='L4 point sources sharper than this are counted as hot pixels / '
                        'cosmic rays (default 1.2, as roman-l4 convert)')
    p.add_argument('--no-pam', action='store_true',
                   help="Skip the pixel-area check (the *_pam columns: roman-phot put on L4's "
                        'pixel-area-map convention)')
    p.add_argument('--no-plots', action='store_true')
    p.add_argument('--quiet', action='store_true')


def cli(args):
    out = args.out_dir or default_out_dir(args.paths)
    run(args.paths, out, snr_min=args.snr_min, mag_step=args.mag_bin, cell=args.cell,
        color=args.color, keep_zp_correction=args.keep_zp_correction,
        max_sharpness=args.max_sharpness, pam=not args.no_pam, plots=not args.no_plots,
        quiet=args.quiet)


@roman_cmdlog.logged('roman-l4-stats')
def main(argv=None):
    ap = argparse.ArgumentParser(prog='roman-l4 stats', description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    add_args(ap)
    cli(ap.parse_args(argv))


if __name__ == '__main__':
    main()
