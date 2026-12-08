#!/usr/bin/env python
"""Trend a program's photometry over epochs (e.g. the 1043 ice monitor).

A trending program points at the same field again and again. Each epoch
(by default one pass of the execution plan) has a visit per filter, and
each visit takes several exposures back to back. Starting from the
per-detection table roman-catalog writes, this tool answers two questions:

1. Short-term repeatability. For every star seen at least twice in one
   visit, each detection minus the star's mean in that visit. Per filter:
   the scatter of one detection vs magnitude (and the scatter the errors
   predict), the floor for bright unsaturated stars, and the zeropoint of
   each exposure relative to its visit (median offset of its bright stars).

2. Epoch-to-epoch trend. Each star's flux per epoch (mean of its
   back-to-back detections) relative to its flux in a reference epoch
   (default the first). The median change per filter and epoch, for the
   whole field, per SCA, and per detector region: superpixel cells of
   --cell pixels on the 4096-pixel detector grid (128 = one readout
   channel wide), or one box given with --region.

Positive change = brighter than the reference. Ice on the detector would
show up as a growing loss in the filters where ice absorbs.

A star's change is measured on the SCA it fell on in the reference epoch,
so it only measures the detector while the pointing and roll stay put.
When they change (1043 EP4 pass 2 moved from PA_V3 276.6 to 250.9 because
the old roll was no longer available), the epochs split into segments
(--segments auto: by PA_V3 and V1 from the exposure metadata). Each segment
is trended against its own first epoch, then tied to the previous segment
at a link epoch with the same throughput (by default the epoch just before:
EP4 pass 1, taken back to back with pass 2): per filter and region (field,
SCA, cell, colour group), the segment's changes are shifted by the
region's change at the link epoch, and its error adds in quadrature.
--stitch stars carries each star through the link instead (its change
since the new segment's first epoch + its own change at the link), so the
whole-field and per-SCA trends follow the stars seen on both sides of the
roll change (cells stay stitched by region). The stars on both sides of a
link (on whatever SCA they fell) are compared too, as a check on the flat
field ({prefix}_segment_links.csv); that number is not used.

An exposure whose zeropoint is far off the rest of its visit (on 1043 the
first exposure of the F062 visit, the first after the slew, is 50-90 mmag
faint with a broader PSF) moves its epoch's mean. --drop-exposures (e.g.
F062:1 = exposure 1 of every F062 visit) and --max-zp-offset leave such
exposures out of the repeatability statistics and the trend; the exposure
zeropoint table and plot keep them, marked as dropped.

Star detections with a poor ePSF fit are left out first: failed or
extrapolated fits, aperture-fallback fluxes, and fits whose chi2r is more
than --psf-chi2r-clip robust sigma above the chi2r locus of their filter,
SCA and magnitude (chi2r grows with flux, so the cut follows the locus;
--max-psf-chi2r adds a fixed ceiling, --no-psf-cut turns it off). The
fraction dropped per exposure is psf_cut_frac in the exposure table.

--forced trends roman-catalog-force's table instead (every catalog source
measured at its catalog position in every covering exposure; stars by a
fixed-position ePSF fit) and writes to PROGRAM/analysis/trend_forced/.

3. Stellar colour (--color, default the bluest minus the reddest filter).
   A filter's median change mixes stars of every colour; a loss that depends
   on wavelength inside the band changes red and blue stars differently.
   Each star gets a colour from its mean magnitudes (or Gaia G - RP), the
   trend stars are split into colour groups of equal size, and the tool
   plots the population (colour histogram, colour-magnitude, colour-colour,
   vs Gaia, magnitudes and SCAs per group), the trend per colour group, each
   star's change vs its colour, and the colour term (slope of change vs
   colour, with and without a magnitude term) vs time.

4. Large dithers and crowding (roman_dither). When a filter has several
   visits per epoch at different pointings (1008: five pointings 0.3-0.7 deg
   apart in the LMC), each star's visit means are compared across visits,
   raw and after fitting a zeropoint per SCA (--dither-cell: per cell) and a
   grey offset per visit. Both repeatabilities are also split by the flux of
   catalogued neighbours within --crowd-radius. {prefix}_repeat_vs_filter.png
   sums it up per filter. Outputs: see roman_dither.

Outputs (PROGRAM/analysis/trend/, prefix = 5-digit program or --name):

    {prefix}_repeat_filters.csv    per filter: floor, faint pull scatter,
                                   exposure zeropoint scatter
    {prefix}_repeat_mag.csv        per filter and magnitude bin: observed and
                                   expected scatter of one detection
    {prefix}_repeat_visits.csv     per filter and visit (same stats per epoch)
    {prefix}_repeat_exposures.csv  per exposure: zeropoint vs its visit, plus the
                                   median over SCAs of roman-phot's PSF width,
                                   PSF flux scale and background
    {prefix}_psf_cut.csv           per filter, exposure and SCA: detections, ePSF
                                   fits matched, detections cut
    {prefix}_trend.csv             per filter, epoch and region (sca 0 = all
                                   SCAs; cell -1 = whole SCA): median change
                                   (stitched: + segment, seg_ref_epoch,
                                   link_epoch, link_mmag, link_err_mmag,
                                   seg_start_mjd; a later segment's own
                                   reference epoch is left out: it only
                                   repeats the link)
    {prefix}_segments.csv          per epoch: PA_V3, V1 pointing, segment
    {prefix}_segment_links.csv     per filter and later segment: link epoch,
                                   link offset, same-star check across the link
    {prefix}_repeat.png            scatter vs magnitude, one panel per filter
    {prefix}_repeat_exposures.png  exposure zeropoints within each visit
    {prefix}_trend.png             change vs time, one panel per filter, a line
                                   per SCA plus the whole field
    {prefix}_trend_cells_{filter}.png  focal-plane map of the change per cell
                                   at the last epoch (needs --cell)
    {prefix}_color_groups.csv      per colour group: colour range, stars, magnitudes
    {prefix}_star_colors.csv       per trend star: colour, group, mean magnitudes
    {prefix}_population.png        the trend stars by colour group
    {prefix}_trend_color.csv, .png change per filter, epoch and colour group
                                   (sca 0 = whole field, + per SCA)
    {prefix}_trend_vs_color.png    each star's change vs its colour (binned)
    {prefix}_trend_color_mag.csv, .png  change per colour group and magnitude bin
    {prefix}_color_slope.csv, .png colour term per filter, epoch (and SCA)
    {prefix}_ice_*                 --ice: thin-film ice model fitted to the trend
                                   (roman_ice): growth rate per SCA / cell, coating

Usage
-----
    roman-catalog /data/phot/01043 --execution-plan 3      # the input
    roman-trend /data/phot/01043                            # -> 01043/analysis/trend/
    roman-trend /data/phot/01043 --filter F158,F213 --cell 512
    roman-trend /data/phot/01043 --region 10:1024:2048:1024:2048   # SCA 10 box
    roman-trend /data/phot/01043 --ref-epoch "EP3 P2" --epoch-by pass
    roman-trend /data/phot/01043 --max-zp-offset 20      # trend without outlier exposures
    roman-trend /data/phot/01043 --drop-exposures F062:1  # without exposure 1 of every F062 visit
    roman-trend /data/phot/01043 --color F087-F158 --color-groups 4
    roman-trend /data/phot/01043 --color gaia             # groups by Gaia G - RP
    roman-trend /data/phot/01043 --forced                 # roman-catalog-force photometry
    roman-trend /data/phot/01043 --psf-chi2r-clip 2.5     # harder ePSF quality cut
    roman-trend /data/phot/01043 --drop-exposures "EP4 O1"   # without EP4's F062 settling visit
    roman-trend /data/phot/01043 --segments "EP4 P2=EP4 P1"  # say where the roll changed
    roman-trend /data/phot/01043 --stitch stars           # tie the rolls star by star
    roman-trend /data/phot/01043 --flux aper_dumo --ice --cell 1024   # ice growth rate maps
    # A new pass went through roman-phot: add it to the catalog (only the new
    # exposures are read; selection as stored with the catalog), then trend:
    roman-trend /data/phot/01043 --update-catalog --stitch stars
    # Large dithers (1008): across-visit repeatability, SCA / cell zeropoints, crowding
    roman-trend /data/phot/01008 --dither-cell 1024 --crowd-radius 0.5
    roman-trend /data/phot/01043 --update-catalog \
        --catalog-args "--select EP3 --select EP4 --select EP5 --exclude 'EP4 O1' --exclude 'EP5 O1'"

The notebook notebooks/photometry_trending.ipynb drives the same functions
interactively (pick filter, SCA, cell size and box).

Only merge exposures with a good WCS in roman-catalog: a bad WCS splits
one star into several sources and they drop out of the trend.
"""

import argparse
import os
import re
import sys

import numpy as np

import roman_catalog_plots as cp
import roman_cmdlog
import roman_dither
import roman_ice

AB_UJY_ZP = 23.9
SIGMA_TO_MAGERR = 2.5 / np.log(10)
_SCA_FULL = 4096            # detector grid the cells follow (science array + 4 ref px)
_REF_PIX = 4

_LABEL_RE = re.compile(r'^(?P<visit_id>\d{19})_(?P<exposure>\d{4})_(?P<filter>[a-z0-9]+)$')
EPOCH_BY = ('pass', 'visit', 'day')
FLUX_VARIANTS = ('aper', 'psf', 'aper_dumo', 'psf_dumo')     # --flux: flux_{variant} columns


def _log(msg):
    print(f'[roman_trend] {msg}', file=sys.stderr)


# ---------------------------------------------------------------------------
# Input
# ---------------------------------------------------------------------------

_TABLE_RE = re.compile(r'^(?P<prefix>.+)_(?P<kind>detections|forced)\.(?P<ext>csv|parquet|fits)$')


def table_layout(path):
    """(prefix, forced, catalog folder, extension) of a roman-catalog detections
    table ({prefix}_detections.*) or a roman-catalog-force per-detection table
    (catalog/forced/{prefix}_forced.*); prefix None for any other file."""
    d = os.path.dirname(os.path.abspath(path))
    m = _TABLE_RE.match(os.path.basename(path))
    if not m or m['prefix'].endswith('_catalog'):     # {prefix}_catalog_forced: per source
        return None, False, d, None
    forced = m['kind'] == 'forced'
    if forced and os.path.basename(d) == 'forced':
        d = os.path.dirname(d)
    return m['prefix'], forced, d, m['ext']


def find_inputs(path, forced=False):
    """(detections table, exposures table or None, default output folder) for a
    program folder, its catalog/ folder, or a *_detections.* file. forced: the
    roman-catalog-force table (catalog/forced/{prefix}_forced.*) instead."""
    import glob
    path = os.path.normpath(path)
    if os.path.isfile(path):
        det = path
    else:
        d = os.path.join(path, 'catalog') if os.path.isdir(os.path.join(path, 'catalog')) \
            else path
        if forced:
            d = os.path.join(d, 'forced') if os.path.isdir(os.path.join(d, 'forced')) else d
            hits = sorted(p for p in glob.glob(os.path.join(d, '*_forced.*'))
                          if table_layout(p)[1])
            if not hits:
                raise SystemExit(f'[roman_trend] no *_forced table in {d}; run '
                                 f'roman-catalog-force first')
        else:
            hits = sorted(glob.glob(os.path.join(d, '*_detections.*')))
            if not hits:
                raise SystemExit(f'[roman_trend] no *_detections table in {d}; run '
                                 f'roman-catalog first (without --no-detections)')
        det = hits[0]
        if len(hits) > 1:
            _log(f'several detection tables in {d}; using {os.path.basename(det)}')
    prefix, is_forced, cat_dir, ext = table_layout(det)
    exp = None
    if prefix:
        exp = os.path.join(cat_dir, f'{prefix}_exposures.{ext}')
        exp = exp if os.path.exists(exp) else None
    prog = os.path.dirname(cat_dir)
    out = (os.path.join(prog, 'analysis', 'trend_forced' if is_forced else 'trend')
           if os.path.isdir(os.path.join(prog, 'exposures')) else os.path.dirname(det))
    return det, exp, out


def update_catalog(path, catalog_args=''):
    """roman-catalog --update for the catalog that `path` (program folder, its
    catalog/ folder, or a detections table) points at; returns its exit code."""
    import shlex
    import roman_catalog
    path = os.path.normpath(path)
    extra = shlex.split(catalog_args or '')
    if os.path.isfile(path):
        prefix, forced, cat_dir, _ = table_layout(path)
        if forced or not prefix:
            raise SystemExit(f'[roman_trend] --update-catalog: {path} is not a roman-catalog '
                             f'{{prefix}}_detections table')
        argv = [os.path.dirname(cat_dir), '--out-dir', cat_dir, '--name', prefix]
    elif os.path.isdir(os.path.join(path, 'exposures')):
        argv = [path]
    elif os.path.isdir(os.path.join(os.path.dirname(path), 'exposures')):
        argv = [os.path.dirname(path), '--out-dir', path]
    else:
        raise SystemExit(f'[roman_trend] --update-catalog: no roman-phot exposures/ folder at or '
                         f'above {path}')
    argv = argv + ['--update'] + extra
    _log('roman-catalog ' + shlex.join(argv))
    return roman_catalog.main(argv)


def _read_table(path, columns=None):
    import pandas as pd
    if path.endswith('.csv'):
        return pd.read_csv(path, usecols=(lambda c: c in columns) if columns else None,
                           comment='#')
    if path.endswith('.parquet'):
        t = pd.read_parquet(path)
        return t[[c for c in t.columns if c in columns]] if columns else t
    from astropy.table import Table
    t = Table.read(path)
    return t[[c for c in t.colnames if not columns or c in columns]].to_pandas()


def _iso_to_mjd(values):
    from astropy.time import Time
    out = np.full(len(values), np.nan)
    for i, v in enumerate(values):
        if isinstance(v, str) and v.strip():
            try:
                out[i] = Time(v.strip().replace(' ', 'T'), format='isot', scale='utc').mjd
            except ValueError:
                pass
    return out


def epoch_keys(visit_id, mjd, epoch_by='pass'):
    """(sort key, label) per row for the epoch definition."""
    vid = np.asarray(visit_id, str)
    if epoch_by == 'pass':
        ep = np.array([int(v[5:7]) for v in vid])
        ps = np.array([int(v[7:10]) for v in vid])
        return ep * 1000 + ps, np.array([f'EP{a} P{b}' for a, b in zip(ep, ps)])
    if epoch_by == 'visit':
        return np.array([int(v) for v in vid], dtype=np.int64), vid
    if epoch_by == 'day':
        from astropy.time import Time
        day = np.floor(np.where(np.isfinite(mjd), mjd, 0)).astype(int)
        labels = np.array([Time(d, format='mjd').iso[:10] if d else 'unknown'
                           for d in day])
        return day, labels
    raise ValueError(f'epoch_by must be one of {EPOCH_BY}')


def load_detections(path, *, filters=None, kinds=('point',), scas=None, exposures=None,
                    epoch_by='pass', flux=None, quiet=False):
    """roman-catalog detections as a DataFrame, one row per usable detection.

    Adds visit_id, exposure, epoch (label), epoch_key (sorts epochs), mjd,
    mag, mag_err, and x_det / y_det (pixels on the 4096 detector grid).
    `kinds` keeps only those detection kinds (point, bright_star, extended);
    bright stars are saturated, so the default is point sources only.

    A roman-catalog-force table (one row per source and covering exposure,
    detected or not) works too: its kind is the catalog class (star = point,
    galaxy = extended, else ambiguous), bright_star where the blind detection
    was one.

    `flux` (one of FLUX_VARIANTS) trends flux_{flux} / flux_{flux}_err instead
    of the table's own flux (roman-catalog / roman-catalog-force inputs
    measured with dumo carry all four).
    """
    want = ['roman_source_id', 'exp_label', 'filter', 'sca', 'kind', 'x', 'y',
            'flux', 'flux_err', 'in_mean', 'catalog_id', 'flux_method',
            'det_kind', 'psf_chi2r', 'psf_ok']
    if flux:
        want += [f'flux_{flux}', f'flux_{flux}_err']
    df = _read_table(path, want)
    if flux:
        if f'flux_{flux}' not in df or f'flux_{flux}_err' not in df:
            raise SystemExit(f'[roman_trend] {path} has no flux_{flux} / flux_{flux}_err '
                             f'columns (the dumo variants need roman-phot / roman-catalog-force '
                             f'run with dumo)')
        df['flux'], df['flux_err'] = df.pop(f'flux_{flux}'), df.pop(f'flux_{flux}_err')
    if 'kind' not in df:
        df['kind'] = forced_kinds(df, catalog_path(path), quiet=quiet)
    df['filter'] = df['filter'].astype(str).str.lower()
    n0 = len(df)
    keep = np.isfinite(df['flux']) & np.isfinite(df['flux_err']) & (df['flux'] > 0) \
        & (df['flux_err'] > 0)
    if 'in_mean' in df:
        keep &= df['in_mean'].astype(str).str.lower().isin(['true', '1'])
    if kinds:
        keep &= df['kind'].isin(list(kinds))
    if filters:
        keep &= df['filter'].isin([f.lower() for f in filters])
    if scas:
        keep &= df['sca'].isin([int(s) for s in scas])
    df = df[keep].reset_index(drop=True)
    lab = df['exp_label'].astype(str).str.extract(_LABEL_RE)
    df['visit_id'] = lab['visit_id']
    df['exposure'] = lab['exposure'].astype(int)

    mjd = {}
    if exposures is not None:
        ex = _read_table(exposures, ['exp_label', 'exp_start'])
        mjd = dict(zip(ex['exp_label'], _iso_to_mjd(list(ex['exp_start']))))
    df['mjd'] = df['exp_label'].map(mjd).astype(float)
    if df['mjd'].isna().any() and not quiet:
        _log(f'no start time for {df.loc[df["mjd"].isna(), "exp_label"].nunique()} '
             f'exposure(s): trends use the epoch order for those')
    key, label = epoch_keys(df['visit_id'].to_numpy(), df['mjd'].to_numpy(), epoch_by)
    df['epoch_key'] = key
    df['epoch'] = label
    df['mag'] = AB_UJY_ZP - 2.5 * np.log10(df['flux'])
    df['mag_err'] = SIGMA_TO_MAGERR * df['flux_err'] / df['flux']
    df['x_det'] = df['x'] + _REF_PIX
    df['y_det'] = df['y'] + _REF_PIX
    if not quiet:
        _log(f'{path}: {len(df)} of {n0} detections kept (kinds {",".join(kinds or ["all"])}); '
             f'{df["filter"].nunique()} filter(s), {df["epoch"].nunique()} epoch(s), '
             f'{df["exp_label"].nunique()} exposures, SCAs '
             f'{",".join(str(s) for s in sorted(df["sca"].unique()))}')
    return df


def forced_kinds(df, catalog, quiet=False):
    """Detection kind per row of a roman-catalog-force table (see load_detections)."""
    det_kind = df['det_kind'] if 'det_kind' in df else None
    if catalog is None:
        if not quiet:
            _log('no roman-catalog catalog next to the forced table: kind from the blind '
                 'detection only (undetected rows count as point)')
        kind = det_kind.fillna('point') if det_kind is not None else 'point'
        return kind
    cls = _read_table(catalog, ['roman_source_id', 'class']).set_index('roman_source_id')['class']
    kind = df['roman_source_id'].map(cls).map({'star': 'point', 'galaxy': 'extended'}) \
        .fillna('ambiguous')
    if det_kind is not None:
        kind = kind.where(det_kind != 'bright_star', 'bright_star')
    return kind


# ---------------------------------------------------------------------------
# ePSF fit quality
# ---------------------------------------------------------------------------

_PSF_TABLES = (('point_sources', 'point'), ('bright_stars', 'bright_star'))
_PSF_BAD_FLAGS = ('failed', 'extrapolated')
_STAR_KINDS = ('point', 'bright_star')


def _read_psf_fit(prog, lab, kinds):
    import pandas as pd
    out = []
    for suffix, kind in _PSF_TABLES:
        p = os.path.join(prog, 'exposures', lab, f'{lab}_{suffix}.csv')
        if kind in kinds and os.path.exists(p):
            t = pd.read_csv(p, usecols=lambda c: c in ('source_id', 'sca', 'x', 'y', 'psf_chi2r',
                                                       'psf_fit_flag'))
            # tables from other pipelines (roman-l4) may lack the fit columns
            for c, v in (('psf_chi2r', np.nan), ('psf_fit_flag', '')):
                if c not in t:
                    t[c] = v
            out.append(t.assign(exp_label=lab, kind=kind))
    return out


def attach_psf_fit(df, det_path, *, workers=8, quiet=False, need_psf=True):
    """Adds psf_chi2r (reduced chi2 of the star's ePSF fit) and psf_bad (no
    usable ePSF fit: failed or extrapolated, flux not from the ePSF, or no
    unmasked pixel) to the star rows of df.

    A forced table carries both. For a roman-catalog detections table they
    come from roman-phot's {exp_label}_point_sources / _bright_stars.csv in
    PROGRAM/exposures/, matched on SCA, source_id and x/y (source_id alone
    repeats between detection passes). Rows without a match get NaN / False.
    need_psf=False (trending aperture flux): a flux that is not from the ePSF
    is not a reason to drop the row (crowded SCAs where no ePSF could be built,
    e.g. 1008 SCA 8: 9 isolated stars of 41k candidates, all aperture).
    """
    import pandas as pd
    from concurrent.futures import ThreadPoolExecutor
    star = df['kind'].isin(_STAR_KINDS).to_numpy()
    not_psf = star & (df['flux_method'] != 'psf').to_numpy() if 'flux_method' in df \
        and need_psf else np.zeros(len(df), bool)
    if 'psf_chi2r' in df:                                  # forced table
        bad = not_psf | (star & ~df['psf_ok'].astype(str).str.lower().isin(['true', '1']))
        return df.assign(psf_bad=np.asarray(bad, bool))
    df = df.assign(psf_chi2r=np.nan, psf_bad=np.asarray(not_psf, bool))
    if 'catalog_id' not in df:
        if not quiet:
            _log('detections table has no catalog_id: no ePSF fit quality')
        return df
    prog = os.path.dirname(table_layout(det_path)[2])
    kinds = set(df.loc[star, 'kind'])
    labels = df.loc[star, 'exp_label'].unique()
    with ThreadPoolExecutor(workers) as pool:        # network mounts: latency-bound
        parts = [t for ts in pool.map(lambda lab: _read_psf_fit(prog, lab, kinds), labels)
                 for t in ts]
    if not parts:
        if not quiet:
            _log(f'no roman-phot source tables under {prog}/exposures: no ePSF fit quality')
        return df
    fit = pd.concat(parts, ignore_index=True)
    keys = ['exp_label', 'kind', 'sca', 'catalog_id', '_xr', '_yr']
    fit = fit.rename(columns={'source_id': 'catalog_id'}).assign(
        _xr=np.round(fit['x'] * 10).astype(np.int64), _yr=np.round(fit['y'] * 10).astype(np.int64))
    fit = fit.drop_duplicates(keys)[keys + ['psf_chi2r', 'psf_fit_flag']]
    k = df[['exp_label', 'kind', 'sca', 'catalog_id']].assign(
        _xr=np.round(df['x'] * 10).astype(np.int64), _yr=np.round(df['y'] * 10).astype(np.int64))
    m = k.merge(fit, on=keys, how='left')
    df['psf_chi2r'] = m['psf_chi2r'].to_numpy()
    df['psf_bad'] |= m['psf_fit_flag'].isin(_PSF_BAD_FLAGS).to_numpy()
    if not quiet:
        n = int(star.sum())
        _log(f'ePSF fit quality matched for {int(np.isfinite(df["psf_chi2r"]).sum())} of {n} '
             f'star detections ({len(labels)} exposures)')
    return df


def psf_quality_cut(df, *, clip=3.0, max_chi2r=None, bin_mag=0.5, min_n=20, quiet=False):
    """Leave out star detections with a poor ePSF fit.

    Dropped: psf_bad rows (attach_psf_fit), chi2r <= 0 (no unmasked pixel),
    chi2r above max_chi2r, and (clip > 0) chi2r more than `clip` robust sigma
    above the chi2r locus of its filter, SCA and bin_mag magnitude bin, in
    log10 chi2r. chi2r grows with flux (ePSF model mismatch; on 1043 F158 the
    median is ~1.2 at mag 22 and ~7-15 at mag 17-18), so a single threshold
    would drop the bright stars. The locus pools every exposure, so an exposure
    with a broader PSF loses more stars. Bins with < min_n fits are not
    clipped. Rows without a fit (not stars, no match) are kept.

    Returns (kept rows, per filter / exposure / SCA table of n and n_cut).
    """
    import pandas as pd
    chi = df['psf_chi2r'].to_numpy(float)
    has = np.isfinite(chi)
    bad = df['psf_bad'].to_numpy(bool) | (has & ~(chi > 0))
    if max_chi2r is not None:
        bad |= has & (chi > max_chi2r)
    if clip and clip > 0:
        lc = np.where(has & ~bad, np.log10(np.where(chi > 0, chi, 1.0)), np.nan)
        g = pd.DataFrame({'filter': df['filter'].to_numpy(), 'sca': df['sca'].to_numpy(),
                          'b': np.floor(df['mag'].to_numpy() / bin_mag), 'lc': lc})
        grp = g.groupby(['filter', 'sca', 'b'])['lc']
        stats = grp.agg(med='median', sig=robust_sigma, n='count')
        s = g.join(stats, on=['filter', 'sca', 'b'])
        bad |= ((s['n'] >= min_n) & (s['lc'] > s['med'] + clip * s['sig'])).to_numpy()
    tab = df[['filter', 'exp_label', 'sca']].assign(n_cut=bad, n_fit=has) \
        .groupby(['filter', 'exp_label', 'sca'], sort=False) \
        .agg(n=('n_cut', 'size'), n_fit=('n_fit', 'sum'), n_cut=('n_cut', 'sum')).reset_index()
    if not quiet:
        f = tab.groupby('filter')[['n', 'n_cut']].sum()
        _log(f'ePSF quality cut (clip {clip} sigma above the chi2r locus'
             f'{f", chi2r <= {max_chi2r}" if max_chi2r is not None else ""}, flagged fits): '
             + ', '.join(f'{k.upper()} {100 * r.n_cut / max(r.n, 1):.1f} %'
                         for k, r in f.iterrows()) + ' of detections dropped')
    return df[~bad].reset_index(drop=True), tab


_SUMMARY_COLS =('zp_ab', 'fwhm_psf', 'epsf_fwhm', 'epsf_ee50', 'epsf_ee80', 'psf_flux_scale',
                 'bkg_level_mjysr', 'n_point')


def exposure_summaries(det_path, labels, quiet=False):
    """Per exposure and SCA: roman-phot's {exp_label}_summary.csv columns that
    help explain a zeropoint offset (PSF width, PSF flux scale, background,
    zeropoint). Empty when the exposure folders are not next to the catalog.
    Warns when zp_ab differs between exposures of one filter and SCA: the
    trend would then show the zeropoint change."""
    import pandas as pd
    prog = os.path.dirname(table_layout(det_path)[2])
    rows = []
    for lab in labels:
        p = os.path.join(prog, 'exposures', lab, f'{lab}_summary.csv')
        if os.path.exists(p):
            t = pd.read_csv(p, usecols=lambda c: c in ('sca',) + _SUMMARY_COLS)
            rows.append(t.assign(exp_label=lab))
    if not rows:
        return pd.DataFrame(columns=['exp_label', 'sca'])
    t = pd.concat(rows, ignore_index=True)
    if 'zp_ab' in t and not quiet:
        t['filter'] = t['exp_label'].str.extract(_LABEL_RE)['filter']
        n = t.groupby(['filter', 'sca'])['zp_ab'].nunique()
        if (n > 1).any():
            _log('WARNING zp_ab differs between exposures for (filter, SCA) '
                 f'{", ".join(f"{f.upper()}/{s}" for f, s in n[n > 1].index)}: the trend '
                 f'includes that zeropoint change')
        t = t.drop(columns='filter')
    return t


def epochs_table(df):
    """One row per epoch and filter: start time and exposure / visit counts."""
    g = df.groupby(['epoch_key', 'epoch', 'filter'])
    t = g.agg(mjd=('mjd', 'median'), n_visits=('visit_id', 'nunique'),
              n_exposures=('exp_label', 'nunique'), n_det=('flux', 'size')).reset_index()
    return t.sort_values(['epoch_key', 'filter']).reset_index(drop=True)


# ---------------------------------------------------------------------------
# Statistics
# ---------------------------------------------------------------------------

def robust_sigma(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) == 0:
        return np.nan
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def _ivar_mean(df, keys):
    """Inverse-variance mean flux per group: DataFrame with F, S, n (+ keys)."""
    w = 1.0 / df['flux_err'] ** 2
    tmp = df[keys].copy()
    tmp['w'] = w
    tmp['wf'] = w * df['flux']
    g = tmp.groupby(keys, sort=False)
    out = g.agg(sw=('w', 'sum'), swf=('wf', 'sum'), n=('w', 'size'))
    out['F'] = out['swf'] / out['sw']
    out['S'] = 1.0 / np.sqrt(out['sw'])
    return out[['F', 'S', 'n']]


_OFFSET_COLS = ('roman_source_id', 'filter', 'visit_id', 'exp_label', 'exposure', 'epoch_key',
                'epoch', 'mjd', 'sca', 'kind', 'x_det', 'y_det', 'flux', 'flux_err', 'mag',
                'mag_err')


def visit_offsets(df):
    """Per detection: offset from the star's mean over its back-to-back visit.

    Groups are (star, filter, visit_id). For a detection i of a group with
    mean F (error S, F includes f_i), f_i - F has variance sigma_i^2 - S^2, so
    pull = (f_i - F) / sqrt(sigma_i^2 - S^2) has unit scatter when the errors
    are right, and dmag1 = dmag * sigma_i / sqrt(sigma_i^2 - S^2) is the
    offset scaled to the scatter of one detection. Returns the detections of
    groups with n >= 2, with columns dmag, dmag1, pull, exp_err (expected
    scatter of one detection in mag), mean_mag, mean_mag_err, n_visit.
    """
    keys = ['roman_source_id', 'filter', 'visit_id']
    m = _ivar_mean(df, keys)
    # Only the columns the statistics and plots use: a crowded program (1008,
    # 1.8M detections) ran out of memory copying the whole table three times.
    cols = [c for c in df.columns if c in _OFFSET_COLS]
    d = df[cols].join(m, on=keys)
    d = d[d['n'] >= 2]
    var = d['flux_err'] ** 2 - d['S'] ** 2
    ok = (var > 0) & (d['F'] > 0)
    d = d[ok]
    var = var[ok]
    d['dmag'] = -2.5 * np.log10(d['flux'] / d['F'])
    d['pull'] = (d['flux'] - d['F']) / np.sqrt(var)
    scale = d['flux_err'] / np.sqrt(var)
    d['dmag1'] = d['dmag'] * scale
    d['exp_err'] = SIGMA_TO_MAGERR * d['flux_err'] / d['F']
    d['mean_mag'] = AB_UJY_ZP - 2.5 * np.log10(d['F'])
    d['mean_mag_err'] = SIGMA_TO_MAGERR * d['S'] / d['F']
    d['n_visit'] = d['n']
    return d.drop(columns=['F', 'S', 'n']).reset_index(drop=True)


def _repeat_stats(d, floor_err, faint_err, zp_err):
    hi = d['mean_mag_err'] < floor_err
    faint = (d['mean_mag_err'] >= faint_err[0]) & (d['mean_mag_err'] < faint_err[1])
    zp = d[d['mean_mag_err'] < zp_err].groupby('exp_label')['dmag'].median()
    return {'n_stars': d.groupby(['roman_source_id', 'visit_id']).ngroups,
            'n_det': len(d),
            'n_floor': int(hi.sum()),
            'floor_mmag': 1000 * robust_sigma(d.loc[hi, 'dmag1']),
            'floor_expected_mmag': 1000 * float(np.median(d.loc[hi, 'exp_err']))
            if hi.any() else np.nan,
            'pull_sigma_faint': robust_sigma(d.loc[faint, 'pull']),
            'zp_rms_mmag': 1000 * float(np.std(zp)) if len(zp) > 1 else np.nan,
            'zp_max_abs_mmag': 1000 * float(np.max(np.abs(zp))) if len(zp) else np.nan}


def repeatability(df, *, floor_err=0.01, faint_err=(0.02, 0.2), zp_err=0.02, bin_mag=0.5,
                  min_n=20):
    """Short-term (back-to-back) repeatability.

    Returns a dict of DataFrames:
      offsets    per detection (visit_offsets)
      filters    per filter: n_stars, floor_mmag (robust scatter of one detection
                 for stars with visit-mean mag_err < floor_err), its expected
                 value from the errors, pull_sigma_faint (faint_err range; 1 =
                 errors right), zp_rms_mmag (scatter of the exposure zeropoints
                 about their visits, from stars with mag_err < zp_err)
      visits     the same per filter and visit (one row per epoch)
      mag        per filter and mean-magnitude bin: observed and expected scatter
                 of one detection, bias (median offset)
      exposures  per exposure: zeropoint offset vs its visit (median dmag of its
                 stars with mag_err < zp_err) and robust scatter
    """
    import pandas as pd
    d = visit_offsets(df)
    rows, vrows, mrows = [], [], []
    for f, df_f in d.groupby('filter', sort=False):
        rows.append({'filter': f, 'n_visits': df_f['visit_id'].nunique(),
                     **_repeat_stats(df_f, floor_err, faint_err, zp_err)})
        for (ek, ep, v), dv in df_f.groupby(['epoch_key', 'epoch', 'visit_id']):
            vrows.append({'filter': f, 'epoch': ep, 'epoch_key': ek, 'visit_id': v,
                          'mjd': dv['mjd'].median(), 'n_exposures': dv['exp_label'].nunique(),
                          **_repeat_stats(dv, floor_err, faint_err, zp_err)})
        lo, hi = np.nanpercentile(df_f['mean_mag'], [0.5, 99.5])
        edges = np.arange(np.floor(lo / bin_mag) * bin_mag, hi + bin_mag, bin_mag)
        idx = np.digitize(df_f['mean_mag'], edges) - 1
        for i in range(len(edges) - 1):
            b = df_f[idx == i]
            if len(b) < min_n:
                continue
            mrows.append({'filter': f, 'mag_lo': edges[i], 'mag_hi': edges[i + 1],
                          'mag': 0.5 * (edges[i] + edges[i + 1]), 'n_det': len(b),
                          'sigma_obs_mmag': 1000 * robust_sigma(b['dmag1']),
                          'sigma_exp_mmag': 1000 * float(np.median(b['exp_err'])),
                          'bias_mmag': 1000 * float(np.median(b['dmag'])),
                          'pull_sigma': robust_sigma(b['pull'])})
    good = d[d['mean_mag_err'] < zp_err]
    ex = good.groupby(['filter', 'epoch_key', 'epoch', 'visit_id', 'exposure', 'exp_label']) \
        .agg(n_stars=('dmag', 'size'), mjd=('mjd', 'median'),
             zp_offset_mmag=('dmag', lambda v: 1000 * float(np.median(v))),
             sigma_mmag=('dmag1', lambda v: 1000 * robust_sigma(v))).reset_index()
    order = {f: i for i, f in enumerate(filter_order(d['filter'].unique()))}
    srt = lambda t, cols: t.sort_values(cols, key=lambda c: c.map(order) if c.name == 'filter'
                                        else c).reset_index(drop=True)   # noqa: E731
    return {'offsets': d,
            'filters': srt(pd.DataFrame(rows), ['filter']) if rows else pd.DataFrame(rows),
            'visits': srt(pd.DataFrame(vrows), ['filter', 'epoch_key']) if vrows
            else pd.DataFrame(vrows),
            'mag': srt(pd.DataFrame(mrows), ['filter', 'mag']) if mrows else pd.DataFrame(
                columns=['filter', 'mag_lo', 'mag_hi', 'mag', 'n_det', 'sigma_obs_mmag',
                         'sigma_exp_mmag', 'bias_mmag', 'pull_sigma']),
            'exposures': srt(ex, ['filter', 'epoch_key', 'exposure'])}


def outlier_exposures(exposures, max_offset_mmag):
    """exp_labels whose zeropoint is off its visit by more than max_offset_mmag.

    Iterative per visit: drop the worst exposure, re-reference the others to
    the mean of those left, repeat while one is still off and more than two
    remain. One bad exposure in four drags the visit mean, so a single pass
    would also flag the good ones.
    """
    bad = []
    for _, g in exposures.groupby(['filter', 'visit_id']):
        off = dict(zip(g['exp_label'], g['zp_offset_mmag']))
        while len(off) > 2:
            mean = np.mean(list(off.values()))
            worst = max(off, key=lambda k: abs(off[k] - mean))
            if abs(off[worst] - mean) <= max_offset_mmag:
                break
            bad.append(worst)
            del off[worst]
    return bad


_VISIT_RE = re.compile(r'^\d{19}$')


def drop_spec_mask(df, spec):
    """Rows of df matched by one drop spec:

      N                exposure N of every visit (e.g. 1)
      FILTER:N         exposure N of that filter's visits (e.g. F062:1)
      FILTER:N:EPOCH   only in that epoch (e.g. 'F062:1:EP3 P2')
      VISIT_ID         every exposure of that visit (19 digits)
      EXP_LABEL        that exposure (e.g. 0104303001001001001_0001_f062)
      'EP4 O1'         a roman-catalog visit spec (EP/P/S/O/V numbers, filters;
                       roman_catalog.parse_visit_spec), e.g. the single F062
                       exposure that opens each EP4 pass
    """
    s = str(spec).strip()
    if _LABEL_RE.match(s.lower()):
        return (df['exp_label'] == s.lower()).to_numpy()
    if _VISIT_RE.match(s):
        return (df['visit_id'] == s).to_numpy()
    if ':' not in s and not s.isdigit():
        import roman_catalog
        try:
            vs = roman_catalog.parse_visit_spec(s)
        except ValueError as err:
            raise SystemExit(f'[roman_trend] bad exposure spec {spec!r}: {err}') from None
        labels = df['exp_label'].unique()
        hit = {lab for lab in labels if roman_catalog.visit_spec_match(vs, lab)}
        return df['exp_label'].isin(hit).to_numpy()
    parts = [p.strip() for p in s.split(':', 2)]
    try:
        if len(parts) == 1:
            return (df['exposure'] == int(parts[0])).to_numpy()
        m = (df['filter'] == parts[0].lower()) & (df['exposure'] == int(parts[1]))
    except ValueError:
        raise SystemExit(f'[roman_trend] bad exposure spec {spec!r}: use N, FILTER:N, '
                         f'FILTER:N:EPOCH, a visit_id or an exp_label') from None
    if len(parts) == 3:
        # 'EP3' = every EP3 pass ('EP3 P1', ...), 'EP3 P2' = that pass only
        ep = df['epoch'].astype(str)
        m &= (ep == parts[2]) | ep.str.startswith(parts[2] + ' ')
    return m.to_numpy()


def read_drop_list(path):
    """Drop specs from a text file: one per line (or comma-separated), # comments."""
    specs = []
    with open(path) as fh:
        for line in fh:
            line = line.split('#', 1)[0].strip()
            specs += [s.strip() for s in line.split(',') if s.strip()]
    return specs


def drop_exposures(df, *, specs=None, labels=None, numbers=None, quiet=False):
    """df without the exposures matched by `specs` (see drop_spec_mask: 1,
    'F062:1', an exp_label, ...) or listed in `labels` (exp_label).
    `numbers` is the older name of `specs`."""
    keep = np.ones(len(df), bool)
    for s in list(specs or []) + list(numbers or []):
        m = drop_spec_mask(df, s)
        if not m.any() and not quiet:
            _log(f'exposure spec {s!r} matches no detection')
        keep &= ~m
    if labels:
        keep &= ~df['exp_label'].isin(list(labels)).to_numpy()
    if not quiet and not keep.all():
        gone = sorted(df.loc[~keep, 'exp_label'].unique())
        _log(f'dropped {len(gone)} exposure(s): {", ".join(gone)}')
    return df[keep].reset_index(drop=True)


def epoch_fluxes(df):
    """Per star, filter, epoch and SCA: mean flux over the epoch's back-to-back
    detections (F, S, n), its mean detector position (x_det, y_det) and time."""
    keys = ['roman_source_id', 'filter', 'epoch_key', 'epoch', 'sca']
    m = _ivar_mean(df, keys)
    pos = df.groupby(keys, sort=False).agg(x_det=('x_det', 'median'), y_det=('y_det', 'median'),
                                           mjd=('mjd', 'median'))
    return m.join(pos).reset_index()


def changes_vs_reference(ef, *, ref_epoch=None, max_err=0.02):
    """Each star's change per epoch relative to the reference epoch.

    ref_epoch: an epoch label, 'first' / None (the first epoch of each filter)
    or 'mean' (the star's inverse-variance mean over all epochs). Only stars
    with mag error < max_err in both the epoch and the reference count.
    Returns the rows of `ef` with dmag (epoch - reference, mag; negative =
    brighter), dmag_err, pct (flux change in %, positive = brighter) and
    ref_epoch.
    """
    ef = ef[SIGMA_TO_MAGERR * ef['S'] / ef['F'] < max_err].copy()
    skeys = ['roman_source_id', 'filter', 'sca']
    if ref_epoch == 'mean':
        w = 1.0 / ef['S'] ** 2
        tmp = ef[skeys].assign(w=w, wf=w * ef['F'])
        r = tmp.groupby(skeys).agg(sw=('w', 'sum'), swf=('wf', 'sum'))
        ref = (r['swf'] / r['sw']).rename('F_ref').to_frame()
        ref['S_ref'] = 0.0      # the mean includes the epoch itself
        ref['ref_epoch'] = 'mean'
        out = ef.join(ref, on=skeys)
    else:
        if ref_epoch in (None, 'first'):
            first = ef.groupby('filter')['epoch_key'].min()
            r = ef[ef['epoch_key'] == ef['filter'].map(first)]
        else:
            r = ef[ef['epoch'] == ref_epoch]
            if r.empty:
                raise SystemExit(f'[roman_trend] reference epoch {ref_epoch!r} not found; '
                                 f'epochs: {", ".join(ef["epoch"].unique())}')
        ref = r.set_index(skeys)[['F', 'S', 'epoch']].rename(
            columns={'F': 'F_ref', 'S': 'S_ref', 'epoch': 'ref_epoch'})
        out = ef.join(ref, on=skeys, how='inner')
    out['dmag'] = -2.5 * np.log10(out['F'] / out['F_ref'])
    out['dmag_err'] = SIGMA_TO_MAGERR * np.sqrt((out['S'] / out['F']) ** 2
                                                + (out['S_ref'] / out['F_ref']) ** 2)
    out['pct'] = 100.0 * (out['F'] / out['F_ref'] - 1.0)
    return out.reset_index(drop=True)


# ---------------------------------------------------------------------------
# Segments: runs of epochs at one pointing and roll, stitched together
# ---------------------------------------------------------------------------
#
# A star's change is measured on the SCA it fell on in the reference epoch.
# After a roll (PA) change the field turns on the focal plane, so a star
# lands on another SCA or another part of the same one, and the per-star
# reference no longer measures the detector. Each run of epochs at one
# pointing and roll (a segment) is therefore trended against its own first
# epoch, then tied to the previous segment at a link epoch taken to have the
# same throughput (on 1043, EP4 pass 2 at the new roll was taken right after
# pass 1 at the old one, so they see the same ice): per filter and region
# (field, SCA, cell, colour group), the segment's changes are shifted by the
# region's stitched change at the link epoch, whose error adds in quadrature.

def exposure_pointings(det_path, exp_path=None, labels=None):
    """Per exposure: pa_v3_deg, v1_ra_deg, v1_dec_deg. From roman-catalog's
    exposures table when it has them, else from roman-phot's
    {exp_label}_metadata.csv next to the catalog (pa_v3_deg, ra_deg, dec_deg)."""
    import pandas as pd
    cols = ['pa_v3_deg', 'v1_ra_deg', 'v1_dec_deg']
    t = pd.DataFrame(columns=['exp_label'] + cols)
    if exp_path:
        t = _read_table(exp_path, ['exp_label'] + cols)
        for c in cols:
            if c not in t:
                t[c] = np.nan
    t = t.drop_duplicates('exp_label').set_index('exp_label')
    labels = list(labels) if labels is not None else list(t.index)
    t = t.reindex(labels)
    missing = t.index[t['pa_v3_deg'].isna()]
    if len(missing):
        prog = os.path.dirname(table_layout(det_path)[2])
        for lab in missing:
            p = os.path.join(prog, 'exposures', lab, f'{lab}_metadata.csv')
            if os.path.exists(p):
                m = pd.read_csv(p, usecols=lambda c: c in ('pa_v3_deg', 'ra_deg', 'dec_deg'))
                if len(m):
                    t.loc[lab, cols] = [m.get(k, pd.Series([np.nan])).iloc[0]
                                        for k in ('pa_v3_deg', 'ra_deg', 'dec_deg')]
    return t.astype(float).rename_axis('exp_label').reset_index()


def roll_offsets(pa_v3, v1_ra, v1_dec):
    """Roll of each pointing relative to the first one with a PA_V3 (deg): the
    PA_V3 difference minus meridian convergence (dRA sin Dec, as roman_stack's
    pointing_offset). Large dithers change PA_V3 without a roll change: 0.8 deg
    for 1008's 0.9 deg steps in RA at Dec -69. NaN where PA is unknown; where
    V1 is unknown the plain PA difference."""
    pa = np.asarray(pa_v3, float)
    ra = np.asarray(v1_ra, float)
    dec = np.asarray(v1_dec, float)
    ok = np.isfinite(pa)
    if not ok.any():
        return np.full(len(pa), np.nan)
    i0 = int(np.argmax(ok))
    dpa = (pa - pa[i0] + 180.0) % 360.0 - 180.0
    dra = (ra - ra[i0] + 180.0) % 360.0 - 180.0
    conv = dra * np.sin(np.radians((dec + dec[i0]) / 2.0))
    return dpa - np.where(np.isfinite(conv), conv, 0.0)


def _parse_segment_starts(spec):
    """'EP4 P2' or 'EP4 P2=EP4 P1,EP5 P1' -> [(start epoch, link epoch or None)]."""
    out = []
    for part in str(spec).split(','):
        part = part.strip()
        if not part:
            continue
        start, _, link = part.partition('=')
        out.append((start.strip(), link.strip() or None))
    return out


def find_segments(df, pointings=None, *, spec='auto', pa_tol=0.1, pointing_tol=10.0,
                  quiet=False):
    """Epoch table with the pointing and segment of each epoch.

    spec: 'auto' (a new segment where an epoch's median PA_V3 differs from the
    segment's first epoch by more than pa_tol degrees, or its V1 pointing by
    more than pointing_tol arcsec), 'none' (one segment), or a comma list of
    epochs that start a new segment, each optionally '=LINK' (the epoch it is
    tied to; default the last epoch before it).
    Returns a DataFrame per epoch: epoch_key, epoch, mjd, pa_v3_deg, v1_ra_deg,
    v1_dec_deg, pa_range_deg, segment (1, 2, ...), link (explicit link epoch or
    None).
    """
    import pandas as pd
    ex = df.groupby(['epoch_key', 'epoch', 'exp_label'], sort=False)['mjd'].median() \
        .reset_index()
    if pointings is not None and len(pointings):
        ex = ex.merge(pointings, on='exp_label', how='left')
    for c in ('pa_v3_deg', 'v1_ra_deg', 'v1_dec_deg'):
        if c not in ex:
            ex[c] = np.nan
    # Median PA as an angle (no wrap at 0/360: offsets from the first exposure).
    pa0 = ex['pa_v3_deg'].dropna().iloc[0] if ex['pa_v3_deg'].notna().any() else 0.0
    ex['dpa'] = (ex['pa_v3_deg'] - pa0 + 180.0) % 360.0 - 180.0
    # Roll = PA minus meridian convergence: large dithers (1008) move PA_V3
    # without rolling. Segments and the mixed-roll warning follow the roll.
    ex['droll'] = roll_offsets(ex['pa_v3_deg'], ex['v1_ra_deg'], ex['v1_dec_deg'])
    g = ex.groupby(['epoch_key', 'epoch'])
    ep = g.agg(mjd=('mjd', 'median'), dpa=('dpa', 'median'), droll=('droll', 'median'),
               dpa_min=('droll', 'min'), dpa_max=('droll', 'max'),
               v1_ra_deg=('v1_ra_deg', 'median'), v1_dec_deg=('v1_dec_deg', 'median'),
               n_exposures=('exp_label', 'size')).reset_index().sort_values('epoch_key')
    ep['pa_v3_deg'] = (ep['dpa'] + pa0) % 360.0
    ep['pa_range_deg'] = ep['dpa_max'] - ep['dpa_min']
    ep = ep.drop(columns=['dpa_min', 'dpa_max']).reset_index(drop=True)
    seg = np.ones(len(ep), int)
    link = [None] * len(ep)
    spec = (spec or 'auto').strip()
    if spec.lower() == 'auto':
        mixed = ep[ep['pa_range_deg'] > pa_tol]
        if len(mixed) and not quiet:
            _log(f'WARNING epoch(s) {", ".join(mixed["epoch"])} mix rolls (PA_V3 range up to '
                 f'{mixed["pa_range_deg"].max():.2f} deg): use --epoch-by pass or visit so one '
                 f'epoch has one roll')
        s, first = 1, 0
        for i in range(1, len(ep)):
            dpa = abs(ep['droll'].iloc[i] - ep['droll'].iloc[first])
            ra0, de0 = ep['v1_ra_deg'].iloc[first], ep['v1_dec_deg'].iloc[first]
            ra1, de1 = ep['v1_ra_deg'].iloc[i], ep['v1_dec_deg'].iloc[i]
            sep = 3600.0 * np.hypot((ra1 - ra0) * np.cos(np.radians(de0)), de1 - de0)
            if (np.isfinite(dpa) and dpa > pa_tol) or (np.isfinite(sep) and sep > pointing_tol):
                s, first = s + 1, i
            seg[i] = s
    elif spec.lower() != 'none':
        starts = _parse_segment_starts(spec)
        known = set(ep['epoch'])
        for start, lk in starts:
            for e in (start, lk):
                if e is not None and e not in known:
                    raise SystemExit(f'[roman_trend] --segments: epoch {e!r} not found; '
                                     f'epochs: {", ".join(ep["epoch"])}')
        begin = {start: lk for start, lk in starts}
        key = dict(zip(ep['epoch'], ep['epoch_key']))
        for start, lk in starts:
            if lk is not None and key[lk] >= key[start]:
                raise SystemExit(f'[roman_trend] --segments {start}={lk}: the link epoch must '
                                 f'come before the segment it is tied to')
        s = 1
        for i in range(len(ep)):
            if i and ep['epoch'].iloc[i] in begin:
                s += 1
                link[i] = begin[ep['epoch'].iloc[i]]
            seg[i] = s
    ep['segment'] = seg
    ep['link'] = link
    return ep[['epoch_key', 'epoch', 'mjd', 'n_exposures', 'pa_v3_deg', 'pa_range_deg',
               'v1_ra_deg', 'v1_dec_deg', 'segment', 'link']]


def segment_links(ef, segments, ref_epoch=None):
    """Per filter and segment: the segment's reference epoch (its first epoch
    with that filter; segment 1: ref_epoch or the first) and the link epoch it
    is tied to (the explicit link, else the filter's last epoch before the
    segment). DataFrame: filter, segment, seg_ref_epoch, link_epoch, ref_epoch
    (segment 1's reference: what every stitched change is relative to),
    link_gap_days (time from the link to the segment's reference; the stitch
    assumes nothing changed in between, so it warns above 1 day)."""
    import pandas as pd
    seg_of = dict(zip(segments['epoch'], segments['segment']))
    key_of = dict(zip(segments['epoch'], segments['epoch_key']))
    mjd_of = dict(zip(segments['epoch'], segments['mjd']))
    expl = {s: lk for s, lk in zip(segments['segment'], segments['link'])
            if isinstance(lk, str) and lk}
    rows = []
    for f, g in ef.groupby('filter'):
        eps = sorted(g['epoch'].unique(), key=key_of.get)
        by_seg = {}
        for e in eps:
            by_seg.setdefault(seg_of[e], []).append(e)
        if ref_epoch in (None, 'first'):
            ref = by_seg[min(by_seg)][0]
        else:
            ref = ref_epoch
            if ref in seg_of and seg_of[ref] != min(by_seg):
                raise SystemExit(f'[roman_trend] --ref-epoch {ref!r} is in segment '
                                 f'{seg_of[ref]}; with several segments it must be in the '
                                 f'first one')
        for s in sorted(by_seg):
            first = by_seg[s][0]
            if s == min(by_seg):
                rows.append({'filter': f, 'segment': s, 'seg_ref_epoch': ref,
                             'link_epoch': None, 'ref_epoch': ref})
                continue
            lk = expl.get(s)
            if lk is None or lk not in eps:
                before = [e for e in eps if key_of[e] < key_of[first]]
                lk = before[-1] if before else None
            gap = mjd_of.get(first, np.nan) - mjd_of.get(lk, np.nan)
            if np.isfinite(gap) and gap > 1.0:
                _log(f'WARNING {f.upper()} segment {s} starts at {first} but is tied to {lk}, '
                     f'{gap:.1f} days earlier: anything that changed in between goes into '
                     f'the stitch')
            rows.append({'filter': f, 'segment': s, 'seg_ref_epoch': first,
                         'link_epoch': lk, 'ref_epoch': ref, 'link_gap_days': gap})
    return pd.DataFrame(rows, columns=['filter', 'segment', 'seg_ref_epoch', 'link_epoch',
                                       'ref_epoch', 'link_gap_days'])


def segment_changes(ef, segments, links, *, max_err=0.02):
    """changes_vs_reference() run per segment, each against its own reference
    epoch (links.seg_ref_epoch, per filter). The rows carry `segment`, and
    ref_epoch = the segment's reference (stitch_trend puts back the first one)."""
    import pandas as pd
    seg_of = dict(zip(segments['epoch'], segments['segment']))
    ef = ef.assign(segment=ef['epoch'].map(seg_of))
    parts = []
    for (f, s), lk in links.groupby(['filter', 'segment']):
        e = ef[(ef['filter'] == f) & (ef['segment'] == s)]
        if e.empty:
            continue
        parts.append(changes_vs_reference(e, ref_epoch=lk['seg_ref_epoch'].iloc[0],
                                          max_err=max_err))
    if not parts:
        return changes_vs_reference(ef, max_err=max_err)
    return pd.concat(parts, ignore_index=True)


def changes_by_segment(ef, segments, *, ref_epoch=None, max_err=0.02):
    """(ch, links): each star's change per epoch, per segment against the
    segment's own reference when `segments` (find_segments) has more than one,
    with the links stitch_trend / stitch_star_changes need; else
    changes_vs_reference() and links None (stitching is then a no-op)."""
    if segments is None or segments['segment'].nunique() < 2:
        return changes_vs_reference(ef, ref_epoch=ref_epoch, max_err=max_err), None
    if ref_epoch == 'mean':
        raise SystemExit('[roman_trend] --ref-epoch mean does not work with several segments '
                         '(use --segments none, or a reference epoch)')
    links = segment_links(ef, segments, ref_epoch)
    return segment_changes(ef, segments, links, max_err=max_err), links


def _pct_from_mmag(t):
    t['pct'] = 100.0 * (10 ** (-0.4 * t['dmag_mmag'] / 1000.0) - 1.0)
    t['pct_err'] = 100.0 * 0.4 * np.log(10) * t['dmag_err_mmag'] / 1000.0
    return t


def stitch_trend(tr, links, quiet=False, keep_seg_ref=False):
    """Tie each later segment's trend rows (ref_epoch = the segment's own
    reference) to the stitched trend of the same filter and region at the link
    epoch: dmag_mmag += the link's dmag_mmag, dmag_err_mmag ⊕= its error.
    Region = every column of `tr` that is not an epoch / statistics column
    (sca, cell_x, cell_y, colour group, region). Rows whose region has no
    trend point at the link epoch are dropped. Adds segment, seg_ref_epoch,
    link_epoch, link_mmag, link_err_mmag, seg_start_mjd; ref_epoch becomes
    segment 1's. A later segment's own reference epoch is left out
    (keep_seg_ref=False; without_seg_refs() does the same): stitched, it only
    repeats the link epoch's value, and a fit over time would count that point
    twice. It is still used as a link, so a segment of a single epoch (the
    roll changed again right after) passes the stitch on."""
    import pandas as pd
    if links is None or tr.empty or links['segment'].nunique() < 2:
        return tr
    stat = {'epoch', 'epoch_key', 'ref_epoch', 'mjd', 'n_stars', 'dmag_mmag', 'dmag_err_mmag',
            'star_err_mmag', 'zp_err_mmag', 'scatter_mmag', 'pct', 'pct_err', 'color_label'}
    keys = [c for c in tr.columns if c not in stat]
    region = [k for k in keys if k != 'filter']
    t = tr.copy()
    t['segment'] = 0
    t['seg_ref_epoch'] = t['ref_epoch']
    t['link_epoch'] = None
    t['link_mmag'] = 0.0
    t['link_err_mmag'] = 0.0
    t['seg_start_mjd'] = np.nan
    for _, lk in links.iterrows():
        m = (t['filter'] == lk['filter']) & (t['seg_ref_epoch'] == lk['seg_ref_epoch']) \
            & (t['segment'] == 0)
        t.loc[m, 'segment'] = lk['segment']
        t.loc[m, 'ref_epoch'] = lk['ref_epoch']
    out = []        # every stitched row, the segments' own reference epochs included
    n_drop = 0
    for _, lk in links.sort_values('segment').iterrows():
        rows = t[(t['filter'] == lk['filter']) & (t['segment'] == lk['segment'])]
        if rows.empty:
            continue
        if pd.isna(lk['link_epoch']):           # the filter's first segment
            out.append(rows)
            continue
        done = pd.concat(out, ignore_index=True) if out else t.iloc[:0]
        at = done[(done['filter'] == lk['filter']) & (done['epoch'] == lk['link_epoch'])]
        at = at.set_index(region)[['dmag_mmag', 'dmag_err_mmag']] \
            .rename(columns={'dmag_mmag': '_l', 'dmag_err_mmag': '_le'})
        if at.empty:
            n_drop += len(rows)
            continue
        r = rows.join(at, on=region, how='inner')
        n_drop += len(rows) - len(r)
        r['link_epoch'] = lk['link_epoch']
        r['link_mmag'] = r['_l']
        r['link_err_mmag'] = r['_le']
        r['dmag_mmag'] = r['dmag_mmag'] + r['_l']
        r['dmag_err_mmag'] = np.hypot(r['dmag_err_mmag'], r['_le'])
        at_ref = r['epoch'] == lk['seg_ref_epoch']
        r['seg_start_mjd'] = r.loc[at_ref, 'mjd'].median() if at_ref.any() else np.nan
        out.append(_pct_from_mmag(r.drop(columns=['_l', '_le'])))
    if n_drop and not quiet:
        _log(f'stitching: {n_drop} trend point(s) dropped (their filter/region has no '
             f'point at the link epoch)')
    t = pd.concat(out, ignore_index=True)
    if not keep_seg_ref:
        t = without_seg_refs(t)
    order = {f: i for i, f in enumerate(filter_order(t['filter'].unique()))}
    t = t.sort_values(['filter'] + region + ['epoch_key'],
                      key=lambda c: c.map(order) if c.name == 'filter' else c)
    return t.reset_index(drop=True)


def without_seg_refs(t):
    """A stitched table without each later segment's own reference epoch (it
    only repeats the link epoch)."""
    if 'segment' not in t or 'seg_ref_epoch' not in t:
        return t
    rep = (t['segment'] > 1) & (t['epoch'] == t['seg_ref_epoch'])
    return t[~rep].reset_index(drop=True)


def stitch_star_changes(ch, links, tables):
    """Per-star changes of later segments shifted onto the stitched scale: each
    star gets the link offset of the first table in `tables` (stitched trend
    tables) that has a row for its filter, link epoch and region (the columns
    that table and `ch` share, e.g. sca + color_group, then sca). Stars
    without one are dropped, and so is each later segment's own reference
    epoch (it only repeats the link). For the colour diagnostics, which work
    on stars."""
    import pandas as pd
    if links is None or links['segment'].nunique() < 2 or 'segment' not in ch:
        return ch
    out = []
    for _, lk in links.iterrows():
        rows = ch[(ch['filter'] == lk['filter']) & (ch['segment'] == lk['segment'])].copy()
        if rows.empty:
            continue
        if pd.isna(lk['link_epoch']):           # the filter's first segment
            out.append(rows)
            continue
        rows['_l'] = np.nan
        for t in tables:
            if t is None or t.empty:
                continue
            reg = [c for c in ('sca', 'color_group') if c in t and c in rows]
            at = t[(t['filter'] == lk['filter']) & (t['epoch'] == lk['link_epoch'])
                   & (t['cell_x'] < 0) & (t['sca'] > 0)]
            if at.empty:
                continue
            v = rows.join(at.set_index(reg)['dmag_mmag'].rename('_v'), on=reg)['_v']
            rows['_l'] = rows['_l'].fillna(v)
        rows = rows[rows['_l'].notna() & (rows['epoch'] != lk['seg_ref_epoch'])]
        rows['dmag'] = rows['dmag'] + rows['_l'] / 1000.0
        rows['pct'] = 100.0 * (10 ** (-0.4 * rows['dmag']) - 1.0)
        rows['ref_epoch'] = lk['ref_epoch']
        out.append(rows.drop(columns='_l'))
    return pd.concat(out, ignore_index=True) if out else ch.iloc[:0]


def chain_star_changes(ch, links, quiet=False, keep_seg_ref=False):
    """--stitch stars: each star carried through the links on its own.

    In a later segment a star's change is its change since the segment's
    reference epoch (same pixels) plus its own stitched change at the link
    epoch (the old pixels, back to segment 1's reference), so the stitch uses
    only the stars seen on both sides of the link and never compares one star
    at two detector positions (flat field). Stars without a measurement at
    the link (left the field, or too faint there) drop out of the later
    segment; with several links a star needs all of them. Adds link_dmag /
    link_dmag_err (mag, the star's offset), link_sca (its SCA at the link) and
    same_sca (on the same SCA at every link so far: per-SCA trends use only
    those). ref_epoch becomes segment 1's; seg_ref_epoch = the segment's own
    reference, link_epoch its link. A later segment's own reference epoch is
    left out (keep_seg_ref=False: it repeats the link) but still passed on, so
    a one-epoch segment does not break the chain."""
    import pandas as pd
    if links is None or links['segment'].nunique() < 2 or 'segment' not in ch:
        return ch
    full, out = [], []
    n_lost = {}
    for _, lk in links.sort_values('segment').iterrows():
        rows = ch[(ch['filter'] == lk['filter']) & (ch['segment'] == lk['segment'])].copy()
        if rows.empty:
            continue
        rows['seg_ref_epoch'] = lk['seg_ref_epoch']
        if pd.isna(lk['link_epoch']):           # the filter's first segment
            rows['link_epoch'] = None
            rows['link_dmag'] = 0.0
            rows['link_dmag_err'] = 0.0
            rows['link_sca'] = rows['sca']
            rows['same_sca'] = True
            full.append(rows)
            out.append(rows)
            continue
        done = pd.concat(full, ignore_index=True)
        at = done[(done['filter'] == lk['filter']) & (done['epoch'] == lk['link_epoch'])]
        # One value per star at the link: its best-measured SCA (a star sits
        # on one SCA per epoch; the dither moves it by a pixel or so).
        at = at.sort_values('dmag_err').drop_duplicates('roman_source_id') \
            .set_index('roman_source_id')
        at = pd.DataFrame({'_l': at['dmag'], '_le': at['dmag_err'], '_ls': at['sca'],
                           '_same': at['same_sca']})
        n0 = rows['roman_source_id'].nunique()
        r = rows.join(at, on='roman_source_id', how='inner')
        n_lost[(lk['filter'], lk['segment'])] = (n0 - r['roman_source_id'].nunique(), n0)
        r['link_epoch'] = lk['link_epoch']
        r['link_dmag'] = r['_l']
        r['link_dmag_err'] = r['_le']
        r['link_sca'] = r['_ls'].astype(int)
        r['same_sca'] = r['_same'].astype(bool) & (r['_ls'] == r['sca'])
        r['dmag'] = r['dmag'] + r['_l']
        r['dmag_err'] = np.hypot(r['dmag_err'], r['_le'])
        r['pct'] = 100.0 * (10 ** (-0.4 * r['dmag']) - 1.0)
        r['ref_epoch'] = lk['ref_epoch']
        r = r.drop(columns=['_l', '_le', '_ls', '_same'])
        full.append(r)
        out.append(r if keep_seg_ref else r[r['epoch'] != lk['seg_ref_epoch']])
    if not quiet:
        for (f, sg), (lost, n0) in n_lost.items():
            _log(f'--stitch stars: {f.upper()} segment {sg}: {n0 - lost} of {n0} stars seen '
                 f'at the link epoch carried on')
    return pd.concat(out, ignore_index=True) if out else ch.iloc[:0]


def star_trend(chs, links, *, zp_errors=None, min_n=10, by=None):
    """Whole-field (sca 0) and per-SCA trend of chain_star_changes() rows, in
    stitch_trend()'s layout. Per SCA, a later segment uses only the stars that
    stayed on that SCA through every link (same_sca); the whole field uses
    every carried star. Errors: the stars' scatter (it holds every epoch of
    each star's chain) ⊕ the zeropoint errors of the epoch, the segment's
    reference and, per link, the link epoch and the reference it was measured
    against. link_mmag = median offset of the stars in the point."""
    import pandas as pd
    by = list(by or [])
    if chs.empty:
        return trend(chs, min_n=min_n, by=by)
    later = chs['segment'] > 1 if 'segment' in chs else pd.Series(False, index=chs.index)
    # Trended against each segment's own reference, so that trend() takes the
    # zeropoint errors of the epoch and that reference.
    tmp = chs.assign(ref_epoch=chs['seg_ref_epoch']) if 'seg_ref_epoch' in chs else chs
    whole = trend(tmp, min_n=min_n, zp_errors=zp_errors, by=by)
    whole = whole[whole['sca'] == 0]
    per = trend(tmp[~later | tmp['same_sca'].astype(bool)], min_n=min_n,
                zp_errors=zp_errors, by=by)
    per = per[per['sca'] > 0]
    t = pd.concat([whole, per], ignore_index=True)
    if links is None or links['segment'].nunique() < 2:
        return t
    zp = {}
    if zp_errors is not None and len(zp_errors):
        zp = {(f, e): v for f, e, v in zip(zp_errors['filter'], zp_errors['epoch'],
                                           zp_errors['zp_err_mmag']) if np.isfinite(v)}
    # Per filter and segment: the segment, its link, and the zeropoint error the
    # chain of links adds (each link: link epoch vs the reference it was
    # measured against; nothing when the link is that reference itself).
    info, chain = {}, {}
    for _, lk in links.sort_values('segment').iterrows():
        f, sg = lk['filter'], lk['segment']
        if pd.isna(lk['link_epoch']):
            chain[(f, sg)] = 0.0
            info[(f, lk['seg_ref_epoch'])] = (sg, lk)
            continue
        prev = links[(links['filter'] == f) & (links['segment'] < sg)]
        own = None
        for _, p in prev.sort_values('segment').iterrows():
            if lk['link_epoch'] in set(chs.loc[(chs['filter'] == f)
                                               & (chs['segment'] == p['segment']), 'epoch']) \
                    or lk['link_epoch'] == p['seg_ref_epoch']:
                own = p
        z = chain.get((f, own['segment']), 0.0) if own is not None else 0.0
        if own is not None and lk['link_epoch'] != own['seg_ref_epoch']:
            z = np.sqrt(z ** 2 + zp.get((f, lk['link_epoch']), 0.0) ** 2
                        + zp.get((f, own['seg_ref_epoch']), 0.0) ** 2)
        chain[(f, sg)] = z
        info[(f, lk['seg_ref_epoch'])] = (sg, lk)
    seg = [info.get((f, r), (0, None)) for f, r in zip(t['filter'], t['ref_epoch'])]
    t['segment'] = [s for s, _ in seg]
    t['seg_ref_epoch'] = t['ref_epoch']
    t['link_epoch'] = [None if lk is None or pd.isna(lk['link_epoch']) else lk['link_epoch']
                       for _, lk in seg]
    t['ref_epoch'] = [lk['ref_epoch'] if lk is not None else r
                      for (_, lk), r in zip(seg, t['ref_epoch'])]
    cz = np.array([chain.get((f, s), 0.0) for f, s in zip(t['filter'], t['segment'])])
    t['zp_err_mmag'] = np.hypot(t['zp_err_mmag'], cz)
    t['dmag_err_mmag'] = np.hypot(t['star_err_mmag'], t['zp_err_mmag'])
    t['pct_err'] = 100.0 * 0.4 * np.log(10) * t['dmag_err_mmag'] / 1000.0
    # The stars' median link offset in each point (error: their scatter / sqrt(n)).
    keys = ['filter', 'epoch'] + by
    lk_t = []
    for sub, lvl in ((chs, 'whole'), (chs[~later | chs['same_sca'].astype(bool)], 'sca')):
        g = _summarize(sub.assign(dmag=sub['link_dmag']), keys + ([] if lvl == 'whole'
                                                                  else ['sca']), 1)
        if len(g):
            lk_t.append(g.assign(sca=0) if lvl == 'whole' else g)
    if lk_t:
        lm = pd.concat(lk_t, ignore_index=True).set_index(keys + ['sca'])
        k = pd.MultiIndex.from_frame(t[keys + ['sca']])
        t['link_mmag'] = lm['dmag_mmag'].reindex(k).to_numpy()
        t['link_err_mmag'] = np.hypot(lm['star_err_mmag'].reindex(k).to_numpy(), cz)
    else:
        t['link_mmag'] = t['link_err_mmag'] = np.nan
    t.loc[t['segment'] <= 1, ['link_mmag', 'link_err_mmag']] = 0.0
    mjd = chs.groupby('epoch')['mjd'].median()
    t['seg_start_mjd'] = [mjd.get(r, np.nan) if s > 1 else np.nan
                          for r, s in zip(t['seg_ref_epoch'], t['segment'])]
    t['stitch'] = np.where(t['segment'] > 1, 'stars', '')
    order = {f: i for i, f in enumerate(filter_order(t['filter'].unique()))}
    t = t.sort_values(['filter'] + by + ['sca', 'cell_x', 'cell_y', 'epoch_key'],
                      key=lambda c: c.map(order) if c.name == 'filter' else c)
    return t.reset_index(drop=True)


def stitched_trend(ch, links, *, stitch='region', cell=None, region=None, min_n=10,
                   zp_errors=None, quiet=False):
    """(trend table, star chain or None): trend() of changes_by_segment()'s rows,
    stitched across the segments. stitch='region': stitch_trend(); 'stars':
    star_trend() of chain_star_changes() for the whole field and the SCAs (cells
    and a region box are still stitched by region: a star does not stay in its
    cell across a roll change; column stitch says which). The table keeps each
    later segment's own reference epoch (plot_trend draws it hollow); take it
    out with without_seg_refs() before fitting. The star chain (with those
    epochs) is returned for the colour diagnostics."""
    import pandas as pd
    tr = stitch_trend(trend(ch, cell=cell, region=region, min_n=min_n, zp_errors=zp_errors),
                      links, quiet=quiet, keep_seg_ref=True)
    if links is None or stitch != 'stars':
        return tr, None
    chs = chain_star_changes(ch, links, quiet=quiet, keep_seg_ref=True)
    if region is not None:
        if not quiet:
            _log('--stitch stars: the --region box is stitched by region (its stars are not '
                 'the same on both sides of a roll change)')
        return tr.assign(stitch=np.where(tr['segment'] > 1, 'region', '')), chs
    ts = star_trend(chs, links, zp_errors=zp_errors, min_n=min_n)
    cells = tr[tr['cell_x'] >= 0]
    cells = cells.assign(stitch=np.where(cells['segment'] > 1, 'region', ''))
    t = pd.concat([ts, cells], ignore_index=True)
    order = {f: i for i, f in enumerate(filter_order(t['filter'].unique()))}
    t = t.sort_values(['filter', 'sca', 'cell_x', 'cell_y', 'epoch_key'],
                      key=lambda c: c.map(order) if c.name == 'filter' else c)
    return t.reset_index(drop=True), chs


def cross_segment_check(ef, links, *, max_err=0.02, min_n=10):
    """The same stars on both sides of each link (any SCA, any position): median
    change from the link epoch to the segment's first epoch. With equal
    throughput on both sides this is the flat-field / zeropoint mismatch
    between where a star fell before and after the roll change; it is not used
    in the stitch. DataFrame per filter and later segment."""
    import pandas as pd
    ef = ef[SIGMA_TO_MAGERR * ef['S'] / ef['F'] < max_err]
    rows = []
    for _, lk in links[links['link_epoch'].notna()].iterrows():
        f = ef[ef['filter'] == lk['filter']]
        a = f[f['epoch'] == lk['link_epoch']]
        b = f[f['epoch'] == lk['seg_ref_epoch']]
        # A star's whole-field flux per epoch: inverse-variance mean over its SCAs.
        def per_star(d):
            w = 1.0 / d['S'] ** 2
            g = d.assign(w=w, wf=w * d['F']).groupby('roman_source_id')
            s = g.agg(sw=('w', 'sum'), swf=('wf', 'sum'), sca=('sca', 'first'))
            return pd.DataFrame({'F': s['swf'] / s['sw'], 'S': 1 / np.sqrt(s['sw']),
                                 'sca': s['sca']})
        j = per_star(a).join(per_star(b), lsuffix='_a', rsuffix='_b', how='inner')
        row = {'filter': lk['filter'], 'segment': lk['segment'],
               'link_epoch': lk['link_epoch'], 'seg_ref_epoch': lk['seg_ref_epoch'],
               'n_common': len(j), 'n_same_sca': int((j['sca_a'] == j['sca_b']).sum())}
        if len(j) >= min_n:
            d = -2.5 * np.log10(j['F_b'] / j['F_a'])
            sig = robust_sigma(d)
            row.update(cross_dmag_mmag=1000 * float(np.median(d)),
                       cross_err_mmag=1000 * 1.2533 * sig / np.sqrt(len(d)),
                       cross_scatter_mmag=1000 * sig)
        rows.append(row)
    return pd.DataFrame(rows)


def cell_index(x_det, y_det, cell):
    """Superpixel cell (ix, iy) on the 4096-pixel detector grid."""
    n = _SCA_FULL // cell
    ix = np.clip((np.asarray(x_det) // cell).astype(int), 0, n - 1)
    iy = np.clip((np.asarray(y_det) // cell).astype(int), 0, n - 1)
    return ix, iy


def in_region(ch, region):
    """Rows of a change table inside region = (sca, x0, x1, y0, y1), science-array
    pixels (the x, y columns of roman-phot; end exclusive)."""
    sca, x0, x1, y0, y1 = region
    x, y = ch['x_det'] - _REF_PIX, ch['y_det'] - _REF_PIX
    return (ch['sca'] == sca) & (x >= x0) & (x < x1) & (y >= y0) & (y < y1)


def _summarize(ch, keys, min_n):
    """Median change per group, error from the stars' robust scatter (1.2533 sigma / sqrt(n))."""
    import pandas as pd
    if ch.empty:
        return pd.DataFrame()
    g = ch.groupby(keys, sort=False)
    med = g['dmag'].transform('median')
    mad = (ch['dmag'] - med).abs().groupby([ch[k] for k in keys], sort=False).median()
    out = g.agg(mjd=('mjd', 'median'), n_stars=('dmag', 'size'), med=('dmag', 'median'))
    out['sig'] = 1.4826 * mad.reindex(out.index)
    out = out[out['n_stars'] >= min_n]
    out['dmag_mmag'] = 1000 * out['med']
    out['star_err_mmag'] = 1000 * 1.2533 * out['sig'] / np.sqrt(out['n_stars'])
    out['scatter_mmag'] = 1000 * out['sig']
    out['pct'] = 100.0 * (10 ** (-0.4 * out['med']) - 1.0)
    return out.drop(columns=['med', 'sig']).reset_index()


def epoch_zp_errors(exposures):
    """Per filter and epoch: error of the epoch's mean zeropoint, from the scatter
    of its exposure zeropoints (repeatability()['exposures']): std / sqrt(n).
    The stars of one exposure share its zeropoint, so this error does not shrink
    with the number of stars."""
    g = exposures.groupby(['filter', 'epoch'])['zp_offset_mmag']
    return g.agg(lambda v: float(np.std(v, ddof=1) / np.sqrt(len(v))) if len(v) > 1
                 else np.nan).rename('zp_err_mmag').reset_index()


def trend(ch, *, cell=None, region=None, min_n=10, zp_errors=None, by=None):
    """Median change per filter and epoch for the whole field (sca 0), per SCA
    (cell -1) and, with `cell`, per superpixel cell (cell_x, cell_y); with
    `region` = (sca, x0, x1, y0, y1), only for that box (sca = its SCA).
    `by` = extra columns of `ch` to split every group by (e.g. ['color_group']).
    Groups with fewer than min_n stars are left out.

    dmag_err_mmag / pct_err combine star_err_mmag (scatter of the stars) with
    zp_err_mmag, the zeropoint error of the epoch and of the reference from
    epoch_zp_errors() (0 where unknown)."""
    import pandas as pd
    by = list(by or [])
    base = ['filter', 'epoch_key', 'epoch', 'ref_epoch'] + by
    parts = []
    if region is not None:
        r = _summarize(ch[in_region(ch, region)], base, min_n)
        if len(r):
            parts.append(r.assign(sca=int(region[0]), cell_x=-1, cell_y=-1,
                                  region='{}:{}:{}:{}:{}'.format(*region)))
    else:
        r = _summarize(ch, base, min_n)
        if len(r):
            parts.append(r.assign(sca=0, cell_x=-1, cell_y=-1))
        r = _summarize(ch, base + ['sca'], min_n)
        if len(r):
            parts.append(r.assign(cell_x=-1, cell_y=-1))
        if cell:
            ix, iy = cell_index(ch['x_det'], ch['y_det'], cell)
            r = _summarize(ch.assign(cell_x=ix, cell_y=iy), base + ['sca', 'cell_x', 'cell_y'],
                           min_n)
            if len(r):
                parts.append(r)
    if not parts:
        return pd.DataFrame(columns=base + ['sca', 'cell_x', 'cell_y', 'n_stars', 'dmag_mmag'])
    t = pd.concat(parts, ignore_index=True)
    zp = np.zeros(len(t))
    if zp_errors is not None and len(zp_errors):
        z = {(f, e): v for f, e, v in zip(zp_errors['filter'], zp_errors['epoch'],
                                          zp_errors['zp_err_mmag'])}
        zk = np.array([z.get(k, np.nan) for k in zip(t['filter'], t['epoch'])])
        zr = np.array([z.get(k, np.nan) for k in zip(t['filter'], t['ref_epoch'])])
        zp = np.sqrt(np.nan_to_num(zk) ** 2 + np.nan_to_num(zr) ** 2)
        zp[(t['epoch'] == t['ref_epoch']).to_numpy()] = 0.0
    t['zp_err_mmag'] = zp
    t['dmag_err_mmag'] = np.hypot(t['star_err_mmag'], zp)
    t['pct_err'] = 100.0 * 0.4 * np.log(10) * t['dmag_err_mmag'] / 1000.0
    order = {f: i for i, f in enumerate(filter_order(t['filter'].unique()))}
    t = t.sort_values(['filter'] + by + ['sca', 'cell_x', 'cell_y', 'epoch_key'],
                      key=lambda c: c.map(order) if c.name == 'filter' else c)
    cols = ['filter'] + by + ['sca', 'cell_x', 'cell_y', 'epoch', 'epoch_key', 'ref_epoch',
                              'mjd', 'n_stars', 'dmag_mmag', 'dmag_err_mmag', 'star_err_mmag',
                              'zp_err_mmag', 'scatter_mmag', 'pct', 'pct_err']
    if region is not None:
        cols.append('region')
    return t[cols].reset_index(drop=True)


def cell_maps(tr, filt, epoch, cell, value='pct', relative=False):
    """{sca: 2-D array (iy, ix) of `value`} for one filter and epoch from a trend
    table built with the same cell size; NaN where a cell had too few stars.
    relative: subtract the whole-field value of that filter and epoch, so the
    map shows where the detector differs from the field's overall change."""
    n = _SCA_FULL // cell
    sel = (tr['filter'] == filt) & (tr['epoch'] == epoch)
    t = tr[sel & (tr['cell_x'] >= 0)]
    if relative:
        whole = tr.loc[sel & (tr['sca'] == 0) & (tr['cell_x'] < 0), value]
        t = t.assign(**{value: t[value] - (float(whole.iloc[0]) if len(whole) else np.nan)})
    maps = {}
    for sca, g in t.groupby('sca'):
        a = np.full((n, n), np.nan)
        a[g['cell_y'].to_numpy(int), g['cell_x'].to_numpy(int)] = g[value].to_numpy(float)
        maps[int(sca)] = a
    return maps


# ---------------------------------------------------------------------------
# Stellar colour
# ---------------------------------------------------------------------------
#
# A filter's median change mixes stars of every colour. If the throughput loss
# depends on wavelength inside the band (ice absorbs more at some wavelengths
# than others), red and blue stars fade by different amounts and the median
# depends on the field's mix of stars. These functions give each star a colour,
# split the trend stars into colour groups, and fit the change against colour.

def table_filters(det_path):
    """Filters in a detections table, blue to red."""
    t = _read_table(det_path, ['filter'])
    return filter_order(t['filter'].astype(str).str.lower().unique())


def parse_color(spec, filters):
    """--color value -> (blue, red) filter pair, 'gaia', or None (off).

    'auto' = the bluest and the reddest of `filters` (None with fewer than two),
    'F062-F158' = that pair, 'gaia' = Gaia G - RP from the roman-catalog
    catalog, 'none' = no colour analysis."""
    s = (spec or 'none').strip().lower()
    if s in ('none', 'off', ''):
        return None
    if s == 'gaia':
        return 'gaia'
    if s == 'auto':
        fs = filter_order(filters)
        return (fs[0], fs[-1]) if len(fs) >= 2 else None
    m = re.match(r'^(f\d{3})\s*-\s*(f\d{3})$', s)
    if not m or m[1] == m[2]:
        raise SystemExit(f'[roman_trend] --color must be auto, none, gaia or two filters such '
                         f'as F062-F158 (got {spec!r})')
    return m[1], m[2]


def color_name(color):
    return 'G - RP' if color == 'gaia' else f'{color[0].upper()} - {color[1].upper()}'


def catalog_path(det_path):
    """roman-catalog's {prefix}_catalog table next to a detections (or forced)
    table, or None."""
    prefix, _, cat_dir, ext = table_layout(det_path)
    if not prefix:
        return None
    for e in dict.fromkeys((ext, 'csv')):
        p = os.path.join(cat_dir, f'{prefix}_catalog.{e}')
        if os.path.exists(p):
            return p
    return None


def star_colors(df, color, *, catalog=None, max_err=0.05):
    """One row per star (index roman_source_id) with its colour.

    Columns: mag_{f} / err_{f} for every filter in df (inverse-variance mean
    flux over all of the star's detections in that filter: every epoch,
    exposure and SCA), color and color_err (NaN where color_err >= max_err),
    and from the roman-catalog catalog (when given) class, gaia_g and
    gaia_g_rp. color = 'gaia' uses gaia_g_rp (Gaia-matched stars only,
    color_err 0)."""
    import pandas as pd
    m = _ivar_mean(df, ['roman_source_id', 'filter']).reset_index()
    m = m[m['F'] > 0]
    m['mag'] = AB_UJY_ZP - 2.5 * np.log10(m['F'])
    m['err'] = SIGMA_TO_MAGERR * m['S'] / m['F']
    out = pd.DataFrame(index=pd.Index(sorted(m['roman_source_id'].unique()),
                                      name='roman_source_id'))
    for f in filter_order(m['filter'].unique()):
        g = m[m['filter'] == f].set_index('roman_source_id')
        out[f'mag_{f}'] = g['mag']
        out[f'err_{f}'] = g['err']
    if catalog is not None:
        cat = _read_table(catalog, ['roman_source_id', 'class', 'gaia_g_mag', 'gaia_rp_mag'])
        cat = cat.set_index('roman_source_id')
        if 'class' in cat:
            out['class'] = cat['class'].reindex(out.index)
        if 'gaia_g_mag' in cat and 'gaia_rp_mag' in cat:
            g = cat['gaia_g_mag'].reindex(out.index).astype(float)
            out['gaia_g'] = g
            out['gaia_g_rp'] = g - cat['gaia_rp_mag'].reindex(out.index).astype(float)
    if color == 'gaia':
        if 'gaia_g_rp' not in out:
            raise SystemExit('[roman_trend] --color gaia needs the roman-catalog catalog with '
                             'gaia_g_mag and gaia_rp_mag next to the detections table')
        out['color'] = out['gaia_g_rp']
        out['color_err'] = np.where(np.isfinite(out['color']), 0.0, np.nan)
    else:
        b, r = color
        for f in (b, r):
            if f'mag_{f}' not in out:
                raise SystemExit(f'[roman_trend] no {f.upper()} detections for the colour '
                                 f'{color_name(color)}')
        out['color'] = out[f'mag_{b}'] - out[f'mag_{r}']
        out['color_err'] = np.hypot(out[f'err_{b}'], out[f'err_{r}'])
    bad = ~(out['color_err'] < max_err)
    out.loc[bad, 'color'] = np.nan
    return out


def color_edges(colors, n=3, edges=None):
    """Inner group edges (n - 1 values): `edges` as given (sorted), or quantiles
    of `colors` so every group holds the same number of stars."""
    if edges is not None and len(edges):
        return np.sort(np.asarray(edges, float))
    c = np.asarray(colors, float)
    c = c[np.isfinite(c)]
    if n < 2 or len(c) < n:
        return np.array([])
    return np.quantile(c, np.arange(1, n) / n)


def assign_color_groups(colors, edges):
    """Group 1 (bluest) .. len(edges) + 1 (reddest) per star; 0 = no colour."""
    c = np.asarray(colors, float)
    g = np.searchsorted(np.asarray(edges, float), c, side='right') + 1
    return np.where(np.isfinite(c), g, 0)


def color_group_labels(edges, name='colour'):
    """{group: label} such as 'F062 - F213 < 1.20', '1.20 - 1.80', '>= 1.80'."""
    e = list(edges)
    if not e:
        return {1: f'all ({name})'}
    lab = {1: f'{name} < {e[0]:.2f}', len(e) + 1: f'{name} >= {e[-1]:.2f}'}
    for i in range(1, len(e)):
        lab[i + 1] = f'{name} {e[i - 1]:.2f} to {e[i]:.2f}'
    return lab


def add_colors(ch, stars, edges):
    """ch with color, color_err, color_group (0 = no colour) per star."""
    c = stars[['color', 'color_err']]
    out = ch.join(c, on='roman_source_id')
    out['color_group'] = assign_color_groups(out['color'], edges)
    return out


def color_group_table(stars, chc, edges, name):
    """Per colour group: colour range and median, number of trend stars, and per
    trend filter the stars in its reference epoch and their median magnitude
    there, Gaia G - RP median and star fraction (from the catalog class) where
    known."""
    import pandas as pd
    trend_ids = chc.loc[chc['color_group'] > 0, ['roman_source_id', 'color_group']] \
        .drop_duplicates('roman_source_id').set_index('roman_source_id')['color_group']
    s = stars.loc[trend_ids.index].assign(color_group=trend_ids)
    labels = color_group_labels(edges, name)
    lo = np.concatenate([[-np.inf], edges])
    hi = np.concatenate([edges, [np.inf]])
    rows = []
    for gi in range(1, len(edges) + 2):
        g = s[s['color_group'] == gi]
        r = {'color_group': gi, 'label': labels[gi], 'color_lo': lo[gi - 1],
             'color_hi': hi[gi - 1], 'n_stars': len(g),
             'color_median': float(np.median(g['color'])) if len(g) else np.nan}
        for f in filter_order(chc['filter'].unique()):
            ref = chc[(chc['color_group'] == gi) & (chc['filter'] == f)
                      & (chc['epoch'] == chc['ref_epoch'])]
            r[f'{f}_n'] = int(ref['roman_source_id'].nunique())
            r[f'{f}_mag_median'] = float(np.median(AB_UJY_ZP - 2.5 * np.log10(ref['F_ref']))) \
                if len(ref) else np.nan
        if 'gaia_g_rp' in g:
            ok = np.isfinite(g['gaia_g_rp'])
            r['n_gaia'] = int(ok.sum())
            r['gaia_g_rp_median'] = float(np.median(g.loc[ok, 'gaia_g_rp'])) if ok.any() \
                else np.nan
        if 'class' in g:
            known = g['class'].notna()
            r['star_frac'] = float((g.loc[known, 'class'] == 'star').mean()) if known.any() \
                else np.nan
        rows.append(r)
    return pd.DataFrame(rows)


def _robust_lsq(X, y, clip=3.0, n_iter=10):
    """Least squares with iterative clipping of residuals beyond clip x robust
    sigma. Returns (coefficients, errors, points used, residual sigma)."""
    good = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
    ok = good.copy()
    for _ in range(n_iter):
        if ok.sum() <= X.shape[1] + 1:
            return np.full(X.shape[1], np.nan), np.full(X.shape[1], np.nan), int(ok.sum()), \
                np.nan
        beta = np.linalg.lstsq(X[ok], y[ok], rcond=None)[0]
        r = y - X @ beta
        s = robust_sigma(r[ok])
        new = good & (np.abs(r) <= clip * s)
        if (new == ok).all():
            break
        ok = new
    dof = max(1, int(ok.sum()) - X.shape[1])
    s2 = float(np.sum(r[ok] ** 2) / dof)
    try:
        cov = s2 * np.linalg.inv(X[ok].T @ X[ok])
        err = np.sqrt(np.diag(cov))
    except np.linalg.LinAlgError:
        err = np.full(X.shape[1], np.nan)
    return beta, err, int(ok.sum()), float(np.sqrt(s2))


_PCT_PER_MMAG = -100.0 * 0.4 * np.log(10) / 1000.0     # small changes: % flux per mmag


def color_slopes(chc, *, min_n=20, clip=3.0):
    """Per filter, epoch (not the reference) and SCA (0 = all): straight-line
    fits of each star's change against its colour.

    Two fits, both with outliers clipped at `clip` robust sigma:
      colour only:       dmag = a + b (color - c0)
      colour + mag:      dmag = a + b (color - c0) + c (mag - m0)
    with c0, m0 the medians of the stars (mag = the star's reference-epoch
    magnitude in that filter). b is the colour term in mmag of change per mag
    of colour (+ = red stars fade more); the second fit keeps a magnitude
    dependence (PSF width in a fixed aperture, background) from passing as a
    colour term when colour and magnitude are correlated. A grey change (and
    the epoch's zeropoint error) only moves a, not b.
    """
    import pandas as pd
    d = chc[(chc['color_group'] > 0) & (chc['epoch'] != chc['ref_epoch'])].copy()
    d['ref_mag'] = AB_UJY_ZP - 2.5 * np.log10(d['F_ref'])
    rows = []
    for whole in (True, False):
        keys = ['filter', 'epoch_key', 'epoch', 'ref_epoch'] + ([] if whole else ['sca'])
        for k, g in d.groupby(keys, sort=False):
            if len(g) < min_n:
                continue
            k = dict(zip(keys, k))
            y = 1000 * g['dmag'].to_numpy(float)
            c0, m0 = float(np.median(g['color'])), float(np.median(g['ref_mag']))
            dc = g['color'].to_numpy(float) - c0
            dm = g['ref_mag'].to_numpy(float) - m0
            one = np.ones(len(g))
            b1, e1, n1, s1 = _robust_lsq(np.column_stack([one, dc]), y, clip)
            b2, e2, n2, _ = _robust_lsq(np.column_stack([one, dc, dm]), y, clip)
            rows.append({**k, 'sca': 0 if whole else int(k['sca']),
                         'mjd': float(np.median(g['mjd'])), 'n_stars': len(g), 'n_fit': n1,
                         'color0': c0, 'color_p10': float(np.percentile(g['color'], 10)),
                         'color_p90': float(np.percentile(g['color'], 90)), 'mag0': m0,
                         'offset_mmag': b1[0], 'slope_mmag': b1[1], 'slope_err_mmag': e1[1],
                         'slope_pct': _PCT_PER_MMAG * b1[1],
                         'slope_pct_err': abs(_PCT_PER_MMAG) * e1[1],
                         'slope_magfit_mmag': b2[1], 'slope_magfit_err_mmag': e2[1],
                         'slope_magfit_pct': _PCT_PER_MMAG * b2[1],
                         'slope_magfit_pct_err': abs(_PCT_PER_MMAG) * e2[1],
                         'mag_slope_mmag': b2[2], 'mag_slope_err_mmag': e2[2],
                         'resid_sigma_mmag': s1})
    if not rows:
        return pd.DataFrame()
    t = pd.DataFrame(rows)
    order = {f: i for i, f in enumerate(filter_order(t['filter'].unique()))}
    return t.sort_values(['filter', 'sca', 'epoch_key'],
                         key=lambda c: c.map(order) if c.name == 'filter' else c) \
        .reset_index(drop=True)


def change_vs_color_bins(chc, *, n_bins=8, min_n=10):
    """Per filter and epoch: median change (pct) of the stars in n_bins colour
    bins holding equal numbers of stars (bin edges from all trend stars), with
    its error 1.25 sigma / sqrt(n)."""
    import pandas as pd
    d = chc[chc['color_group'] > 0]
    if d.empty:
        return pd.DataFrame()
    stars = d.drop_duplicates('roman_source_id')['color']
    edges = np.unique(np.quantile(stars, np.linspace(0, 1, n_bins + 1)))
    idx = np.clip(np.searchsorted(edges, d['color'], side='right') - 1, 0, len(edges) - 2)
    rows = []
    for (f, ek, ep, ref, b), g in d.assign(cbin=idx).groupby(
            ['filter', 'epoch_key', 'epoch', 'ref_epoch', 'cbin']):
        if len(g) < min_n:
            continue
        rows.append({'filter': f, 'epoch_key': ek, 'epoch': ep, 'ref_epoch': ref,
                     'color_lo': edges[b], 'color_hi': edges[b + 1],
                     'color': float(np.median(g['color'])), 'mjd': float(np.median(g['mjd'])),
                     'n_stars': len(g), 'pct': float(np.median(g['pct'])),
                     'pct_err': 1.2533 * robust_sigma(g['pct']) / np.sqrt(len(g))})
    return pd.DataFrame(rows)


def change_by_color_mag(chc, *, bin_mag=0.5, min_n=10):
    """Per filter, epoch (not the reference), colour group and bin of the
    star's reference-epoch magnitude: median change (pct) and its error
    1.25 sigma / sqrt(n). Separates a colour effect from a magnitude effect
    when red and blue stars have different magnitudes."""
    import pandas as pd
    d = chc[(chc['color_group'] > 0) & (chc['epoch'] != chc['ref_epoch'])]
    if d.empty:
        return pd.DataFrame()
    mag = AB_UJY_ZP - 2.5 * np.log10(d['F_ref'])
    d = d.assign(mag_lo=np.floor(mag / bin_mag) * bin_mag)
    rows = []
    for (f, ek, ep, ref, g, lo), t in d.groupby(['filter', 'epoch_key', 'epoch', 'ref_epoch',
                                                  'color_group', 'mag_lo']):
        if len(t) < min_n:
            continue
        rows.append({'filter': f, 'epoch_key': ek, 'epoch': ep, 'ref_epoch': ref,
                     'color_group': int(g), 'mag_lo': lo, 'mag_hi': lo + bin_mag,
                     'mag': lo + bin_mag / 2, 'n_stars': len(t),
                     'pct': float(np.median(t['pct'])),
                     'pct_err': 1.2533 * robust_sigma(t['pct']) / np.sqrt(len(t))})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Plots (roman-catalog-plots' helpers in its light theme: white background)
# ---------------------------------------------------------------------------

def filter_order(names):
    from roman_catalog_plots import filter_order as _fo
    return _fo(list(names))


def _done(fig, path, title, legend):
    """Legend (rows of up to 10) + title; save and close when path is given, else
    return the figure."""
    import matplotlib.pyplot as plt
    title = title.lstrip(': ')
    ncol = min(10, len(legend)) or None
    if path:
        cp._finish(fig, plt, path, title, legend=legend, ncol=ncol)
        return None
    fig.legend(handles=legend, loc='lower center', ncol=ncol or 1, frameon=False,
               labelcolor=cp._TEXT, fontsize=9)
    fig.suptitle(title, color=cp._INK, fontsize=11)
    fig.tight_layout(rect=(0, 0.06 * -(-len(legend) // (ncol or 1)), 1, 0.95))
    return fig


def _days(mjd, t0):
    return np.asarray(mjd, float) - t0


def _mark_segments(ax, t, xs):
    """Dotted vertical line where each later segment starts (stitched trend,
    time axis only); True when one was drawn."""
    if 'seg_start_mjd' not in t or t.empty:
        return False
    drawn = False
    for _, g in t[t['segment'] > 1].groupby('segment'):
        x = np.nanmedian(np.asarray(xs(g.assign(mjd=g['seg_start_mjd'])), float))
        if np.isfinite(x) and 'mjd' in g and g['mjd'].notna().any():
            ax.axvline(x, color=cp._TEXT, lw=1, ls=':', zorder=1)
            drawn = True
    return drawn


def _seg_ref_rows(g):
    """Rows of a stitched trend at a later segment's own reference epoch (kept
    by stitch_trend(keep_seg_ref=True) / star_trend: the link value repeated)."""
    if 'segment' not in g or 'seg_ref_epoch' not in g:
        return g.iloc[:0]
    return g[(g['segment'] > 1) & (g['epoch'] == g['seg_ref_epoch'])]


def _hollow_seg_refs(ax, g, xs, val, color, ms):
    """Redraw a line's segment-start points hollow (they repeat the link and are
    not in trend.csv); True when there was one."""
    r = _seg_ref_rows(g)
    if r.empty:
        return False
    ax.plot(xs(r), r[val], 'o', color=color, ms=ms + 2, mfc=cp._SURFACE, mew=1.3, zorder=6)
    return True


@cp.themed('light')
def plot_repeat(rep, path=None, *, title='', filters=None):
    """Scatter of one detection about its visit mean vs magnitude, per filter.
    Returns the figure when path is None (notebook), else saves it."""
    from matplotlib.colors import LogNorm
    import matplotlib.pyplot as plt
    d, mag, st = rep['offsets'], rep['mag'], rep['filters'].set_index('filter')
    filters = filters or filter_order(d['filter'].unique())
    fig, axes = cp._grid(plt, len(filters))
    for ax, f in zip(axes, filters):
        df_f, mf = d[d['filter'] == f], mag[mag['filter'] == f]
        ax.set_title(f.upper(), fontsize=10)
        if df_f.empty:
            continue
        lo, hi = np.nanpercentile(df_f['mean_mag'], [0.2, 99.8])
        h, xe, ye = np.histogram2d(df_f['mean_mag'], df_f['dmag1'], bins=(80, 80),
                                   range=((lo, hi), (-0.15, 0.15)))
        h = np.ma.masked_equal(h.T, 0)
        if h.count():
            ax.pcolormesh(xe, ye, h, cmap=cp._density_cmap(cp._STAR),
                          norm=LogNorm(1, max(2, h.max())), rasterized=True)
        for s in (1, -1):
            ax.plot(mf['mag'], s * mf['sigma_obs_mmag'] / 1000, color=cp._INK, lw=1.5)
            ax.plot(mf['mag'], s * mf['sigma_exp_mmag'] / 1000, color=cp._GALAXY, lw=1.5,
                    ls='--')
        ax.axhline(0, color=cp._TEXT, lw=0.6)
        ax.set_xlim(lo, hi)
        ax.set_ylim(-0.15, 0.15)
        ax.set_xlabel(f'{f.upper()} visit mean (AB)', fontsize=9)
        ax.set_ylabel('detection - visit mean (mag)', fontsize=9)
        if f in st.index:
            s = st.loc[f]
            cp._note(ax, f'floor {s["floor_mmag"]:.1f} mmag (exp. {s["floor_expected_mmag"]:.1f},'
                         f' N={int(s["n_floor"])})\nfaint pull σ {s["pull_sigma_faint"]:.2f}\n'
                         f'exposure zp rms {s["zp_rms_mmag"]:.1f} mmag')
    legend = cp._legend(plt, [(cp._INK, 'observed ±1σ (robust, one detection)', '', '-'),
                              (cp._GALAXY, 'expected ±1σ from errors', '', '--')])
    return _done(fig, path, f'{title}: back-to-back repeatability (stars, each visit)',
                 legend)


def _epoch_colors(keys):
    import matplotlib
    keys = sorted(set(keys))
    cmap = matplotlib.colormaps['plasma']
    # plasma's yellow end disappears on white: dark violet to orange there
    lo, span = (0.0, 0.68) if cp._THEME == 'light' else (0.15, 0.7)
    return {k: cmap(lo + span * i / max(1, len(keys) - 1)) for i, k in enumerate(keys)}


@cp.themed('light')
def plot_repeat_exposures(rep, path=None, *, title='', filters=None):
    """Exposure zeropoint vs its visit, by exposure number, one line per epoch.
    Exposures with a non-empty `dropped` column are drawn hollow."""
    import matplotlib.pyplot as plt
    ex = rep['exposures']
    filters = filters or filter_order(ex['filter'].unique())
    colors = _epoch_colors(ex['epoch_key'])
    labels = dict(zip(ex['epoch_key'], ex['epoch']))
    gone = (ex['dropped'].fillna('').astype(str) != '') if 'dropped' in ex \
        else ex['exp_label'].isna() & False
    fig, axes = cp._grid(plt, len(filters))
    for ax, f in zip(axes, filters):
        e = ex[ex['filter'] == f]
        ax.set_title(f.upper(), fontsize=10)
        for (ek, v), g in e.groupby(['epoch_key', 'visit_id']):
            ax.plot(g['exposure'], g['zp_offset_mmag'], 'o-', color=colors[ek], ms=4, lw=1)
            d = g[gone.loc[g.index]]
            if len(d):
                ax.plot(d['exposure'], d['zp_offset_mmag'], 'o', color=colors[ek], ms=7,
                        mfc=cp._SURFACE, mew=1.5, zorder=4)
        ax.axhline(0, color=cp._TEXT, lw=0.6)
        ax.set_xlabel('exposure in visit', fontsize=9)
        ax.set_ylabel('zeropoint vs visit (mmag)', fontsize=9)
        if len(e):
            ax.set_xticks(sorted(e['exposure'].unique()))
            cp._note(ax, f'rms {np.std(e["zp_offset_mmag"]):.1f} mmag', loc='lower right')
    legend = cp._legend(plt, [(colors[k], labels[k], 'o', '-') for k in sorted(colors)])[:10]
    if gone.any():
        legend.append(plt.Line2D([], [], ls='', marker='o', color=cp._TEXT, mfc=cp._SURFACE,
                                 mew=1.5, markersize=7, label='dropped'))
    return _done(fig, path, f'{title}: exposure zeropoints within each visit (median of bright '
                            f'stars; + = fainter)', legend)


@cp.themed('light')
def plot_trend(tr, path=None, *, title='', filters=None, scas=None, cells=None,
               value='pct'):
    """Change vs reference vs time, one panel per filter. Draws the whole field
    (sca 0) in black and one line per SCA in `scas` (default all); `cells` =
    list of (sca, cell_x, cell_y) adds those cells; a region table draws its box.
    A stitched table with the segments' own reference epochs (main's tr_full)
    draws those hollow: the line runs through the roll change."""
    import matplotlib.pyplot as plt
    filters = filters or filter_order(tr['filter'].unique())
    t0 = np.nanmin(tr['mjd']) if tr['mjd'].notna().any() else np.nan
    use_time = np.isfinite(t0)
    fig, axes = cp._grid(plt, len(filters), panel=(4.2, 3.2))
    sca_list = sorted(s for s in tr['sca'].unique() if s > 0) if scas is None else list(scas)
    col = cp.sca_colors()
    err = 'pct_err' if value == 'pct' else 'dmag_err_mmag'
    val = value if value == 'pct' else 'dmag_mmag'
    whole = tr[tr['cell_x'] < 0]
    is_region = 'region' in tr.columns
    items = []
    seg_drawn = hollow = False
    for ax, f in zip(axes, filters):
        t = whole[whole['filter'] == f]
        ax.set_title(f.upper(), fontsize=10)
        xs = (lambda g: _days(g['mjd'], t0)) if use_time else (lambda g: g['epoch_key'])
        if is_region:
            g = t
            ax.errorbar(xs(g), g[val], g[err], fmt='o-', color=cp._INK, ms=4, lw=1.5,
                        capsize=2)
            hollow = _hollow_seg_refs(ax, g, xs, val, cp._INK, 4) or hollow
        else:
            for s in sca_list:
                g = t[t['sca'] == s]
                if len(g):
                    ax.errorbar(xs(g), g[val], g[err], fmt='o-', color=col[s], ms=3, lw=1,
                                capsize=0, alpha=0.9)
                    hollow = _hollow_seg_refs(ax, g, xs, val, col[s], 3) or hollow
            g = t[t['sca'] == 0]
            if len(g):
                ax.errorbar(xs(g), g[val], g[err], fmt='s-', color=cp._INK, ms=4, lw=2,
                            capsize=2, zorder=5)
                hollow = _hollow_seg_refs(ax, g, xs, val, cp._INK, 4) or hollow
        for c in (cells or []):
            g = tr[(tr['filter'] == f) & (tr['sca'] == c[0]) & (tr['cell_x'] == c[1])
                   & (tr['cell_y'] == c[2])]
            if len(g):
                ax.errorbar(xs(g), g[val], g[err], fmt='d--', ms=4, lw=1, capsize=2,
                            label=f'SCA{c[0]} cell {c[1]},{c[2]}')
        ax.axhline(0, color=cp._TEXT, lw=0.6)
        seg_drawn = _mark_segments(ax, t, xs) or seg_drawn
        ax.set_xlabel('days since first epoch' if use_time else 'epoch', fontsize=9)
        ax.set_ylabel('flux change vs ref (%)' if value == 'pct' else 'Δmag vs ref (mmag)',
                      fontsize=9)
        if not use_time and len(t):
            ax.set_xticks(sorted(t['epoch_key'].unique()))
            ax.set_xticklabels([dict(zip(t['epoch_key'], t['epoch']))[k]
                                for k in sorted(t['epoch_key'].unique())], fontsize=7)
    if is_region:
        items = [(cp._INK, f'region {tr["region"].iloc[0]}' if len(tr) else 'region', 'o', '-')]
    else:
        items = [(cp._INK, 'all SCAs', 's', '-')] + [(col[s], f'SCA {s}', 'o', '-')
                                                      for s in sca_list]
    if cells:
        for ax in axes:
            if ax.get_legend_handles_labels()[0]:
                ax.legend(fontsize=7, labelcolor=cp._TEXT, frameon=False)
    ref = tr['ref_epoch'].iloc[0] if len(tr) else ''
    legend = cp._legend(plt, items)
    if seg_drawn:
        legend.append(plt.Line2D([], [], color=cp._TEXT, lw=1, ls=':',
                                 label='new roll (stitched)'))
    if hollow:
        legend.append(plt.Line2D([], [], ls='', marker='o', color=cp._TEXT, mfc=cp._SURFACE,
                                 mew=1.3, markersize=6, label='first pass at new roll = link'))
    return _done(fig, path, f'{title}: median change of stars vs {ref} (+ = brighter)',
                 legend)


def plot_cell_map(tr, filt, epoch, cell, path, *, title=None, value='pct', relative=True,
                  lim=None):
    """Focal-plane map of the change per cell (roman-phot's mosaic layout), by
    default relative to the whole field's change (see cell_maps). lim caps the
    colour range (default: 98th percentile of |value|)."""
    import matplotlib
    backend = matplotlib.get_backend()
    from roman_phot import make_bkg_mosaic_png      # switches matplotlib to Agg
    if matplotlib.get_backend() != backend:
        matplotlib.use(backend)                     # keep a notebook's inline plots
    maps = cell_maps(tr, filt, epoch, cell, value, relative=relative)
    vals = np.concatenate([m[np.isfinite(m)] for m in maps.values()]) if maps else []
    if not len(vals):
        _log(f'{filt.upper()} {epoch}: no cells with enough stars; no map')
        return None
    ref = tr['ref_epoch'].iloc[0]
    unit = '%' if value == 'pct' else 'mmag'
    what = 'flux change' if value == 'pct' else 'Δmag'
    sign = '+ = brighter' if value == 'pct' else '+ = fainter'
    pct = 98
    if lim is not None:
        # make_bkg_mosaic_png stretches symmetrically to the largest |percentile|.
        maps = {s: np.clip(m, -lim, lim) for s, m in maps.items()}
        pct = 100
    whole = tr.loc[(tr['filter'] == filt) & (tr['epoch'] == epoch) & (tr['sca'] == 0)
                   & (tr['cell_x'] < 0), value]
    note = f'{len(vals)} cells, robust σ {robust_sigma(vals):.2f} {unit}'
    if len(whole):
        note = f'whole field {float(whole.iloc[0]):+.2f} {unit}; ' + note
    with matplotlib.rc_context():
        make_bkg_mosaic_png(maps, path, superpixel=cell, stretch_mode='symmetric',
                            pct_lo=100 - pct, pct_hi=pct, quiet=True,
                            title=title or f'{filt.upper()} {epoch} vs {ref}, {cell}-px cells',
                            cbar_label=f'{what} {"minus whole field " if relative else ""}'
                                       f'({unit}; {sign})',
                            note=note, dpi=130, light=True)
    _log(f'wrote {path}')
    return path


def _group_colors(groups):
    """Blue-to-red colours for colour groups 1..n (bluest first)."""
    groups = sorted(groups)
    cmap = cp.group_cmap()
    n = len(groups)
    return {g: cmap(0.08 + 0.84 * i / max(1, n - 1)) for i, g in enumerate(groups)}


def _time_x(t, t0):
    """x values (days since t0, or the epoch key when no times are known)."""
    return _days(t['mjd'], t0) if np.isfinite(t0) else t['epoch_key']


def _label_x(ax, t, t0):
    ax.set_xlabel('days since first epoch' if np.isfinite(t0) else 'epoch', fontsize=9)
    if not np.isfinite(t0) and len(t):
        keys = sorted(t['epoch_key'].unique())
        ax.set_xticks(keys)
        ax.set_xticklabels([dict(zip(t['epoch_key'], t['epoch']))[k] for k in keys], fontsize=7)


@cp.themed('light')
def plot_population(stars, chc, edges, color, path=None, *, title=''):
    """The stars behind the trend, by colour group: colour histogram,
    colour-magnitude diagram, colour-colour diagram, Gaia G - RP vs the colour,
    magnitude distribution and stars per SCA of each group."""
    import matplotlib.pyplot as plt
    name = color_name(color)
    groups = list(range(1, len(edges) + 2))
    gcol = _group_colors(groups)
    labels = color_group_labels(edges, name)
    ids = chc.loc[chc['color_group'] > 0].drop_duplicates('roman_source_id')
    tg = ids.set_index('roman_source_id')['color_group']
    s = stars.loc[tg.index].assign(color_group=tg)
    allc = stars[np.isfinite(stars['color'])]
    mags = [c[4:] for c in stars.columns if c.startswith('mag_')]
    mags = filter_order(mags)
    ref_f = color[1] if color != 'gaia' else ('gaia_g' if 'gaia_g' in stars else mags[-1])
    mcol = 'gaia_g' if ref_f == 'gaia_g' else f'mag_{ref_f}'
    mlab = 'Gaia G' if ref_f == 'gaia_g' else ref_f.upper()
    fig, axes = cp._grid(plt, 6, panel=(4.0, 3.4), ncols=3)
    xlim = cp._color_range(allc['color'].to_numpy(float))

    ax = axes[0]
    bins = np.union1d(np.linspace(*xlim, 50), [e for e in edges if xlim[0] < e < xlim[1]])
    for g in groups:
        ax.hist(s.loc[s['color_group'] == g, 'color'], bins=bins, color=gcol[g], alpha=0.9)
    ax.hist(allc['color'], bins=bins, histtype='step', color=cp._TEXT, lw=1)
    for e in edges:
        ax.axvline(e, color=cp._INK, lw=0.8, ls=':')
    ax.set_xlim(xlim)
    ax.set_xlabel(f'{name} (AB)', fontsize=9)
    ax.set_ylabel('stars', fontsize=9)
    ax.set_title('colour of the trend stars', fontsize=10)
    cp._note(ax, '\n'.join(f'{g}: {int((s["color_group"] == g).sum())}' for g in groups)
             + f'\nall with colour: {len(allc)}')

    ax = axes[1]
    ok = np.isfinite(allc[mcol]) if mcol in allc else np.zeros(len(allc), bool)
    ax.scatter(allc.loc[ok, 'color'], allc.loc[ok, mcol], s=1, color=cp._TEXT, alpha=0.25,
               linewidths=0, rasterized=True)
    for g in groups:
        m = s['color_group'] == g
        ax.scatter(s.loc[m, 'color'], s.loc[m, mcol], s=3, color=gcol[g], alpha=0.8,
                   linewidths=0, rasterized=True)
    if ok.sum() > 10:
        ax.set_ylim(np.nanpercentile(allc.loc[ok, mcol], 99.8) + 0.3,
                    np.nanpercentile(allc.loc[ok, mcol], 0.1) - 0.3)
    ax.set_xlim(xlim)
    ax.set_xlabel(f'{name} (AB)', fontsize=9)
    ax.set_ylabel(f'{mlab} (AB)', fontsize=9)
    ax.set_title('colour-magnitude (grey: all stars with a colour)', fontsize=10)

    ax = axes[2]
    if color == 'gaia':
        b, r = (mags[0], mags[-1]) if len(mags) >= 2 else (None, None)
        pair = ((b, r), None) if b else None
    else:
        b, r = color
        mids = [f for f in mags if f not in (b, r)]
        mid = max(mids, key=lambda f: int(np.isfinite(s[f'mag_{f}']).sum())) if mids else None
        pair = ((b, mid), (mid, r)) if mid else None
    if pair and pair[1]:
        (a1, a2), (b1, b2) = pair
        x = s[f'mag_{a1}'] - s[f'mag_{a2}']
        y = s[f'mag_{b1}'] - s[f'mag_{b2}']
        xa = allc[f'mag_{a1}'] - allc[f'mag_{a2}']
        ya = allc[f'mag_{b1}'] - allc[f'mag_{b2}']
        ax.scatter(xa, ya, s=1, color=cp._TEXT, alpha=0.25, linewidths=0, rasterized=True)
        for g in groups:
            m = s['color_group'] == g
            ax.scatter(x[m], y[m], s=3, color=gcol[g], alpha=0.8, linewidths=0,
                       rasterized=True)
        ax.set_xlim(cp._color_range(x.to_numpy(float)))
        ax.set_ylim(cp._color_range(y.to_numpy(float)))
        ax.set_xlabel(f'{a1.upper()} - {a2.upper()} (AB)', fontsize=9)
        ax.set_ylabel(f'{b1.upper()} - {b2.upper()} (AB)', fontsize=9)
        ax.set_title('colour-colour (stellar locus)', fontsize=10)
    elif pair:
        (a1, a2), _ = pair
        x = s[f'mag_{a1}'] - s[f'mag_{a2}']
        for g in groups:
            m = s['color_group'] == g
            ax.scatter(x[m], s.loc[m, 'color'], s=3, color=gcol[g], alpha=0.8, linewidths=0,
                       rasterized=True)
        ax.set_xlabel(f'{a1.upper()} - {a2.upper()} (AB)', fontsize=9)
        ax.set_ylabel('G - RP (Gaia)', fontsize=9)
        ax.set_title('Roman colour vs Gaia', fontsize=10)
    else:
        cp._note(ax, 'needs a third filter')
        ax.set_title('colour-colour', fontsize=10)

    ax = axes[3]
    if 'gaia_g_rp' in s and color != 'gaia' and np.isfinite(s['gaia_g_rp']).sum() > 5:
        m0 = np.isfinite(s['gaia_g_rp'])
        for g in groups:
            m = m0 & (s['color_group'] == g)
            ax.scatter(s.loc[m, 'gaia_g_rp'], s.loc[m, 'color'], s=5, color=gcol[g],
                       alpha=0.8, linewidths=0, rasterized=True)
        gx = s.loc[m0, 'gaia_g_rp'].to_numpy(float)
        cy = s.loc[m0, 'color'].to_numpy(float)
        if len(gx) > 10:
            beta, _, n_fit, sig = _robust_lsq(np.column_stack([np.ones(len(gx)), gx]), cy)
            xx = np.array([np.nanpercentile(gx, 1), np.nanpercentile(gx, 99)])
            ax.plot(xx, beta[0] + beta[1] * xx, color=cp._INK, lw=1)
            cp._note(ax, f'{name} = {beta[0]:+.2f} + {beta[1]:.2f} (G-RP)\n'
                         f'scatter {sig:.3f} mag, N={n_fit}')
        ax.set_xlim(cp._color_range(gx))
        ax.set_ylim(cp._color_range(cy))
        ax.set_xlabel('G - RP (Gaia)', fontsize=9)
        ax.set_ylabel(f'{name} (AB)', fontsize=9)
        ax.set_title('trend stars matched to Gaia', fontsize=10)
    else:
        ax.set_title('Gaia', fontsize=10)
        cp._note(ax, 'no Gaia colours' if color != 'gaia' else 'colour is Gaia G - RP')

    ax = axes[4]
    if mcol in s:
        v = s[mcol].to_numpy(float)
        v = v[np.isfinite(v)]
        mb = np.arange(np.floor(v.min() * 4) / 4, v.max() + 0.25, 0.25) if len(v) else 10
        for g in groups:
            ax.hist(s.loc[s['color_group'] == g, mcol].dropna(), bins=mb, histtype='step',
                    color=gcol[g], lw=1.5)
        ax.set_xlabel(f'{mlab} (AB)', fontsize=9)
    ax.set_ylabel('trend stars', fontsize=9)
    ax.set_title('magnitudes of each group', fontsize=10)
    meds = [f'{g}: median {np.nanmedian(s.loc[s["color_group"] == g, mcol]):.2f}'
            for g in groups if mcol in s and (s['color_group'] == g).any()]
    cp._note(ax, '\n'.join(meds))

    ax = axes[5]
    per = ids.groupby(['sca', 'color_group']).size().unstack(fill_value=0)
    scas = list(per.index)
    w = 0.8 / len(groups)
    for i, g in enumerate(groups):
        if g in per:
            ax.bar(np.arange(len(scas)) + (i - (len(groups) - 1) / 2) * w, per[g], width=w,
                   color=gcol[g])
    ax.set_xticks(np.arange(len(scas)))
    ax.set_xticklabels([str(v) for v in scas], fontsize=7)
    ax.set_xlabel('SCA', fontsize=9)
    ax.set_ylabel('trend stars', fontsize=9)
    ax.set_title('stars per SCA', fontsize=10)

    legend = cp._legend(plt, [(gcol[g], labels[g], 's', '') for g in groups])
    return _done(fig, path, f'{title}: stars in the trend by colour ({name})', legend)


@cp.themed('light')
def plot_trend_color(trc, path=None, *, title='', labels=None, tr_all=None, filters=None,
                     value='pct', t0=None):
    """Change vs time per filter, one line per colour group (whole field), with
    all stars together (tr_all, sca 0) in black."""
    import matplotlib.pyplot as plt
    t = trc[(trc['sca'] == 0) & (trc['cell_x'] < 0)]
    filters = filters or filter_order(t['filter'].unique())
    groups = sorted(int(g) for g in t['color_group'].unique() if g > 0)
    gcol = _group_colors(groups)
    labels = labels or {g: f'group {g}' for g in groups}
    val, err = ('pct', 'pct_err') if value == 'pct' else ('dmag_mmag', 'dmag_err_mmag')
    if t0 is None:
        t0 = np.nanmin(trc['mjd']) if trc['mjd'].notna().any() else np.nan
    fig, axes = cp._grid(plt, len(filters), panel=(4.2, 3.2))
    n = max(1, len(groups))
    span = np.ptp(_time_x(t, t0)) if len(t) else 1.0
    for ax, f in zip(axes, filters):
        ax.set_title(f.upper(), fontsize=10)
        tf = t[t['filter'] == f]
        if tr_all is not None:
            a = tr_all[(tr_all['filter'] == f) & (tr_all['sca'] == 0) & (tr_all['cell_x'] < 0)]
            if len(a):
                ax.plot(_time_x(a, t0), a[val], 's--', color=cp._INK, ms=4, lw=1.2, zorder=5)
        for i, g in enumerate(groups):
            gg = tf[tf['color_group'] == g]
            if len(gg):
                dx = (i - (n - 1) / 2) * 0.012 * (span or 1.0)     # small offsets: bars apart
                ax.errorbar(_time_x(gg, t0) + dx, gg[val], gg[err], fmt='o-', color=gcol[g],
                            ms=4, lw=1.3, capsize=2)
        ax.axhline(0, color=cp._TEXT, lw=0.6)
        _mark_segments(ax, tf, lambda g: _time_x(g, t0))
        ax.set_ylabel('flux change vs ref (%)' if value == 'pct' else 'Δmag vs ref (mmag)',
                      fontsize=9)
        _label_x(ax, tf, t0)
    items = [(gcol[g], labels.get(g, str(g)), 'o', '-') for g in groups]
    if tr_all is not None:
        items.append((cp._INK, 'all stars', 's', '--'))
    ref = trc['ref_epoch'].iloc[0] if len(trc) else ''
    return _done(fig, path, f'{title}: median change vs {ref} by stellar colour '
                            f'(+ = brighter)', cp._legend(plt, items))


@cp.themed('light')
def plot_change_vs_color(chc, bins, slopes, path=None, *, title='', name='colour',
                         filters=None):
    """Each star's change vs its colour, per filter: binned medians at every
    epoch (lines), the colour-only fit (dashed) and the stars of the last epoch
    (grey dots). A flat line = the same change for every colour (grey)."""
    import matplotlib.pyplot as plt
    d = chc[(chc['color_group'] > 0) & (chc['epoch'] != chc['ref_epoch'])]
    filters = filters or filter_order(d['filter'].unique())
    colors = _epoch_colors(d['epoch_key'])
    labels = dict(zip(d['epoch_key'], d['epoch']))
    fig, axes = cp._grid(plt, len(filters), panel=(4.2, 3.4))
    for ax, f in zip(axes, filters):
        ax.set_title(f.upper(), fontsize=10)
        df_f = d[d['filter'] == f]
        if df_f.empty:
            continue
        last = df_f[df_f['epoch_key'] == df_f['epoch_key'].max()]
        ax.scatter(last['color'], last['pct'], s=2, color=cp._TEXT, alpha=0.25, linewidths=0,
                   rasterized=True)
        bf = bins[bins['filter'] == f] if len(bins) else bins
        lo, hi = [], []
        for ek in sorted(df_f['epoch_key'].unique()):
            b = bf[bf['epoch_key'] == ek]
            if len(b):
                ax.errorbar(b['color'], b['pct'], b['pct_err'], fmt='o-', color=colors[ek],
                            ms=4, lw=1.3, capsize=2, zorder=4)
                lo.append((b['pct'] - b['pct_err']).min())
                hi.append((b['pct'] + b['pct_err']).max())
            s = slopes[(slopes['filter'] == f) & (slopes['epoch_key'] == ek)
                       & (slopes['sca'] == 0)] if len(slopes) else slopes
            if len(s):
                s = s.iloc[0]
                xx = np.array([s['color_p10'], s['color_p90']])
                ax.plot(xx, _PCT_PER_MMAG * (s['offset_mmag'] + s['slope_mmag']
                                             * (xx - s['color0'])),
                        '--', color=colors[ek], lw=1, zorder=3)
        if lo:
            pad = max(0.3, 0.25 * (max(hi) - min(lo)))
            ax.set_ylim(min(min(lo), 0) - pad, max(max(hi), 0) + pad)
        ax.set_xlim(cp._color_range(df_f['color'].to_numpy(float), lo=1, hi=99))
        ax.axhline(0, color=cp._TEXT, lw=0.6)
        ax.set_xlabel(f'{name} (AB)', fontsize=9)
        ax.set_ylabel('flux change vs ref (%)', fontsize=9)
        s = slopes[(slopes['filter'] == f) & (slopes['sca'] == 0)] if len(slopes) else slopes
        if len(s):
            s = s.loc[s['epoch_key'].idxmax()]
            cp._note(ax, f'{s["epoch"]}: {s["slope_pct"]:+.2f} ± {s["slope_pct_err"]:.2f} '
                         f'% per mag\n(with mag term {s["slope_magfit_pct"]:+.2f} ± '
                         f'{s["slope_magfit_pct_err"]:.2f})', loc='lower left')
    ref = d['ref_epoch'].iloc[0] if len(d) else ''
    legend = cp._legend(plt, [(colors[k], labels[k], 'o', '-') for k in sorted(colors)][:10])
    return _done(fig, path, f'{title}: change of each star vs its colour, vs {ref} '
                            f'(binned medians; dashed = fit)', legend)


@cp.themed('light')
def plot_change_color_mag(cm, path=None, *, title='', labels=None, filters=None):
    """Change vs reference-epoch magnitude at each filter's last epoch, one line
    per colour group: lines apart at the same magnitude = a colour effect;
    lines that slope together = a magnitude effect."""
    import matplotlib.pyplot as plt
    filters = filters or filter_order(cm['filter'].unique())
    groups = sorted(int(g) for g in cm['color_group'].unique())
    gcol = _group_colors(groups)
    labels = labels or {g: f'group {g}' for g in groups}
    fig, axes = cp._grid(plt, len(filters), panel=(4.2, 3.2))
    for ax, f in zip(axes, filters):
        t = cm[cm['filter'] == f]
        if t.empty:
            ax.set_title(f.upper(), fontsize=10)
            continue
        t = t[t['epoch_key'] == t['epoch_key'].max()]
        ax.set_title(f'{f.upper()}  {t["epoch"].iloc[0]}', fontsize=10)
        for i, g in enumerate(groups):
            gg = t[t['color_group'] == g]
            if len(gg):
                ax.errorbar(gg['mag'] + (i - (len(groups) - 1) / 2) * 0.04, gg['pct'],
                            gg['pct_err'], fmt='o-', color=gcol[g], ms=4, lw=1.3, capsize=2)
        ax.axhline(0, color=cp._TEXT, lw=0.6)
        ax.set_xlabel(f'{f.upper()} in the reference epoch (AB)', fontsize=9)
        ax.set_ylabel('flux change vs ref (%)', fontsize=9)
    ref = cm['ref_epoch'].iloc[0] if len(cm) else ''
    legend = cp._legend(plt, [(gcol[g], labels.get(g, str(g)), 'o', '-') for g in groups])
    return _done(fig, path, f'{title}: change vs {ref} by magnitude and colour, last epoch',
                 legend)


@cp.themed('light')
def plot_color_slopes(slopes, path=None, *, title='', name='colour', filters=None, t0=None):
    """Colour term (% flux change per mag of colour) vs time, per filter, from
    the colour-only fit and the fit with a magnitude term. 0 = grey change.
    t0 = time zero (MJD; the reference epoch's, e.g. the trend table's first
    mjd; default the first fitted epoch)."""
    import matplotlib.pyplot as plt
    t = slopes[slopes['sca'] == 0]
    filters = filters or filter_order(t['filter'].unique())
    if t0 is None:
        t0 = np.nanmin(t['mjd']) if t['mjd'].notna().any() else np.nan
    fig, axes = cp._grid(plt, len(filters), panel=(4.2, 3.2))
    span = np.ptp(_time_x(t, t0)) if len(t) else 1.0
    for ax, f in zip(axes, filters):
        ax.set_title(f.upper(), fontsize=10)
        g = t[t['filter'] == f]
        x = _time_x(g, t0)
        ax.errorbar(x, g['slope_pct'], g['slope_pct_err'], fmt='o-', color=cp._STAR, ms=4,
                    lw=1.3, capsize=2)
        ax.errorbar(x + 0.015 * (span or 1.0), g['slope_magfit_pct'],
                    g['slope_magfit_pct_err'], fmt='o--', color=cp._GALAXY, ms=4, lw=1,
                    capsize=2, mfc='none')
        ax.axhline(0, color=cp._TEXT, lw=0.6)
        ax.set_ylabel(f'% change per mag of {name}', fontsize=9)
        _label_x(ax, g, t0)
    legend = cp._legend(plt, [(cp._STAR, 'colour only', 'o', '-'),
                              (cp._GALAXY, 'colour + magnitude terms', 'o', '--')])
    ref = t['ref_epoch'].iloc[0] if len(t) else ''
    return _done(fig, path, f'{title}: colour term of the change vs {ref} '
                            f'(+ = red stars got brighter than blue)', legend)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def parse_region(spec):
    """'SCA:X0:X1:Y0:Y1' -> (sca, x0, x1, y0, y1) ints."""
    parts = [int(p) for p in spec.replace(',', ':').split(':')]
    if len(parts) != 5:
        raise argparse.ArgumentTypeError('--region needs SCA:X0:X1:Y0:Y1')
    return tuple(parts)


def build_parser():
    ap = argparse.ArgumentParser(
        prog='roman-trend',
        description='Short-term (back-to-back) repeatability and epoch-to-epoch trends of '
                    'stellar photometry, per filter, SCA and detector region, from a '
                    'roman-catalog detections table.',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument('path', metavar='PATH',
                    help='roman-catalog output: the program folder, its catalog/ folder, or '
                         'a *_detections.csv/.parquet/.fits file (or with --forced, '
                         'roman-catalog-force\'s *_forced.csv)')
    ap.add_argument('--update-catalog', action='store_true',
                    help='First bring the catalog up to date with roman-catalog --update (only '
                         'exposures that are new or whose roman-phot files changed are read; '
                         'the rest comes from the existing catalog, whose sources keep their '
                         'IDs), then trend it. Selection = the one stored with the catalog '
                         'unless --catalog-args gives one. No catalog yet = a normal build')
    ap.add_argument('--catalog-args', default='', metavar='"ARGS"',
                    help='roman-catalog options for --update-catalog, as one string, e.g. '
                         '"--select EP3 --select EP4 --select EP5 --exclude \'EP5 O1\'" (a '
                         'selection given here replaces the stored one: give all of it)')
    ap.add_argument('--forced', action='store_true',
                    help='Use roman-catalog-force\'s per-detection table '
                         '(catalog/forced/{prefix}_forced.csv: every catalog source measured at '
                         'its catalog position in every covering exposure) instead of the '
                         'blind detections; output to PROGRAM/analysis/trend_forced')
    ap.add_argument('--flux', choices=FLUX_VARIANTS, default=None,
                    help="Photometry to trend instead of the table's flux: aperture or ePSF, on "
                         "the data or on data + dumo (columns flux_{aper,psf,aper_dumo,psf_dumo}); "
                         "the output prefix gets _VARIANT")
    ap.add_argument('--psf-chi2r-clip', type=float, default=3.0, metavar='K',
                    help='Drop star detections whose ePSF fit chi2r is more than K robust sigma '
                         'above the chi2r locus of their filter, SCA and 0.5-mag bin (log10 '
                         'chi2r); 0 = off')
    ap.add_argument('--max-psf-chi2r', type=float, default=None, metavar='X',
                    help='Also drop star detections with ePSF fit chi2r above X (chi2r grows '
                         'with flux, so this mostly removes bright stars)')
    ap.add_argument('--no-psf-cut', action='store_true',
                    help='No ePSF quality cut at all (also keeps failed/extrapolated fits and '
                         'aperture-fallback fluxes)')
    ap.add_argument('--sources', default=None, metavar='FILE',
                    help='Only these stars: a CSV with a roman_source_id column, or one id '
                         'per line')
    ap.add_argument('--ee-correct', action='store_true',
                    help="Scale each exposure/SCA's fluxes by median EE / its own ePSF's EE "
                         "inside --ee-radius (roman-phot's fixed aperture + static STPSF "
                         "ap_corr don't follow PSF changes); needs the *_epsf.fits files")
    ap.add_argument('--ee-radius', type=float, default=3.75, metavar='PX',
                    help="roman-phot's aperture radius in pixels (2.5 x --fwhm 1.5; "
                         "default: %(default)s)")
    ap.add_argument('--cog-correct', nargs='?', const='auto', default=None, metavar='CSV',
                    help="Scale each exposure/SCA's fluxes by roman-cog's measured aperture "
                         "ratio F(3.75 px)/F(--cog-radius) of its own stars, relative to the "
                         "filter/SCA median (CSV default: PROGRAM/analysis/cog/cog_ratios.csv). "
                         "Multiplies with --ee-correct when both are given")
    ap.add_argument('--cog-radius', type=float, default=10.0, metavar='PX',
                    help='Large radius of the roman-cog ratio (default: %(default)s)')
    ap.add_argument('--filter', default=None, help='Filters, e.g. F158,F213 (default: all)')
    ap.add_argument('--scas', default=None, help='SCAs to use, e.g. 1,10 (default: all)')
    ap.add_argument('--kinds', default='point',
                    help='Detection kinds to use: point, bright_star (saturated cores, ePSF '
                         'flux), extended')
    ap.add_argument('--epoch-by', choices=EPOCH_BY, default='pass',
                    help='What one epoch is: a pass of the execution plan, one visit, or one '
                         'UTC day')
    ap.add_argument('--ref-epoch', default='first',
                    help="Reference epoch label (e.g. 'EP3 P1'), 'first' or 'mean'")
    ap.add_argument('--segments', default='auto', metavar='auto|none|EPOCH[=LINK],...',
                    help="Runs of epochs at one pointing and roll, each trended against its "
                         "own first epoch and stitched to the one before at a link epoch "
                         "(same throughput assumed). 'auto' = a new segment when PA_V3 moves "
                         "by more than --pa-tol or the V1 pointing by more than "
                         "--pointing-tol; 'none' = one segment (per-star references across "
                         "a roll change); or the epochs that start a segment, e.g. 'EP4 P2' "
                         "or 'EP4 P2=EP4 P1' (default link: the epoch before)")
    ap.add_argument('--stitch', choices=('region', 'stars'), default='region',
                    help="How a later segment is tied to the one before. 'region': per filter "
                         "and region (field, SCA, cell), shift the segment's trend by the "
                         "region's change at the link epoch. 'stars': carry each star through "
                         "the link on its own (its change since the new segment's first epoch "
                         "+ its own change at the link), so the field and per-SCA trends use "
                         "only the stars seen on both sides of the roll change (per SCA: those "
                         "that stayed on that SCA); cells and --region boxes are still "
                         "stitched by region (a star does not stay in its cell)")
    ap.add_argument('--pa-tol', type=float, default=0.1, metavar='DEG',
                    help='--segments auto: PA_V3 change that starts a new segment')
    ap.add_argument('--pointing-tol', type=float, default=10.0, metavar='ARCSEC',
                    help='--segments auto: V1 pointing change that starts a new segment')
    ap.add_argument('--max-mag-err', type=float, default=0.02,
                    help='Stars in the trend need an epoch-mean mag error below this')
    ap.add_argument('--floor-err', type=float, default=0.01,
                    help='Repeatability floor from stars with visit-mean mag error below this')
    ap.add_argument('--drop-exposures', action='append', default=None, metavar='SPEC,...',
                    help='Leave these exposures out (repeatability and trend; repeatable): '
                         'N = exposure N of every visit, FILTER:N = exposure N of that filter '
                         "(e.g. F062:1), FILTER:N:EPOCH (e.g. 'F062:1:EP3 P2', or 'F062:1:EP3' "
                         'for every EP3 pass), a visit_id, an exp_label, or '
                         "a visit spec like roman-catalog --exclude ('EP4 O1')")
    ap.add_argument('--drop-list', default=None, metavar='FILE',
                    help='Text file of more --drop-exposures specs, one per line (# comments)')
    ap.add_argument('--max-zp-offset', type=float, default=None, metavar='MMAG',
                    help='Also leave out every exposure whose zeropoint is more than this off '
                         'the rest of its visit (iterative)')
    ap.add_argument('--cell', type=int, default=None,
                    help='Also trend per superpixel cell of this many pixels (on the 4096 '
                         'grid; 128 = one readout channel) and map the last epoch')
    ap.add_argument('--region', type=parse_region, default=None, metavar='SCA:X0:X1:Y0:Y1',
                    help='Trend only this box (science-array pixels, roman-phot x/y)')
    ap.add_argument('--color', default='auto', metavar='SPEC',
                    help="Stellar colour for the colour plots: 'auto' (bluest - reddest filter "
                         "in the table), two filters such as F062-F158, 'gaia' (G - RP of the "
                         "Gaia-matched stars), or 'none'")
    ap.add_argument('--color-groups', type=int, default=3,
                    help='Split the trend stars into this many colour groups of equal size')
    ap.add_argument('--color-edges', default=None, metavar='C1,C2,...',
                    help='Colour group edges instead of equal-size groups (e.g. 1.0,1.6)')
    ap.add_argument('--max-color-err', type=float, default=0.05,
                    help='Stars need a colour error below this for the colour plots')
    ap.add_argument('--min-stars', type=int, default=10,
                    help='Minimum stars per filter/epoch/region for a trend point')
    dg = ap.add_argument_group('large dithers and crowding (roman_dither)')
    dg.add_argument('--dither', choices=('auto', 'on', 'off'), default='auto',
                    help='Repeatability across visits of one filter at different pointings '
                         '(e.g. 1008): visit means compared star by star, raw and after a '
                         'zeropoint per SCA (or --dither-cell) + grey offset per visit. auto = '
                         'when some star is in two visits of one filter in one epoch')
    dg.add_argument('--dither-cell', type=int, default=None, metavar='PX',
                    help='Fit the zeropoints per cell of PX pixels (divides 4096) instead of '
                         'per SCA: a star flat')
    dg.add_argument('--no-dither-visit-term', action='store_true',
                    help='No grey offset per visit in the zeropoint model')
    dg.add_argument('--dither-boot', type=int, default=20, metavar='N',
                    help='Bootstrap resamples (over stars) for the zeropoint errors (default 20)')
    dg.add_argument('--crowd-radius', type=float, default=0.5, metavar='ARCSEC',
                    help='Crowding: catalogued neighbours within this radius; repeatability per '
                         'bin of their flux / the star\'s (default 0.5; 0 = off)')
    ap.add_argument('--out-dir', default=None,
                    help='Output folder (default: PROGRAM/analysis/trend)')
    ap.add_argument('--name', default=None, help='File prefix (default: the catalog prefix)')
    ap.add_argument('--title', default=None, help='Plot title prefix (default: the prefix)')
    ice = ap.add_argument_group('ice model (roman_ice; --ice turns it on)')
    ice.add_argument('--ice', action='store_true',
                     help='Fit a thin-film ice model to the trend: ice on a one-layer A/R coating, '
                          'thickness growing linearly in time; the coating jointly over every '
                          'filter, the growth rate per SCA, for the field and per --cell')
    roman_ice.add_ice_args(ice)
    return ap


def read_sources(path):
    """roman_source_ids from a file: a CSV with a roman_source_id column, or
    one id per line ('#' comments)."""
    import pandas as pd
    with open(path) as fh:
        first = fh.readline()
    if 'roman_source_id' in first.split(','):
        return set(pd.read_csv(path, usecols=['roman_source_id'])['roman_source_id'].astype(str))
    with open(path) as fh:
        return {s.strip() for s in fh if s.strip() and not s.startswith('#')}


def epsf_ee(path, radius):
    """Fraction of a roman-phot ePSF ({exp}_sca{NN}_epsf.fits, oversampled,
    sum / OVERSAMP² = 1) inside `radius` native pixels of its centre."""
    from astropy.io import fits
    from photutils.aperture import CircularAperture
    with fits.open(path) as h:
        img = np.asarray(h[0].data, float)
        os_ = int(h[0].header.get('OVERSAMP', 1))
    c = ((img.shape[1] - 1) / 2, (img.shape[0] - 1) / 2)
    s = CircularAperture(c, radius * os_).do_photometry(np.nan_to_num(img), method='exact')[0][0]
    return s / os_ ** 2


def ee_corrections(df, det_path, radius, *, workers=16, quiet=False):
    """Per (exp_label, sca): EE(radius) of that exposure's own ePSF and the
    factor ee_ref / ee, ee_ref = median over the filter and SCA's exposures.

    roman-phot's aperture is a fixed radius (2.5 × --fwhm) and its ap_corr a
    static STPSF EE, so a focus change (1043: FWHM −0.1 to −0.2 px between
    EP3 P4 and P5) changes the measured flux; this puts each exposure on the
    filter/SCA's median PSF. NaN factor = no ePSF file."""
    import pandas as pd
    from concurrent.futures import ThreadPoolExecutor
    prog = os.path.dirname(table_layout(det_path)[2])
    keys = df[['exp_label', 'sca', 'filter']].drop_duplicates().itertuples(index=False)
    keys = list(keys)

    def one(k):
        p = os.path.join(prog, 'exposures', k.exp_label,
                         f'{k.exp_label}_sca{int(k.sca):02d}_epsf.fits')
        return epsf_ee(p, radius) if os.path.exists(p) else np.nan
    with ThreadPoolExecutor(workers) as pool:        # network mounts: latency-bound
        ee = list(pool.map(one, keys))
    t = pd.DataFrame(keys).assign(ee=ee)
    t['ee_ref'] = t.groupby(['filter', 'sca'])['ee'].transform('median')
    t['factor'] = t['ee_ref'] / t['ee']
    if not quiet:
        _log(f'EE({radius:g} px) from {int(t["ee"].notna().sum())} of {len(t)} exposure/SCA '
             f'ePSFs; factor {np.nanmin(t["factor"]):.4f}-{np.nanmax(t["factor"]):.4f}, '
             f'{int(t["ee"].isna().sum())} without an ePSF (their detections are dropped)')
    return t


def cog_corrections(df, det_path, path, radius, *, quiet=False):
    """Per (exp_label, sca): factor = ratio_ref / ratio, ratio = roman-cog's median
    F(3.75 px) / F(radius) of the exposure's own stars, ratio_ref = median over the
    filter and SCA's exposures. NaN = not measured (detections dropped)."""
    import pandas as pd
    if path == 'auto':
        prog = os.path.dirname(table_layout(det_path)[2])
        path = os.path.join(prog, 'analysis', 'cog', 'cog_ratios.csv')
    col = f'ratio_r{radius:g}'
    c = pd.read_csv(path)
    if col not in c:
        raise SystemExit(f'--cog-correct: no {col} in {path}')
    keys = df[['exp_label', 'sca', 'filter']].drop_duplicates()
    t = keys.merge(c[['exp_label', 'sca', col, 'n_stars']], on=['exp_label', 'sca'], how='left')
    t = t.rename(columns={col: 'ratio'})
    t['ratio_ref'] = t.groupby(['filter', 'sca'])['ratio'].transform('median')
    t['factor'] = t['ratio_ref'] / t['ratio']
    if not quiet:
        _log(f'--cog-correct {path} (r = {radius:g} px): {int(t["ratio"].notna().sum())} of '
             f'{len(t)} exposure/SCAs, factor {np.nanmin(t["factor"]):.4f}-'
             f'{np.nanmax(t["factor"]):.4f}, {int(t["ratio"].isna().sum())} without '
             f'(their detections are dropped)')
    return t


def apply_ee_correction(df, corr):
    """Fluxes × the (exp_label, sca) factor; detections without one dropped."""
    f = df[['exp_label', 'sca']].merge(corr[['exp_label', 'sca', 'factor']],
                                       on=['exp_label', 'sca'], how='left')['factor'].to_numpy()
    ok = np.isfinite(f)
    df = df[ok].reset_index(drop=True)
    f = f[ok]
    df['flux'] = df['flux'] * f
    df['flux_err'] = df['flux_err'] * f
    df['mag'] = AB_UJY_ZP - 2.5 * np.log10(df['flux'])
    return df


def color_spec_on(spec):
    return (spec or 'none').strip().lower() not in ('none', 'off', '')


def apply_psf_cut(df, det_path, args, quiet=False):
    """main()'s ePSF quality cut: (df, per exposure/SCA cut table or None)."""
    if args.no_psf_cut:
        return df, None
    # A table with no ePSF flux at all (roman-l4 --star-flux aper04) trends
    # aperture fluxes on purpose: not having an ePSF flux is no reason to drop.
    all_aper = 'flux_method' in df and not (df['flux_method'] == 'psf').any()
    df = attach_psf_fit(df, det_path, quiet=quiet,
                        need_psf=getattr(args, 'flux', None) not in ('aper', 'aper_dumo')
                        and not all_aper)
    return psf_quality_cut(df, clip=args.psf_chi2r_clip, max_chi2r=args.max_psf_chi2r,
                           quiet=quiet)


def trend_by_color(df, ch, tr, args, *, det_path, out, title, kinds, scas, dropped, zp_err,
                   links=None, tr_links=None):
    """The colour part of main(): star colours, groups, population plots,
    trend per colour group, change vs colour and the colour term. `links`
    (segment_links) stitches segments: the colour-group trend like the main
    one, each star's change by its colour group's (else its SCA's) link in
    `tr_links` (stitched trend with the segments' reference epochs, default
    tr). With args.stitch == 'stars', `ch` is already chain_star_changes()'s
    (with the segments' reference epochs) and the colour-group trend is
    star_trend()'s."""
    stars_mode = links is not None and getattr(args, 'stitch', 'region') == 'stars' \
        and 'link_dmag' in ch
    color = parse_color(args.color, table_filters(det_path) if args.color.lower() == 'auto'
                        else df['filter'].unique())
    if color is None:
        _log('fewer than two filters: no colour plots (or give --color gaia)')
        return
    need = [] if color == 'gaia' else list(color)
    dfc = df
    if any(f not in set(df['filter']) for f in need):
        dfc = load_detections(det_path, filters=need, kinds=kinds, scas=scas,
                              epoch_by=args.epoch_by, flux=args.flux, quiet=True)
        dfc = apply_psf_cut(dfc, det_path, args, quiet=True)[0]
        dfc = drop_exposures(dfc, labels=dropped, quiet=True)
    name = color_name(color)
    if color != 'gaia':
        summ = exposure_summaries(det_path, dfc.loc[dfc['filter'].isin(need), 'exp_label']
                                  .unique(), quiet=True)
        if 'zp_ab' in summ and len(summ) and np.allclose(summ['zp_ab'], 27.5):
            _log(f'{name}: every exposure has the 27.5 fallback zeropoint, so the colour is '
                 f'off by a constant; the groups (equal numbers of stars) are not')
    stars = star_colors(dfc, color, catalog=catalog_path(det_path),
                        max_err=args.max_color_err)
    edges = [float(v) for v in args.color_edges.split(',')] if args.color_edges else None
    trend_ids = ch['roman_source_id'].unique()
    have = stars.reindex(trend_ids)['color']
    edges = color_edges(have, args.color_groups, edges)
    _log(f'colour {name}: {int(np.isfinite(have).sum())} of {len(trend_ids)} trend stars have '
         f'one (error < {args.max_color_err}); group edges '
         f'{", ".join(f"{e:.3f}" for e in edges) or "none"}')
    if not np.isfinite(have).any():
        return
    chc = add_colors(ch, stars, edges)
    labels = color_group_labels(edges, name)
    groups = color_group_table(stars, chc, edges, name)
    groups.to_csv(out('color_groups.csv'), index=False, float_format='%.4f')
    keep = [c for c in ('color', 'color_err', 'class', 'gaia_g', 'gaia_g_rp') if c in stars]
    keep += [c for c in stars.columns if c.startswith(('mag_', 'err_'))]
    st = stars.loc[stars.index.isin(trend_ids), keep].copy()
    st['color_group'] = assign_color_groups(st['color'], edges)
    st.reset_index().to_csv(out('star_colors.csv'), index=False, float_format='%.4f')
    _log(f'wrote {out("color_groups.csv")}, {out("star_colors.csv")}')
    print(groups.to_string(index=False, float_format=lambda v: f'{v:.2f}'))
    plot_population(stars, chc, edges, color, out('population.png'), title=title)

    if stars_mode:
        trc = without_seg_refs(star_trend(chc[chc['color_group'] > 0], links,
                                          zp_errors=zp_err, min_n=args.min_stars,
                                          by=['color_group']))
        chc = without_seg_refs(chc)
    else:
        trc = trend(chc[chc['color_group'] > 0], min_n=args.min_stars, zp_errors=zp_err,
                    by=['color_group'])
    if trc.empty:
        _log('no colour-group trend points (too few stars per group)')
        return
    if not stars_mode:
        trc_full = stitch_trend(trc, links, quiet=True, keep_seg_ref=True)
        chc = stitch_star_changes(chc, links, [trc_full, tr if tr_links is None else tr_links])
        trc = without_seg_refs(trc_full)
    trc.insert(2, 'color_label', trc['color_group'].map(labels))
    trc.to_csv(out('trend_color.csv'), index=False, float_format='%.4f')
    _log(f'wrote {out("trend_color.csv")}')
    t0 = np.nanmin(tr['mjd']) if tr['mjd'].notna().any() else np.nan
    plot_trend_color(trc, out('trend_color.png'), title=title, labels=labels, tr_all=tr, t0=t0)
    slopes = color_slopes(chc, min_n=max(20, args.min_stars))
    bins = change_vs_color_bins(chc, min_n=args.min_stars)
    if slopes.empty:
        _log('too few stars with a colour for the colour term')
        return
    slopes.insert(1, 'color', name)
    slopes.to_csv(out('color_slope.csv'), index=False, float_format='%.4f')
    _log(f'wrote {out("color_slope.csv")}')
    plot_change_vs_color(chc, bins, slopes, out('trend_vs_color.png'), title=title, name=name)
    cm = change_by_color_mag(chc, min_n=args.min_stars)
    if len(cm):
        cm.insert(5, 'color_label', cm['color_group'].map(labels))
        cm.to_csv(out('trend_color_mag.csv'), index=False, float_format='%.4f')
        _log(f'wrote {out("trend_color_mag.csv")}')
        plot_change_color_mag(cm, out('trend_color_mag.png'), title=title, labels=labels)
    plot_color_slopes(slopes, out('color_slope.png'), title=title, name=name, t0=t0)
    w = slopes[slopes['sca'] == 0]
    print(w[['filter', 'epoch', 'n_fit', 'slope_pct', 'slope_pct_err', 'slope_magfit_pct',
             'slope_magfit_pct_err']].to_string(index=False, float_format=lambda v: f'{v:.3f}'))


@roman_cmdlog.logged('roman-trend')
def main(argv=None):
    import matplotlib
    matplotlib.use('Agg')
    args = build_parser().parse_args(argv)
    if args.update_catalog:
        if args.forced:
            raise SystemExit('[roman_trend] --update-catalog updates the blind catalog; the forced '
                             'table needs roman-catalog-force after it (then --forced)')
        rc = update_catalog(args.path, args.catalog_args)
        if rc:
            return rc
    det_path, exp_path, out_dir = find_inputs(args.path, forced=args.forced)
    out_dir = args.out_dir or out_dir
    prefix, forced, _, _ = table_layout(det_path)
    name = args.name or prefix or 'trend'
    if args.flux:
        name += f'_{args.flux}'
    if args.region is not None:
        name += '_region_{}_{}-{}_{}-{}'.format(*args.region)
    title = args.title or (f'{name} (forced)' if forced else name)
    if args.cell and (args.cell < 16 or _SCA_FULL % args.cell):
        raise SystemExit('[roman_trend] --cell must divide 4096 (e.g. 128, 256, 512, 1024)')
    if args.dither_cell and (args.dither_cell < 16 or _SCA_FULL % args.dither_cell):
        raise SystemExit('[roman_trend] --dither-cell must divide 4096 (e.g. 512, 1024)')

    filters = args.filter.split(',') if args.filter else None
    kinds = [k.strip() for k in args.kinds.split(',')]
    scas = [int(s) for s in args.scas.split(',')] if args.scas else None
    df = load_detections(det_path, exposures=exp_path, filters=filters, kinds=kinds, scas=scas,
                         epoch_by=args.epoch_by, flux=args.flux)
    if args.sources:
        keep = read_sources(args.sources)
        n0 = len(df)
        df = df[df['roman_source_id'].astype(str).isin(keep)].reset_index(drop=True)
        _log(f'--sources: {len(keep)} ids, {df["roman_source_id"].nunique()} found; '
             f'{len(df)} of {n0} detections kept')
    df, psf_cut = apply_psf_cut(df, det_path, args)
    corrections = {}                 # kind -> factor table; EE and COG multiply if both
    if args.ee_correct and not df.empty:
        corrections['ee_corr'] = ee_corrections(df, det_path, args.ee_radius)
        df = apply_ee_correction(df, corrections['ee_corr'])
    if args.cog_correct and not df.empty:
        corrections['cog_corr'] = cog_corrections(df, det_path, args.cog_correct, args.cog_radius)
        df = apply_ee_correction(df, corrections['cog_corr'])
    if df.empty:
        _log('no detections left after the selection')
        return 1
    os.makedirs(out_dir, exist_ok=True)
    out = lambda s: os.path.join(out_dir, f'{name}_{s}')     # noqa: E731
    if psf_cut is not None:
        psf_cut.to_csv(out('psf_cut.csv'), index=False)
        _log(f'wrote {out("psf_cut.csv")}')
    for kind, corr in corrections.items():
        corr.to_csv(out(f'{kind}.csv'), index=False, float_format='%.6f')
        _log(f'wrote {out(kind + ".csv")}')

    ep = epochs_table(df)
    _log('epochs:\n' + ep.to_string(index=False))

    # Exposures to leave out: the user's specs, then (on what is left) the
    # zeropoint outliers. They leave the repeatability statistics and the
    # trend; the exposure zeropoint table and plot keep them, marked.
    specs = [s for a in (args.drop_exposures or []) for s in a.split(',') if s.strip()]
    if args.drop_list:
        specs += read_drop_list(args.drop_list)
    dropped = {}
    for sp in specs:
        m = drop_spec_mask(df, sp)
        if not m.any():
            _log(f'exposure spec {sp!r} matches no detection')
        for lab in df.loc[m, 'exp_label'].unique():
            dropped.setdefault(lab, 'user')
    rep_all = repeatability(df, floor_err=args.floor_err)
    if args.max_zp_offset is not None and not rep_all['offsets'].empty:
        rest = df[~df['exp_label'].isin(list(dropped))]
        rex = repeatability(rest, floor_err=args.floor_err)['exposures'] if dropped \
            else rep_all['exposures']
        for lab in outlier_exposures(rex, args.max_zp_offset):
            dropped.setdefault(lab, 'zp_offset')
    if dropped:
        df = drop_exposures(df, labels=list(dropped))
        rep = repeatability(df, floor_err=args.floor_err)
        if not rep_all['offsets'].empty:
            _log('repeatability with every exposure (the tables below leave out the dropped '
                 'ones):\n' + rep_all['filters'].to_string(
                     index=False, float_format=lambda v: f'{v:.2f}'))
    else:
        rep = rep_all
    zp_err = None
    if rep['offsets'].empty:
        _log('no star seen twice in one visit: no repeatability')
    else:
        exps = rep_all['exposures'].copy()
        exps['dropped'] = exps['exp_label'].map(dropped).fillna('')
        summ = exposure_summaries(det_path, exps['exp_label'].unique())
        if len(summ):
            med = summ.drop(columns='sca').groupby('exp_label').median()
            exps = exps.join(med, on='exp_label')
        if psf_cut is not None:
            c = psf_cut.groupby('exp_label')[['n', 'n_cut']].sum()
            exps['psf_cut_frac'] = exps['exp_label'].map(c['n_cut'] / c['n'].clip(lower=1))
        tables = {'filters': rep['filters'], 'mag': rep['mag'], 'visits': rep['visits'],
                  'exposures': exps}
        for k, t in tables.items():
            t.to_csv(out(f'repeat_{k}.csv'), index=False, float_format='%.4f')
            _log(f'wrote {out(f"repeat_{k}.csv")}')
        plot_repeat(rep, out('repeat.png'), title=title)
        plot_repeat_exposures({'exposures': exps}, out('repeat_exposures.png'), title=title)
        print(rep['filters'].to_string(index=False, float_format=lambda v: f'{v:.2f}'))
        zp_err = epoch_zp_errors(rep['exposures'])
    roman_dither.run(df, rep, out, det_path=det_path, title=title, args=args,
                     pointings=exposure_pointings(det_path, exp_path,
                                                  df['exp_label'].unique()))

    if df['epoch_key'].nunique() < 2:
        _log('one epoch only: no trend')
        return 0
    ef = epoch_fluxes(df)
    segs = find_segments(df, exposure_pointings(det_path, exp_path, df['exp_label'].unique()),
                         spec=args.segments, pa_tol=args.pa_tol,
                         pointing_tol=args.pointing_tol)
    segs.to_csv(out('segments.csv'), index=False, float_format='%.6f')
    _log('segments (pointing and roll per epoch):\n' + segs.to_string(
        index=False, float_format=lambda v: f'{v:.3f}'))
    ch, links = changes_by_segment(ef, segs, ref_epoch=args.ref_epoch,
                                   max_err=args.max_mag_err)
    # tr_full keeps each later segment's own reference epoch (= its link value):
    # drawn hollow in the plot, used to find links, not written to trend.csv.
    tr_full, chs = stitched_trend(ch, links, stitch=args.stitch, cell=args.cell,
                                  region=args.region, min_n=args.min_stars, zp_errors=zp_err)
    ch_color = ch if chs is None else chs
    tr = without_seg_refs(tr_full)
    if links is not None:
        chk = cross_segment_check(ef, links, max_err=args.max_mag_err, min_n=args.min_stars)
        lt = links[links['link_epoch'].notna()]
        if len(chk):
            lt = lt.merge(chk, on=['filter', 'segment', 'link_epoch', 'seg_ref_epoch'],
                          how='left')
        if len(tr):
            # The whole-field (or --region) offset each segment was shifted by.
            w = tr[(tr['sca'] == (args.region[0] if args.region else 0)) & (tr['cell_x'] < 0)]
            w = w[['filter', 'epoch', 'dmag_mmag', 'dmag_err_mmag']].rename(
                columns={'epoch': 'link_epoch', 'dmag_mmag': 'link_mmag',
                         'dmag_err_mmag': 'link_err_mmag'})
            lt = lt.merge(w, on=['filter', 'link_epoch'], how='left')
        if chs is not None:
            # --stitch stars: how many of the segment's stars the link carried on.
            k = ['filter', 'segment']
            n_all = ch[ch['segment'] > 1].groupby(k)['roman_source_id'].nunique()
            n_kept = chs[chs['segment'] > 1].groupby(k)['roman_source_id'].nunique()
            lt = lt.join(n_all.rename('n_seg_stars'), on=k) \
                .join(n_kept.rename('n_carried'), on=k)
        lt.to_csv(out('segment_links.csv'), index=False, float_format='%.4f')
        _log(f'{segs["segment"].nunique()} segments stitched; wrote '
             f'{out("segment_links.csv")}:\n'
             + lt.to_string(index=False, float_format=lambda v: f'{v:.2f}'))
    if tr.empty:
        _log('no trend points (too few stars per epoch; try --min-stars or --max-mag-err)')
        return 0
    tr.to_csv(out('trend.csv'), index=False, float_format='%.4f')
    _log(f'wrote {out("trend.csv")}')
    plot_trend(tr_full, out('trend.png'), title=title)
    whole = tr[(tr['cell_x'] < 0) & (tr['sca'] == (args.region[0] if args.region else 0))]
    print(whole[['filter', 'epoch', 'n_stars', 'dmag_mmag', 'dmag_err_mmag', 'pct',
                 'pct_err']].to_string(index=False, float_format=lambda v: f'{v:.2f}'))
    if color_spec_on(args.color):
        chr_ = ch_color[in_region(ch_color, args.region)] if args.region is not None \
            else ch_color
        trend_by_color(df, chr_, tr, args, det_path=det_path, out=out, title=title,
                       kinds=kinds, scas=scas, dropped=list(dropped), zp_err=zp_err,
                       links=links, tr_links=tr_full)
    if args.cell and args.region is None:
        last = tr[tr['cell_x'] >= 0].groupby('filter')['epoch_key'].max()
        for f, k in last.items():
            e = tr.loc[(tr['filter'] == f) & (tr['epoch_key'] == k), 'epoch'].iloc[0]
            if e == tr.loc[tr['filter'] == f, 'ref_epoch'].iloc[0]:
                continue
            plot_cell_map(tr, f, e, args.cell, out(f'trend_cells_{f}.png'),
                          title=f'{title}: {f.upper()} {e} vs '
                                f'{tr["ref_epoch"].iloc[0]}, {args.cell}-px cells')
    if args.ice:
        roman_ice.run_from_args(tr, out, args, title=title,
                                cell=args.cell if args.region is None else None)
    return 0


if __name__ == '__main__':
    sys.exit(main())
