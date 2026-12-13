#!/usr/bin/env python
"""Forced cutouts of selected extended sources in every exposure that covers them.

roman-phot cuts zoo stamps only where it detected a source, so a galaxy seen
in F062 but not in F158 has no F158 tile. This second pass takes a target
list (by default the brightest extended sources that roman-ext-vet did not
flag), works out which exposure + SCA covers each target, re-streams only
those SCAs from MAST, and at every target position -- detected there or not
-- cuts a stamp and measures a forced aperture flux, plus the fraction of the
aperture that the pipeline's DQ flags as cosmic-ray jumps, persistence,
hot/warm or unusable pixels.

That fills the empty tiles, and it checks roman-ext-vet from the pixels:
a transient shows JUMP_DET pixels (or nothing) in its own exposure and a
blank sky in the repeats; persistence often carries the PERSISTENCE flag.

Usage
-----
    roman-zoo-force /data/phot/01084 --plan                 # what would be streamed
    roman-zoo-force /data/phot/01084 --n-objects 100        # -> 01084/analysis/forced/
    roman-zoo-force /data/phot/01084 --verdicts transient   # look at the flagged ones
    roman-zoo-force /data/phot/01084 --classification pair --execution-plan 1 --n-objects 0
                                     # every 'pair' of plan 1 -> analysis/forced_pair_plan01/

    # Outputs (prefix = 5-digit program; exposures split by pointing cluster
    # as in roman-zoo-align — control with --field-split-deg):
    #   {prefix}_forced.csv                       one row per target x covering exposure
    #   {prefix}_forced_targets.csv               one row per target; var_sigma =
    #                                             largest same-filter flux change
    #                                             between clean exposures / error
    #   fieldNN/{prefix}_fieldNN_lightcurves_pNN.png
    #                                             forced flux vs time (--lightcurves)
    #   fieldNN/{prefix}_fieldNN_forced_zoo_pNN.png
    #                                             rows = targets, columns = exposures
    #   fieldNN/{exp_label}_forced_stamps.fits    per exposure, roman-zoo-stamps layout
    #   fieldNN/diff/{filter}_{later}_minus_{earlier}.png
    #                                             same-filter forced diffs (unless --no-diff)
    #   {prefix}_{classes}_zoo_pNN.png            --classification only: one tile per
    #                                             target, from the exposure that flagged it

Needs the roman-phot catalogs (sky->pixel maps from the point sources) and,
for target selection, roman-ext-vet's CSV -- or, with --classification,
roman-phot's own labels (class / psf_flag / ext_flag, e.g. 'pair') read from
its catalogs. MAST access as for roman-phot.
"""

import argparse
import os
import sys
import time

import threading

import numpy as np

import roman_ext_vet as vet_mod
import roman_cmdlog

_DEFAULT_VERDICTS = ('confirmed', 'same_pixel', 'blend_split', 'single', 'unseen_faint')

# roman_datamodels.dqflags.pixel values (stable across releases).
_DQ = {'DO_NOT_USE': 1, 'SATURATED': 2, 'JUMP_DET': 4, 'PERSISTENCE': 32,
       'HOT': 2048, 'WARM': 4096}
_BAD = _DQ['DO_NOT_USE'] | _DQ['SATURATED']
_MISSIONS_LOCK = threading.Lock()


def _log(msg):
    print(f'[roman_zoo_force] {msg}', file=sys.stderr)


# ---------------------------------------------------------------------------
# Targets and plan
# ---------------------------------------------------------------------------

def select_targets(vet_csv, *, verdicts, n_objects, merge_arcsec=0.5, filters=None,
                   exclude_flags=('edge', 'multi', 'fragment', 'on_spike'), exp_labels=None):
    """Unique sky positions from roman-ext-vet's detections, brightest first.

    Each target is the brightest detection not yet claimed, and claims every
    unclaimed detection within `merge_arcsec` of it (no chaining: a galaxy
    shredded into fragments doesn't merge into one sprawling target). A target
    is kept when every detection it claims has a verdict in `verdicts`, so one
    flagged detection drops it from the default clean list, and `--verdicts
    transient` gives only transients. Detections with an ext_flag in
    `exclude_flags` are ignored (the zoo's cut by default; star_blend is not
    in it, since a foreground star on a real galaxy also sets it).
    `exp_labels` keeps only detections from those exposures (--execution-plan
    / --pass). `n_objects` 0 or None = all.
    """
    from scipy.spatial import cKDTree
    t = vet_mod._read(vet_csv, ['exp_label', 'filter', 'ra', 'dec', 'mag_ab', 'verdict',
                                'ext_flag'])
    ok = np.isfinite(t['ra']) & np.isfinite(t['dec']) & np.isfinite(t['mag_ab'])
    ok &= ~np.isin(t['ext_flag'].astype(str), list(exclude_flags))
    if filters:
        ok &= np.isin(np.char.upper(t['filter'].astype(str)), [f.upper() for f in filters])
    if exp_labels is not None:
        ok &= np.isin(t['exp_label'].astype(str), list(exp_labels))
    t = {k: v[ok] for k, v in t.items()}
    xyz = vet_mod._unit(t['ra'], t['dec'])
    tree = cKDTree(xyz)
    r = float(vet_mod._chord(merge_arcsec))
    claimed = np.zeros(len(xyz), bool)
    good_v = np.isin(t['verdict'].astype(str), list(verdicts))
    keep, n_det, filt, verd = [], [], [], []
    for i in np.argsort(t['mag_ab'], kind='stable'):
        if claimed[i]:
            continue
        mem = np.array([j for j in tree.query_ball_point(xyz[i], r) if not claimed[j]] or [i])
        claimed[mem] = True
        if not good_v[mem].all():
            continue
        keep.append(i)
        n_det.append(len(mem))
        filt.append(','.join(sorted(set(t['filter'][mem].astype(str)))))
        verd.append(','.join(sorted(set(t['verdict'][mem].astype(str)))))
        if n_objects and len(keep) == n_objects:
            break
    keep = np.array(keep, int)
    return dict(id=np.arange(1, len(keep) + 1), ra=t['ra'][keep], dec=t['dec'][keep],
                mag=t['mag_ab'][keep], n_det=np.array(n_det, int),
                det_filters=np.array(filt, dtype=str), verdicts=np.array(verd, dtype=str))


# roman-phot's labels a target can be picked by (--classification): the
# class, Fix F's psf_flag on rows it moved out of 'extended', Fix G's
# spike_ray, the artifact screen's too_sharp, the PSF fit's 'unmeasured',
# and the ext_flag on extended rows it kept.
CLASS_NAMES = ('extended', 'point', 'bright_star', 'artifact',
               'pair', 'size_locus', 'unmeasured',
               'star_fan', 'streak', 'masked_border', 'no_core', 'spike_ray', 'too_sharp',
               'edge', 'multi', 'star_blend', 'masked', 'on_spike', 'fragment')

# (table, x column, y column, brightness column): roman-phot's four catalogs.
_CLASS_TABLES = (('point_sources', 'x', 'y', 'mag_ab'),
                 ('bright_stars', 'x', 'y', 'mag_ab'),
                 ('extended_sources', 'x_centroid', 'y_centroid', 'mag_ab'),
                 ('artifacts', 'x_centroid', 'y_centroid', 'flux'))


def _str_col(t, name, n):
    """A label column as strings, '' where empty. A column with no value at
    all reads as numbers (-1 / NaN fill), i.e. all empty."""
    c = t.get(name)
    if c is None or c.dtype.kind not in 'US':
        return np.full(n, '', 'U16')
    c = np.char.strip(c.astype(str))
    return np.where(np.isin(c, ('nan', 'None', '--')), '', c)


def load_classified(e):
    """Every catalog row of one exposure with roman-phot's label for it.

    Returns column arrays: sca, x, y, ra, dec, mag, cls (class), flag
    (psf_flag, else ext_flag; '' when neither) and `label` = 'class' or
    'class:flag', which is what the forced table's phot_class column shows.
    Artifact rows have no mag_ab: theirs is -2.5 log10(segment flux) + the
    SCA's zp_ab (same MJy/sr units as the other catalogs). Cached on `e`.
    """
    if getattr(e, 'classified', None) is not None:
        return e.classified
    zp = _zp(e)
    parts = []
    for kind, xc, yc, bc in _CLASS_TABLES:
        t = vet_mod._read(os.path.join(e.path, f'{e.label}_{kind}.csv'),
                          ['sca', xc, yc, 'ra', 'dec', bc, 'class', 'psf_flag', 'ext_flag'])
        if t is None or 'ra' not in t or len(t['ra']) == 0:
            continue
        n = len(t['ra'])
        ok = np.isfinite(t['ra']) & np.isfinite(t['dec']) & np.isfinite(t[xc])
        sca = t['sca'].astype(int)
        b = t.get(bc, np.full(n, np.nan)).astype(float)
        if bc == 'flux':
            z = np.array([zp.get(int(s), np.nan) for s in sca])
            with np.errstate(invalid='ignore', divide='ignore'):
                b = np.where(b > 0, -2.5 * np.log10(np.where(b > 0, b, 1.0)) + z, np.nan)
        cls = _str_col(t, 'class', n)
        cls = np.where(cls != '', cls, kind.split('_')[0].rstrip('s'))
        if kind == 'bright_stars':
            cls = np.full(n, 'bright_star')
        pf, ef = _str_col(t, 'psf_flag', n), _str_col(t, 'ext_flag', n)
        flag = np.where(pf != '', pf, ef)
        parts.append(dict(sca=sca[ok], x=t[xc][ok].astype(float), y=t[yc][ok].astype(float),
                          ra=t['ra'][ok].astype(float), dec=t['dec'][ok].astype(float),
                          mag=b[ok], cls=cls[ok].astype('U16'), flag=flag[ok].astype('U16')))
    keys = ('sca', 'x', 'y', 'ra', 'dec', 'mag', 'cls', 'flag')
    if parts:
        out = {k: np.concatenate([q[k] for q in parts]) for k in keys}
    else:
        out = {k: np.array([], dtype=float if k in ('x', 'y', 'ra', 'dec', 'mag') else 'U16')
               for k in keys}
        out['sca'] = np.array([], int)
    out['label'] = np.array([c if not f else f'{c}:{f}' for c, f in zip(out['cls'], out['flag'])],
                            dtype='U32')
    out['xyz'] = vet_mod._unit(out['ra'], out['dec'])
    e.classified = out
    return out


def select_classified(exps, *, names, n_objects, merge_arcsec=0.5, filters=None,
                      exclude_flags=('edge', 'multi', 'fragment', 'on_spike')):
    """Targets = sky positions that roman-phot labelled with one of `names`
    (class, psf_flag or ext_flag) in at least one exposure, brightest first.

    Same merging as `select_targets` (brightest unclaimed detection claims
    the others within `merge_arcsec`, no chaining), over the labelled
    detections only. `n_objects` 0 or None = all of them. Rows with an
    ext_flag in `exclude_flags` are ignored unless that flag was asked for.
    Each target records the exposure + SCA of its brightest labelled
    detection (`src_exp`, `src_sca`): the class zoo cuts its tile there.
    """
    from scipy.spatial import cKDTree
    names = [n.strip() for n in names if n.strip()]
    excl = [f for f in exclude_flags if f not in names]
    filters = {f.upper() for f in filters} if filters else None
    cols = {k: [] for k in ('ra', 'dec', 'mag', 'filter', 'exp', 'sca', 'label')}
    for e in exps:
        if filters and e.filter.upper() not in filters:
            continue
        c = load_classified(e)
        sel = np.isin(c['cls'], names) | np.isin(c['flag'], names)
        sel &= ~np.isin(c['flag'], excl)
        n = int(sel.sum())
        for k, v in (('ra', c['ra'][sel]), ('dec', c['dec'][sel]), ('mag', c['mag'][sel]),
                     ('filter', np.full(n, e.filter)), ('exp', np.full(n, e.label)),
                     ('sca', c['sca'][sel]), ('label', c['label'][sel])):
            cols[k].append(v)
    t = {k: (np.concatenate(v) if v else np.array([])) for k, v in cols.items()}
    empty = dict(id=np.array([], int), ra=np.array([]), dec=np.array([]), mag=np.array([]),
                 n_det=np.array([], int), n_exp=np.array([], int),
                 det_filters=np.array([], str), classes=np.array([], str),
                 src_exp=np.array([], str), src_sca=np.array([], int))
    if len(t['ra']) == 0:
        return empty
    xyz = vet_mod._unit(t['ra'], t['dec'])
    tree = cKDTree(xyz)
    r = float(vet_mod._chord(merge_arcsec))
    claimed = np.zeros(len(xyz), bool)
    keep, n_det, n_exp, filt, lab = [], [], [], [], []
    for i in np.argsort(np.where(np.isfinite(t['mag']), t['mag'], np.inf), kind='stable'):
        if claimed[i]:
            continue
        mem = np.array([j for j in tree.query_ball_point(xyz[i], r) if not claimed[j]] or [i])
        claimed[mem] = True
        keep.append(i)
        n_det.append(len(mem))
        n_exp.append(len(set(t['exp'][mem])))
        filt.append(','.join(sorted(set(t['filter'][mem].astype(str)))))
        lab.append(','.join(sorted(set(t['label'][mem].astype(str)))))
        if n_objects and len(keep) == n_objects:
            break
    keep = np.array(keep, int)
    return dict(id=np.arange(1, len(keep) + 1), ra=t['ra'][keep], dec=t['dec'][keep],
                mag=t['mag'][keep], n_det=np.array(n_det, int), n_exp=np.array(n_exp, int),
                det_filters=np.array(filt, dtype=str), classes=np.array(lab, dtype=str),
                src_exp=t['exp'][keep].astype(str), src_sca=t['sca'][keep].astype(int))


def class_counts(exps, names):
    """{label: (detections, exposures)} for the labels matching `names`."""
    out = {}
    for e in exps:
        c = load_classified(e)
        sel = np.isin(c['cls'], names) | np.isin(c['flag'], names)
        for lab in np.unique(c['label'][sel]):
            n, k = out.get(lab, (0, 0))
            out[lab] = (n + int((c['label'][sel] == lab).sum()), k + 1)
    return out


def exposure_in(label, execution_plan=None, pass_=None):
    """Does a roman-phot exposure label belong to this execution plan / pass?
    (visit_id = PPPPP program, EE plan, AAA pass, SSS segment, OOO
    observation, VVV visit.)"""
    m = vet_mod._LABEL_RE.match(label)
    if m is None:
        return False
    v = m['visit_id']
    if execution_plan is not None and int(v[5:7]) != int(execution_plan):
        return False
    if pass_ is not None and int(v[7:10]) != int(pass_):
        return False
    return True


def cal_filename(exp_label, sca):
    """MAST per-SCA cal filename from a roman-phot exposure label."""
    m = vet_mod._LABEL_RE.match(exp_label)
    return f'r{m["visit_id"]}_{m["exposure"]}_wfi{sca:02d}_{m["filter"]}_cal.asdf'


def plan(exps, targets, stamp_hw):
    """{(exp index, sca): target indices} for every SCA that has a target on it.

    The maps only decide which files to stream; the stamp positions come from
    the file's own WCS. A target within `stamp_hw` of an edge still counts.
    """
    xyz = vet_mod._unit(targets['ra'], targets['dec'])
    tasks = {}
    for i, e in enumerate(exps):
        sca, _, _ = vet_mod.project(e, xyz, targets['ra'], targets['dec'], margin=-stamp_hw)
        for s in np.unique(sca[sca >= 0]):
            tasks[(i, int(s))] = np.flatnonzero(sca == s)
    return tasks


# ---------------------------------------------------------------------------
# One SCA (runs in a download thread)
# ---------------------------------------------------------------------------

def _cut(img, xi, yi, hw, fill):
    ny, nx = img.shape
    H = 2 * hw + 1
    st = np.full((H, H), fill, img.dtype)
    y0, y1 = max(yi - hw, 0), min(yi + hw + 1, ny)
    x0, x1 = max(xi - hw, 0), min(xi + hw + 1, nx)
    if y1 > y0 and x1 > x0:
        st[y0 - (yi - hw):y1 - (yi - hw), x0 - (xi - hw):x1 - (xi - hw)] = img[y0:y1, x0:x1]
    return st


def forced_phot(data, err, dq, x, y, r_ap, r_in, r_out, scale=1.0):
    """Circular-aperture flux at (x, y) with a sigma-clipped annulus median
    subtracted; unusable (DO_NOT_USE / SATURATED) pixels are left out of both
    and the aperture sum is scaled up by the good-pixel fraction. Also the
    fraction of aperture pixels carrying each DQ flag of interest. Only the
    cutout is converted (`scale`, e.g. DN/s -> MJy/sr): no full-frame copies."""
    ny, nx = data.shape
    hw = int(np.ceil(r_out)) + 1
    xi, yi = int(round(x)), int(round(y))
    ys, xs = np.mgrid[yi - hw:yi + hw + 1, xi - hw:xi + hw + 1]
    r = np.hypot(xs - x, ys - y)
    inside = (xs >= 0) & (xs < nx) & (ys >= 0) & (ys < ny)
    d = np.full(xs.shape, np.nan, np.float64)
    e = np.full(xs.shape, np.nan, np.float64)
    q = np.full(xs.shape, _DQ['DO_NOT_USE'], np.int64)
    d[inside] = data[ys[inside], xs[inside]] * scale
    if err is not None:
        e[inside] = err[ys[inside], xs[inside]] * scale
    if dq is not None:
        q[inside] = dq[ys[inside], xs[inside]]
    good = inside & np.isfinite(d) & ((q & _BAD) == 0)
    ap = r <= r_ap
    ann = (r >= r_in) & (r <= r_out) & good
    out = {'edge': bool((ap & ~inside).any())}
    n_ap = int(ap.sum())
    for name, bit in _DQ.items():
        out[f'frac_{name.lower()}'] = float(((q & bit) != 0)[ap].sum() / max(n_ap, 1))
    out['frac_bad'] = float((ap & ~good).sum() / max(n_ap, 1))
    if ann.sum() < 10 or (ap & good).sum() == 0:
        out.update(flux=np.nan, flux_err=np.nan, bkg=np.nan)
        return out
    b = d[ann]
    for _ in range(3):
        med, sd = np.median(b), 1.4826 * np.median(np.abs(b - np.median(b)))
        b = b[np.abs(b - med) <= 3 * max(sd, 1e-30)]
    bkg = float(np.median(b))
    bkg_sd = float(1.4826 * np.median(np.abs(b - bkg)))
    apg = ap & good
    scale = n_ap / apg.sum()
    flux = float((d[apg] - bkg).sum() * scale)
    var = (np.nansum(e[apg] ** 2) if err is not None else apg.sum() * bkg_sd ** 2) * scale
    var += (n_ap * bkg_sd) ** 2 / len(b)         # annulus-median error
    out.update(flux=flux, flux_err=float(np.sqrt(var)), bkg=bkg)
    return out


def _missions(server, fresh=False):
    """The one MAST login every download thread shares (MAST mints an
    independent pre-signed URL per read, so sharing is safe). `fresh` logs
    in again. Locked so the threads don't all log in at once."""
    import roman_phot
    with _MISSIONS_LOCK:
        return roman_phot._worker_missions(server, fresh=fresh)


def force_one_sca(label, sca, ra, dec, *, stamp_hw, r_ap, r_in, r_out, server=None,
                  retries=2):
    """Stream one SCA and measure every target on it (runs in a download
    thread). Returns a small dict (stamps + numbers), or None if the SCA
    could not be streamed."""
    import roman_fits
    import roman_phot
    from astropy.wcs import WCS
    from roman_mast import close_streams

    filename = cal_filename(label, sca)
    dm = None
    for attempt in range(retries + 1):
        try:
            missions = _missions(server, fresh=(attempt > 0 and attempt == retries))
            _, dm = roman_fits._stream_one_sca(sca, filename, missions, {})
        except Exception as exc:
            print(f'[roman_zoo_force] {filename}: {type(exc).__name__}: {exc}',
                  file=sys.stderr)
            dm = None
        if dm is not None:
            break
        if attempt < retries:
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
    # Same units as roman-phot's catalogs (MJy/sr), so its zp_ab applies;
    # converted per cutout to keep the worker at one SCA's worth of memory.
    conv = a['photcal'] or 1.0
    data, err, dq = a['data'], a['err'], a['dq']
    meta = {k: a[k] for k in ('filter_name', 'start_time', 'photcal', 'wcs_hdr')}
    del a
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    from roman_zoo_stamps import _local_linear_wcs
    wcs = WCS(meta['wcs_hdr'])
    x, y = wcs.world_to_pixel(SkyCoord(ra * u.deg, dec * u.deg))
    x, y = np.atleast_1d(x).astype(float), np.atleast_1d(y).astype(float)
    # Same per-stamp linear WCS as roman-phot's zoo stamps, so roman-zoo-align
    # can reproject forced stamps before differencing.
    lin = np.array([_local_linear_wcs(wcs, x[k], y[k]) for k in range(len(x))])
    n = len(ra)
    H = 2 * stamp_hw + 1
    stamps = np.full((n, H, H), np.nan, np.float32)
    dqst = np.full((n, H, H), _DQ['DO_NOT_USE'], np.int32)
    rows = []
    for k in range(n):
        xi, yi = int(round(x[k])), int(round(y[k]))
        stamps[k] = _cut(data, xi, yi, stamp_hw, np.nan) * conv
        if dq is not None:
            dqst[k] = _cut(dq, xi, yi, stamp_hw, _DQ['DO_NOT_USE'])
        rows.append(forced_phot(data, err, dq, x[k], y[k], r_ap, r_in, r_out, scale=conv))
    return dict(label=label, sca=sca, x=x, y=y, lin=lin, stamps=stamps, dq=dqst, rows=rows,
                filter=meta['filter_name'], start=meta['start_time'], photcal=meta['photcal'])


# ---------------------------------------------------------------------------
# Assemble, write, plot
# ---------------------------------------------------------------------------

def _zp(exp):
    """sca -> zp_ab from roman-phot's summary (mag = -2.5 log10(flux) + zp)."""
    t = vet_mod._read(os.path.join(exp.path, f'{exp.label}_summary.csv'), ['sca', 'zp_ab'])
    if t is None or 'zp_ab' not in t:
        return {}
    return {int(s): float(z) for s, z in zip(t['sca'], t['zp_ab'])}


def assemble(exps, targets, tasks, results, *, detect_radius, vet_lookup=None):
    """Long table: one row per (target, exposure) that a task covered."""
    from astropy.table import Table
    from scipy.spatial import cKDTree
    txyz = vet_mod._unit(targets['ra'], targets['dec'])
    cols = {k: [] for k in ('target_id', 'exp_label', 'filter', 'exp_start', 'sca', 'x', 'y',
                            'status', 'flux', 'flux_err', 'snr', 'mag_ab', 'bkg', 'detected',
                            'phot_class', 'vet_verdict', 'frac_bad', 'frac_jump_det', 'frac_persistence',
                            'frac_hot', 'frac_warm', 'frac_saturated')}
    trees, ctrees = {}, {}
    for (i, s), idx in sorted(tasks.items()):
        e = exps[i]
        res = results.get((i, s))
        if i not in trees:
            trees[i] = cKDTree(e.seen['xyz']) if len(e.seen['xyz']) else None
            e._zp = _zp(e)
            c = load_classified(e)
            ctrees[i] = (cKDTree(c['xyz']), c['label']) if len(c['xyz']) else None
        for j, t in enumerate(idx):
            cols['target_id'].append(int(targets['id'][t]))
            cols['exp_label'].append(e.label)
            cols['filter'].append(e.filter)
            cols['exp_start'].append(e.start)
            cols['sca'].append(s)
            # "Detected" = any roman-phot catalog has something here.
            det = False
            if trees[i] is not None:
                d, _ = trees[i].query(txyz[t], distance_upper_bound=vet_mod._chord(detect_radius))
                det = bool(np.isfinite(d))
            cols['detected'].append(det)
            # What roman-phot called the nearest catalog row here (any of
            # its four tables, artifacts included), e.g. 'point:pair'.
            lab = ''
            if ctrees[i] is not None:
                d, k = ctrees[i][0].query(txyz[t],
                                          distance_upper_bound=vet_mod._chord(detect_radius))
                if np.isfinite(d):
                    lab = str(ctrees[i][1][k])
            cols['phot_class'].append(lab)
            if res is None:
                for k in ('x', 'y', 'flux', 'flux_err', 'snr', 'mag_ab', 'bkg', 'frac_bad',
                          'frac_jump_det', 'frac_persistence', 'frac_hot', 'frac_warm',
                          'frac_saturated'):
                    cols[k].append(np.nan)
                cols['status'].append('stream_failed')
                cols['vet_verdict'].append('')
                continue
            r = res['rows'][j]
            x, y = res['x'][j], res['y'][j]
            cols['x'].append(x)
            cols['y'].append(y)
            on = 0 <= x < vet_mod._SCA_NPIX and 0 <= y < vet_mod._SCA_NPIX
            status = ('off' if not on else 'edge' if r['edge'] else
                      'masked' if r['frac_bad'] > 0.5 else 'ok')
            cols['status'].append(status)
            with np.errstate(invalid='ignore', divide='ignore'):
                snr = r['flux'] / r['flux_err']
                zp = e._zp.get(s, np.nan)
                mag = -2.5 * np.log10(r['flux']) + zp if r['flux'] > 0 else np.nan
            for k, v in (('flux', r['flux']), ('flux_err', r['flux_err']), ('snr', snr),
                         ('mag_ab', mag), ('bkg', r['bkg']), ('frac_bad', r['frac_bad']),
                         ('frac_jump_det', r['frac_jump_det']),
                         ('frac_persistence', r['frac_persistence']),
                         ('frac_hot', r['frac_hot']), ('frac_warm', r['frac_warm']),
                         ('frac_saturated', r['frac_saturated'])):
                cols[k].append(v)
            v = ''
            if vet_lookup is not None and det and on:
                v = str(vet_lookup(e.label, np.array([s]), np.array([x]), np.array([y]))[0])
            cols['vet_verdict'].append(v)
    tab = Table(cols)
    tab['flux'].unit = tab['flux_err'].unit = tab['bkg'].unit = 'MJy/sr * pix'
    return tab


def write_stamp_files(out_dir, exps, targets, tasks, results, stamp_hw):
    """One roman-zoo-stamps-layout FITS per exposure (forced positions)."""
    from astropy.io import fits
    from astropy.table import Table
    by_exp = {}
    for (i, s), idx in tasks.items():
        res = results.get((i, s))
        if res is not None:
            by_exp.setdefault(i, []).append((s, idx, res))
    paths = []
    for i, parts in sorted(by_exp.items()):
        e = exps[i]
        local_pos, ids, sca, x, y, st, dq, flux, ferr, lin = \
            [], [], [], [], [], [], [], [], [], []
        for s, idx, res in sorted(parts, key=lambda p: p[0]):
            local_pos.append(np.asarray(idx, int))
            ids.append(targets['id'][idx])
            sca.append(np.full(len(idx), s, np.int32))
            x.append(res['x'])
            y.append(res['y'])
            st.append(res['stamps'])
            dq.append(res['dq'])
            flux.append([r['flux'] for r in res['rows']])
            ferr.append([r['flux_err'] for r in res['rows']])
            lin.append(res['lin'])
        ids = np.concatenate(ids)
        local_pos = np.concatenate(local_pos)
        order = np.argsort(ids)      # target order = brightness order
        tid = local_pos[order]
        tbl = Table({'id': ids[order].astype(np.int32),
                     'ra': targets['ra'][tid], 'dec': targets['dec'][tid],
                     'mag_ab': targets['mag'][tid],
                     'sca': np.concatenate(sca)[order],
                     'x': np.concatenate(x)[order], 'y': np.concatenate(y)[order],
                     'forced_flux': np.concatenate(flux)[order],
                     'forced_flux_err': np.concatenate(ferr)[order]})
        lin = np.concatenate(lin)[order]
        for k, col in enumerate(('crval1', 'crval2', 'cd11', 'cd12', 'cd21', 'cd22')):
            tbl[col] = lin[:, k]
        primary = fits.PrimaryHDU()
        primary.header['EXPLABEL'] = (e.label, 'roman-phot exposure label')
        primary.header['FILTER'] = (e.filter, 'optical element')
        if e.start:
            from astropy.time import Time
            primary.header['MJDSTART'] = (float(Time(e.start).mjd), 'exposure start (MJD)')
        primary.header['NSRC'] = (len(tbl), 'forced targets on this exposure')
        primary.header['STAMPHW'] = (stamp_hw, 'stamp half-width in native px')
        primary.header['FORCED'] = (True, 'roman-zoo-force: stamps at fixed sky positions')
        stamps = fits.ImageHDU(np.concatenate(st)[order], name='STAMPS')
        stamps.header['BUNIT'] = 'MJy/sr'
        path = os.path.join(out_dir, f'{e.label}_forced_stamps.fits')
        fits.HDUList([primary, fits.BinTableHDU(tbl, name='CATALOG'), stamps,
                      fits.ImageHDU(np.concatenate(dq)[order], name='DQSTAMPS')]).writeto(
            path, overwrite=True)
        paths.append(path)
    return paths


_SURFACE = '#1a1a19'
_TEXT = '#c3c2b7'


def _mjd(starts):
    from astropy.time import Time
    out = np.full(len(starts), np.nan)
    for k, s in enumerate(starts):
        try:
            out[k] = Time(s).mjd
        except (ValueError, TypeError):
            pass
    return out


def _clean(tab):
    """Rows usable for variability: on the SCA, mostly unflagged, no
    cosmic-ray jump in the aperture."""
    return ((np.asarray(tab['status']) == 'ok')
            & (np.nan_to_num(np.asarray(tab['frac_jump_det'], float), nan=1.0) == 0)
            & np.isfinite(np.asarray(tab['flux'], float))
            & (np.asarray(tab['flux_err'], float) > 0))


def variability(tab, target_ids):
    """Per target, the largest same-filter forced-flux change between two
    clean exposures, in units of the combined error. A real transient has
    ~0 flux in one exposure and significant flux in another; a deblending
    split or a galaxy has the same flux in both (sigma ~ 0)."""
    flux = np.asarray(tab['flux'], float)
    err = np.asarray(tab['flux_err'], float)
    tid = np.asarray(tab['target_id'])
    filt = np.asarray(tab['filter']).astype(str)
    lab = np.asarray(tab['exp_label']).astype(str)
    good = _clean(tab)
    out = {k: [] for k in ('var_sigma', 'var_dflux', 'var_filter', 'var_exp_lo',
                           'var_exp_hi', 'n_clean')}
    for t in target_ids:
        m = good & (tid == t)
        best = (-np.inf, np.nan, '', '', '')
        for f in np.unique(filt[m]):
            j = np.flatnonzero(m & (filt == f))
            if len(j) < 2:
                continue
            a, b = np.meshgrid(j, j, indexing='ij')
            k = (a != b).ravel() & (flux[b.ravel()] >= flux[a.ravel()])
            a, b = a.ravel()[k], b.ravel()[k]
            sig = (flux[b] - flux[a]) / np.hypot(err[a], err[b])
            w = int(np.argmax(sig))
            if sig[w] > best[0]:
                best = (float(sig[w]), float(flux[b[w]] - flux[a[w]]), f,
                        lab[a[w]], lab[b[w]])
        out['var_sigma'].append(best[0] if best[2] else np.nan)
        out['var_dflux'].append(best[1])
        out['var_filter'].append(best[2])
        out['var_exp_lo'].append(best[3])
        out['var_exp_hi'].append(best[4])
        out['n_clean'].append(int(m.sum()))
    return out


def plot_lightcurves(tab, tt, out_prefix, *, per_page=20, ncols=5):
    """One panel per target (most variable first): forced flux vs time, one
    colour per filter. Filled = in that exposure's catalog, hollow = forced
    only; 'J' = cosmic-ray jump in the aperture (left out of var_sigma),
    grey x = status not ok."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    mjd = _mjd(np.asarray(tab['exp_start']))
    if not np.isfinite(mjd).any():
        return []
    t0 = np.floor(np.nanmin(mjd))
    flux = np.asarray(tab['flux'], float)
    err = np.asarray(tab['flux_err'], float)
    tid = np.asarray(tab['target_id'])
    filt = np.asarray(tab['filter']).astype(str)
    det = np.asarray(tab['detected'], bool)
    ok = np.asarray(tab['status']) == 'ok'
    jump = np.nan_to_num(np.asarray(tab['frac_jump_det'], float)) > 0
    filters = sorted(set(filt))
    colors = dict(zip(filters, plt.rcParams['axes.prop_cycle'].by_key()['color'] * 4))
    sig = np.nan_to_num(np.asarray(tt['var_sigma'], float), nan=-1)
    order = np.argsort(-sig, kind='stable')
    paths = []
    for p0 in range(0, len(order), per_page):
        rows = order[p0:p0 + per_page]
        nrows = -(-len(rows) // ncols)
        fig, axes = plt.subplots(nrows, ncols, figsize=(3.2 * ncols, 2.4 * nrows),
                                 squeeze=False)
        for ax in axes.ravel()[len(rows):]:
            ax.set_visible(False)
        for ax, r in zip(axes.ravel(), rows):
            t = int(tt['target_id'][r])
            m = tid == t
            for f in filters:
                for sel, face in ((m & (filt == f) & ok & det, colors[f]),
                                  (m & (filt == f) & ok & ~det, 'none')):
                    if sel.any():
                        ax.errorbar(mjd[sel] - t0, flux[sel], err[sel], fmt='o', ms=4,
                                    color=colors[f], mfc=face, lw=0.8, capsize=0)
            bad = m & ~ok & np.isfinite(flux)
            if bad.any():
                ax.plot(mjd[bad] - t0, flux[bad], 'x', color='0.6', ms=4)
            for k in np.flatnonzero(m & jump):
                ax.annotate('J', (mjd[k] - t0, flux[k]), fontsize=7, color='r',
                            xytext=(3, 3), textcoords='offset points')
            ax.axhline(0, color='0.7', lw=0.5)
            s = tt['var_sigma'][r]
            ax.set_title(f'#{t}  {tt["vet_verdicts"][r]}  '
                         f'{"Δ=%.1fσ" % s if np.isfinite(s) else "no pair"}', fontsize=8)
            ax.tick_params(labelsize=7)
        for f in filters:
            axes[0, 0].plot([], [], 'o', color=colors[f], label=f)
        axes[0, 0].legend(fontsize=7, loc='best')
        fig.supxlabel(f'MJD − {t0:.0f}', fontsize=9)
        for ax in axes[:, 0]:
            ax.set_ylabel('forced flux (MJy/sr · pix)', fontsize=8)
        fig.suptitle('Forced light curves (filled: in catalog, hollow: forced only, '
                     'J: cosmic-ray jump, x: not ok)', fontsize=9)
        fig.tight_layout()
        path = f'{out_prefix}_lightcurves_p{p0 // per_page + 1:02d}.png'
        fig.savefig(path, dpi=110)
        plt.close(fig)
        paths.append(path)
    return paths


def plot_strips(tab, targets, exps, results, tasks, out_prefix, *, rows_per_page=25,
                tile_px=48, mark_classes=None):
    """Rows = targets, columns = exposures (by filter, then time). One linear
    asinh stretch per row, so a non-detection looks as empty as it is.
    Corner marks: 'f' forced (nothing in the catalogs there), 'J' cosmic-ray
    jump pixels in the aperture, 'P' pipeline persistence flag, and with
    `mark_classes` (--classification) 'c' where roman-phot gave this
    exposure's detection one of those labels."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from roman_zoo_align import _resample

    col_exps = sorted({i for i, _ in tasks}, key=lambda i: (exps[i].filter, exps[i].start,
                                                            exps[i].label))
    col_of = {i: c for c, i in enumerate(col_exps)}
    n_t, n_c = len(targets['id']), len(col_exps)
    tiles = [[None] * n_c for _ in range(n_t)]
    for (i, s), idx in tasks.items():
        res = results.get((i, s))
        if res is None:
            continue
        for j, t in enumerate(idx):
            tiles[t][col_of[i]] = res['stamps'][j]
    info = {(int(r['target_id']), r['exp_label']): r for r in tab}
    paths = []
    for p0 in range(0, n_t, rows_per_page):
        rows = range(p0, min(p0 + rows_per_page, n_t))
        nr = len(rows)
        canvas = np.full((nr * tile_px, n_c * tile_px), np.nan, np.float32)
        for rr, t in enumerate(rows):
            subs = []
            for c in range(n_c):
                st = tiles[t][c]
                if st is None or not np.isfinite(st).any():
                    subs.append(None)
                    continue
                v = _resample(st, tile_px)
                border = np.concatenate([v[:3].ravel(), v[-3:].ravel(),
                                         v[:, :3].ravel(), v[:, -3:].ravel()])
                subs.append(v - np.nanmedian(border))
            good = [s for s in subs if s is not None]
            if not good:
                continue
            hi = max(np.nanpercentile(s, 99.5) for s in good)
            noise = np.nanmedian([1.4826 * np.nanmedian(np.abs(s - np.nanmedian(s)))
                                  for s in good])
            scale = max(hi, 5 * noise, 1e-12)
            for c, s in enumerate(subs):
                if s is None:
                    continue
                w = np.arcsinh(10 * np.clip(s / scale, -0.05, 1.0)) / np.arcsinh(10)
                canvas[(nr - 1 - rr) * tile_px:(nr - rr) * tile_px,
                       c * tile_px:(c + 1) * tile_px] = w
        fig_w = 1.2 + n_c * 0.62
        fig, ax = plt.subplots(figsize=(fig_w, 0.9 + nr * 0.62), facecolor=_SURFACE)
        ax.imshow(canvas, origin='lower', cmap='magma', vmin=0, vmax=1,
                  interpolation='nearest')
        ax.set_facecolor(_SURFACE)
        for c, i in enumerate(col_exps):
            e = exps[i]
            # observation.visit.exposure: the parts that change within a program
            ax.text((c + 0.5) * tile_px, nr * tile_px + 4,
                    f'{e.filter}\n{e.label[13:16]}.{e.label[16:19]}.{int(e.label[20:24])}',
                    color=_TEXT, fontsize=4.5, ha='center', va='bottom', family='monospace')
        for rr, t in enumerate(rows):
            tid = int(targets['id'][t])
            ax.text(-4, (nr - rr - 0.5) * tile_px,
                    f'{tid}\n{targets["mag"][t]:.1f}', color=_TEXT, fontsize=5,
                    ha='right', va='center', family='monospace')
            for c, i in enumerate(col_exps):
                r = info.get((tid, exps[i].label))
                x0, y0 = c * tile_px, (nr - 1 - rr) * tile_px
                if r is None or tiles[t][c] is None:
                    ax.plot([x0 + 6, x0 + tile_px - 6], [y0 + 6, y0 + tile_px - 6],
                            color='#4a4a47', lw=0.4)
                    continue
                marks = []
                if not r['detected']:
                    marks.append('f')
                if r['frac_jump_det'] > 0:
                    marks.append('J')
                if r['frac_persistence'] > 0:
                    marks.append('P')
                if mark_classes and any(p in mark_classes for p in
                                        str(r['phot_class']).split(':')):
                    marks.append('c')
                if marks:
                    ax.text(x0 + tile_px - 2, y0 + tile_px - 2, ''.join(marks),
                            color='#ffffff', fontsize=4.5, ha='right', va='top',
                            family='monospace')
                if np.isfinite(r['snr']):
                    ax.text(x0 + 2, y0 + 2, f'{r["snr"]:.0f}', color=_TEXT, fontsize=3.8,
                            ha='left', va='bottom', family='monospace')
        for c in range(1, n_c):
            ax.axvline(c * tile_px - 0.5, color=_SURFACE, lw=0.8)
        for rr in range(1, nr):
            ax.axhline(rr * tile_px - 0.5, color=_SURFACE, lw=0.8)
        ax.set_xlim(-0.5, n_c * tile_px - 0.5)
        ax.set_ylim(-0.5, nr * tile_px + 30)
        ax.set_axis_off()
        page = p0 // rows_per_page + 1
        ax.set_title(f'forced cutouts, targets {rows[0] + 1}-{rows[-1] + 1} of {n_t}  '
                     f'(row: id, ref mag; tile: forced SNR; f = not in catalogs, '
                     f'J = CR jump, P = persistence flag'
                     + (f', c = {"/".join(mark_classes)} here' if mark_classes else '')
                     + ')', color='#ffffff', fontsize=6)
        path = f'{out_prefix}_forced_zoo_p{page:02d}.png'
        fig.savefig(path, dpi=200, facecolor=_SURFACE, bbox_inches='tight', pad_inches=0.05)
        plt.close(fig)
        paths.append(path)
    return paths


def plot_class_grid(targets, exps, tasks, results, out_prefix, *, title, grid_hw=12,
                    per_page=400, ncols=20, tile=64, quiet=False):
    """--classification zoo: one tile per target, brightest first, in
    roman-phot's zoo layout (its renderer). Each tile is the central
    (2 grid_hw + 1) px of the stamp from the exposure + SCA where the target
    got its label (another covering exposure if that one failed), resampled
    to `tile` px, own asinh stretch. Tile text: target id, filter, AB mag
    (of that detection)."""
    import matplotlib
    matplotlib.use('Agg')
    from scipy.ndimage import zoom
    import roman_phot
    from roman_zoo_stamps import stretch_peak

    where = {}                       # target -> [(exp index, sca, position in task)]
    for (i, s), idx in tasks.items():
        if results.get((i, s)) is None:
            continue
        for j, t in enumerate(idx):
            where.setdefault(int(t), []).append((i, s, j))
    rows = []
    for t in range(len(targets['id'])):
        cands = where.get(t, [])
        cands.sort(key=lambda c: (exps[c[0]].label != targets['src_exp'][t],
                                  c[1] != targets['src_sca'][t], exps[c[0]].start))
        for i, s, j in cands:
            st = results[(i, s)]['stamps'][j]
            c = st.shape[0] // 2
            h = min(grid_hw, c)
            crop = st[c - h:c + h + 1, c - h:c + h + 1]
            if not np.isfinite(crop).sum() > 0.5 * crop.size:
                continue
            img = zoom(np.nan_to_num(crop, nan=np.nanmedian(crop)), tile / crop.shape[0],
                       order=1)[:tile, :tile]
            rows.append(dict(img=img, sca=s, mag=targets['mag'][t], a=np.nan, b=np.nan,
                             theta=np.nan, peak=stretch_peak(crop),
                             label=(f"{int(targets['id'][t])} {exps[i].filter}"
                                    + (f" {targets['mag'][t]:.1f}"
                                       if np.isfinite(targets['mag'][t]) else ''))))
            break
    paths = []
    n_pages = int(np.ceil(len(rows) / per_page))
    for k in range(n_pages):
        path = f'{out_prefix}_zoo_p{k + 1:02d}.png'
        roman_phot.make_extended_zoo_png(
            rows[k * per_page:(k + 1) * per_page], path, ncols=ncols, quiet=True,
            title=(f'{title}  —  page {k + 1}/{n_pages}  ({len(rows)} objects, brightest '
                   f'first, {2 * grid_hw + 1} px tiles; label = target id, filter, AB mag)'))
        paths.append(path)
    if not quiet and len(rows) < len(targets['id']):
        _log(f'{len(targets["id"]) - len(rows)} target(s) had no usable stamp for the class zoo')
    return paths


# ---------------------------------------------------------------------------
# Fields and diffs
# ---------------------------------------------------------------------------

def cluster_fields(exps, split_deg):
    """Cluster-id per exposure by pointing (great-circle); same policy as
    roman-zoo-align: single-link, split beyond `split_deg`. Exposures missing
    a pointing go in their own cluster."""
    from roman_zoo_align import _cluster_fields
    labels = [e.label for e in exps]
    ras = [getattr(e, 'ra_deg', float('nan')) for e in exps]
    decs = [getattr(e, 'dec_deg', float('nan')) for e in exps]
    return _cluster_fields(labels, ras, decs, split_deg)


def _tile_wcs_from_lin(lin_row, stamp_hw):
    """Per-stamp WCS from a (crval1, crval2, cd11, cd12, cd21, cd22) row
    stored in the forced-stamps CATALOG table."""
    from roman_zoo_align import _tile_wcs
    return _tile_wcs(*lin_row, stamp_hw=stamp_hw)


def plot_diffs(exps, targets, tasks, results, out_dir, *, stamp_hw, tile_px=64,
               register='sca'):
    """Difference zoos per filter within one field: later minus earliest
    (by exp_start). `exps`, `tasks` and `results` must already be
    restricted to this field. Uses roman-zoo-align's `_render_diff_zoo`."""
    from roman_zoo_align import _render_diff_zoo
    # tiles[t][i] = per-target stamp from exposure i; wcses[t][i] = per-tile WCS.
    exp_idx = sorted({i for i, _ in tasks})
    pos = {i: k for k, i in enumerate(exp_idx)}
    n_t, n_e = len(targets['id']), len(exp_idx)
    tiles = [[None] * n_e for _ in range(n_t)]
    wcses = [[None] * n_e for _ in range(n_t)]
    scas = [[-1] * n_e for _ in range(n_t)]
    for (i, s), idx in tasks.items():
        res = results.get((i, s))
        if res is None:
            continue
        c = pos[i]
        for j, t in enumerate(idx):
            tiles[t][c] = res['stamps'][j]
            wcses[t][c] = _tile_wcs_from_lin(res['lin'][j], stamp_hw)
            scas[t][c] = int(s)
    # Reference catalog shape expected by _render_diff_zoo (needs 'ra','dec','mag_ab').
    ref_cat = {'ra': targets['ra'], 'dec': targets['dec'], 'mag_ab': targets['mag']}
    by_filter = {}
    for i in exp_idx:
        by_filter.setdefault(exps[i].filter, []).append(i)
    paths = []
    for filt, ids in by_filter.items():
        if len(ids) < 2:
            continue
        ids = sorted(ids, key=lambda i: (exps[i].start or '~', exps[i].label))
        base_i = ids[0]
        base_col = pos[base_i]
        base_tiles = [tiles[t][base_col] for t in range(n_t)]
        base_wcses = [wcses[t][base_col] for t in range(n_t)]
        base_scas_t = [scas[t][base_col] for t in range(n_t)]
        for tgt_i in ids[1:]:
            c = pos[tgt_i]
            tgt_tiles = [tiles[t][c] for t in range(n_t)]
            tgt_wcses = [wcses[t][c] for t in range(n_t)]
            tgt_scas_t = [scas[t][c] for t in range(n_t)]
            # Aspect-driven ncols as in roman-zoo-align (16:9).
            ncols = max(1, int(np.ceil(np.sqrt(max(n_t, 1) * (16 / 9)))))
            out_name = f'{filt}_{exps[tgt_i].label}_minus_{exps[base_i].label}.png'
            path = os.path.join(out_dir, out_name)
            title = f'{filt} — {exps[tgt_i].label} minus {exps[base_i].label} (forced)'
            _render_diff_zoo(tgt_tiles, base_tiles, ref_cat, path,
                             title=title, ncols=ncols, tile_px=tile_px,
                             register=register,
                             wcses_a=tgt_wcses, wcses_b=base_wcses,
                             groups=list(zip(tgt_scas_t, base_scas_t)))
            paths.append(path)
    return paths


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def find_exposures(paths, filters=None, execution_plan=None, pass_=None):
    """Every roman-phot exposure with a point-source catalog (for its maps),
    optionally only those of one execution plan and/or pass."""
    filters = {f.lower() for f in filters} if filters else None
    exps = []
    for d in vet_mod._exposure_dirs(paths):
        label = os.path.basename(d)
        m = vet_mod._LABEL_RE.match(label)
        if filters and m['filter'] not in filters:
            continue
        if not exposure_in(label, execution_plan, pass_):
            continue
        if not os.path.exists(os.path.join(d, f'{label}_point_sources.csv')):
            continue
        e = vet_mod.Exposure(label=label, path=d, filter=m['filter'].upper())
        meta = vet_mod._read(os.path.join(d, f'{label}_metadata.csv'),
                             ['exp_start', 'ra_deg', 'dec_deg'])
        if meta is not None and len(meta['exp_start']):
            e.start = str(meta['exp_start'][0])
        e.ra_deg = (float(meta['ra_deg'][0]) if meta is not None and 'ra_deg' in meta
                    and len(meta['ra_deg']) else float('nan'))
        e.dec_deg = (float(meta['dec_deg'][0]) if meta is not None and 'dec_deg' in meta
                     and len(meta['dec_deg']) else float('nan'))
        exps.append(e)
    exps.sort(key=lambda e: (e.start or '~', e.label))
    return exps


def build_parser():
    ap = argparse.ArgumentParser(
        prog='roman-zoo-force',
        description='Forced cutouts + aperture fluxes of selected extended sources in '
                    'every exposure that covers them (re-streams only those SCAs).',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument('path', metavar='PROGRAM_DIR', help='roman-phot program folder')
    ap.add_argument('--vet', default='auto',
                    help='roman-ext-vet CSV ("auto": PROGRAM_DIR/analysis/ext_vet/)')
    ap.add_argument('--verdicts', default=','.join(_DEFAULT_VERDICTS),
                    help='Keep targets whose detections all have one of these verdicts')
    ap.add_argument('--classification', default=None, metavar='NAMES',
                    help="Pick targets by roman-phot's own label instead of roman-ext-vet's "
                         "verdict: a class (extended, point, bright_star, artifact), psf_flag "
                         "(pair, size_locus, unmeasured, star_fan, streak, masked_border, "
                         "no_core, spike_ray, too_sharp) or ext_flag (edge, multi, star_blend, "
                         "masked, on_spike, fragment); comma-separated. Targets = positions "
                         "labelled so in at least one exposure; no ext-vet CSV needed. Adds a "
                         "one-tile-per-target zoo. Default out dir analysis/forced_NAMES[_planEE]"
                         "[_passAAA]")
    ap.add_argument('--execution-plan', dest='execution_plan', type=int, default=None,
                    metavar='N', help='Only exposures of this execution plan (visit_id digits '
                                      '6-7), for targets and cutouts')
    ap.add_argument('--pass', dest='pass_', type=int, default=None, metavar='N',
                    help='Only exposures of this pass (visit_id digits 8-10)')
    ap.add_argument('--n-objects', type=int, default=100,
                    help='Brightest N targets (0 = all)')
    ap.add_argument('--exclude-flags', default='edge,multi,fragment,on_spike',
                    help='Ignore detections with these roman-phot ext_flag values')
    ap.add_argument('--target-filter', default=None,
                    help='Pick targets from detections in these filters only (e.g. F062)')
    ap.add_argument('--filter', default=None,
                    help='Only cut from exposures in these filters (default all)')
    ap.add_argument('--plan', action='store_true',
                    help='Print targets and the SCA files that would be streamed, then exit')
    g = ap.add_argument_group('cutouts and photometry')
    g.add_argument('--stamp-hw', type=int, default=32, help='Stamp half-width, px')
    g.add_argument('--aper', type=float, default=0.5, metavar='ARCSEC',
                   help='Forced aperture radius. A core flux for "is anything '
                        'there", not a total: big galaxies read mags fainter than Kron')
    g.add_argument('--annulus', type=float, nargs=2, default=(1.5, 2.5),
                   metavar=('IN', 'OUT'), help='Background annulus radii, arcsec')
    g.add_argument('--detect-radius', type=float, default=0.5, metavar='ARCSEC',
                   help='A catalog entry this close counts as "detected"')
    g = ap.add_argument_group('streaming')
    g.add_argument('--workers', type=int, default=8,
                   help='Parallel SCA downloads (threads sharing one MAST login; '
                        'each holds one SCA, ~0.2 GB). The time goes to MAST and '
                        'the network, so more helps until the bandwidth is full')
    g.add_argument('--server', default=None, help='MAST server (as roman-phot)')
    o = ap.add_argument_group('output')
    o.add_argument('--out-dir', default=None,
                   help='Default: PROGRAM_DIR/analysis/forced')
    o.add_argument('--rows-per-page', type=int, default=25)
    o.add_argument('--grid-hw', type=int, default=12, metavar='PX',
                   help='--classification zoo: tile half-width in native px (central part '
                        'of the --stamp-hw stamp)')
    o.add_argument('--no-plot', action='store_true')
    o.add_argument('--lightcurves', action='store_true',
                   help='Also plot forced flux vs time per target, most variable '
                        '(var_sigma) first: fieldNN/{prefix}_fieldNN_lightcurves_pNN.png')
    o.add_argument('--no-diff', action='store_true',
                   help='Skip difference zoos of forced stamps.')
    o.add_argument('--field-split-deg', type=float, default=0.35,
                   help='Split exposures into separate fields when their '
                        'pointings differ by more than this (default 0.35°, '
                        'roughly WFI FOV; matches roman-zoo-align).')
    o.add_argument('--diff-tile', type=int, default=64,
                   help='Diff zoo tile pixel size after resampling.')
    o.add_argument('--register', choices=('sca', 'tile', 'none'), default='sca',
                   help='Diff registration policy (see roman-zoo-align).')
    ap.add_argument('--quiet', action='store_true')
    return ap


@roman_cmdlog.logged('roman-zoo-force')
def main(argv=None):
    from concurrent.futures import ThreadPoolExecutor, as_completed
    from astropy.table import Table

    args = build_parser().parse_args(argv)
    names = ([n.strip() for n in args.classification.split(',') if n.strip()]
             if args.classification else None)
    vet_csv = vet_mod.find_vet_csv(args.path) if args.vet == 'auto' else args.vet
    if not names and (not vet_csv or not os.path.exists(vet_csv)):
        _log('no roman-ext-vet CSV; run roman-ext-vet first (or pass --vet, or pick '
             'targets with --classification)')
        return 1
    if vet_csv and not os.path.exists(vet_csv):
        vet_csv = None
    tfilt = [f.strip() for f in args.target_filter.split(',')] if args.target_filter else None
    excl = [f.strip() for f in args.exclude_flags.split(',') if f.strip()]
    filters = [f.strip() for f in args.filter.split(',')] if args.filter else None
    sel = dict(execution_plan=args.execution_plan, pass_=args.pass_)
    where = ''.join([f' plan {args.execution_plan}' if args.execution_plan is not None else '',
                     f' pass {args.pass_}' if args.pass_ is not None else ''])
    exps = find_exposures([args.path], filters, **sel)
    if not exps:
        _log(f'no roman-phot exposures{" in" + where if where else ""} under {args.path}')
        return 1
    if names:
        unknown = [n for n in names if n not in CLASS_NAMES]
        if unknown:
            _log(f'warning: {",".join(unknown)} is not a label roman-phot is known to write '
                 f'({", ".join(CLASS_NAMES)})')
        sel_exps = find_exposures([args.path], tfilt, **sel)
        for lab, (n, k) in sorted(class_counts(sel_exps, names).items()):
            _log(f'{lab}: {n} detection(s) in {k} of {len(sel_exps)} exposure(s){where}')
        targets = select_classified(sel_exps, names=names, n_objects=args.n_objects,
                                    filters=tfilt, exclude_flags=excl)
        if len(targets['id']) == 0:
            _log(f'no detections labelled {",".join(names)}{where}')
            return 1
    else:
        verdicts = [v.strip() for v in args.verdicts.split(',') if v.strip()]
        targets = select_targets(vet_csv, verdicts=verdicts, n_objects=args.n_objects,
                                 filters=tfilt, exclude_flags=excl,
                                 exp_labels=([e.label for e in find_exposures([args.path],
                                                                              None, **sel)]
                                             if where else None))
        if len(targets['id']) == 0:
            _log(f'no targets with verdicts {verdicts}{where}')
            return 1
    for e in exps:
        vet_mod.load_exposure(e)
    tasks = plan(exps, targets, args.stamp_hw)
    n_pairs = sum(len(v) for v in tasks.values())
    _log(f'{len(targets["id"])} targets (mag {targets["mag"].min():.1f}-'
         f'{targets["mag"].max():.1f}) -> {n_pairs} cutouts from {len(tasks)} SCA files '
         f'in {len({i for i, _ in tasks})} exposures')
    if args.plan:
        if names:
            for t in range(len(targets['id'])):
                print(f"  target {targets['id'][t]:4d}  {targets['ra'][t]:.6f} "
                      f"{targets['dec'][t]:+.6f}  mag {targets['mag'][t]:5.2f}  "
                      f"{targets['classes'][t]} in {targets['n_exp'][t]} exposure(s), "
                      f"first {targets['src_exp'][t]} SCA {targets['src_sca'][t]}")
        for (i, s), idx in sorted(tasks.items()):
            print(f'  {cal_filename(exps[i].label, s)}  {len(idx)} target(s)')
        return 0

    tag = None
    if names:
        tag = '+'.join(names) + ''.join(
            [f'_plan{args.execution_plan:02d}' if args.execution_plan is not None else '',
             f'_pass{args.pass_:03d}' if args.pass_ is not None else ''])
    out_dir = args.out_dir or os.path.join(args.path, 'analysis',
                                           f'forced_{tag}' if tag else 'forced')
    os.makedirs(out_dir, exist_ok=True)
    kw = dict(stamp_hw=args.stamp_hw, r_ap=args.aper / vet_mod._PIX_ARCSEC,
              r_in=args.annulus[0] / vet_mod._PIX_ARCSEC,
              r_out=args.annulus[1] / vet_mod._PIX_ARCSEC, server=args.server)
    results = {}
    failed = []
    t0 = time.time()
    _log(f'streaming {len(tasks)} SCA file(s) with {args.workers} download thread(s)')
    import roman_phot
    # Threads, not processes: each file is ~5 s waiting on MAST for the
    # signed URL plus a few seconds of download, so the work is network-bound
    # and threads overlap it just as well, share one login and one copy of
    # the imports, and hold ~0.2 GB each. The fd-level silencing (--quiet)
    # is process-wide, so it wraps the whole pool rather than each file.
    with roman_phot._quiet_fds(args.quiet):
        _missions(args.server)
        with ThreadPoolExecutor(max_workers=max(1, args.workers)) as pool:
            futs = {pool.submit(force_one_sca, exps[i].label, s, targets['ra'][idx],
                                targets['dec'][idx], **kw): (i, s)
                    for (i, s), idx in tasks.items()}
            for f in as_completed(futs):
                key = futs[f]
                name = cal_filename(exps[key[0]].label, key[1])
                try:
                    results[key] = f.result()
                except Exception as exc:
                    _log(f'{name}: {type(exc).__name__}: {exc}')
                    results[key] = None
                if results[key] is None:
                    failed.append(name)
                if not args.quiet:
                    n, dt = len(results), time.time() - t0
                    _log(f'[{n}/{len(tasks)}] {name}'
                         f'{"" if results[key] is not None else "  FAILED"}'
                         f'  ({dt / n:.1f} s/file, ~{(len(tasks) - n) * dt / n / 60:.0f} min left)')
    for name in sorted(failed):
        _log(f'FAILED: {name}')
    n_fail = sum(r is None for r in results.values())
    _log(f'streamed {len(results) - n_fail}/{len(results)} SCA files in '
         f'{time.time() - t0:.0f}s')

    lookup = vet_mod.VetLookup(vet_csv) if vet_csv else None
    tab = assemble(exps, targets, tasks, results, detect_radius=args.detect_radius,
                   vet_lookup=lookup)
    name = exps[0].label[:5]
    tab.write(os.path.join(out_dir, f'{name}_forced.csv'), format='ascii.csv', overwrite=True)

    if names:
        tt = Table({'target_id': targets['id'], 'ra': targets['ra'], 'dec': targets['dec'],
                    'mag_ab_ref': targets['mag'], 'n_det_class': targets['n_det'],
                    'n_exp_class': targets['n_exp'], 'det_filters': targets['det_filters'],
                    'classes': targets['classes'], 'src_exp': targets['src_exp'],
                    'src_sca': targets['src_sca']})
    else:
        tt = Table({'target_id': targets['id'], 'ra': targets['ra'], 'dec': targets['dec'],
                    'mag_ab_ref': targets['mag'], 'n_det_vet': targets['n_det'],
                    'det_filters': targets['det_filters'], 'vet_verdicts': targets['verdicts']})
    tid = np.asarray(tab['target_id'])
    ok = np.asarray(tab['status']) == 'ok'
    det = np.asarray(tab['detected'], bool)
    tt['n_cover'] = np.bincount(tid, ok, minlength=len(tt) + 1)[1:].astype(int)
    tt['n_detected'] = np.bincount(tid, ok & det, minlength=len(tt) + 1)[1:].astype(int)
    tt['n_forced_snr5'] = np.bincount(
        tid, ok & ~det & (np.nan_to_num(np.asarray(tab['snr'], float)) >= 5),
        minlength=len(tt) + 1)[1:].astype(int)
    for k, v in variability(tab, np.asarray(tt['target_id'])).items():
        tt[k] = v
    tt.write(os.path.join(out_dir, f'{name}_forced_targets.csv'), format='ascii.csv',
             overwrite=True)
    # Split exposures (and hence tasks) by pointing cluster, same policy as
    # roman-zoo-align: single-link on the sphere, split beyond --field-split-deg.
    # Each field gets its own stamp files, strip plot, and diff zoos.
    cluster_ids = cluster_fields(exps, args.field_split_deg)
    n_fields = (max(cluster_ids) + 1) if cluster_ids else 0
    _log(f'{len(exps)} exposures split into {n_fields} field(s) '
         f'(split={args.field_split_deg}°)')
    tasks_by_field = {}
    for (i, s), idx in tasks.items():
        tasks_by_field.setdefault(cluster_ids[i], {})[(i, s)] = idx
    total_stamp_paths = 0
    for cid in sorted(tasks_by_field):
        f_tasks = tasks_by_field[cid]
        field_tag = f'field{cid + 1:02d}'
        field_dir = os.path.join(out_dir, field_tag)
        os.makedirs(field_dir, exist_ok=True)
        # Targets covered by at least one task in this field.
        t_ids = sorted({int(t) for idx in f_tasks.values() for t in idx})
        if not t_ids:
            continue
        sub_targets = {k: (v[t_ids] if hasattr(v, '__getitem__') else v)
                       for k, v in targets.items()}
        # Remap task target indices from global to field-local.
        remap = {g: l for l, g in enumerate(t_ids)}
        f_tasks_local = {k: np.array([remap[int(t)] for t in idx], int)
                         for k, idx in f_tasks.items()}
        stamp_paths = write_stamp_files(field_dir, exps, sub_targets, f_tasks_local,
                                        results, args.stamp_hw)
        total_stamp_paths += len(stamp_paths)
        if not args.no_plot:
            f_tab = tab[np.isin(np.asarray(tab['target_id']),
                                np.asarray(sub_targets['id']))]
            for p in plot_strips(f_tab, sub_targets, exps, results, f_tasks_local,
                                 os.path.join(field_dir, f'{name}_{field_tag}'),
                                 rows_per_page=args.rows_per_page, mark_classes=names):
                _log(f'wrote {p}')
        if args.lightcurves:
            f_tab = tab[np.isin(np.asarray(tab['target_id']), np.asarray(sub_targets['id']))]
            f_tt = tt[np.isin(np.asarray(tt['target_id']), np.asarray(sub_targets['id']))]
            for p in plot_lightcurves(f_tab, f_tt, os.path.join(field_dir, f'{name}_{field_tag}')):
                _log(f'wrote {p}')
        if not args.no_diff:
            diff_dir = os.path.join(field_dir, 'diff')
            os.makedirs(diff_dir, exist_ok=True)
            for p in plot_diffs(exps, sub_targets, f_tasks_local, results, diff_dir,
                                stamp_hw=args.stamp_hw, tile_px=args.diff_tile,
                                register=args.register):
                _log(f'wrote {p}')
    if names and not args.no_plot:
        for p in plot_class_grid(targets, exps, tasks, results,
                                 os.path.join(out_dir, f'{name}_{tag}'),
                                 title=f'{name} {", ".join(names)}{where}: '
                                       f'{len(exps)} exposure(s)',
                                 grid_hw=args.grid_hw, quiet=args.quiet):
            _log(f'wrote {p}')
    _log(f'wrote {name}_forced.csv, {name}_forced_targets.csv and '
         f'{total_stamp_paths} stamp file(s) across {n_fields} field(s) in {out_dir}')
    return 0 if n_fail < len(results) else 1


if __name__ == '__main__':
    sys.exit(main())
