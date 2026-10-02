#!/usr/bin/env python
"""Merge a program's per-exposure roman-phot catalogs into one source catalog.

roman-phot writes one set of catalogs per exposure (point sources, bright
stars, extended sources). A dithered program sees each source in only some
of its exposures, so this tool cross-matches every detection on the sky,
gives each source a Roman ID, and writes one row per source with its flux
in every exposure (NaN where it was not detected or not covered):

    roman_source_id, ra, dec, class, n_det, ...
    gaia_source_id, gaia_name, gaia_sep_arcsec, gaia_g_mag, ...
    {filter}_flux, {filter}_flux_err, {filter}_mag, ...    per-filter mean
    {filter}_{visit_id}_{exp}_flux, ..._flux_err             per exposure

Fluxes are in microjansky (each exposure/SCA through its own AB zeropoint,
from {exp_label}_summary.csv), so exposures and filters compare directly.
Stars (point + bright-star catalogs) and galaxies (extended catalog) are
matched together; `class` is the majority vote over a source's detections.

Usage
-----
    # Program folder written by roman-phot ({output_root}/{program}):
    roman-catalog /data/phot/01062 --list            # what would be merged
    roman-catalog /data/phot/01062                    # -> 01062/catalog/
    roman-catalog /data/phot/01062 --execution-plan 1 --pass 1 --filter F158,F106

    # Outputs (prefix = 5-digit program, or --name):
    #   {prefix}_catalog.csv      one row per source (wide)
    #   {prefix}_detections.csv   one row per detection, with its roman_source_id
    #   {prefix}_exposures.csv    per exposure: counts and astrometric offsets
    #                             vs the merged positions and vs Gaia (WCS check)

Only merge exposures whose WCS is good: offsets larger than the match
radius split one source into several. The exposures table shows this.

Live catalog (built while roman-phot runs)
------------------------------------------
    roman-phot ... --live-catalog --seed-catalog live
    roman-catalog /data/phot/01062 --live /data/phot/01062/live_catalog   # replay

`roman-phot --live-catalog` adds each exposure to {program}/live_catalog/
as soon as its catalogs are written (update_live_catalog: running sums,
same matching, about a second per exposure), so the program catalog is
always current. With `--seed-catalog live`, every exposure after the first
also gets forced aperture photometry at all live-catalog positions on its
SCAs ({exp_label}_forced.csv), and the live catalog keeps per-filter means
of those forced fluxes ({filter}_forced_flux, ...) next to the blind ones.
roman-catalog stays the full, final merge (per-exposure columns, Gaia).
"""

import argparse
import glob
import os
import re
import sys
import time
import warnings
from dataclasses import dataclass, field

import numpy as np

AB_UJY_ZP = 23.9            # AB mag of 1 microjansky
_ARCSEC = 1.0 / 3600.0

_LABEL_RE = re.compile(r'^(?P<visit_id>\d{19})_(?P<exposure>\d{4})_(?P<filter>[a-z0-9]+)$')

# roman-phot catalog suffix -> (kind, flux column, flux error column, id column,
# x column, y column). Artifacts are left out on purpose.
_CATALOGS = (
    ('point_sources',    'point',       'flux_corrected', 'flux_corrected_err', 'source_id', 'x', 'y'),
    ('bright_stars',     'bright_star', 'flux_corrected', 'flux_corrected_err', 'source_id', 'x', 'y'),
    ('extended_sources', 'extended',    'flux_kron',      'flux_kron_err',      'label',
     'x_centroid', 'y_centroid'),
)
KINDS = tuple(c[1] for c in _CATALOGS)
_STAR_KINDS = (KINDS.index('point'), KINDS.index('bright_star'))


def _log(msg):
    print(f'[roman_catalog] {msg}', file=sys.stderr)


# ---------------------------------------------------------------------------
# Finding and reading the per-exposure catalogs
# ---------------------------------------------------------------------------

@dataclass
class ExposureCatalogs:
    label: str
    path: str
    visit_id: str
    exposure: int
    filter: str
    start: str = None
    zp: dict = field(default_factory=dict)      # sca -> zp_ab

    @property
    def key(self):
        return f'{self.filter}_{self.visit_id}_{self.exposure:04d}'


def _exposure_dirs(paths):
    """Exposure folders under each path: a program folder (with exposures/),
    a folder of exposure folders, or exposure folders themselves."""
    out = []
    for p in paths:
        p = os.path.normpath(p)
        if _LABEL_RE.match(os.path.basename(p)) and os.path.isdir(p):
            out.append(p)
            continue
        base = os.path.join(p, 'exposures') if os.path.isdir(os.path.join(p, 'exposures')) else p
        out += [d for d in sorted(glob.glob(os.path.join(base, '*')))
                if os.path.isdir(d) and _LABEL_RE.match(os.path.basename(d))]
    return sorted(set(out))


def _read_csv(path, names=None):
    from astropy.table import Table
    with open(path) as f:
        header = f.readline().strip().split(',')
    keep = [n for n in names if n in header] if names else None
    return Table.read(path, format='ascii.csv', include_names=keep, fast_reader=True)


def find_exposures(paths, *, filters=None, execution_plan=None, pass_=None, segment=None,
                   observation=None, visit=None, after=None):
    """ExposureCatalogs for every roman-phot exposure folder that matches the filters."""
    from roman_mast import parse_visit_id
    want = {'execution_plan': execution_plan, 'pass': pass_, 'segment': segment,
            'observation': observation, 'visit': visit}
    filters = {f.lower() for f in filters} if filters else None
    exps = []
    for d in _exposure_dirs(paths):
        label = os.path.basename(d)
        m = _LABEL_RE.match(label)
        if filters and m['filter'] not in filters:
            continue
        vid = parse_visit_id(m['visit_id'])
        if any(v is not None and vid[k] not in v for k, v in want.items()):
            continue
        # roman-phot writes the summary after the catalogs, so no summary means
        # an unfinished (or killed) run; it also carries the zeropoints.
        summary = os.path.join(d, f'{label}_summary.csv')
        if not os.path.exists(summary):
            _log(f'skipping {label}: no {label}_summary.csv (unfinished run?)')
            continue
        if not any(os.path.exists(os.path.join(d, f'{label}_{c[0]}.csv')) for c in _CATALOGS):
            continue
        e = ExposureCatalogs(label=label, path=d, visit_id=m['visit_id'],
                             exposure=int(m['exposure']), filter=m['filter'])
        s = _read_csv(summary, ['sca', 'zp_ab'])
        if 'zp_ab' in s.colnames:
            e.zp = {int(a): float(b) for a, b in zip(s['sca'], s['zp_ab'])}
        meta = os.path.join(d, f'{label}_metadata.csv')
        if os.path.exists(meta):
            t = _read_csv(meta, ['exp_start'])
            if len(t) and 'exp_start' in t.colnames and not np.ma.is_masked(t['exp_start'][0]):
                e.start = str(t['exp_start'][0])
        if after is not None and (e.start is None or e.start < after):
            continue
        exps.append(e)
    # Filter, then time: the per-exposure columns come out grouped by filter.
    exps.sort(key=lambda e: (e.filter, e.start or '', e.label))
    return exps


def load_detections(exps, quiet=False):
    """Stack every exposure's catalogs into one dict of detection arrays.

    Fluxes go to microjansky through the zeropoint roman-phot used for that
    SCA: mag_ab = -2.5 log10(flux) + zp_ab, so flux_uJy = flux * 10**((23.9 - zp)/2.5).
    """
    cols = {k: [] for k in ('exp', 'kind', 'sca', 'id', 'x', 'y', 'ra', 'dec',
                            'flux', 'flux_err', 'method')}
    for i, e in enumerate(exps):
        n_exp = 0
        for suffix, kind, fcol, ecol, idcol, xcol, ycol in _CATALOGS:
            path = os.path.join(e.path, f'{e.label}_{suffix}.csv')
            if not os.path.exists(path):
                continue
            t = _read_csv(path, ['ra', 'dec', 'sca', fcol, ecol, idcol, xcol, ycol, 'flux_method'])
            if len(t) == 0 or 'ra' not in t.colnames:
                continue
            ra = np.asarray(t['ra'], float)
            dec = np.asarray(t['dec'], float)
            ok = np.isfinite(ra) & np.isfinite(dec)
            t, ra, dec = t[ok], ra[ok], dec[ok]
            n = len(t)
            sca = np.asarray(t['sca'], int)
            zp = np.array([e.zp.get(s, np.nan) for s in sca])
            to_ujy = 10.0 ** ((AB_UJY_ZP - zp) / 2.5)

            def _col(name, dtype=float, fill=np.nan):
                if name not in t.colnames:
                    return np.full(n, fill, dtype=dtype)
                return np.asarray(t[name].filled(fill) if hasattr(t[name], 'filled')
                                  else t[name], dtype=dtype)

            cols['exp'].append(np.full(n, i, np.int32))
            cols['kind'].append(np.full(n, KINDS.index(kind), np.int8))
            cols['sca'].append(sca.astype(np.int8))
            cols['id'].append(_col(idcol, np.int64, -1))
            cols['x'].append(_col(xcol))
            cols['y'].append(_col(ycol))
            cols['ra'].append(ra)
            cols['dec'].append(dec)
            cols['flux'].append(_col(fcol) * to_ujy)
            cols['flux_err'].append(_col(ecol) * to_ujy)
            cols['method'].append(_col('flux_method', 'U4', '') if kind != 'extended'
                                  else np.full(n, 'kron', 'U4'))
            n_exp += n
        if not quiet:
            _log(f'{e.label}: {n_exp} detections')
        missing = [s for s, z in e.zp.items() if not np.isfinite(z)]
        if not e.zp or missing:
            _log(f'WARNING {e.label}: no zeropoint for SCA(s) {missing or "all"}; '
                 f'their fluxes are NaN')
        elif any(z == 27.5 for z in e.zp.values()) and not quiet:
            # roman-phot's placeholder when CRDS has no zeropoint.
            _log(f'WARNING {e.label}: zp_ab = 27.5 (roman-phot fallback) on some SCAs; '
                 f'their fluxes are not calibrated')
    det = {k: (np.concatenate(v) if v else np.array([])) for k, v in cols.items()}
    # Flux used in the per-filter means. A bright star's aperture flux is
    # lost under the saturation mask, so only its ePSF flux counts.
    det['usable'] = (np.isfinite(det['flux']) & np.isfinite(det['flux_err'])
                     & (det['flux_err'] > 0)
                     & ~((det['kind'] == KINDS.index('bright_star')) & (det['method'] != 'psf')))
    return det


# ---------------------------------------------------------------------------
# Cross-matching
# ---------------------------------------------------------------------------

def _unit(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    cd = np.cos(dec)
    return np.column_stack([cd * np.cos(ra), cd * np.sin(ra), np.sin(dec)])


def _radec(xyz):
    xyz = xyz / np.linalg.norm(xyz, axis=1)[:, None]
    return (np.degrees(np.arctan2(xyz[:, 1], xyz[:, 0])) % 360.0,
            np.degrees(np.arcsin(np.clip(xyz[:, 2], -1, 1))))


def _chord(arcsec):
    return 2.0 * np.sin(np.radians(arcsec * _ARCSEC) / 2.0)


def _arcsec(chord):
    return np.degrees(2.0 * np.arcsin(np.clip(chord / 2.0, 0, 1))) * 3600.0


def match_detections(xyz, exp, radius_arcsec, order=None):
    """Source index for every detection.

    Exposures are added one at a time (deepest first unless `order` is given)
    against the running mean positions of the sources found so far. A source
    takes at most one detection per exposure, the closest; the others and
    anything farther than `radius_arcsec` start new sources.
    """
    src = np.full(len(xyz), -1, np.int64)
    sums = np.zeros((0, 3))
    if order is None:
        order = np.argsort(-np.bincount(exp), kind='stable')
    for e in order:
        idx = np.flatnonzero(exp == e)
        if len(idx) == 0:
            continue
        src[idx] = match_exposure(sums, xyz[idx], radius_arcsec)
        sums = np.vstack([sums, np.zeros((int(src[idx].max()) + 1 - len(sums), 3))])
        sums[src[idx]] += xyz[idx]      # one detection per source per exposure
    return src


def match_exposure(sums, xyz, radius_arcsec):
    """Source index for each detection of ONE exposure.

    `sums` holds the summed unit vectors of the sources found so far (their
    mean positions). Each source takes at most the closest detection within
    `radius_arcsec`; every other detection starts a new source, numbered
    len(sums), len(sums) + 1, ...
    """
    from scipy.spatial import cKDTree
    src = np.full(len(xyz), -1, np.int64)
    if len(sums) and len(xyz):
        centers = sums / np.linalg.norm(sums, axis=1)[:, None]
        d, j = cKDTree(centers).query(xyz, k=1, distance_upper_bound=_chord(radius_arcsec))
        hit = np.flatnonzero(np.isfinite(d))
        hit = hit[np.argsort(d[hit], kind='stable')]
        _, first = np.unique(j[hit], return_index=True)
        src[hit[first]] = j[hit[first]]
    new = np.flatnonzero(src < 0)
    src[new] = np.arange(len(sums), len(sums) + len(new))
    return src


def iau_names(ra, dec, prefix='ROMAN'):
    """'{prefix} JHHMMSS.ss+DDMMSS.s' (truncated, IAU style); twins get a/b/c... suffixes."""
    cs = np.floor(np.mod(ra, 360.0) / 15.0 * 3600.0 * 100.0).astype(np.int64)
    ds = np.floor(np.abs(dec) * 3600.0 * 10.0).astype(np.int64)
    sign = np.where(dec < 0, '-', '+')
    names = np.array([
        f'{prefix} J{c // 360000:02d}{c // 6000 % 60:02d}{c // 100 % 60:02d}.{c % 100:02d}'
        f'{s}{d // 36000:02d}{d // 600 % 60:02d}{d // 10 % 60:02d}.{d % 10}'
        for c, d, s in zip(cs, ds, sign)], dtype=object)
    _, inv, counts = np.unique(names, return_inverse=True, return_counts=True)
    idx = np.flatnonzero(counts[inv] > 1)
    if len(idx):
        idx = idx[np.argsort(inv[idx], kind='stable')]
        g = inv[idx]
        first = np.maximum.accumulate(np.where(np.r_[True, g[1:] != g[:-1]],
                                               np.arange(len(g)), 0))
        for i, k in zip(idx, np.arange(len(g)) - first):
            names[i] = f'{names[i]}{chr(ord("a") + k % 26)}'
    return names.astype(str)


# ---------------------------------------------------------------------------
# Gaia
# ---------------------------------------------------------------------------

def gaia_for_positions(ra, dec, *, g_limit=21.0, cell_deg=0.3, cache_dir=None, epoch=None,
                       quiet=False):
    """Gaia DR3 sources covering the given positions, moved to `epoch` (ISO time).

    The sky is cut into ~cell_deg cells and one cone per occupied cell is
    queried (and cached as ECSV), so a large dithered footprint never needs
    one huge query. Returns (table, ra, dec) or None.
    """
    from astropy.coordinates import SkyCoord
    from astropy.table import Table, unique, vstack
    from astropy.time import Time
    import astropy.units as u
    from roman_phot import query_gaia_region

    j = np.floor(dec / cell_deg).astype(int)
    dec_c = (j + 0.5) * cell_deg
    i = np.floor(ra * np.cos(np.radians(dec_c)) / cell_deg).astype(int)
    cells = sorted(set(zip(i.tolist(), j.tolist())))
    radius = 0.75 * cell_deg        # covers the cell corners, with margin
    tables = []
    for ci, cj in cells:
        dc = (cj + 0.5) * cell_deg
        rc = ((ci + 0.5) * cell_deg / np.cos(np.radians(dc))) % 360.0
        cache = (os.path.join(cache_dir, f'gaia_dr3_{rc:.4f}_{dc:+.4f}_r{radius:.3f}'
                                         f'_g{g_limit:.1f}.ecsv') if cache_dir else None)
        if cache and os.path.exists(cache):
            tables.append(Table.read(cache))
            continue
        try:
            t = query_gaia_region(rc, dc, radius, g_limit=g_limit)
        except Exception as exc:
            _log(f'WARNING Gaia query at ({rc:.3f}, {dc:+.3f}) failed: {type(exc).__name__}: {exc}')
            continue
        if cache:
            os.makedirs(cache_dir, exist_ok=True)
            t.write(cache, overwrite=True)
        tables.append(t)
    tables = [t for t in tables if len(t)]
    if not tables:
        return None
    g = unique(vstack(tables, metadata_conflicts='silent'), keys='source_id')
    if not quiet:
        _log(f'Gaia: {len(g)} sources (G<{g_limit}) from {len(cells)} cell(s)')

    gra = np.asarray(g['ra'], float)
    gdec = np.asarray(g['dec'], float)
    pmra = np.asarray(np.ma.filled(g['pmra'], np.nan), float)
    pmdec = np.asarray(np.ma.filled(g['pmdec'], np.nan), float)
    pm = np.isfinite(pmra) & np.isfinite(pmdec)
    if epoch is not None and pm.any():
        # Two-parameter solutions (no proper motion) stay at the Gaia epoch.
        c = SkyCoord(ra=gra[pm] * u.deg, dec=gdec[pm] * u.deg,
                     pm_ra_cosdec=pmra[pm] * u.mas / u.yr, pm_dec=pmdec[pm] * u.mas / u.yr,
                     obstime=Time(np.asarray(g['ref_epoch'], float)[pm], format='jyear'))
        with warnings.catch_warnings():
            # ERFA "distance overridden": Gaia rows carry no distance here.
            warnings.simplefilter('ignore')
            c = c.apply_space_motion(new_obstime=Time(epoch))
        gra[pm], gdec[pm] = c.ra.deg, c.dec.deg
    return g, gra, gdec


def match_gaia(src_xyz, gra, gdec, radius_arcsec):
    """(gaia index or -1, separation arcsec) per source; each Gaia star names one source.

    `radius_arcsec` may be an array (one radius per source).
    """
    from scipy.spatial import cKDTree
    radius = np.broadcast_to(np.asarray(radius_arcsec, float), (len(src_xyz),))
    d, j = cKDTree(_unit(gra, gdec)).query(src_xyz, k=1,
                                            distance_upper_bound=_chord(radius.max()))
    hit = np.flatnonzero(np.isfinite(d) & (d <= _chord(radius)))
    hit = hit[np.argsort(d[hit], kind='stable')]
    _, first = np.unique(j[hit], return_index=True)
    keep = hit[first]
    gi = np.full(len(src_xyz), -1, np.int64)
    sep = np.full(len(src_xyz), np.nan)
    gi[keep] = j[keep]
    sep[keep] = _arcsec(d[keep])
    return gi, sep


# ---------------------------------------------------------------------------
# Building the catalog
# ---------------------------------------------------------------------------

def _mag(flux, err):
    with np.errstate(invalid='ignore', divide='ignore'):
        safe = np.where(flux > 0, flux, np.nan)
        return AB_UJY_ZP - 2.5 * np.log10(safe), 1.0857 * err / safe


def _median_offsets(det_ra, det_dec, ref_ra, ref_dec, groups, n_groups, sel):
    """Median (dRA cos dec, dDec) in mas per group over detections in `sel`."""
    dra = ((det_ra - ref_ra + 180.0) % 360.0 - 180.0) * np.cos(np.radians(ref_dec)) * 3.6e6
    ddec = (det_dec - ref_dec) * 3.6e6
    out = np.full((n_groups, 3), np.nan)
    for g in range(n_groups):
        m = sel & (groups == g)
        if m.any():
            out[g] = np.median(dra[m]), np.median(ddec[m]), m.sum()
    return out


def _gaia_recovery(exps, det, src, gi, gra, gdec, gmag, cell_arcsec=30.0):
    """Per exposure: (Gaia stars 14 <= G < 20 inside its coverage, fraction it detected).

    Coverage is the set of ~30" cells holding any of the exposure's detections.
    A good WCS recovers ~90 %; a wrong one recovers almost nothing, while its
    few chance matches can still give a small median offset.
    """
    sel = (gmag >= 14.0) & (gmag < 20.0)
    ra0, dec0 = np.median(det['ra']), np.median(det['dec'])
    cosd = np.cos(np.radians(dec0))

    def _cells(ra, dec):
        x = np.floor(((ra - ra0 + 180.0) % 360.0 - 180.0) * cosd * 3600.0 / cell_arcsec)
        y = np.floor((dec - dec0) * 3600.0 / cell_arcsec)
        return x.astype(np.int64) * 1_000_003 + y.astype(np.int64)

    g_cells = _cells(gra[sel], gdec[sel])
    g_src = np.full(len(gra), -1, np.int64)       # Gaia index -> source index
    g_src[gi[gi >= 0]] = np.flatnonzero(gi >= 0)
    g_src = g_src[sel]
    out = np.zeros((len(exps), 2))
    for e in range(len(exps)):
        m = det['exp'] == e
        covered = np.isin(g_cells, np.unique(_cells(det['ra'][m], det['dec'][m])))
        seen = np.zeros(src.max() + 1, bool)
        seen[src[m]] = True
        found = (g_src[covered] >= 0) & seen[np.maximum(g_src[covered], 0)]
        out[e] = covered.sum(), found.mean() if covered.any() else np.nan
    return out


def build_catalog(exps, det, *, match_radius=0.25, gaia=True, gaia_radius=0.3,
                  gaia_radius_bright=1.0, gaia_g_limit=21.0, gaia_cache_dir=None,
                  id_prefix='ROMAN', max_sources=None, quiet=False):
    """Cross-match the detections; return (catalog, detections, exposures) Tables."""
    from astropy.table import MaskedColumn, Table

    t0 = time.time()
    xyz = _unit(det['ra'], det['dec'])
    src = match_detections(xyz, det['exp'], match_radius)
    n_src = int(src.max()) + 1 if len(src) else 0
    sums = np.zeros((n_src, 3))
    np.add.at(sums, src, xyz)
    s_ra, s_dec = _radec(sums)
    s_xyz = _unit(s_ra, s_dec)
    sep = _arcsec(np.linalg.norm(xyz - s_xyz[src], axis=1))
    if not quiet:
        _log(f'matched {len(src)} detections from {len(exps)} exposures into {n_src} sources '
             f'(r={match_radius}") in {time.time() - t0:.1f}s')

    # Sort sources by Dec then RA so the catalog reads spatially.
    order = np.lexsort((s_ra, s_dec))
    rank = np.empty(n_src, np.int64)
    rank[order] = np.arange(n_src)
    src = rank[src]
    s_ra, s_dec, s_xyz = s_ra[order], s_dec[order], s_xyz[order]

    n_det = np.bincount(src, minlength=n_src)
    kind_n = np.bincount(src * len(KINDS) + det['kind'],
                         minlength=n_src * len(KINDS)).reshape(n_src, len(KINDS))
    star_frac = kind_n[:, list(_STAR_KINDS)].sum(1) / np.maximum(n_det, 1)
    cls = np.where(star_frac > 0.5, 'star', np.where(star_frac < 0.5, 'galaxy', 'ambiguous'))
    with np.errstate(invalid='ignore'):
        pos_rms = np.sqrt(np.bincount(src, sep ** 2, minlength=n_src) / np.maximum(n_det - 1, 1))
    pos_rms[n_det < 2] = np.nan

    names = iau_names(s_ra, s_dec, id_prefix)
    cat = Table()
    cat['roman_source_id'] = names
    cat['ra'] = s_ra
    cat['dec'] = s_dec
    cat['pos_rms_arcsec'] = pos_rms
    cat['class'] = cls
    cat['star_frac'] = star_frac
    cat['n_det'] = n_det
    cat['n_filters'] = np.zeros(n_src, int)     # filled below
    for k, kind in enumerate(KINDS):
        cat[f'n_{kind}'] = kind_n[:, k]

    # Gaia names.
    epoch = sorted(e.start for e in exps if e.start)
    epoch = epoch[len(epoch) // 2] if epoch else None
    gi = np.full(n_src, -1, np.int64)
    gsep = np.full(n_src, np.nan)
    g = None
    if gaia and n_src:
        res = gaia_for_positions(s_ra, s_dec, g_limit=gaia_g_limit, cache_dir=gaia_cache_dir,
                                 epoch=epoch, quiet=quiet)
        if res is not None:
            g, gra, gdec = res
            # Saturated cores centroid a few tenths of an arcsec off.
            radius = np.where(kind_n[:, KINDS.index('bright_star')] > 0,
                              max(gaia_radius, gaia_radius_bright), gaia_radius)
            gi, gsep = match_gaia(s_xyz, gra, gdec, radius)
            if not quiet:
                _log(f'Gaia: {int((gi >= 0).sum())} sources matched within {gaia_radius}" '
                     f'({gaia_radius_bright}" for bright stars; epoch {epoch})')
    has = gi >= 0
    gid = np.zeros(n_src, np.int64)
    gcols = {}
    if g is not None:
        gid[has] = np.asarray(g['source_id'], np.int64)[gi[has]]
        for c, name in (('phot_g_mean_mag', 'gaia_g_mag'), ('phot_rp_mean_mag', 'gaia_rp_mag')):
            v = np.full(n_src, np.nan)
            v[has] = np.asarray(np.ma.filled(g[c], np.nan), float)[gi[has]]
            gcols[name] = v
    cat['gaia_source_id'] = MaskedColumn(gid, mask=~has)
    cat['gaia_name'] = np.where(has, np.char.add('Gaia DR3 ', gid.astype(str)), '')
    cat['gaia_sep_arcsec'] = gsep
    for name in ('gaia_g_mag', 'gaia_rp_mag'):
        cat[name] = gcols.get(name, np.full(n_src, np.nan))

    # Per-filter inverse-variance means, then one flux/err pair per exposure.
    exp_filter = np.array([e.filter for e in exps])
    det_filter = exp_filter[det['exp']]
    use = det['usable']
    for f in dict.fromkeys(exp_filter):
        m = use & (det_filter == f)
        w = np.where(m, 1.0 / np.where(m, det['flux_err'], 1.0) ** 2, 0.0)
        sw = np.bincount(src, w, minlength=n_src)
        swf = np.bincount(src, w * np.where(m, det['flux'], 0.0), minlength=n_src)
        nobs = np.bincount(src, m.astype(float), minlength=n_src).astype(int)
        with np.errstate(invalid='ignore', divide='ignore'):
            flux = np.where(sw > 0, swf / sw, np.nan)
            err = np.where(sw > 0, 1.0 / np.sqrt(sw), np.nan)
            chi2 = np.bincount(src, np.where(m, w * (det['flux'] - flux[src]) ** 2, 0.0),
                               minlength=n_src)
            chi2nu = np.where(nobs > 1, chi2 / np.maximum(nobs - 1, 1), np.nan)
        mag, mag_err = _mag(flux, err)
        cat[f'{f}_flux'] = flux
        cat[f'{f}_flux_err'] = err
        cat[f'{f}_mag'] = mag
        cat[f'{f}_mag_err'] = mag_err
        cat[f'{f}_nobs'] = nobs
        cat[f'{f}_chi2nu'] = chi2nu
        cat['n_filters'] += nobs > 0

    # Cap catalog size: keep the brightest N sources (by peak per-filter flux).
    # This dominates memory when the per-exposure flux columns are allocated.
    if max_sources is not None and n_src > max_sources:
        peak = np.full(n_src, -np.inf)
        for f in dict.fromkeys(exp_filter):
            fv = np.asarray(cat[f'{f}_flux'], float)
            fv = np.where(np.isfinite(fv), fv, -np.inf)
            peak = np.maximum(peak, fv)
        keep_src = np.argsort(-peak, kind='stable')[:max_sources]
        keep_src.sort()
        new_idx = np.full(n_src, -1, np.int64)
        new_idx[keep_src] = np.arange(len(keep_src))
        # Subset detections to those pointing at kept sources, remap src.
        det_keep = new_idx[src] >= 0
        for k in list(det.keys()):
            det[k] = det[k][det_keep]
        src = new_idx[src][det_keep]
        sep = sep[det_keep]
        xyz = xyz[det_keep]
        det_filter = det_filter[det_keep]
        use = use[det_keep]
        # Subset all the per-source arrays and the cat table.
        cat = cat[keep_src]
        s_ra = s_ra[keep_src]
        s_dec = s_dec[keep_src]
        s_xyz = s_xyz[keep_src]
        n_det = n_det[keep_src]
        kind_n = kind_n[keep_src]
        star_frac = star_frac[keep_src]
        names = names[keep_src]
        gi = gi[keep_src]
        has = has[keep_src]
        n_src = len(keep_src)
        if not quiet:
            _log(f'kept brightest {n_src} sources (--max-sources)')

    # Long-format detections, built now so we can free the big per-detection
    # arrays before allocating 2 * n_exp * n_src per-exposure columns.
    dmag, dmag_err = _mag(det['flux'], det['flux_err'])
    dets = Table()
    dets['roman_source_id'] = names[src]
    dets['exp_label'] = np.array([e.label for e in exps])[det['exp']]
    dets['filter'] = det_filter
    dets['sca'] = det['sca']
    dets['kind'] = np.array(KINDS)[det['kind']]
    dets['catalog_id'] = det['id']
    dets['x'] = det['x']
    dets['y'] = det['y']
    dets['ra'] = det['ra']
    dets['dec'] = det['dec']
    dets['sep_arcsec'] = sep
    dets['flux'] = det['flux']
    dets['flux_err'] = det['flux_err']
    dets['mag_ab'] = dmag
    dets['mag_err'] = dmag_err
    dets['flux_method'] = det['method']
    dets['in_mean'] = use

    # Per-exposure astrometry vs merged positions (before we drop det['ra']/dec).
    n_e = len(exps)
    multi = n_det[src] > 1
    vs_src = _median_offsets(det['ra'], det['dec'], s_ra[src], s_dec[src], det['exp'], n_e, multi)
    vs_gaia = np.full((n_e, 3), np.nan)
    if g is not None:
        star_det = np.isin(det['kind'], _STAR_KINDS) & has[src]
        gidx = np.where(has, gi, 0)[src]
        vs_gaia = _median_offsets(det['ra'], det['dec'], gra[gidx], gdec[gidx], det['exp'], n_e,
                                  star_det)
    rec = np.full((n_e, 2), np.nan)
    if g is not None:
        rec = _gaia_recovery(exps, det, src, gi, gra, gdec,
                             np.asarray(np.ma.filled(g['phot_g_mean_mag'], np.nan), float))

    # Per-exposure detection counts by kind (needed for the exposures table below).
    counts = np.bincount(det['exp'] * len(KINDS) + det['kind'],
                         minlength=n_e * len(KINDS)).reshape(n_e, len(KINDS))

    # Free the big per-detection arrays we no longer need; only exp/flux/flux_err
    # are used by the per-exposure column loop below.
    d_exp = det['exp']
    d_flux = det['flux'].astype(np.float32)
    d_flux_err = det['flux_err'].astype(np.float32)
    del det, dmag, dmag_err, sep, xyz, s_xyz, det_filter, use, star_frac, kind_n, sums
    import gc
    gc.collect()

    for i, e in enumerate(exps):
        m = d_exp == i
        flux = np.full(n_src, np.nan, np.float32)
        err = np.full(n_src, np.nan, np.float32)
        flux[src[m]] = d_flux[m]
        err[src[m]] = d_flux_err[m]
        cat[f'{e.key}_flux'] = flux
        cat[f'{e.key}_flux_err'] = err
    for c in cat.colnames:
        if c.endswith(('_flux', '_flux_err')):
            cat[c].unit = 'uJy'
    cat.meta['comments'] = [f'match_radius_arcsec={match_radius}',
                            f'gaia_radius_arcsec={gaia_radius} (bright stars '
                            f'{gaia_radius_bright}) gaia_epoch={epoch}']

    ex = Table()
    ex['exp_label'] = [e.label for e in exps]
    ex['filter'] = [e.filter for e in exps]
    ex['exp_start'] = [e.start or '' for e in exps]
    ex['column'] = [e.key for e in exps]
    ex['n_det'] = counts.sum(1)
    for k, kind in enumerate(KINDS):
        ex[f'n_{kind}'] = counts[:, k]
    ex['n_multi'] = np.bincount(d_exp, multi.astype(float), minlength=n_e).astype(int)
    ex['dra_mas_vs_merged'], ex['ddec_mas_vs_merged'] = vs_src[:, 0], vs_src[:, 1]
    ex['n_gaia'] = np.nan_to_num(vs_gaia[:, 2]).astype(int)
    ex['dra_mas_vs_gaia'], ex['ddec_mas_vs_gaia'] = vs_gaia[:, 0], vs_gaia[:, 1]
    ex['n_gaia_covered'] = np.nan_to_num(rec[:, 0]).astype(int)
    ex['gaia_recovered_frac'] = rec[:, 1]
    lim = 0.5 * match_radius * 1000.0
    for row in ex:
        off = np.hypot(row['dra_mas_vs_gaia'], row['ddec_mas_vs_gaia'])
        if row['n_gaia_covered'] >= 20 and row['gaia_recovered_frac'] < 0.5:
            _log(f'WARNING {row["exp_label"]}: detected only '
                 f'{100 * row["gaia_recovered_frac"]:.0f}% of the {row["n_gaia_covered"]} '
                 f'Gaia stars (14<G<20) it covers; its WCS is probably wrong')
        elif np.isfinite(off) and off > lim:
            _log(f'WARNING {row["exp_label"]}: WCS {off:.0f} mas off Gaia (> half the '
                 f'{match_radius}" match radius); its sources may not match')
    return cat, dets, ex


# ---------------------------------------------------------------------------
# Live catalog: updated one exposure at a time, while roman-phot runs
# ---------------------------------------------------------------------------
#
# The live catalog keeps only running sums per source (position, detection
# counts, per-filter inverse-variance flux sums), so adding an exposure costs
# the same however many came before. Matching is match_exposure, as in
# build_catalog, but in arrival order instead of deepest first. A source's
# roman_source_id is fixed when it is first seen, so forced photometry
# measured against an older copy still lands on the right row.
#
# Files in the live folder (prefix = 5-digit program):
#   {prefix}_live_state.fits      the running sums (and the seed list)
#   {prefix}_live_catalog.csv     one row per source, means so far
#   {prefix}_live_exposures.csv   exposures merged, in order, with WCS checks
#   .lock                         serializes updates (SLURM array tasks)

LIVE_FORCED_MAX_BAD = 0.1       # forced fluxes with more of the aperture masked are left out


def live_paths(live_dir, prefix):
    return {k: os.path.join(live_dir, f'{prefix}_live_{k}.{ext}')
            for k, ext in (('state', 'fits'), ('catalog', 'csv'), ('exposures', 'csv'))}


class _LiveLock:
    """Exclusive flock on live_dir/.lock (works across processes on one host
    and on most shared file systems; NFS needs lockd)."""

    def __init__(self, live_dir):
        self.path = os.path.join(live_dir, '.lock')

    def __enter__(self):
        import fcntl
        os.makedirs(os.path.dirname(self.path), exist_ok=True)
        self.f = open(self.path, 'w')
        fcntl.flock(self.f, fcntl.LOCK_EX)
        return self

    def __exit__(self, *exc):
        import fcntl
        fcntl.flock(self.f, fcntl.LOCK_UN)
        self.f.close()


def _load_live(paths):
    from astropy.table import Table
    if os.path.exists(paths['state']):
        state = Table.read(paths['state'])
        state['roman_source_id'] = state['roman_source_id'].astype(str)
    else:
        state = Table({'roman_source_id': np.array([], dtype='U40'),
                       **{c: np.array([], float) for c in ('sx', 'sy', 'sz', 'ra', 'dec')},
                       **{c: np.array([], np.int32)
                          for c in ['n_det'] + [f'n_{k}' for k in KINDS]},
                       'first_exposure': np.array([], dtype='U40')})
    exps = (Table.read(paths['exposures'], format='ascii.csv')
            if os.path.exists(paths['exposures']) else None)
    return state, exps


def _new_names(ra, dec, taken, prefix):
    """IAU names for new sources, made unique against the names already taken."""
    names = iau_names(ra, dec, prefix)
    for i, n in enumerate(names):
        if n in taken:
            k = 0
            while f'{n}{chr(ord("a") + k % 26)}{"" if k < 26 else k // 26}' in taken:
                k += 1
            names[i] = n = f'{n}{chr(ord("a") + k % 26)}{"" if k < 26 else k // 26}'
        taken.add(n)
    return names


def _add_sums(state, prefix, src, flux, err, use):
    """Add inverse-variance sums for one filter: {prefix}_sw/_swf/_swf2/_nobs."""
    n = len(state)
    for c, dt in (('sw', float), ('swf', float), ('swf2', float), ('nobs', np.int32)):
        if f'{prefix}_{c}' not in state.colnames:
            state[f'{prefix}_{c}'] = np.zeros(n, dt)
    w = np.where(use, 1.0 / np.where(use, err, 1.0) ** 2, 0.0)
    f = np.where(use, flux, 0.0)
    for c, v in (('sw', w), ('swf', w * f), ('swf2', w * f * f)):
        state[f'{prefix}_{c}'] += np.bincount(src, v, minlength=n)
    state[f'{prefix}_nobs'] += np.bincount(src, use.astype(float), minlength=n).astype(np.int32)


def _forced_detections(exp, names_to_idx, quiet=False):
    """(source index, flux uJy, err uJy, usable) from {label}_forced.csv, or None."""
    path = os.path.join(exp.path, f'{exp.label}_forced.csv')
    if not os.path.exists(path):
        return None
    t = _read_csv(path, ['roman_source_id', 'sca', 'flux_corrected', 'flux_corrected_err',
                         'bad_frac'])
    if len(t) == 0:
        return None
    ids = np.asarray(t['roman_source_id']).astype(str)
    idx = np.array([names_to_idx.get(s, -1) for s in ids], np.int64)
    zp = np.array([exp.zp.get(int(s), np.nan) for s in t['sca']])
    to_ujy = 10.0 ** ((AB_UJY_ZP - zp) / 2.5)
    flux = np.asarray(t['flux_corrected'], float) * to_ujy
    err = np.asarray(t['flux_corrected_err'], float) * to_ujy
    bad = (np.asarray(t['bad_frac'], float) if 'bad_frac' in t.colnames
           else np.zeros(len(t)))
    use = (idx >= 0) & np.isfinite(flux) & np.isfinite(err) & (err > 0) \
        & (bad <= LIVE_FORCED_MAX_BAD)
    if not quiet and (idx < 0).any():
        _log(f'{exp.label}: {int((idx < 0).sum())} forced rows name sources not in the '
             f'live catalog (seeded from another catalog?); skipped')
    return np.maximum(idx, 0), flux, err, use


def update_live_catalog(live_dir, exp, *, prefix=None, match_radius=0.25,
                        id_prefix='ROMAN', write_csv=True, quiet=False):
    """Add one roman-phot exposure (an ExposureCatalogs) to the live catalog.

    Returns the exposure's row of the live exposures table (a dict), or None
    if it was already merged. Safe to call from several processes at once.
    """
    from astropy.table import Table, vstack
    prefix = prefix or exp.visit_id[:5]
    paths = live_paths(live_dir, prefix)
    t0 = time.time()
    with _LiveLock(live_dir):
        state, exps = _load_live(paths)
        if exps is not None and exp.label in set(np.asarray(exps['exp_label']).astype(str)):
            if not quiet:
                _log(f'live: {exp.label} already merged; skipped')
            return None
        det = load_detections([exp], quiet=True)
        n_old = len(state)
        xyz = _unit(det['ra'], det['dec']) if len(det['ra']) else np.zeros((0, 3))
        sums = np.column_stack([state['sx'], state['sy'], state['sz']]) if n_old \
            else np.zeros((0, 3))
        src = match_exposure(sums, xyz, match_radius)
        old = src < n_old

        # WCS check before the sums move: median offset of this exposure's
        # star detections from the sources they joined.
        row = {'exp_label': exp.label, 'filter': exp.filter, 'exp_start': exp.start or '',
               'merged_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
               'n_det': len(src), 'n_matched': int(old.sum()), 'n_new': int((~old).sum()),
               'dra_mas_vs_live': np.nan, 'ddec_mas_vs_live': np.nan, 'n_forced': 0,
               'forced_median_snr': np.nan}
        star = old & np.isin(det['kind'], _STAR_KINDS)
        if star.sum() >= 5:
            c_ra = np.asarray(state['ra'])[src[star]]
            c_dec = np.asarray(state['dec'])[src[star]]
            off = _median_offsets(det['ra'][star], det['dec'][star], c_ra, c_dec,
                                  np.zeros(star.sum(), int), 1, np.ones(star.sum(), bool))[0]
            row['dra_mas_vs_live'], row['ddec_mas_vs_live'] = round(off[0], 1), round(off[1], 1)

        n_new = int(src.max()) + 1 - n_old if len(src) and src.max() >= n_old else 0
        if n_new:
            new_xyz = np.zeros((n_new, 3))
            first = src[~old] - n_old
            new_xyz[first] = xyz[~old]
            nra, ndec = _radec(new_xyz)
            names = _new_names(nra, ndec, set(np.asarray(state['roman_source_id'])), id_prefix)
            add = Table({c: np.zeros(n_new, state[c].dtype) for c in state.colnames
                         if c not in ('roman_source_id', 'first_exposure')})
            add['roman_source_id'] = names
            add['first_exposure'] = np.full(n_new, exp.label)
            state['roman_source_id'] = state['roman_source_id'].astype('U40')
            state['first_exposure'] = state['first_exposure'].astype('U40')
            state = vstack([state, add[state.colnames]], metadata_conflicts='silent') \
                if n_old else add[state.colnames]
        n = len(state)
        for k, c in enumerate(('sx', 'sy', 'sz')):
            state[c] += np.bincount(src, xyz[:, k], minlength=n)
        state['n_det'] += np.bincount(src, minlength=n).astype(np.int32)
        for k, kind in enumerate(KINDS):
            state[f'n_{kind}'] += np.bincount(src, det['kind'] == k, minlength=n).astype(np.int32)
        if n:
            state['ra'], state['dec'] = _radec(np.column_stack([state['sx'], state['sy'],
                                                                state['sz']]))
        _add_sums(state, exp.filter, src, det['flux'], det['flux_err'], det['usable'])

        forced = _forced_detections(exp, {s: i for i, s in
                                          enumerate(np.asarray(state['roman_source_id']))},
                                    quiet=quiet)
        if forced is not None:
            fsrc, fflux, ferr, fuse = forced
            _add_sums(state, f'{exp.filter}_forced', fsrc, fflux, ferr, fuse)
            row['n_forced'] = int(fuse.sum())
            if fuse.any():
                row['forced_median_snr'] = round(float(np.median(fflux[fuse] / ferr[fuse])), 2)

        os.makedirs(live_dir, exist_ok=True)
        tmp = paths['state'] + '.tmp.fits'
        state.write(tmp, overwrite=True)
        os.replace(tmp, paths['state'])
        exps = vstack([exps, Table(rows=[row])], metadata_conflicts='silent') \
            if exps is not None else Table(rows=[row])
        exps.write(paths['exposures'], format='ascii.csv', overwrite=True)
        if write_csv:
            write_live_csv(state, paths['catalog'])
    if not quiet:
        _log(f'live: {exp.label}: {row["n_det"]} detections, {row["n_matched"]} matched, '
             f'{row["n_new"]} new, {row["n_forced"]} forced -> {n} sources '
             f'({time.time() - t0:.1f}s)')
        off = np.hypot(row['dra_mas_vs_live'], row['ddec_mas_vs_live'])
        if np.isfinite(off) and off > 0.5 * match_radius * 1000.0:
            _log(f'WARNING live: {exp.label} sits {off:.0f} mas off the live catalog (> half '
                 f'the {match_radius}" match radius); its WCS may be wrong')
    return row


def live_catalog_table(state):
    """The readable catalog: means and errors from the running sums."""
    from astropy.table import Table
    cat = Table()
    for c in ('roman_source_id', 'ra', 'dec', 'n_det'):
        cat[c] = state[c]
    n_det = np.maximum(np.asarray(state['n_det']), 1)
    star_frac = sum(np.asarray(state[f'n_{KINDS[k]}']) for k in _STAR_KINDS) / n_det
    cat['class'] = np.where(star_frac > 0.5, 'star',
                            np.where(star_frac < 0.5, 'galaxy', 'ambiguous'))
    cat['star_frac'] = star_frac
    for kind in KINDS:
        cat[f'n_{kind}'] = state[f'n_{kind}']
    cat['first_exposure'] = state['first_exposure']
    for c in state.colnames:
        if not c.endswith('_sw'):
            continue
        pre = c[:-3]
        sw, swf, swf2 = (np.asarray(state[f'{pre}_{k}'], float) for k in ('sw', 'swf', 'swf2'))
        nobs = np.asarray(state[f'{pre}_nobs'])
        with np.errstate(invalid='ignore', divide='ignore'):
            flux = np.where(sw > 0, swf / sw, np.nan)
            err = np.where(sw > 0, 1.0 / np.sqrt(sw), np.nan)
            chi2nu = np.where(nobs > 1, np.maximum(swf2 - swf * flux, 0.0)
                              / np.maximum(nobs - 1, 1), np.nan)
        mag, mag_err = _mag(flux, err)
        cat[f'{pre}_flux'] = flux
        cat[f'{pre}_flux_err'] = err
        cat[f'{pre}_mag'] = mag
        cat[f'{pre}_mag_err'] = mag_err
        cat[f'{pre}_nobs'] = nobs
        cat[f'{pre}_chi2nu'] = chi2nu
        cat[f'{pre}_flux'].unit = cat[f'{pre}_flux_err'].unit = 'uJy'
    return cat


def write_live_csv(state, path):
    tmp = path + '.tmp'
    live_catalog_table(state).write(tmp, format='ascii.csv', overwrite=True)
    os.replace(tmp, path)


def load_seeds(path):
    """(ra, dec, roman_source_id) arrays from a live state FITS or any catalog
    CSV/FITS/parquet with ra, dec and roman_source_id (e.g. roman-catalog's)."""
    from astropy.table import Table
    if path.endswith('.csv'):
        t = _read_csv(path, ['ra', 'dec', 'roman_source_id'])
    else:
        t = Table.read(path)
    ra = np.asarray(t['ra'], float)
    dec = np.asarray(t['dec'], float)
    ids = np.asarray(t['roman_source_id']).astype(str)
    ok = np.isfinite(ra) & np.isfinite(dec)
    return ra[ok], dec[ok], ids[ok]


def write_table(tbl, path, fmt, quiet=False):
    if fmt == 'fits':
        if len(tbl.colnames) > 999:
            raise SystemExit(f'[roman_catalog] {len(tbl.colnames)} columns exceed the FITS '
                             f'limit of 999; use --format csv or parquet')
        tbl.write(path, overwrite=True)
    elif fmt == 'parquet':
        tbl.write(path, format='parquet', overwrite=True)
    else:
        tbl.write(path, format='ascii.csv', overwrite=True)
    if not quiet:
        _log(f'{len(tbl)} rows x {len(tbl.colnames)} columns -> {path}')


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def build_parser():
    ap = argparse.ArgumentParser(
        prog='roman-catalog',
        description='Cross-match the per-exposure roman-phot catalogs of a program into '
                    'one source catalog with a Roman source ID, per-exposure and '
                    'per-filter fluxes (uJy), and Gaia DR3 names.',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument('paths', nargs='+', metavar='PATH',
                    help='roman-phot program folder(s) ({output_root}/{program}), their '
                         'exposures/ folder, or individual exposure folders')
    ap.add_argument('--list', action='store_true',
                    help='List the exposures that would be merged and exit')
    ap.add_argument('--live', metavar='DIR', default=None,
                    help='Add the selected exposures, one at a time in time order, to the '
                         'live catalog in DIR (as roman-phot --live-catalog does after each '
                         'exposure); exposures already in it are skipped. Writes '
                         '{prefix}_live_catalog.csv, _live_exposures.csv and _live_state.fits '
                         '(the seed list for roman-phot --seed-catalog)')
    sel = ap.add_argument_group('exposure selection (visit_id fields; N, N-M, N,M,...)')
    sel.add_argument('--filter', default=None, help='Filters to keep, e.g. F158,F106')
    sel.add_argument('--after', default=None, metavar='ISO_DATE',
                     help='Keep only exposures with exp_start >= this ISO date/time '
                          '(e.g. 2026-09-27)')
    for flag, dest in (('--execution-plan', 'execution_plan'), ('--pass', 'pass_'),
                       ('--segment', 'segment'), ('--observation', 'observation'),
                       ('--visit', 'visit')):
        sel.add_argument(flag, dest=dest, default=None, metavar='SPEC')
    m = ap.add_argument_group('matching')
    m.add_argument('--match-radius', type=float, default=0.25, metavar='ARCSEC',
                   help='Detections closer than this are the same source (WFI pixel = 0.11")')
    m.add_argument('--max-sources', type=int, default=10000, metavar='N',
                   help='Keep only the N brightest sources (by peak per-filter flux); '
                        'caps memory when the per-exposure flux columns are allocated. '
                        '0 = no limit.')
    m.add_argument('--no-gaia', dest='gaia', action='store_false', help='Skip the Gaia DR3 match')
    m.add_argument('--gaia-radius', type=float, default=0.3, metavar='ARCSEC')
    m.add_argument('--gaia-radius-bright', type=float, default=1.0, metavar='ARCSEC',
                   help='Gaia radius for sources with a bright-star (saturated) detection')
    m.add_argument('--gaia-g-limit', type=float, default=21.0, metavar='MAG')
    m.add_argument('--gaia-cache-dir', default=None, metavar='DIR',
                   help='Cache for the Gaia cone queries (default: OUT_DIR/gaia_cache)')
    o = ap.add_argument_group('output')
    o.add_argument('--out-dir', default=None,
                   help='Output folder (default: PATH/catalog for a program folder, else .)')
    o.add_argument('--name', default=None, help='File prefix (default: the 5-digit program)')
    o.add_argument('--format', choices=['csv', 'fits', 'parquet'], default='csv')
    o.add_argument('--id-prefix', default='ROMAN',
                   help='Prefix of roman_source_id, e.g. "ROMAN J035012.34-491512.3"')
    o.add_argument('--no-detections', action='store_true',
                   help="Don't write the per-detection table")
    ap.add_argument('--quiet', action='store_true')
    return ap


def main(argv=None):
    from roman_mast import parse_int_spec
    args = build_parser().parse_args(argv)
    spec = {k: (set(parse_int_spec(getattr(args, k))) if getattr(args, k) else None)
            for k in ('execution_plan', 'pass_', 'segment', 'observation', 'visit')}
    filters = [f.strip() for f in args.filter.split(',')] if args.filter else None
    exps = find_exposures(args.paths, filters=filters, after=args.after, **spec)
    if not exps:
        _log('no roman-phot exposure folders with catalogs found')
        return 1

    if args.list:
        print(f'{"#":>3}  {"exp_label":<30} {"filter":<6} {"exp_start":<20} catalogs')
        for i, e in enumerate(exps, 1):
            have = [c[1] for c in _CATALOGS
                    if os.path.exists(os.path.join(e.path, f'{e.label}_{c[0]}.csv'))]
            print(f'{i:>3}  {e.label:<30} {e.filter.upper():<6} {(e.start or "?")[:19]:<20} '
                  f'{",".join(have)}')
        return 0

    programs = sorted({e.visit_id[:5] for e in exps})
    name = args.name or (programs[0] if len(programs) == 1 else 'multi')
    if args.live:
        exps.sort(key=lambda e: (e.start or '', e.label))
        for e in exps:
            update_live_catalog(args.live, e, prefix=name, match_radius=args.match_radius,
                                id_prefix=args.id_prefix, write_csv=(e is exps[-1]),
                                quiet=args.quiet)
        paths = live_paths(args.live, name)
        if os.path.exists(paths['state']) and not os.path.exists(paths['catalog']):
            from astropy.table import Table
            write_live_csv(Table.read(paths['state']), paths['catalog'])
        if not args.quiet:
            _log(f'live catalog -> {paths["catalog"]}')
        return 0
    out_dir = args.out_dir
    if out_dir is None:
        p = args.paths[0]
        out_dir = (os.path.join(p, 'catalog') if len(args.paths) == 1
                   and os.path.isdir(os.path.join(p, 'exposures')) else '.')
    os.makedirs(out_dir, exist_ok=True)

    det = load_detections(exps, quiet=args.quiet)
    if len(det['ra']) == 0:
        _log('no detections with sky positions')
        return 1
    cat, dets, ex = build_catalog(
        exps, det, match_radius=args.match_radius, gaia=args.gaia,
        gaia_radius=args.gaia_radius, gaia_radius_bright=args.gaia_radius_bright,
        gaia_g_limit=args.gaia_g_limit,
        gaia_cache_dir=args.gaia_cache_dir or os.path.join(out_dir, 'gaia_cache'),
        id_prefix=args.id_prefix,
        max_sources=(args.max_sources if args.max_sources and args.max_sources > 0 else None),
        quiet=args.quiet)

    write_table(cat, os.path.join(out_dir, f'{name}_catalog.{args.format}'), args.format,
                args.quiet)
    if not args.no_detections:
        write_table(dets, os.path.join(out_dir, f'{name}_detections.{args.format}'),
                    args.format, args.quiet)
    ex.write(os.path.join(out_dir, f'{name}_exposures.csv'), format='ascii.csv', overwrite=True)
    if not args.quiet:
        n = len(cat)
        _log(f'{n} sources: {int((cat["class"] == "star").sum())} star, '
             f'{int((cat["class"] == "galaxy").sum())} galaxy, '
             f'{int((cat["n_det"] > 1).sum())} seen more than once, '
             f'{int((~cat["gaia_source_id"].mask).sum())} with a Gaia name')
    return 0


if __name__ == '__main__':
    sys.exit(main())
