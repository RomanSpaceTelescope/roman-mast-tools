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
    {filter}_{aper|psf|aper_dumo|psf_dumo}_flux, ...         per-filter mean of
        one measurement (with roman-phot's *_dumo columns, see below)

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
    # Several execution plans / passes at once (union), minus one visit:
    roman-catalog /data/phot/01043 --select EP3 --select "EP4 P1" --exclude "EP4 O1"
    # A new pass went through roman-phot: add only its exposures (same selection):
    roman-catalog /data/phot/01043 --update

    # Outputs (prefix = 5-digit program, or --name):
    #   {prefix}_catalog.csv      one row per source (wide)
    #   {prefix}_detections.csv   one row per detection, with its roman_source_id
    #   {prefix}_exposures.csv    per exposure: counts and astrometric offsets
    #                             vs the merged positions and vs Gaia (WCS check)
    #   {prefix}_catalog_state.json   selection, settings, input file sizes/times
    #                             (what --update starts from)

Only merge exposures whose WCS is good: offsets larger than the match
radius split one source into several. The exposures table shows this.

--update adds to an existing catalog instead of rebuilding it. The old
detections come from {prefix}_detections.*; only exposures that are new, or
whose roman-phot files changed since (size/mtime, kept per exposure in
{prefix}_catalog_state.json with the selection and settings), are read and
matched against the sources already there, which keep their
roman_source_id. Exposures no longer selected are removed. Everything per
source (class, means, Gaia) is then recomputed as in a rebuild.

When roman-phot also measured data + dumo (the uniform-weight ramp fit; its
*_dumo columns), the catalog and the detections table carry four stellar
fluxes side by side: aperture and ePSF on the L2 data, aperture and ePSF on
data + dumo (`PHOT_VARIANTS`). `{filter}_flux` stays the usual mix (ePSF for
stars, Kron for galaxies).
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

import roman_cmdlog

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
# Stellar flux measurements carried separately when roman-phot measured
# data + dumo: aperture / ePSF on the L2 data, the same on data + dumo.
PHOT_VARIANTS = ('aper', 'psf', 'aper_dumo', 'psf_dumo')
_VARIANT_COLS = ('flux_aper', 'flux_aper_err', 'flux_aper_dumo', 'flux_aper_dumo_err',
                 'flux_psf_dumo', 'flux_psf_dumo_err')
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
    pa_v3: float = np.nan                       # roman-phot metadata (deg)
    v1_ra: float = np.nan                       # pointing (V1), deg
    v1_dec: float = np.nan
    zp: dict = field(default_factory=dict)      # sca -> zp_ab
    psf_scale: dict = field(default_factory=dict)   # sca -> psf_flux_scale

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


_SPEC_FIELDS = (('EP', 'execution_plan'), ('P', 'pass'), ('S', 'segment'),
                ('O', 'observation'), ('V', 'visit'))
_SPEC_TOKEN_RE = re.compile(r'^(EP|P|S|O|V)(\d[\d,\-]*)$', re.I)
_FILTER_TOKEN_RE = re.compile(r'^(F\d{3}|GRISM|PRISM|DARK)$', re.I)


def parse_visit_spec(spec):
    """One visit spec -> dict of what it pins (all must hold).

    Tokens separated by spaces: EP<N> (execution plan), P<N> (pass), S<N>
    (segment), O<N> (observation), V<N> (visit), each N, N-M or N,M,...;
    filter names (F062 or F062,F158); a 19-digit visit_id; an exp_label.
    E.g. 'EP3', 'EP4 P1', 'EP4 O1', 'EP3 P2-4 F158', '0104304001001001001'.
    """
    from roman_mast import parse_int_spec
    out = {}
    for tok in str(spec).split():
        if _LABEL_RE.match(tok.lower()):
            out.setdefault('exp_label', set()).add(tok.lower())
        elif re.match(r'^\d{19}$', tok):
            out.setdefault('visit_id', set()).add(tok)
        elif all(_FILTER_TOKEN_RE.match(f) for f in tok.split(',')):
            out.setdefault('filter', set()).update(f.lower() for f in tok.split(','))
        else:
            m = _SPEC_TOKEN_RE.match(tok)
            if not m:
                raise ValueError(f'bad visit spec token {tok!r} in {spec!r}: use EP<N>, P<N>, '
                                 f'S<N>, O<N>, V<N> (N, N-M, N,M), a filter, a visit_id or an '
                                 f'exp_label')
            field = dict(_SPEC_FIELDS)[m[1].upper()]
            vals = set(parse_int_spec(m[2]))
            out[field] = out[field] & vals if field in out else vals
    if not out:
        raise ValueError(f'empty visit spec {spec!r}')
    return out


def visit_spec_match(spec, label):
    """Does the exposure `label` ({visit_id}_{exposure}_{filter}) match a
    parse_visit_spec() dict?"""
    from roman_mast import parse_visit_id
    m = _LABEL_RE.match(label)
    vid = parse_visit_id(m['visit_id'])
    for k, want in spec.items():
        have = {'exp_label': label, 'visit_id': m['visit_id'],
                'filter': m['filter']}.get(k, vid.get(k))
        if have not in want:
            return False
    return True


def split_specs(values):
    """--select / --exclude values (repeatable, ';' also separates) -> spec dicts."""
    return [parse_visit_spec(s) for v in (values or []) for s in v.split(';') if s.strip()]


def find_exposures(paths, *, filters=None, execution_plan=None, pass_=None, segment=None,
                   observation=None, visit=None, after=None, select=None, exclude=None):
    """ExposureCatalogs for every roman-phot exposure folder that matches the filters.

    `select`: list of parse_visit_spec() dicts; an exposure must match at least
    one (union, e.g. all of EP3 plus pass 1 of EP4). `exclude`: the same; an
    exposure matching any is left out. Both on top of the single-field filters.
    """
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
        if select and not any(visit_spec_match(sp, label) for sp in select):
            continue
        if exclude and any(visit_spec_match(sp, label) for sp in exclude):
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
        s = _read_csv(summary, ['sca', 'zp_ab', 'psf_flux_scale'])
        if 'zp_ab' in s.colnames:
            e.zp = {int(a): float(b) for a, b in zip(s['sca'], s['zp_ab'])}
        if 'psf_flux_scale' in s.colnames:
            e.psf_scale = {int(a): float(np.ma.filled(b, np.nan))
                           for a, b in zip(s['sca'], s['psf_flux_scale'])}
        meta = os.path.join(d, f'{label}_metadata.csv')
        if os.path.exists(meta):
            t = _read_csv(meta, ['exp_start', 'pa_v3_deg', 'ra_deg', 'dec_deg'])
            if len(t) and 'exp_start' in t.colnames and not np.ma.is_masked(t['exp_start'][0]):
                e.start = str(t['exp_start'][0])
            for col, attr in (('pa_v3_deg', 'pa_v3'), ('ra_deg', 'v1_ra'), ('dec_deg', 'v1_dec')):
                if len(t) and col in t.colnames and not np.ma.is_masked(t[col][0]):
                    try:
                        setattr(e, attr, float(t[col][0]))
                    except (TypeError, ValueError):
                        pass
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

    If any catalog has roman-phot's data + dumo columns, every detection also
    gets flux_{v} / flux_{v}_err for v in PHOT_VARIANTS (NaN where the
    measurement doesn't exist, e.g. galaxies) and usable_{v}.
    """
    cols = {k: [] for k in ('exp', 'kind', 'sca', 'id', 'x', 'y', 'ra', 'dec',
                            'flux', 'flux_err', 'method')}
    var = {k: [] for v in PHOT_VARIANTS for k in (f'flux_{v}', f'flux_{v}_err')}
    has_dumo = False
    for i, e in enumerate(exps):
        n_exp = 0
        for suffix, kind, fcol, ecol, idcol, xcol, ycol in _CATALOGS:
            path = os.path.join(e.path, f'{e.label}_{suffix}.csv')
            if not os.path.exists(path):
                continue
            t = _read_csv(path, ['ra', 'dec', 'sca', fcol, ecol, idcol, xcol, ycol, 'flux_method',
                                 *_VARIANT_COLS])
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
            has_dumo |= 'flux_aper_dumo' in t.colnames
            for v, (f, fe) in _variant_fluxes(t, kind, _col, e, sca).items():
                var[f'flux_{v}'].append(f * to_ujy)
                var[f'flux_{v}_err'].append(fe * to_ujy)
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
    bright = det['kind'] == KINDS.index('bright_star')
    det['usable'] = (np.isfinite(det['flux']) & np.isfinite(det['flux_err'])
                     & (det['flux_err'] > 0) & ~(bright & (det['method'] != 'psf')))
    if has_dumo:
        for v in PHOT_VARIANTS:
            f, fe = (np.concatenate(var[k]) for k in (f'flux_{v}', f'flux_{v}_err'))
            det[f'flux_{v}'], det[f'flux_{v}_err'] = f, fe
            det[f'usable_{v}'] = (np.isfinite(f) & np.isfinite(fe) & (fe > 0)
                                  & ~(bright & v.startswith('aper')))
    return det


def _variant_fluxes(t, kind, col, e, sca):
    """{variant: (flux, err)} in roman-phot's units for one catalog.

    aper: flux_aper (roman-phot keeps the aperture flux there when the ePSF
    replaced flux_corrected), else flux_corrected on non-ePSF rows. psf:
    flux_corrected on ePSF rows. aper_dumo / psf_dumo: the same on data +
    dumo; flux_psf_dumo is in ePSF units, times the SCA's psf_flux_scale.
    Galaxies (Kron fluxes) get NaN."""
    n = len(t)
    nan = np.full(n, np.nan)
    if kind == 'extended':
        return {v: (nan, nan) for v in PHOT_VARIANTS}
    method = col('flux_method', 'U4', '')
    fc, fce = col('flux_corrected'), col('flux_corrected_err')
    psf = method == 'psf'
    fa, fae = col('flux_aper'), col('flux_aper_err')
    no_aper = ~np.isfinite(fa) & ~psf
    fa, fae = np.where(no_aper, fc, fa), np.where(no_aper, fce, fae)
    scale = np.array([e.psf_scale.get(int(s), np.nan) for s in sca])
    return {'aper': (fa, fae),
            'psf': (np.where(psf, fc, np.nan), np.where(psf, fce, np.nan)),
            'aper_dumo': (col('flux_aper_dumo'), col('flux_aper_dumo_err')),
            'psf_dumo': (col('flux_psf_dumo') * scale, col('flux_psf_dumo_err') * scale)}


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


def match_detections(xyz, exp, radius_arcsec, order=None, src=None):
    """Source index for every detection.

    Exposures are added one at a time (deepest first unless `order` is given)
    against the running mean positions of the sources found so far. A source
    takes at most one detection per exposure, the closest; the others and
    anything farther than `radius_arcsec` start new sources.

    `src`: source indices already known (0..n-1, -1 = not matched yet), e.g. an
    existing catalog's detections (roman-catalog --update). They stay as they
    are and seed the running means; only the unmatched detections are added,
    exposure by exposure, and new sources are numbered from n.
    """
    from scipy.spatial import cKDTree
    src = (np.full(len(xyz), -1, np.int64) if src is None
           else np.array(src, np.int64, copy=True))
    known = src >= 0
    sums = np.zeros((int(src[known].max()) + 1 if known.any() else 0, 3))
    np.add.at(sums, src[known], xyz[known])
    r = _chord(radius_arcsec)
    if order is None:
        order = np.argsort(-np.bincount(exp[~known], minlength=int(exp.max()) + 1
                                        if len(exp) else 0), kind='stable')
    for e in order:
        idx = np.flatnonzero((exp == e) & ~known)
        if len(idx) == 0:
            continue
        if len(sums):
            centers = sums / np.linalg.norm(sums, axis=1)[:, None]
            d, j = cKDTree(centers).query(xyz[idx], k=1, distance_upper_bound=r)
            hit = np.isfinite(d)
            srt = np.argsort(d[hit], kind='stable')
            cand, cj = idx[hit][srt], j[hit][srt]
            _, first = np.unique(cj, return_index=True)
            src[cand[first]] = cj[first]
        new = idx[src[idx] < 0]
        src[new] = np.arange(len(sums), len(sums) + len(new))
        sums = np.vstack([sums, np.zeros((len(new), 3))])
        sums[src[idx]] += xyz[idx]      # one detection per source per exposure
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


def _new_names(ra, dec, prefix, taken):
    """iau_names() for sources added to an existing catalog: a name already
    taken by an old source gets the next free a/b/c... suffix."""
    names = iau_names(ra, dec, prefix).astype(object)
    taken = set(taken)
    clash = [i for i, n in enumerate(names) if n in taken]
    taken.update(names)
    for i in clash:
        k = 0
        while (f'{names[i]}{chr(ord("a") + k % 26)}{k // 26 or ""}') in taken:
            k += 1
        names[i] = f'{names[i]}{chr(ord("a") + k % 26)}{k // 26 or ""}'
        taken.add(names[i])
    return names


def _cap_sources(peak, is_old, max_sources, limit):
    """Sources that --max-sources keeps: (sorted indices, or None = all; the
    peak-flux limit to store with the catalog).

    A fresh build (`is_old` None) keeps the `max_sources` brightest by peak
    per-filter flux; the limit is then the brightest peak it dropped. An
    update keeps every source already in the catalog (`is_old`: their IDs and
    histories are what an update preserves) and a new one if it is brighter
    than the stored limit, as a rebuild would ('faintest_old': the faintest
    old source's peak, for catalogs built before the limit was stored); with
    no limit yet, the brightest new ones fill what is left of `max_sources`.
    """
    if is_old is None:
        if not max_sources or len(peak) <= max_sources:
            return None, limit
        order = np.argsort(-peak, kind='stable')
        return np.sort(order[:max_sources]), float(peak[order[max_sources]])
    new = np.flatnonzero(~is_old)
    if limit == 'faintest_old':
        limit = float(peak[is_old].min()) if is_old.any() else None
    if limit is not None:
        keep_new = new[peak[new] > limit]
    elif max_sources and len(peak) > max_sources:
        order = new[np.argsort(-peak[new], kind='stable')]
        budget = max(max_sources - int(is_old.sum()), 0)
        keep_new, limit = order[:budget], float(peak[order[budget]])
    else:
        return None, limit
    if len(keep_new) == len(new):
        return None, limit
    return np.sort(np.concatenate([np.flatnonzero(is_old), keep_new])), limit


# ---------------------------------------------------------------------------
# Gaia
# ---------------------------------------------------------------------------

def gaia_for_positions(ra, dec, *, g_limit=21.0, cell_deg=0.3, cache_dir=None, epoch=None,
                       quiet=False, query=None):
    """Gaia DR3 sources covering the given positions, moved to `epoch` (ISO time).

    The sky is cut into ~cell_deg cells and one cone per occupied cell is
    queried (and cached as ECSV), so a large dithered footprint never needs
    one huge query. `query(ra, dec, radius_deg, g_limit=)` does one cone
    (default roman_phot.query_gaia_region, MAST). Returns (table, ra, dec) or None.
    """
    from astropy.coordinates import SkyCoord
    from astropy.table import Table, unique, vstack
    from astropy.time import Time
    import astropy.units as u
    if query is None:
        from roman_phot import query_gaia_region as query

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
            t = query(rc, dc, radius, g_limit=g_limit)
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

def _ivar_mean(src, n_src, m, flux, flux_err):
    """Per-source inverse-variance mean of the detections in `m`:
    (flux, err, nobs, chi2 per degree of freedom)."""
    w = np.where(m, 1.0 / np.where(m, flux_err, 1.0) ** 2, 0.0)
    sw = np.bincount(src, w, minlength=n_src)
    swf = np.bincount(src, w * np.where(m, flux, 0.0), minlength=n_src)
    nobs = np.bincount(src, m.astype(float), minlength=n_src).astype(int)
    with np.errstate(invalid='ignore', divide='ignore'):
        mean = np.where(sw > 0, swf / sw, np.nan)
        err = np.where(sw > 0, 1.0 / np.sqrt(sw), np.nan)
        chi2 = np.bincount(src, np.where(m, w * (flux - mean[src]) ** 2, 0.0),
                           minlength=n_src)
        chi2nu = np.where(nobs > 1, chi2 / np.maximum(nobs - 1, 1), np.nan)
    return mean, err, nobs, chi2nu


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
                  id_prefix='ROMAN', max_sources=None, prior_src=None, prior_names=None,
                  peak_flux_limit=None, state=None, quiet=False):
    """Cross-match the detections; return (catalog, detections, exposures) Tables.

    Updating an existing catalog (roman-catalog --update): `prior_src` is the
    source index of each detection already in it (-1 for the new ones) and
    `prior_names` those sources' roman_source_id, which they keep. New sources
    get new names; `max_sources` / `peak_flux_limit` never drop an old source
    (see _cap_sources). `state`, a dict, receives the peak_flux_limit to store.
    """
    from astropy.table import MaskedColumn, Table

    t0 = time.time()
    xyz = _unit(det['ra'], det['dec'])
    src = match_detections(xyz, det['exp'], match_radius, src=prior_src)
    n_src = int(src.max()) + 1 if len(src) else 0
    n_old = len(prior_names) if prior_names is not None else 0
    sums = np.zeros((n_src, 3))
    np.add.at(sums, src, xyz)
    s_ra, s_dec = _radec(sums)
    s_xyz = _unit(s_ra, s_dec)
    sep = _arcsec(np.linalg.norm(xyz - s_xyz[src], axis=1))
    if not quiet:
        _log(f'matched {len(src)} detections from {len(exps)} exposures into {n_src} sources '
             f'(r={match_radius}") in {time.time() - t0:.1f}s'
             + (f'; {n_src - n_old} of them new' if prior_names is not None else ''))
    if prior_names is not None:
        names = np.empty(n_src, object)
        names[:n_old] = prior_names
        names[n_old:] = _new_names(s_ra[n_old:], s_dec[n_old:], id_prefix, set(prior_names))

    # Sort sources by Dec then RA so the catalog reads spatially.
    order = np.lexsort((s_ra, s_dec))
    rank = np.empty(n_src, np.int64)
    rank[order] = np.arange(n_src)
    src = rank[src]
    s_ra, s_dec, s_xyz = s_ra[order], s_dec[order], s_xyz[order]
    is_old = (order < n_old)

    n_det = np.bincount(src, minlength=n_src)
    kind_n = np.bincount(src * len(KINDS) + det['kind'],
                         minlength=n_src * len(KINDS)).reshape(n_src, len(KINDS))
    star_frac = kind_n[:, list(_STAR_KINDS)].sum(1) / np.maximum(n_det, 1)
    cls = np.where(star_frac > 0.5, 'star', np.where(star_frac < 0.5, 'galaxy', 'ambiguous'))
    with np.errstate(invalid='ignore'):
        pos_rms = np.sqrt(np.bincount(src, sep ** 2, minlength=n_src) / np.maximum(n_det - 1, 1))
    pos_rms[n_det < 2] = np.nan

    names = (iau_names(s_ra, s_dec, id_prefix) if prior_names is None
             else names[order].astype(str))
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
    variants = [v for v in PHOT_VARIANTS if f'flux_{v}' in det]
    for f in dict.fromkeys(exp_filter):
        flux, err, nobs, chi2nu = _ivar_mean(src, n_src, use & (det_filter == f),
                                             det['flux'], det['flux_err'])
        mag, mag_err = _mag(flux, err)
        cat[f'{f}_flux'] = flux
        cat[f'{f}_flux_err'] = err
        cat[f'{f}_mag'] = mag
        cat[f'{f}_mag_err'] = mag_err
        cat[f'{f}_nobs'] = nobs
        cat[f'{f}_chi2nu'] = chi2nu
        cat['n_filters'] += nobs > 0
    # The four stellar measurements (data / data + dumo, aperture / ePSF).
    for f in dict.fromkeys(exp_filter):
        for v in variants:
            flux, err, nobs, chi2nu = _ivar_mean(
                src, n_src, det[f'usable_{v}'] & (det_filter == f),
                det[f'flux_{v}'], det[f'flux_{v}_err'])
            mag, mag_err = _mag(flux, err)
            cat[f'{f}_{v}_flux'] = flux
            cat[f'{f}_{v}_flux_err'] = err
            cat[f'{f}_{v}_mag'] = mag
            cat[f'{f}_{v}_mag_err'] = mag_err
            cat[f'{f}_{v}_nobs'] = nobs
            cat[f'{f}_{v}_chi2nu'] = chi2nu

    # Cap catalog size: keep the brightest N sources (by peak per-filter flux).
    # This dominates memory when the per-exposure flux columns are allocated.
    peak = np.full(n_src, -np.inf)
    for f in dict.fromkeys(exp_filter):
        fv = np.asarray(cat[f'{f}_flux'], float)
        peak = np.maximum(peak, np.where(np.isfinite(fv), fv, -np.inf))
    keep_src, peak_flux_limit = _cap_sources(peak, is_old if prior_names is not None else None,
                                             max_sources, peak_flux_limit)
    if state is not None:
        state['peak_flux_limit'] = peak_flux_limit
    if keep_src is not None:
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
            _log(f'kept {n_src} sources (--max-sources; brightest dropped peak flux '
                 f'{peak_flux_limit:.4g} uJy)' if prior_names is None else
                 f'kept {n_src} sources: every source already in the catalog and the new ones '
                 f'brighter than {peak_flux_limit:.4g} uJy (--max-sources)')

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
    for v in variants:
        dets[f'flux_{v}'] = det[f'flux_{v}']
        dets[f'flux_{v}_err'] = det[f'flux_{v}_err']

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
    ex['pa_v3_deg'] = [e.pa_v3 for e in exps]
    ex['v1_ra_deg'] = [e.v1_ra for e in exps]
    ex['v1_dec_deg'] = [e.v1_dec for e in exps]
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


def write_table(tbl, path, fmt, quiet=False):
    if fmt == 'fits':
        if len(tbl.colnames) > 999:
            raise SystemExit(f'[roman_catalog] {len(tbl.colnames)} columns exceed the FITS '
                             f'limit of 999; use --format csv or parquet')
        tbl.write(path, overwrite=True)
    elif fmt == 'parquet':
        tbl.write(path, format='parquet', overwrite=True)
    else:
        _write_csv_chunked(tbl, path)
    if not quiet:
        _log(f'{len(tbl)} rows x {len(tbl.colnames)} columns -> {path}')


CSV_CHUNK_ROWS = 200_000


def _write_csv_chunked(tbl, path, chunk=None):
    """astropy's ascii.csv, CSV_CHUNK_ROWS rows at a time: the writer turns every
    cell of the table into a Python string at once (1008 LMC, 672k sources x 60
    columns: > 2 GB). Same bytes as one write: the comment lines and header come
    from the first chunk, later chunks keep only their data lines."""
    import io
    chunk = chunk or CSV_CHUNK_ROWS
    if len(tbl) <= chunk:
        tbl.write(path, format='ascii.csv', overwrite=True)
        return
    tmp = f'{path}.tmp-{os.getpid()}'
    with open(tmp, 'w', newline='') as f:
        for i in range(0, len(tbl), chunk):
            buf = io.StringIO(newline='')
            tbl[i:i + chunk].write(buf, format='ascii.csv')
            text = buf.getvalue()
            if i:
                lines = text.splitlines(keepends=True)
                k = 0
                while k < len(lines) and lines[k].startswith('#'):
                    k += 1
                text = ''.join(lines[k + 1:])
            f.write(text)
    os.replace(tmp, path)


# ---------------------------------------------------------------------------
# Updating an existing catalog (--update)
# ---------------------------------------------------------------------------

STATE_VERSION = 1
# Exposure selection options, stored with the catalog so --update can reuse them.
SELECTION_ARGS = ('filter', 'after', 'execution_plan', 'pass_', 'segment', 'observation',
                  'visit', 'select', 'exclude')
# Options that must not change between a catalog and its updates (None = default).
FIXED_ARGS = (('match_radius', 0.25), ('id_prefix', 'ROMAN'), ('max_sources', 10000),
              ('format', 'csv'))
_FORMATS = ('csv', 'parquet', 'fits')


def state_path(out_dir, name):
    return os.path.join(out_dir, f'{name}_catalog_state.json')


def exposure_fingerprint(e):
    """[file, size, mtime_ns] of the roman-phot files a catalog reads for one
    exposure (summary for the zeropoints, the three catalogs): re-running
    roman-phot, or roman-phot-rezp, changes them."""
    out = []
    for suffix in ('summary', *(c[0] for c in _CATALOGS)):
        try:
            st = os.stat(os.path.join(e.path, f'{e.label}_{suffix}.csv'))
        except OSError:
            continue
        out.append([suffix, st.st_size, st.st_mtime_ns])
    return out


def read_state(out_dir, name):
    p = state_path(out_dir, name)
    if not os.path.exists(p):
        return None
    import json
    with open(p) as f:
        return json.load(f)


def write_state(out_dir, name, state):
    import json
    p = state_path(out_dir, name)
    tmp = f'{p}.tmp'
    with open(tmp, 'w') as f:
        json.dump(state, f, indent=1)
    os.replace(tmp, p)


def update_name(out_dir):
    """Prefix of the one catalog in out_dir (its state file, else its
    detections table), or None."""
    for pattern, cut in (('*_catalog_state.json', '_catalog_state.json'),
                         ('*_detections.*', '_detections.')):
        hits = sorted({os.path.basename(h).split(cut)[0]
                       for h in glob.glob(os.path.join(out_dir, pattern))})
        if len(hits) == 1:
            return hits[0]
        if len(hits) > 1:
            raise SystemExit(f'[roman_catalog] several catalogs in {out_dir} '
                             f'({", ".join(hits)}): pick one with --name')
    return None


def previous_catalog(out_dir, name, fmt=None):
    """The catalog an --update adds to: ({column: array} detections, exposure labels) or
    None when there is no catalog yet."""
    fmts = [fmt] + [f for f in _FORMATS if f != fmt] if fmt else _FORMATS
    det_path = next((p for p in (os.path.join(out_dir, f'{name}_detections.{f}') for f in fmts)
                     if os.path.exists(p)), None)
    exp_path = os.path.join(out_dir, f'{name}_exposures.csv')
    if det_path is None:
        if os.path.exists(os.path.join(out_dir, f'{name}_catalog.{fmt or "csv"}')):
            raise SystemExit(f'[roman_catalog] {name}_catalog has no detections table (built with '
                             f'--no-detections?): --update needs it; rebuild without --update')
        return None
    if not os.path.exists(exp_path):
        raise SystemExit(f'[roman_catalog] {exp_path} is missing: rebuild without --update')
    names = ['roman_source_id', 'exp_label', 'sca', 'kind', 'catalog_id', 'x', 'y', 'ra', 'dec',
             'flux', 'flux_err', 'flux_method',
             *(f'flux_{v}{e}' for v in PHOT_VARIANTS for e in ('', '_err'))]
    t0 = time.time()
    dets = _read_detections(det_path, names)
    labels = [str(x) for x in _read_csv(exp_path, ['exp_label'])['exp_label']]
    _log(f'existing catalog: {len(dets["ra"])} detections from {len(labels)} exposures '
         f'({os.path.basename(det_path)}, read in {time.time() - t0:.1f}s)')
    return dets, labels


def _read_detections(path, names):
    """{column: numpy array} of a detections table. pandas when it is there
    (several times faster on a big CSV; round-trip float parsing, so the
    numbers are the ones written), else astropy."""
    try:
        import pandas as pd
    except ImportError:
        pd = None
    if pd is not None and path.endswith('.csv'):
        text = ('roman_source_id', 'exp_label', 'kind', 'flux_method')
        t = pd.read_csv(path, usecols=lambda c: c in names, float_precision='round_trip',
                        dtype={c: str for c in text})
        return {c: (t[c].fillna('') if c in text else t[c]).to_numpy() for c in t.columns}
    from astropy.table import Table
    t = _read_csv(path, names) if path.endswith('.csv') else Table.read(path)
    return {c: t[c] for c in t.colnames if c in names}


def detections_from_table(dets, exp_index):
    """An existing detections table back as load_detections() arrays, for the
    exposures in `exp_index` (label -> index in the new exposure list; others
    are dropped). Also returns each row's roman_source_id."""
    def _col(name, dtype=float, fill=np.nan):
        c = dets[name]
        c = np.asarray(c.filled(fill) if hasattr(c, 'filled') else c)
        if dtype is not float and c.dtype.kind == 'f':      # pandas ints with a gap
            c = np.where(np.isfinite(c), c, fill)
        return c.astype(dtype)

    lab, inv = np.unique(np.asarray(dets['exp_label']).astype(str), return_inverse=True)
    exp = np.array([exp_index.get(x, -1) for x in lab], np.int32)[inv.ravel()]
    keep = exp >= 0
    kind_of = {k: i for i, k in enumerate(KINDS)}
    det = {'exp': exp[keep],
           'kind': _codes(_col('kind', str, '')[keep], kind_of, np.int8),
           'sca': _col('sca', int, 0)[keep].astype(np.int8),
           'id': _col('catalog_id', np.int64, -1)[keep]}
    for k in ('x', 'y', 'ra', 'dec', 'flux', 'flux_err'):
        det[k] = _col(k)[keep]
    det['method'] = np.asarray(_col('flux_method', str, '')[keep], 'U4')
    bright = det['kind'] == KINDS.index('bright_star')
    det['usable'] = (np.isfinite(det['flux']) & np.isfinite(det['flux_err'])
                     & (det['flux_err'] > 0) & ~(bright & (det['method'] != 'psf')))
    if 'flux_aper' in dets:
        for v in PHOT_VARIANTS:
            f, fe = _col(f'flux_{v}')[keep], _col(f'flux_{v}_err')[keep]
            det[f'flux_{v}'], det[f'flux_{v}_err'] = f, fe
            det[f'usable_{v}'] = (np.isfinite(f) & np.isfinite(fe) & (fe > 0)
                                  & ~(bright & v.startswith('aper')))
    return det, np.asarray(dets['roman_source_id']).astype(str)[keep]


def _codes(values, mapping, dtype):
    u, inv = np.unique(values, return_inverse=True)
    return np.array([mapping[x] for x in u], dtype)[inv.ravel()]


def concat_detections(parts):
    """Stack load_detections()-style dicts; a variant flux one part lacks is NaN there."""
    parts = [p for p in parts if len(p.get('ra', ()))]
    if not parts:
        return {}
    keys = list(dict.fromkeys(k for p in parts for k in p))
    out = {}
    for k in keys:
        cols = []
        for p in parts:
            if k in p:
                cols.append(p[k])
            else:
                n = len(p['ra'])
                cols.append(np.zeros(n, bool) if k.startswith('usable') else np.full(n, np.nan))
        out[k] = np.concatenate(cols)
    return out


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
                    help='List the exposures that would be merged and exit (with --update: '
                         'which are new, changed or dropped)')
    ap.add_argument('--update', action='store_true',
                    help='Add to the existing catalog in OUT_DIR instead of rebuilding it: only '
                         'exposures that are new (or whose roman-phot files changed) are read '
                         'and matched against the sources already there, which keep their '
                         'roman_source_id. Selection options not given = the ones stored with '
                         'the catalog. No catalog yet = a normal build')
    sel = ap.add_argument_group('exposure selection (visit_id fields; N, N-M, N,M,...)')
    sel.add_argument('--filter', default=None, help='Filters to keep, e.g. F158,F106')
    sel.add_argument('--after', default=None, metavar='ISO_DATE',
                     help='Keep only exposures with exp_start >= this ISO date/time '
                          '(e.g. 2026-09-27)')
    for flag, dest in (('--execution-plan', 'execution_plan'), ('--pass', 'pass_'),
                       ('--segment', 'segment'), ('--observation', 'observation'),
                       ('--visit', 'visit')):
        sel.add_argument(flag, dest=dest, default=None, metavar='SPEC')
    sel.add_argument('--select', action='append', default=None, metavar='VISITS',
                     help='Keep exposures matching this visit spec; repeat (or separate with '
                          '";") for a union. Tokens: EP<N> P<N> S<N> O<N> V<N> (N, N-M, N,M), '
                          'filters, a visit_id or an exp_label; all tokens of one spec must '
                          'match. E.g. --select EP3 --select "EP4 P1"')
    sel.add_argument('--exclude', action='append', default=None, metavar='VISITS',
                     help='Leave out exposures matching this visit spec (same syntax, '
                          'repeatable), e.g. --exclude "EP4 O1" (the single F062 exposure '
                          'that opens each EP4 pass)')
    m = ap.add_argument_group('matching')
    m.add_argument('--match-radius', type=float, default=None, metavar='ARCSEC',
                   help='Detections closer than this are the same source (WFI pixel = 0.11"; '
                        'default 0.25)')
    m.add_argument('--max-sources', type=int, default=None, metavar='N',
                   help='Keep only the N brightest sources (by peak per-filter flux); '
                        'caps memory when the per-exposure flux columns are allocated. '
                        '0 = no limit (default 10000)')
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
    o.add_argument('--format', choices=['csv', 'fits', 'parquet'], default=None,
                   help='Table format (default csv)')
    o.add_argument('--id-prefix', default=None,
                   help='Prefix of roman_source_id, e.g. "ROMAN J035012.34-491512.3" '
                        '(default ROMAN)')
    o.add_argument('--no-detections', action='store_true',
                   help="Don't write the per-detection table")
    ap.add_argument('--quiet', action='store_true')
    return ap


def _default_out_dir(paths):
    p = paths[0]
    return (os.path.join(p, 'catalog') if len(paths) == 1
            and os.path.isdir(os.path.join(p, 'exposures')) else '.')


def _resolve_settings(args, state):
    """Fill the options left at None: from the stored catalog state when
    updating (they must not change), else the defaults."""
    for k, default in FIXED_ARGS:
        given, stored = getattr(args, k), (state or {}).get(k)
        if state is not None and given is not None and given != stored:
            raise SystemExit(f'[roman_catalog] --{k.replace("_", "-")} {given} differs from the '
                             f'catalog\'s ({stored}): rebuild without --update to change it')
        setattr(args, k, given if given is not None else
                stored if stored is not None else default)
    if state is not None and args.gaia_cache_dir is None:
        args.gaia_cache_dir = state.get('gaia_cache_dir')
    if state is not None and not any(getattr(args, k) for k in SELECTION_ARGS):
        for k in SELECTION_ARGS:
            setattr(args, k, state.get('selection', {}).get(k))
        if any(getattr(args, k) for k in SELECTION_ARGS):
            _log('selection from the catalog: ' + ' '.join(
                f'--{k.rstrip("_").replace("_", "-")} {v!r}'
                for k in SELECTION_ARGS for v in (lambda x: x if isinstance(x, list) else [x])(
                    getattr(args, k)) if v))


@roman_cmdlog.logged('roman-catalog')
def main(argv=None):
    from roman_mast import parse_int_spec
    args = build_parser().parse_args(argv)
    out_dir = args.out_dir or _default_out_dir(args.paths)
    state = prev = None
    name = args.name
    if args.update:
        if args.no_detections:
            raise SystemExit('[roman_catalog] --update keeps the detections table up to date; '
                             'drop --no-detections')
        name = name or (update_name(out_dir) if os.path.isdir(out_dir) else None)
        if name:
            state = read_state(out_dir, name)
            if state and state.get('in_progress'):
                raise SystemExit(f'[roman_catalog] the last write of {name} in {out_dir} did not '
                                 f'finish: rebuild without --update')
    _resolve_settings(args, state)
    spec = {k: (set(parse_int_spec(getattr(args, k))) if getattr(args, k) else None)
            for k in ('execution_plan', 'pass_', 'segment', 'observation', 'visit')}
    filters = [f.strip() for f in args.filter.split(',')] if args.filter else None
    try:
        select, exclude = split_specs(args.select), split_specs(args.exclude)
    except ValueError as err:
        raise SystemExit(f'[roman_catalog] {err}') from None
    exps = find_exposures(args.paths, filters=filters, after=args.after, select=select,
                          exclude=exclude, **spec)
    if not exps:
        _log('no roman-phot exposure folders with catalogs found')
        return 1
    programs = sorted({e.visit_id[:5] for e in exps})
    name = name or (programs[0] if len(programs) == 1 else 'multi')

    # --update: which exposures the catalog already has (unchanged), which to read.
    fingerprints = {e.label: exposure_fingerprint(e) for e in exps}
    status = {}
    if args.update:
        prev = previous_catalog(out_dir, name, args.format)
        if prev is None:
            _log(f'no catalog {name} in {out_dir} yet: building it')
        else:
            stored = (state or {}).get('exposures', {})
            if state is None:
                _log(f'{name} has no {os.path.basename(state_path(out_dir, name))} (built before '
                     f'--update existed): its exposures are taken as unchanged')
            for e in exps:
                status[e.label] = ('new' if e.label not in prev[1] else
                                   'changed' if state is not None
                                   and stored.get(e.label) != fingerprints[e.label] else 'kept')
            selected = set(status)
            for lab in prev[1]:
                if lab not in selected:
                    status[lab] = 'dropped'
            n = {k: sum(v == k for v in status.values())
                 for k in ('kept', 'new', 'changed', 'dropped')}
            _log(f'update: {n["kept"]} exposures kept, {n["new"]} new, {n["changed"]} changed '
                 f'(roman-phot files differ: re-read), {n["dropped"]} dropped (no longer '
                 f'selected or gone)')
            if n['dropped']:
                _log(f'WARNING {n["dropped"]} exposures of the catalog are left out now and their '
                     f'detections removed; a selection given with --update replaces the stored '
                     f'one, so give all of it to keep them (--list shows which)')

    if args.list:
        from roman_mast import parse_visit_id
        print(f'{"#":>3}  {"exp_label":<30} {"EP":>2} {"P":>3} {"O":>3} {"filter":<6} '
              f'{"exp_start":<20} {"PA_V3":>7}  catalogs' + ('  update' if status else ''))
        for i, e in enumerate(sorted(exps, key=lambda e: (e.start or '', e.label)), 1):
            have = [c[1] for c in _CATALOGS
                    if os.path.exists(os.path.join(e.path, f'{e.label}_{c[0]}.csv'))]
            v = parse_visit_id(e.visit_id)
            print(f'{i:>3}  {e.label:<30} {v["execution_plan"]:>2} {v["pass"]:>3} '
                  f'{v["observation"]:>3} {e.filter.upper():<6} {(e.start or "?")[:19]:<20} '
                  f'{e.pa_v3:>7.2f}  {",".join(have)}'
                  + (f'  {status[e.label]}' if status else ''))
        for lab in sorted(k for k, v in status.items() if v == 'dropped'):
            print(f'  -  {lab:<30} dropped from the catalog')
        from roman_trend import roll_offsets
        pas = np.array([e.pa_v3 for e in exps])
        # PA_V3 minus meridian convergence: large dithers (1008) move PA_V3
        # by up to ~1 deg without a roll change.
        rolls = roll_offsets(pas, [e.v1_ra for e in exps], [e.v1_dec for e in exps])
        if np.isfinite(rolls).any() and np.nanmax(rolls) - np.nanmin(rolls) > 0.1:
            _log(f'these exposures span PA_V3 {np.nanmin(pas):.2f}-{np.nanmax(pas):.2f} deg '
                 f'(roll range {np.nanmax(rolls) - np.nanmin(rolls):.2f} deg after meridian '
                 f'convergence): roman-trend treats each roll as its own segment and stitches '
                 f'them')
        elif np.isfinite(pas).any() and np.nanmax(pas) - np.nanmin(pas) > 0.1:
            _log(f'these exposures span PA_V3 {np.nanmin(pas):.2f}-{np.nanmax(pas):.2f} deg, '
                 f'all meridian convergence between pointings (one roll)')
        return 0

    if prev is not None and state is not None and all(v == 'kept' for v in status.values()):
        _log(f'{name} in {out_dir} is up to date: nothing written')
        return 0
    os.makedirs(out_dir, exist_ok=True)

    prior = {}
    if prev is not None:
        reuse = {e.label: i for i, e in enumerate(exps) if status[e.label] == 'kept'}
        old, old_ids = detections_from_table(prev[0], reuse)
        read = [i for i, e in enumerate(exps) if status[e.label] != 'kept']
        new = load_detections([exps[i] for i in read], quiet=args.quiet)
        if len(new['ra']):
            new['exp'] = np.asarray(read, np.int32)[new['exp']]
        det = concat_detections([old, new])
        # A changed exposure's re-read detections keep their old source where
        # the old table has the same row (exposure, SCA, kind, catalog id) at
        # the same position (e.g. only magnitudes changed: roman-zp-correct).
        new_ids = np.full(len(new['ra']), '', object)
        changed = {e.label: i for i, e in enumerate(exps) if status[e.label] == 'changed'}
        if changed and len(new['ra']):
            oc, oc_ids = detections_from_table(prev[0], changed)
            key = lambda d: list(zip(d['exp'].tolist(), d['sca'].tolist(),
                                     d['kind'].tolist(), d['id'].tolist()))
            lookup = {k: j for j, k in enumerate(key(oc)) if k[3] >= 0}
            for i, k in enumerate(key(new)):
                j = lookup.get(k)
                if j is not None:
                    dra = (new['ra'][i] - oc['ra'][j]) * np.cos(np.radians(oc['dec'][j]))
                    if np.hypot(dra, new['dec'][i] - oc['dec'][j]) * 3600 < 0.01:
                        new_ids[i] = oc_ids[j]
            n_kept = int((new_ids != '').sum())
            _log(f'changed exposures: {n_kept} of {len(new_ids)} re-read detections keep '
                 f'their source (same row and position as before)')
        names_old, src_all = np.unique(np.concatenate([old_ids.astype(object),
                                                       new_ids[new_ids != '']]).astype(str),
                                       return_inverse=True)
        src_all = src_all.ravel()
        src_new = np.full(len(new['ra']), -1, np.int64)
        src_new[new_ids != ''] = src_all[len(old_ids):]
        prior_src = np.concatenate([src_all[:len(old_ids)], src_new])
        if det:
            # Rows in exposure order, as a rebuild writes them.
            o = np.argsort(det['exp'], kind='stable')
            det = {k: v[o] for k, v in det.items()}
            prior_src = prior_src[o]
        limit = (state or {}).get('peak_flux_limit')
        if state is None and args.max_sources:
            # Built before --update: whether --max-sources cut it isn't recorded.
            if len(names_old) > args.max_sources:
                _log(f'the catalog has {len(names_old)} sources, more than --max-sources '
                     f'{args.max_sources}: it was built with a larger cap; no cap now')
                args.max_sources = 0
            elif len(names_old) == args.max_sources:
                _log(f'the catalog has exactly --max-sources {args.max_sources} sources, so it '
                     f'was probably cut: new sources must be brighter than its faintest')
                limit = 'faintest_old'
        prior = dict(prior_src=prior_src, prior_names=names_old, peak_flux_limit=limit)
    else:
        det = load_detections(exps, quiet=args.quiet)
    if len(det.get('ra', ())) == 0:
        _log('no detections with sky positions')
        return 1

    new_state = {'version': STATE_VERSION, 'tool': 'roman-catalog',
                 'written': time.strftime('%Y-%m-%dT%H:%M:%S'), 'name': name,
                 'paths': [os.path.abspath(p) for p in args.paths],
                 'selection': {k: getattr(args, k) for k in SELECTION_ARGS},
                 **{k: getattr(args, k) for k, _ in FIXED_ARGS},
                 'gaia_cache_dir': (os.path.abspath(args.gaia_cache_dir)
                                    if args.gaia_cache_dir else None),
                 'peak_flux_limit': None, 'exposures': fingerprints}
    cat, dets, ex = build_catalog(
        exps, det, match_radius=args.match_radius, gaia=args.gaia,
        gaia_radius=args.gaia_radius, gaia_radius_bright=args.gaia_radius_bright,
        gaia_g_limit=args.gaia_g_limit,
        gaia_cache_dir=args.gaia_cache_dir or os.path.join(out_dir, 'gaia_cache'),
        id_prefix=args.id_prefix,
        max_sources=(args.max_sources if args.max_sources and args.max_sources > 0 else None),
        state=new_state, quiet=args.quiet, **prior)

    # An update that dies half-way must not be taken for a finished catalog.
    write_state(out_dir, name, {**new_state, 'in_progress': True})
    write_table(cat, os.path.join(out_dir, f'{name}_catalog.{args.format}'), args.format,
                args.quiet)
    if not args.no_detections:
        write_table(dets, os.path.join(out_dir, f'{name}_detections.{args.format}'),
                    args.format, args.quiet)
    ex.write(os.path.join(out_dir, f'{name}_exposures.csv'), format='ascii.csv', overwrite=True)
    if args.no_detections:
        new_state['exposures'] = {}         # nothing for --update to start from
    write_state(out_dir, name, new_state)
    if not args.quiet:
        n = len(cat)
        _log(f'{n} sources: {int((cat["class"] == "star").sum())} star, '
             f'{int((cat["class"] == "galaxy").sum())} galaxy, '
             f'{int((cat["n_det"] > 1).sum())} seen more than once, '
             f'{int((~cat["gaia_source_id"].mask).sum())} with a Gaia name')
    return 0


if __name__ == '__main__':
    sys.exit(main())
