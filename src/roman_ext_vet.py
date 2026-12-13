#!/usr/bin/env python
"""Vet a program's extended sources against its other exposures.

roman-phot finds extended sources one exposure at a time, so detector
features, persistence and cosmic-ray debris can pass as galaxies. Every
other exposure of the program is a second look at the same sky or the same
pixels, and the catalogs already on disk are enough to use it -- nothing is
re-streamed from MAST.

Each extended detection gets one verdict:

    detector      the same SCA pixel (within 0.3 px) shows an extended source
                  in >= 3 exposures that look at >= 2 different sky
                  positions, equally bright (0.5 mag) in any filter seen at
                  more than one of them: it follows the detector, not the sky
    persistence   a bright (saturated) star sat on this pixel in an earlier
                  exposure, at a different sky position
    transient     another exposure in the same filter covers this sky
                  position and nothing at all was detected within
                  --miss-radius, although the source is brighter than the
                  magnitude where same-filter repeats recover >= --recovery
                  of sources (measured per filter from the data)
    screened      nothing real nearby elsewhere, but roman-phot's own screen
                  put it in the artifact table (bright-star spike or halo
                  piece, or sharper than the PSF; within 1") in another
                  exposure: it escaped the screen here
    unseen_faint  as transient, but fainter than that: a near-threshold miss
    blend_split   nothing within --miss-radius elsewhere, but the position is
                  inside the segment bounding box of a larger extended
                  detection there: the deblender split this blend here and
                  not there -- it does that even between identical repeats
    confirmed     detected again at the same sky position on a different
                  detector position (a dither or another pointing): real sky
    same_pixel    detected again, but only on the same pixels (undithered
                  repeats) -- sky-fixed or detector-fixed can't be told apart
    single        no other exposure covers this sky position

"Covers" uses a sky->pixel map fitted per exposure and SCA from its
point-source catalog (x, y, ra, dec), so chip gaps, SCA edges and SCAs whose
photometry failed count as not covered.

Only a dither separates sky-fixed from detector-fixed: undithered repeats
(the same pointing, any filter) land on the same pixels, and everything they
share ends up `same_pixel`. The `detector` check needs exposures of at least
two different pointings.

Usage
-----
    roman-ext-vet /data/phot/01084 --list
    roman-ext-vet /data/phot/01084                    # -> 01084/analysis/ext_vet/
    roman-ext-vet /data/phot/01084 --filter F106,F158

    # Outputs (prefix = 5-digit program, or --name):
    #   {prefix}_ext_vet.csv            one row per extended detection + verdict
    #   {prefix}_ext_vet_hotspots.csv   detector-fixed pixel clusters
    #   {prefix}_ext_vet_exposures.csv  verdict counts and map quality per exposure
    #   {prefix}_ext_vet_detector.png   flagged detections on the 18 SCAs

    # roman-zoo-align reads {prefix}_ext_vet.csv to mark or drop artifacts.
"""

import argparse
import glob
import os
import re
import sys
import time
from dataclasses import dataclass, field

import numpy as np

import roman_cmdlog

_ARCSEC = 1.0 / 3600.0
_PIX_ARCSEC = 0.11          # WFI plate scale
_SCA_NPIX = 4088            # cal image side, reference pixels trimmed

_LABEL_RE = re.compile(r'^(?P<visit_id>\d{19})_(?P<exposure>\d{4})_(?P<filter>[a-z0-9]+)$')

VERDICTS = ('detector', 'persistence', 'screened', 'transient', 'unseen_faint',
            'blend_split',
            'confirmed', 'same_pixel', 'single')
ARTIFACT_VERDICTS = ('detector', 'persistence', 'screened', 'transient')


def _log(msg):
    print(f'[roman_ext_vet] {msg}', file=sys.stderr)


# ---------------------------------------------------------------------------
# Finding and reading the per-exposure catalogs
# ---------------------------------------------------------------------------

@dataclass
class Exposure:
    label: str
    path: str
    filter: str
    start: str = ''
    ext: dict = None            # extended detections, column arrays
    seen: dict = None           # every catalog's detections (sca, x, y, xyz)
    stars: dict = None          # bright (saturated) stars
    maps: dict = field(default_factory=dict)    # sca -> _PixelMap


def _exposure_dirs(paths):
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


def _read(path, names):
    """Column arrays of a roman-phot CSV (only `names` that exist); None if absent."""
    from astropy.table import Table
    if not os.path.exists(path):
        return None
    with open(path) as f:
        header = f.readline().strip().split(',')
    keep = [n for n in names if n in header]
    if not keep:
        return None
    t = Table.read(path, format='ascii.csv', include_names=keep, fast_reader=True)
    out = {}
    for n in keep:
        c = t[n]
        if hasattr(c, 'filled'):
            c = c.filled({'f': np.nan, 'i': -1, 'u': 0}.get(c.dtype.kind, ''))
        out[n] = np.asarray(c)
    return out


def find_exposures(paths, filters=None):
    filters = {f.lower() for f in filters} if filters else None
    exps = []
    for d in _exposure_dirs(paths):
        label = os.path.basename(d)
        m = _LABEL_RE.match(label)
        if filters and m['filter'] not in filters:
            continue
        if not os.path.exists(os.path.join(d, f'{label}_extended_sources.csv')):
            continue
        e = Exposure(label=label, path=d, filter=m['filter'].upper())
        meta = _read(os.path.join(d, f'{label}_metadata.csv'), ['exp_start'])
        if meta is not None and len(meta['exp_start']):
            e.start = str(meta['exp_start'][0])
        exps.append(e)
    exps.sort(key=lambda e: (e.start or '~', e.label))
    return exps


def _unit(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    cd = np.cos(dec)
    return np.column_stack([cd * np.cos(ra), cd * np.sin(ra), np.sin(dec)])


def _chord(arcsec):
    return 2.0 * np.sin(np.radians(np.asarray(arcsec) * _ARCSEC) / 2.0)


def load_exposure(e):
    """Read the catalogs one exposure needs. Positions with no RA/Dec are dropped."""
    p = lambda kind: os.path.join(e.path, f'{e.label}_{kind}.csv')
    ext = _read(p('extended_sources'), ['sca', 'x_centroid', 'y_centroid', 'ra', 'dec',
                                        'mag_ab', 'kron_flux', 'kron_flux_err',
                                        'semimajor_axis', 'ext_flag', 'area', 'bbox_xmin',
                                        'bbox_xmax', 'bbox_ymin', 'bbox_ymax'])
    ok = np.isfinite(ext['ra']) & np.isfinite(ext['dec']) & np.isfinite(ext['x_centroid'])
    n = int(ok.sum())
    with np.errstate(invalid='ignore', divide='ignore'):
        snr = (ext['kron_flux'] / ext['kron_flux_err'] if 'kron_flux_err' in ext
               else np.full(len(ok), np.nan))
    e.ext = dict(sca=ext['sca'][ok].astype(int), x=ext['x_centroid'][ok].astype(float),
                 y=ext['y_centroid'][ok].astype(float), ra=ext['ra'][ok].astype(float),
                 dec=ext['dec'][ok].astype(float),
                 mag=ext.get('mag_ab', np.full(len(ok), np.nan))[ok].astype(float),
                 snr=np.asarray(snr)[ok].astype(float),
                 a=ext.get('semimajor_axis', np.full(len(ok), np.nan))[ok].astype(float),
                 flag=(ext['ext_flag'][ok].astype(str) if 'ext_flag' in ext
                       else np.full(n, '', 'U1')),
                 area=ext.get('area', np.full(len(ok), np.nan))[ok].astype(float))
    if all(f'bbox_{k}' in ext for k in ('xmin', 'xmax', 'ymin', 'ymax')):
        e.ext['bbox'] = np.column_stack([ext[f'bbox_{k}'][ok].astype(float)
                                         for k in ('xmin', 'xmax', 'ymin', 'ymax')])
    e.ext['xyz'] = _unit(e.ext['ra'], e.ext['dec'])

    # "Seen" means detected as a source in any of roman-phot's catalogs: it
    # can be extended in one exposure and point-like in the next. Its
    # artifact table (bright-star spikes/halos, sharper-than-PSF events) is
    # kept apart: being screened there elsewhere is evidence, not a revisit.
    parts = []
    pts = None
    e.arts = None
    for kind, xc, yc in (('point_sources', 'x', 'y'), ('bright_stars', 'x', 'y'),
                         ('extended_sources', 'x_centroid', 'y_centroid'),
                         ('artifacts', 'x_centroid', 'y_centroid')):
        t = _read(p(kind), ['sca', xc, yc, 'ra', 'dec', 'mag_ab'])
        if t is None or 'ra' not in t or len(t['ra']) == 0:
            continue
        good = np.isfinite(t['ra']) & np.isfinite(t['dec']) & np.isfinite(t[xc])
        part = dict(sca=t['sca'][good].astype(int), x=t[xc][good].astype(float),
                    y=t[yc][good].astype(float), ra=t['ra'][good].astype(float),
                    dec=t['dec'][good].astype(float),
                    mag=(t['mag_ab'][good].astype(float) if 'mag_ab' in t
                         else np.full(int(good.sum()), np.nan)))
        if kind == 'artifacts':
            e.arts = _unit(part['ra'], part['dec'])
            continue
        parts.append(part)
        if kind == 'point_sources':
            pts = part
        elif kind == 'bright_stars':
            e.stars = part
    e.seen = {k: np.concatenate([q[k] for q in parts]) for k in ('sca', 'x', 'y', 'ra', 'dec')}
    e.seen['xyz'] = _unit(e.seen['ra'], e.seen['dec'])
    if pts is not None:
        for s in np.unique(pts['sca']):
            m = pts['sca'] == s
            pm = _PixelMap.fit(pts['x'][m], pts['y'][m], pts['ra'][m], pts['dec'][m])
            if pm is not None:
                e.maps[int(s)] = pm
    return e


# ---------------------------------------------------------------------------
# Sky -> pixel maps (coverage without the WCS)
# ---------------------------------------------------------------------------

def _gnomonic(ra, dec, ra0, dec0):
    """Tangent-plane (xi, eta) in degrees about (ra0, dec0)."""
    ra, dec, ra0, dec0 = map(np.radians, (ra, dec, ra0, dec0))
    cosc = np.sin(dec0) * np.sin(dec) + np.cos(dec0) * np.cos(dec) * np.cos(ra - ra0)
    xi = np.cos(dec) * np.sin(ra - ra0) / cosc
    eta = (np.cos(dec0) * np.sin(dec) - np.sin(dec0) * np.cos(dec) * np.cos(ra - ra0)) / cosc
    return np.degrees(xi), np.degrees(eta)


def _poly_terms(u, v, degree=3):
    return np.column_stack([u ** i * v ** j for i in range(degree + 1)
                            for j in range(degree + 1 - i)])


@dataclass
class _PixelMap:
    """Cubic sky->pixel polynomial for one SCA of one exposure, fitted to its
    own point sources. Good to ~0.1 px, plenty for coverage and for telling
    "same pixel" from "dithered"."""
    ra0: float
    dec0: float
    cx: np.ndarray
    cy: np.ndarray
    rms: float
    n: int
    _S = 0.07       # deg; keeps the polynomial terms O(1)

    @classmethod
    def fit(cls, x, y, ra, dec, min_n=30, max_rms=0.5):
        if len(x) < min_n:
            return None
        ra0 = float(np.degrees(np.arctan2(np.mean(np.sin(np.radians(ra))),
                                          np.mean(np.cos(np.radians(ra))))) % 360.0)
        dec0 = float(np.median(dec))
        u, v = _gnomonic(ra, dec, ra0, dec0)
        A = _poly_terms(u / cls._S, v / cls._S)
        keep = np.ones(len(x), bool)
        for _ in range(3):      # clip mismatched centroids (blends, saturation)
            cx = np.linalg.lstsq(A[keep], x[keep], rcond=None)[0]
            cy = np.linalg.lstsq(A[keep], y[keep], rcond=None)[0]
            r = np.hypot(A @ cx - x, A @ cy - y)
            rms = float(np.sqrt(np.median(r[keep] ** 2)))
            keep = r < max(5 * rms, 0.3)
        if keep.sum() < min_n or rms > max_rms:
            return None
        return cls(ra0, dec0, cx, cy, rms, int(keep.sum()))

    def __call__(self, ra, dec):
        u, v = _gnomonic(ra, dec, self.ra0, self.dec0)
        A = _poly_terms(u / self._S, v / self._S)
        return A @ self.cx, A @ self.cy

    @property
    def xyz(self):
        return _unit(np.array([self.ra0]), np.array([self.dec0]))[0]

    @property
    def centre_xyz(self):
        """Unit vector of the SCA's centre pixel. (ra0, dec0) is the middle
        of the point sources, which can sit 0.04 deg off it when they bunch
        up on one side."""
        c = self.__dict__.get('_centre_xyz')
        if c is None:
            u = np.zeros(2)                 # tangent-plane deg about (ra0, dec0)
            target = np.full(2, (_SCA_NPIX - 1) / 2.0)
            f = lambda q: np.array([(_poly_terms(q[0:1] / self._S, q[1:2] / self._S)
                                     @ cc)[0] for cc in (self.cx, self.cy)])
            for _ in range(10):             # Newton, numerical Jacobian
                r = f(u) - target
                if np.hypot(*r) < 1e-3:
                    break
                h = 1e-5
                J = np.column_stack([(f(u + d) - f(u)) / h for d in (np.array([h, 0.0]),
                                                                     np.array([0.0, h]))])
                u = u - np.linalg.solve(J, r)
            ra0, dec0 = np.radians(self.ra0), np.radians(self.dec0)
            e_ra = np.array([-np.sin(ra0), np.cos(ra0), 0.0])
            e_dec = np.array([-np.sin(dec0) * np.cos(ra0), -np.sin(dec0) * np.sin(ra0),
                              np.cos(dec0)])
            c = self.xyz + np.radians(u[0]) * e_ra + np.radians(u[1]) * e_dec
            c = c / np.linalg.norm(c)
            self.__dict__['_centre_xyz'] = c
        return c


def project(e, xyz, ra, dec, margin):
    """(sca, x, y) of sky positions in exposure `e`; sca = -1 where no mapped
    SCA covers the position (off the array, chip gap, edge margin, or an SCA
    with no usable point sources)."""
    n = len(ra)
    sca = np.full(n, -1, int)
    px = np.full(n, np.nan)
    py = np.full(n, np.nan)
    near = np.cos(np.radians(0.1))       # SCA half-diagonal is ~0.09 deg
    for s, pm in e.maps.items():
        cand = np.flatnonzero(xyz @ pm.centre_xyz > near)
        if len(cand) == 0:
            continue
        x, y = pm(ra[cand], dec[cand])
        inside = ((x >= margin) & (x <= _SCA_NPIX - 1 - margin)
                  & (y >= margin) & (y <= _SCA_NPIX - 1 - margin))
        c = cand[inside]
        sca[c], px[c], py[c] = s, x[inside], y[inside]
    return sca, px, py


# ---------------------------------------------------------------------------
# The three checks
# ---------------------------------------------------------------------------

def revisit_counts(exps, *, match_radius, miss_radius, min_shift, edge_margin, blend_k=3.0,
                   art_radius=1.0, quiet=False):
    """For every extended detection, how often other exposures cover and see it.

    Returns a dict of per-detection count arrays (concatenated over exposures
    in `exps` order). "Seen" is a detection within `match_radius`; "near" is
    anything within the looser `miss_radius` (deblends and centroids differ
    between exposures, so only an empty `miss_radius` circle is a real miss).
    "Moved" means the other exposure puts the position on a different SCA or
    more than `min_shift` px away: an independent pixel. "Blend" means nothing
    is near, but the position lies inside the segment bounding box of a larger
    extended detection there (or within `blend_k` semimajor axes of it, for
    catalogs without bbox columns): the deblender split this blend in one
    exposure and not the other (it does so even between identical repeats).
    "Art" means none of those, but roman-phot's artifact table has an entry
    within `art_radius` there: its bright-star screen caught it elsewhere.
    """
    from scipy.spatial import cKDTree
    trees = [cKDTree(e.seen['xyz']) if len(e.seen['xyz']) else None for e in exps]
    ext_trees = [cKDTree(e.ext['xyz']) if len(e.ext['xyz']) else None for e in exps]
    art_trees = [cKDTree(e.arts) if e.arts is not None and len(e.arts) else None
                 for e in exps]
    centers = [np.mean([pm.xyz for pm in e.maps.values()], axis=0) if e.maps else None
               for e in exps]
    out = []
    for i, e in enumerate(exps):
        ext = e.ext
        n = len(ext['ra'])
        c = {k: np.zeros(n, int) for k in ('cover_same', 'seen_same', 'near_same',
                                           'blend_same', 'art_same', 'cover_other',
                                           'seen_other', 'art_other',
                                           'near_other', 'blend_other', 'cover_moved',
                                           'seen_moved')}
        # Big galaxies centroid differently from one deblend to the next.
        half_a = 0.5 * np.nan_to_num(ext['a']) * _PIX_ARCSEC
        r = _chord(np.maximum(match_radius, half_a))
        r_miss = _chord(np.maximum(miss_radius, 2 * half_a))
        for j, f in enumerate(exps):
            if j == i or trees[j] is None or centers[j] is None:
                continue
            # Skip exposures nowhere near (different field).
            cj = centers[j] / np.linalg.norm(centers[j])
            if ext['xyz'].shape[0] and (ext['xyz'] @ cj).max() < np.cos(np.radians(0.5)):
                continue
            sca, px, py = project(f, ext['xyz'], ext['ra'], ext['dec'], edge_margin)
            cov = sca >= 0
            if not cov.any():
                continue
            idx = np.flatnonzero(cov)
            d, _ = trees[j].query(ext['xyz'][idx], k=1,
                                  distance_upper_bound=r_miss[idx].max())
            hit = np.zeros(n, bool)
            near = np.zeros(n, bool)
            hit[idx] = d <= r[idx]
            near[idx] = d <= r_miss[idx]
            blend = np.zeros(n, bool)
            miss = np.flatnonzero(cov & ~near)
            if len(miss) and ext_trees[j] is not None:
                dd, kk = ext_trees[j].query(ext['xyz'][miss], k=8,
                                            distance_upper_bound=_chord(30.0))
                ok = np.isfinite(dd)
                kk = np.where(ok, kk, 0)
                bigger = np.nan_to_num(f.ext['area'][kk]) > np.nan_to_num(
                    ext['area'][miss])[:, None]
                if 'bbox' in f.ext:
                    bb = f.ext['bbox'][kk]          # (m, 8, 4) in f's pixels
                    inside = ((f.ext['sca'][kk] == sca[miss][:, None])
                              & (px[miss][:, None] >= bb[..., 0] - 1)
                              & (px[miss][:, None] <= bb[..., 1] + 1)
                              & (py[miss][:, None] >= bb[..., 2] - 1)
                              & (py[miss][:, None] <= bb[..., 3] + 1))
                else:
                    reach = _chord(np.nan_to_num(f.ext['a'][kk]) * _PIX_ARCSEC * blend_k)
                    inside = dd <= reach
                blend[miss] = (ok & bigger & inside).any(axis=1)
            art = np.zeros(n, bool)
            miss = np.flatnonzero(cov & ~near & ~blend)
            if len(miss) and art_trees[j] is not None:
                # Within 1" the match rate is 60-200x the chance level; the
                # 7-9k artifact entries per exposure make wider circles noisy.
                d, _ = art_trees[j].query(ext['xyz'][miss], distance_upper_bound=_chord(
                    art_radius))
                art[miss] = np.isfinite(d)
            moved = cov & ((sca != ext['sca']) |
                           (np.hypot(px - ext['x'], py - ext['y']) > min_shift))
            same = f.filter == e.filter
            c['cover_same' if same else 'cover_other'] += cov
            c['seen_same' if same else 'seen_other'] += hit
            c['near_same' if same else 'near_other'] += near
            c['blend_same' if same else 'blend_other'] += blend
            c['art_same' if same else 'art_other'] += art
            c['cover_moved'] += moved
            c['seen_moved'] += hit & moved
        out.append(c)
        if not quiet:
            _log(f'{e.label}: {n} extended; covered elsewhere '
                 f'{int(((c["cover_same"] + c["cover_other"]) > 0).sum())}, '
                 f'on moved pixels {int((c["cover_moved"] > 0).sum())}')
    return {k: np.concatenate([o[k] for o in out]) for k in out[0]}


def recovery_limits(filt, mag, cover_same, near_same, *, recovery, bin_mag=0.25, min_n=50):
    """Per filter: the faintest magnitude down to which same-filter repeats
    re-detect (anything within the miss radius) at least `recovery` of the
    sources they cover. A miss is only significant brighter than this. A bin
    ends the run when its misses exceed the expected n*(1-recovery) by 3 sigma,
    so a few misses in a small bright bin don't. NaN when there are no
    same-filter repeats."""
    out = {}
    for f in np.unique(filt):
        m = (filt == f) & (cover_same > 0) & np.isfinite(mag)
        out[f] = np.nan
        if m.sum() < min_n:
            continue
        edges = np.arange(np.floor(mag[m].min()), np.ceil(mag[m].max()) + bin_mag, bin_mag)
        k = np.digitize(mag[m], edges) - 1
        n = np.bincount(k, minlength=len(edges))
        got = np.bincount(k, near_same[m] > 0, minlength=len(edges))
        lim = np.nan
        for b in range(len(edges) - 1):
            if n[b] < min_n:
                continue        # too few to judge: neither extends nor breaks the run
            expect = n[b] * (1.0 - recovery)
            if n[b] - got[b] > expect + 3.0 * np.sqrt(max(expect, 1.0)):
                break
            lim = edges[b + 1]
        out[f] = lim
    return out


def _fof(points, radius):
    """Friends-of-friends labels for (N, d) points."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    from scipy.spatial import cKDTree
    n = len(points)
    if n == 0:
        return np.zeros(0, int)
    pairs = cKDTree(points).query_pairs(radius, output_type='ndarray')
    m = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(n, n))
    return connected_components(m, directed=False)[1]


def pointing_groups(exps, tol_px=1.0):
    """Group exposures that put the sky on the same pixels (undithered repeats,
    in any filter). Returns one group id per exposure."""
    group = np.full(len(exps), -1, int)
    reps = []
    for i, e in enumerate(exps):
        for g, r in enumerate(reps):
            f = exps[r]
            common = [s for s in e.maps if s in f.maps]
            if not common:
                continue
            d = []
            for s in common:
                pm = f.maps[s]
                x0, y0 = pm(np.array([pm.ra0]), np.array([pm.dec0]))
                x1, y1 = e.maps[s](np.array([pm.ra0]), np.array([pm.dec0]))
                d.append(float(np.hypot(x1 - x0, y1 - y0)[0]))
            if np.median(d) < tol_px:
                group[i] = g
                break
        if group[i] < 0:
            group[i] = len(reps)
            reps.append(i)
    return group


def detector_clusters(det, filt, *, det_radius, sky_radius, min_exp, min_sky, max_dmag,
                      offsets=None):
    """Clusters of extended detections on the same SCA pixel.

    `det` holds concatenated sca/x/y/xyz/exp/mag arrays and `filt` the filter
    per detection. A cluster (friends-of-friends within `det_radius` px) is
    flagged when it spans >= min_exp exposures and >= min_sky separate sky
    positions, and -- for every filter seen at two or more of those sky
    positions -- the median magnitudes agree within `max_dmag`. A detector
    feature sits on the same pixels to a few hundredths of a pixel and is as
    bright wherever the telescope points; two unrelated galaxies that happen
    to share a pixel are neither. `offsets[exp]` shifts each exposure's
    pixels (chance baseline). Returns (cluster id per detection or -1,
    flagged-cluster dicts).
    """
    cid = np.full(len(det['sca']), -1, int)
    clusters = []
    x, y = det['x'], det['y']
    if offsets is not None:
        x = x + offsets[det['exp'], 0]
        y = y + offsets[det['exp'], 1]
    for s in np.unique(det['sca']):
        idx = np.flatnonzero(det['sca'] == s)
        lab = _fof(np.column_stack([x[idx], y[idx]]), det_radius)
        counts = np.bincount(lab)
        for L in np.flatnonzero(counts >= min_exp):
            mem = idx[lab == L]
            if len(np.unique(det['exp'][mem])) < min_exp:
                continue
            sky = _fof(det['xyz'][mem], float(_chord(sky_radius)))
            n_sky = len(np.unique(sky))
            if n_sky < min_sky:
                continue
            consistent = True
            for f in np.unique(filt[mem]):
                meds = [np.nanmedian(det['mag'][mem][(sky == g) & (filt[mem] == f)])
                        for g in np.unique(sky[filt[mem] == f])]
                if len(meds) > 1 and np.nanmax(meds) - np.nanmin(meds) > max_dmag:
                    consistent = False
                    break
            if not consistent:
                continue
            k = len(clusters)
            cid[mem] = k
            clusters.append(dict(members=mem, sca=int(s), n_sky=n_sky,
                                 n_exp=len(np.unique(det['exp'][mem]))))
    return cid, clusters


def persistence_hits(exps, *, radius, sky_radius, window_min, max_prev, star_mag=19.0,
                     offsets=None):
    """For each extended detection: (index of the earlier exposure whose bright
    star sat on this pixel, that star's mag); (-1, nan) if none. Only stars
    brighter than `star_mag` count: persistence needs a well-saturated core,
    and the fainter bright-star entries only add chance matches. The match
    radius grows by 1 px per magnitude brighter than 17 (to 6 px at most):
    a brighter star saturates, and leaves charge in, a wider core.
    `offsets[j]` shifts exposure j's star pixels (chance baseline)."""
    from astropy.time import Time
    from scipy.spatial import cKDTree
    t = np.array([Time(e.start).mjd if e.start else np.nan for e in exps])
    src, smag = [], []
    for i, e in enumerate(exps):
        n = len(e.ext['ra'])
        hit = np.full(n, -1, int)
        mag = np.full(n, np.nan)
        prev = [j for j in range(i) if np.isfinite(t[i]) and np.isfinite(t[j])
                and 0 < (t[i] - t[j]) * 1440.0 <= window_min][-max_prev:]
        for j in reversed(prev):                # most recent first
            st = exps[j].stars
            if st is None or len(st['x']) == 0:
                continue
            for s in np.unique(e.ext['sca']):
                m = np.flatnonzero((e.ext['sca'] == s) & (hit < 0))
                sm = np.flatnonzero((st['sca'] == s) & (st['mag'] < star_mag))
                if len(m) == 0 or len(sm) == 0:
                    continue
                sx, sy = st['x'][sm], st['y'][sm]
                if offsets is not None:
                    sx, sy = sx + offsets[j, 0], sy + offsets[j, 1]
                d, k = cKDTree(np.column_stack([sx, sy])).query(
                    np.column_stack([e.ext['x'][m], e.ext['y'][m]]),
                    distance_upper_bound=max(radius, 6.0))
                ok = np.isfinite(d)
                r_star = np.clip(radius + (17.0 - st['mag'][sm]), radius, max(radius, 6.0))
                ok[ok] = d[ok] <= r_star[k[ok]]
                if not ok.any():
                    continue
                # Same pixel but a different sky position: the star is gone,
                # its charge is not. (Same sky means it is the star itself.)
                kk = sm[k[ok]]
                sxyz = _unit(st['ra'][kk], st['dec'][kk])
                far = np.einsum('ij,ij->i', sxyz, e.ext['xyz'][m[ok]]) < np.cos(
                    np.radians(sky_radius * _ARCSEC))
                hit[m[ok][far]] = j
                mag[m[ok][far]] = st['mag'][kk][far]
        src.append(hit)
        smag.append(mag)
    return np.concatenate(src), np.concatenate(smag)


def nearest_star(exps):
    """(separation px, mag) of the nearest bright star on the same SCA and exposure."""
    from scipy.spatial import cKDTree
    sep_all, mag_all = [], []
    for e in exps:
        n = len(e.ext['x'])
        sep = np.full(n, np.nan)
        mag = np.full(n, np.nan)
        st = e.stars
        if st is not None and len(st['x']):
            for s in np.unique(e.ext['sca']):
                m = np.flatnonzero(e.ext['sca'] == s)
                sm = np.flatnonzero(st['sca'] == s)
                if len(sm) == 0:
                    continue
                d, k = cKDTree(np.column_stack([st['x'][sm], st['y'][sm]])).query(
                    np.column_stack([e.ext['x'][m], e.ext['y'][m]]))
                sep[m], mag[m] = d, st['mag'][sm[k]]
        sep_all.append(sep)
        mag_all.append(mag)
    return np.concatenate(sep_all), np.concatenate(mag_all)


# ---------------------------------------------------------------------------
# Putting it together
# ---------------------------------------------------------------------------

def vet(exps, *, match_radius=0.3, miss_radius=1.0, min_shift=3.0, edge_margin=16,
        det_radius=0.3, det_sky_radius=1.0, min_exp=3, min_sky=2, max_dmag=0.5,
        recovery=0.99,
        persist_radius=2.0, persist_star_mag=19.0, persist_window_min=120.0,
        persist_max_prev=3, seed=1,
        quiet=False):
    """Return (detections Table, hotspots Table, exposures Table, chance count)."""
    from astropy.table import Table

    t0 = time.time()
    n_per = [len(e.ext['ra']) for e in exps]
    det = {k: np.concatenate([e.ext[k] for e in exps])
           for k in ('sca', 'x', 'y', 'ra', 'dec', 'mag', 'snr', 'flag')}
    det['xyz'] = np.concatenate([e.ext['xyz'] for e in exps])
    det['exp'] = np.repeat(np.arange(len(exps)), n_per)

    rv = revisit_counts(exps, match_radius=match_radius, miss_radius=miss_radius,
                        min_shift=min_shift, edge_margin=edge_margin, quiet=quiet)
    filt = np.array([e.filter for e in exps])[det['exp']]
    mag_lim = recovery_limits(filt, det['mag'], rv['cover_same'],
                              rv['near_same'] + rv['blend_same'], recovery=recovery)

    kw = dict(det_radius=det_radius, sky_radius=det_sky_radius, min_exp=min_exp,
              min_sky=min_sky, max_dmag=max_dmag)
    cid, clusters = detector_clusters(det, filt, **kw)
    # Chance baseline: shift each pointing group (exposures that share
    # pixels) by its own random 20-80 px. That breaks any detector
    # coincidence between pointings but keeps real repeats together.
    groups = pointing_groups(exps)
    rng = np.random.default_rng(seed)
    ng = int(groups.max()) + 1
    ang = rng.uniform(0, 2 * np.pi, ng)
    rad = rng.uniform(20, 80, ng)
    offsets = np.column_stack([rad * np.cos(ang), rad * np.sin(ang)])[groups]
    n_chance = len(detector_clusters(det, filt, offsets=offsets, **kw)[1])

    pkw = dict(radius=persist_radius, sky_radius=det_sky_radius, star_mag=persist_star_mag,
               window_min=persist_window_min, max_prev=persist_max_prev)
    p_src, p_mag = persistence_hits(exps, **pkw)
    p_chance = int((persistence_hits(exps, offsets=offsets, **pkw)[0] >= 0).sum())
    s_sep, s_mag = nearest_star(exps)

    verdict = np.full(len(det['sca']), 'single', dtype='U16')
    near_any = (rv['near_same'] + rv['near_other']) > 0
    blend_any = ~near_any & ((rv['blend_same'] + rv['blend_other']) > 0)
    verdict[near_any] = 'same_pixel'
    verdict[blend_any] = 'blend_split'
    art_any = ~near_any & ~blend_any & ((rv['art_same'] + rv['art_other']) > 0)
    verdict[art_any] = 'screened'
    unseen = (rv['cover_same'] > 0) & ~near_any & ~blend_any & ~art_any
    lim = np.array([mag_lim.get(f, np.nan) for f in filt])
    verdict[unseen] = np.where(det['mag'][unseen] < lim[unseen], 'transient', 'unseen_faint')
    verdict[rv['seen_moved'] > 0] = 'confirmed'
    verdict[p_src >= 0] = 'persistence'
    verdict[cid >= 0] = 'detector'

    labels = np.array([e.label for e in exps])
    tab = Table()
    tab['exp_label'] = labels[det['exp']]
    tab['filter'] = np.array([e.filter for e in exps])[det['exp']]
    tab['sca'] = det['sca']
    tab['x'] = det['x']
    tab['y'] = det['y']
    tab['ra'] = det['ra']
    tab['dec'] = det['dec']
    tab['mag_ab'] = det['mag']
    tab['snr'] = det['snr']
    tab['ext_flag'] = det['flag']
    tab['verdict'] = verdict
    for k in ('cover_same', 'seen_same', 'near_same', 'blend_same', 'art_same', 'cover_other',
              'seen_other', 'near_other', 'blend_other', 'art_other', 'cover_moved',
              'seen_moved'):
        tab[f'n_{k}'] = rv[k]
    tab['hotspot_id'] = cid
    tab['persist_from'] = np.where(p_src >= 0, labels[np.maximum(p_src, 0)], '')
    tab['persist_star_mag'] = p_mag
    tab['star_sep_px'] = s_sep
    tab['star_mag'] = s_mag

    hot = Table(names=('hotspot_id', 'sca', 'x', 'y', 'n_exp', 'n_sky', 'mag_ab_median',
                       'filters', 'exp_labels'),
                dtype=(int, int, float, float, int, int, float, 'U64', 'U2048'))
    for k, c in enumerate(clusters):
        m = c['members']
        hot.add_row((k, c['sca'], np.median(det['x'][m]), np.median(det['y'][m]),
                     c['n_exp'], c['n_sky'], np.nanmedian(det['mag'][m]),
                     ','.join(sorted({exps[i].filter for i in det['exp'][m]})),
                     ' '.join(sorted({exps[i].label for i in det['exp'][m]}))))

    ex = Table()
    ex['exp_label'] = labels
    ex['filter'] = [e.filter for e in exps]
    ex['exp_start'] = [e.start for e in exps]
    ex['n_extended'] = n_per
    for v in VERDICTS:
        ex[f'n_{v}'] = np.bincount(det['exp'], verdict == v, minlength=len(exps)).astype(int)
    ex['transient_mag_limit'] = [mag_lim.get(e.filter, np.nan) for e in exps]
    ex['n_sca_mapped'] = [len(e.maps) for e in exps]
    ex['map_rms_px'] = [float(np.median([pm.rms for pm in e.maps.values()])) if e.maps
                        else np.nan for e in exps]
    if not quiet:
        _log(f'vetted {len(verdict)} extended detections from {len(exps)} exposures '
             f'in {time.time() - t0:.1f}s')
        _log('transient magnitude limit (same-filter recovery >= '
             f'{recovery:.0%}): ' + ', '.join(f'{f} {v:.2f}' for f, v in mag_lim.items()))
        counts = {v: int((verdict == v).sum()) for v in VERDICTS}
        _log('verdicts: ' + ', '.join(f'{v}={n}' for v, n in counts.items()))
        _log(f'{len(clusters)} detector hotspot(s) ({int((cid >= 0).sum())} detections); '
             f'~{n_chance} expected by chance with these settings')
        _log(f'{int((p_src >= 0).sum())} persistence candidates; ~{p_chance} expected by chance')
    # Warnings print even with --quiet: they say which checks could not run.
    if not (rv['cover_moved'] > 0).any():
        _log('WARNING: no exposure sees any of these positions on different pixels '
             '(no dithers or pointing changes), so detector-fixed features cannot be '
             'told from sky: shared detections end up same_pixel')
    if not (rv['cover_same'] > 0).any():
        _log('WARNING: no same-filter repeats, so no transient check')
    return tab, hot, ex, n_chance


# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------

# Dark surface + four validated categorical slots, in this order (see the
# dataviz palette; yellow next to orange fails the CVD check);
# marker shape repeats the verdict so colour is never the only cue.
_SURFACE = '#1a1a19'
_TEXT = '#c3c2b7'
_STYLE = {'detector': ('#3987e5', 'x', 'detector-fixed'),
          'persistence': ('#d95926', '^', 'persistence'),
          'transient': ('#199e70', 'o', 'transient'),
          'screened': ('#c98500', 's', 'screened elsewhere')}


def plot_detector(tab, out_path, title=None):
    """Flagged detections in detector coordinates, one panel per SCA."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(3, 6, figsize=(13, 7), facecolor=_SURFACE)
    for s, ax in zip(range(1, 19), axes.ravel()):
        ax.set_facecolor(_SURFACE)
        m = np.asarray(tab['sca']) == s
        ax.plot(tab['x'][m], tab['y'][m], ',', color='#4a4a47', rasterized=True)
        for v, (col, mk, _) in _STYLE.items():
            mm = m & (np.asarray(tab['verdict']) == v)
            ax.scatter(tab['x'][mm], tab['y'][mm], s=14, marker=mk, color=col,
                       linewidths=1.2 if mk == 'x' else 0, rasterized=True)
        ax.set_xlim(0, _SCA_NPIX)
        ax.set_ylim(0, _SCA_NPIX)
        ax.set_aspect('equal')
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_color('#3a3a37')
        n = {v: int((m & (np.asarray(tab['verdict']) == v)).sum()) for v in _STYLE}
        ax.set_title(f'WFI{s:02d}  D{n["detector"]} P{n["persistence"]} '
                     f'S{n["screened"]} T{n["transient"]}',
                     color=_TEXT, fontsize=8, family='monospace')
    handles = [plt.Line2D([], [], ls='', marker=mk, color=col, markersize=6,
                          markeredgewidth=1.2, label=lab)
               for col, mk, lab in _STYLE.values()]
    handles.append(plt.Line2D([], [], ls='', marker='.', color='#4a4a47', label='all extended'))
    fig.legend(handles=handles, loc='lower center', ncol=5, frameon=False,
               labelcolor=_TEXT, fontsize=9)
    if title:
        fig.suptitle(title, color='#ffffff', fontsize=11)
    fig.tight_layout(rect=(0, 0.05, 1, 0.96), h_pad=1.8)
    fig.savefig(out_path, dpi=130, facecolor=_SURFACE)
    plt.close(fig)
    _log(f'wrote {out_path}')


# ---------------------------------------------------------------------------
# Reading the result back (roman-zoo-align)
# ---------------------------------------------------------------------------

class VetLookup:
    """Verdict of an extended detection by (exp_label, sca, x, y)."""

    def __init__(self, path, tol_px=0.5):
        from scipy.spatial import cKDTree
        t = _read(path, ['exp_label', 'sca', 'x', 'y', 'verdict'])
        self.tol = tol_px
        self._trees = {}
        keys = np.char.add(np.char.add(t['exp_label'].astype(str), '|'),
                           t['sca'].astype(int).astype(str))
        for k in np.unique(keys):
            m = keys == k
            self._trees[k] = (cKDTree(np.column_stack([t['x'][m], t['y'][m]])),
                              t['verdict'][m].astype(str))

    def __call__(self, exp_label, sca, x, y):
        """Verdicts for arrays sca/x/y of one exposure ('' if not found)."""
        out = np.full(len(sca), '', dtype='U16')
        for s in np.unique(sca):
            tv = self._trees.get(f'{exp_label}|{int(s)}')
            if tv is None:
                continue
            m = np.flatnonzero(sca == s)
            d, k = tv[0].query(np.column_stack([x[m], y[m]]), distance_upper_bound=self.tol)
            ok = np.isfinite(d)
            out[m[ok]] = tv[1][k[ok]]
        return out


def find_vet_csv(prog_dir):
    hits = sorted(glob.glob(os.path.join(prog_dir, 'analysis', 'ext_vet', '*_ext_vet.csv')))
    return hits[0] if hits else None


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def build_parser():
    ap = argparse.ArgumentParser(
        prog='roman-ext-vet',
        description='Vet extended sources against the other exposures of a program '
                    '(detector-fixed, persistence, transient) from the roman-phot '
                    'catalogs on disk; no MAST streaming.',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument('paths', nargs='+', metavar='PATH',
                    help='roman-phot program folder(s), their exposures/ folder, or '
                         'exposure folders')
    ap.add_argument('--list', action='store_true', help='List the exposures and exit')
    ap.add_argument('--filter', default=None, help='Filters to use, e.g. F106,F158')
    g = ap.add_argument_group('revisits')
    g.add_argument('--match-radius', type=float, default=0.3, metavar='ARCSEC',
                   help='Sky match radius (grows to half the semimajor axis for big sources)')
    g.add_argument('--min-shift', type=float, default=3.0, metavar='PX',
                   help='A revisit counts as a different pixel beyond this shift')
    g.add_argument('--edge-margin', type=int, default=16, metavar='PX',
                   help='Positions this close to an SCA edge count as not covered')
    g.add_argument('--miss-radius', type=float, default=1.0, metavar='ARCSEC',
                   help='A miss needs nothing detected within this radius')
    g.add_argument('--recovery', type=float, default=0.99,
                   help='Transients only brighter than the magnitude where same-filter '
                        'repeats recover this fraction of sources')
    g = ap.add_argument_group('detector hotspots')
    g.add_argument('--det-radius', type=float, default=0.3, metavar='PX',
                   help='A detector feature centroids on the same pixel to ~0.1 px')
    g.add_argument('--min-exp', type=int, default=3,
                   help='Exposures a pixel cluster must span')
    g.add_argument('--min-sky', type=int, default=2,
                   help='Separate sky positions a pixel cluster must span')
    g.add_argument('--max-dmag', type=float, default=0.5,
                   help='Same-filter magnitudes at different sky positions must agree '
                        'this well (a detector feature is equally bright everywhere)')
    g = ap.add_argument_group('persistence')
    g.add_argument('--persist-radius', type=float, default=2.0, metavar='PX')
    g.add_argument('--persist-star-mag', type=float, default=19.0, metavar='MAG',
                   help='Only stars brighter than this leave persistence')
    g.add_argument('--persist-window', type=float, default=120.0, metavar='MIN',
                   help='Look back this far for bright stars on the same pixel')
    g.add_argument('--persist-max-prev', type=int, default=3,
                   help='...and at most this many earlier exposures')
    o = ap.add_argument_group('output')
    o.add_argument('--out-dir', default=None,
                   help='Output folder (default: PATH/analysis/ext_vet for a program folder)')
    o.add_argument('--name', default=None, help='File prefix (default: the 5-digit program)')
    o.add_argument('--no-plot', action='store_true')
    ap.add_argument('--quiet', action='store_true')
    return ap


@roman_cmdlog.logged('roman-ext-vet')
def main(argv=None):
    args = build_parser().parse_args(argv)
    filters = [f.strip() for f in args.filter.split(',')] if args.filter else None
    exps = find_exposures(args.paths, filters)
    if not exps:
        _log('no roman-phot exposure folders with an extended-source catalog found')
        return 1
    if args.list:
        print(f'{"#":>3}  {"exp_label":<30} {"filter":<6} exp_start')
        for i, e in enumerate(exps, 1):
            print(f'{i:>3}  {e.label:<30} {e.filter:<6} {e.start or "?"}')
        return 0
    if len(exps) < 2:
        _log('need at least two exposures to vet against each other')
        return 1

    for e in exps:
        load_exposure(e)
        if not args.quiet:
            _log(f'{e.label}: {len(e.ext["ra"])} extended, {len(e.seen["ra"])} detections, '
                 f'{len(e.maps)} SCA maps')

    tab, hot, ex, n_chance = vet(
        exps, match_radius=args.match_radius, miss_radius=args.miss_radius,
        min_shift=args.min_shift,
        edge_margin=args.edge_margin, det_radius=args.det_radius, min_exp=args.min_exp,
        min_sky=args.min_sky, max_dmag=args.max_dmag, recovery=args.recovery,
        persist_radius=args.persist_radius, persist_star_mag=args.persist_star_mag,
        persist_window_min=args.persist_window,
        persist_max_prev=args.persist_max_prev, quiet=args.quiet)

    name = args.name or exps[0].label[:5]
    out_dir = args.out_dir
    if out_dir is None:
        p = args.paths[0]
        out_dir = (os.path.join(p, 'analysis', 'ext_vet')
                   if len(args.paths) == 1 and os.path.isdir(os.path.join(p, 'exposures'))
                   else '.')
    os.makedirs(out_dir, exist_ok=True)
    tab.write(os.path.join(out_dir, f'{name}_ext_vet.csv'), format='ascii.csv', overwrite=True)
    hot.write(os.path.join(out_dir, f'{name}_ext_vet_hotspots.csv'), format='ascii.csv',
              overwrite=True)
    ex.write(os.path.join(out_dir, f'{name}_ext_vet_exposures.csv'), format='ascii.csv',
             overwrite=True)
    if not args.quiet:
        _log(f'wrote {name}_ext_vet*.csv to {out_dir}')
    if not args.no_plot:
        plot_detector(tab, os.path.join(out_dir, f'{name}_ext_vet_detector.png'),
                      title=f'{name}: flagged extended detections, detector coordinates '
                            f'({len(exps)} exposures)')
    return 0


if __name__ == '__main__':
    sys.exit(main())
