#!/usr/bin/env python
"""Where on the sky every program in a roman-phot output folder points.

roman-phot writes one folder per program (`{root}/{program}/exposures/{label}/`).
This tool walks all of them, takes each exposure's footprint, groups each
program's exposures into fields (`--bin-deg`), and draws every program on an
all-sky map in equatorial, galactic and ecliptic coordinates, with the
galactic plane and the Roman continuous viewing zones (|ecliptic latitude| > 54
deg) always marked.

Programs are told apart by color and marker together (8 colors x 9 markers =
72 distinct symbols); marker area grows with the number of exposures in the
field.

Positions come from the exposure's detected sources: field centre = median
source position, range = min/max over the sources. roman-phot writes that
footprint into `*_metadata.csv` (`src_*` columns), so normally only that one
small file is read per exposure. Older outputs without those columns are placed
from MAST instead, so nothing has to be re-run: one roman-mast query per
program found under the root (darks excluded, one SCA per exposure, as
`roman-mast --program P --no-dark --detector 1`) gives each exposure's V1
pointing and PA_V3, which place all 18 SCAs (fixed offsets from V1, measured
from MAST's per-SCA RA/Dec; within ~1"). Field centre = mean of the SCA centres,
range = min/max over the SCA corners. This is the whole WFI field, also where
roman-phot ran on only some SCAs. The answers are cached (`{name}_mast_cache.csv`), so the next run
queries MAST only for programs with new exposures. Exposures MAST cannot place
(not in MAST, or its placeholder pointing RA = Dec = PA_V3 = 1) fall back to
their source tables (`*_point_sources.csv`, else `*_sources.csv` /
`*_extended_sources.csv`, tens of MB per exposure in crowded fields; cached in
`{name}_positions_cache.csv`); `--positions sources` does that for every old
output instead of asking MAST. Without any of these (or with `--positions
v1`), the V1 pointing in `*_metadata.csv` is used; V1 is the telescope axis,
about 0.6 deg from the WFI field centre, and gives no range.

Pitch and roll come from `*_metadata.csv` (`pitch_deg`, `roll_deg`, written by
roman-phot when roman_opup_tools is installed). When they are missing but the
V1 pointing, `pa_v3_deg` (from MAST for old outputs) and the start time are
there, they are computed here with the same definitions (pitch = Sun angle - 90
deg, roll = PA_V3 minus the PA that puts the Sun in the V1-V3 plane), using
astropy's geocentric Sun, which is 0.1-0.3 deg from the Sun seen from Roman at
L2 (JPL, Sep-Oct 2026). MAST's placeholder pointing gets no pitch/roll.

Outputs (default `{root}/analysis/sky/`):

    sky_equatorial.png      Mollweide maps, east to the left
    sky_galactic.png
    sky_ecliptic.png
    sky_map.html            interactive map (plotly.js from its CDN): switch
                            frame and projection, zoom, hover a field for its
                            details, click legend entries to hide programs,
                            overlay your own CSV of RA/Dec positions
    sky_pitch_roll.png      every exposure on a pitch/roll map, with Roman's
                            limits (|pitch| <= 36 deg, |roll| <= 15 deg)
    sky_exposures.csv       one row per exposure: centre, RA/Dec range, filter,
                            pitch, roll, pos_from (src_* table name, mast, v1)
    sky_fields.csv          one row per binned field
    sky_programs.csv        one row per program

Usage
-----
    roman-sky /data/phot                         # every program folder
    roman-sky /data/phot --programs 1043,1062    # a few programs
    roman-sky /data/phot --bin-deg 5 --out-dir sky
    roman-sky /data/phot --positions sources     # old outputs: source tables, no MAST
    roman-sky /data/phot --positions v1          # V1 pointing only, no footprints
    roman-sky /data/phot --workers 32            # more parallel reads (S3 mounts)
"""

import argparse
import csv
import html
import json
import os
import re
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

import roman_cmdlog

FRAMES = ('equatorial', 'galactic', 'ecliptic')
CVZ_ECL_LAT = 54.0         # deg; Roman continuous viewing zones are |beta| > 54
GAL_BAND = 10.0            # deg; dotted lines at |b| = 10 around the plane
# Roman attitude limits, as roman_opup_tools' RomanPointing (pitch_limits) and
# its field-of-regard map: |pitch| <= 36 deg (Sun angle 54-126), |roll| <= 15 deg.
PITCH_LIMIT = 36.0
ROLL_LIMIT = 15.0

# Filter order (blue to red), as in roman_catalog_plots.
PIVOT_UM = {'f062': 0.620, 'f087': 0.869, 'f106': 1.060, 'f129': 1.293, 'f146': 1.464,
            'f158': 1.577, 'f184': 1.842, 'f213': 2.115}

# Colors: the repo's dark chart surface and its 8 categorical slots, in fixed
# order. Programs get color first, then marker, so the first eight programs
# are all circles.
_SURFACE = '#1a1a19'
_TEXT = '#c3c2b7'
_INK = '#ffffff'
_GRID = '#3a3a37'
_MUTED = '#898781'
_COLORS = ('#3987e5', '#d95926', '#199e70', '#c98500', '#d55181', '#008300', '#9085e9',
           '#e66767')
# (matplotlib, plotly) marker pairs that look alike.
_MARKERS = (('o', 'circle'), ('s', 'square'), ('D', 'diamond'), ('^', 'triangle-up'),
            ('v', 'triangle-down'), ('p', 'pentagon'), ('h', 'hexagon'), ('X', 'x'),
            ('*', 'star'))
# Reference curves: galactic plane, |b| = 10, ecliptic, CVZ edges.
_PLANE = '#f4f3ee'
_CVZ = '#86b6ef'
_ECLIPTIC = '#c98500'

PLOTLY_JS = 'https://cdn.plot.ly/plotly-2.35.2.min.js'

_LABEL_RE = re.compile(r'^(?P<visit_id>\d{19})_(?P<exposure>\d+)_(?P<filter>[a-z0-9]+)$', re.I)
_SOURCE_TABLES = ('point_sources', 'sources', 'extended_sources')
# Exposure-record key -> the `{label}_metadata.csv` column roman-phot writes it
# to (see source_footprint), so this tool never has to open the source tables.
FOOTPRINT_COLUMNS = {'ra': 'src_ra_deg', 'dec': 'src_dec_deg',
                     'ra_min': 'src_ra_min_deg', 'ra_max': 'src_ra_max_deg',
                     'dec_min': 'src_dec_min_deg', 'dec_max': 'src_dec_max_deg',
                     'radius_deg': 'src_radius_deg', 'n_sources': 'src_n',
                     'pos_from': 'src_table'}
_FOOTPRINT_KEYS = tuple(FOOTPRINT_COLUMNS)

# MAST lookup for outputs without the src_* columns: one roman-mast query per
# program (one SCA per exposure, darks excluded; see query_mast_pointings). The
# V1 pointing and PA_V3 place all 18 SCAs (SCA_V1_OFFSETS); the row's own ra/dec
# (that SCA's centre) anchors them.
MAST_DETECTOR = 'WFI01'
MAST_COLUMNS = ['fileSetName', 'pass', 'segment', 'observation', 'visit',
                'exposure_start_time', 'ra', 'dec', 'ra_v1', 'dec_v1', 'pa_v3']
_MAST_KEYS = ('ra', 'dec', 'ra_min', 'ra_max', 'dec_min', 'dec_max', 'radius_deg',
              'n_scas', 'sca_shift_arcsec', 'ra_v1', 'dec_v1', 'pa_v3', 'exp_start')
# SCA centre offsets from V1 in arcsec, as (longitude, latitude) around V1:
# first towards PA_V3 + 90 deg, second towards V3 (PA_V3). Median of MAST's
# per-SCA ra/dec over 371 exposures of 1043, 1062 and 1084 (PA_V3 115-277 deg):
# scatter <= 1.3" per SCA.
SCA_V1_OFFSETS = {
    1: (1454.5, -1165.0), 2: (1910.8, -1426.9), 3: (2318.7, -1661.0),
    4: (1128.1, -1539.8), 5: (1584.9, -1802.5), 6: (1991.6, -2035.8),
    7: (681.5, -1844.1), 8: (1139.2, -2108.5), 9: (1541.1, -2343.9),
    10: (1698.5, -741.6), 11: (2153.8, -1003.0), 12: (2561.7, -1237.7),
    13: (1857.0, -269.5), 14: (2312.9, -531.9), 15: (2719.9, -765.9),
    16: (1894.1, 269.7), 17: (2353.4, 7.6), 18: (2758.7, -221.6)}
# Half an SCA side (4088 px x 0.11"): SCA corners around the centres.
SCA_HALF_DEG = 4088 * 0.11 / 3600.0 / 2.0


def _log(msg):
    print(f'[roman_sky] {msg}', file=sys.stderr)


# ---------------------------------------------------------------------------
# Spherical helpers
# ---------------------------------------------------------------------------

def wrap180(lon):
    """Longitude in degrees -> (-180, 180]."""
    return -((-np.asarray(lon, float) + 180.0) % 360.0 - 180.0)


def lonlat_extent(lon, lat, lon0=None):
    """Median centre and min/max of points, safe across lon = 0/360.

    Longitudes are measured from `lon0` (default: the first point), so a field
    straddling RA 0 gets lon_min > lon_max (e.g. 359.6 .. 0.3) rather than a
    0..360 range. Returns (lon_c, lat_c, lon_min, lon_max, lat_min, lat_max).
    """
    lon = np.asarray(lon, float)
    lat = np.asarray(lat, float)
    ok = np.isfinite(lon) & np.isfinite(lat)
    if not ok.any():
        return (np.nan,) * 6
    lon, lat = lon[ok], lat[ok]
    ref = lon[0] if lon0 is None else lon0
    d = wrap180(lon - ref)
    dc = np.median(d)
    d = wrap180(d - dc)              # re-centre so the median sits at 0
    lc = (ref + dc) % 360.0
    return (lc, float(np.median(lat)), (lc + d.min()) % 360.0, (lc + d.max()) % 360.0,
            float(lat.min()), float(lat.max()))


def ang_sep(lon1, lat1, lon2, lat2):
    """Great-circle separation in degrees (haversine; arrays broadcast)."""
    l1, b1, l2, b2 = (np.radians(np.asarray(x, float)) for x in (lon1, lat1, lon2, lat2))
    h = (np.sin((b2 - b1) / 2) ** 2
         + np.cos(b1) * np.cos(b2) * np.sin((l2 - l1) / 2) ** 2)
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(h, 0, 1))))


def to_frames(ra, dec):
    """ICRS (deg) -> {frame: (lon, lat)} for equatorial, galactic, ecliptic.

    Ecliptic is astropy's barycentric true ecliptic, the frame roman-phot uses
    for `ecl_lat_deg` in its metadata CSV.
    """
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    ra = np.atleast_1d(np.asarray(ra, float))
    dec = np.atleast_1d(np.asarray(dec, float))
    out = {'equatorial': (ra % 360.0, dec)}
    ok = np.isfinite(ra) & np.isfinite(dec)
    gl = np.full(ra.shape, np.nan)
    gb, el, eb = gl.copy(), gl.copy(), gl.copy()
    if ok.any():
        c = SkyCoord(ra=ra[ok] * u.deg, dec=dec[ok] * u.deg, frame='icrs')
        g = c.galactic
        e = c.barycentrictrueecliptic
        gl[ok], gb[ok] = g.l.deg, g.b.deg
        el[ok], eb[ok] = e.lon.deg, e.lat.deg
    out['galactic'] = (gl, gb)
    out['ecliptic'] = (el, eb)
    return out


def _frame_to_icrs(frame, lon, lat):
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    if frame == 'galactic':
        c = SkyCoord(l=lon * u.deg, b=lat * u.deg, frame='galactic')
    else:
        c = SkyCoord(lon=lon * u.deg, lat=lat * u.deg, frame='barycentrictrueecliptic')
    c = c.icrs
    return c.ra.deg, c.dec.deg


def reference_curves(n=721):
    """Galactic plane (b = 0, +-GAL_BAND), ecliptic and CVZ edges, in all frames.

    Returns a list of dicts: name, kind ('plane', 'band', 'ecliptic', 'cvz') and
    `frames` = {frame: (lon, lat)}.
    """
    lon = np.linspace(0.0, 360.0, n)
    specs = [('galactic plane (b = 0)', 'plane', 'galactic', 0.0),
             (f'b = +{GAL_BAND:g}°', 'band', 'galactic', GAL_BAND),
             (f'b = −{GAL_BAND:g}°', 'band', 'galactic', -GAL_BAND),
             ('ecliptic', 'ecliptic', 'ecliptic', 0.0),
             (f'CVZ edge (β = +{CVZ_ECL_LAT:g}°)', 'cvz', 'ecliptic', CVZ_ECL_LAT),
             (f'CVZ edge (β = −{CVZ_ECL_LAT:g}°)', 'cvz', 'ecliptic', -CVZ_ECL_LAT)]
    out = []
    for name, kind, frame, lat0 in specs:
        ra, dec = _frame_to_icrs(frame, lon, np.full(n, lat0))
        out.append({'name': name, 'kind': kind, 'frames': to_frames(ra, dec)})
    return out


# ---------------------------------------------------------------------------
# Reading the output folder
# ---------------------------------------------------------------------------

def _prog_key(name):
    return (0, int(name), name) if name.isdigit() else (1, 0, name)


def find_programs(root, programs=None):
    """Candidate program folders under `root`: [(program, path, label dirs)].

    Only folder listings, no per-exposure file checks: whether a label folder
    really holds an exposure is decided when it is read (see scan), so each
    exposure costs one listing plus one small CSV.
    """
    want = None
    if programs:
        want = {p.strip().lstrip('0') or '0' for p in programs.split(',') if p.strip()}
    out = []
    for d in sorted(os.listdir(root), key=_prog_key):
        path = os.path.join(root, d)
        if not os.path.isdir(path) or d.startswith('.'):
            continue
        if want is not None and (d.lstrip('0') or '0') not in want:
            continue
        labels = _label_dirs(path)
        if labels:
            out.append((d, path, labels))
    return out


def _subdirs(parent):
    try:
        with os.scandir(parent) as it:
            return sorted((e.name, e.path) for e in it
                          if e.is_dir(follow_symlinks=False) and not e.name.startswith('.'))
    except OSError:
        return []


def _label_dirs(program_dir):
    """Folders that may hold one exposure: `exposures/{label}/`, else (older
    layout) `{label}/` directly under the program."""
    return _subdirs(os.path.join(program_dir, 'exposures')) or _subdirs(program_dir)


def find_exposure_dirs(program_dir):
    """Exposure folders of one program: `exposures/{label}/` (or the older
    `{label}/` directly under the program), each holding `{label}_metadata.csv`
    or a source table."""
    out = []
    for parent in (os.path.join(program_dir, 'exposures'), program_dir):
        for label, d in _subdirs(parent):
            if _is_exposure(label, _listdir(d)):
                out.append((label, d))
        if out:
            break
    return out


def _listdir(d):
    try:
        return set(os.listdir(d))
    except OSError:
        return set()


def _is_exposure(label, files):
    return any(f'{label}_{k}.csv' in files for k in ('metadata',) + _SOURCE_TABLES)


def _read_csv_row(path):
    with open(path, newline='') as f:
        return next(csv.DictReader(f), None) or {}


def _float(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return np.nan
    return v


def placeholder_pointing(ra_v1, dec_v1):
    """True for MAST's placeholder pointing (ra_v1 = dec_v1 = pa_v3 = 1.0; 1052 and
    a 1039 dark on 2026-09-28), which roman-phot copies into its metadata."""
    return bool(np.isclose(ra_v1, 1.0, rtol=0, atol=1e-9)
                and np.isclose(dec_v1, 1.0, rtol=0, atol=1e-9))


def source_footprint(ra, dec, kind):
    """Exposure footprint from its sources: median centre, RA/Dec min/max (safe
    across RA 0), largest distance from the centre, count and table name."""
    c = lonlat_extent(ra, dec)
    return {'ra': c[0], 'dec': c[1], 'ra_min': c[2], 'ra_max': c[3], 'dec_min': c[4],
            'dec_max': c[5], 'radius_deg': float(ang_sep(c[0], c[1], ra, dec).max()),
            'n_sources': len(ra), 'pos_from': kind}


def footprint_metadata(tables):
    """`src_*` metadata-CSV columns from the first (kind, table) pair with finite
    `ra`/`dec` (roman-phot passes its point, combined and extended catalogs in
    the order this tool reads the CSVs). Empty values when none has any, so the
    columns are always there and say "no sources" rather than "old output"."""
    for kind, t in tables:
        if t is None or len(t) == 0 or 'ra' not in t.colnames or 'dec' not in t.colnames:
            continue
        ra = np.ma.filled(np.ma.asarray(t['ra'], float), np.nan)
        dec = np.ma.filled(np.ma.asarray(t['dec'], float), np.nan)
        ok = np.isfinite(ra) & np.isfinite(dec)
        if ok.any():
            fp = source_footprint(ra[ok], dec[ok], kind)
            return {col: fp[k] for k, col in FOOTPRINT_COLUMNS.items()}
    return {col: None for col in FOOTPRINT_COLUMNS.values()}


def _source_positions(exp_dir, label, files=None):
    """(ra, dec) arrays from the first source table that has them, plus its name."""
    from astropy.table import Table
    for kind in _SOURCE_TABLES:
        path = os.path.join(exp_dir, f'{label}_{kind}.csv')
        if files is not None and os.path.basename(path) not in files:
            continue
        if not os.path.exists(path) or os.path.getsize(path) == 0:
            continue
        with open(path, newline='') as f:
            header = next(csv.reader(f), [])
        if 'ra' not in header or 'dec' not in header:
            continue
        try:
            t = Table.read(path, format='ascii.csv', include_names=['ra', 'dec'])
        except Exception as exc:               # noqa: BLE001 - a bad file skips one table
            _log(f'could not read {path}: {exc}')
            continue
        # Blank cells read as masked; they must become NaN, not a fill value.
        ra = np.ma.filled(np.ma.asarray(t['ra'], float), np.nan)
        dec = np.ma.filled(np.ma.asarray(t['dec'], float), np.nan)
        ok = np.isfinite(ra) & np.isfinite(dec)
        if ok.any():
            return ra[ok], dec[ok], kind
    return None, None, None


def _tables_stamp(exp_dir, label, files):
    """(size, mtime_ns) of every source table present: the cache key."""
    out = []
    for kind in _SOURCE_TABLES:
        name = f'{label}_{kind}.csv'
        if name in files:
            try:
                st = os.stat(os.path.join(exp_dir, name))
            except OSError:
                continue
            out.append(f'{kind}:{st.st_size}:{st.st_mtime_ns}')
    return ' '.join(out)


def _footprint_from_tables(exp_dir, label, files, cache):
    """Footprint from the source tables (outputs older than the `src_*` metadata
    columns), through `cache` = {exp_dir: (stamp, footprint or None)}."""
    stamp = _tables_stamp(exp_dir, label, files)
    if not stamp:
        return None
    if cache is not None:
        hit = cache.get(exp_dir)
        if hit is not None and hit[0] == stamp:
            return hit[1]
    ra, dec, kind = _source_positions(exp_dir, label, files)
    fp = source_footprint(ra, dec, kind) if ra is not None else None
    if cache is not None:
        cache[exp_dir] = (stamp, fp)
    return fp


def read_exposure(program, label, exp_dir, positions='auto', files=None, cache=None):
    """One exposure's record: identity, time, V1 pointing, pitch/roll and, when
    it can be had from this folder, the footprint (centre and RA/Dec range).

    `files` = the folder's file names (listed once by the caller); `cache` =
    source-table footprints from earlier runs (see _footprint_from_tables).
    With `positions` 'auto' (no `src_*` metadata columns) or 'mast', the
    footprint is left to the MAST lookup in scan (`fp_source` = 'pending');
    finish_position falls back to the V1 pointing.
    """
    if files is None:
        files = _listdir(exp_dir)
    meta = {}
    if f'{label}_metadata.csv' in files:
        meta = _read_csv_row(os.path.join(exp_dir, f'{label}_metadata.csv'))
    m = _LABEL_RE.match(label)
    rec = {'program': program, 'exp_label': label, 'visit_id': '', 'exposure': '',
           'pass': '', 'observation': '', 'filter': '',
           'exp_start': meta.get('exp_start', '') or ''}
    if m:
        vid = m['visit_id']
        rec.update(visit_id=vid, exposure=int(m['exposure']), filter=m['filter'].upper(),
                   **{'pass': int(vid[7:10]), 'observation': int(vid[13:16])})
    else:
        rec['filter'] = label.rsplit('_', 1)[-1].upper()
    ra_v1, dec_v1 = _float(meta.get('ra_deg')), _float(meta.get('dec_deg'))
    pitch, roll = _float(meta.get('pitch_deg')), _float(meta.get('roll_deg'))
    rec.update(ra_v1=ra_v1, dec_v1=dec_v1, pa_v3=_float(meta.get('pa_v3_deg')),
               pitch_deg=pitch, roll_deg=roll,
               pitch_roll_from='metadata' if np.isfinite(pitch) and np.isfinite(roll) else '')

    fp = None
    rec['fp_source'] = ''
    if positions in ('auto', 'sources') and FOOTPRINT_COLUMNS['ra'] in meta:
        rec['fp_source'] = 'metadata'
        # roman-phot wrote the footprint (blank = no sources): trust it.
        if meta.get(FOOTPRINT_COLUMNS['pos_from']):
            fp = {k: _float(meta.get(col)) for k, col in FOOTPRINT_COLUMNS.items()}
            fp['n_sources'] = int(fp['n_sources']) if np.isfinite(fp['n_sources']) else 0
            fp['pos_from'] = meta[FOOTPRINT_COLUMNS['pos_from']]
    elif positions == 'sources':
        fp = _footprint_from_tables(exp_dir, label, files, cache)
        rec['fp_source'] = 'tables' if fp is not None else ''
    elif positions in ('auto', 'mast'):
        rec['fp_source'] = 'pending'
    if fp is not None:
        rec.update(fp)
    return rec


def finish_position(rec):
    """`rec` with a position: its footprint, else the V1 pointing (not MAST's
    placeholder); None when it has neither."""
    if 'ra' in rec:
        return rec
    if rec['fp_source'] == 'pending':
        rec['fp_source'] = ''
    ra_v1, dec_v1 = rec['ra_v1'], rec['dec_v1']
    if not (np.isfinite(ra_v1) and np.isfinite(dec_v1)) or placeholder_pointing(ra_v1, dec_v1):
        return None
    rec.update(ra=ra_v1 % 360.0, dec=dec_v1, ra_min=np.nan, ra_max=np.nan,
               dec_min=np.nan, dec_max=np.nan, radius_deg=np.nan, n_sources=0,
               pos_from='v1')
    return rec


def _probe(program, label, d, positions, cache):
    """(record or None, file names) for one candidate folder; None = not an
    exposure folder."""
    files = _listdir(d)
    if not _is_exposure(label, files):
        return None, None
    return read_exposure(program, label, d, positions, files=files, cache=cache), files


def load_cache(path):
    """{exp_dir: (stamp, footprint or None)} from a previous run's cache CSV."""
    cache = {}
    if not path or not os.path.exists(path):
        return cache
    with open(path, newline='') as f:
        for row in csv.DictReader(f):
            fp = None
            if row.get('pos_from'):
                fp = {k: _float(row.get(k)) for k in _FOOTPRINT_KEYS}
                fp['n_sources'] = int(fp['n_sources'])
                fp['pos_from'] = row['pos_from']
            cache[row['exp_dir']] = (row['stamp'], fp)
    return cache


def save_cache(cache, path):
    rows = [{'exp_dir': d, 'stamp': stamp, **(fp or {})}
            for d, (stamp, fp) in sorted(cache.items())]
    if rows:
        write_csv(rows, path, ['exp_dir', 'stamp', *_FOOTPRINT_KEYS], quiet=True)


# ---------------------------------------------------------------------------
# MAST pointings (outputs without the src_* metadata columns)
# ---------------------------------------------------------------------------

def _mean_lonlat(lon, lat):
    """Unit-vector mean (lon, lat) in degrees, safe across lon = 0."""
    lon, lat = np.radians(np.asarray(lon, float)), np.radians(np.asarray(lat, float))
    v = np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)]).sum(1)
    return (float(np.degrees(np.arctan2(v[1], v[0])) % 360.0),
            float(np.degrees(np.arctan2(v[2], np.hypot(v[0], v[1])))))


def _rot(axis, deg):
    c, s = np.cos(np.radians(deg)), np.sin(np.radians(deg))
    if axis == 1:
        return np.array([[1, 0, 0], [0, c, s], [0, -s, c]])
    if axis == 2:
        return np.array([[c, 0, -s], [0, 1, 0], [s, 0, c]])
    return np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])


def _unit(lon, lat):
    lon, lat = np.radians(np.asarray(lon, float)), np.radians(np.asarray(lat, float))
    return np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])


def _sky_to_v1(ra_v1, dec_v1, pa_v3):
    """Rotation matrix from sky unit vectors to the frame of SCA_V1_OFFSETS."""
    return _rot(1, -pa_v3) @ _rot(2, -dec_v1) @ _rot(3, ra_v1)


def _v1_to_sky(ra_v1, dec_v1, pa_v3, off_arcsec):
    """(ra, dec) arrays on the sky of (longitude, latitude) offsets around V1 in
    arcsec, in the frame of SCA_V1_OFFSETS."""
    off = np.asarray(off_arcsec, float).reshape(-1, 2) / 3600.0
    s = _sky_to_v1(ra_v1, dec_v1, pa_v3).T @ _unit(off[:, 0], off[:, 1])
    return (np.degrees(np.arctan2(s[1], s[0])) % 360.0,
            np.degrees(np.arctan2(s[2], np.hypot(s[0], s[1]))))


def _sky_offsets(ra_v1, dec_v1, pa_v3, ra, dec):
    """Inverse of _v1_to_sky: (n, 2) offsets in arcsec of sky positions."""
    v = _sky_to_v1(ra_v1, dec_v1, pa_v3) @ _unit(ra, dec)
    return np.degrees(np.column_stack([np.arctan2(v[1], v[0]),
                                       np.arctan2(v[2], np.hypot(v[0], v[1]))])) * 3600.0


def _sca_corner_offsets():
    """(18 x 4, 2) offsets of the SCA corners: each SCA a square of side
    2 x SCA_HALF_DEG around its centre, edges along and across the SCA 1-3
    column."""
    off = np.array(list(SCA_V1_OFFSETS.values()))
    u = off[2] - off[0]
    u /= np.hypot(*u)
    v = np.array([-u[1], u[0]])
    h = SCA_HALF_DEG * 3600.0
    return np.concatenate([off + h * (a * u + b * v)
                           for a, b in ((-1, -1), (-1, 1), (1, 1), (1, -1))])


def sca_footprint(ra_v1, dec_v1, pa_v3, shift=(0.0, 0.0)):
    """Exposure footprint of all 18 SCAs from the V1 pointing and PA_V3, moved
    by `shift` (arcsec, frame of SCA_V1_OFFSETS): centre = mean of the SCA
    centres, RA/Dec range = min/max over the SCA corners, radius = largest
    distance from the centre to a corner."""
    shift = np.asarray(shift, float)
    ra, dec = _v1_to_sky(ra_v1, dec_v1, pa_v3, np.array(list(SCA_V1_OFFSETS.values())) + shift)
    cra, cdec = _v1_to_sky(ra_v1, dec_v1, pa_v3, _sca_corner_offsets() + shift)
    lc, bc = _mean_lonlat(ra, dec)
    c = lonlat_extent(cra, cdec, lon0=lc)
    return {'ra': lc, 'dec': bc, 'ra_min': c[2], 'ra_max': c[3], 'dec_min': c[4],
            'dec_max': c[5], 'radius_deg': float(ang_sep(lc, bc, cra, cdec).max())}


def mast_exposures(table):
    """{exp_label: pointing} from per-SCA MAST rows (one SCA per exposure is
    enough): V1, PA_V3, start time and the footprint of all 18 SCAs placed from
    V1 + PA_V3 (sca_footprint), moved so the SCAs in the rows land on MAST's own
    ra/dec for them (the SCA centre). `sca_shift_arcsec` = that move: ~0
    for most exposures; a constant 205" (1020, 1047, early 1028/1035/1054) or
    19" (38 exposures of 1022 on 2026-09-16) where MAST's V1 is off the data.
    Labels as roman-phot's folders: `{visit_id}_{exposure:04d}_{filter}`."""
    from roman_mast import _FILESET_RE
    if table is None or len(table) == 0:
        return {}

    def col(name, conv):
        if name not in table.colnames:
            return [None] * len(table)
        c = table[name]
        mask = np.ma.getmaskarray(c)
        return [None if mk else conv(v) for v, mk in zip(c.tolist(), mask)]

    names = col('fileSetName', str)
    cols = {k: col(k, float) for k in ('ra', 'dec', 'ra_v1', 'dec_v1', 'pa_v3')}
    starts = col('exposure_start_time', str)
    groups = {}
    for i, fsn in enumerate(names):
        m = _FILESET_RE.match(fsn or '')
        if m:
            label = f"{m['visit_id']}_{m['exposure']}_{m['filter'].lower()}"
            groups.setdefault(label, {})[int(m['sca'])] = i
    out = {}
    for label, scas in groups.items():
        first = next(iter(scas.values()))
        rec = {k: np.nan for k in _MAST_KEYS}
        rec.update(ra_v1=_float(cols['ra_v1'][first]), dec_v1=_float(cols['dec_v1'][first]),
                   pa_v3=_float(cols['pa_v3'][first]), n_scas=0,
                   exp_start=(starts[first] or '').replace(' ', 'T'))
        rec['placeholder'] = placeholder_pointing(rec['ra_v1'], rec['dec_v1'])
        if (not rec['placeholder']
                and all(np.isfinite(rec[k]) for k in ('ra_v1', 'dec_v1', 'pa_v3'))):
            have = [(k, i) for k, i in scas.items() if k in SCA_V1_OFFSETS
                    and np.isfinite(_float(cols['ra'][i])) and np.isfinite(_float(cols['dec'][i]))]
            shift = np.zeros(2)
            if have:
                off = _sky_offsets(rec['ra_v1'], rec['dec_v1'], rec['pa_v3'],
                                   [_float(cols['ra'][i]) for _, i in have],
                                   [_float(cols['dec'][i]) for _, i in have])
                shift = np.median(off - np.array([SCA_V1_OFFSETS[k] for k, _ in have]), 0)
            rec.update(sca_footprint(rec['ra_v1'], rec['dec_v1'], rec['pa_v3'], shift),
                       n_scas=len(SCA_V1_OFFSETS),
                       sca_shift_arcsec=float(np.hypot(*shift)) if have else np.nan)
        out[label] = rec
    return out


def query_mast_pointings(programs, workers=4):
    """{program: {exp_label: pointing}} from one MAST query per program: one SCA
    (WFI01) per exposure, darks excluded (`roman-mast --program P --no-dark
    --detector 1`), so one row per exposure and no split on MAST's 5000-row cap
    for any program so far (all SCAs: 1022 needs 160 sub-queries). Queries run
    in `workers` threads, each with its own MAST login (~10-25 s per query,
    mostly waiting on MAST). A program whose query fails maps to None."""
    import threading
    import time
    import roman_mast as rm
    local = threading.local()

    def one(prog):
        t0 = time.monotonic()
        try:
            if getattr(local, 'missions', None) is None:
                local.missions = rm.connect()
            res = rm.list_data(program=int(prog), sca_only=True, detector=MAST_DETECTOR,
                               optical_element='!= DARK', columns=MAST_COLUMNS,
                               missions=local.missions)
            got = mast_exposures(res.results)
        except Exception as exc:               # noqa: BLE001 - one program, keep going
            _log(f'MAST query for program {prog} failed: {exc}')
            return None
        _log(f'MAST: program {prog}: {len(got)} exposures in {time.monotonic() - t0:.1f} s')
        return got

    if not rm.get_token():
        raise RuntimeError('no MAST token (set MAST_API_TOKEN, see '
                           'https://auth.mast.stsci.edu/info)')
    verbose, rm.VERBOSE = rm.VERBOSE, False
    try:
        with ThreadPoolExecutor(max(1, min(workers, len(programs)))) as ex:
            return dict(zip(programs, ex.map(one, programs)))
    finally:
        rm.VERBOSE = verbose


def load_mast_cache(path):
    """{exp_label: pointing} saved by earlier runs (n_scas = 0: not in MAST or
    placeholder pointing)."""
    cache = {}
    if not path or not os.path.exists(path):
        return cache
    with open(path, newline='') as f:
        for row in csv.DictReader(f):
            rec = {k: _float(row.get(k)) for k in _MAST_KEYS}
            rec['n_scas'] = int(rec['n_scas']) if np.isfinite(rec['n_scas']) else 0
            rec['exp_start'] = row.get('exp_start', '')
            rec['placeholder'] = row.get('placeholder') == 'True'
            rec['program'] = row.get('program', '')
            cache[row['exp_label']] = rec
    return cache


def save_mast_cache(cache, path):
    rows = [{'exp_label': k, **v} for k, v in sorted(cache.items())]
    if rows:
        write_csv(rows, path, ['exp_label', 'program', *_MAST_KEYS, 'placeholder'], quiet=True)


def apply_mast(rows, mast_cache, query=query_mast_pointings):
    """Footprints from MAST for the records still `pending`.

    Programs with a pending label (not a dark) not yet in `mast_cache` are
    queried (one query each) and all their exposures added to the cache;
    labels MAST does not have are cached as misses so they are not asked for
    again. Each record gets the SCA footprint (`pos_from` = 'mast') and, where
    its metadata lacks them, V1, PA_V3 and the start time (for pitch/roll).
    Returns the records MAST answered for without a footprint (not in MAST, or
    the placeholder pointing). The rest without one (darks, failed queries)
    stay `pending` and end on V1.
    """
    pending = [r for r in rows if r['fp_source'] == 'pending' and r['filter'] != 'DARK']
    todo = sorted({r['program'] for r in pending if r['exp_label'] not in mast_cache},
                  key=_prog_key)
    if todo:
        bad = [p for p in todo if not p.isdigit()]
        if bad:
            _log(f'not a program number, no MAST lookup: {", ".join(bad)}')
        progs = [p for p in todo if p.isdigit()]
        try:
            got = query(progs) if progs else {}
        except Exception as exc:               # noqa: BLE001 - no token / no network
            _log(f'MAST lookup failed: {exc}')
            got = {}
        want = {}
        for r in pending:
            want.setdefault(r['program'], set()).add(r['exp_label'])
        for prog in progs:
            found = got.get(prog)
            if found is None:
                continue                       # failed: ask again next run
            for label, rec in found.items():
                mast_cache[label] = {**rec, 'program': prog}
            for label in want[prog] - set(found):
                mast_cache[label] = {**{k: np.nan for k in _MAST_KEYS}, 'n_scas': 0,
                                     'exp_start': '', 'placeholder': False, 'program': prog}
    left, unasked = [], 0
    for r in pending:
        m = mast_cache.get(r['exp_label'])
        if m is None:
            unasked += 1
            continue
        if not np.isfinite(r['pa_v3']) and np.isfinite(m['pa_v3']) and not m['placeholder']:
            r.update(ra_v1=m['ra_v1'], dec_v1=m['dec_v1'], pa_v3=m['pa_v3'])
        if not r['exp_start']:
            r['exp_start'] = m['exp_start']
        if m['n_scas'] > 0:
            r.update({k: m[k] for k in ('ra', 'dec', 'ra_min', 'ra_max', 'dec_min',
                                         'dec_max', 'radius_deg', 'sca_shift_arcsec')},
                     n_sources=np.nan, pos_from='mast', fp_source='mast')
        else:
            left.append(r)
    if unasked:
        _log(f'{unasked} exposure(s) without src_* columns and no MAST answer: placed by '
             f'V1 (--positions sources reads their source tables instead)')
    return left


def scan(root, programs=None, positions='auto', workers=8, cache=None, mast_cache=None,
         mast_query=query_mast_pointings):
    """Every exposure record under `root`, program by program.

    Exposure folders are read by `workers` threads: on a network or S3 mount
    each one is a listing plus a small GET, and those wait on latency, not CPU.
    Footprints: `src_*` metadata columns, else ('auto', 'mast') MAST's SCA
    centres (apply_mast; 'auto' reads the source tables of the few exposures
    MAST cannot place), else ('sources') the source tables, else V1.
    """
    rows, skipped = [], 0
    progs = find_programs(root, programs)
    jobs = [(prog, label, d) for prog, _, labels in progs for label, d in labels]
    with ThreadPoolExecutor(max(1, workers)) as ex:
        results = list(ex.map(lambda j: _probe(*j, positions, cache), jobs))
    recs = [(rec, d, files) for (_, _, d), (rec, files) in zip(jobs, results)
            if files is not None]
    if positions in ('auto', 'mast') and any(r['fp_source'] == 'pending' for r, _, _ in recs):
        left = apply_mast([r for r, _, _ in recs],
                          {} if mast_cache is None else mast_cache, mast_query)
        if positions == 'auto' and left:
            where = {id(r): (d, files) for r, d, files in recs}

            def tables(r):
                d, files = where[id(r)]
                fp = _footprint_from_tables(d, r['exp_label'], files, cache)
                if fp is not None:
                    r.update(fp, fp_source='tables')
            with ThreadPoolExecutor(max(1, workers)) as ex:
                list(ex.map(tables, left))
    counts = {}
    for rec, _, _ in recs:
        rec = finish_position(rec)
        if rec is None:
            skipped += 1
            continue
        counts[rec['program']] = counts.get(rec['program'], 0) + 1
        rows.append(rec)
    for prog, _, _ in progs:
        if prog in counts:
            _log(f'{prog}: {counts[prog]} exposures')
    if skipped:
        _log(f'{skipped} exposure folder(s) without a position (no sources, no MAST '
             f'pointing, no V1 or a placeholder V1) skipped')
    if rows:
        fr = to_frames([r['ra'] for r in rows], [r['dec'] for r in rows])
        for i, r in enumerate(rows):
            r['gal_l'], r['gal_b'] = fr['galactic'][0][i], fr['galactic'][1][i]
            r['ecl_lon'], r['ecl_lat'] = fr['ecliptic'][0][i], fr['ecliptic'][1][i]
        fill_pitch_roll(rows)
    return rows


def sun_pitch_roll(ra_v1, dec_v1, pa_v3, times):
    """(pitch, roll) in deg from the V1 pointing, PA_V3 and UTC start times.

    Same definitions as roman_mast.compute_pitch_roll (roman_opup_tools):
    pitch = Sun angle - 90 (negative = towards the Sun), roll = -(PA_V3 - PA_nom)
    wrapped to +-180, where PA_nom is the position angle of the Sun seen from V1
    (V3 in the V1-Sun plane, on the Sun side). The Sun is astropy's geocentric
    one, 0.1-0.3 deg from the Sun seen from Roman (JPL, Sep-Oct 2026).
    """
    from astropy.coordinates import SkyCoord, get_sun
    from astropy.time import Time
    import astropy.units as u
    sun = get_sun(Time(list(times), scale='utc'))
    # GCRS RA/Dec = the direction from Earth; `.icrs` would be seen from the
    # barycentre, where the Sun is almost at the origin.
    s = SkyCoord(ra=sun.ra, dec=sun.dec)
    b = SkyCoord(ra=np.asarray(ra_v1, float) * u.deg, dec=np.asarray(dec_v1, float) * u.deg)
    pitch = b.separation(s).deg - 90.0
    roll = -wrap180(np.asarray(pa_v3, float) - b.position_angle(s).deg)
    return pitch, roll


def fill_pitch_roll(rows):
    """Pitch/roll for records whose metadata lacks them but has V1, PA_V3 and a
    start time (`pitch_roll_from` = 'astropy'; PA_V3 may come from MAST, see
    apply_mast). MAST's placeholder pointing gets none, also not from metadata."""
    bad = [r for r in rows if placeholder_pointing(r['ra_v1'], r['dec_v1'])]
    for r in bad:
        r.update(pitch_deg=np.nan, roll_deg=np.nan, pitch_roll_from='')
    if bad:
        _log(f'{len(bad)} exposure(s) with MAST\'s placeholder pointing (V1 RA = Dec = 1): '
             f'no pitch/roll')
    todo = [r for r in rows if not r['pitch_roll_from'] and r['exp_start']
            and all(np.isfinite(r[k]) for k in ('ra_v1', 'dec_v1', 'pa_v3'))
            and not placeholder_pointing(r['ra_v1'], r['dec_v1'])]
    if not todo:
        return
    try:
        pitch, roll = sun_pitch_roll([r['ra_v1'] for r in todo], [r['dec_v1'] for r in todo],
                                     [r['pa_v3'] for r in todo],
                                     [r['exp_start'].replace(' ', 'T') for r in todo])
    except Exception as exc:                   # noqa: BLE001 - one bad time string
        _log(f'could not compute pitch/roll: {exc}')
        return
    for r, p, q in zip(todo, pitch, roll):
        r.update(pitch_deg=float(p), roll_deg=float(q), pitch_roll_from='astropy')


# ---------------------------------------------------------------------------
# Binning
# ---------------------------------------------------------------------------

def _filter_key(f):
    return (PIVOT_UM.get(f.lower(), 9.0), f)


def bin_fields(exposures, bin_deg=2.0):
    """Group each program's exposures into fields.

    Greedy, in time order: an exposure joins the first field of its program
    whose seed (first exposure) is within `bin_deg`, else it starts a new
    field. Field centre = median of the members' centres; range = min/max over
    the members' ranges (their centres when only V1 is known).
    """
    by_prog = {}
    for r in exposures:
        by_prog.setdefault(r['program'], []).append(r)
    fields = []
    for prog in sorted(by_prog, key=_prog_key):
        seeds, members = [], []
        for r in sorted(by_prog[prog], key=lambda r: (r['exp_start'] or '~', r['exp_label'])):
            if seeds:
                s = np.asarray(seeds)
                d = ang_sep(s[:, 0], s[:, 1], r['ra'], r['dec'])
                j = int(np.argmin(d))
                if d[j] <= bin_deg:
                    members[j].append(r)
                    continue
            seeds.append((r['ra'], r['dec']))
            members.append([r])
        for k, mem in enumerate(members, 1):
            ra = np.array([m['ra'] for m in mem])
            dec = np.array([m['dec'] for m in mem])
            c = lonlat_extent(ra, dec)
            lo = [m['ra_min'] if np.isfinite(m['ra_min']) else m['ra'] for m in mem]
            hi = [m['ra_max'] if np.isfinite(m['ra_max']) else m['ra'] for m in mem]
            rng = lonlat_extent(np.r_[lo, hi], np.r_[[m['dec_min'] if np.isfinite(m['dec_min'])
                                                       else m['dec'] for m in mem],
                                                      [m['dec_max'] if np.isfinite(m['dec_max'])
                                                       else m['dec'] for m in mem]],
                                lon0=c[0])
            starts = sorted(m['exp_start'] for m in mem if m['exp_start'])
            fields.append({
                'program': prog, 'field': k, 'ra': c[0], 'dec': c[1],
                'ra_min': rng[2], 'ra_max': rng[3], 'dec_min': rng[4], 'dec_max': rng[5],
                'n_exposures': len(mem),
                'n_visits': len({m['visit_id'] for m in mem if m['visit_id']}),
                'filters': ' '.join(sorted({m['filter'] for m in mem if m['filter']},
                                           key=_filter_key)),
                'passes': ' '.join(str(p) for p in sorted({m['pass'] for m in mem
                                                           if m['pass'] != ''})),
                'first_start': starts[0] if starts else '',
                'last_start': starts[-1] if starts else '',
                'pos_from': next((k for k in ('v1', 'mast')
                                  if all(m['pos_from'] == k for m in mem)), 'sources'),
            })
    if fields:
        fr = to_frames([f['ra'] for f in fields], [f['dec'] for f in fields])
        for i, f in enumerate(fields):
            f['gal_l'], f['gal_b'] = fr['galactic'][0][i], fr['galactic'][1][i]
            f['ecl_lon'], f['ecl_lat'] = fr['ecliptic'][0][i], fr['ecliptic'][1][i]
            f['in_cvz'] = bool(abs(f['ecl_lat']) > CVZ_ECL_LAT)
    return fields


def program_summary(fields):
    out = {}
    for f in fields:
        p = out.setdefault(f['program'], {'program': f['program'], 'n_fields': 0,
                                          'n_exposures': 0, 'filters': set(), 'first': [],
                                          'last': [], 'n_cvz': 0, 'min_abs_b': 90.0})
        p['n_fields'] += 1
        p['n_exposures'] += f['n_exposures']
        p['filters'].update(f['filters'].split())
        if f['first_start']:
            p['first'].append(f['first_start'])
            p['last'].append(f['last_start'])
        p['n_cvz'] += f['n_exposures'] if f['in_cvz'] else 0
        p['min_abs_b'] = min(p['min_abs_b'], abs(f['gal_b']))
    rows = []
    for prog in sorted(out, key=_prog_key):
        p = out[prog]
        rows.append({'program': prog, 'n_fields': p['n_fields'],
                     'n_exposures': p['n_exposures'],
                     'filters': ' '.join(sorted(p['filters'], key=_filter_key)),
                     'first_start': min(p['first']) if p['first'] else '',
                     'last_start': max(p['last']) if p['last'] else '',
                     'frac_in_cvz': round(p['n_cvz'] / p['n_exposures'], 3),
                     'min_abs_gal_b': round(p['min_abs_b'], 2)})
    return rows


def program_styles(programs):
    """{program: (color, mpl marker, plotly marker)}: color varies fastest."""
    nc, nm = len(_COLORS), len(_MARKERS)
    if len(programs) > nc * nm:
        _log(f'{len(programs)} programs > {nc * nm} distinct symbols: symbols repeat')
    return {p: (_COLORS[i % nc], *_MARKERS[(i // nc) % nm]) for i, p in enumerate(programs)}


def write_csv(rows, path, columns=None, quiet=False):
    if not rows:
        return
    columns = columns or list(rows[0])
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=columns, extrasaction='ignore')
        w.writeheader()
        for r in rows:
            w.writerow({k: ('' if isinstance(v, float) and not np.isfinite(v)
                            else round(v, 5) if isinstance(v, float) else v)
                        for k, v in r.items()})
    if not quiet:
        _log(f'wrote {path}')


# ---------------------------------------------------------------------------
# Static maps
# ---------------------------------------------------------------------------

_FRAME_AXES = {'equatorial': ('RA', 'Dec'), 'galactic': ('l', 'b'),
               'ecliptic': ('λ', 'β')}


def _plt():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    return plt


def _xy(lon, lat):
    """Frame lon/lat (deg) -> Mollweide axes (rad), east (increasing lon) to the left."""
    return -np.radians(wrap180(lon)), np.radians(np.asarray(lat, float))


def _broken(lon, lat):
    """Curve coordinates with NaN gaps where it wraps across the map edge."""
    x, y = _xy(lon, lat)
    jump = np.abs(np.diff(x)) > np.pi
    if jump.any():
        idx = np.nonzero(jump)[0] + 1
        x = np.insert(x, idx, np.nan)
        y = np.insert(y, idx, np.nan)
    return x, y


def program_labels(fields, lon_key, lat_key, merge_deg=3.0):
    """One label per program at its largest field; programs whose label spots
    are within `merge_deg` share one label ("1031, 1035, 1084")."""
    best = {}
    for f in fields:
        if f['program'] not in best or f['n_exposures'] > best[f['program']]['n_exposures']:
            best[f['program']] = f
    spots = []        # [lon, lat, [programs]]
    for prog in sorted(best, key=_prog_key):
        f = best[prog]
        for s in spots:
            if ang_sep(s[0], s[1], f[lon_key], f[lat_key]) <= merge_deg:
                s[2].append(prog)
                break
        else:
            spots.append([f[lon_key], f[lat_key], [prog]])
    return [(', '.join(p.lstrip('0') or '0' for p in progs), (lon, lat))
            for lon, lat, progs in spots]


def marker_area(n):
    """Matplotlib marker area (pt^2) for a field with n exposures."""
    return 14.0 * (1.0 + np.sqrt(np.asarray(n, float)))


def plot_frame(fields, styles, curves, frame, path, *, title, labels=True):
    plt = _plt()
    from matplotlib.lines import Line2D
    nprog = len(styles)
    ncol = max(1, int(np.ceil(nprog / 24)))
    fig = plt.figure(figsize=(11.5 + 1.6 * ncol, 6.6), facecolor=_SURFACE)
    ax = fig.add_axes([0.03, 0.08, 0.95 * 11.5 / (11.5 + 1.6 * ncol), 0.82],
                      projection='mollweide', facecolor=_SURFACE)
    ax.grid(True, color=_GRID, lw=0.5)
    ax.tick_params(colors=_MUTED, labelsize=7.5)
    for sp in ax.spines.values():
        sp.set_color(_TEXT)
        sp.set_linewidth(0.8)
    ticks = np.arange(-150, 181, 30)
    ax.set_xticks(np.radians(ticks))
    lon_lab = (-ticks) % 360
    if frame == 'equatorial':
        ax.set_xticklabels([f'{int(t // 15)}h' for t in lon_lab])
    else:
        ax.set_xticklabels([f'{int(t)}°' for t in lon_lab])
    lx, ly = _FRAME_AXES[frame]

    styles_curve = {'plane': dict(color=_PLANE, lw=1.4, ls='-', alpha=0.8),
                    'band': dict(color=_PLANE, lw=0.8, ls=':', alpha=0.6),
                    'ecliptic': dict(color=_ECLIPTIC, lw=1.0, ls='--', alpha=0.8),
                    'cvz': dict(color=_CVZ, lw=1.4, ls='-.', alpha=0.9)}
    seen = set()
    for c in curves:
        x, y = _broken(*c['frames'][frame])
        lab = {'plane': 'galactic plane', 'band': f'|b| = {GAL_BAND:g}°',
               'ecliptic': 'ecliptic', 'cvz': f'CVZ edge |β| = {CVZ_ECL_LAT:g}°'}[c['kind']]
        ax.plot(x, y, label=None if c['kind'] in seen else lab, zorder=1,
                **styles_curve[c['kind']])
        seen.add(c['kind'])
    if frame == 'ecliptic':
        for s in (1, -1):
            ax.text(0.0, np.radians(s * (CVZ_ECL_LAT + 9)), 'CVZ', color=_CVZ, fontsize=8,
                    ha='center', va='center', alpha=0.9)

    lon_key, lat_key = {'equatorial': ('ra', 'dec'), 'galactic': ('gal_l', 'gal_b'),
                        'ecliptic': ('ecl_lon', 'ecl_lat')}[frame]
    # Big markers first (below), across programs, so small fields stay visible.
    by_size = sorted(fields, key=lambda f: -f['n_exposures'])
    for rank, f in enumerate(by_size):
        color, mk, _ = styles[f['program']]
        x, y = _xy(f[lon_key], f[lat_key])
        ax.scatter(x, y, s=marker_area(f['n_exposures']), marker=mk, c=color,
                   edgecolors=_SURFACE, linewidths=0.6, alpha=0.85,
                   zorder=3 + rank / max(len(fields), 1))
    if labels:
        for text, (lon, lat) in program_labels(fields, lon_key, lat_key):
            x, y = _xy(lon, lat)
            ax.annotate(text, (x, y), xytext=(5, 4), textcoords='offset points',
                        fontsize=6.5, color=_TEXT, zorder=5)
    by_prog = {}
    for f in fields:
        by_prog.setdefault(f['program'], []).append(f)
    handles = []
    for prog, (color, mk, _) in styles.items():
        fs = by_prog.get(prog, [])
        if not fs:
            continue
        n = np.array([f['n_exposures'] for f in fs])
        handles.append(Line2D([], [], ls='', marker=mk, color=color, markersize=6,
                              markeredgecolor=_SURFACE,
                              label=f'{prog.lstrip("0") or "0"}  ({n.sum()} exp, '
                                    f'{len(fs)} field{"s" if len(fs) > 1 else ""})'))

    # Reference lines and marker sizes under the map, programs on the right.
    ref = ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.04), ncol=4, frameon=False,
                    labelcolor=_TEXT, fontsize=8)
    ax.add_artist(ref)
    sizes = [Line2D([], [], ls='', marker='o', color=_MUTED, markeredgecolor=_SURFACE,
                    markersize=np.sqrt(marker_area(k)), label=f'{k} exp')
             for k in (1, 10, 100)]
    ax.legend(handles=sizes, loc='upper right', bbox_to_anchor=(1.0, -0.02), ncol=3,
              frameon=False, labelcolor=_TEXT, fontsize=7.5, handletextpad=0.2)
    if handles:
        fig.legend(handles=handles, loc='center right', ncol=ncol, frameon=False,
                   labelcolor=_TEXT, fontsize=7, title='program', title_fontsize=8,
                   handletextpad=0.3, columnspacing=1.0, borderaxespad=0.6)
        fig.legends[-1].get_title().set_color(_INK)
    ax.set_title(f'{title} — {frame} ({lx}, {ly}), east left', color=_INK, fontsize=11,
                 pad=14)
    fig.savefig(path, dpi=130, facecolor=_SURFACE)
    plt.close(fig)
    _log(f'wrote {path}')


# Pitch/roll plot axes: Roman's limits plus a margin. Exposures outside them
# are drawn hollow on the frame edge (MAST's placeholder pointing, RA = Dec =
# PA_V3 = 1, gets no pitch/roll at all: see fill_pitch_roll).
PITCH_AXIS = 45.0
ROLL_AXIS = 25.0


ATTITUDE_STEP = 0.5        # deg; exposures of a program on one 0.5 deg pitch/roll cell share a marker


def attitude_groups(exposures, step=ATTITUDE_STEP):
    """Exposures with pitch and roll, grouped per program on a `step`-degree
    pitch/roll grid (repeats at one attitude share a marker). Each group: program,
    median pitch/roll, the same clipped to the plot axes, `outside`, n, filters,
    first/last start and label."""
    cells = {}
    for r in exposures:
        p, q = r['pitch_deg'], r['roll_deg']
        if np.isfinite(p) and np.isfinite(q):
            cells.setdefault((r['program'], round(p / step), round(q / step)), []).append(r)
    out = []
    for (prog, _, _), rs in cells.items():
        p = float(np.median([r['pitch_deg'] for r in rs]))
        q = float(np.median([r['roll_deg'] for r in rs]))
        starts = sorted(r['exp_start'] for r in rs if r['exp_start'])
        out.append({'program': prog, 'pitch': p, 'roll': q, 'n': len(rs),
                    'x': float(np.clip(p, -PITCH_AXIS, PITCH_AXIS)),
                    'y': float(np.clip(q, -ROLL_AXIS, ROLL_AXIS)),
                    'outside': abs(p) > PITCH_AXIS or abs(q) > ROLL_AXIS,
                    'astropy': any(r['pitch_roll_from'] == 'astropy' for r in rs),
                    'filters': ' '.join(sorted({r['filter'] for r in rs if r['filter']},
                                               key=_filter_key)),
                    'first_start': starts[0] if starts else '',
                    'last_start': starts[-1] if starts else '',
                    'label': rs[0]['exp_label']})
    return sorted(out, key=lambda g: -g['n'])


def plot_pitch_roll(exposures, styles, path, *, title):
    """Every exposure at its pitch and off-nominal roll, one symbol per program
    (as on the sky maps), inside Roman's |pitch| <= 36, |roll| <= 15 box."""
    plt = _plt()
    from matplotlib.lines import Line2D
    from matplotlib.patches import Rectangle
    groups = attitude_groups(exposures)
    n_have = sum(g['n'] for g in groups)
    nprog = len(styles)
    ncol = max(1, int(np.ceil(nprog / 24)))
    fig = plt.figure(figsize=(9.5 + 1.6 * ncol, 6.6), facecolor=_SURFACE)
    ax = fig.add_axes([0.08, 0.11, 0.86 * 9.5 / (9.5 + 1.6 * ncol), 0.74], facecolor=_SURFACE)
    ax.grid(True, color=_GRID, lw=0.5)
    ax.set_axisbelow(True)
    ax.tick_params(colors=_MUTED, labelsize=8)
    for sp in ax.spines.values():
        sp.set_color(_GRID)
    ax.add_patch(Rectangle((-PITCH_LIMIT, -ROLL_LIMIT), 2 * PITCH_LIMIT, 2 * ROLL_LIMIT,
                           facecolor=(0.525, 0.714, 0.937, 0.07), edgecolor=_CVZ, lw=1.2,
                           ls='-.', zorder=1))
    ax.axvline(0, color=_MUTED, lw=0.8, ls=':', zorder=1)
    ax.axhline(0, color=_MUTED, lw=0.8, ls=':', zorder=1)
    ax.set_xlim(-PITCH_AXIS, PITCH_AXIS)
    ax.set_ylim(-ROLL_AXIS, ROLL_AXIS)
    ax.text(-PITCH_LIMIT + 0.8, ROLL_LIMIT - 0.6,
            f'Roman limits: |pitch| ≤ {PITCH_LIMIT:g}°, |roll| ≤ {ROLL_LIMIT:g}°',
            color=_CVZ, fontsize=8, va='top', zorder=2)

    # Big markers first (underneath), across programs, as on the sky maps.
    for g in groups:
        color, mk, _ = styles[g['program']]
        if g['outside']:
            ax.scatter(g['x'], g['y'], s=marker_area(g['n']), marker=mk, facecolors='none',
                       edgecolors=color, linewidths=1.0, zorder=3, clip_on=False)
        else:
            ax.scatter(g['x'], g['y'], s=marker_area(g['n']), marker=mk, c=color,
                       edgecolors=_SURFACE, linewidths=0.6, alpha=0.85, zorder=3)
    ax.set_xlabel('pitch (°) = Sun angle − 90°     ← towards the Sun · away from the Sun →',
                  color=_TEXT, fontsize=9)
    ax.set_ylabel('off-nominal roll (°)', color=_TEXT, fontsize=9)

    n_prog = {}
    for g in groups:
        n_prog[g['program']] = n_prog.get(g['program'], 0) + g['n']
    handles = []
    for prog, (color, mk, _) in styles.items():
        if prog in n_prog:
            handles.append(Line2D([], [], ls='', marker=mk, color=color, markersize=6,
                                  markeredgecolor=_SURFACE,
                                  label=f'{prog.lstrip("0") or "0"}  ({n_prog[prog]} exp)'))
    sizes = [Line2D([], [], ls='', marker='o', color=_MUTED, markeredgecolor=_SURFACE,
                    markersize=np.sqrt(marker_area(k)), label=f'{k} exp')
             for k in (1, 10, 100)]
    ax.legend(handles=sizes, loc='upper right', bbox_to_anchor=(1.0, -0.07), ncol=3,
              frameon=False, labelcolor=_TEXT, fontsize=7.5, handletextpad=0.2)
    if handles:
        fig.legend(handles=handles, loc='center right', ncol=ncol, frameon=False,
                   labelcolor=_TEXT, fontsize=7, title='program', title_fontsize=8,
                   handletextpad=0.3, columnspacing=1.0, borderaxespad=0.6)
        fig.legends[-1].get_title().set_color(_INK)
    n_calc = sum(r['pitch_roll_from'] == 'astropy' for r in exposures)
    n_out = sum(g['n'] for g in groups if g['outside'])
    notes = []
    if n_calc:
        notes.append(f'{n_calc} computed from V1 + PA_V3 with astropy\'s Sun (±0.3°)')
    if n_out:
        notes.append(f'{n_out} off the axes (hollow, on the edge)')
    if n_have < len(exposures):
        notes.append(f'{len(exposures) - n_have} without pitch/roll or PA_V3 in their '
                     f'metadata')
    ax.set_title(f'{title} — pitch and roll', color=_INK, fontsize=11, pad=34)
    sub = (f'{n_have} of {len(exposures)} exposures; one marker per program and '
           f'{ATTITUDE_STEP:g}° attitude cell, area grows with exposures')
    ax.text(0.5, 1.012, sub + ('\n' + '; '.join(notes) if notes else ''),
            transform=ax.transAxes, ha='center', va='bottom', color=_TEXT, fontsize=8.5,
            linespacing=1.5)
    fig.savefig(path, dpi=130, facecolor=_SURFACE)
    plt.close(fig)
    _log(f'wrote {path}')


# ---------------------------------------------------------------------------
# Interactive map
# ---------------------------------------------------------------------------

def _js_list(a, nd=4):
    return [None if not np.isfinite(v) else round(float(v), nd) for v in np.asarray(a, float)]


def _plotly_lonlat(lon, lat, broken=False):
    """Frame lon/lat -> plotly geo lon/lat, mirrored so east is to the left."""
    lon = np.asarray(lon, float)
    lat = np.asarray(lat, float)
    x = -wrap180(lon)
    if broken:
        jump = np.abs(np.diff(x)) > 180
        if jump.any():
            idx = np.nonzero(jump)[0] + 1
            x = np.insert(x, idx, np.nan)
            lat = np.insert(lat, idx, np.nan)
    return _js_list(x), _js_list(lat)


def _fmt_range(lo, hi, nd=2):
    if not (np.isfinite(lo) and np.isfinite(hi)):
        return 'n/a'
    return f'{lo:.{nd}f} – {hi:.{nd}f}'


def _hover(f):
    return (f'<b>program {html.escape(f["program"])}</b> · field {f["field"]}<br>'
            f'RA {f["ra"]:.3f}°  Dec {f["dec"]:+.3f}°<br>'
            f'l {f["gal_l"]:.2f}°  b {f["gal_b"]:+.2f}°  ·  λ {f["ecl_lon"]:.2f}°  '
            f'β {f["ecl_lat"]:+.2f}°{"  (CVZ)" if f["in_cvz"] else ""}<br>'
            f'RA range {_fmt_range(f["ra_min"], f["ra_max"])}  ·  '
            f'Dec range {_fmt_range(f["dec_min"], f["dec_max"])}<br>'
            f'{f["n_exposures"]} exposure{"s" if f["n_exposures"] > 1 else ""}, '
            f'{f["n_visits"]} visit{"s" if f["n_visits"] != 1 else ""}'
            + (f' · pass {f["passes"]}' if f['passes'] else '') + '<br>'
            f'{html.escape(f["filters"])}'
            + (f'<br>{f["first_start"][:16]} → {f["last_start"][:16]}'
               if f['first_start'] else '')
            + ('<br><i>V1 pointing (no source table)</i>' if f['pos_from'] == 'v1' else '')
            + ('<br><i>MAST SCA centres</i>' if f['pos_from'] == 'mast' else ''))


def _grid_labels(frame):
    """Text-trace positions for longitude labels along the equator (plotly has no
    tick labels on its sky projections)."""
    ticks = np.arange(-150, 181, 30)          # map longitude (mirrored)
    lon_lab = (-ticks) % 360                  # the sky longitude shown there
    text = ([f'{int(t // 15)}h' for t in lon_lab] if frame == 'equatorial'
            else [f'{int(t)}°' for t in lon_lab])
    lat = [-60, -30, 30, 60]
    return {'lon': [float(t) for t in ticks] + [0.0] * len(lat),
            'lat': [-3.0] * len(ticks) + [float(b) for b in lat],
            'text': text + [f'{b:+d}°' for b in lat]}


def build_plotly(fields, styles, curves, *, title):
    """(traces, per-frame lon/lat updates, layout) as JSON-ready structures."""
    traces = []
    frame_lon = {fr: [] for fr in FRAMES}
    frame_lat = {fr: [] for fr in FRAMES}
    frame_text = {fr: [] for fr in FRAMES}

    def add(trace, coords, text=None):
        traces.append(trace)
        for fr in FRAMES:
            lon, lat = coords[fr]
            frame_lon[fr].append(lon)
            frame_lat[fr].append(lat)
            frame_text[fr].append(text[fr] if text else trace.get('text'))

    curve_style = {'plane': dict(color=_PLANE, width=1.6, dash='solid'),
                   'band': dict(color=_PLANE, width=0.8, dash='dot'),
                   'ecliptic': dict(color=_ECLIPTIC, width=1.0, dash='dash'),
                   'cvz': dict(color=_CVZ, width=1.6, dash='dashdot')}
    groups = {'plane': 'galactic plane', 'band': f'|b| = {GAL_BAND:g}°',
              'ecliptic': 'ecliptic', 'cvz': f'CVZ edge |β| = {CVZ_ECL_LAT:g}°'}
    seen = set()
    for c in curves:
        coords = {fr: _plotly_lonlat(*c['frames'][fr], broken=True) for fr in FRAMES}
        add({'type': 'scattergeo', 'mode': 'lines', 'name': groups[c['kind']],
             'legendgroup': c['kind'], 'showlegend': c['kind'] not in seen,
             'line': curve_style[c['kind']], 'hoverinfo': 'name', 'opacity': 0.85,
             'legendrank': 10,
             'lon': coords['equatorial'][0], 'lat': coords['equatorial'][1]}, coords)
        seen.add(c['kind'])

    gl = {fr: _grid_labels(fr) for fr in FRAMES}
    add({'type': 'scattergeo', 'mode': 'text', 'name': 'grid labels', 'showlegend': False,
         'hoverinfo': 'skip', 'textfont': {'color': _MUTED, 'size': 10},
         'lon': gl['equatorial']['lon'], 'lat': gl['equatorial']['lat'],
         'text': gl['equatorial']['text']},
        {fr: (gl[fr]['lon'], gl[fr]['lat']) for fr in FRAMES},
        {fr: gl[fr]['text'] for fr in FRAMES})

    keys = {'equatorial': ('ra', 'dec'), 'galactic': ('gal_l', 'gal_b'),
            'ecliptic': ('ecl_lon', 'ecl_lat')}
    by_prog = {}
    for f in fields:
        by_prog.setdefault(f['program'], []).append(f)
    # Programs with the most exposures are drawn first (underneath); the legend
    # keeps program order through legendrank.
    rank = {p: i for i, p in enumerate(styles)}
    for prog in sorted(by_prog, key=lambda p: -sum(f['n_exposures'] for f in by_prog[p])):
        color, _, mk = styles[prog]
        fs = sorted(by_prog[prog], key=lambda f: -f['n_exposures'])
        coords = {fr: _plotly_lonlat([f[keys[fr][0]] for f in fs],
                                     [f[keys[fr][1]] for f in fs]) for fr in FRAMES}
        n = np.array([f['n_exposures'] for f in fs])
        name = prog.lstrip('0') or '0'
        add({'type': 'scattergeo', 'mode': 'markers',
             'name': f'{name} ({n.sum()} exp)', 'legendgroup': f'p{prog}',
             'legendrank': 1000 + rank[prog],
             'marker': {'symbol': mk, 'color': color, 'opacity': 0.85,
                        'size': _js_list(np.minimum(6 + 2.5 * np.sqrt(n), 34), 1),
                        'line': {'color': _SURFACE, 'width': 1}},
             'text': [_hover(f) for f in fs], 'hoverinfo': 'text',
             'lon': coords['equatorial'][0], 'lat': coords['equatorial'][1]}, coords)

    axis = {'showgrid': True, 'gridcolor': _GRID, 'gridwidth': 0.5, 'dtick': 30}
    layout = {
        'title': {'text': f'{html.escape(title)} — equatorial (RA, Dec), east left',
                  'font': {'color': _INK, 'size': 16}},
        'paper_bgcolor': _SURFACE, 'plot_bgcolor': _SURFACE,
        'font': {'color': _TEXT},
        'margin': {'l': 10, 'r': 10, 't': 60, 'b': 10},
        'legend': {'font': {'color': _TEXT, 'size': 11}, 'itemsizing': 'constant',
                   'bgcolor': 'rgba(0,0,0,0)', 'groupclick': 'togglegroup'},
        'hoverlabel': {'bgcolor': '#2c2c2a', 'bordercolor': _GRID,
                       'font': {'color': _INK, 'size': 12}},
        'geo': {'projection': {'type': 'mollweide'}, 'showland': False,
                'showcoastlines': False, 'showcountries': False, 'showlakes': False,
                'showocean': False, 'showframe': True, 'framecolor': _TEXT,
                'bgcolor': _SURFACE, 'lonaxis': axis, 'lataxis': axis},
    }
    updates = {fr: {'lon': frame_lon[fr], 'lat': frame_lat[fr], 'text': frame_text[fr]}
               for fr in FRAMES}
    return traces, updates, layout


def _hover_attitude(g):
    return (f'<b>program {html.escape(g["program"])}</b> · {g["n"]} exposure'
            f'{"s" if g["n"] > 1 else ""}<br>'
            f'pitch {g["pitch"]:+.2f}°  roll {g["roll"]:+.2f}°'
            + (' (astropy Sun)' if g['astropy'] else '') + '<br>'
            f'{html.escape(g["filters"])}<br>e.g. {html.escape(g["label"])}'
            + (f'<br>{g["first_start"][:16]} → {g["last_start"][:16]}'
               if g['first_start'] else ''))


def build_plotly_pitch_roll(exposures, styles):
    """(traces, layout) for the pitch/roll scatter; ([], None) without data."""
    groups = attitude_groups(exposures)
    if not groups:
        return [], None
    by_prog = {}
    for g in groups:
        by_prog.setdefault(g['program'], []).append(g)
    rank = {p: i for i, p in enumerate(styles)}
    traces = []
    for prog in sorted(by_prog, key=lambda p: -sum(g['n'] for g in by_prog[p])):
        color, _, mk = styles[prog]
        gs = by_prog[prog]
        n = np.array([g['n'] for g in gs])
        traces.append({'type': 'scatter', 'mode': 'markers',
                       'name': f'{prog.lstrip("0") or "0"} ({n.sum()} exp)',
                       'legendrank': 1000 + rank[prog],
                       'x': _js_list([g['pitch'] for g in gs], 3),
                       'y': _js_list([g['roll'] for g in gs], 3),
                       'text': [_hover_attitude(g) for g in gs], 'hoverinfo': 'text',
                       'marker': {'symbol': mk, 'color': color, 'opacity': 0.85,
                                  'size': _js_list(np.minimum(6 + 2.5 * np.sqrt(n), 34), 1),
                                  'line': {'color': _SURFACE, 'width': 1}}})
    n_out = sum(g['n'] for g in groups if g['outside'])
    axis = {'gridcolor': _GRID, 'zerolinecolor': _MUTED, 'color': _TEXT}
    layout = {
        'title': {'text': f'Pitch and roll — one marker per program and {ATTITUDE_STEP:g}° '
                          f'attitude cell, size grows with exposures'
                          + (f' ({n_out} off the axes: zoom out)' if n_out else ''),
                  'font': {'color': _INK, 'size': 16}},
        'paper_bgcolor': _SURFACE, 'plot_bgcolor': _SURFACE, 'font': {'color': _TEXT},
        'margin': {'l': 60, 'r': 10, 't': 60, 'b': 50},
        'xaxis': {**axis, 'range': [-PITCH_AXIS, PITCH_AXIS],
                  'title': 'pitch (°) = Sun angle − 90°   ← towards the Sun · away →'},
        'yaxis': {**axis, 'range': [-ROLL_AXIS, ROLL_AXIS], 'title': 'off-nominal roll (°)'},
        'legend': {'font': {'color': _TEXT, 'size': 11}, 'bgcolor': 'rgba(0,0,0,0)',
                   'itemsizing': 'constant'},
        'hoverlabel': {'bgcolor': '#2c2c2a', 'bordercolor': _GRID,
                       'font': {'color': _INK, 'size': 12}},
        'shapes': [{'type': 'rect', 'x0': -PITCH_LIMIT, 'x1': PITCH_LIMIT,
                    'y0': -ROLL_LIMIT, 'y1': ROLL_LIMIT, 'layer': 'below',
                    'line': {'color': _CVZ, 'width': 1.2, 'dash': 'dashdot'},
                    'fillcolor': 'rgba(134,182,239,0.07)'}],
        'annotations': [{'x': -PITCH_LIMIT + 0.8, 'y': ROLL_LIMIT - 0.6, 'xanchor': 'left',
                         'yanchor': 'top', 'showarrow': False,
                         'text': f'Roman limits: |pitch| ≤ {PITCH_LIMIT:g}°, '
                                 f'|roll| ≤ {ROLL_LIMIT:g}°',
                         'font': {'color': _CVZ, 'size': 11}}],
    }
    return traces, layout


_HTML = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>__TITLE__</title>
<script src="__PLOTLY__"></script>
<style>
  body { background: #0d0d0d; color: #c3c2b7; font: 14px system-ui, sans-serif; margin: 0; }
  #bar { display: flex; gap: 18px; align-items: center; flex-wrap: wrap;
         padding: 10px 16px; background: #1a1a19; border-bottom: 1px solid #383835; }
  #bar label { color: #898781; margin-right: 4px; }
  button { background: #2c2c2a; color: #c3c2b7; border: 1px solid #383835;
           border-radius: 4px; padding: 4px 10px; cursor: pointer; font: inherit; }
  button.on { background: #3987e5; color: #fff; border-color: #3987e5; }
  #map { width: 100%; height: 78vh; }
  #note { padding: 6px 16px; color: #898781; font-size: 12px; }
  table { border-collapse: collapse; margin: 8px 16px 24px; font-size: 13px; }
  th, td { padding: 3px 10px; text-align: right; border-bottom: 1px solid #2c2c2a; }
  th { color: #fff; font-weight: 600; } td.l, th.l { text-align: left; }
  details { padding: 0 16px; } summary { cursor: pointer; padding: 6px 0; color: #fff; }
</style>
</head>
<body>
<div id="bar">
  <span><label>Coordinates</label>
    <button data-frame="equatorial" class="on">Equatorial</button>
    <button data-frame="galactic">Galactic</button>
    <button data-frame="ecliptic">Ecliptic</button></span>
  <span><label>Projection</label>
    <button data-proj="mollweide" class="on">Mollweide</button>
    <button data-proj="aitoff">Aitoff</button>
    <button data-proj="orthographic">Globe</button></span>
  <span><label>Overlay CSV (ra, dec[, name] in deg)</label>
    <input type="file" id="overlay" accept=".csv,.txt"></span>
</div>
<div id="map"></div>
<div id="note">__NOTE__</div>
<details open><summary>Programs</summary>
__TABLE__
</details>
<div id="pr" style="width: 100%; height: 70vh"></div>
<script>
const PR_TRACES = __PR_TRACES__;
if (PR_TRACES.length) {
  Plotly.newPlot('pr', PR_TRACES, __PR_LAYOUT__, {responsive: true, scrollZoom: true});
} else {
  document.getElementById('pr').style.display = 'none';
}
</script>
<script>
const TRACES = __TRACES__;
const UPDATES = __UPDATES__;
const LAYOUT = __LAYOUT__;
const FRAME_TITLE = {equatorial: 'equatorial (RA, Dec)', galactic: 'galactic (l, b)',
                     ecliptic: 'ecliptic (λ, β)'};
const BASE_TITLE = __BASE_TITLE__;
let frame = 'equatorial';
const NBASE = TRACES.length;   // Plotly appends added traces to this same array
let overlay = null;   // {ra: [], dec: [], name: []}
Plotly.newPlot('map', TRACES, LAYOUT, {responsive: true, scrollZoom: true});

// ICRS -> galactic / ecliptic for overlay points (J2000 rotation matrices;
// the ecliptic is the mean J2000 ecliptic, within ~0.01 deg of the map's).
const R_GAL = [[-0.0548755604, -0.8734370902, -0.4838350155],
               [ 0.4941094279, -0.4448296300,  0.7469822445],
               [-0.8676661490, -0.1980763734,  0.4559837762]];
const EPS = 23.4392911 * Math.PI / 180;
const R_ECL = [[1, 0, 0], [0, Math.cos(EPS), Math.sin(EPS)], [0, -Math.sin(EPS), Math.cos(EPS)]];
function rot(M, ra, dec) {
  const a = ra * Math.PI / 180, d = dec * Math.PI / 180;
  const v = [Math.cos(d) * Math.cos(a), Math.cos(d) * Math.sin(a), Math.sin(d)];
  const w = M.map(r => r[0] * v[0] + r[1] * v[1] + r[2] * v[2]);
  let lon = Math.atan2(w[1], w[0]) * 180 / Math.PI;
  return [lon, Math.asin(Math.max(-1, Math.min(1, w[2]))) * 180 / Math.PI];
}
function toMap(lon) { lon = ((lon % 360) + 360) % 360; return lon > 180 ? 360 - lon : -lon; }
function overlayCoords(fr) {
  return overlay.ra.map((ra, i) => {
    const dec = overlay.dec[i];
    const ll = fr === 'equatorial' ? [ra, dec] : rot(fr === 'galactic' ? R_GAL : R_ECL, ra, dec);
    return [toMap(ll[0]), ll[1]];
  });
}
function showFrame(fr) {
  frame = fr;
  const u = UPDATES[fr];
  Plotly.restyle('map', {lon: u.lon, lat: u.lat, text: u.text}, [...u.lon.keys()]);
  if (overlay) {
    const c = overlayCoords(fr);
    Plotly.restyle('map', {lon: [c.map(p => p[0])], lat: [c.map(p => p[1])]}, [NBASE]);
  }
  Plotly.relayout('map', {'title.text': BASE_TITLE + ' — ' + FRAME_TITLE[fr] + ', east left'});
}
document.querySelectorAll('[data-frame]').forEach(b => b.onclick = () => {
  document.querySelectorAll('[data-frame]').forEach(x => x.classList.toggle('on', x === b));
  showFrame(b.dataset.frame);
});
document.querySelectorAll('[data-proj]').forEach(b => b.onclick = () => {
  document.querySelectorAll('[data-proj]').forEach(x => x.classList.toggle('on', x === b));
  Plotly.relayout('map', {'geo.projection.type': b.dataset.proj});
});
document.getElementById('overlay').onchange = ev => {
  const file = ev.target.files[0];
  if (!file) return;
  file.text().then(txt => {
    const lines = txt.split(/\\r?\\n/).filter(l => l.trim() && !l.startsWith('#'));
    const head = lines[0].split(',').map(s => s.trim().toLowerCase());
    const ir = head.findIndex(h => ['ra', 'ra_deg', 'raj2000'].includes(h));
    const id = head.findIndex(h => ['dec', 'dec_deg', 'dej2000', 'decj2000'].includes(h));
    const inm = head.findIndex(h => ['name', 'target', 'label', 'id'].includes(h));
    if (ir < 0 || id < 0) { alert('Need ra and dec columns (degrees)'); return; }
    overlay = {ra: [], dec: [], name: []};
    for (const l of lines.slice(1)) {
      const c = l.split(',');
      const ra = parseFloat(c[ir]), dec = parseFloat(c[id]);
      if (isFinite(ra) && isFinite(dec)) {
        overlay.ra.push(ra); overlay.dec.push(dec);
        overlay.name.push((inm >= 0 ? c[inm] : '') + ' (' + ra.toFixed(3) + ', '
                          + dec.toFixed(3) + ')');
      }
    }
    const c = overlayCoords(frame);
    const tr = {type: 'scattergeo', mode: 'markers', name: file.name,
                lon: c.map(p => p[0]), lat: c.map(p => p[1]), text: overlay.name,
                hoverinfo: 'text', legendrank: 5000,
                marker: {symbol: 'cross-thin-open', size: 10,
                line: {color: '#ffffff', width: 1.5}, color: '#ffffff'}};
    const gd = document.getElementById('map');
    if (gd.data.length > NBASE) Plotly.deleteTraces('map', NBASE);
    Plotly.addTraces('map', tr);
  });
};
</script>
</body>
</html>
"""


def _table_html(programs, styles):
    sym = {'o': '●', 's': '■', 'D': '◆', '^': '▲', 'v': '▼', 'p': '⬟', 'h': '⬢', 'X': '✖',
           '*': '★'}
    head = ('<tr><th class="l">program</th><th>fields</th><th>exposures</th>'
            '<th class="l">filters</th><th class="l">first</th><th class="l">last</th>'
            '<th>in CVZ</th><th>min |b|</th></tr>')
    rows = []
    for p in programs:
        color, mk, _ = styles[p['program']]
        rows.append(
            f'<tr><td class="l"><span style="color:{color}">{sym.get(mk, "●")}</span> '
            f'{html.escape(p["program"])}</td><td>{p["n_fields"]}</td>'
            f'<td>{p["n_exposures"]}</td><td class="l">{html.escape(p["filters"])}</td>'
            f'<td class="l">{html.escape(p["first_start"][:16])}</td>'
            f'<td class="l">{html.escape(p["last_start"][:16])}</td>'
            f'<td>{100 * p["frac_in_cvz"]:.0f}%</td><td>{p["min_abs_gal_b"]:.1f}°</td></tr>')
    return f'<table>{head}{"".join(rows)}</table>'


def write_html(fields, programs, styles, curves, path, *, title, bin_deg, exposures=()):
    traces, updates, layout = build_plotly(fields, styles, curves, title=title)
    pr_traces, pr_layout = build_plotly_pitch_roll(exposures, styles)
    n_exp = sum(p['n_exposures'] for p in programs)
    note = (f'{len(programs)} programs, {len(fields)} fields, {n_exp} exposures. '
            f'One marker per field (exposures of a program within {bin_deg:g}° of the '
            f'field\'s first exposure); marker size grows with the number of exposures. '
            f'Click a legend entry to hide a program, double-click to show only it. '
            f'Drag to pan, scroll to zoom; on the globe, drag to rotate. '
            f'Pitch/roll of every exposure below the program table.')
    out = (_HTML.replace('__TITLE__', html.escape(title))
           .replace('__PLOTLY__', PLOTLY_JS)
           .replace('__NOTE__', html.escape(note))
           .replace('__TABLE__', _table_html(programs, styles))
           .replace('__BASE_TITLE__', json.dumps(html.escape(title)))
           .replace('__PR_TRACES__', json.dumps(pr_traces, separators=(',', ':')))
           .replace('__PR_LAYOUT__', json.dumps(pr_layout, separators=(',', ':')))
           .replace('__TRACES__', json.dumps(traces, separators=(',', ':')))
           .replace('__UPDATES__', json.dumps(updates, separators=(',', ':')))
           .replace('__LAYOUT__', json.dumps(layout, separators=(',', ':'))))
    with open(path, 'w', encoding='utf-8') as f:
        f.write(out)
    _log(f'wrote {path}')


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def build_parser():
    ap = argparse.ArgumentParser(
        prog='roman-sky',
        description='All-sky map of where every program in a roman-phot output folder '
                    'points, in equatorial, galactic and ecliptic coordinates, with the '
                    'galactic plane and the Roman CVZ marked.',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument('root', nargs='?', default=None, metavar='ROOT',
                    help='roman-phot output root holding one folder per program '
                         '(default: output_root from config.ini, as roman-phot)')
    ap.add_argument('--programs', default=None,
                    help='Comma-separated programs to include, e.g. 1043,1062 (default: all)')
    ap.add_argument('--bin-deg', type=float, default=2.0,
                    help='Exposures of one program within this many degrees of a field\'s '
                         'first exposure share one marker')
    ap.add_argument('--positions', choices=('auto', 'mast', 'sources', 'v1'), default='auto',
                    help='auto: centre and range of each exposure\'s sources from the src_* '
                         'columns of its metadata CSV; older outputs without them: the SCA '
                         'centres in MAST (one query per program, no darks, cached), their '
                         'source table only where MAST has no pointing. mast: MAST for every '
                         'exposure. sources: src_* columns, else the source table (cached), '
                         'no MAST. v1: only the V1 pointing (~0.6 deg off the WFI centre, no '
                         'range). Exposures without a footprint fall back to V1')
    ap.add_argument('--workers', type=int, default=8,
                    help='Threads reading exposure folders (helps on S3 / network mounts)')
    ap.add_argument('--no-cache', action='store_true',
                    help='Query MAST and re-read source tables again instead of using '
                         '{name}_mast_cache.csv / {name}_positions_cache.csv from the last run')
    ap.add_argument('--frames', default=','.join(FRAMES),
                    help='PNG maps to draw, from ' + ','.join(FRAMES))
    ap.add_argument('--no-html', action='store_true', help='Skip the interactive HTML map')
    ap.add_argument('--no-labels', action='store_true',
                    help='No program numbers next to the markers on the PNGs')
    ap.add_argument('--out-dir', default=None,
                    help='Output folder (default: ROOT/analysis/sky)')
    ap.add_argument('--name', default='sky', help='File prefix')
    ap.add_argument('--title', default=None, help='Plot title (default: the ROOT folder name)')
    return ap


@roman_cmdlog.logged('roman-sky')
def main(argv=None):
    args = build_parser().parse_args(argv)
    root = args.root
    if root is None:
        from roman_phot import load_config
        root = load_config()
    root = os.path.abspath(os.path.expanduser(root))
    if not os.path.isdir(root):
        raise SystemExit(f'[roman_sky] {root} is not a folder')
    frames = [f.strip() for f in args.frames.split(',') if f.strip()]
    bad = set(frames) - set(FRAMES)
    if bad:
        raise SystemExit(f'[roman_sky] unknown frame(s) {",".join(sorted(bad))}; '
                         f'choose from {",".join(FRAMES)}')

    out_dir = args.out_dir or os.path.join(root, 'analysis', 'sky')
    cache_path = os.path.join(out_dir, f'{args.name}_positions_cache.csv')
    mast_cache_path = os.path.join(out_dir, f'{args.name}_mast_cache.csv')
    cache = {} if args.no_cache else load_cache(cache_path)
    mast_cache = {} if args.no_cache else load_mast_cache(mast_cache_path)
    n_mast_cached = len(mast_cache)
    exposures = scan(root, args.programs, args.positions, workers=args.workers, cache=cache,
                     mast_cache=mast_cache)
    if not exposures:
        _log(f'no program folders with exposure output under {root}')
        return 1
    fields = bin_fields(exposures, args.bin_deg)
    programs = program_summary(fields)
    styles = program_styles([p['program'] for p in programs])
    n_v1 = sum(r['pos_from'] == 'v1' for r in exposures)
    _log(f'{len(programs)} programs, {len(exposures)} exposures, {len(fields)} fields'
         + (f' ({n_v1} exposures placed by V1 pointing)' if n_v1 else ''))

    os.makedirs(out_dir, exist_ok=True)
    if len(mast_cache) > n_mast_cached:
        save_mast_cache(mast_cache, mast_cache_path)
    n_mast = sum(r['fp_source'] == 'mast' for r in exposures)
    if n_mast:
        _log(f'{n_mast} exposure(s)'
             + (' without src_* columns in their metadata' if args.positions == 'auto' else '')
             + f': footprint of the 18 SCAs from the MAST pointing, cached in '
             f'{mast_cache_path}')
    n_tab = sum(r['fp_source'] == 'tables' for r in exposures)
    if n_tab:
        save_cache(cache, cache_path)
        _log(f'{n_tab} exposure(s) without src_* columns in their metadata'
             + (' or a MAST pointing' if args.positions == 'auto' else '')
             + f': footprint from their source tables, cached in {cache_path}')
    out = lambda s: os.path.join(out_dir, f'{args.name}_{s}')     # noqa: E731
    title = args.title or os.path.basename(root.rstrip('/')) or root

    write_csv(exposures, out('exposures.csv'),
              ['program', 'exp_label', 'visit_id', 'exposure', 'pass', 'observation', 'filter',
               'exp_start', 'ra', 'dec', 'ra_min', 'ra_max', 'dec_min', 'dec_max',
               'radius_deg', 'gal_l', 'gal_b', 'ecl_lon', 'ecl_lat', 'ra_v1', 'dec_v1',
               'pa_v3', 'pitch_deg', 'roll_deg', 'pitch_roll_from', 'n_sources', 'pos_from',
               'sca_shift_arcsec'])
    write_csv(fields, out('fields.csv'),
              ['program', 'field', 'ra', 'dec', 'ra_min', 'ra_max', 'dec_min', 'dec_max',
               'gal_l', 'gal_b', 'ecl_lon', 'ecl_lat', 'in_cvz', 'n_exposures', 'n_visits',
               'filters', 'passes', 'first_start', 'last_start', 'pos_from'])
    write_csv(programs, out('programs.csv'))

    curves = reference_curves()
    for fr in frames:
        plot_frame(fields, styles, curves, fr, out(f'{fr}.png'), title=title,
                   labels=not args.no_labels)
    if any(np.isfinite(r['pitch_deg']) for r in exposures):
        plot_pitch_roll(exposures, styles, out('pitch_roll.png'), title=title)
    else:
        _log('no exposure has pitch/roll (metadata from roman-phot with roman_opup_tools, '
             'or pa_v3_deg): pitch/roll plot skipped')
    if not args.no_html:
        write_html(fields, programs, styles, curves, out('map.html'), title=title,
                   bin_deg=args.bin_deg, exposures=exposures)
    return 0


if __name__ == '__main__':
    sys.exit(main())
