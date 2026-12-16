#!/usr/bin/env python
"""What Roman WFI observed recently: a MAST watchdog with a weekly Markdown log.

`roman-mast-watch` asks MAST every `--interval` minutes which Roman WFI
exposures started in the last `--days` days and keeps a small state file, so
each poll reports only what it has not seen before. Visits are shown in
groups: the visits of one program segment (same program, execution plan, pass
and segment in the visit ID) on one field (within 1 deg); a wavefront or
mapping program makes dozens of one-exposure visits an hour. For every group
it writes:

  - when and what: program, title, PI, exposure types, filters, number of
    visits and exposures and their exposure times, first and last start time,
    when it first showed up on MAST, and the list of visits;
  - where: field center (RA/Dec, galactic l/b), PA_V3 and the Sun angle
    (pitch and roll as well when roman_opup_tools is installed), with a link
    to Aladin Lite;
  - a DSS2 color picture of the sky around the field (CDS hips2fits) with the
    18 SCAs of every pointing drawn on it;
  - a picture from MAST's own L3 previews (in the filter with the most
    tiles, `--l3-filters` for more): MAST makes a small PNG (`_thumb.png`,
    256 px, or `_preview.png`, 1080 px) of every L3 skycell tile
    (`p_visit_coadd`), so pasting them on their skycell grid gives an image of
    the field without downloading any science data (~8-35 MB of PNGs per
    group). L3 tiles reach MAST a day or more after the L2 files, so groups
    without them are checked again on later polls.

Everything goes into one Markdown page per ISO week of observation, newest
group on top, with the pictures beside it, plus an index of the weeks:

    <out>/README.md                  index: one line per week
    <out>/2026-W50/README.md         that week's programs and groups
    <out>/2026-W50/img/*.png         DSS and L3 pictures
    <out>/state.json                 what has been seen (delete it to start over)
    <out>/cache/                     DSS cutouts and MAST previews

Each week starts a new page; pages of earlier weeks are rewritten only when
MAST delivers more data for them.

MAST is queried anonymously (Roman data are public). One row per exposure is
enough (detector WFI01), so a week of data is one query of a few hundred to a
few thousand rows (~30 s). Darks and lamp flats are listed without pictures.

Usage
-----
    roman-mast-watch --out ~/roman-watch                 # poll every 30 min, forever
    roman-mast-watch --out ~/roman-watch --once          # one poll (cron, tests)
    roman-mast-watch --out ~/roman-watch --once --days 14   # backfill two weeks
    roman-mast-watch --out ~/roman-watch --programs 1084,1043 --interval 60
    roman-mast-watch --out ~/roman-watch --once --l3-size preview   # sharper L3
    roman-mast-watch --out ~/roman-watch --rebuild       # rewrite the pages from
                                                         # state.json, no MAST
"""

import argparse
import datetime as dt
import hashlib
import html
import json
import math
import os
import threading
import re
import sys
import time
import urllib.parse
from concurrent.futures import ThreadPoolExecutor

import numpy as np

import roman_cmdlog


# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------

# One row per exposure: this SCA's row carries the V1 pointing and PA_V3 of
# the whole exposure (as roman-sky's MAST lookup).
PROBE_DETECTOR = 'WFI01'
EXPOSURE_COLUMNS = [
    'fileSetName', 'program', 'visit_id', 'optical_element', 'exposure_type',
    'exposure_time', 'exposure_start_time', 'ra', 'dec', 'ra_v1', 'dec_v1', 'pa_v3',
    'program_title', 'investigator_name', 'target_aperture', 'filedate',
]
COADD_COLUMNS = ['fileSetName', 'optical_element', 'skycell_name', 'x_ref', 'y_ref',
                 'pixel_scale_ref', 'image_shape', 'ra', 'dec']
# Exposure types with no sky in them: listed, no pictures.
NO_SKY_TYPES = ('WFI_DARK', 'WFI_FLAT')
# Exposure types MAST makes L3 visit coadds for (spectra: none).
L3_TYPES = ('WFI_IMAGE', 'WFI_WFSC')
# Visits of one program segment are split into fields this far apart.
FIELD_DEG = 1.0

MAST_RETRIEVE = 'https://mast.stsci.edu/search/roman/api/v0.1/retrieve_product?product_name='
HIPS2FITS = ('https://alasky.cds.unistra.fr/hips-image-services/hips2fits',
             'https://alaskybis.cds.unistra.fr/hips-image-services/hips2fits')
DSS_HIPS = 'CDS/P/DSS2/color'
ALADIN = 'https://aladin.cds.unistra.fr/AladinLite/'

STATE_VERSION = 1
KEEP_WEEKS = 8          # visits older than this many weeks are dropped from state.json

VERBOSE = True


def _log(msg):
    if VERBOSE:
        print(f'[roman-mast-watch {dt.datetime.now(dt.timezone.utc):%H:%M:%S}] {msg}',
              flush=True)


def _now():
    return dt.datetime.now(dt.timezone.utc)


def _iso(t):
    return t.strftime('%Y-%m-%dT%H:%M:%SZ')


def parse_time(s):
    """MAST time string ('2026-12-08T19:31:31.4440000', maybe with a space or a
    'Z') -> aware UTC datetime, or None."""
    s = str(s or '').strip().replace(' ', 'T').rstrip('Z')
    if not s or s in ('--', 'None'):
        return None
    s = re.sub(r'(\.\d{6})\d+$', r'\1', s)          # Python takes at most 6 digits
    try:
        t = dt.datetime.fromisoformat(s)
    except ValueError:
        return None
    return t if t.tzinfo else t.replace(tzinfo=dt.timezone.utc)


def iso_week(t):
    """'2026-W50' for a datetime (ISO week: Monday to Sunday)."""
    y, w, _ = t.isocalendar()
    return f'{y}-W{w:02d}'


def week_bounds(week):
    """(Monday, Sunday) dates of an ISO week 'YYYY-Www'."""
    y, w = int(week[:4]), int(week[6:])
    monday = dt.date.fromisocalendar(y, w, 1)
    return monday, monday + dt.timedelta(days=6)


# ---------------------------------------------------------------------------
# MAST
# ---------------------------------------------------------------------------

def connect(login=False):
    """MastMissions session for Roman: anonymous (public data) unless `login`,
    which uses roman_mast.connect() and its MAST_API_TOKEN (proprietary data)."""
    import roman_mast as rm
    if login:
        return rm.connect()
    from astroquery.mast import MastMissions
    return MastMissions(mission='roman')


def query_exposures(missions, days, programs=None):
    """One MAST row per exposure (detector WFI01) that started in the last
    `days` days, as an astropy Table (one query per program if `programs`)."""
    import roman_mast as rm
    from astropy.table import vstack
    verbose, rm.VERBOSE = rm.VERBOSE, False
    try:
        pieces = []
        for prog in (programs or [None]):
            res = rm.list_data(program=prog, sca_only=True, detector=PROBE_DETECTOR,
                               kinds=['cal'], columns=EXPOSURE_COLUMNS, days=days,
                               missions=missions)
            pieces.append(res.results)
    finally:
        rm.VERBOSE = verbose
    pieces = [p for p in pieces if p is not None and len(p)]
    if not pieces:
        return None
    return pieces[0] if len(pieces) == 1 else vstack(pieces, join_type='outer',
                                                     metadata_conflicts='silent')


_COADD_RE = re.compile(r'^r(?P<program>\d{5})_p_v(?P<visit14>\d{14})_(?P<skycell>[^_]+)_')


def coadd_fileset_pattern(visit_ids):
    """MAST fileSetName wildcard matching the L3 tiles of all `visit_ids` (one
    program): r{program:05}_p_v{longest common prefix of the visit14s}*."""
    v14 = [v[5:] for v in visit_ids]
    prefix = os.path.commonprefix(v14)
    return f'r{visit_ids[0][:5]}_p_v{prefix}*'


MAX_VISIT_SEARCHES = 12   # per group, when one search for all its visits hits the row cap


def query_coadd_tiles(missions, visit_ids):
    """L3 skycell tiles (p_visit_coadd rows) of the given visits (one program),
    as dicts (fileset, visit_id, filter, skycell, x_ref, y_ref, nx, ny,
    pixel_scale, ra, dec). One MAST search (~3 s); tiles of other visits that
    match the wildcard are dropped. If that search hits MAST's 5000-row cap
    (dozens of visits on one field), one search per visit instead, latest
    visit first, at most MAX_VISIT_SEARCHES (the latest tile per skycell is
    the one shown anyway)."""
    import warnings
    import roman_mast as rm

    def search(vids):
        import logging
        aq = logging.getLogger('astroquery')     # NoResults/MaxResults come through this
        old_level = aq.level                     # logger, not `warnings`
        aq.setLevel(logging.ERROR)
        try:
          with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            return rm._query_criteria_retry(missions, product_type='p_visit_coadd',
                                            fileSetName=coadd_fileset_pattern(vids),
                                            select_cols=COADD_COLUMNS)
        finally:
            aq.setLevel(old_level)

    t = search(visit_ids)
    rows = list(t) if t is not None else []
    if len(rows) >= rm._MAST_ROW_CAP and len(visit_ids) > 1:
        _log(f'L3 search for {len(visit_ids)} visits hit the {rm._MAST_ROW_CAP}-row cap: '
             f'one search per visit, latest {MAX_VISIT_SEARCHES}')
        rows = []
        for vid in list(reversed(visit_ids))[:MAX_VISIT_SEARCHES]:
            t = search([vid])
            rows += list(t) if t is not None else []
    return _coadd_rows_to_tiles(rows, visit_ids)


def _coadd_rows_to_tiles(rows, visit_ids):
    want = set(visit_ids)
    tiles = []
    for row in rows:
        rec = {k: _cell(row, k) for k in COADD_COLUMNS}
        m = _COADD_RE.match(str(rec['fileSetName'] or ''))
        if not m or m['program'] + m['visit14'] not in want:
            continue
        try:
            shape = json.loads(str(rec['image_shape']))
        except (TypeError, ValueError):
            shape = [5000, 5000]
        if rec['x_ref'] is None or rec['y_ref'] is None:
            continue
        tiles.append({'fileset': str(rec['fileSetName']),
                      'visit_id': m['program'] + m['visit14'],
                      'filter': str(rec['optical_element'] or '').upper(),
                      'skycell': str(rec['skycell_name'] or m['skycell']),
                      'x_ref': float(rec['x_ref']), 'y_ref': float(rec['y_ref']),
                      'pixel_scale': float(rec['pixel_scale_ref'] or 0.055 / 3600),
                      'ny': int(shape[0]), 'nx': int(shape[1]),
                      'ra': _num(rec['ra']), 'dec': _num(rec['dec'])})
    return tiles


def _cell(row, name):
    """Value of column `name` in an astropy Row; None when missing or masked."""
    if name not in row.colnames:
        return None
    v = row[name]
    if np.ma.is_masked(v):
        return None
    if isinstance(v, bytes):
        v = v.decode()
    if isinstance(v, np.generic):
        v = v.item()
    return v


def _num(v):
    try:
        f = float(v)
    except (TypeError, ValueError):
        return None
    return f if math.isfinite(f) else None


def _download(url, path, timeout=60, attempts=3):
    """Fetch `url` into `path` (cached: skipped when the file exists)."""
    import requests
    if os.path.exists(path) and os.path.getsize(path) > 0:
        return path
    os.makedirs(os.path.dirname(path), exist_ok=True)
    err = None
    for i in range(attempts):
        try:
            r = requests.get(url, timeout=timeout)
            if r.status_code == 200 and r.content:
                tmp = f'{path}.{os.getpid()}.part'
                with open(tmp, 'wb') as f:
                    f.write(r.content)
                os.replace(tmp, path)
                return path
            err = f'HTTP {r.status_code}'
            if r.status_code == 404:
                break
        except Exception as exc:          # noqa: BLE001 - network: retry, then report
            err = f'{type(exc).__name__}: {exc}'
        time.sleep(2 * (i + 1))
    raise RuntimeError(f'download failed ({err}): {url}')


# ---------------------------------------------------------------------------
# Visits from MAST rows
# ---------------------------------------------------------------------------

_FILESET_RE = re.compile(
    r'r(?P<visit_id>\d{19})_(?P<exposure>\d{4})_wfi(?P<sca>\d{2})_(?P<filter>\w+)')


def visits_from_table(table):
    """{visit_id: visit} from per-exposure MAST rows (one SCA per exposure).

    A visit: program, title, PI and `exposures` {label: {exposure, filter,
    type, start, exptime, ra_v1, dec_v1, pa_v3, ra, dec, sca, aperture,
    filedate}}, label = '{visit_id}_{exposure:04d}_{filter}' (as roman-phot's
    folders), plus the summary fields of summarize_visit. Rows whose
    fileSetName is not a per-SCA exposure are skipped."""
    visits = {}
    if table is None:
        return visits
    for row in table:
        m = _FILESET_RE.match(str(_cell(row, 'fileSetName') or ''))
        if not m:
            continue
        vid = m['visit_id']
        filt = m['filter'].upper()
        label = f"{vid}_{m['exposure']}_{filt.lower()}"
        v = visits.setdefault(vid, {
            'visit_id': vid, 'program': int(vid[:5]),
            'title': str(_cell(row, 'program_title') or '').strip(),
            'pi': str(_cell(row, 'investigator_name') or '').strip(),
            'exposures': {}})
        start = parse_time(_cell(row, 'exposure_start_time'))
        fdate = parse_time(_cell(row, 'filedate'))
        v['exposures'][label] = {
            'exposure': int(m['exposure']), 'filter': filt,
            'type': str(_cell(row, 'exposure_type') or '').strip(),
            'start': _iso(start) if start else None,
            'exptime': _num(_cell(row, 'exposure_time')),
            'ra_v1': _num(_cell(row, 'ra_v1')), 'dec_v1': _num(_cell(row, 'dec_v1')),
            'pa_v3': _num(_cell(row, 'pa_v3')),
            'ra': _num(_cell(row, 'ra')), 'dec': _num(_cell(row, 'dec')),
            'sca': int(m['sca']),
            'aperture': str(_cell(row, 'target_aperture') or '').strip(),
            'filedate': _iso(fdate) if fdate else None}
    for v in visits.values():
        summarize_visit(v)
    return visits


_FILTER_ORDER = ('F062', 'F087', 'F106', 'F129', 'F158', 'F184', 'F146', 'F213',
                 'GRISM', 'PRISM', 'DARK')


def _filter_key(f):
    return (_FILTER_ORDER.index(f) if f in _FILTER_ORDER else len(_FILTER_ORDER), f)


def summarize_visit(v):
    """Fill the summary fields of a visit (or a group: anything with
    `exposures`) from its exposures, in place."""
    exps = list(v['exposures'].values())
    starts = sorted(e['start'] for e in exps if e['start'])
    v['first_start'] = starts[0] if starts else None
    v['last_start'] = starts[-1] if starts else None
    v['n_exposures'] = len(exps)
    v['filters'] = sorted({e['filter'] for e in exps}, key=_filter_key)
    v['types'] = sorted({e['type'] for e in exps if e['type']})
    v['exptime'] = {}
    for f in v['filters']:
        t = [e['exptime'] for e in exps if e['filter'] == f and e['exptime']]
        v['exptime'][f] = {'n': sum(e['filter'] == f for e in exps),
                           'each': float(np.median(t)) if t else None,
                           'total': float(np.sum(t)) if t else None}
    v['sky'] = bool(exps) and not all(e['type'] in NO_SKY_TYPES or e['filter'] == 'DARK'
                                      for e in exps)
    v['week'] = iso_week(parse_time(v['first_start'])) if v['first_start'] else None
    cen = footprint_center(exps)
    v['ra'], v['dec'], v['radius_deg'] = cen if cen else (None, None, None)
    return v


def merge_visits(known, found, now=None):
    """Merge `found` (visits_from_table) into `known` (state['visits']).

    New visits are added with first_seen = now; known ones get the exposures
    MAST did not list before. Returns (new_ids, updated_ids)."""
    now = _iso(now or _now())
    new, updated = [], []
    for vid, v in found.items():
        old = known.get(vid)
        if old is None:
            v['first_seen'] = now
            known[vid] = v
            new.append(vid)
            continue
        added = set(v['exposures']) - set(old['exposures'])
        if added:
            old['exposures'].update({k: v['exposures'][k] for k in added})
            for k in ('title', 'pi'):
                old[k] = old.get(k) or v.get(k)
            summarize_visit(old)
            updated.append(vid)
    return new, updated


# ---------------------------------------------------------------------------
# Groups: the visits of one program segment on one field
# ---------------------------------------------------------------------------

def segment_key(visit_id):
    """Program + execution plan + pass + segment: the first 13 visit_id digits."""
    return visit_id[:13]


def group_visits(visits, field_deg=FIELD_DEG):
    """Group visits ({visit_id: visit}) per program segment, then per field:
    in time order, a visit joins the first field of its segment whose first
    pointed visit is within `field_deg` (visits without a pointing join the
    latest field). Returns a list of groups (summarize_visit fields over all
    their exposures, plus id = first visit_id, visit_ids, n_visits, title,
    pi, first_seen, program, segment), oldest first."""
    import roman_sky as rs
    by_seg = {}
    for v in sorted(visits.values(), key=lambda v: (v['first_start'] or '', v['visit_id'])):
        by_seg.setdefault(segment_key(v['visit_id']), []).append(v)
    groups = []
    for seg, vs in by_seg.items():
        fields = []                      # [ra, dec, [visits]]
        for v in vs:
            home = None
            if v['ra'] is None:
                home = fields[-1] if fields else None
            else:
                for f in fields:
                    if f[0] is None:
                        f[0], f[1] = v['ra'], v['dec']
                    if float(rs.ang_sep(f[0], f[1], v['ra'], v['dec'])) <= field_deg:
                        home = f
                        break
            if home is None:
                fields.append([v['ra'], v['dec'], [v]])
            else:
                home[2].append(v)
        for f in fields:
            groups.append(make_group(f[2]))
    groups.sort(key=lambda g: (g['first_start'] or '', g['id']))
    return groups


def make_group(vs):
    """One group from its visits (time order)."""
    g = {'id': vs[0]['visit_id'], 'visit_ids': [v['visit_id'] for v in vs],
         'n_visits': len(vs), 'program': vs[0]['program'],
         'segment': segment_key(vs[0]['visit_id']),
         'title': next((v['title'] for v in vs if v.get('title')), ''),
         'pi': next((v['pi'] for v in vs if v.get('pi')), ''),
         'first_seen': min((v.get('first_seen') or '9') for v in vs),
         'exposures': {k: e for v in vs for k, e in v['exposures'].items()}}
    summarize_visit(g)
    g['signature'] = hashlib.sha1(
        ','.join(sorted(g['exposures'])).encode()).hexdigest()[:12]
    return g


def describe_segment(seg):
    """'plan 4, pass 8, segment 1' from a 13-digit segment key."""
    return f'plan {int(seg[5:7])}, pass {int(seg[7:10])}, segment {int(seg[10:13])}'


# ---------------------------------------------------------------------------
# Footprints (roman-sky's SCA layout around V1)
# ---------------------------------------------------------------------------

def placeholder_pointing(e):
    return (e.get('ra_v1') is None or e.get('dec_v1') is None or e.get('pa_v3') is None
            or (abs(e['ra_v1'] - 1) < 1e-6 and abs(e['dec_v1'] - 1) < 1e-6))


def exposure_polygons(e):
    """{sca: (ra[4], dec[4])} corner polygons of the 18 SCAs of one exposure
    from its V1 pointing and PA_V3 (roman_sky.SCA_V1_OFFSETS), moved so the
    probe SCA lands on MAST's own ra/dec for it (as roman_sky.mast_exposures).
    None for MAST's placeholder pointing (V1 = (1, 1)) or missing values."""
    import roman_sky as rs
    if placeholder_pointing(e):
        return None
    ra_v1, dec_v1, pa_v3 = e['ra_v1'], e['dec_v1'], e['pa_v3']
    shift = np.zeros(2)
    sca = e.get('sca')
    if sca in rs.SCA_V1_OFFSETS and e.get('ra') is not None and e.get('dec') is not None:
        off = rs._sky_offsets(ra_v1, dec_v1, pa_v3, [e['ra']], [e['dec']])[0]
        shift = off - np.array(rs.SCA_V1_OFFSETS[sca])
        if np.hypot(*shift) > 600:          # MAST's ra/dec far off V1: don't trust it
            shift = np.zeros(2)
    corners = rs._sca_corner_offsets().reshape(4, len(rs.SCA_V1_OFFSETS), 2)
    out = {}
    for i, s in enumerate(rs.SCA_V1_OFFSETS):
        ra, dec = rs._v1_to_sky(ra_v1, dec_v1, pa_v3, corners[:, i, :] + shift)
        out[s] = (np.asarray(ra), np.asarray(dec))
    return out


def footprint_center(exps):
    """(ra, dec, radius_deg) over all SCA corners of `exps` (distinct pointings
    only), or None when none has a pointing."""
    import roman_sky as rs
    ras, decs = [], []
    for e in unique_pointings(exps):
        for ra, dec in exposure_polygons(e).values():
            ras.extend(ra)
            decs.extend(dec)
    if not ras:
        return None
    ra0, dec0 = rs._mean_lonlat(ras, decs)
    r = float(np.max(rs.ang_sep(ra0, dec0, np.array(ras), np.array(decs))))
    return float(ra0), float(dec0), r


def unique_pointings(exps, tol_arcsec=2.0):
    """Exposures (iterable of exposure dicts) with distinct pointings (V1 within
    tol_arcsec and PA_V3 within 0.01 deg count as one), in time order."""
    out = []
    for e in sorted(exps, key=lambda e: e['start'] or ''):
        if placeholder_pointing(e):
            continue
        if any(abs((e['ra_v1'] - o['ra_v1'] + 180) % 360 - 180)
               * math.cos(math.radians(e['dec_v1'])) * 3600 < tol_arcsec
               and abs(e['dec_v1'] - o['dec_v1']) * 3600 < tol_arcsec
               and abs((e['pa_v3'] - o['pa_v3'] + 180) % 360 - 180) < 0.01 for o in out):
            continue
        out.append(e)
    return out


def attitude(g):
    """Sun angle (deg, V1 to Sun) of the first pointed exposure, plus pitch and
    roll when roman_opup_tools is installed. {} without a pointing."""
    pts = unique_pointings(g['exposures'].values())
    if not pts:
        return {}
    e = pts[0]
    out = {}
    try:
        from astropy.coordinates import SkyCoord, get_sun
        from astropy.time import Time
        import astropy.units as u
        sun = get_sun(Time(parse_time(e['start']))).transform_to('icrs')
        out['sun_angle'] = float(SkyCoord(e['ra_v1'] * u.deg, e['dec_v1'] * u.deg)
                                 .separation(sun).deg)
    except Exception:                       # noqa: BLE001 - optional numbers
        pass
    try:
        import roman_opup_tools  # noqa: F401
        from types import SimpleNamespace
        from roman_mast import compute_pitch_roll
        p, r = compute_pitch_roll(SimpleNamespace(
            ra_v1=e['ra_v1'], dec_v1=e['dec_v1'], pa_v3=e['pa_v3'],
            exposure_start_time=e['start'].rstrip('Z')))
        if p is not None:
            out['pitch'], out['roll'] = float(p), float(r)
    except Exception:                       # noqa: BLE001 - not installed / bad time
        pass
    return out


# ---------------------------------------------------------------------------
# DSS picture with the WFI footprint
# ---------------------------------------------------------------------------

def tan_wcs(ra, dec, scale_deg, nx, ny):
    """North-up, east-left TAN WCS centered on (ra, dec), `scale_deg` per pixel,
    pixel (0, 0) at the bottom left (as hips2fits makes them)."""
    from astropy.wcs import WCS
    w = WCS(naxis=2)
    w.wcs.ctype = ['RA---TAN', 'DEC--TAN']
    w.wcs.crval = [ra, dec]
    w.wcs.crpix = [nx / 2 + 0.5, ny / 2 + 0.5]
    w.wcs.cdelt = [-scale_deg, scale_deg]
    return w


def fetch_dss(ra, dec, fov_deg, npix, cache_dir):
    """DSS2 color cutout (npix x npix RGB uint8, row 0 = south) and its WCS from
    CDS hips2fits. Cached by position and size; tries the CDS mirror on failure."""
    from PIL import Image
    name = f'dss_{ra:.3f}_{dec:+.3f}_{fov_deg:.2f}_{npix}.jpg'
    path = os.path.join(cache_dir, name)
    q = urllib.parse.urlencode({'hips': DSS_HIPS, 'width': npix, 'height': npix,
                                'fov': f'{fov_deg:.4f}', 'projection': 'TAN',
                                'coordsys': 'icrs', 'ra': f'{ra:.5f}', 'dec': f'{dec:.5f}',
                                'format': 'jpg'})
    err = None
    for base in HIPS2FITS:
        try:
            _download(f'{base}?{q}', path, timeout=90, attempts=2)
            break
        except RuntimeError as exc:
            err = exc
    else:
        raise err
    img = np.asarray(Image.open(path).convert('RGB'))[::-1]      # row 0 = south
    return img, tan_wcs(ra, dec, fov_deg / npix, npix, npix)


def _style_axes(ax, title):
    ax.set_title(title, fontsize=9)
    for c in ax.coords:
        c.set_ticklabel(size=7)
    ax.coords[0].set_axislabel('RA', fontsize=8)
    ax.coords[1].set_axislabel('Dec', fontsize=8)
    ax.coords[0].set_major_formatter('hh:mm:ss')
    ax.coords[1].set_major_formatter('dd:mm')


def draw_footprints(ax, g, *, label_scas=True, color='#ffd400', first_only=False):
    """SCA outlines of every distinct pointing of the group (first one bold,
    with SCA numbers; only that one if `first_only`). Returns the number of
    pointings."""
    pts = unique_pointings(g['exposures'].values())
    n = len(pts)
    if first_only:
        pts = pts[:1]
    thin = max(0.25, 0.6 - 0.005 * len(pts))
    for i, e in enumerate(pts):
        for sca, (ra, dec) in exposure_polygons(e).items():
            ax.plot(np.append(ra, ra[0]), np.append(dec, dec[0]),
                    transform=ax.get_transform('icrs'), color=color,
                    lw=1.0 if i == 0 else thin, alpha=0.95 if i == 0 else 0.45)
            if i == 0 and label_scas:
                ax.text(float(np.mean(ra)), float(np.mean(dec)), str(sca),
                        transform=ax.get_transform('icrs'), color=color,
                        fontsize=6, ha='center', va='center')
    return n


def _group_title(g):
    vis = f'{g["n_visits"]} visit{"s" * (g["n_visits"] != 1)}'
    return f'Program {g["program"]}, {describe_segment(g["segment"])} ({vis})'


def plot_dss(g, path, cache_dir, npix=700):
    """DSS2 color around the group with its SCA footprints -> PNG at `path`."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fov = float(np.clip(2.4 * (g['radius_deg'] or 0.5), 1.0, 10.0))
    # round the center so groups on one field share a cached cutout
    ra, dec = round(g['ra'], 2), round(g['dec'], 2)
    img, wcs = fetch_dss(ra, dec, round(fov, 1), npix, cache_dir)
    fig = plt.figure(figsize=(5.2, 5.2), dpi=110)
    ax = fig.add_subplot(projection=wcs)
    ax.imshow(img, origin='lower')
    n = draw_footprints(ax, g)
    ax.set_xlim(-0.5, npix - 0.5)
    ax.set_ylim(-0.5, npix - 0.5)
    _style_axes(ax, f'{_group_title(g)}\nDSS2 color, {n} pointing{"s" * (n != 1)} '
                    f'of the 18 SCAs')
    fig.subplots_adjust(left=0.17, right=0.97, top=0.9, bottom=0.1)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fig.savefig(path)
    plt.close(fig)
    return path


# ---------------------------------------------------------------------------
# L3 picture from MAST's skycell previews
# ---------------------------------------------------------------------------

def projection_cell(skycell):
    """'082m68x56y36' -> '082m68' (tiles of one projection cell share a pixel grid)."""
    m = re.match(r'^(.*?)x\d+y\d+$', skycell)
    return m.group(1) if m else skycell


def assemble_tiles(tiles, images):
    """Paste skycell preview images onto their projection cell's pixel grid.

    tiles  : dicts with x_ref, y_ref (the projection cell's reference point in
             the tile's pixels), nx, ny, pixel_scale (deg/px), ra, dec (tile
             center); all of one projection cell.
    images : matching RGBA uint8 arrays as MAST's PNGs (row 0 = top = north
             side of the tile); all the same size.
    Returns (canvas RGBA uint8 with row 0 = south, astropy WCS of the canvas).
    Tiles of one cell overlap by 200 tile pixels; later ones are pasted over
    earlier ones where they have data (alpha > 0).
    """
    h, w = images[0].shape[:2]
    s = w / tiles[0]['nx']                   # preview pixels per tile pixel
    # tile pixel (0, 0) sits at -x_ref, -y_ref from the reference point
    x0 = np.array([-t['x_ref'] for t in tiles]) * s
    y0 = np.array([-t['y_ref'] for t in tiles]) * s
    ox, oy = np.floor(x0.min()), np.floor(y0.min())
    cx = np.round(x0 - ox).astype(int)
    cy = np.round(y0 - oy).astype(int)
    nx, ny = int(cx.max() + w), int(cy.max() + h)
    images = [img[::-1] for img in images]   # row 0 = south, as the canvas
    if L3_MATCH:
        images = match_levels(images, cx, cy)
    if L3_AVERAGE:                           # mean of the tiles that have data
        tot = np.zeros((ny, nx, 3), np.float32)
        cnt = np.zeros((ny, nx), np.float32)
        for img, i, j in zip(images, cx, cy):
            m = img[..., 3] > 0
            tot[j:j + h, i:i + w][m] += img[..., :3][m]
            cnt[j:j + h, i:i + w][m] += 1
        canvas = np.zeros((ny, nx, 4), np.uint8)
        has = cnt > 0
        canvas[..., :3][has] = np.round(tot[has] / cnt[has, None]).astype(np.uint8)
        canvas[..., 3][has] = 255
    else:                                    # later tiles on top
        canvas = np.zeros((ny, nx, 4), np.uint8)
        for img, i, j in zip(images, cx, cy):
            sub = canvas[j:j + h, i:i + w]
            m = img[..., 3] > 0
            sub[m] = img[m]
    return canvas, canvas_wcs(tiles, s, ox, oy)


L3_PER_POINTING = 2      # visits kept per pointing (0: all)
L3_AVERAGE = False       # average tiles where they overlap (False: later on top)
L3_MATCH = False         # level each tile to its neighbors before pasting
MATCH_MAX = 40.0         # largest brightness change applied to one tile (of 255)
MATCH_MIN_PIX = 400      # overlap pixels needed for a pair to count


def match_levels(images, cx, cy):
    """Tiles with a brightness step against their neighbors: MAST stretches
    each preview on its own. Per pair of overlapping tiles take the median
    brightness difference over the pixels both have, then solve for one offset
    per tile that makes the pairs agree (least squares; the mean offset is 0)
    and add it to R, G, B (clipped to +-MATCH_MAX). Returns new images."""
    from scipy.sparse import coo_matrix, vstack, identity
    from scipy.sparse.linalg import lsqr
    n = len(images)
    h, w = images[0].shape[:2]
    lum = [np.where(im[..., 3] > 0, im[..., :3].mean(axis=2), np.nan).astype(np.float32)
           for im in images]
    rows, cols, vals, rhs = [], [], [], []
    k = 0
    for a in range(n):
        near = np.nonzero((np.abs(cx - cx[a]) < w) & (np.abs(cy - cy[a]) < h))[0]
        for b in near[near > a]:
            dx, dy = cx[b] - cx[a], cy[b] - cy[a]
            xa0, xa1 = max(0, dx), min(w, w + dx)
            ya0, ya1 = max(0, dy), min(h, h + dy)
            la = lum[a][ya0:ya1, xa0:xa1]
            lb = lum[b][ya0 - dy:ya1 - dy, xa0 - dx:xa1 - dx]
            ok = np.isfinite(la) & np.isfinite(lb)
            if ok.sum() < MATCH_MIN_PIX:
                continue
            wt = min(1.0, float(ok.sum()) / 5000.0)
            rows += [k, k]
            cols += [a, b]
            vals += [wt, -wt]
            rhs.append(wt * float(np.median(lb[ok] - la[ok])))    # want d_a - d_b = L_b - L_a
            k += 1
    if k == 0:
        return images
    A = coo_matrix((vals, (rows, cols)), shape=(k, n)).tocsr()
    A = vstack([A, 1e-3 * identity(n, format='csr')])
    d = lsqr(A, np.r_[rhs, np.zeros(n)], atol=1e-8, btol=1e-8)[0]
    d = np.clip(d - d.mean(), -MATCH_MAX, MATCH_MAX)
    out = []
    for im, di in zip(images, d):
        im = im.copy()
        m = im[..., 3] > 0
        im[..., :3][m] = np.clip(im[..., :3][m].astype(np.float32) + di, 0, 255).astype(np.uint8)
        out.append(im)
    return out


def canvas_wcs(tiles, s, ox, oy):
    """TAN WCS of an assembled canvas: north up / east left at the projection
    cell's reference point (MAST's orientation_ref = 0), scale = the tile
    scale / s, CRPIX = where the reference point lands on the canvas; CRVAL
    solved so the tile centers land on MAST's ra/dec for them."""
    from astropy.wcs import WCS
    w = WCS(naxis=2)
    w.wcs.ctype = ['RA---TAN', 'DEC--TAN']
    scale = tiles[0]['pixel_scale'] / s
    w.wcs.cdelt = [-scale, scale]
    # preview pixel q covers tile pixels [q / s - 0.5, (q + 1) / s - 0.5], so
    # tile pixel p lands on canvas pixel (p + 0.5) s - 0.5 - x_ref s - ox
    # (0-based); the reference point is p = x_ref
    w.wcs.crpix = [0.5 * s - 0.5 - ox + 1.0, 0.5 * s - 0.5 - oy + 1.0]
    pts = [t for t in tiles if t.get('ra') is not None and t.get('dec') is not None]
    if not pts:
        w.wcs.crval = [0.0, 0.0]
        return w
    px = np.array([((t['nx'] - 1) / 2.0 + 0.5 - t['x_ref']) * s - 0.5 - ox for t in pts])
    py = np.array([((t['ny'] - 1) / 2.0 + 0.5 - t['y_ref']) * s - 0.5 - oy for t in pts])
    ra = np.array([t['ra'] for t in pts])
    dec = np.array([t['dec'] for t in pts])
    w.wcs.crval = [float(ra[0]), float(dec[0])]
    for _ in range(10):                      # fixed point: move CRVAL by the mean miss
        w.wcs.set()
        r2, d2 = w.wcs_pix2world(px, py, 0)
        dra = ((ra - r2 + 180) % 360 - 180) * np.cos(np.radians(dec))
        ddec = dec - d2
        c = w.wcs.crval
        w.wcs.crval = [float((c[0] + np.mean(dra) / max(np.cos(np.radians(c[1])), 1e-6))
                             % 360), float(c[1] + np.mean(ddec))]
        if np.hypot(np.mean(dra), np.mean(ddec)) * 3600 < 0.01:
            break
    w.wcs.set()
    return w


def order_tiles(tiles, visit_order):
    """Tiles in paste order: by visit (`visit_order`, a list of visit_ids), so
    the latest visit ends on top where visits overlap; duplicates dropped.
    All visits are kept: a later visit may cover only part of a skycell."""
    rank = {v: i for i, v in enumerate(visit_order)}
    seen, out = set(), []
    for t in sorted(tiles, key=lambda t: (rank.get(t['visit_id'], -1), t['skycell'])):
        if t['fileset'] not in seen:
            seen.add(t['fileset'])
            out.append(t)
    return out


def select_tiles(tiles, visit_order, max_tiles):
    """At most `max_tiles` tiles of one filter, in paste order (order_tiles):
    first the latest visit's tile of every skycell (always all of them: they
    outline the field), then tiles of earlier visits, latest first, which
    fill skycells the latest visit covers only in part."""
    rank = {v: i for i, v in enumerate(visit_order)}
    newest = sorted(order_tiles(tiles, visit_order),
                    key=lambda t: -rank.get(t['visit_id'], -1))
    first, rest = {}, []
    for t in newest:
        if t['skycell'] in first:
            rest.append(t)
        else:
            first[t['skycell']] = t
    chosen = list(first.values()) + rest[:max(0, max_tiles - len(first))]
    return order_tiles(chosen, visit_order)


def visit_pointings(g):
    """{visit_id: (ra_v1, dec_v1, pa_v3)} of the group's visits, from its first
    exposure with a real pointing (None where MAST has only the placeholder)."""
    out = {}
    for key, e in sorted(g['exposures'].items()):
        v = key[:19]
        if out.get(v) is None:
            out[v] = None if placeholder_pointing(e) else (e['ra_v1'], e['dec_v1'], e['pa_v3'])
    return out


def thin_tiles(tiles, g, n, tol_deg=0.02, tol_pa=2.0):
    """Drop the tiles of visits beyond the `n` latest at one pointing (same V1
    to 0.02 deg and PA_V3 to 2 deg): a repeated pointing adds depth, not area,
    and eats the tile budget. Visits without a known pointing are kept.
    n = 0: no thinning."""
    if not n:
        return tiles
    pts = visit_pointings(g)
    have = {t['visit_id'] for t in tiles}
    groups = {}
    for v in g['visit_ids']:                          # time order
        p = pts.get(v)
        if p is None or v not in have:
            continue
        key = (round(p[0] * np.cos(np.radians(p[1])) / tol_deg), round(p[1] / tol_deg),
               round(p[2] / tol_pa))
        groups.setdefault(key, []).append(v)
    drop = {v for vs in groups.values() for v in vs[:-n]}
    return [t for t in tiles if t['visit_id'] not in drop]


def pick_filters(by_filter, n):
    """The `n` filters with the most L3 tiles (ties: bluest first), in
    wavelength order."""
    best = sorted(by_filter, key=lambda f: (-len(by_filter[f]), _filter_key(f)))[:max(0, n)]
    return sorted(best, key=_filter_key)


def clear_outside(img):
    """MAST's previews are opaque: off-data pixels are white (255, 255, 255,
    255), like saturated star cores in their colormap. Make the white regions
    that touch the tile edge transparent (alpha 0), so pasting a tile never
    covers its neighbor's data and the gaps between SCAs show as empty; white
    star cores inside the data stay."""
    from scipy import ndimage
    img = np.array(img, copy=True)
    white = (img[..., :3] == 255).all(-1)
    if not white.any():
        return img
    lab, _ = ndimage.label(white)
    edge = np.unique(np.concatenate([lab[0], lab[-1], lab[:, 0], lab[:, -1]]))
    img[np.isin(lab, edge[edge > 0]), 3] = 0
    return img


def fetch_previews(tiles, cache_dir, size='thumb', workers=8):
    """RGBA arrays of MAST's `_thumb.png` / `_preview.png` of each tile (None
    where MAST has none). Cached in `cache_dir`."""
    from PIL import Image

    def one(t):
        name = f"{t['fileset']}_{size}.png"
        path = os.path.join(cache_dir, name)
        try:
            _download(MAST_RETRIEVE + name, path)
            return clear_outside(np.asarray(Image.open(path).convert('RGBA')))
        except Exception as exc:            # noqa: BLE001 - one tile, keep going
            _log(f'no {size} for {t["fileset"]}: {exc}')
            return None

    with ThreadPoolExecutor(max(1, workers)) as ex:
        return list(ex.map(one, tiles))


MAX_CANVAS_PX = 4000      # side of a merged L3 canvas (thumbs: ~0.12 deg per 400 px); 8000 px
                          # x 4 threads + reproject temporaries took > 12 GB (job 94892)
MIN_MERGE_SCALE = 0.3         # below this the cells are too far apart to merge
_PLOT_LOCK = threading.Lock()   # one L3 picture at a time: canvases are the memory peak


def merge_cells(parts):
    """One canvas from several projection cells' canvases [(canvas, wcs, n_tiles)]:
    the cell with the most tiles keeps its own grid (pasted as is, on top);
    the others are resampled onto it (nearest pixel, reproject). Returns
    (canvas, wcs, cells merged)."""
    parts = sorted(parts, key=lambda p: -p[2])
    main, wcs0 = parts[0][0], parts[0][1]
    if len(parts) == 1:
        return main, wcs0, 1
    from reproject import reproject_interp
    xs, ys = [0, main.shape[1] - 1], [0, main.shape[0] - 1]
    for c, w, _ in parts[1:]:
        h, wd = c.shape[:2]
        ra, dec = w.wcs_pix2world([0, wd - 1, 0, wd - 1], [0, 0, h - 1, h - 1], 0)
        x, y = wcs0.wcs_world2pix(ra, dec, 0)
        xs += list(x)
        ys += list(y)
    x0, y0 = int(np.floor(min(xs))), int(np.floor(min(ys)))
    nx, ny = int(np.ceil(max(xs))) - x0 + 1, int(np.ceil(max(ys))) - y0 + 1
    f = min(1.0, MAX_CANVAS_PX / max(nx, ny))   # too big: coarser grid, all cells kept
    if f < MIN_MERGE_SCALE:                  # cells far apart: keep the main one
        return main, wcs0, 1
    wcs = wcs0.deepcopy()
    if f < 1:
        wcs.wcs.cdelt = wcs0.wcs.cdelt / f
        wcs.wcs.crpix = [((wcs0.wcs.crpix[0] - 1) - x0 + 0.5) * f + 0.5,
                         ((wcs0.wcs.crpix[1] - 1) - y0 + 0.5) * f + 0.5]
        nx, ny = int(np.ceil(nx * f)), int(np.ceil(ny * f))
    else:
        wcs.wcs.crpix = [wcs0.wcs.crpix[0] - x0, wcs0.wcs.crpix[1] - y0]
    wcs.wcs.set()
    out = np.zeros((ny, nx, 4), np.uint8)
    def resample(a, w):
        return reproject_interp((a.astype(np.float32), w), wcs, shape_out=(ny, nx),
                                order='nearest-neighbor', return_footprint=False)

    for c, w, _ in (parts[::-1] if f < 1 else parts[:0:-1]):   # smallest first; main last
        alpha = resample(c[..., 3], w)
        m = np.isfinite(alpha) & (alpha > 0)
        for k in range(3):
            out[..., k][m] = resample(c[..., k], w)[m].astype(np.uint8)
        out[..., 3][m] = 255
    if f >= 1:
        sub = out[-y0:-y0 + main.shape[0], -x0:-x0 + main.shape[1]]
        m = main[..., 3] > 0
        sub[m] = main[m]
    return out, wcs, len(parts)


def plot_l3(g, filt, tiles, images, path):
    """The group's L3 tiles in one filter, pasted from MAST's previews (one
    canvas per projection cell, merged), with the first pointing's SCA
    outlines -> PNG. Returns (tiles used, tiles left out)."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    ok = [(t, im) for t, im in zip(tiles, images) if im is not None]
    if not ok:
        return 0, 0
    shape = max({im.shape for _, im in ok}, key=lambda s: sum(im.shape == s for _, im in ok))
    ok = [(t, im) for t, im in ok if im.shape == shape]
    cells = {}
    for t, im in ok:
        cells.setdefault(projection_cell(t['skycell']), []).append((t, im))
    parts = []
    for cell in cells.values():
        c, w = assemble_tiles([t for t, _ in cell], [im for _, im in cell])
        parts.append((c, w, len(cell)))
    canvas, wcs, n_cells = merge_cells(parts)
    used = sum(p[2] for p in sorted(parts, key=lambda p: -p[2])[:n_cells])
    use = ok if n_cells == len(parts) else cells[max(cells, key=lambda c: len(cells[c]))]
    ny, nx = canvas.shape[:2]
    fig = plt.figure(figsize=(5.2, float(np.clip(4.4 * ny / nx + 0.8, 3.0, 8.0))), dpi=110)
    ax = fig.add_subplot(projection=wcs)
    ax.set_facecolor('black')
    ax.imshow(canvas, origin='lower', interpolation='lanczos')
    draw_footprints(ax, g, label_scas=False, color='#5ad7ff', first_only=True)
    ax.set_xlim(-0.5, nx - 0.5)
    ax.set_ylim(-0.5, ny - 0.5)
    nvis = len({t['visit_id'] for t, _ in use})
    _style_axes(ax, f'{_group_title(g)}\n{filt}: {len(use)} L3 tiles of {nvis} '
                    f'visit{"s" * (nvis != 1)}, MAST previews')
    fig.subplots_adjust(left=0.17, right=0.97, top=0.9, bottom=0.1)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fig.savefig(path, facecolor='white')
    plt.close(fig)
    return used, len(ok) - used


# ---------------------------------------------------------------------------
# One group: pictures (state['groups'][id] keeps what was made)
# ---------------------------------------------------------------------------

def wants_l3(g):
    return g['sky'] and bool(set(g['types']) & set(L3_TYPES))


def needs_l3(g, gs, now, l3_days, recheck_hours):
    """True when the group should be (re)checked for L3 tiles on MAST."""
    if not wants_l3(g):
        return False
    last = parse_time(g['last_start'])
    if last is None or (now - last).total_seconds() > l3_days * 86400:
        return False
    if gs.get('l3_signature') != g['signature']:
        return True                          # new group, or more exposures since
    want = {f for f in g['filters'] if f not in ('GRISM', 'PRISM', 'DARK')}
    have = {f for f, r in (gs.get('l3') or {}).items() if r.get('png') or r.get('skipped')}
    if want <= have:
        return False
    checked = parse_time(gs.get('l3_checked'))
    return checked is None or (now - checked).total_seconds() > recheck_hours * 3600


def do_dss(g, gs, out, cache):
    """(Re)draw the group's DSS picture; gs['dss'] = path relative to its week."""
    if not g['sky'] or g['ra'] is None:
        return
    rel = os.path.join('img', f'{g["id"]}_dss.png')
    try:
        plot_dss(g, os.path.join(out, g['week'], rel), os.path.join(cache, 'dss'))
        gs['dss'] = rel
        gs['dss_signature'] = g['signature']
        gs.pop('dss_error', None)
    except Exception as exc:                # noqa: BLE001 - CDS down: retry next poll
        gs['dss_error'] = f'{type(exc).__name__}: {exc}'[:200]
        _log(f'DSS picture for {g["id"]} failed: {gs["dss_error"]}')


def do_l3(g, gs, missions, out, cache, size, now, max_filters=1, max_tiles=400):
    """Look for the group's L3 tiles and paste their previews, per filter.
    Returns True when a picture was (re)made."""
    gs['l3_checked'] = _iso(now)
    try:
        tiles = query_coadd_tiles(missions, g['visit_ids'])
    except Exception as exc:                # noqa: BLE001 - MAST hiccup: retry later
        _log(f'L3 query for {g["id"]} failed: {exc}')
        return False
    gs['l3_signature'] = g['signature']
    tiles = order_tiles(tiles, g['visit_ids'])
    by_filter = {}
    for t in tiles:
        by_filter.setdefault(t['filter'], []).append(t)
    l3 = gs.setdefault('l3', {})
    show = pick_filters(by_filter, max_filters)
    for filt in by_filter:
        if filt not in show:
            l3[filt] = {'png': None, 'n_tiles': len(by_filter[filt]), 'skipped': True}
    made = False
    for filt in show:
        ft = select_tiles(thin_tiles(by_filter[filt], g, L3_PER_POINTING), g['visit_ids'], max_tiles)
        key = ','.join(sorted(t['fileset'] for t in ft))
        prev = l3.get(filt) or {}
        if prev.get('png') and prev.get('tiles_key') == hashlib.sha1(key.encode()).hexdigest():
            continue                         # same tiles as last time
        images = fetch_previews(ft, os.path.join(cache, 'l3'), size=size)
        rel = os.path.join('img', f'{g["id"]}_l3_{filt.lower()}.png')
        try:
            with _PLOT_LOCK:
                n, left_out = plot_l3(g, filt, ft, images, os.path.join(out, g['week'], rel))
        except Exception as exc:            # noqa: BLE001 - one picture, keep going
            _log(f'L3 picture {g["id"]} {filt} failed: {exc}')
            continue
        l3[filt] = {'png': rel if n else None, 'n_tiles': len(by_filter[filt]),
                    'n_pasted': n, 'n_left_out': left_out,
                    'n_visits': len({t['visit_id'] for t in ft}), 'size': size,
                    'tiles_key': hashlib.sha1(key.encode()).hexdigest()}
        made = made or bool(n)
    if tiles:
        _log(f'{g["id"]}: L3 ' + ', '.join(f'{f} {len(t)} tiles' for f, t in by_filter.items()))
    return made


# ---------------------------------------------------------------------------
# Markdown
# ---------------------------------------------------------------------------

def _fmt_t(s, fmt='%Y-%m-%d %H:%M'):
    t = parse_time(s)
    return t.strftime(fmt) if t else '?'


def _fmt_s(x):
    if x is None:
        return '?'
    return f'{x:.0f} s' if x < 1000 else f'{x / 60:.1f} min' if x < 6000 else f'{x / 3600:.2f} h'


def _sexa(ra, dec):
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    c = SkyCoord(ra * u.deg, dec * u.deg)
    g = c.galactic
    return (c.ra.to_string(u.hour, sep=':', precision=1, pad=True),
            c.dec.to_string(sep=':', precision=0, alwayssign=True, pad=True),
            float(g.l.deg), float(g.b.deg))


def _md_escape(s):
    return str(s).replace('|', '\\|').replace('\n', ' ')


def _exptime_text(rec):
    return '; '.join(f'{f} {r["n"]} × {_fmt_s(r["each"])}' for f, r in rec['exptime'].items())


def _time_span(rec):
    a, b = rec['first_start'] or '', rec['last_start'] or ''
    if a[:10] == b[:10]:
        return f'{_fmt_t(a)}–{_fmt_t(b, "%H:%M")} UTC'
    return f'{_fmt_t(a)} – {_fmt_t(b)} UTC'


def group_markdown(g, gs, visits):
    """One group's section of the weekly page."""
    lines = [f'### {_fmt_t(g["first_start"])} UTC: program {g["program"]}, '
             f'{describe_segment(g["segment"])}', '']
    title = f' {_md_escape(g["title"])}' if g.get('title') else ''
    pi = f' (PI {_md_escape(g["pi"])})' if g.get('pi') else ''
    lines.append(f'- **Program {g["program"]}**:{title}{pi}')
    lines.append(f'- **When**: {_time_span(g)}; on MAST since {_fmt_t(g["first_seen"])} UTC')
    lines.append(f'- **What**: {g["n_visits"]} visit{"s" * (g["n_visits"] != 1)}, '
                 f'{g["n_exposures"]} exposures ({_exptime_text(g)}); '
                 f'{", ".join(t.replace("WFI_", "") for t in g["types"]) or "?"}')
    if g['ra'] is not None:
        ra_s, dec_s, gl, gb = _sexa(g['ra'], g['dec'])
        pts = unique_pointings(g['exposures'].values())
        att = gs.get('attitude') or {}
        extra = [f'PA_V3 {pts[0]["pa_v3"]:.1f}°'] if pts else []
        if 'sun_angle' in att:
            extra.append(f'Sun angle {att["sun_angle"]:.1f}°')
        if 'pitch' in att:
            extra.append(f'pitch {att["pitch"]:+.1f}°, roll {att["roll"]:+.1f}°')
        if len(pts) > 1:
            extra.append(f'{len(pts)} pointings within {g["radius_deg"]:.2f}°')
        aladin = ALADIN + '?' + urllib.parse.urlencode(
            {'target': f'{g["ra"]:.5f} {g["dec"]:+.5f}', 'fov': '1.2', 'survey': DSS_HIPS})
        lines.append(f'- **Where**: RA {ra_s}, Dec {dec_s} '
                     f'({g["ra"]:.4f}, {g["dec"]:+.4f}; l = {gl:.2f}, b = {gb:+.2f}); '
                     + '; '.join(extra) + f'; [Aladin Lite]({aladin})')
    elif g['sky']:
        lines.append('- **Where**: MAST has no pointing for these exposures yet '
                     '(placeholder V1)')
    l3 = gs.get('l3') or {}
    done = {f: r for f, r in l3.items() if r.get('png')}
    if wants_l3(g):
        if done or any(r.get('skipped') for r in l3.values()):
            out = sum(r.get('n_left_out', 0) for r in done.values())
            lines.append('- **L3 on MAST**: ' + ', '.join(
                f'{f} {r["n_tiles"]} tiles' + (' (no picture)' if r.get('skipped') else '')
                for f, r in sorted(l3.items(), key=lambda kv: _filter_key(kv[0]))
                if r.get('png') or r.get('skipped'))
                + (f'; {out} tiles in a projection cell too far away not shown' if out else ''))
        elif gs.get('l3_checked'):
            lines.append(f'- **L3 on MAST**: none yet (checked {_fmt_t(gs["l3_checked"])} UTC)')
        else:
            lines.append('- **L3 on MAST**: not checked yet')
    if gs.get('dss_error') and not gs.get('dss'):
        lines.append(f'- DSS picture failed: {_md_escape(gs["dss_error"])}')
    imgs = []
    if gs.get('dss'):
        imgs.append((gs['dss'], 'DSS2 color with the WFI footprint'))
    for f, r in done.items():
        imgs.append((r['png'], f'L3 {f} from MAST previews'))
    if imgs:
        lines.append('')
        lines.append(' '.join(f'<img src="{html.escape(p)}" width="380" alt="{html.escape(a)}">'
                              for p, a in imgs))
    # the visits, folded
    lines += ['', f'<details><summary>{g["n_visits"]} visit{"s" * (g["n_visits"] != 1)}'
                  '</summary>', '',
              '| Visit | Start (UTC) | Exposures | Aperture |', '|---|---|---|---|']
    for vid in g['visit_ids']:
        v = visits[vid]
        aps = sorted({e['aperture'] for e in v['exposures'].values() if e['aperture']})
        lines.append(f'| {vid} | {_fmt_t(v["first_start"])} | {_exptime_text(v)} | '
                     f'{", ".join(aps)} |')
    lines += ['', '</details>', '']
    return '\n'.join(lines)


def week_markdown(week, groups, gstate, visits, now=None):
    """The weekly page: a table per program, then every group, newest on top."""
    now = now or _now()
    mon, sun = week_bounds(week)
    gs_ = sorted(groups, key=lambda g: g['first_start'] or '', reverse=True)
    sky = [g for g in gs_ if g['sky']]
    cal = [g for g in gs_ if not g['sky']]
    progs = {}
    for g in gs_:
        p = progs.setdefault(g['program'], {'title': g.get('title') or '', 'pi': g.get('pi') or '',
                                            'visits': 0, 'exp': 0, 'filters': set(),
                                            'types': set(), 'last': ''})
        p['visits'] += g['n_visits']
        p['exp'] += g['n_exposures']
        p['filters'] |= set(g['filters'])
        p['types'] |= set(g['types'])
        p['last'] = max(p['last'], g['last_start'] or '')
    n_vis = sum(g['n_visits'] for g in gs_)
    out = [f'# Roman WFI on MAST: week {week} ({mon:%b %d} – {sun:%b %d, %Y})', '',
           f'Updated {now:%Y-%m-%d %H:%M} UTC by `roman-mast-watch`: {n_vis} visits from '
           f'{len(progs)} programs that started this week (UTC), in {len(sky)} groups on '
           f'the sky and {len(cal)} of darks or lamp flats; newest first. '
           'A group = the visits of one program segment on one field. '
           '[All weeks](../README.md)', '']
    if progs:
        out += ['## Programs', '',
                '| Program | Title | PI | Visits | Exposures | Filters | Types | Last exposure (UTC) |',
                '|---|---|---|---:|---:|---|---|---|']
        for prog, p in sorted(progs.items(), key=lambda kv: kv[1]['last'], reverse=True):
            out.append(f'| {prog} | {_md_escape(p["title"])} | {_md_escape(p["pi"])} | '
                       f'{p["visits"]} | {p["exp"]} | '
                       f'{", ".join(sorted(p["filters"], key=_filter_key))} | '
                       f'{", ".join(sorted(t.replace("WFI_", "") for t in p["types"]))} | '
                       f'{_fmt_t(p["last"])} |')
        out.append('')
    if sky:
        out += ['## On the sky', '']
        out += [group_markdown(g, gstate.get(g['id'], {}), visits) for g in sky]
    if cal:
        out += ['## Darks and lamp flats', '',
                '| Start (UTC) | Program | Segment | Visits | First visit | Exposures | Type |',
                '|---|---|---|---:|---|---|---|']
        for g in cal:
            out.append(f'| {_fmt_t(g["first_start"])} | {g["program"]} | '
                       f'{describe_segment(g["segment"])} | {g["n_visits"]} | {g["id"]} | '
                       f'{_exptime_text(g)} | '
                       f'{", ".join(t.replace("WFI_", "") for t in g["types"])} |')
        out.append('')
    return '\n'.join(out)


def index_markdown(weeks, now=None):
    """The top page: one line per week, newest first.
    `weeks` = {week: [{'program', 'n_visits', 'n_exposures'}, ...]}."""
    now = now or _now()
    out = ['# Roman WFI on MAST: weekly logs', '',
           f'Written by `roman-mast-watch`; updated {now:%Y-%m-%d %H:%M} UTC. '
           'One page per ISO week of observation (Monday to Sunday, UTC).', '',
           '| Week | Dates | Programs | Visits | Exposures |', '|---|---|---|---:|---:|']
    for week in sorted(weeks, reverse=True):
        recs = weeks[week]
        mon, sun = week_bounds(week)
        progs = sorted({r['program'] for r in recs})
        out.append(f'| [{week}]({week}/README.md) | {mon:%b %d} – {sun:%b %d} | '
                   f'{", ".join(str(p) for p in progs)} | '
                   f'{sum(r["n_visits"] for r in recs)} | '
                   f'{sum(r["n_exposures"] for r in recs)} |')
    out.append('')
    return '\n'.join(out)


def write_text(path, text):
    os.makedirs(os.path.dirname(path) or '.', exist_ok=True)
    tmp = path + '.tmp'
    with open(tmp, 'w') as f:
        f.write(text)
    os.replace(tmp, path)


def write_pages(out, state, groups, weeks_touched, now=None):
    """Rewrite the pages of `weeks_touched` and the index."""
    by_week = {}
    for g in groups:
        if g.get('week'):
            by_week.setdefault(g['week'], []).append(g)
    for week in sorted(weeks_touched):
        write_text(os.path.join(out, week, 'README.md'),
                   week_markdown(week, by_week.get(week, []), state['groups'],
                                 state['visits'], now))
    weeks = {w: [{'program': g['program'], 'n_visits': g['n_visits'],
                  'n_exposures': g['n_exposures']} for g in gs] for w, gs in by_week.items()}
    for w, recs in state.get('week_summary', {}).items():      # pruned from the state
        weeks.setdefault(w, recs)
    for w in weeks_touched:
        weeks.setdefault(w, [])
    write_text(os.path.join(out, 'README.md'), index_markdown(weeks, now))


# ---------------------------------------------------------------------------
# State
# ---------------------------------------------------------------------------

def load_state(path):
    st = {}
    if os.path.exists(path):
        with open(path) as f:
            st = json.load(f)
    st.setdefault('version', STATE_VERSION)
    for k in ('visits', 'groups', 'week_summary'):
        st.setdefault(k, {})
    st.setdefault('polls', [])
    return st


def save_state(path, state):
    write_text(path, json.dumps(state, indent=1, sort_keys=True, default=str))


def prune_state(state, now, keep_weeks=KEEP_WEEKS):
    """Drop visits whose week is more than keep_weeks old (their pages stay;
    the index keeps a one-line summary of each)."""
    cutoff = iso_week(now - dt.timedelta(weeks=keep_weeks))
    drop = [vid for vid, v in state['visits'].items() if (v.get('week') or '9') < cutoff]
    for vid in drop:
        v = state['visits'].pop(vid)
        state['week_summary'].setdefault(v['week'], []).append(
            {'program': v['program'], 'n_visits': 1, 'n_exposures': v['n_exposures']})
    return drop


def prune_cache(cache, days):
    """Delete cached DSS cutouts and MAST previews downloaded more than `days`
    days ago (pictures already made keep working). Returns the count."""
    cutoff = time.time() - days * 86400
    n = 0
    for sub in ('dss', 'l3'):
        d = os.path.join(cache, sub)
        for name in (os.listdir(d) if os.path.isdir(d) else []):
            path = os.path.join(d, name)
            try:
                if os.path.getmtime(path) < cutoff:
                    os.remove(path)
                    n += 1
            except OSError:
                pass
    return n


# ---------------------------------------------------------------------------
# One poll
# ---------------------------------------------------------------------------

def poll(args, missions=None, now=None):
    """Query MAST once, update state, pictures and pages. Returns a summary dict."""
    now = now or _now()
    out = os.path.abspath(os.path.expanduser(args.out))
    cache = os.path.join(out, 'cache')
    state_path = os.path.join(out, 'state.json')
    state = load_state(state_path)
    t0 = time.monotonic()
    if missions is None:
        missions = connect(login=args.login)
    table = query_exposures(missions, args.days, args.programs)
    found = visits_from_table(table)
    if not args.list_darks:
        found = {k: v for k, v in found.items() if v['sky']}
    new, updated = merge_visits(state['visits'], found, now)
    _log(f'MAST: {0 if table is None else len(table)} exposures in the last {args.days:g} d, '
         f'{len(found)} visits; {len(new)} new, {len(updated)} with more exposures '
         f'({time.monotonic() - t0:.0f} s)')
    prune_state(state, now)
    groups = group_visits(state['visits'])
    gstate = state['groups']
    ids = {g['id'] for g in groups}
    for gid in [k for k in gstate if k not in ids]:
        gstate.pop(gid)                      # regrouped or pruned
    changed = [g for g in groups if gstate.get(g['id'], {}).get('signature') != g['signature']]
    touched = {g['week'] for g in changed if g.get('week')}
    for g in changed:
        gs = gstate.setdefault(g['id'], {})
        gs['signature'] = g['signature']
        gs['attitude'] = attitude(g)
    # DSS: changed groups and earlier failures
    todo = [g for g in groups if g['sky'] and g['ra'] is not None
            and gstate[g['id']].get('dss_signature') != g['signature']]
    if todo and not args.no_dss:
        _log(f'DSS pictures for {len(todo)} group(s)')
        with ThreadPoolExecutor(4) as ex:
            list(ex.map(lambda g: do_dss(g, gstate[g['id']], out, cache), todo))
        touched |= {g['week'] for g in todo}
    # L3: groups without (all) their pictures, newest first, at most --max-l3
    n_l3 = 0
    if not args.no_l3:
        cand = [g for g in groups if needs_l3(g, gstate[g['id']], now, args.l3_days,
                                               args.l3_recheck_hours)]
        cand.sort(key=lambda g: g['last_start'] or '', reverse=True)
        cand = cand[:args.max_l3]
        if cand:
            _log(f'checking MAST for L3 tiles of {len(cand)} group(s)')
        with ThreadPoolExecutor(2) as ex:      # 4 threads hit MAST HTTP 429
            made = list(ex.map(lambda g: do_l3(g, gstate[g['id']], missions, out, cache,
                                               args.l3_size, now,
                                               max_filters=args.l3_filters,
                                               max_tiles=args.l3_max_tiles), cand))
        n_l3 = sum(made)
        touched |= {g['week'] for g in cand if g.get('week')}   # "checked" time changed
    touched.add(iso_week(now))               # this week's page always exists
    prune_cache(cache, max(args.days, args.l3_days) + 7)
    summary = {'time': _iso(now), 'exposures': 0 if table is None else len(table),
               'visits': len(found), 'new_visits': len(new), 'updated_visits': len(updated),
               'changed_groups': len(changed), 'l3_pictures': n_l3,
               'seconds': round(time.monotonic() - t0, 1)}
    state['polls'] = (state['polls'] + [summary])[-50:]
    state['version'] = STATE_VERSION
    write_pages(out, state, groups, touched, now)
    save_state(state_path, state)
    for g in changed:
        _log(f'{"new" if g["first_seen"] == _iso(now) else "more"}: '
             f'{_fmt_t(g["first_start"])}  {g["program"]}  {describe_segment(g["segment"])}  '
             f'{g["n_visits"]} visits  {g["n_exposures"]} exp  {",".join(g["filters"])}  '
             f'{g.get("title", "")[:40]}')
    _log(f'pages: {os.path.join(out, "README.md")} ({", ".join(sorted(touched))}); '
         f'{summary["seconds"]:.0f} s')
    return summary


def rebuild(args):
    """Rewrite every page from state.json (no MAST)."""
    out = os.path.abspath(os.path.expanduser(args.out))
    state = load_state(os.path.join(out, 'state.json'))
    groups = group_visits(state['visits'])
    weeks = {g['week'] for g in groups if g.get('week')}
    write_pages(out, state, groups, weeks | {iso_week(_now())})
    _log(f'rewrote {len(weeks)} week page(s) from state.json')


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def _programs(s):
    if not s:
        return None
    return [int(p) for p in str(s).replace(' ', '').split(',') if p]


@roman_cmdlog.logged('roman-mast-watch')
def main(argv=None):
    global VERBOSE
    ap = argparse.ArgumentParser(
        prog='roman-mast-watch', description=__doc__.split('\n\n')[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog='\n\n'.join(__doc__.split('\n\n')[1:]))
    ap.add_argument('--out', default=os.environ.get('ROMAN_MAST_WATCH_DIR', 'roman-mast-watch'),
                    help='Output folder (pages, pictures, state.json, cache). Default '
                         '$ROMAN_MAST_WATCH_DIR, else ./roman-mast-watch')
    ap.add_argument('--once', action='store_true', help='One poll, then exit')
    ap.add_argument('--interval', type=float, default=30.0,
                    help='Minutes between polls (default 30)')
    ap.add_argument('--days', type=float, default=7.0,
                    help='Look at exposures that started in the last DAYS days (default 7; '
                         'MAST adds files hours to days after the observation)')
    ap.add_argument('--programs', type=_programs, default=None,
                    help="Only these programs, e.g. '1084,1043' (default all)")
    ap.add_argument('--no-darks', dest='list_darks', action='store_false',
                    help='Leave darks and lamp flats out of the pages')
    ap.add_argument('--no-dss', action='store_true', help='No DSS pictures (no CDS requests)')
    ap.add_argument('--no-l3', action='store_true', help='No L3 pictures')
    ap.add_argument('--l3-size', choices=('thumb', 'preview'), default='thumb',
                    help="MAST's picture per L3 tile: thumb = 256 px (10-200 kB, ~1\"/px; "
                         'default), preview = 1080 px (~150 kB, ~0.25"/px)')
    ap.add_argument('--l3-filters', type=int, default=1,
                    help='L3 pictures for at most this many filters per group, those with '
                         'the most tiles (default 1; the page lists the others)')
    ap.add_argument('--l3-max-tiles', type=int, default=400,
                    help='At most this many tile previews per picture: every skycell once '
                         '(latest visit), then earlier visits filling it in (default 400)')
    ap.add_argument('--l3-days', type=float, default=None,
                    help='Keep looking for L3 tiles until this many days after a group '
                         '(default: --days)')
    ap.add_argument('--l3-recheck-hours', type=float, default=6.0,
                    help='Ask MAST again for a group without L3 tiles after this many '
                         'hours (default 6)')
    ap.add_argument('--max-l3', type=int, default=40,
                    help='At most this many groups checked for L3 tiles per poll, newest '
                         'first (default 40; the rest on later polls)')
    ap.add_argument('--l3-average', action='store_true',
                    help='Average L3 previews where tiles overlap (default: latest on top)')
    ap.add_argument('--l3-match', action='store_true',
                    help='Level each L3 preview to its neighbors (MAST stretches each on its own)')
    ap.add_argument('--l3-per-pointing', type=int, default=2,
                    help='Visits shown per pointing in the L3 picture, latest first (0 = all)')
    ap.add_argument('--login', action='store_true',
                    help='Log in with MAST_API_TOKEN (proprietary data); default anonymous')
    ap.add_argument('--rebuild', action='store_true',
                    help='Rewrite the pages from state.json and exit (no MAST)')
    ap.add_argument('--quiet', action='store_true', help='Less output')
    args = ap.parse_args(argv)
    global L3_AVERAGE, L3_MATCH, L3_PER_POINTING
    L3_AVERAGE, L3_MATCH, L3_PER_POINTING = args.l3_average, args.l3_match, args.l3_per_pointing
    if args.l3_days is None:
        args.l3_days = args.days
    VERBOSE = not args.quiet
    if args.rebuild:
        rebuild(args)
        return 0
    missions = None
    while True:
        try:
            if missions is None:
                missions = connect(login=args.login)
            poll(args, missions)
        except KeyboardInterrupt:
            raise
        except Exception as exc:            # noqa: BLE001 - a watchdog keeps going
            _log(f'poll failed: {type(exc).__name__}: {exc}')
            missions = None                  # new session next time
            if args.once:
                return 1
        if args.once:
            return 0
        _log(f'next poll in {args.interval:g} min')
        time.sleep(max(1.0, args.interval * 60))


if __name__ == '__main__':
    sys.exit(main())
