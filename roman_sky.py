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

Positions come from the exposure's source tables (`*_point_sources.csv`, else
`*_sources.csv` / `*_extended_sources.csv`): field centre = median source
position, range = min/max over the sources. Without a source table (or with
`--positions v1`), the V1 pointing in `*_metadata.csv` is used instead; V1 is the
telescope axis, about 0.6 deg from the WFI field centre, and gives no range.

Outputs (default `{root}/analysis/sky/`):

    sky_equatorial.png      Mollweide maps, east to the left
    sky_galactic.png
    sky_ecliptic.png
    sky_map.html            interactive map (plotly.js from its CDN): switch
                            frame and projection, zoom, hover a field for its
                            details, click legend entries to hide programs,
                            overlay your own CSV of RA/Dec positions
    sky_exposures.csv       one row per exposure: centre, RA/Dec range, filter
    sky_fields.csv          one row per binned field
    sky_programs.csv        one row per program

Usage
-----
    roman-sky /data/phot                         # every program folder
    roman-sky /data/phot --programs 1043,1062    # a few programs
    roman-sky /data/phot --bin-deg 5 --out-dir sky
    roman-sky /data/phot --positions v1          # skip the source tables (faster)
"""

import argparse
import csv
import html
import json
import os
import re
import sys

import numpy as np

import roman_cmdlog

FRAMES = ('equatorial', 'galactic', 'ecliptic')
CVZ_ECL_LAT = 54.0         # deg; Roman continuous viewing zones are |beta| > 54
GAL_BAND = 10.0            # deg; dotted lines at |b| = 10 around the plane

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
    """Program folders under `root` (folders holding exposure output)."""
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
        if find_exposure_dirs(path):
            out.append((d, path))
    return out


def find_exposure_dirs(program_dir):
    """Exposure folders of one program: `exposures/{label}/` (or the older
    `{label}/` directly under the program), each holding `{label}_metadata.csv`
    or a source table."""
    out = []
    for parent in (os.path.join(program_dir, 'exposures'), program_dir):
        if not os.path.isdir(parent):
            continue
        for label in sorted(os.listdir(parent)):
            d = os.path.join(parent, label)
            if not os.path.isdir(d) or os.path.islink(d):
                continue
            if any(os.path.exists(os.path.join(d, f'{label}_{k}.csv'))
                   for k in ('metadata',) + _SOURCE_TABLES):
                out.append((label, d))
        if out:
            break
    return out


def _read_csv_row(path):
    with open(path, newline='') as f:
        return next(csv.DictReader(f), None) or {}


def _float(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return np.nan
    return v


def _source_positions(exp_dir, label):
    """(ra, dec) arrays from the first source table that has them, plus its name."""
    from astropy.table import Table
    for kind in _SOURCE_TABLES:
        path = os.path.join(exp_dir, f'{label}_{kind}.csv')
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


def read_exposure(program, label, exp_dir, positions='sources'):
    """One exposure's record: identity, time, centre and RA/Dec range."""
    meta = {}
    mpath = os.path.join(exp_dir, f'{label}_metadata.csv')
    if os.path.exists(mpath):
        meta = _read_csv_row(mpath)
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
    rec.update(ra_v1=ra_v1, dec_v1=dec_v1)

    ra = dec = None
    if positions == 'sources':
        ra, dec, kind = _source_positions(exp_dir, label)
    if ra is not None:
        c = lonlat_extent(ra, dec)
        rec.update(ra=c[0], dec=c[1], ra_min=c[2], ra_max=c[3], dec_min=c[4], dec_max=c[5],
                   radius_deg=float(ang_sep(c[0], c[1], ra, dec).max()),
                   n_sources=len(ra), pos_from=kind)
    elif np.isfinite(ra_v1) and np.isfinite(dec_v1):
        rec.update(ra=ra_v1 % 360.0, dec=dec_v1, ra_min=np.nan, ra_max=np.nan,
                   dec_min=np.nan, dec_max=np.nan, radius_deg=np.nan, n_sources=0,
                   pos_from='v1')
    else:
        return None
    return rec


def scan(root, programs=None, positions='sources'):
    """Every exposure record under `root`, program by program."""
    rows, skipped = [], 0
    progs = find_programs(root, programs)
    for prog, pdir in progs:
        n0 = len(rows)
        for label, d in find_exposure_dirs(pdir):
            rec = read_exposure(prog, label, d, positions)
            if rec is None:
                skipped += 1
                continue
            rows.append(rec)
        _log(f'{prog}: {len(rows) - n0} exposures')
    if skipped:
        _log(f'{skipped} exposure folder(s) without a position (no sources, no V1) skipped')
    if rows:
        fr = to_frames([r['ra'] for r in rows], [r['dec'] for r in rows])
        for i, r in enumerate(rows):
            r['gal_l'], r['gal_b'] = fr['galactic'][0][i], fr['galactic'][1][i]
            r['ecl_lon'], r['ecl_lat'] = fr['ecliptic'][0][i], fr['ecliptic'][1][i]
    return rows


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
                'pos_from': 'v1' if all(m['pos_from'] == 'v1' for m in mem) else 'sources',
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


def write_csv(rows, path, columns=None):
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
            + ('<br><i>V1 pointing (no source table)</i>' if f['pos_from'] == 'v1' else ''))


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


def write_html(fields, programs, styles, curves, path, *, title, bin_deg):
    traces, updates, layout = build_plotly(fields, styles, curves, title=title)
    n_exp = sum(p['n_exposures'] for p in programs)
    note = (f'{len(programs)} programs, {len(fields)} fields, {n_exp} exposures. '
            f'One marker per field (exposures of a program within {bin_deg:g}° of the '
            f'field\'s first exposure); marker size grows with the number of exposures. '
            f'Click a legend entry to hide a program, double-click to show only it. '
            f'Drag to pan, scroll to zoom; on the globe, drag to rotate.')
    out = (_HTML.replace('__TITLE__', html.escape(title))
           .replace('__PLOTLY__', PLOTLY_JS)
           .replace('__NOTE__', html.escape(note))
           .replace('__TABLE__', _table_html(programs, styles))
           .replace('__BASE_TITLE__', json.dumps(html.escape(title)))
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
    ap.add_argument('--positions', choices=('sources', 'v1'), default='sources',
                    help='sources: centre and range from each exposure\'s source table '
                         '(falls back to V1 without one); v1: only the V1 pointing from '
                         'the metadata CSV (faster, ~0.6 deg off the WFI centre, no range)')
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

    exposures = scan(root, args.programs, args.positions)
    if not exposures:
        _log(f'no program folders with exposure output under {root}')
        return 1
    fields = bin_fields(exposures, args.bin_deg)
    programs = program_summary(fields)
    styles = program_styles([p['program'] for p in programs])
    n_v1 = sum(r['pos_from'] == 'v1' for r in exposures)
    _log(f'{len(programs)} programs, {len(exposures)} exposures, {len(fields)} fields'
         + (f' ({n_v1} exposures placed by V1 pointing)' if n_v1 else ''))

    out_dir = args.out_dir or os.path.join(root, 'analysis', 'sky')
    os.makedirs(out_dir, exist_ok=True)
    out = lambda s: os.path.join(out_dir, f'{args.name}_{s}')     # noqa: E731
    title = args.title or os.path.basename(root.rstrip('/')) or root

    write_csv(exposures, out('exposures.csv'),
              ['program', 'exp_label', 'visit_id', 'exposure', 'pass', 'observation', 'filter',
               'exp_start', 'ra', 'dec', 'ra_min', 'ra_max', 'dec_min', 'dec_max',
               'radius_deg', 'gal_l', 'gal_b', 'ecl_lon', 'ecl_lat', 'ra_v1', 'dec_v1',
               'n_sources', 'pos_from'])
    write_csv(fields, out('fields.csv'),
              ['program', 'field', 'ra', 'dec', 'ra_min', 'ra_max', 'dec_min', 'dec_max',
               'gal_l', 'gal_b', 'ecl_lon', 'ecl_lat', 'in_cvz', 'n_exposures', 'n_visits',
               'filters', 'passes', 'first_start', 'last_start', 'pos_from'])
    write_csv(programs, out('programs.csv'))

    curves = reference_curves()
    for fr in frames:
        plot_frame(fields, styles, curves, fr, out(f'{fr}.png'), title=title,
                   labels=not args.no_labels)
    if not args.no_html:
        write_html(fields, programs, styles, curves, out('map.html'), title=title,
                   bin_deg=args.bin_deg)
    return 0


if __name__ == '__main__':
    sys.exit(main())
