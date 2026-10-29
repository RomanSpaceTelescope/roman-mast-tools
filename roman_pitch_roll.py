#!/usr/bin/env python3
"""
roman_pitch_roll.py
-------------------
Check (and fill) the pitch and roll that roman-phot writes to each exposure's
`{exp}_metadata.csv` (issue #209): are they the boresight (V1) values, not
those of the WFI aperture?

roman-phot computes them with `roman_mast.compute_pitch_roll` (roman_opup_tools'
RomanPointing) from MAST's `ra_v1`, `dec_v1`, `pa_v3` and the exposure start:

    pitch = angle(V1, Sun) - 90 deg          (Sun seen from Roman, JPL Horizons)
    roll  = nominal PA_V3 - PA_V3            (nominal: +V3 towards the Sun)

MAST's V1 is the L2 file's `meta.pointing.ra_v1/dec_v1`, which is the V1 axis
of the file's own WCS (v2v3 -> world at V2 = V3 = 0) to <= 6", so these are
boresight values. The WFI_CEN aperture is 0.55 deg from V1 (SIAF V2/V3 =
1686.5", -1014.7"); pitch/roll there differ from the boresight ones by +0.16
to +0.39 deg (pitch) and -0.34 to +0.28 deg (roll) over 13 programs:
docs/reference/telemetry.md.

This module recomputes both from the metadata's own columns (`ra_deg`,
`dec_deg` = V1, `pa_v3_deg`, `exp_start`) without roman_opup_tools: the Sun
seen from Roman from JPL Horizons (`@roman`, one hourly query per stretch of
dates, interpolated; opup asks Horizons once per exposure), and the WFI_CEN
position from V1 + PA_V3 + the SIAF offset. Each exposure gets a verdict:

    boresight   stored values match the boresight values (within --tol)
    aperture    they match the WFI_CEN values instead
    differs     neither
    missing     no pitch/roll stored (e.g. roman_opup_tools not installed)
    no_pa_v3    no PA_V3 in the metadata: pitch checked, roll not
    no_pointing no V1 or start time; placeholder = MAST's V1 RA = Dec = 1

CLI `roman-pitch-roll PATH ...` (output root, program folder, exposure
folder): writes `pitch_roll_check.csv` to `--out-dir` (default
`<first PATH>/analysis/pitch_roll`) and prints the verdict counts per
program. `--fill` writes the boresight values into metadata that has none;
`--fix` also replaces `aperture` / `differs` ones. Only `pitch_deg` and
`roll_deg` change, other cells stay byte-identical (roman-background's cache
picks the new values up by the file's mtime).
"""

from __future__ import annotations

import argparse
import csv
import os
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

import roman_cmdlog

# WFI_CEN in the Roman SIAF (roman_siaf_inflight_20261021.xml, as
# roman_opup_tools ships it): arcsec from V1.
WFI_CEN_V2 = 1686.548
WFI_CEN_V3 = -1014.664
DEFAULT_TOL = 0.01          # deg; Horizons' Sun from opup vs here differ by ~1"
HORIZONS_STEP_H = 1         # hourly Sun, linear in between (< 0.1" error)
SPAN_GAP_DAYS = 2.0         # dates further apart than this get separate queries
VERDICTS = ('boresight', 'aperture', 'differs', 'missing', 'no_pa_v3', 'no_pointing',
            'placeholder')
CHECK_COLUMNS = ('program', 'exp_label', 'exp_start', 'ra_v1', 'dec_v1', 'pa_v3',
                 'pitch_stored', 'roll_stored', 'pitch_boresight', 'roll_boresight',
                 'pitch_aperture', 'roll_aperture', 'dpitch_boresight', 'droll_boresight',
                 'dpitch_aperture', 'droll_aperture', 'sun_angle', 'verdict', 'action')


def _log(msg):
    print(f'[roman_pitch_roll] {msg}', file=sys.stderr, flush=True)


# ---------------------------------------------------------------------------
# geometry
# ---------------------------------------------------------------------------

def unit(ra, dec):
    """Unit vector(s) (..., 3) from RA/Dec in deg."""
    ra, dec = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], -1)


def radec(v):
    v = np.asarray(v, float)
    v = v / np.linalg.norm(v, axis=-1, keepdims=True)
    return np.degrees(np.arctan2(v[..., 1], v[..., 0])) % 360, np.degrees(np.arcsin(v[..., 2]))


def _north_east(p):
    """Local north and east unit vectors at p (..., 3)."""
    z = np.array([0.0, 0.0, 1.0])
    n = z - p[..., 2:3] * p
    n = n / np.linalg.norm(n, axis=-1, keepdims=True)
    return n, np.cross(n, p)


def position_angle(p, q):
    """Position angle (deg E of N) at p of the great circle towards q (or of
    the tangent direction q)."""
    n, e = _north_east(p)
    t = q - np.sum(q * p, -1, keepdims=True) * p
    return np.degrees(np.arctan2(np.sum(t * e, -1), np.sum(t * n, -1))) % 360


def wrap180(a):
    return (np.asarray(a, float) + 180) % 360 - 180


def pitch_roll(v1, pa_v3, sun):
    """(pitch, roll) in deg, roman_opup_tools' convention: pitch = angle(V1,
    Sun) - 90; roll = nominal PA_V3 (+V3 in the V1-Sun plane, towards the
    Sun) - PA_V3, wrapped to [-180, 180). `v1`, `sun`: unit vectors."""
    pitch = np.degrees(np.arccos(np.clip(np.sum(v1 * sun, -1), -1, 1))) - 90
    roll = wrap180(position_angle(v1, sun) - np.asarray(pa_v3, float))
    return pitch, roll


def attitude(ra_v1, dec_v1, pa_v3):
    """Body axes (V1, V2, V3) as sky unit vectors (..., 3, 3): columns V1, V2,
    V3. +V3 at V1 points at PA_V3 (E of N); V1 x V2 = V3."""
    v1 = unit(ra_v1, dec_v1)
    n, e = _north_east(v1)
    pa = np.radians(np.asarray(pa_v3, float))[..., None]
    v3 = n * np.cos(pa) + e * np.sin(pa)
    v2 = np.cross(v3, v1)
    return np.stack([v1, v2, v3], -1)


def tel_to_sky(att, v2, v3):
    """Sky unit vector of the point (V2, V3) arcsec (pysiaf convention)."""
    a, b = np.radians(v2 / 3600.0), np.radians(v3 / 3600.0)
    body = np.array([np.cos(a) * np.cos(b), np.sin(a) * np.cos(b), np.sin(b)])
    return att @ body


def aperture_pitch_roll(ra_v1, dec_v1, pa_v3, sun, v2=WFI_CEN_V2, v3=WFI_CEN_V3):
    """(pitch, roll) at an aperture (default WFI_CEN): what the formulas give
    when fed the aperture's position and the V3 position angle there instead
    of V1's."""
    att = attitude(ra_v1, dec_v1, pa_v3)
    p = tel_to_sky(att, v2, v3)
    pa_ap = position_angle(p, att[..., :, 2])       # +V3 seen from the aperture
    return pitch_roll(p, pa_ap, sun)


# ---------------------------------------------------------------------------
# Sun seen from Roman (JPL Horizons)
# ---------------------------------------------------------------------------

def _spans(jd, gap=SPAN_GAP_DAYS):
    jd = np.sort(np.unique(jd))
    if not len(jd):
        return []
    cuts = np.flatnonzero(np.diff(jd) > gap) + 1
    return [(g[0], g[-1]) for g in np.split(jd, cuts)]


def horizons_sun(t0, t1, step_h=HORIZONS_STEP_H):
    """(jd_tdb, unit vectors) of the Sun seen from Roman between two astropy
    Times, hourly, ICRF equatorial (Horizons `@roman`, refplane earth)."""
    from astroquery.jplhorizons import Horizons
    h = Horizons(id='10', location='@roman',
                 epochs={'start': t0.tdb.iso[:16], 'stop': t1.tdb.iso[:16],
                         'step': f'{int(step_h)}h'})
    v = h.vectors(refplane='earth')
    xyz = np.stack([np.asarray(v[k], float) for k in ('x', 'y', 'z')], -1)
    return np.asarray(v['datetime_jd'], float), xyz / np.linalg.norm(xyz, axis=-1, keepdims=True)


def sun_vectors(times, fetch=horizons_sun):
    """Sun unit vectors seen from Roman at `times` (astropy Time array): one
    Horizons query per stretch of dates (hourly grid + 1 h either side),
    linear interpolation, renormalised. `fetch(t0, t1)` -> (jd_tdb, xyz)."""
    from astropy.time import Time
    import astropy.units as u
    jd = np.atleast_1d(times.tdb.jd)
    out = np.full((len(jd), 3), np.nan)
    for a, b in _spans(jd):
        t0 = Time(np.floor(a * 24) / 24, format='jd', scale='tdb') - 1 * u.hour
        t1 = Time(np.ceil(b * 24) / 24, format='jd', scale='tdb') + 1 * u.hour
        gj, gx = fetch(t0, t1)
        sel = (jd >= a) & (jd <= b)
        for k in range(3):
            out[sel, k] = np.interp(jd[sel], gj, gx[:, k])
    return out / np.linalg.norm(out, axis=-1, keepdims=True)


# ---------------------------------------------------------------------------
# check / fill roman-phot metadata
# ---------------------------------------------------------------------------

def _float(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return np.nan


def read_metadata(exps, workers=8):
    """One record per (label, folder) from `{label}_metadata.csv` (None when
    the folder has none)."""
    import roman_nea

    def one(job):
        label, d = job
        path = os.path.join(d, f'{label}_metadata.csv')
        rows = roman_nea.read_csv_rows(path)
        if not rows:
            return None
        m = rows[0]
        return dict(program=roman_nea._program_of(label), exp_label=label, path=path,
                    exp_start=(m.get('exp_start') or '').strip(),
                    ra_v1=_float(m.get('ra_deg')), dec_v1=_float(m.get('dec_deg')),
                    pa_v3=_float(m.get('pa_v3_deg')),
                    pitch_stored=_float(m.get('pitch_deg')),
                    roll_stored=_float(m.get('roll_deg')))
    with ThreadPoolExecutor(max(1, workers)) as ex:
        return [r for r in ex.map(one, exps) if r is not None]


def _placeholder(ra, dec):
    return abs(ra - 1) < 1e-9 and abs(dec - 1) < 1e-9


def check(records, tol=DEFAULT_TOL, sun=sun_vectors):
    """Adds boresight and WFI_CEN pitch/roll, their differences from the
    stored values and a verdict to each record (in place); returns them."""
    from astropy.time import Time
    for r in records:
        for k in CHECK_COLUMNS:
            r.setdefault(k, np.nan if k not in ('verdict', 'action') else '')
    ok = []
    for r in records:
        if not r['exp_start'] or not (np.isfinite(r['ra_v1']) and np.isfinite(r['dec_v1'])):
            r['verdict'] = 'no_pointing'
        elif _placeholder(r['ra_v1'], r['dec_v1']):
            r['verdict'] = 'placeholder'
        else:
            try:
                r['_t'] = Time(r['exp_start'].replace(' ', 'T'), scale='utc')
            except ValueError:
                r['verdict'] = 'no_pointing'
                continue
            ok.append(r)
    if not ok:
        return records
    s = sun(Time([r['_t'] for r in ok]))
    ra = np.array([r['ra_v1'] for r in ok])
    dec = np.array([r['dec_v1'] for r in ok])
    pa = np.array([r['pa_v3'] for r in ok])
    v1 = unit(ra, dec)
    pb, rb = pitch_roll(v1, np.nan_to_num(pa), s)
    pa_ok = np.isfinite(pa)
    pap, rap = aperture_pitch_roll(ra, dec, np.nan_to_num(pa), s)
    for i, r in enumerate(ok):
        del r['_t']
        r['sun_angle'] = float(pb[i] + 90)
        r['pitch_boresight'] = float(pb[i])
        r['roll_boresight'] = float(rb[i]) if pa_ok[i] else np.nan
        if pa_ok[i]:
            r['pitch_aperture'], r['roll_aperture'] = float(pap[i]), float(rap[i])
        r['dpitch_boresight'] = r['pitch_stored'] - r['pitch_boresight']
        r['droll_boresight'] = float(wrap180(r['roll_stored'] - r['roll_boresight']))
        r['dpitch_aperture'] = r['pitch_stored'] - r['pitch_aperture']
        r['droll_aperture'] = float(wrap180(r['roll_stored'] - r['roll_aperture']))
        r['verdict'] = _verdict(r, tol)
    return records


def _close(*d, tol):
    return all(np.isfinite(x) and abs(x) <= tol for x in d)


def _verdict(r, tol):
    if not np.isfinite(r['pitch_stored']):
        return 'missing'
    if not np.isfinite(r['pa_v3']):
        return 'no_pa_v3' if _close(r['dpitch_boresight'], tol=tol) else 'differs'
    if _close(r['dpitch_boresight'], r['droll_boresight'], tol=tol):
        return 'boresight'
    if _close(r['dpitch_aperture'], r['droll_aperture'], tol=tol):
        return 'aperture'
    return 'differs'


def apply_fixes(records, *, fill=False, fix=False):
    """Writes the boresight pitch/roll into the metadata: `fill` where none is
    stored, `fix` also over aperture/differs values. Sets `action`."""
    import roman_nea
    n = 0
    for r in records:
        if r['verdict'] == 'missing':
            want = fill or fix
        else:
            want = fix and r['verdict'] in ('aperture', 'differs')
        if not want or not np.isfinite(r['pitch_boresight']):
            continue
        vals = {'pitch_deg': r['pitch_boresight']}
        if np.isfinite(r['roll_boresight']):
            vals['roll_deg'] = r['roll_boresight']
        roman_nea.set_csv_columns(r['path'], vals, missing='')
        r['action'] = 'filled' if r['verdict'] == 'missing' else 'fixed'
        n += 1
    return n


def write_check_csv(records, path):
    os.makedirs(os.path.dirname(path) or '.', exist_ok=True)
    with open(path, 'w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(CHECK_COLUMNS)
        for r in records:
            w.writerow(['' if isinstance(r[k], float) and not np.isfinite(r[k])
                        else (f'{r[k]:.6f}' if isinstance(r[k], float) else r[k])
                        for k in CHECK_COLUMNS])


def summarize(records):
    """Text lines: verdict counts per program and the largest differences."""
    progs = sorted({r['program'] for r in records}, key=lambda p: (len(p), p))
    lines = [f'{"program":>8}  ' + '  '.join(f'{v:>11}' for v in VERDICTS)]
    for p in progs + ['all']:
        rs = [r for r in records if p == 'all' or r['program'] == p]
        lines.append(f'{p:>8}  ' + '  '.join(
            f'{sum(r["verdict"] == v for r in rs):>11d}' for v in VERDICTS))

    def mx(key, verdict=None):
        x = [abs(r[key]) for r in records if np.isfinite(r[key])
             and (verdict is None or r['verdict'] == verdict)]
        return f'{max(x):.4f}' if x else '-'
    lines.append(f'max |stored - boresight|: pitch {mx("dpitch_boresight", "boresight")}, '
                 f'roll {mx("droll_boresight", "boresight")} deg (boresight rows)')
    ap = [r for r in records if np.isfinite(r['pitch_aperture'])]
    if ap:
        dp = np.array([r['pitch_aperture'] - r['pitch_boresight'] for r in ap])
        dr = wrap180(np.array([r['roll_aperture'] - r['roll_boresight'] for r in ap]))
        lines.append(f'WFI_CEN - boresight over {len(ap)} exposures: pitch '
                     f'{dp.min():+.3f} .. {dp.max():+.3f}, roll {dr.min():+.3f} .. '
                     f'{dr.max():+.3f} deg')
    return lines


def run(args):
    import roman_nea
    exps = roman_nea.find_exposures(args.paths)
    if args.programs:
        want = {p.strip().lstrip('0') for p in args.programs.split(',')}
        exps = [(l, d) for l, d in exps if roman_nea._program_of(l) in want]
    records = read_metadata(exps, workers=args.workers)
    if not records:
        _log('no roman-phot exposure folders with a metadata CSV found')
        return 1
    _log(f'{len(records)} exposure(s) with metadata')
    try:
        check(records, tol=args.tol)
    except Exception as exc:                   # noqa: BLE001 - Horizons down, no network
        _log(f'Sun position from JPL Horizons failed: {type(exc).__name__}: {exc}')
        return 2
    n = apply_fixes(records, fill=args.fill, fix=args.fix)
    out_dir = args.out_dir or os.path.join(args.paths[0], 'analysis', 'pitch_roll')
    out = os.path.join(out_dir, 'pitch_roll_check.csv')
    write_check_csv(records, out)
    for line in summarize(records):
        print(line)
    sys.stdout.flush()
    if args.fill or args.fix:
        _log(f'{n} metadata file(s) rewritten')
    _log(f'-> {out}')
    bad = sum(r['verdict'] in ('aperture', 'differs') for r in records)
    return 3 if bad and not args.fix else 0


_EPILOG = """\
examples:
  roman-pitch-roll $ROMAN_PHOT_OUTPUT_ROOT               # check every exposure
  roman-pitch-roll ROOT --programs 1020,1043             # only these programs
  roman-pitch-roll ROOT --fill                           # add missing pitch/roll
  roman-pitch-roll ROOT --fix                            # + replace non-boresight values

exit status 3 = some exposures hold aperture/other values (and --fix not given).
"""


def _build_parser():
    ap = argparse.ArgumentParser(
        prog='roman-pitch-roll', description=__doc__.split('\n\n')[0].strip(),
        epilog=_EPILOG, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('paths', nargs='+', metavar='PATH',
                    help='output root, program folder or exposure folder(s)')
    ap.add_argument('--programs', help='comma-separated programs (under a root)')
    ap.add_argument('--tol', type=float, default=DEFAULT_TOL,
                    help=f'deg; stored = computed when pitch and roll agree within it '
                         f'(default {DEFAULT_TOL})')
    ap.add_argument('--fill', action='store_true',
                    help='write boresight pitch/roll into metadata that has none')
    ap.add_argument('--fix', action='store_true',
                    help='--fill + replace values that are not the boresight ones')
    ap.add_argument('--workers', type=int, default=8, help='threads reading the CSVs')
    ap.add_argument('--out-dir', help='default: <first PATH>/analysis/pitch_roll')
    return ap


@roman_cmdlog.logged('roman-pitch-roll')
def main(argv=None):
    return run(_build_parser().parse_args(argv))


if __name__ == '__main__':
    sys.exit(main())
