#!/usr/bin/env python3
"""Roman attitude: Sun pitch, off-normal roll, yaw and V3PA for a pointing.

The parts of roman-opup-tools' `roman_opup_tools.roman_attitude` that
roman-mast-tools uses, ported so that pitch/roll in roman-phot, roman-sky,
roman-nea and roman-color, and the `roman-radec-to-pitchyaw` /
`roman-pitchyaw-to-radec` commands, no longer need roman-opup-tools
installed. The math is the same, step for step; `tests/test_roman_attitude.py`
checks it against roman-opup-tools when that is installed.

Credits: roman-opup-tools (RomanSpaceTelescope/roman-opup-tools,
`RomanPointing`, `roman_attitude`, `radec_to_pitchyaw_main`,
`pitchyaw_to_radec_main`, `_parse_angle`) by Maxime J. Rizzo and
contributors. The V-frame rotations (`rotate`, `attitude`, `posangle`,
`tel_to_sky`) follow pysiaf.utils.rotations (BSD-3-Clause, Copyright (c)
2018 Space Telescope Science Institute, AURA; JWST-STScI-001550 SM-12), so
pysiaf is not needed either.

Conventions (as roman-opup-tools):

- **Sun direction** as seen from Roman, from JPL Horizons (observer
  `@roman`, the same query as roman-opup-tools). Offline, or with
  `sun_source='astropy'`, the geocentric Sun from astropy is used instead;
  Roman orbits near L2, on the Sun-Earth line, so the two differ by a few
  tenths of a degree at most (see `docs/reference/attitude.md`).
- **Pitch** = (angle between the V1 boresight and the Sun) - 90 deg; 0 =
  boresight perpendicular to the Sun, positive = away from the Sun. Roman's
  limits are +-36 deg.
- **Nominal attitude**: V1 on the target, +V3 (Z) toward the Sun side, the
  Sun in the V1-V3 plane. **Off-normal roll** = -(V3PA - nominal V3PA),
  wrapped to (-180, 180].
- **Yaw**: azimuth of the boresight around the Sun line, from ecliptic north
  projected on the plane perpendicular to the Sun.

The attitude matrix's columns are V1, V2, V3 in ICRS (sky = M @ v_tel),
like pysiaf's.

Command line::

    roman-radec-to-pitchyaw 83.82 -5.39 2026-11-21            # WFI_CEN RA/Dec
    roman-radec-to-pitchyaw "5 35 17.3" "-5 23 28" 2026-11-21T12:00:00
    roman-radec-to-pitchyaw 83.82 -5.39 2026-11-21 --boresight --roll 5
    roman-pitchyaw-to-radec 10.0 217.22 133.61 2026-11-21
"""
from __future__ import annotations

import os
import re
import sys
import warnings

import numpy as np

import roman_cmdlog

# WFI_CEN reference point in the V2/V3 frame (arcsec) and its V3IdlYAngle,
# from pysiaf's Roman SIAF (pysiaf 0.30). pysiaf, when installed, is used
# instead (`wfi_cen_v2v3`).
WFI_CEN_V2REF = 1686.548
WFI_CEN_V3REF = -1014.664

PITCH_LIMITS_DEG = (-36.0, 36.0)
OBLIQUITY_J2000_DEG = 23.43929111         # as roman-opup-tools

HORIZONS_API = 'https://ssd.jpl.nasa.gov/api/horizons.api'
SUN_SOURCES = ('auto', 'jpl', 'astropy')

_sun_cache = {}
_warned_fallback = False


def _log(msg):
    print(f'[roman_attitude] {msg}', file=sys.stderr)


# ---------------------------------------------------------------------------
# Vectors and time
# ---------------------------------------------------------------------------

def unit_vector(ra_deg, dec_deg):
    """ICRS unit vector of (RA, Dec) in degrees."""
    ra, dec = np.radians(ra_deg), np.radians(dec_deg)
    return np.array([np.cos(ra) * np.cos(dec), np.sin(ra) * np.cos(dec), np.sin(dec)])


def radec(vec):
    """(RA in [0, 360), Dec) in degrees of a 3-vector, or of the first column
    (V1) of a 3x3 attitude matrix."""
    v = np.asarray(vec, dtype=float)
    x, y, z = v[:, 0] if v.shape == (3, 3) else v
    r = np.sqrt(x * x + y * y + z * z)
    return float(np.degrees(np.arctan2(y, x)) % 360), float(np.degrees(np.arcsin(z / r)))


def _time(t):
    """An astropy Time from a Time, datetime or ISO string ('2026-11-21',
    '2026-11-21T12:00:00', '2026-11-21 12:00:00')."""
    from astropy.time import Time
    if isinstance(t, Time):
        return t
    if isinstance(t, str):
        return Time(t.strip().replace(' ', 'T') if len(t.strip()) > 10 else t.strip())
    return Time(t)


def ecliptic_to_equatorial(xyz):
    """Rotate an ecliptic (J2000 obliquity) vector to equatorial."""
    eps = np.radians(OBLIQUITY_J2000_DEG)
    x, y, z = np.asarray(xyz, dtype=float)
    return np.array([x, y * np.cos(eps) - z * np.sin(eps), y * np.sin(eps) + z * np.cos(eps)])


# ---------------------------------------------------------------------------
# The Sun as seen from Roman
# ---------------------------------------------------------------------------

def _sun_jpl(t):
    """ICRS unit vector Roman -> Sun from the JPL Horizons API (observer
    '@roman', ecliptic ICRF vectors, plain-text output), as roman-opup-tools'
    get_sun_from_l2_jpl."""
    import requests
    from astropy.time import TimeDelta
    start, stop = t, t + TimeDelta(1, format='jd')
    params = dict(
        format='text', MAKE_EPHEM='YES', EPHEM_TYPE='VECTORS',
        COMMAND="'10'", CENTER="'@roman'",
        START_TIME=f"'{start.iso}'", STOP_TIME=f"'{stop.iso}'",
        STEP_SIZE="'1h'", OUT_UNITS='AU-D', REF_PLANE='ECLIPTIC',
        REF_SYSTEM='ICRF', VEC_TABLE='1', CSV_FORMAT='NO')
    resp = requests.get(HORIZONS_API, params=params, timeout=60)
    resp.raise_for_status()
    m = re.search(r'\$\$SOE\s*\n[^\n]*\n\s*X\s*=\s*(\S+)\s+Y\s*=\s*(\S+)\s+Z\s*=\s*(\S+)',
                  resp.text)
    if m is None:
        raise RuntimeError(f'could not parse Horizons vectors for {start.iso}: '
                           f'{resp.text[-300:]}')
    v = ecliptic_to_equatorial([float(g) for g in m.groups()])
    return v / np.linalg.norm(v)


def _sun_astropy(t):
    """ICRS unit vector Earth -> Sun (astropy's built-in ephemeris), a
    stand-in for Roman -> Sun when Horizons can't be reached."""
    from astropy.coordinates import get_sun
    s = get_sun(t)       # GCRS: the direction from Earth (not transformed to ICRS,
    return unit_vector(s.ra.deg, s.dec.deg)    # which would move the origin)


def sun_vector(time, source=None):
    """ICRS unit vector from Roman to the Sun at `time`.

    `source`: 'jpl' (JPL Horizons, observer @roman; needs network), 'astropy'
    (geocentric Sun, offline) or 'auto' (default; $ROMAN_SUN_SOURCE): JPL,
    else astropy with a warning. Results are cached per time."""
    global _warned_fallback
    source = (source or os.environ.get('ROMAN_SUN_SOURCE') or 'auto').lower()
    if source not in SUN_SOURCES:
        raise ValueError(f'sun source {source!r}: use one of {SUN_SOURCES}')
    t = _time(time)
    key = (source, t.iso)
    if key in _sun_cache:
        return _sun_cache[key]
    if source == 'astropy':
        v = _sun_astropy(t)
    elif source == 'jpl':
        v = _sun_jpl(t)
    else:
        try:
            v = _sun_jpl(t)
        except Exception as e:                 # noqa: BLE001 - offline, Horizons down
            if not _warned_fallback:
                _warned_fallback = True
                _log(f'JPL Horizons unavailable ({type(e).__name__}: {e}); using the '
                     f'geocentric Sun (astropy), good to a few tenths of a degree')
            v = _sun_astropy(t)
    _sun_cache[key] = v
    return v


# ---------------------------------------------------------------------------
# Attitude
# ---------------------------------------------------------------------------

def _roll_matrix(roll_deg):
    r = np.radians(roll_deg)
    return np.array([[1, 0, 0], [0, np.cos(r), -np.sin(r)], [0, np.sin(r), np.cos(r)]])


def nominal_attitude(v1, sun, roll_deg=0.0):
    """Attitude matrix (columns V1, V2, V3 in ICRS) pointing V1 at unit vector
    `v1`, with +V3 toward the Sun side (Sun in the V1-V3 plane), then rolled
    by `roll_deg` about V1 (roman-opup-tools' _calculate_pointing_attitude)."""
    x = np.asarray(v1, dtype=float)
    x = x / np.linalg.norm(x)
    s = np.asarray(sun, dtype=float)
    y = np.cross(s, x)
    if np.linalg.norm(y) < 1e-6:            # Sun on the boresight: any perpendicular
        y = np.array([0, 1, 0]) if abs(x[1]) < 0.9 else np.array([1, 0, 0])
    y = y / np.linalg.norm(y)
    z = np.cross(x, y)
    if np.dot(z, s) < 0:
        z, y = -z, -y
    return np.column_stack([x, y, z]) @ _roll_matrix(roll_deg)


def position_angle(att):
    """V3 position angle (deg, north through east, in (-180, 180]) at the V1
    boresight of attitude matrix `att` (roman-opup-tools' get_position_angle)."""
    x = att[:, 0] / np.linalg.norm(att[:, 0])
    z = att[:, 2] / np.linalg.norm(att[:, 2])
    n1 = np.cross(x, [0.0, 0.0, 1.0])
    n1 /= np.linalg.norm(n1)
    n2 = np.cross(x, z)
    n2 /= np.linalg.norm(n2)
    ang = np.arccos(np.clip(np.dot(n1, n2), -1, 1))
    return float(np.degrees(-np.sign(np.dot(x, np.cross(n1, n2))) * ang))


def pitch_angle(v1, sun):
    """Sun pitch (deg): angle between boresight and Sun minus 90."""
    c = np.clip(np.dot(v1, sun) / (np.linalg.norm(v1) * np.linalg.norm(sun)), -1, 1)
    return float(np.degrees(np.arccos(c)) - 90.0)


def _ecliptic_north_icrs():
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    c = SkyCoord(lon=0 * u.deg, lat=90 * u.deg, frame='barycentricmeanecliptic').icrs
    return unit_vector(c.ra.deg, c.dec.deg)


def _yaw_frame(sun):
    """(ref, east): ecliptic north projected perpendicular to the Sun line,
    and the direction 90 deg from it."""
    n = _ecliptic_north_icrs()
    ref = n - np.dot(n, sun) * sun
    ref /= np.linalg.norm(ref)
    east = np.cross(ref, sun)
    east /= np.linalg.norm(east)
    return ref, east


def yaw_angle(v1, sun):
    """Yaw (deg, [0, 360)): azimuth of the boresight around the Sun line,
    from ecliptic north (roman-opup-tools' radec_to_pitchyaw_main)."""
    ref, east = _yaw_frame(sun)
    p = np.asarray(v1, dtype=float) - np.dot(v1, sun) * sun
    p /= np.linalg.norm(p)
    return float((360 - np.degrees(np.arctan2(np.dot(p, east), np.dot(p, ref)))) % 360)


def nominal_pa(ra_v1, dec_v1, time, sun_source=None):
    """V3PA (deg, [0, 360)) of the zero-roll attitude at this boresight and time."""
    sun = sun_vector(time, sun_source)
    return position_angle(nominal_attitude(unit_vector(ra_v1, dec_v1), sun)) % 360


def pitch_roll(ra_v1, dec_v1, pa_v3, time, sun_source=None):
    """(pitch, off-normal roll) in degrees for a V1 boresight (RA, Dec), its
    V3PA and a time (roman-opup-tools' compute_pitch_roll recipe)."""
    sun = sun_vector(time, sun_source)
    v1 = unit_vector(ra_v1, dec_v1)
    pa_nom = position_angle(nominal_attitude(v1, sun)) % 360
    roll = -((float(pa_v3) - pa_nom + 180) % 360 - 180)
    return pitch_angle(v1, sun), roll


def pitch_roll_yaw(ra_v1, dec_v1, pa_v3, time, sun_source=None):
    """(pitch, roll, yaw) in degrees; see pitch_roll and yaw_angle."""
    p, r = pitch_roll(ra_v1, dec_v1, pa_v3, time, sun_source)
    return p, r, yaw_angle(unit_vector(ra_v1, dec_v1), sun_vector(time, sun_source))


def pitch_yaw(ra_v1, dec_v1, time, sun_source=None):
    """(pitch, yaw) in degrees of a V1 boresight at a time (no PA needed)."""
    sun = sun_vector(time, sun_source)
    v1 = unit_vector(ra_v1, dec_v1)
    return pitch_angle(v1, sun), yaw_angle(v1, sun)


def quat_to_radec_pa(q):
    """(RA_V1, Dec_V1, V3PA) in degrees from an ECI->BCS quaternion
    [x, y, z, w] (scalar last), e.g. a visit file's TAR_Q*_ECI2BCS or the
    ACS telemetry SCF_AC_SDR_QBJ_1..4 (roman-opup-tools' roman_attitude)."""
    x, y, z, w = (float(c) for c in q)
    m = np.array([
        [1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
        [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
        [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]])
    v1 = m[:, 0] / np.linalg.norm(m[:, 0])
    v3 = m[:, 2]
    north = np.array([0.0, 0.0, 1.0]) - v1[2] * v1
    north /= np.linalg.norm(north)
    east = np.cross(north, v1)
    v3 = v3 - np.dot(v3, v1) * v1
    v3 /= np.linalg.norm(v3)
    ra, dec = radec(v1)
    return ra, dec, float(np.degrees(np.arctan2(np.dot(v3, east), np.dot(v3, north))) % 360)


def quat_to_radec_pa_array(q1, q2, q3, q4):
    """quat_to_radec_pa over arrays (e.g. telemetry columns): (ra, dec, pa) arrays."""
    out = np.array([quat_to_radec_pa(q) for q in zip(q1, q2, q3, q4)], dtype=float)
    if out.size == 0:
        return np.array([]), np.array([]), np.array([])
    return out[:, 0], out[:, 1], out[:, 2]


# ---------------------------------------------------------------------------
# V2/V3 frame (pysiaf.utils.rotations, BSD-3-Clause, STScI/AURA)
# ---------------------------------------------------------------------------

def rotate(axis, angle_deg):
    """Right-handed rotation matrix about axis 1, 2 or 3 (pysiaf.rotate)."""
    r = np.zeros((3, 3))
    th = np.radians(angle_deg)
    a0 = axis - 1
    a1, a2 = (a0 + 1) % 3, (a0 + 2) % 3
    r[a0, a0] = 1.0
    r[a1, a1] = r[a2, a2] = np.cos(th)
    r[a1, a2] = -np.sin(th)
    r[a2, a1] = np.sin(th)
    return r


def attitude(v2, v3, ra, dec, pa):
    """Attitude matrix putting the V2/V3 point (arcsec) at (RA, Dec) with V3
    position angle `pa` there (pysiaf.attitude)."""
    m = rotate(2, v3 / 3600.0) @ rotate(3, -v2 / 3600.0)
    m = rotate(1, -pa) @ m
    m = rotate(2, -dec) @ m
    return rotate(3, ra) @ m


def posangle(att, v2, v3):
    """V3 position angle (deg) at the V2/V3 point (arcsec) (pysiaf.posangle)."""
    v2r, v3r = np.radians(v2 / 3600.0), np.radians(v3 / 3600.0)
    x = (-(att[2, 0] * np.cos(v2r) + att[2, 1] * np.sin(v2r)) * np.sin(v3r)
         + att[2, 2] * np.cos(v3r))
    y = ((att[0, 0] * att[1, 2] - att[1, 0] * att[0, 2]) * np.cos(v2r)
         + (att[0, 1] * att[1, 2] - att[1, 1] * att[0, 2]) * np.sin(v2r))
    return float(np.degrees(np.arctan2(y, x)))


def tel_to_sky(att, v2, v3):
    """(RA, Dec) in degrees of the V2/V3 point (arcsec) (pysiaf.tel_to_sky)."""
    return radec(att @ unit_vector(v2 / 3600.0, v3 / 3600.0))


def wfi_cen_v2v3():
    """(V2Ref, V3Ref) of WFI_CEN in arcsec: from pysiaf when installed, else
    the values above."""
    try:
        import pysiaf
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            ap = pysiaf.Siaf('Roman')['WFI_CEN']
        return float(ap.V2Ref), float(ap.V3Ref)
    except Exception:                          # noqa: BLE001 - not installed / no Roman SIAF
        return WFI_CEN_V2REF, WFI_CEN_V3REF


# ---------------------------------------------------------------------------
# RA/Dec <-> pitch/yaw (the two commands)
# ---------------------------------------------------------------------------

def radec_to_pitchyaw(ra, dec, time, *, roll=0.0, boresight=False, sun_source=None):
    """Pitch, yaw and V3PA for a target at `time`, as roman-radec-to-pitchyaw.

    By default (ra, dec) is the WFI_CEN target and the V1 boresight is found
    by iterating (the attitude's PA depends on the boresight and vice
    versa); `boresight=True` takes (ra, dec) as V1. `roll` is the off-normal
    roll (deg). Returns a dict: boresight_ra/dec, pitch, yaw, pa (V3PA at
    V1), wfi_cen_ra/dec, wfi_cen_pa (V3PA at WFI_CEN)."""
    sun = sun_vector(time, sun_source)
    v2r, v3r = wfi_cen_v2v3()
    if boresight:
        b_ra, b_dec = float(ra), float(dec)
        att = nominal_attitude(unit_vector(b_ra, b_dec), sun, roll)
        w_ra, w_dec = tel_to_sky(att, v2r, v3r)
    else:
        b_ra, b_dec = float(ra), float(dec)
        for _ in range(3):
            pa_it = position_angle(nominal_attitude(unit_vector(b_ra, b_dec), sun, roll)) % 360
            b_ra, b_dec = radec(attitude(v2r, v3r, float(ra), float(dec), pa_it)[:, 0])
        att = nominal_attitude(unit_vector(b_ra, b_dec), sun, roll)
        w_ra, w_dec = float(ra), float(dec)
    v1 = unit_vector(b_ra, b_dec)
    return dict(boresight_ra=b_ra, boresight_dec=b_dec,
                pitch=pitch_angle(v1, sun), yaw=yaw_angle(v1, sun),
                pa=position_angle(att) % 360,
                wfi_cen_ra=w_ra, wfi_cen_dec=w_dec,
                wfi_cen_pa=posangle(att, v2r, v3r) % 360)


def pitchyaw_to_radec(pitch, yaw, pa, time, *, sun_source=None):
    """V1 boresight and WFI_CEN pointing for a pitch, yaw and V3PA at `time`,
    as roman-pitchyaw-to-radec. Returns a dict: ra, dec, pa, wfi_cen_ra/dec,
    wfi_cen_pa."""
    sun = sun_vector(time, sun_source)
    ref, east = _yaw_frame(sun)
    p, y = np.radians(pitch), np.radians(-yaw)
    b = np.cos(y) * np.cos(p) * ref + np.sin(y) * np.cos(p) * east - np.sin(p) * sun
    ra, dec = radec(b / np.linalg.norm(b))
    # roman-opup-tools' _calculate_pointing_attitude_euler: Z(RA) Y(-Dec) X(-PA)
    from scipy.spatial.transform import Rotation as R
    att = (R.from_euler('Z', np.radians(ra)).as_matrix()
           @ R.from_euler('Y', np.radians(-dec)).as_matrix()
           @ R.from_euler('X', np.radians(-pa)).as_matrix())
    v2r, v3r = wfi_cen_v2v3()
    w_ra, w_dec = tel_to_sky(att, v2r, v3r)
    return dict(ra=ra, dec=dec, pa=float(pa), wfi_cen_ra=w_ra, wfi_cen_dec=w_dec,
                wfi_cen_pa=posangle(att, v2r, v3r) % 360)


def parse_angle(tokens, is_ra=False):
    """Decimal degrees from one token ('83.82') or three sexagesimal tokens
    (RA: h m s; Dec: d m s, the sign of the first applies to all)."""
    if len(tokens) == 1:
        return float(tokens[0])
    if len(tokens) == 3:
        sign = -1.0 if tokens[0].lstrip().startswith('-') else 1.0
        val = abs(float(tokens[0])) + float(tokens[1]) / 60.0 + float(tokens[2]) / 3600.0
        return sign * val * (15.0 if is_ra else 1.0)
    raise ValueError(f'expected 1 or 3 tokens for an angle, got {len(tokens)}: {tokens}')


def _hms(ra):
    from astropy.coordinates import Angle
    import astropy.units as u
    return Angle(ra * u.deg).to_string(unit=u.hour, sep=':', precision=3, pad=True)


def _dms(dec):
    from astropy.coordinates import Angle
    import astropy.units as u
    return Angle(dec * u.deg).to_string(unit=u.deg, sep=':', precision=2, pad=True,
                                        alwayssign=True)


def _sun_arg(p):
    p.add_argument('--sun-source', choices=SUN_SOURCES, default=None,
                   help='Sun direction: jpl (JPL Horizons as seen from Roman, needs '
                        'network), astropy (geocentric, offline, a few tenths of a deg '
                        'off) or auto (default, $ROMAN_SUN_SOURCE: jpl, else astropy)')


@roman_cmdlog.logged('roman-radec-to-pitchyaw')
def radec_to_pitchyaw_main(argv=None):
    """roman-radec-to-pitchyaw: RA/Dec + time -> pitch, yaw, PA."""
    import argparse
    p = argparse.ArgumentParser(
        prog='roman-radec-to-pitchyaw',
        description='Roman pitch, yaw and V3PA for a target and a time (ported from '
                    'roman-opup-tools; same output). By default RA/Dec is the WFI_CEN '
                    'target; --boresight takes it as the V1 axis.',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog='Examples:\n'
               '  roman-radec-to-pitchyaw 83.82 -5.39 2026-11-21\n'
               '  roman-radec-to-pitchyaw 83.82 -5.39 2026-11-21 --boresight\n'
               '  roman-radec-to-pitchyaw "5 35 17.3" "-5 23 28" 2026-11-21T12:00:00\n'
               '  roman-radec-to-pitchyaw 83.82 -5.39 2026-11-21 --roll 5.0\n')
    p.add_argument('coords', nargs='+', metavar='TOKEN',
                   help='RA_deg DEC_deg DATE, or RA_h RA_m RA_s DEC_d DEC_m DEC_s DATE. '
                        'DATE: YYYY-MM-DD or YYYY-MM-DDTHH:MM:SS (UTC)')
    p.add_argument('--roll', type=float, default=0.0, metavar='DEG',
                   help='Off-normal roll in degrees (default 0)')
    p.add_argument('--boresight', action='store_true',
                   help='RA/Dec is the V1 boresight (default: WFI_CEN)')
    _sun_arg(p)
    args = p.parse_args(argv)
    tok = [t for raw in args.coords for t in raw.split()]
    if len(tok) == 3:
        ra, dec, date = parse_angle(tok[0:1]), parse_angle(tok[1:2]), tok[2]
    elif len(tok) == 7:
        ra, dec, date = parse_angle(tok[0:3], is_ra=True), parse_angle(tok[3:6]), tok[6]
    else:
        p.error(f'expected 3 tokens (RA_deg DEC_deg DATE) or 7 (RA_h RA_m RA_s DEC_d DEC_m '
                f'DEC_s DATE), got {len(tok)}: {tok}')
    r = radec_to_pitchyaw(ra, dec, date, roll=args.roll, boresight=args.boresight,
                          sun_source=args.sun_source)
    print(f'Date           : {date}')
    print(f'Boresight RA   : {r["boresight_ra"]:.6f} deg  ({_hms(r["boresight_ra"])})')
    print(f'Boresight Dec  : {r["boresight_dec"]:.6f} deg  ({_dms(r["boresight_dec"])})')
    print(f'Pitch          : {r["pitch"]:.4f} deg')
    print(f'Yaw            : {r["yaw"]:.4f} deg')
    print(f'PA             : {r["pa"]:.4f} deg')
    print(f'WFI_CEN RA     : {r["wfi_cen_ra"]:.6f} deg  ({_hms(r["wfi_cen_ra"])})')
    print(f'WFI_CEN Dec    : {r["wfi_cen_dec"]:.6f} deg  ({_dms(r["wfi_cen_dec"])})')
    print(f'WFI_CEN PA     : {r["wfi_cen_pa"]:.4f} deg')
    if not PITCH_LIMITS_DEG[0] <= r['pitch'] <= PITCH_LIMITS_DEG[1]:
        print(f'Note           : pitch outside Roman\'s limits {PITCH_LIMITS_DEG} deg')
    return 0


@roman_cmdlog.logged('roman-pitchyaw-to-radec')
def pitchyaw_to_radec_main(argv=None):
    """roman-pitchyaw-to-radec: pitch, yaw, PA + time -> RA/Dec, WFI_CEN."""
    import argparse
    p = argparse.ArgumentParser(
        prog='roman-pitchyaw-to-radec',
        description='V1 boresight and WFI_CEN RA/Dec for a Roman pitch, yaw and V3PA at '
                    'a time (ported from roman-opup-tools; same output).',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog='Example:\n  roman-pitchyaw-to-radec 10.0 217.22 133.61 2026-11-21\n')
    p.add_argument('pitch', type=float, help='Pitch in degrees')
    p.add_argument('yaw', type=float, help='Yaw in degrees (0 = ecliptic north)')
    p.add_argument('pa', type=float, help='V3 position angle in degrees')
    p.add_argument('date', help='YYYY-MM-DD or YYYY-MM-DDTHH:MM:SS (UTC)')
    _sun_arg(p)
    args = p.parse_args(argv)
    r = pitchyaw_to_radec(args.pitch, args.yaw, args.pa, args.date, sun_source=args.sun_source)
    print(f'Date       : {args.date}')
    print(f'RA         : {r["ra"]:.6f} deg  ({_hms(r["ra"])})')
    print(f'Dec        : {r["dec"]:.6f} deg  ({_dms(r["dec"])})')
    print(f'PA         : {r["pa"]:.4f} deg')
    print(f'WFI_CEN RA : {r["wfi_cen_ra"]:.6f} deg  ({_hms(r["wfi_cen_ra"])})')
    print(f'WFI_CEN Dec: {r["wfi_cen_dec"]:.6f} deg  ({_dms(r["wfi_cen_dec"])})')
    print(f'WFI_CEN PA : {r["wfi_cen_pa"]:.4f} deg')
    return 0


if __name__ == '__main__':
    sys.exit(radec_to_pitchyaw_main())
