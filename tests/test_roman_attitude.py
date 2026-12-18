"""roman_attitude: pitch, roll, yaw and PA without roman-opup-tools.

Three kinds of test:

- offline math checks (the geocentric Sun from astropy, no network);
- with roman-opup-tools installed: the port gives the same numbers as
  roman-opup-tools on the same inputs, through the Python API and the two
  commands (skipped when it is not installed);
- `network`: real exposures from MAST (program 1062, anonymous) and the JPL
  Horizons Sun, also through roman-mast --pitch-roll.
"""
from __future__ import annotations

import json
import subprocess
import sys

import numpy as np
import pytest

import roman_attitude as A
import roman_mast

from conftest import run_tool, tool_env

T0 = '2026-11-21T12:00:00'
TARGETS = [(83.82, -5.39), (59.3338, -49.1371), (270.0, 66.56), (10.68, 41.27), (201.0, -43.0)]


def _has_opup():
    try:
        import roman_opup_tools.roman_attitude  # noqa: F401
        return True
    except Exception:                          # noqa: BLE001
        return False


needs_opup = pytest.mark.skipif(not _has_opup(), reason='roman-opup-tools not installed')


@pytest.fixture(autouse=True)
def offline_sun(monkeypatch, request):
    """Offline tests use the geocentric Sun; network tests use JPL."""
    if 'network' not in request.keywords:
        monkeypatch.setenv('ROMAN_SUN_SOURCE', 'astropy')


# ---------------------------------------------------------------------------
# Offline math
# ---------------------------------------------------------------------------

def test_nominal_attitude_is_a_rotation_with_sun_in_v1_v3_plane():
    sun = A.sun_vector(T0)
    for ra, dec in TARGETS:
        m = A.nominal_attitude(A.unit_vector(ra, dec), sun)
        assert np.allclose(m.T @ m, np.eye(3), atol=1e-12)
        assert np.isclose(np.linalg.det(m), 1.0)
        assert abs(np.dot(m[:, 1], sun)) < 1e-12        # Sun has no V2 component
        assert np.dot(m[:, 2], sun) > 0                 # +V3 on the Sun side
        assert A.radec(m) == pytest.approx((ra % 360, dec), abs=1e-9)


def test_roll_round_trip():
    for ra, dec in TARGETS:
        pa_nom = A.nominal_pa(ra, dec, T0)
        for roll in (-12.0, -3.5, 0.0, 7.25, 14.9):
            pitch, got = A.pitch_roll(ra, dec, (pa_nom - roll) % 360, T0)
            assert got == pytest.approx(roll, abs=1e-9)
            # Rolling the nominal attitude by `roll` gives V3PA = nominal - roll.
            m = A.nominal_attitude(A.unit_vector(ra, dec), A.sun_vector(T0), roll)
            assert (A.position_angle(m) - (pa_nom - roll) + 180) % 360 - 180 == \
                pytest.approx(0, abs=1e-9)


def test_pitch_is_sun_angle_minus_90():
    from astropy.coordinates import SkyCoord, get_sun
    from astropy.time import Time
    s = get_sun(Time(T0))            # geocentric direction, as sun_source='astropy'
    for ra, dec in TARGETS:
        sep = SkyCoord(ra, dec, unit='deg').separation(SkyCoord(s.ra, s.dec)).deg
        assert A.pitch_roll(ra, dec, 0.0, T0)[0] == pytest.approx(sep - 90, abs=1e-6)


def test_quaternion_round_trip():
    from scipy.spatial.transform import Rotation as R
    sun = A.sun_vector(T0)
    for ra, dec in TARGETS:
        for roll in (0.0, 9.0):
            m = A.nominal_attitude(A.unit_vector(ra, dec), sun, roll)
            q = R.from_matrix(m).as_quat()                # [x, y, z, w]
            got = A.quat_to_radec_pa(q)
            assert got[:2] == pytest.approx((ra % 360, dec), abs=1e-8)
            assert (got[2] - A.position_angle(m) + 180) % 360 - 180 == pytest.approx(0, abs=1e-8)
    ra, dec, pa = A.quat_to_radec_pa_array([q[0]] * 3, [q[1]] * 3, [q[2]] * 3, [q[3]] * 3)
    assert ra.shape == (3,) and np.allclose(pa, pa[0])


def test_v_frame_rotations():
    """attitude/tel_to_sky/posangle: the V2/V3 point lands on its RA/Dec with
    its PA, and V1 = the boresight of an attitude built at V2 = V3 = 0."""
    v2, v3 = A.WFI_CEN_V2REF, A.WFI_CEN_V3REF
    for ra, dec in TARGETS:
        for pa in (0.0, 115.17, 290.0):
            m = A.attitude(v2, v3, ra, dec, pa)
            assert A.tel_to_sky(m, v2, v3) == pytest.approx((ra % 360, dec), abs=1e-9)
            assert (A.posangle(m, v2, v3) - pa + 180) % 360 - 180 == pytest.approx(0, abs=1e-9)
            m0 = A.attitude(0.0, 0.0, ra, dec, pa)
            assert A.radec(m0) == pytest.approx((ra % 360, dec), abs=1e-9)


def test_v_frame_rotations_match_pysiaf():
    rot = pytest.importorskip('pysiaf.utils.rotations')
    for ra, dec in TARGETS:
        m = A.attitude(1686.5, -1014.7, ra, dec, 33.0)
        assert np.allclose(m, rot.attitude(1686.5, -1014.7, ra, dec, 33.0), atol=1e-14)
        assert A.posangle(m, 100.0, -50.0) == pytest.approx(rot.posangle(m, 100.0, -50.0))


def test_radec_to_pitchyaw_and_back():
    for ra, dec in TARGETS:
        for bore in (False, True):
            r = A.radec_to_pitchyaw(ra, dec, T0, boresight=bore)
            back = A.pitchyaw_to_radec(r['pitch'], r['yaw'], r['pa'], T0)
            assert (back['ra'], back['dec']) == pytest.approx(
                (r['boresight_ra'], r['boresight_dec']), abs=1e-7)
            # roman-pitchyaw-to-radec builds its attitude from Euler angles
            # (as roman-opup-tools does), which puts WFI_CEN 2-20" from the
            # nominal attitude's WFI_CEN (more at high |Dec|).
            sep = 3600 * np.degrees(np.arccos(np.clip(np.dot(
                A.unit_vector(back['wfi_cen_ra'], back['wfi_cen_dec']),
                A.unit_vector(r['wfi_cen_ra'], r['wfi_cen_dec'])), -1, 1)))
            assert sep < 30
            if not bore:   # WFI_CEN mode: WFI_CEN is the input, ~0.5 deg from V1
                assert (r['wfi_cen_ra'], r['wfi_cen_dec']) == (ra, dec)
                sep = np.degrees(np.arccos(np.clip(np.dot(
                    A.unit_vector(ra, dec),
                    A.unit_vector(r['boresight_ra'], r['boresight_dec'])), -1, 1)))
                assert 0.4 < sep < 0.7


def test_parse_angle():
    assert A.parse_angle(['83.82']) == 83.82
    assert A.parse_angle(['5', '35', '17.3'], is_ra=True) == pytest.approx(83.82208, abs=1e-5)
    assert A.parse_angle(['-5', '23', '28']) == pytest.approx(-5.39111, abs=1e-5)
    assert A.parse_angle(['-0', '30', '0']) == pytest.approx(-0.5)
    with pytest.raises(ValueError):
        A.parse_angle(['1', '2'])


def test_compute_pitch_roll_on_an_exposure():
    from types import SimpleNamespace
    e = SimpleNamespace(ra_v1=59.33375, dec_v1=-49.13710, pa_v3=115.17009,
                        exposure_start_time='2026-09-29T02:31:31.838', pitch=None, roll=None,
                        yaw=None)
    p, r = roman_mast.compute_pitch_roll(e)
    assert (e.pitch, e.roll) == (p, r) and e.yaw is not None
    assert -36 <= p <= 36 and -15 <= r <= 15
    assert roman_mast.compute_pitch_roll(SimpleNamespace(
        ra_v1=None, dec_v1=1, pa_v3=1, exposure_start_time='2026-09-29')) == (None, None)
    with pytest.raises(ValueError):
        roman_mast.compute_pitch_roll(e, backend='nope')


def test_commands_offline(tmp_path):
    env = tool_env(tmp_path)
    p = run_tool('roman-radec-to-pitchyaw', '5 35 17.3', '-5 23 28', '2026-11-21T12:00:00',
                 '--sun-source', 'astropy', env=env)
    lines = dict(l.split(':', 1) for l in p.stdout.splitlines() if ':' in l)
    assert set(lines) >= {'Pitch          ', 'Yaw            ', 'WFI_CEN PA     '}
    pitch = float(lines['Pitch          '].split()[0])
    yaw = float(lines['Yaw            '].split()[0])
    pa = float(lines['PA             '].split()[0])
    q = run_tool('roman-pitchyaw-to-radec', pitch, yaw, pa, '2026-11-21T12:00:00',
                 '--sun-source', 'astropy', env=env)
    back = dict(l.split(':', 1) for l in q.stdout.splitlines() if ':' in l)
    w_ra = float(back['WFI_CEN RA '].split()[0])
    w_dec = float(back['WFI_CEN Dec'].split()[0])
    assert w_ra == pytest.approx(83.82208, abs=2e-3)       # WFI_CEN back within ~5"
    assert w_dec == pytest.approx(-5.39111, abs=2e-3)


def test_without_opup_installed(tmp_path):
    """A child interpreter in which roman_opup_tools cannot be imported still
    computes pitch/roll (the builtin backend) and the opup backend says why
    it can't."""
    code = (
        "import sys, builtins\n"
        "real = builtins.__import__\n"
        "def imp(name, *a, **k):\n"
        "    if name.startswith('roman_opup_tools'): raise ImportError('blocked')\n"
        "    return real(name, *a, **k)\n"
        "builtins.__import__ = imp\n"
        "from types import SimpleNamespace as S\n"
        "import roman_mast\n"
        "e = S(ra_v1=59.33, dec_v1=-49.14, pa_v3=115.17, exposure_start_time='2026-09-29T02:31:31')\n"
        "print(roman_mast.compute_pitch_roll(e))\n"
        "try:\n"
        "    roman_mast.compute_pitch_roll(e, backend='opup')\n"
        "except ImportError as x:\n"
        "    print('opup:', x)\n")
    p = subprocess.run([sys.executable, '-c', code], env=tool_env(tmp_path),
                       capture_output=True, text=True, timeout=120)
    assert p.returncode == 0, p.stderr
    out = p.stdout.splitlines()
    pitch, roll = eval(out[0])                     # noqa: S307 - our own tuple
    assert -36 <= pitch <= 36 and -15 <= roll <= 15
    assert out[1].startswith('opup:')


# ---------------------------------------------------------------------------
# Against roman-opup-tools (when installed)
# ---------------------------------------------------------------------------

@needs_opup
@pytest.mark.network
def test_matches_opup_pitch_roll():
    """Same Sun (JPL Horizons), same recipe: agreement to numerical noise."""
    for (ra, dec), pa, t in zip(TARGETS, (115.17, 10.0, 200.0, 300.5, 45.0),
                                ('2026-09-29T02:31:31.838', '2026-10-15T00:00:00',
                                 '2026-11-01T06:30:00', '2026-11-21T12:00:00',
                                 '2026-12-01T18:00:00')):
        pa_nom = A.nominal_pa(ra, dec, t)
        pa = (pa_nom + (pa - 200.0) / 20.0) % 360         # inside the roll range
        mine = A.pitch_roll(ra, dec, pa, t)
        theirs = roman_mast._opup_pitch_roll(ra, dec, pa, t)
        assert mine == pytest.approx(theirs, abs=1e-8)


@needs_opup
@pytest.mark.network
def test_matches_opup_commands(tmp_path):
    """Both commands print the same text as roman-opup-tools' commands."""
    from roman_opup_tools import roman_attitude as O
    import contextlib
    import io
    cases = [('roman-radec-to-pitchyaw', O.radec_to_pitchyaw_main,
              ['83.82', '-5.39', '2026-11-21']),
             ('roman-radec-to-pitchyaw', O.radec_to_pitchyaw_main,
              ['5 35 17.3', '-5 23 28', '2026-11-21T12:00:00', '--boresight', '--roll', '5']),
             ('roman-pitchyaw-to-radec', O.pitchyaw_to_radec_main,
              ['10.0', '217.22', '133.61', '2026-11-21'])]
    env = tool_env(tmp_path)
    env.pop('ROMAN_SUN_SOURCE', None)
    for name, theirs, args in cases:
        mine = run_tool(name, *args, env=env).stdout
        buf = io.StringIO()
        old = sys.argv
        sys.argv = [name, *args]
        try:
            with contextlib.redirect_stdout(buf):
                theirs()
        finally:
            sys.argv = old
        assert mine.replace('\nNote', '\0').split('\0')[0].strip() == buf.getvalue().strip()


# ---------------------------------------------------------------------------
# Real exposures from MAST (anonymous) and the JPL Sun
# ---------------------------------------------------------------------------

@pytest.fixture(scope='session')
def mast_1062(real_cache):
    """Pointing of the first exposures of program 1062 pass 1 (WFI01 rows),
    from MAST without a token; cached as JSON."""
    path = real_cache / 'mast_1062_p1_wfi01.json'
    if not path.exists():
        from astroquery.mast import MastMissions        # anonymous: no token
        res = roman_mast.list_data(program=1062, execution_plan=1, pass_=1,
                                   detector='WFI01', sca_only=True,
                                   missions=MastMissions(mission='roman'))
        rows = [dict(visit_id=e.visit_id, exposure=int(e.exposure),
                     filter=e.optical_element, start=str(e.exposure_start_time),
                     ra_v1=e.ra_v1, dec_v1=e.dec_v1, pa_v3=e.pa_v3)
                for e in res.exposures]
        path.write_text(json.dumps(rows, indent=1))
    return json.loads(path.read_text())


@pytest.mark.network
def test_real_exposures_pitch_roll(mast_1062, monkeypatch):
    """Every real exposure is inside Roman's attitude limits, consecutive
    exposures of one visit agree, and the offline (astropy) Sun is within
    0.5 deg of JPL's."""
    monkeypatch.delenv('ROMAN_SUN_SOURCE', raising=False)
    assert len(mast_1062) >= 4
    rows = mast_1062[:6]
    out = []
    for r in rows:
        p, q = A.pitch_roll(r['ra_v1'], r['dec_v1'], r['pa_v3'], r['start'], sun_source='jpl')
        pa, qa = A.pitch_roll(r['ra_v1'], r['dec_v1'], r['pa_v3'], r['start'],
                              sun_source='astropy')
        assert -36 <= p <= 36 and -15 <= q <= 15
        assert abs(p - pa) < 0.5 and abs(q - qa) < 0.5
        out.append((r['visit_id'], p, q))
    same = [(a, b) for a, b in zip(out, out[1:]) if a[0] == b[0]]
    assert same and all(abs(a[1] - b[1]) < 0.05 and abs(a[2] - b[2]) < 0.05 for a, b in same)


@needs_opup
@pytest.mark.network
def test_real_exposures_match_opup(mast_1062):
    for r in mast_1062[:4]:
        mine = A.pitch_roll(r['ra_v1'], r['dec_v1'], r['pa_v3'], r['start'], sun_source='jpl')
        theirs = roman_mast._opup_pitch_roll(r['ra_v1'], r['dec_v1'], r['pa_v3'],
                                             r['start'].replace(' ', 'T'))
        assert mine == pytest.approx(theirs, abs=1e-8)


@pytest.mark.network
def test_roman_mast_pitch_roll_csv(tmp_path, monkeypatch):
    """roman-mast --pitch-roll's path on one real visit (anonymous MAST search;
    on master the roman-mast command itself still needs a token): pitch, roll
    and yaw columns in the CSV."""
    import csv
    from astroquery.mast import MastMissions
    monkeypatch.delenv('ROMAN_SUN_SOURCE', raising=False)
    res = roman_mast.list_data(visit_id='0106201001001001001', detector='WFI01',
                               missions=MastMissions(mission='roman'))
    assert res.exposures
    for e in res.exposures:
        roman_mast.compute_pitch_roll(e)
    out = tmp_path / 'p.csv'
    roman_mast._export_csv(res, str(out), pitch_roll=True)
    rows = list(csv.DictReader(open(out)))
    assert rows and all(-36 <= float(r['pitch']) <= 36 for r in rows)
    assert all(-15 <= float(r['roll']) <= 15 and 0 <= float(r['yaw']) < 360 for r in rows)
