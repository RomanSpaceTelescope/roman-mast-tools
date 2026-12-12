"""Real public data from MAST and the Engineering DB, with no token.

These are the `network` tests: small queries on program 1062 (pass 1,
exposure 0106201001001001001_0001, 2026-09-29) instead of synthetic stand-ins.
Each checks something a stand-in can't: that anonymous access works, and
that independent real sources agree (the ACS attitude quaternion in the
telemetry against MAST's V1 pointing, the guiding telemetry against the
quiet values expected while guiding). Query results are cached in
$ROMAN_TEST_CACHE, so a second run is fast and the load on MAST stays low.
Skipped with --offline or ROMAN_TESTS_OFFLINE=1.
"""
from __future__ import annotations

import csv
import json

import numpy as np
import pandas as pd
import pytest

from conftest import REPO, run_tool, tool_env

pytestmark = pytest.mark.network

VISIT = '0106201001001001001'
START, END = '2026-09-29T02:31:31.838', '2026-09-29T02:36:41.760'
# MAST's V1 pointing of exposure 1 (checked 2026-12-12).
MAST_V1 = (59.33375455, -49.13710323, 115.17009492)


@pytest.fixture
def anon_env(tmp_path):
    env = tool_env(tmp_path)
    env.pop('ROMAN_SUN_SOURCE', None)
    return env


def test_roman_mast_search_without_token(tmp_path, anon_env):
    """roman-mast lists the visit anonymously and says so."""
    out = tmp_path / 'v.csv'
    p = run_tool('roman-mast', '--visit-id', VISIT, '--csv', out, env=anon_env, timeout=900)
    assert 'anonymous access' in p.stderr
    rows = list(csv.DictReader(open(out)))
    assert len(rows) == 2                                   # exposures 1 and 2
    r = min(rows, key=lambda r: int(r['exposure']))
    assert r['optical_element'] == 'F062' and r['exposure_start_time'].startswith('2026-09-29T02:31')
    assert (float(r['ra_v1']), float(r['dec_v1']), float(r['pa_v3'])) == \
        pytest.approx(MAST_V1, abs=1e-6)
    assert int(r['n_scas']) == 18


def test_check_token_anonymous(tmp_path, anon_env):
    p = run_tool('roman-mast', '--check-token', env=anon_env)
    assert 'without one' in p.stdout


@pytest.fixture(scope='module')
def acs(real_cache):
    """ACS attitude telemetry over exposure 1 (config/ACS_Attitude.txt)."""
    path = real_cache / 'edb_acs_1062_exp1.csv'
    if not path.exists():
        from roman_telem import MASTEngDBQuery
        mn = [m.split('#')[0].strip() for m in
              open(REPO / 'config' / 'ACS_Attitude.txt').read().splitlines()]
        df = MASTEngDBQuery().query_multiple_mnemonics(
            [m for m in mn if m], START[:19], END[:19], combine=True, verbose=False)
        df.to_csv(path)
    return pd.read_csv(path, index_col=0)


def test_edb_quaternion_matches_mast_pointing(acs):
    """The telemetry's attitude quaternion, turned into RA/Dec/PA with
    roman_attitude, lands within 1' of MAST's V1 pointing and 0.05 deg in PA."""
    import roman_attitude as A
    inertial = acs[acs['SCF_AC_SDR_MODE'] == 'IH']           # inertial hold
    assert len(inertial) > 1000                              # 4 Hz over 5 min
    ra, dec, pa = A.quat_to_radec_pa_array(*(inertial[f'SCF_AC_SDR_QBJ_{i}'] for i in (1, 2, 3, 4)))
    sep = 3600 * np.degrees(np.arccos(np.clip(np.dot(
        A.unit_vector(np.median(ra), np.median(dec)), A.unit_vector(*MAST_V1[:2])), -1, 1)))
    assert sep < 60
    assert abs((np.median(pa) - MAST_V1[2] + 180) % 360 - 180) < 0.05
    # Held steady during the exposure: rms < 1".
    assert np.std(dec) * 3600 < 1


def test_edb_quaternion_pitch_roll(acs):
    """Pitch/roll from the telemetry attitude agree with those from MAST's
    pointing to 0.01 deg, and are inside Roman's limits."""
    import roman_attitude as A
    inertial = acs[acs['SCF_AC_SDR_MODE'] == 'IH']
    ra, dec, pa = A.quat_to_radec_pa_array(*(inertial[f'SCF_AC_SDR_QBJ_{i}'] for i in (1, 2, 3, 4)))
    p1, r1 = A.pitch_roll(np.median(ra), np.median(dec), np.median(pa), START, sun_source='jpl')
    p2, r2 = A.pitch_roll(*MAST_V1, START, sun_source='jpl')
    assert abs(p1 - p2) < 0.01 and abs(r1 - r2) < 0.01
    assert -36 <= p2 <= 36 and -15 <= r2 <= 15


def test_guiding_nea_real_exposure(real_cache):
    """roman_nea on the real exposure: 5 Hz FAC samples, NEA of a few mas in
    the two tilt axes and ~10x more about the boresight (zeta)."""
    import roman_nea
    path = real_cache / 'nea_1062_exp1.json'
    if path.exists():
        stats = json.loads(path.read_text())
    else:
        stats, _ = roman_nea.exposure_nea(START, END, quiet=True)
        path.write_text(json.dumps(stats))
    assert stats['nea_n_samples'] > 1000
    for a in ('epsilon', 'delta'):
        assert 0.5 < stats[f"nea_{a}_mas"] < 100
    assert stats['nea_zeta_mas'] > 3 * max(stats['nea_epsilon_mas'], stats['nea_delta_mas'])


def test_roman_telem_cli_without_token(tmp_path, anon_env):
    """roman-telem: a one-minute photodiode query, saved and plotted."""
    out, png = tmp_path / 'pd.csv', tmp_path / 'pd.png'
    run_tool('roman-telem', '-m', 'WFI_MCE_SRCS_PD1_V', 'WFI_MCE_SRCS_PD2_V',
             '-s', '2026-09-29T02:31:00', '-e', '2026-09-29T02:32:00',
             '-o', out, '--plot-output', png, '--quiet', env=anon_env, timeout=300)
    df = pd.read_csv(out)
    assert {'WFI_MCE_SRCS_PD1_V', 'WFI_MCE_SRCS_PD2_V'} <= set(df.columns)
    assert 50 <= len(df) <= 70                              # 1 Hz
    assert df['WFI_MCE_SRCS_PD1_V'].between(0, 3).all()
    assert png.stat().st_size > 5000


def test_derived_temperature_group(tmp_path, anon_env):
    """A derived (computed) mnemonic from a plot group: the MPA control
    sensor is held near 89.55 K to a few mK."""
    out = tmp_path / 'mpa.csv'
    run_tool('roman-telem', '--plot-groups', REPO / 'config' / 'tlm_groups.yaml',
             '--select-groups', 'temp_mpa_ctrl', '-s', START[:19], '-e', END[:19],
             '-o', out, '--quiet', env=anon_env, timeout=300)
    t = pd.read_csv(out)['WFI_MCU_B_MPA_T_CTRLSENS'].dropna()
    assert len(t) > 10
    assert abs(t.median() - 89.55) < 0.05 and t.max() - t.min() < 0.01
