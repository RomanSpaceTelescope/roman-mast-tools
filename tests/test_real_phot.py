"""roman-phot on one real, full-size SCA, checked against known numbers.

The workflow tests run on synthetic 512-px SCAs with a plain tangent-plane
WCS, so they never see real distortion (their `pam` is 1.000002), real
crowding or what MAST's files really hold. This runs roman-phot as a user
would, with no token, on 1084 visit 0108404003001008001 exposure 4, SCA 10
(F158, 2026-10-05: the photometry example in docs/workflows/photometry.md),
and checks what the 1.0.0 release verified on it:

- the pixel-area map: `pam` 0.985-1.009 on this SCA, along y
- the zeropoint from CRDS (25.28, not the 27.5 fallback)
- agreement with the MAST L4 catalog of the same SCA (aperture, ~0.00 mag)
- the guiding NEA from the Engineering DB (skipped if it doesn't answer)

The two L2 files (~70 MB: `_cal.asdf` and the L4 `_cat.parquet`) are
downloaded once into $ROMAN_TEST_CACHE; roman-phot itself runs every time
(~3-4 min, ~3 GB). Needs STPSF and its data (skipped without them).
`network` test: skipped with --offline or ROMAN_TESTS_OFFLINE=1.
"""
from __future__ import annotations

import re

import numpy as np
import pandas as pd
import pytest

from conftest import run_tool, tool_env

pytestmark = pytest.mark.network

VISIT, EXP, SCA = '0108404003001008001', 4, 10
LABEL = f'{VISIT}_{EXP:04d}_f158'


@pytest.fixture(scope='module')
def real_l2(real_cache, tmp_path_factory):
    """The SCA's L2 cal file and L4 catalog, downloaded once."""
    root = real_cache / 'phot1084'
    l2 = root / '01084' / 'l2'
    want = [l2 / f'r{VISIT}_{EXP:04d}_wfi{SCA:02d}_f158_{k}' for k in ('cal.asdf', 'cat.parquet')]
    if not all(p.exists() for p in want):
        env = tool_env(tmp_path_factory.mktemp('asdf'))
        run_tool('roman-asdf', '--visit-id', VISIT, '--exposures', EXP, '--scas', SCA,
                 '--kinds', 'cal,cat_sca', '--output-root', root, env=env, timeout=1800)
    missing = [p.name for p in want if not p.exists()]
    assert not missing, f'not downloaded: {missing}'
    return l2


@pytest.fixture(scope='module')
def phot(real_l2, tmp_path_factory):
    """roman-phot on the real SCA: (exposure folder, stderr)."""
    import roman_photometry
    if not roman_photometry.stpsf_ready():
        pytest.skip('STPSF data not installed (INSTALL.md)')
    out = tmp_path_factory.mktemp('phot')
    env = tool_env(out, ROMAN_PHOT_OUTPUT_ROOT=out)
    p = run_tool('roman-phot', '--l2-dir', real_l2, '--visit-id', VISIT, '--exposures', EXP,
                 '--scas', SCA, '--workers', 1, '--no-zoo', '--no-rbt', env=env, timeout=1800)
    d = out / '01084' / 'exposures' / LABEL
    assert (d / f'{LABEL}_point_sources.csv').exists(), p.stderr[-3000:]
    return d, p.stderr


def test_pam_on_a_real_sca(phot):
    """The pixel-area factor is applied, in the range found in the release
    check, and varies along y (the SCA's distortion), not x."""
    d, _ = phot
    pts = pd.read_csv(d / f'{LABEL}_point_sources.csv')
    assert 'pam' in pts.columns and len(pts) > 300
    assert 0.980 < pts.pam.min() < 0.990 and 1.004 < pts.pam.max() < 1.014
    assert np.corrcoef(pts.y, pts.pam)[0, 1] > 0.9
    assert abs(np.corrcoef(pts.x, pts.pam)[0, 1]) < 0.3


def test_zeropoint_from_crds(phot):
    d, _ = phot
    s = pd.read_csv(d / f'{LABEL}_summary.csv')
    assert abs(float(s.zp_ab.iloc[0]) - 25.281) < 0.01, 'zp_ab: CRDS lookup failed?'


def test_agrees_with_mast_l4(phot):
    """roman-phot aperture magnitudes match MAST's L4 for the same stars
    (+0.002 mag on 2026-12-13); the PSF offset is a known L4 difference."""
    d, err = phot
    m = re.search(r'L4 − roman-phot \(SNR > 50, n (\d+)\): psf ([+-][\d.]+), aper ([+-][\d.]+)', err)
    assert m, 'no L4 comparison in the log'
    n, dpsf, daper = int(m.group(1)), float(m.group(2)), float(m.group(3))
    assert n > 100
    assert abs(daper) < 0.01
    assert 0.05 < dpsf < 0.2


def test_guiding_nea(phot):
    """NEA from the Engineering DB: 1504 samples, ε ≈ 38.8 mas. An EDB
    outage leaves it empty with a warning: skipped then, not failed."""
    d, err = phot
    s = pd.read_csv(d / f'{LABEL}_summary.csv')
    if not np.isfinite(float(s.nea_epsilon_mas.iloc[0])):
        assert 'did not answer' in err or 'no FAC telemetry' in err
        pytest.skip('Engineering DB gave no guiding data this time')
    assert int(s.nea_n_samples.iloc[0]) > 1400
    assert abs(float(s.nea_epsilon_mas.iloc[0]) - 38.8) < 1.0
