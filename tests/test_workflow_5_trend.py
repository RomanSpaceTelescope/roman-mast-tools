"""Workflow 5: photometric trends in a revisited field (README "Workflows").

Three passes of one field on three days, with the sources made 1 % and
2 % fainter on days 2 and 3. roman-phot → roman-catalog → roman-trend
must measure that throughput loss, and the exposure-to-exposure
repeatability the noise allows.
"""
import pandas as pd
import pytest

import synthetic
from conftest import run_tool, tool_env

SCALES = (1.00, 0.99, 0.98)


@pytest.fixture(scope='module')
def trend_root(tmp_path_factory):
    work = tmp_path_factory.mktemp('trend')
    for k, sc in enumerate(SCALES):
        synthetic.make_visit(work / 'l2', visit_id=f'0099703{k + 1:03d}001001001',
                             exposures=(1, 2), scas=(1,), filters=('F158',),
                             start=f'2026-10-0{k + 1}T00:00:00', scale=sc,
                             dithers={2: (2.0, 1.0)})
    env = tool_env(work, ROMAN_PHOT_OUTPUT_ROOT=work / 'phot')
    run_tool('roman-phot', '--l2-dir', work / 'l2', '--program', 997, '--workers', 1,
             '--no-rbt', '--no-nea', '--no-zoo', '--quiet', env=env, cwd=work)
    prog = work / 'phot' / '00997'
    run_tool('roman-catalog', prog, '--no-gaia', '--max-sources', 0, env=env)
    run_tool('roman-trend', prog, env=env)
    return prog / 'analysis' / 'trend'


def test_trend_measures_throughput_loss(trend_root):
    t = pd.read_csv(trend_root / '00997_trend.csv')
    t = t[(t['filter'].str.lower() == 'f158') & (t['sca'] == 0) & (t['cell_x'] == -1)]
    t = t.sort_values('epoch').reset_index(drop=True)          # all SCAs, whole SCA
    assert len(t) == 3
    want = [100 * (s - 1) for s in SCALES]            # 0, -1, -2 %
    for got, err, w in zip(t['pct'], t['pct_err'], want):
        assert abs(got - w) < max(3 * err, 0.1), (got, err, w)
    assert t['pct'].iloc[2] < t['pct'].iloc[1] < 0
    assert (trend_root / '00997_trend.png').stat().st_size > 10_000


def test_repeatability_matches_noise(trend_root):
    r = pd.read_csv(trend_root / '00997_repeat_filters.csv')
    floor, expected = r.loc[0, 'floor_mmag'], r.loc[0, 'floor_expected_mmag']
    assert 0.5 < floor / expected < 1.5
