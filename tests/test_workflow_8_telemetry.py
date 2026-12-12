"""Workflow 8: telemetry and the RCS ice monitor (README "Workflows").

The Engineering DB is replaced by a stand-in that serves photodiode
voltages: roman-telem must query, save and plot mnemonics, list the
telemetry groups of config/tlm_groups.yaml, and the ice monitor must turn
per-pass PD samples into the percent change per LED band, here a known
+0.5 % per pass in band 3 only.
"""

import numpy as np
import pandas as pd
import pytest

import roman_telem
import roman_telem_ice as ICE
from conftest import REPO

PASS_IDS = ['0103902030', '0103902031', '0103902032']
STEPS = ['dark'] + [f'band{b}' for b in range(1, 7)]
T0 = pd.Timestamp('2026-10-01T00:00:00')


def _passes():
    out = []
    for k, pid in enumerate(PASS_IDS):
        p = ICE.IcePass(pid)
        t = T0 + pd.Timedelta(days=k)
        for i, step in enumerate(STEPS):
            s = t + pd.Timedelta(seconds=100 * i)
            p.exposures.append(ICE.IceExposure(
                visit_id=f'{pid}001001{i + 1:03d}', exposure=1, step=step,
                observation=f'001.001.{i + 1:03d}', optical_element='DARK',
                start=s, end=s + pd.Timedelta(seconds=60),
                led=None if step == 'dark' else i, exposure_type='WFI_IMAGE'))
        out.append(p)
    return out


def _pd_volts(t, mnemonic):
    """PD voltage at times t: dark 0.01 V, LED band b 1 + 0.1 b V; band 3
    grows 0.5 % per pass (day). PD2 reads 2 % lower than PD1."""
    v = np.full(len(t), 0.01)
    for k, p in enumerate(_passes()):
        for e in p.exposures:
            if e.step == 'dark':
                continue
            b = int(e.step[4:])
            inside = (t >= e.start) & (t <= e.end)
            v[inside] = (1 + 0.1 * b) * (1 + (0.005 * k if b == 3 else 0.0))
    return v * (0.98 if mnemonic.endswith('PD2_V') else 1.0)


class _Resp:
    def __init__(self, text):
        self.text = text

    def raise_for_status(self):
        pass


SEEN_HEADERS = []


def fake_edb(url, params=None, headers=None, **kw):
    SEEN_HEADERS.append(dict(headers or {}))
    t = pd.date_range(params['s_time'], params['e_time'], freq='2s')
    df = pd.DataFrame({'ObsTime': t.strftime('%Y-%m-%dT%H:%M:%S.%f'),
                       'EUValue': _pd_volts(t, params['mnemonic'])})
    return _Resp(df.to_csv(index=False))


@pytest.fixture(autouse=True)
def offline(monkeypatch, tmp_path):
    monkeypatch.setattr(roman_telem.requests, 'get', fake_edb)
    monkeypatch.setattr(ICE, 'query_ice_passes', lambda prog, *a, **k: [
        p for p in _passes() if ICE.program_of(p.pass_id) == prog])
    monkeypatch.setenv('ROMAN_CMDLOG_DIR', str(tmp_path / 'cmdlog'))
    monkeypatch.setenv('MPLBACKEND', 'Agg')
    monkeypatch.delenv('MAST_API_TOKEN', raising=False)
    monkeypatch.setenv('MAST_TOKEN_FILE', str(tmp_path / 'no_token'))


def test_query_save_plot(tmp_path):
    csv, png = tmp_path / 'pd.csv', tmp_path / 'pd.png'
    rc = roman_telem.main(['-m', 'WFI_MCE_SRCS_PD1_V', 'WFI_MCE_SRCS_PD2_V',
                           '-s', '2026-10-01T00:00:00', '-e', '2026-10-01T00:15:00',
                           '-o', str(csv), '--plot-output', str(png),
                           '--api-token', 'test-token', '--quiet'])
    assert rc in (0, None)
    df = pd.read_csv(csv)
    assert len(df) > 100
    assert png.stat().st_size > 10_000


def test_token_sent_when_given(tmp_path):
    SEEN_HEADERS.clear()
    rc = roman_telem.main(['-m', 'WFI_MCE_SRCS_PD1_V', '-s', '2026-10-01T00:00:00',
                           '-e', '2026-10-01T00:05:00', '-o', str(tmp_path / 'x.csv'),
                           '--api-token', 'test-token', '--quiet'])
    assert rc in (0, None)
    assert SEEN_HEADERS and SEEN_HEADERS[-1]['Authorization'] == 'token test-token'


def test_no_token_is_anonymous(tmp_path):
    """The EDB is public: without a token the query goes out with no
    Authorization header and succeeds."""
    SEEN_HEADERS.clear()
    rc = roman_telem.main(['-m', 'WFI_MCE_SRCS_PD1_V', '-s', '2026-10-01T00:00:00',
                           '-e', '2026-10-01T00:05:00', '-o', str(tmp_path / 'x.csv'),
                           '--quiet'])
    assert rc in (0, None)
    assert SEEN_HEADERS and 'Authorization' not in SEEN_HEADERS[-1]
    assert len(pd.read_csv(tmp_path / 'x.csv')) > 100


def test_list_groups(capsys):
    rc = roman_telem.main(['--plot-groups', str(REPO / 'config' / 'tlm_groups.yaml'),
                           '--list-groups'])
    assert rc == 0
    assert len(capsys.readouterr().out.strip().splitlines()) > 3


def test_ice_monitor_finds_band3_growth(tmp_path):
    out, png = tmp_path / 'ice.csv', tmp_path / 'ice.png'
    rc = roman_telem.main(['--ice-monitor', '--ice-program', '1039',
                           '-s', '2026-09-30', '-e', '2026-10-05',
                           '--ice-reset-after', 'none', '--ice-warmup-pass', 'none',
                           '--api-token', 'test-token', '-o', str(out),
                           '--plot-output', str(png), '--quiet'])
    assert rc == 0
    st = pd.read_csv(out)
    last = st[st['pass_id'].astype(str).str.zfill(10) == PASS_IDS[-1]]
    pd1 = last[last['mnemonic'] == 'WFI_MCE_SRCS_PD1_V'].set_index('step')['change_pct']
    # Band 3: (1.3 * 1.01 - 0.01) / (1.3 - 0.01) - 1 = +1.008 % after the dark.
    assert abs(pd1['band3'] - 1.008) < 0.02
    for b in (1, 2, 4, 5, 6):
        assert abs(pd1[f'band{b}']) < 0.02
    assert png.stat().st_size > 10_000
