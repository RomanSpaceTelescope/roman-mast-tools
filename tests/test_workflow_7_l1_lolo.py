"""Workflow 7: L1 ramps -> L2, then detector non-linearity (README "Workflows").

roman-l1-batch plans one task per L1 SCA file still to calibrate (the MAST
listing is replaced by a stand-in), its report lists the finished L2 in
cal_files.txt, and every --l2-dir tool reads that list. roman-lolo then
fits the count-rate non-linearity of a synthetic lamp-on / lamp-off set with
a known injected alpha.
"""
import json
import os

import pandas as pd
import pytest

import roman_l1_batch as L1
import synthetic
from conftest import run_tool

VISIT = '0099905001001001001'


def _items():
    """What query_l1 makes of MAST's UNCAL rows: 2 exposures x 2 SCAs."""
    items = []
    for e in (1, 2):
        for s in (1, 2):
            fsn = f'r{VISIT}_{e:04d}_wfi{s:02d}_f106'
            items.append({'fileset': fsn, 'filename': f'{fsn}_uncal.asdf',
                          'visit_id': VISIT, 'exposure': e, 'sca': s, 'filter': 'F106',
                          'exposure_type': 'WFI_IMAGE', 'exposure_time': 139.8,
                          'start_time': '2026-10-05T00:00:00',
                          'exp_label': f'{VISIT}_{e:04d}_f106'})
    return items


def test_plan_run_report_then_local_l2(monkeypatch, tmp_path, capsys, env):
    monkeypatch.setenv('ROMAN_CMDLOG_DIR', str(tmp_path / 'cmdlog'))
    # MAST already has an L2 for exposure 2 SCA 2: the plan must skip it.
    on_mast = {f'r{VISIT}_0002_wfi02_f106'}
    monkeypatch.setattr(L1, 'query_l1', lambda args: (_items(), on_mast))
    root, man = tmp_path / 'root', tmp_path / 'run' / 'manifest.jsonl'
    L1.cmd_plan(['--program', '999', '--manifest', str(man), '--output-root', str(root)])
    assert capsys.readouterr().out.strip().splitlines()[-1] == '3'      # tasks
    header, items = L1.read_manifest(str(man))
    assert header['n_tasks'] == 3 and len(items) == 3

    # Stand in for the array tasks: each writes its _cal.asdf and status.
    sdir = L1._status_dir(str(man))
    os.makedirs(sdir, exist_ok=True)
    for it in items[:2]:
        p = L1.cal_path(str(root), it)
        os.makedirs(os.path.dirname(p), exist_ok=True)
        synthetic.make_cal(p, visit_id=VISIT, exposure=it['exposure'], sca=it['sca'],
                           filt='F106', start='2026-10-05T00:00:00')
        json.dump({'state': 'ok'}, open(os.path.join(sdir, f"sca_file_{it['index']:05d}.json"), 'w'))
    L1.cmd_report(['--manifest', str(man)])
    summary = pd.read_csv(man.parent / 'l1_summary.csv')
    assert sorted(summary['state']) == ['missing', 'ok', 'ok']
    assert (man.parent / 'retry.txt').read_text().strip() == '2'
    cal_list = root / '00999' / 'l2' / 'cal_files.txt'
    assert len(cal_list.read_text().split()) == 2

    # A second plan only lists what is still missing.
    L1.cmd_plan(['--program', '999', '--manifest', str(tmp_path / 'run2' / 'm.jsonl'),
                 '--output-root', str(root)])
    assert capsys.readouterr().out.strip().splitlines()[-1] == '1'

    # The finished L2 behaves like MAST for every --l2-dir tool.
    out = run_tool('roman-mast', '--l2-dir', cal_list, env=env).stdout
    assert VISIT in out and 'Products kept : 2' in out


@pytest.fixture(scope='module')
def lolo_l2(tmp_path_factory):
    d = tmp_path_factory.mktemp('lolo') / 'l2'
    kw = dict(scas=(1,), filters=('F106',), sky=20.0, scale=60.0, alpha=0.99)
    synthetic.make_visit(d, visit_id='0099802001001001001', exposures=(1, 2),
                         start='2026-10-03T00:00:00', **kw)
    synthetic.make_visit(d, visit_id='0099802001001002001', exposures=(1, 2),
                         start='2026-10-03T01:00:00', exposure_type='WFI_LOLO',
                         pedestal=50.0, rcs={'active': True, 'led': '3', 'counts': 600}, **kw)
    return d


def test_lolo_finds_the_set(lolo_l2, env):
    out = run_tool('roman-lolo', 'list', lolo_l2, env=env).stdout
    assert 'off 001001001' in out and 'on 001002001' in out and 'counts 600' in out


def test_lolo_recovers_injected_alpha(lolo_l2, env, tmp_path):
    out = tmp_path / 'lolo'
    run_tool('roman-lolo', 'run', lolo_l2, '--out-dir', out, '--scas', 1,
             '--filter', 'F106', '--image', 'data', env=env)
    (fit,) = out.glob('*/sca_01/fit.json')
    lev = json.load(open(fit))['levels'][0]
    for method in ('pixel', 'star'):
        a, e = lev[method]['alpha'], lev[method]['alpha_err']
        assert abs(a - 0.99) < max(4 * e, 0.002), (method, a, e)
    assert (fit.parent / 'lolo.png').stat().st_size > 10_000
    run_tool('roman-lolo', 'report', out, env=env)
    assert (out / 'lolo_summary.csv').exists()
