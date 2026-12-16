"""Synthetic checks of roman_mast_watch: visits from MAST rows, grouping, state
across polls and week rollover, Markdown pages, and pasting L3 previews onto
their skycell grid. No network, no MAST."""
import datetime as dt
import json
import os
from types import SimpleNamespace

import numpy as np
import pytest
from astropy.table import Table

import roman_mast_watch as W

UTC = dt.timezone.utc


def _row(vid, exp, filt='F158', start='2026-12-08T10:00:00.1234567', etype='WFI_IMAGE',
         ra_v1=150.0, dec_v1=2.0, pa_v3=60.0, exptime=140.0, prog_title='Deep field'):
    return {'fileSetName': f'r{vid}_{exp:04d}_wfi01_{filt.lower()}',
            'program': int(vid[:5]), 'visit_id': vid, 'optical_element': filt,
            'exposure_type': etype, 'exposure_time': exptime,
            'exposure_start_time': start, 'ra': np.nan, 'dec': np.nan,
            'ra_v1': ra_v1, 'dec_v1': dec_v1, 'pa_v3': pa_v3,
            'program_title': prog_title, 'investigator_name': 'Doe, Jane',
            'target_aperture': 'WFI_CEN', 'filedate': '2026-12-09T01:00:00'}


def _table(rows):
    return Table(rows=rows, names=list(rows[0]))


V1 = '0108401001001001001'          # program 1084, plan 1, pass 1, segment 1, obs 1, visit 1
V2 = '0108401001001002001'          # same segment, next observation
V3 = '0108401002001001001'          # next pass
DARK = '0102501001001001001'


def _rows():
    return [_row(V1, 1, start='2026-12-08T10:00:00'), _row(V1, 2, start='2026-12-08T10:03:00'),
            _row(V2, 1, 'F129', start='2026-12-08T10:10:00', ra_v1=150.05),
            _row(V3, 1, start='2026-12-14T00:30:00'),                     # Monday: next week
            _row(DARK, 1, 'DARK', start='2026-12-08T09:00:00', etype='WFI_DARK',
                 ra_v1=1.0, dec_v1=1.0, pa_v3=1.0, prog_title='Darks')]


def test_times_and_weeks():
    t = W.parse_time('2026-12-08T19:31:31.4440000')
    assert t == dt.datetime(2026, 12, 8, 19, 31, 31, 444000, tzinfo=UTC)
    assert W.parse_time('--') is None and W.parse_time(None) is None
    assert W.parse_time('2026-12-08 01:02:03Z').hour == 1
    # Sunday 23:59 and Monday 00:00 are in different ISO weeks
    assert W.iso_week(dt.datetime(2026, 12, 13, 23, 59, tzinfo=UTC)) == '2026-W50'
    assert W.iso_week(dt.datetime(2026, 12, 14, 0, 0, tzinfo=UTC)) == '2026-W51'
    assert W.week_bounds('2026-W50') == (dt.date(2026, 12, 7), dt.date(2026, 12, 13))
    assert W.iso_week(dt.datetime(2027, 1, 1, tzinfo=UTC)) == '2026-W53'


def test_visits_from_table():
    vis = W.visits_from_table(_table(_rows()))
    assert set(vis) == {V1, V2, V3, DARK}
    v = vis[V1]
    assert v['program'] == 1084 and v['n_exposures'] == 2 and v['filters'] == ['F158']
    assert v['exptime']['F158'] == {'n': 2, 'each': 140.0, 'total': 280.0}
    assert v['first_start'] == '2026-12-08T10:00:00Z' and v['last_start'] == '2026-12-08T10:03:00Z'
    assert v['week'] == '2026-W50' and vis[V3]['week'] == '2026-W51'
    assert v['sky'] and not vis[DARK]['sky']
    assert vis[DARK]['ra'] is None                       # placeholder pointing: no footprint
    # field center: the 18 SCAs sit ~0.5 deg from V1, radius ~0.4-0.5 deg
    assert 0.2 < W.footprint_center(v['exposures'].values())[2] < 0.7
    assert 0.3 < np.hypot((v['ra'] - 150.0) * np.cos(np.radians(2)), v['dec'] - 2.0) < 0.9


def test_merge_reports_only_new():
    known = {}
    now = dt.datetime(2026, 12, 8, 12, tzinfo=UTC)
    new, upd = W.merge_visits(known, W.visits_from_table(_table(_rows()[:3])), now)
    assert sorted(new) == [V1, V2] and upd == []
    new, upd = W.merge_visits(known, W.visits_from_table(_table(_rows()[:3])), now)
    assert new == [] and upd == []                       # same rows: nothing to report
    more = _rows()[:3] + [_row(V1, 3, start='2026-12-08T10:06:00')]
    new, upd = W.merge_visits(known, W.visits_from_table(_table(more)), now)
    assert new == [] and upd == [V1] and known[V1]['n_exposures'] == 3


def test_group_visits_by_segment_and_field():
    rows = _rows() + [_row('0108401001001003001', 1, start='2026-12-08T11:00:00',
                           ra_v1=170.0, dec_v1=-20.0)]   # same segment, far away
    groups = W.group_visits(W.visits_from_table(_table(rows)))
    by_first = {g['id']: g for g in groups}
    assert by_first[V1]['visit_ids'] == [V1, V2] and by_first[V1]['n_exposures'] == 3
    assert by_first[V1]['filters'] == ['F129', 'F158']
    assert '0108401001001003001' in by_first              # its own field
    assert by_first[V3]['visit_ids'] == [V3]               # other pass
    assert W.describe_segment(by_first[V1]['segment']) == 'plan 1, pass 1, segment 1'
    assert len({g['signature'] for g in groups}) == len(groups)


def test_coadd_pattern():
    assert W.coadd_fileset_pattern([V1, V2]) == 'r01084_p_v0100100100*'
    assert W.coadd_fileset_pattern([V1]) == 'r01084_p_v01001001001001*'


def test_select_tiles():
    t = [{'filter': 'F158', 'skycell': s, 'visit_id': v, 'fileset': f'{v}{s}'}
         for v in (V1, V2) for s in ('a', 'b', 'c')]
    t.append({'filter': 'F158', 'skycell': 'd', 'visit_id': V1, 'fileset': 'only-v1'})
    got = W.select_tiles(t, [V1, V2], 5)
    assert len(got) == 5
    assert {x['skycell'] for x in got} == {'a', 'b', 'c', 'd'}          # every skycell
    assert all(x['visit_id'] == V2 for x in got if x['skycell'] in 'abc'
               and x['fileset'].startswith(V2)) and got[-1]['visit_id'] == V2
    assert len(W.select_tiles(t, [V1, V2], 2)) == 4                     # outline kept


def test_order_tiles_and_pick_filters():
    t = [{'filter': 'F158', 'skycell': 'a', 'visit_id': V2, 'fileset': 'x2'},
         {'filter': 'F158', 'skycell': 'a', 'visit_id': V1, 'fileset': 'x1'},
         {'filter': 'F158', 'skycell': 'a', 'visit_id': V1, 'fileset': 'x1'},
         {'filter': 'F129', 'skycell': 'a', 'visit_id': V1, 'fileset': 'x3'}]
    assert [x['fileset'] for x in W.order_tiles(t, [V1, V2])] == ['x1', 'x3', 'x2']
    by = {'F213': [1] * 5, 'F062': [1] * 5, 'F158': [1] * 9, 'F106': [1]}
    assert W.pick_filters(by, 2) == ['F062', 'F158']
    assert W.pick_filters(by, 9) == ['F062', 'F106', 'F158', 'F213']


def _tile_wcs(x_ref, y_ref, scale, crval, nx=100):
    from astropy.wcs import WCS
    w = WCS(naxis=2)
    w.wcs.ctype = ['RA---TAN', 'DEC--TAN']
    w.wcs.crval = crval
    w.wcs.crpix = [x_ref + 1, y_ref + 1]
    w.wcs.cdelt = [-scale, scale]
    return w


def test_assemble_tiles_grid_and_wcs():
    """Four tiles of one projection cell (100 px, 10 px overlap) drawn at 20 px
    (s = 0.2), each with a marker in its first data column/row: the canvas has
    them in place, north up, and its WCS puts the tile centers back on the sky."""
    scale, crval, nx = 1e-4, [30.0, -60.0], 100
    tiles, images = [], []
    for i, j in [(0, 0), (1, 0), (0, 1), (1, 1)]:
        x_ref, y_ref = -500.0 - 90 * i, 300.0 - 90 * j     # whole preview pixels
        ra, dec = _tile_wcs(x_ref, y_ref, scale, crval).wcs_pix2world((nx - 1) / 2, (nx - 1) / 2, 0)
        tiles.append({'x_ref': x_ref, 'y_ref': y_ref, 'nx': nx, 'ny': nx, 'pixel_scale': scale,
                      'ra': float(ra), 'dec': float(dec), 'skycell': f'030m60x{i}y{j}'})
        img = np.zeros((20, 20, 4), np.uint8)
        img[..., 3] = 255
        img[..., 0] = 10 * (1 + i + 2 * j)            # tile id in red
        img[-1, :, 1] = 200                            # PNG last row = south edge
        images.append(img)
    canvas, wcs = W.assemble_tiles(tiles, images)
    assert canvas.shape == (38, 38, 4)                 # 2 tiles of 20 px, 2 px overlap
    assert canvas[0, 0, 0] == 10 and canvas[-1, -1, 0] == 40
    assert canvas[0, -1, 0] == 20 and canvas[-1, 0, 0] == 30
    assert canvas[0, 5, 1] == 200                      # south edge at canvas row 0
    ox = np.floor(min(-t['x_ref'] for t in tiles) * 0.2)
    oy = np.floor(min(-t['y_ref'] for t in tiles) * 0.2)
    for t in tiles:                                    # the solved WCS reproduces the centers
        x, y = wcs.wcs_world2pix(t['ra'], t['dec'], 0)
        assert abs(x - (((nx - 1) / 2 + 0.5 - t['x_ref']) * 0.2 - 0.5 - ox)) < 1e-3
        assert abs(y - (((nx - 1) / 2 + 0.5 - t['y_ref']) * 0.2 - 0.5 - oy)) < 1e-3
    assert abs(wcs.wcs.cdelt[1] - scale / 0.2) < 1e-12 and wcs.wcs.cdelt[0] < 0   # east left


def test_clear_outside_keeps_star_cores():
    img = np.full((20, 20, 4), 255, np.uint8)           # opaque white = off data
    img[4:16, 4:16, :3] = (120, 40, 0)                  # data
    img[9:11, 9:11, :3] = 255                           # saturated star core in the data
    out = W.clear_outside(img)
    assert out[0, 0, 3] == 0 and out[19, 5, 3] == 0     # outside: transparent
    assert out[10, 10, 3] == 255 and out[5, 5, 3] == 255
    assert img[0, 0, 3] == 255                          # input untouched


def test_projection_cell():
    assert W.projection_cell('082m68x56y36') == '082m68'
    assert W.projection_cell('261p72x37y67') == '261p72'


def _args(out, **kw):
    a = dict(out=str(out), days=7.0, programs=None, list_darks=True, no_dss=True, no_l3=True,
             l3_size='thumb', l3_filters=1, l3_max_tiles=400, l3_days=7.0, l3_recheck_hours=6.0, max_l3=40, login=False)
    a.update(kw)
    return SimpleNamespace(**a)


def test_poll_state_and_week_rollover(tmp_path, monkeypatch):
    rows = _rows()
    monkeypatch.setattr(W, 'query_exposures', lambda m, d, p: _table(rows))
    W.VERBOSE = False
    now = dt.datetime(2026, 12, 14, 6, tzinfo=UTC)               # Monday of W51
    s1 = W.poll(_args(tmp_path), missions=object(), now=now)
    assert s1['new_visits'] == 4 and s1['changed_groups'] == 3
    st = json.load(open(tmp_path / 'state.json'))
    assert set(st['visits']) == {V1, V2, V3, DARK}
    w50 = (tmp_path / '2026-W50' / 'README.md').read_text()
    w51 = (tmp_path / '2026-W51' / 'README.md').read_text()
    assert 'program 1084, plan 1, pass 1, segment 1' in w50 and V2 in w50
    assert 'plan 1, pass 2, segment 1' in w51 and V1 not in w51
    assert '## Darks and lamp flats' in w50 and DARK in w50
    assert 'L3 on MAST**: not checked yet' in w50
    index = (tmp_path / 'README.md').read_text()
    assert index.index('2026-W51') < index.index('2026-W50')    # newest week first
    assert '[2026-W50](2026-W50/README.md)' in index
    # second poll, same MAST answer: nothing new, pages of old weeks untouched
    mtime = os.path.getmtime(tmp_path / '2026-W50' / 'README.md')
    s2 = W.poll(_args(tmp_path), missions=object(), now=now + dt.timedelta(minutes=30))
    assert s2['new_visits'] == 0 and s2['changed_groups'] == 0
    assert os.path.getmtime(tmp_path / '2026-W50' / 'README.md') == mtime
    # a third exposure of V1 arrives late: only its group (week 50) changes
    rows.append(_row(V1, 3, start='2026-12-08T10:06:00'))
    s3 = W.poll(_args(tmp_path), missions=object(), now=now + dt.timedelta(hours=1))
    assert s3['updated_visits'] == 1 and s3['changed_groups'] == 1
    assert '4 exposures' in (tmp_path / '2026-W50' / 'README.md').read_text()
    # next week with no data yet: a fresh, empty page and an index line
    W.poll(_args(tmp_path), missions=object(), now=dt.datetime(2026, 12, 21, 1, tzinfo=UTC))
    w52 = (tmp_path / '2026-W52' / 'README.md').read_text()
    assert '0 visits from 0 programs' in w52
    assert '2026-W52' in (tmp_path / 'README.md').read_text()


def test_newest_group_on_top(tmp_path):
    vis = W.visits_from_table(_table(_rows()[:3] + [
        _row('0108401001001001002', 1, start='2026-12-09T08:00:00', ra_v1=10.0, dec_v1=40.0)]))
    groups = [g for g in W.group_visits(vis) if g['week'] == '2026-W50']
    md = W.week_markdown('2026-W50', groups, {}, vis, now=dt.datetime(2026, 12, 10, tzinfo=UTC))
    assert md.index('2026-12-09 08:00') < md.index('2026-12-08 10:00')
    assert md.count('<details>') == 2 and '[Aladin Lite](' in md


def test_prune_cache(tmp_path):
    d = tmp_path / 'l3'
    d.mkdir()
    old, new = d / 'old.png', d / 'new.png'
    old.write_bytes(b'x')
    new.write_bytes(b'x')
    os.utime(old, (0, 0))
    assert W.prune_cache(str(tmp_path), 10) == 1
    assert new.exists() and not old.exists()


def test_prune_keeps_index_summary(tmp_path):
    st = W.load_state(str(tmp_path / 'state.json'))
    vis = W.visits_from_table(_table(_rows()))
    W.merge_visits(st['visits'], vis)
    dropped = W.prune_state(st, dt.datetime(2027, 3, 1, tzinfo=UTC))
    assert set(dropped) == {V1, V2, V3, DARK}
    assert sum(r['n_visits'] for r in st['week_summary']['2026-W50']) == 3


def test_coadd_search_falls_back_per_visit(monkeypatch):
    import roman_mast as rm
    calls = []

    def fake(missions, **kw):
        calls.append(kw['fileSetName'])
        if kw['fileSetName'] == W.coadd_fileset_pattern([V1, V2]):
            n = rm._MAST_ROW_CAP                         # capped: rows of unknown visits
            return Table({'fileSetName': ['r01084_p_v09999999999999_000p00x1y1_f158'] * n})
        vid = V1 if V1[5:] in kw['fileSetName'] else V2
        return Table({'fileSetName': [f'r01084_p_v{vid[5:]}_030m60x1y2_f158'],
                      'optical_element': ['F158'], 'skycell_name': ['030m60x1y2'],
                      'x_ref': [-100.5], 'y_ref': [200.5], 'pixel_scale_ref': [1.5e-5],
                      'image_shape': ['[5000, 5000]'], 'ra': [30.0], 'dec': [-60.0]})

    monkeypatch.setattr(rm, '_query_criteria_retry', fake)
    W.VERBOSE = False
    tiles = W.query_coadd_tiles(None, [V1, V2])
    assert calls[1:] == [W.coadd_fileset_pattern([V2]), W.coadd_fileset_pattern([V1])]
    assert {t['visit_id'] for t in tiles} == {V1, V2}
    assert W.order_tiles(tiles, [V1, V2])[-1]['visit_id'] == V2


def test_merge_cells():
    """Two projection cells: the bigger keeps its grid on top, the other is
    resampled next to it on the same sky grid."""
    scale = 1e-3
    a = np.zeros((20, 20, 4), np.uint8)
    a[..., 0], a[..., 3] = 200, 255
    b = np.zeros((20, 20, 4), np.uint8)
    b[..., 1], b[..., 3] = 200, 255
    wa = W.tan_wcs(30.0, -60.0, scale, 20, 20)
    wb = W.tan_wcs(30.0, -60.0 + 15 * scale, scale, 20, 20)   # 15 px north
    canvas, wcs, n = W.merge_cells([(b, wb, 5), (a, wa, 9)])
    assert n == 2 and canvas.shape[0] >= 34 and canvas.shape[1] >= 20
    x, y = wcs.wcs_world2pix(30.0, -60.0, 0)                  # center of a: red
    assert canvas[int(round(float(y))), int(round(float(x))), 0] == 200
    x, y = wcs.wcs_world2pix(30.0, -60.0 + 22 * scale, 0)     # only b there: green
    px = canvas[int(round(float(y))), int(round(float(x)))]
    assert px[1] == 200 and px[0] == 0 and px[3] == 255
    x, y = wcs.wcs_world2pix(30.0, -60.0 + 8 * scale, 0)      # overlap: a on top
    assert canvas[int(round(float(y))), int(round(float(x))), 0] == 200
