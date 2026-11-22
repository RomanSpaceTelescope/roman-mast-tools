"""Synthetic checks of roman_zoo_trainer (issue #235): pool from zoo pages,
the label store, refits, uncertainty sampling, the HTTP app, and
roman-phot's default --class-model. No MAST, no images."""
import json
import os
import threading
import types
import urllib.request

import numpy as np
import pytest

import roman_zoo_label as zl
import roman_zoo_trainer as zt

PNG = zl._png_b64(np.zeros((4, 4)))


def _row(rng, i, galaxy, table='extended'):
    """A page row whose features separate galaxies from the rest (noisy)."""
    f = rng.normal(0, 1, len(zl.FEATURES))
    f[zl.FEATURES.index('ext_sig_size')] += 4 if galaxy else -1
    f[zl.FEATURES.index('top2_frac')] += -1 if galaxy else 2
    return dict(t=table, sca=1 + i % 3, x=10.0 + i, y=20.0 + 0.5 * i, w=32, ra=10 + i * 1e-4,
                dec=-5.0, mag=24.0, snr=float(20 + i % 50), cls='extended', ef='', pf='',
                f=[round(float(v), 4) for v in f], png=PNG, truth='galaxy' if galaxy else 'artifact')


def _make_root(tmp_path, n=120, programs=('01062', '01043')):
    rng = np.random.default_rng(1)
    truth = {}
    for prog in programs:
        for e in (1, 2):
            exp = f'{prog}01001001005001_{e:04d}_f158'
            rows = [_row(rng, i, i % 3 != 0) for i in range(n)]
            pts = [_row(rng, 1000 + i, True, 'point') for i in range(5)]
            for r in rows:
                truth[zt.key_str(zt.row_key(exp, r))] = r.pop('truth')
            for r in pts:
                r.pop('truth')
            d = tmp_path / 'phot' / prog / 'exposures' / exp / 'zoo'
            d.mkdir(parents=True)
            zl.write_zoo_html(dict(extended=rows[:n // 2], screened=rows[n // 2:], points=pts),
                              str(d / f'{exp}_zoo.html'), exp_label=exp, quiet=True)
    return tmp_path / 'phot', truth


def test_find_pages_and_programs(tmp_path):
    root, _ = _make_root(tmp_path)
    pages = zt.find_pages([str(root)])
    assert len(pages) == 4
    assert {p['program'] for p in pages} == {'01062', '01043'}
    # a single page and a program folder work too
    assert len(zt.find_pages([pages[0]['path']])) == 1
    assert len(zt.find_pages([str(root / '01062')])) == 2


def test_pool_candidates_only_extended_table(tmp_path):
    root, _ = _make_root(tmp_path)
    pool = zt.Pool([str(root)], seed=0)
    rows = pool.candidates(pool.pages[0])
    assert len(rows) == 120                      # both tabs, no 'point' rows
    assert {r['t'] for r in rows} == {'extended'}
    assert {r['tab'] for r in rows} == {'extended', 'screened'}
    b = pool.batch(30, program='1062')
    assert len(b) == 30 and {r['program'] for r in b} == {'01062'}
    assert all(r['why'] == 'random' and r['p'] is None for r in b)


def test_store_newest_label_wins_and_erase(tmp_path):
    root, _ = _make_root(tmp_path)
    pool = zt.Pool([str(root)], seed=0)
    st = zt.Store(str(tmp_path / 'store'))
    r = pool.candidates(pool.pages[0])[0]
    st.append(r, 'artifact')
    st.append(r, 'galaxy')
    assert [x['label'] for x in st.labels()] == ['galaxy']
    assert r['key'] in st.labelled_keys()
    st.append(r, '')
    assert st.labels() == [] and st.labelled_keys() == set()
    # roman-phot --zoo-labels DIR finds the store's file
    assert zl.find_label_files([st.dir]) == [st.labels_path]


def _label_all(app, truth, rounds, program=None):
    for _ in range(rounds):
        for r in app.next_batch(program):
            app.label(r['key'], truth[r['key']])


def test_app_refits_and_turns_to_uncertain_picks(tmp_path):
    root, truth = _make_root(tmp_path)
    st = zt.Store(str(tmp_path / 'store'))
    app = zt.App(zt.Pool([str(root)], seed=0), st, retrain_every=20, batch=20)
    assert st.model() is None
    _label_all(app, truth, 3)
    m = st.model()
    # first fit as soon as 10 galaxies + 10 others were there, then every 20 labels
    h = st.history()
    assert len(h) == 2 and int(h[0]['n_model_not_galaxy']) == 10
    assert int(h[1]['n_model']) == int(h[0]['n_model']) + 20
    assert m is not None and m['n_galaxy'] + m['n_not_galaxy'] == int(h[1]['n_model'])
    assert os.path.exists(os.path.splitext(st.model_path)[0] + '_report.png')
    b = app.next_batch()
    whys = [r['why'] for r in b]
    assert whys.count('uncertain') == 14 and whys.count('random') == 6
    assert all(r['p'] is not None for r in b)
    # the uncertain picks are closer to the threshold than the random ones
    pu = np.array([r['p'] for r in b if r['why'] == 'uncertain'])
    pr = np.array([r['p'] for r in b if r['why'] == 'random'])
    assert np.median(abs(pu - 0.5)) <= np.median(abs(pr - 0.5))
    # never served twice once labelled
    assert not ({r['key'] for r in b} & st.labelled_keys())


def test_learning_curve_and_train_cli(tmp_path):
    root, truth = _make_root(tmp_path)
    st = zt.Store(str(tmp_path / 'store'))
    app = zt.App(zt.Pool([str(root)], seed=0), st, retrain_every=0, batch=40)
    _label_all(app, truth, 5)
    curve = zt.learning_curve(st.labels())
    assert len(curve) >= 3 and curve[-1]['balanced_accuracy'] > 0.85
    assert zt.main(['train', '--store', st.dir]) == 0
    assert os.path.exists(os.path.join(st.dir, 'learning_curve.png'))
    assert json.load(open(os.path.join(st.dir, 'learning_curve.json')))


def test_http_app(tmp_path):
    root, truth = _make_root(tmp_path)
    st = zt.Store(str(tmp_path / 'store'))
    app = zt.App(zt.Pool([str(root)], seed=0), st, retrain_every=10, batch=12)
    from http.server import ThreadingHTTPServer
    srv = []

    def run():
        import http.server
        orig = http.server.ThreadingHTTPServer.serve_forever
        http.server.ThreadingHTTPServer.serve_forever = lambda self: (srv.append(self), orig(self))
        try:
            zt._serve(app, '127.0.0.1', 0)
        finally:
            http.server.ThreadingHTTPServer.serve_forever = orig
    th = threading.Thread(target=run, daemon=True)
    th.start()
    for _ in range(100):
        if srv:
            break
        threading.Event().wait(0.05)
    base = f'http://127.0.0.1:{srv[0].server_address[1]}'
    get = lambda p: urllib.request.urlopen(base + p).read()
    assert b'roman-zoo-trainer' in get('/')
    s = json.loads(get('/api/state'))
    assert {p['name'] for p in s['programs']} == {'01062', '01043'} and s['n_labels'] == 0
    b = json.loads(get('/api/batch?program=01043'))
    assert len(b['rows']) == 12 and all(r['png'] for r in b['rows'])
    items = [dict(key=r['key'], label=truth[r['key']]) for r in b['rows']]
    req = urllib.request.Request(base + '/api/label', json.dumps(dict(items=items)).encode(),
                                 {'Content-Type': 'application/json'})
    s = json.loads(urllib.request.urlopen(req).read())
    assert s['n_labels'] == 12 and s['by_program'] == {'01043': 12}
    bad = urllib.request.Request(base + '/api/label', json.dumps(dict(key='nope', label='star')).encode())
    with pytest.raises(urllib.error.HTTPError):
        urllib.request.urlopen(bad)
    srv[0].shutdown()


def test_roman_phot_default_class_model(tmp_path, monkeypatch):
    import roman_phot
    a = types.SimpleNamespace(class_model=None, no_class_model=False, quiet=True)
    monkeypatch.setattr(zt, 'STORE_DIR', str(tmp_path))
    assert roman_phot._class_model_from_args(a) is None          # no model in the store
    good = dict(n_galaxy=300, n_not_galaxy=80, cv=dict(galaxy_kept=0.95, not_galaxy_removed=0.8))
    (tmp_path / zt.MODEL_NAME).write_text(json.dumps(good))
    assert roman_phot._class_model_from_args(a) == str(tmp_path / zt.MODEL_NAME)
    # too few non-galaxies, or too many galaxies lost: not used unless asked for
    for bad in (dict(good, n_not_galaxy=16), dict(good, cv=dict(galaxy_kept=0.75))):
        (tmp_path / zt.MODEL_NAME).write_text(json.dumps(bad))
        assert roman_phot._class_model_from_args(a) is None
        assert not zt.default_model_status(bad)[0]
    (tmp_path / zt.MODEL_NAME).write_text(json.dumps(good))
    a.no_class_model = True
    assert roman_phot._class_model_from_args(a) is None
    a.no_class_model, a.class_model = False, 'm.json'
    assert roman_phot._class_model_from_args(a) == os.path.abspath('m.json')
