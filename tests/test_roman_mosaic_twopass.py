"""Two-pass sky (--sky-solve-only + --sky-offsets): pass 1 keeps no windows,
pass 2's per-input g·d − o equals --sky overlap's apply step."""
import csv
import os
import types

import numpy as np

import roman_mosaic as M


def _res(y0, x0, A, B):
    return (slice(y0, y0 + A.shape[0]), slice(x0, x0 + A.shape[1]), A, B, None)


def test_store_without_windows_writes_nothing(tmp_path):
    st = M._OverlapStore(str(tmp_path), save=False)
    A = np.ones((32, 32), np.float32); B = np.ones_like(A)
    st.add(_res(0, 0, A, B), 1.0, {})
    assert st.items[0]['path'] is None
    assert not os.path.exists(tmp_path / 'overlap')
    s2 = M._OverlapStore(str(tmp_path / 'b'), save=True)
    s2.add(_res(0, 0, A, B), 1.0, {})
    np.testing.assert_array_equal(st.items[0]['val'], s2.items[0]['val'])


def test_offset_equals_overlap_apply():
    rng = np.random.default_rng(1)
    d = rng.normal(1.0, 0.1, (40, 40)).astype(np.float32)
    m = np.clip(rng.uniform(-0.2, 1.2, d.shape), 0, 1).astype(np.float32)  # fractional (feather)
    o, g = 0.0123, 1.004
    A, B = m * d, m                                    # resampling is linear: identity kernel is enough
    one_pass = A + ((g - 1) * A - o * B)               # sky_overlap's apply
    inp = types.SimpleNamespace(data=d.copy(), var=np.ones_like(d), mask=m, sca=3)
    exp = types.SimpleNamespace(visit_id='0108402002001001001', exposure=1)
    M._apply_sky_offset(inp, exp, {('0108402002001001001', 1, 3): (o, g)})
    np.testing.assert_allclose(m * inp.data, one_pass, rtol=0, atol=2e-6)
    assert inp.sky_solved == dict(sky_offset=o, sky_gain=g)


def test_load_sky_offsets(tmp_path):
    p = tmp_path / 'mosaic_inputs.csv'
    with open(p, 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['visit_id', 'exposure', 'in_sca', 'used', 'sky_offset', 'sky_gain'])
        w.writerow(['0108402002001001001', 1, 2, 'True', -0.0007, 1.0])
        w.writerow(['0108402002001001001', 1, 3, 'False', 0.5, 1.0])
    off = M.load_sky_offsets(str(tmp_path))
    assert off == {('0108402002001001001', 1, 2): (-0.0007, 1.0)}
