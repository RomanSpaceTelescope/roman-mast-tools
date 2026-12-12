"""--outlier-reject on synthetic inputs: a cosmic ray in one input and a low
pixel in another are taken out; a jittered star and plain noise stay."""
import types

import numpy as np

import roman_mosaic as rm


def _setup(tmp_path, n=10, size=64, seed=1):
    rng = np.random.default_rng(seed)
    sky, sig = 0.12, 0.002
    yy, xx = np.mgrid[:size, :size].astype(float)
    acc = types.SimpleNamespace(
        sum_wd=np.zeros((size, size), np.float32),
        sum_w=np.zeros((size, size), np.float32),
        sum_w2v=np.zeros((size, size), np.float32),
        nexp=np.zeros((size, size), np.int16),
        grid=types.SimpleNamespace(ny=size, nx=size))
    acc.blocks = lambda: iter([(slice(0, size), slice(0, size))])
    acc.flush = lambda: None
    store = rm._OverlapStore(str(tmp_path), save=True, keep_var=True)
    store.items = []
    sl = (slice(0, size), slice(0, size))
    for i in range(n):
        dx, dy = rng.normal(0, 0.1, 2)          # registration jitter
        star = 50.0 * np.exp(-((xx - 32 - dx) ** 2 + (yy - 32 - dy) ** 2)
                             / (2 * 1.2 ** 2))
        v = sky + star + rng.normal(0, sig, (size, size))
        if i == 3:
            v[10, 10] = 4500.0                  # cosmic ray
        if i == 6:
            v[50, 20] = sky - 50 * sig          # dead / low pixel
        A = v.astype(np.float32)
        B = np.ones_like(A)
        C = np.full_like(A, sig ** 2)
        w = 1.0 / sig ** 2
        acc.sum_wd += w * A
        acc.sum_w += w * B
        acc.sum_w2v += w * w * B * C
        acc.nexp += 1
        path = str(tmp_path / f'{i:05d}.npy')
        np.save(path, np.stack([A, B, C]))
        store.items.append(dict(path=path, ys=sl[0], xs=sl[1], w=w,
                                row={}, g=1.0, o=0.0))
    return acc, store, sky


def test_outliers_rejected_star_kept(tmp_path):
    acc, store, sky = _setup(tmp_path)
    mos0 = acc.sum_wd / acc.sum_w
    assert mos0[10, 10] > 400                   # the CR shows before
    summ, _ = rm.reject_outliers(store, acc, workers=2)
    mos = acc.sum_wd / acc.sum_w
    assert abs(mos[10, 10] - sky) < 0.005       # CR gone
    assert abs(mos[50, 20] - sky) < 0.005       # low pixel gone
    assert acc.nexp[10, 10] == 9 and acc.nexp[50, 20] == 9
    assert store.items[3]['row']['n_outlier_px'] >= 1
    # star: no input pixel rejected inside 3 px of the core
    assert (acc.nexp[29:36, 29:36] == 10).all()
    # plain noise: < 0.1 % of input pixels rejected besides the two
    assert summ['n_outlier_px'] < 2 + 0.001 * 10 * 64 * 64
