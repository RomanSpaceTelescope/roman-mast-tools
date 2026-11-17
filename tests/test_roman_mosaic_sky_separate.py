"""Synthetic checks of roman-mosaic --sky-separate (issue #227): the smooth
background and the sources of an input SCA are calibrated apart. No MAST,
no L2 files."""
from types import SimpleNamespace

import numpy as np
import pytest

import roman_mosaic as M
from roman_stack import _Input

N = 512


def stars(n=60, flux=3e3, sigma=1.3, seed=2):
    rng = np.random.default_rng(seed)
    Y, X = np.mgrid[:N, :N]
    img = np.zeros((N, N), np.float32)
    xy = rng.uniform(20, N - 20, (n, 2))
    for x, y in xy:
        img += (flux / (2 * np.pi * sigma ** 2)
                * np.exp(-((X - x) ** 2 + (Y - y) ** 2) / (2 * sigma ** 2)))
    return img, xy


def galaxy(peak=2.0, r=180.0):
    """A big, smooth halo: much wider than the background mesh."""
    Y, X = np.mgrid[:N, :N]
    return (peak * np.exp(-((X - 150) ** 2 + (Y - 300) ** 2)
                          / (2 * r ** 2))).astype(np.float32)


def make_input(data, sca=3, filt='F158', photmjsr=0.5, noise=0.01, seed=3):
    rng = np.random.default_rng(seed)
    data = (data + rng.normal(0, noise, data.shape)).astype(np.float32)
    exp = SimpleNamespace(optical_element=filt, visit_id='v', exposure=1)
    return _Input(exp=exp, sca=sca, data=data,
                  mask=np.ones(data.shape, np.float32),
                  jump=np.zeros(data.shape, np.uint8),
                  var=np.full(data.shape, noise ** 2, np.float32),
                  weight=1.0 / noise ** 2, gwcs=None,
                  header={'PHOTMJSR': photmjsr}, center=(0.0, 0.0))


@pytest.fixture
def zp_table(tmp_path):
    """Two SCAs of F158 with k = 0.8 and 1.2 (dmag = -2.5 log10 k)."""
    p = tmp_path / 'wfi_zp_correction_test.ecsv'
    rows = ['filter sca dmag']
    for sca, k in ((3, 0.8), (4, 1.2)):
        rows.append(f'F158 {sca} {-2.5 * np.log10(k):.8f}')
    p.write_text('\n'.join(rows) + '\n')
    return M.ZpCorrection(str(p), mode='sca')


def test_background_ignores_stars():
    s, _ = stars()
    sky = 1.0 + 1e-3 * np.arange(N)[None, :].astype(np.float32)   # gentle ramp
    rng = np.random.default_rng(5)
    data = (sky + s + rng.normal(0, 0.01, s.shape)).astype(np.float32)
    B, src, info = M.smooth_background(data, np.ones_like(data, bool), mesh=32)
    assert np.allclose(B, sky, atol=0.01)
    assert 0 < info['src_frac'] < 0.2


def test_big_halo_goes_to_background():
    s, _ = stars()
    g = galaxy()
    rng = np.random.default_rng(5)
    data = (0.5 + g + s + rng.normal(0, 0.01, s.shape)).astype(np.float32)
    B, _, _ = M.smooth_background(data, np.ones_like(data, bool), mesh=32)
    rest = data - B
    # The halo is in B: what is left away from the stars is ~0. At the
    # halo's peak (2.0 here) the 3x3 median of the mesh sits ~2 % low (a
    # maximum), which then gets k[SCA] / mean k instead of 1: < 0.5 %.
    _, src, info = M.smooth_background(data, np.ones_like(data, bool),
                                       mesh=32)
    assert abs(np.median(rest[~src])) < 0.01
    # The core rises above the first-pass background as one big blob: it
    # is kept as extended emission, not masked as a source.
    assert info['extended_kept'] >= 1
    assert abs(np.median(rest[250:350, 100:200])) < 0.03 * 2.0


def test_masked_pixels_stay_zero_and_holes_filled():
    data = np.full((N, N), 2.0, np.float32)
    good = np.ones((N, N), bool)
    good[:100, :100] = False           # a dead corner: boxes filled
    B, _, info = M.smooth_background(data, good, mesh=32)
    assert info['boxes_filled'] > 0
    assert np.allclose(B, 2.0)


def test_separate_sky_gets_mean_k_stars_get_sca_k(zp_table):
    """Same sky and stars on two SCAs with k = 0.8 and 1.2: without the split
    the sky differs by 1.5x between them; with it the sky matches (mean k)
    and the star fluxes still get each SCA's own k."""
    s, _ = stars()
    sky = 1.0
    out = {}
    for sca in (3, 4):
        for sep in (None, dict(mesh=32)):
            inp = make_input(sky + s, sca=sca)
            cal, _, k, _, extra = M._prepare(inp, True, 'keep', zp=zp_table,
                                             separate=sep)
            B, src, _ = M.smooth_background(inp.data, inp.mask > 0, mesh=32)
            out[sca, sep is not None] = dict(
                sky=float(np.median(inp.data[~src])),
                flux=float((inp.data - B).sum()), k=k, extra=extra)
    kbar = np.sqrt(0.8 * 1.2)
    # Old way: sky x k per SCA.
    assert out[3, False]['sky'] == pytest.approx(0.5 * 0.8, rel=0.01)
    assert out[4, False]['sky'] == pytest.approx(0.5 * 1.2, rel=0.01)
    # Split: one sky level, the filter's mean k.
    for sca in (3, 4):
        assert out[sca, True]['sky'] == pytest.approx(0.5 * kbar, rel=0.01)
        assert out[sca, True]['extra']['bkg_k'] == pytest.approx(kbar, rel=1e-6)
    # Star fluxes: same with and without the split, k per SCA.
    for sca, k in ((3, 0.8), (4, 1.2)):
        assert out[sca, True]['flux'] == pytest.approx(out[sca, False]['flux'],
                                                       rel=0.01)
        assert out[sca, True]['flux'] == pytest.approx(0.5 * k * s.sum(),
                                                       rel=0.02)


def test_flat_multiplies_sources_only(zp_table):
    s, xy = stars()
    flat = np.full((N, N), 1.0, np.float32)
    flat[:, N // 2:] = 1.1               # right half: +10 % for stars
    inp = make_input(1.0 + s, sca=3, noise=0.001)
    M._prepare(inp, True, 'keep', zp=zp_table, separate=dict(mesh=32),
               flat=lambda sca: flat)
    kbar = np.sqrt(0.8 * 1.2)
    B, src, _ = M.smooth_background(inp.data, inp.mask > 0, mesh=32)
    left = np.median(inp.data[:, :N // 2][~src[:, :N // 2]])
    right = np.median(inp.data[:, N // 2:][~src[:, N // 2:]])
    assert left == pytest.approx(0.5 * kbar, rel=0.005)
    assert right == pytest.approx(0.5 * kbar, rel=0.005)   # sky: no flat
    rest = inp.data - B
    sl = s * 0.5 * 0.8
    fl = rest[:, :N // 2].sum() / sl[:, :N // 2].sum()
    fr = rest[:, N // 2:].sum() / sl[:, N // 2:].sum()
    assert fr / fl == pytest.approx(1.1, rel=0.02)          # stars: flat


def test_no_zp_no_flat_is_identity_for_sky():
    s, _ = stars()
    inp = make_input(1.0 + s, noise=0.001)
    before = inp.data.copy()
    M._prepare(inp, True, 'keep', zp=None, separate=dict(mesh=32))
    assert np.allclose(inp.data, 0.5 * before, atol=1e-4)


def test_crop_flat_uses_origin():
    f = np.arange(100, dtype=np.float32).reshape(10, 10) + 1
    inp = SimpleNamespace(data=np.zeros((4, 3), np.float32), origin=(5, 2))
    c = M._crop_flat(f, inp)
    assert c.shape == (4, 3)
    assert c[0, 0] == f[2, 5]
    assert M._crop_flat(None, inp) is None


def test_bkg_sca_keeps_k_on_sky_flat_on_sources_only(zp_table):
    """--sky-separate sca: the background gets its SCA's own k, the L-flat
    still multiplies the sources only."""
    s, _ = stars()
    flat = np.full((N, N), 1.1, np.float32)
    inp = make_input(1.0 + s, sca=4, noise=0.001)
    _, _, k, _, extra = M._prepare(inp, True, 'keep', zp=zp_table,
                                   separate=dict(mesh=32, bkg='sca'),
                                   flat=lambda sca: flat)
    assert k == pytest.approx(1.2)
    assert extra['bkg_k'] == pytest.approx(1.2)
    B, src, _ = M.smooth_background(inp.data, inp.mask > 0, mesh=32)
    assert np.median(inp.data[~src]) == pytest.approx(0.5 * 1.2, rel=0.005)
    assert (inp.data - B).sum() == pytest.approx(0.5 * 1.2 * 1.1 * s.sum(),
                                                 rel=0.02)
