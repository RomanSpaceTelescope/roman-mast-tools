"""Synthetic checks of roman_clean. Needs numpy, scipy and roman_clean's
PSF helpers only: no MAST, no L2 files."""
import numpy as np
import pytest

import roman_clean as C

N = 400


class GaussPsf:
    """Stands in for PsfModel: a unit-flux Gaussian with power-law wings."""
    half = 45

    def __init__(self, sigma=1.2):
        self.sigma = sigma

    def __call__(self, x, y, dx, dy):
        r2 = np.asarray(dx, float) ** 2 + np.asarray(dy, float) ** 2
        core = np.exp(-r2 / (2 * self.sigma ** 2)) / (2 * np.pi * self.sigma ** 2)
        return 0.9 * core + 0.1 / (np.pi * 9.0) / (1 + r2 / 9.0) ** 1.5 / 2


def scene(flux=2e5, x=200.3, y=199.6, sky=1.0, seed=1, psf=None):
    rng = np.random.default_rng(seed)
    psf = psf or GaussPsf()
    Y, X = np.mgrid[:N, :N]
    truth = (sky + flux * psf(x, y, X - x, Y - y)).astype(np.float32)
    err = np.full((N, N), 0.05, np.float32)
    data = truth + rng.normal(0, 0.05, (N, N)).astype(np.float32)
    return data, np.zeros((N, N), np.uint32), err, truth, psf


def saturate(data, dq, level):
    """What L2 has: flagged, a NaN centre, wrong values around it."""
    sat = data > level
    dq[sat] |= C.SATURATED
    data[sat] = 0.3 * level
    return sat


def test_guide_window_offsets():
    gs = dict(window_xstart=3041, window_xstop=3056, window_ystart=1941, window_ystop=1956)
    assert C.guide_window(gs, 2) == (3038, 3054, 1936, 1952)
    gs = dict(window_xstart=1155, window_xstop=1170, window_ystart=702, window_ystop=717)
    assert C.guide_window(gs, 9) == (1150, 1166, 699, 715)
    # stop = start + 16 in some exposures: same 16 px block, not 17
    gs = dict(window_xstart=3041, window_xstop=3057, window_ystart=1941, window_ystop=1957)
    assert C.guide_window(gs, 1) == (3038, 3054, 1936, 1952)
    assert C.guide_window({}, 1) is None
    assert C.guide_window(None, 1) is None


def test_ghost_of_the_guide_window_only_on_wfi12():
    gs = dict(window_xstart=2579, window_xstop=2594, window_ystart=965, window_ystop=980)
    data = np.ones((C.SCA_SIZE, C.SCA_SIZE), np.float32)
    dq = np.zeros(data.shape, np.uint32)
    m = C.bad_pixel_masks(data, dq, None, 12, gs)['guide_window']
    assert m[962, 2646] and m[977, 2667] and not m[978, 2667] and not m[970, 2668]
    m = C.bad_pixel_masks(data, dq, None, 11, gs)['guide_window']
    assert not m[970, 2650]


def test_negative_pixels_need_significance():
    data = np.full((64, 64), 0.1, np.float32)
    err = np.full((64, 64), 0.1, np.float32)
    data[5, 5] = -0.05       # 1.5 sigma: noise, keep
    data[9, 9] = -2.0        # 21 sigma: bad
    m = C.bad_pixel_masks(data, np.zeros((64, 64), np.uint32), err, 1)['negative']
    assert not m[5, 5] and m[9, 9]


def test_already_flagged_not_counted():
    data = np.full((64, 64), 1.0, np.float32)
    data[3, 3] = -50
    dq = np.zeros((64, 64), np.uint32)
    dq[3, 3] = C.DO_NOT_USE
    assert C.bad_pixel_masks(data, dq, None, 1)['negative'].sum() == 0


def test_circles_stay_on_their_sca():
    assert C.circle_mask(1).sum() == 0
    m = C.circle_mask(13)
    assert m[3420, 2255] and not m[3420, 2255 + 47]


def test_circle_radius():
    m = C.circle_mask(8)
    assert m[2134, 4027] and m[2134, 4059] and not m[2134, 4060]


def test_fill_recovers_a_saturated_core():
    data, dq, err, truth, psf = scene()
    sat = saturate(data, dq, 300.0)
    assert sat.sum() > 4
    info, rows, filled = C.clean_sca(data, dq, err, sca=1, psf=psf, steps=('desaturate',))
    assert info['n_star_psf'] == 1 and filled[sat].all()
    r = rows[0]
    assert abs(r['x'] - 200.3) < 0.1 and abs(r['y'] - 199.6) < 0.1
    assert r['flux'] == pytest.approx(2e5, rel=0.02)
    assert np.allclose(data[sat], truth[sat], rtol=0.05)


def test_filled_pixels_are_tie_breakers():
    data, dq, err, _, psf = scene()
    sat = saturate(data, dq, 300.0)
    C.clean_sca(data, dq, err, sca=1, psf=psf, steps=('desaturate',))
    assert np.all(dq[sat] & C.JUMP_DET)
    assert not np.any(dq[sat] & (C.SATURATED | C.DO_NOT_USE))


def test_real_pixels_outside_blend_untouched():
    data, dq, err, _, psf = scene()
    sat = saturate(data, dq, 300.0)
    before = data.copy()
    C.clean_sca(data, dq, err, sca=1, psf=psf, steps=('desaturate',))
    from scipy.ndimage import binary_dilation
    near = binary_dilation(sat, iterations=5)
    assert np.array_equal(data[~near], before[~near])


def test_defect_cluster_is_not_a_star():
    """Defects carry SATURATED too: no star may be painted on one."""
    data, dq, err, _, psf = scene(flux=0.0)
    data[100:106, 100:106] = np.nan
    dq[100:106, 100:106] = C.SATURATED | C.DEAD
    before = data.copy()
    info, rows, filled = C.clean_sca(data, dq, err, sca=1, psf=psf, steps=('desaturate',))
    assert rows == [] and not filled.any()
    assert np.array_equal(np.isnan(data), np.isnan(before))


def test_saturated_flag_on_flat_sky_is_skipped():
    """No defect bit, but nothing around it looks like a star."""
    data, dq, err, _, psf = scene(flux=0.0)
    data[100:104, 100:104] = np.nan
    dq[100:104, 100:104] = C.SATURATED
    info, rows, filled = C.clean_sca(data, dq, err, sca=1, psf=psf, steps=('desaturate',))
    assert [r['method'] for r in rows] == ['skip'] and not filled.any()


def test_core_too_big_for_the_model_gets_a_plateau():
    data, dq, err, _, psf = scene(flux=3e8)
    sat = saturate(data, dq, 300.0)
    small = GaussPsf()
    small.half = 10
    info, rows, _ = C.clean_sca(data, dq, err, sca=1, psf=small, steps=('desaturate',))
    assert rows[0]['method'] == 'plateau'
    assert np.isfinite(data[sat]).all()


def test_no_psf_model_gets_a_plateau():
    data, dq, err, _, _ = scene()
    sat = saturate(data, dq, 300.0)
    _, rows, _ = C.clean_sca(data, dq, err, sca=1, psf=None, steps=('desaturate',))
    assert rows[0]['method'] == 'plateau' and np.isfinite(data[sat]).all()


def test_star_at_the_edge_does_not_crash():
    data, dq, err, _, psf = scene(x=3.0, y=396.0)
    saturate(data, dq, 300.0)
    C.clean_sca(data, dq, err, sca=1, psf=psf, steps=('desaturate',))


def test_guide_star_rebuilt_inside_the_box_only():
    gs = dict(window_xstart=195, window_xstop=210, window_ystart=197, window_ystop=212)
    data, dq, err, truth, psf = scene(x=199.5, y=199.5)
    x0, x1, y0, y1 = C.guide_window(gs, 1)
    outside = np.ones(data.shape, bool)
    outside[y0:y1, x0:x1] = False
    data[y0:y1, x0:x1] = 0.0
    before = data.copy()
    info, rows, filled = C.clean_sca(data, dq, err, sca=1, guide_star=gs, psf=psf)
    assert [r['kind'] for r in rows] == ['guide']
    assert np.allclose(data[y0:y1, x0:x1], truth[y0:y1, x0:x1], rtol=0.1)
    same = outside & np.isfinite(data)
    assert np.array_equal(data[same], before[same])


def test_guide_window_stays_masked_without_a_star():
    gs = dict(window_xstart=195, window_xstop=210, window_ystart=197, window_ystop=212)
    data, dq, err, _, psf = scene(flux=0.0)
    C.clean_sca(data, dq, err, sca=1, guide_star=gs, psf=psf)
    x0, x1, y0, y1 = C.guide_window(gs, 1)
    assert np.isnan(data[y0:y1, x0:x1]).all()


def test_steps_are_independent():
    data, dq, err, _, psf = scene()
    data[10, 10] = -9
    saturate(data, dq, 300.0)
    info, rows, _ = C.clean_sca(data, dq, err, sca=1, psf=psf, steps=('badpix',))
    assert rows == [] and np.isnan(data[10, 10])
    data2, dq2, err2, _, _ = scene()
    data2[10, 10] = -9
    C.clean_sca(data2, dq2, err2, sca=1, psf=psf, steps=('desaturate',))
    assert data2[10, 10] == -9


def test_fill_holes_small_and_large():
    img = np.full((300, 300), 5.0, np.float32)
    img[50, 50] = np.nan
    yy, xx = np.ogrid[:300, :300]
    img[(yy - 150) ** 2 + (xx - 150) ** 2 < 30 ** 2] = np.nan
    out = C.fill_holes(img)
    assert np.isfinite(out).all() and np.allclose(out, 5.0, atol=1e-3)
    assert np.isnan(img[50, 50])    # input untouched


def test_defect_map_keeps_clusters_not_single_pixels():
    v = np.zeros((300, 300), np.float32)
    v[10, 10] = 1.0                 # one pixel: DQ's job
    v[100:115, 100:115] = 1.0       # 225 px
    m = C.defect_map(v)
    assert not m[10, 10] and m[105, 105]


def test_defect_map_ignores_noise_above_the_fixed_limits():
    rng = np.random.default_rng(3)
    v = rng.normal(0, 0.09, (300, 300)).astype(np.float32)
    assert C.defect_map(v).mean() < 0.001
    v[100:130, 100:130] = 2.0
    assert C.defect_map(v)[115, 115]


def test_each_group_gets_only_its_own_rows(tmp_path):
    c = C.Cleaner(steps=('badpix',))
    c.stats['a.asdf'] = dict(file='a.asdf')
    c.write_csv(tmp_path / 'g1')
    c.stats['b.asdf'] = dict(file='b.asdf')
    c.write_csv(tmp_path / 'g2')
    text = (tmp_path / 'g2' / 'clean_scas.csv').read_text()
    assert 'b.asdf' in text and 'a.asdf' not in text


def test_missing_mask_folder_is_an_error(tmp_path):
    class Args:
        clean, clean_steps, clean_psf = True, 'badpix', 'crds'
        clean_mask = str(tmp_path / 'nope')
    with pytest.raises(SystemExit):
        C.cleaner_from_args(Args)


def test_cleaner_survives_a_broken_file():
    class Broken:
        @property
        def data(self):
            raise OSError('boom')
    c = C.Cleaner(steps=('badpix',))
    info = c(Broken(), 3, 'x_cal.asdf')
    assert 'error' in info
    assert 'error' in c.stats['x_cal.asdf']


def test_gw_corner_blocks_masked_with_padding():
    m = C.gw_corner_mask()
    # junk on 1084 WFI15 exp 1: detector x 12-28, y 4064-4082 (flag box 4060-4076)
    assert m[4064:4082, 12:28].all() and m[12:28, 4064:4082].all()
    assert not m[40, 40] and not m[4040, 12] and m.sum() == 2 * 28 * 36
    data = np.ones((4088, 4088), np.float32)
    dq = np.zeros(data.shape, np.uint32)
    out = C.bad_pixel_masks(data, dq, None, 15)
    assert out['gw_corners'].sum() == 2 * 28 * 36
    off = C.bad_pixel_masks(data, dq, None, 15, cfg=C.CleanConfig(gw_corners=False))
    assert 'gw_corners' not in off
