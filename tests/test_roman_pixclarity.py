"""Pixel Clarity colour settings (roman_pixclarity) and their use in
roman-zoom / roman-hips --color-json, on small synthetic roman-mosaic folders
(no MAST)."""
import copy
import json
import math
import os

import numpy as np
import pytest
from astropy.io import fits
from astropy.wcs import WCS
from PIL import Image

import roman_pixclarity as pc

HERE = os.path.dirname(os.path.abspath(__file__))
EXAMPLE = os.path.join(HERE, 'data', 'pixel_clarity_mosaic_color.json')


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def tan_wcs(nx, ny, *, ra=270.0, dec=-29.0, rot_deg=0.0, scale=0.11,
            crpix=None):
    w = WCS(naxis=2)
    w.wcs.ctype = ['RA---TAN', 'DEC--TAN']
    w.wcs.crval = [ra, dec]
    w.wcs.crpix = list(crpix or ((nx + 1) / 2.0, (ny + 1) / 2.0))
    c, s = math.cos(math.radians(rot_deg)), math.sin(math.radians(rot_deg))
    d = scale / 3600.0
    w.wcs.cd = [[-d * c, d * s], [d * s, d * c]]
    return w


def make_mosaic(root, label, filt, img, w, tile=128):
    """A roman-mosaic-like folder: tiles/*.fits (SCI in the primary HDU,
    MOSX0/MOSY0 and the grid WCS shifted to the tile) + a footprint CSV."""
    d = os.path.join(root, label)
    os.makedirs(os.path.join(d, 'tiles'), exist_ok=True)
    ny, nx = img.shape
    for y0 in range(0, ny, tile):
        for x0 in range(0, nx, tile):
            h = w.to_header()
            h['CRPIX1'] -= x0
            h['CRPIX2'] -= y0
            h.update(MOSX0=x0, MOSY0=y0, MOSNX=nx, MOSNY=ny, MOSLABEL=label,
                     FILTER=filt, BUNIT='MJy/sr', PROGRAM='99999')
            fits.PrimaryHDU(img[y0:y0 + tile, x0:x0 + tile].astype(np.float32),
                            h).writeto(os.path.join(
                                d, 'tiles', f'{label}_x{x0}_y{y0}.fits'))
    with open(os.path.join(d, 'mosaic_footprint.csv'), 'w') as f:
        f.write('sca,x,y\n')
        for x, y in ((10, 10), (nx - 10, 10), (nx - 10, ny - 10), (10, ny - 10)):
            f.write(f'1,{x},{y}\n')
    return d


def sky(w, ny, nx, seed, level=0.3, stars=40):
    """Sky + Gaussian stars at fixed RA/Dec (so every grid sees the same
    sky) + a smooth gradient."""
    rng = np.random.default_rng(seed)
    yy, xx = np.mgrid[:ny, :nx]
    ra, dec = w.wcs_pix2world(xx, yy, 0)
    img = level + 0.5 * (ra - 270.0) * 3600 / 30.0 + 0.0 * dec
    srng = np.random.default_rng(1234)          # same stars in every band
    for _ in range(stars):
        sra = 270.0 + srng.uniform(-30, 30) / 3600.0
        sde = -29.0 + srng.uniform(-30, 30) / 3600.0
        f = 10 ** srng.uniform(0.0, 1.5) * rng.uniform(0.5, 1.5)
        r2 = (((ra - sra) * math.cos(math.radians(-29.0))) ** 2
              + (dec - sde) ** 2) * 3600 ** 2 / 0.11 ** 2
        img = img + f * np.exp(-r2 / (2 * 1.5 ** 2))
    return (img + rng.normal(0, 0.02, img.shape)).astype(np.float32)


def small_scheme(**over):
    """Two channels, no curve (rebuilt from the parameters)."""
    d = dict(format=pc.FORMAT, version=2, channels=[
        dict(color='red', mix=[1, 0, 0], filter='F184', lo=0.0, hi=10.0,
             stretch=dict(name='linear'), contrast=1.0, bias=0.5,
             inputs=[dict(file='a_hips', gain=1, offset=0)]),
        dict(color='blue', mix=[0, 0.5, 1], filter='F087', lo=1.0, hi=3.0,
             stretch=dict(name='log', exp=1000), contrast=2.0, bias=0.4,
             invert=False, inputs=[dict(file='b_hips', gain=2, offset=-1)]),
    ], requireAll=True)
    d.update(over)
    return pc.ColorScheme(d, path='/x/small.json')


# ---------------------------------------------------------------------------
# the pipeline
# ---------------------------------------------------------------------------

def test_example_curves_are_their_parameters():
    s = pc.ColorScheme.load(EXAMPLE)
    assert len(s.channels) == 4
    assert [c.filter for c in s.channels] == ['F184', 'F158', 'F129', 'F087']
    for c in s.channels:
        assert c.curve.size == 1024
        assert c.curve_dev < 1e-4          # rounding of the 5-digit export
    assert s.look == dict(saturation=1.95, floor=0.06)
    assert s.require_all


def test_render_matches_hand_computation():
    s = small_scheme(look=None)
    a = np.array([[2.5]])
    b = np.array([[1.3]])
    rgb, ok = s.render([[a], [b]])
    # red: linear, contrast 1, bias 0.5 -> y = x = 0.25
    yr = 0.25
    # blue: value = 2*1.3 - 1 = 1.6, x = 0.3, log stretch, contrast 2, bias .4
    x = 0.3
    st = math.log10(1000 * x + 1) / math.log10(1000)
    yb = min(max((st - 0.4) * 2 + 0.5, 0), 1)
    want = [math.floor(255 * min(yr, 1) + 0.5),
            math.floor(255 * min(0.5 * yb, 1) + 0.5),
            math.floor(255 * min(yb, 1) + 0.5)]
    # the tabulated (1024-point) curve is within one count of the formula
    assert ok[0, 0]
    assert np.abs(rgb[0, 0].astype(int) - want).max() <= 1


def test_look_keeps_grays_and_range_and_boosts_colour():
    out = np.array([[[100., 100., 100.], [200., 120., 40.], [250., 5., 5.],
                     [3., 3., 2.]]])
    same = pc.apply_look(out, saturation=1.0, floor=0.06)
    np.testing.assert_array_equal(same, out)
    boosted = pc.apply_look(out, saturation=1.95, floor=0.06)
    assert (boosted >= 0).all() and (boosted <= 255).all()
    np.testing.assert_array_equal(boosted[0, 0], out[0, 0])      # gray
    assert np.ptp(boosted[0, 1]) > np.ptp(out[0, 1])              # more colour
    # below the luminance floor the boost is off
    np.testing.assert_array_equal(boosted[0, 3], out[0, 3])
    # luminance is kept (to the 8-bit rounding) unless clipped
    Y = lambda c: c @ np.array(pc.LUMA)
    assert abs(Y(boosted[0, 1]) - Y(out[0, 1])) < 1.0


def test_require_all():
    a = np.array([[5.0, np.nan]])
    b = np.array([[2.0, 2.0]])
    rgb, ok = small_scheme().render([[a], [b]])
    assert ok.tolist() == [[True, False]]
    assert (rgb[0, 1] == 0).all()
    rgb, ok = small_scheme(requireAll=False).render([[a], [b]])
    assert ok.tolist() == [[True, True]]
    assert rgb[0, 1, 0] == 0 and rgb[0, 1, 2] > 0     # no red, blue still there


def test_bad_files():
    with pytest.raises(ValueError, match='format'):
        pc.ColorScheme({'format': 'other'})
    d = json.load(open(EXAMPLE))
    d['channels'][0]['mix'] = [1, 0]
    with pytest.raises(ValueError, match='mix'):
        pc.ColorScheme(d)
    d = json.load(open(EXAMPLE))
    del d['channels'][0]['curve']
    d['channels'][0]['stretch'] = {'name': 'histeq', 'formula': '?'}
    with pytest.raises(ValueError, match='curve'):
        pc.ColorScheme(d)


def test_match_inputs():
    s = small_scheme()
    A, B, C = object(), object(), object()
    cands = [(['a', 'a_hips'], 'F184', A), (['zz'], 'F087', B),
             (['c'], 'F129', C)]
    assert pc.match_inputs(s, cands) == [[A], [B]]      # b by its filter
    with pytest.raises(ValueError, match='no unique folder'):
        pc.match_inputs(s, cands[:1])
    two = cands + [(['yy'], 'F087', object())]
    with pytest.raises(ValueError, match='no unique folder'):
        pc.match_inputs(s, two)


# ---------------------------------------------------------------------------
# roman-zoom and roman-hips on synthetic mosaics
# ---------------------------------------------------------------------------

LABELS = {'F184': 'filter_F184_n84', 'F158': 'filter_F158_n185',
          'F129': 'filter_F129_n36', 'F087': 'filter_F087_n12'}


@pytest.fixture(scope='module')
def mosaics(tmp_path_factory):
    """The example's four labels on one grid; F087 also on its own,
    rotated, offset grid (in another folder)."""
    root = str(tmp_path_factory.mktemp('mos'))
    nx, ny = 300, 260
    w = tan_wcs(nx, ny)
    imgs = {}
    for k, (f, lab) in enumerate(LABELS.items()):
        imgs[f] = sky(w, ny, nx, seed=k, level=0.3 + 0.1 * k)
        make_mosaic(root, lab, f, imgs[f], w)
    other = str(tmp_path_factory.mktemp('other'))
    w2 = tan_wcs(320, 300, rot_deg=30.0, crpix=(150.3, 170.8))
    img2 = sky(w2, 300, 320, seed=3, level=0.6)
    make_mosaic(other, LABELS['F087'], 'F087', img2, w2)
    return dict(root=root, other=other, imgs=imgs, w=w, nx=nx, ny=ny)


def test_zoom_source_same_grid_is_pixel_for_pixel(mosaics):
    import roman_zoom as Z
    src = Z.ColorMosaicSource(EXAMPLE, [mosaics['root']])
    assert (src.width, src.height) == (mosaics['nx'], mosaics['ny'])
    got = src.read(0, src.height)
    order = [c.filter for c in src.scheme.channels]
    want, ok = src.scheme.render(
        [[np.flipud(mosaics['imgs'][f])] for f in order])
    want[~ok] = Z.BG
    np.testing.assert_array_equal(got, want)
    # strips give the same picture as one read (tiles are 128 px)
    np.testing.assert_array_equal(
        np.concatenate([src.read(a, min(a + 100, src.height))
                        for a in range(0, src.height, 100)]), got)


def test_zoom_source_resamples_another_grid(mosaics):
    import roman_zoom as Z
    from roman_mosaic import MosaicProducts
    ref = MosaicProducts(os.path.join(mosaics['root'], LABELS['F184']))
    mp2 = MosaicProducts(os.path.join(mosaics['other'], LABELS['F087']))
    on = Z._OnGrid(mp2, ref.grid)
    assert not on.same
    got = on.load(0, ref.grid.nx, 0, ref.grid.ny)
    # truth: the same sky drawn straight on the reference grid
    truth = sky(mosaics['w'], mosaics['ny'], mosaics['nx'], seed=3, level=0.6)
    m = np.isfinite(got)
    assert m.mean() > 0.5
    # bilinear on 1.5-px stars + 0.02 noise: small scatter, no offset
    d = (got - truth)[m]
    assert abs(np.median(d)) < 0.01
    assert np.percentile(np.abs(d), 99) < 0.6
    # and through the whole source: F087 from the other folder
    src = Z.ColorMosaicSource(EXAMPLE, [
        os.path.join(mosaics['root'], LABELS[f]) for f in ('F184', 'F158', 'F129')]
        + [os.path.join(mosaics['other'], LABELS['F087'])])
    rgb = src.read(0, src.height)
    assert (rgb != Z.BG).any(axis=-1).mean() > 0.5


def test_zoom_export_html_and_json_copy(mosaics, tmp_path):
    import roman_zoom as Z
    src = Z.ColorMosaicSource(EXAMPLE, [mosaics['root']])
    out = Z.export(src, formats=('html',), out_dir=str(tmp_path), workers=1)
    zdir = os.path.dirname(out['html'])
    assert os.path.basename(zdir) == \
        'pixel_clarity_mosaic_color_f184-f158-f129-f087_zoom'
    assert json.load(open(os.path.join(zdir, 'pixel_clarity_color.json'))) \
        == json.load(open(EXAMPLE))
    zmax = Z.n_levels(src.width, src.height)
    assert os.path.exists(os.path.join(zdir, 'tiles', str(zmax), '0', '0.jpg'))


def test_hips_color(mosaics, tmp_path):
    import roman_hips as H
    roots = {}
    for f, lab in LABELS.items():
        roots[f] = H.export_mosaic(os.path.join(mosaics['root'], lab),
                                   formats=['fits'], workers=1)
    s = pc.ColorScheme.load(EXAMPLE)
    cands = H._hips_candidates([mosaics['root']])
    per_ch = pc.match_inputs(s, cands)
    assert [r[0] for r in per_ch] == [roots[c.filter] for c in s.channels]
    out = H.export_color(s, per_ch, out_dir=str(tmp_path / 'c_hips'),
                         workers=1)
    props = H.read_properties(out)
    assert props['dataproduct_subtype'] == 'color'
    order = int(props['hips_order'])
    tiles = H._tiles_on_disk(out, order, 'png')
    assert tiles
    n = tiles[0]
    im = np.asarray(Image.open(H.tile_path(out, order, n, 'png')))
    chans = [[fits.getdata(H.tile_path(r[0], order, n, 'fits'))]
             for r in per_ch]
    want, ok = s.render(chans)
    np.testing.assert_array_equal(im[..., 3] > 0, np.flipud(ok))
    np.testing.assert_array_equal(im[..., :3][np.flipud(ok)],
                                  np.flipud(want)[np.flipud(ok)])
    assert os.path.exists(os.path.join(out, 'pixel_clarity_color.json'))
