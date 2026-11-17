"""Synthetic checks of roman_zoom's Aladin layer (the binned picture and its
WCS) and of the page it writes. No network, no MAST."""
import json
import os
import re

import numpy as np
import pytest
from astropy.io import fits
from astropy.wcs import WCS, Sip

import roman_zoom as Z


def _wcs(sip=True, n=1000, mirror=False):
    w = WCS(naxis=2)
    w.wcs.ctype = ['RA---TAN-SIP', 'DEC--TAN-SIP'] if sip else ['RA---TAN', 'DEC--TAN']
    w.wcs.crval = [150.1, 2.2]
    w.wcs.crpix = [n / 2 + 0.3, n / 2 - 0.7]
    s, t = 0.11 / 3600, np.radians(30)
    w.wcs.cd = np.array([[(s if mirror else -s) * np.cos(t), -s * np.sin(t)],
                         [s * np.sin(t), s * np.cos(t)]])
    if sip:
        a, b = np.zeros((4, 4)), np.zeros((4, 4))
        a[2, 0], a[0, 2], a[1, 1], a[3, 0] = 2e-6, -1.5e-6, 1e-6, 3e-10
        b[0, 2], b[2, 0], b[1, 1], b[0, 3] = 2.5e-6, -1e-6, -1.2e-6, 2e-10
        w.sip = Sip(a, b, None, None, w.wcs.crpix)
    return w


def test_overview_factor():
    assert Z.overview_factor(4088, 4088) == 2              # default 2048
    assert Z.overview_factor(4088, 4088, 4096) == 1
    assert Z.overview_factor(4097, 100, 4096) == 2
    assert Z.overview_factor(28000, 18000, 4096) == 8
    assert Z.overview_factor(28000, 18000) == 16


@pytest.mark.parametrize('sip', [True, False])
@pytest.mark.parametrize('k', [1, 2, 8])
@pytest.mark.parametrize('mirror', [False, True])
def test_overlay_wcs_matches_grid(sip, k, mirror):
    """The centre of binned pixel (I, J) is the mean grid position of the
    k x k picture pixels it averages: the sky must agree to << 1 grid px."""
    w = _wcs(sip, mirror=mirror)
    x0, y1, W, H = 37, 950, 800, 700         # a box of the grid, as to_grid()
    nx, ny = -(-W // k), -(-H // k)
    hdr = Z.overlay_wcs(w, x0, y1, k, nx, ny)
    wb = WCS(fits.Header(hdr))
    assert wb.sip is not None if sip else wb.sip is None
    rng = np.random.default_rng(0)
    i = rng.integers(0, nx, 50)               # 0-based binned col, row from the top
    j = rng.integers(0, ny, 50)
    # picture pixel centres averaged by binned (i, j): u = k i + (0.5 .. k - 0.5)
    u = k * (i + 0.5)
    v = k * (j + 0.5)
    gx, gy = x0 + u - 0.5, y1 - 0.5 - v      # grid 0-based (roman_zoom's rule)
    ra, dec = w.all_pix2world(gx, gy, 0)
    # binned FITS row J counts from the bottom of the image file
    ra2, dec2 = wb.all_pix2world(i, ny - 1 - j, 0)
    d = np.hypot((ra2 - ra) * np.cos(np.radians(dec)), dec2 - dec) * 3600
    assert d.max() < 0.11 * 0.01               # < 1 % of a grid pixel


def test_linear_tan():
    """Aladin gets plain TAN: exact without SIP, close to the SIP sky with it."""
    w = _wcs(False)
    hdr = Z.overlay_wcs(w, 0, 1000, 2, 500, 500)
    out, err = Z.linear_tan(hdr)
    assert out == hdr and err == 0
    hdr = Z.overlay_wcs(_wcs(True), 0, 1000, 2, 500, 500)
    out, err = Z.linear_tan(hdr)
    assert out['CTYPE1'] == 'RA---TAN' and 'A_ORDER' not in out
    ws, wl = WCS(fits.Header(hdr)), WCS(fits.Header(out))
    x, y = np.meshgrid(np.linspace(1, 500, 30), np.linspace(1, 500, 30))
    r1, d1 = ws.all_pix2world(x, y, 1)
    r2, d2 = wl.all_pix2world(x, y, 1)
    d = np.hypot((r2 - r1) * np.cos(np.radians(d1)), d2 - d1) * 3600
    assert d.max() <= err * 1.05 + 1e-6          # the reported bound holds
    assert err < 0.11                             # SIP here bends < 1 px
    # the plain WCS is still much closer than ignoring SIP altogether
    nosip = {k: v for k, v in hdr.items() if not k.startswith(('A_', 'B_'))}
    nosip.update(CTYPE1='RA---TAN', CTYPE2='DEC--TAN')
    r3, d3 = WCS(fits.Header(nosip)).all_pix2world(x, y, 1)
    assert np.hypot((r3 - r1) * np.cos(np.radians(d1)), d3 - d1).max() * 3600 > err


def test_resample_to_tan_puts_stars_on_their_sky():
    """A star drawn at its TAN-SIP pixel lands, after resampling, on the
    pixel the plain TAN WCS gives for its RA/Dec."""
    hdr = Z.overlay_wcs(_wcs(True), 0, 1000, 2, 500, 500)
    ws = WCS(fits.Header(hdr))
    yy, xx = np.mgrid[0:500, 0:500]
    pts = [(60.3, 70.2), (250.0, 250.0), (430.7, 455.1), (470.2, 40.4)]   # FITS (I, J)
    img = np.full((500, 500), 30.0)
    for i, j in pts:                     # file row = 500 - J, col = I - 1
        img += 200 * np.exp(-((xx - (i - 1)) ** 2 + (yy - (500 - j)) ** 2) / (2 * 1.5 ** 2))
    out, tan, sip = Z.resample_to_tan(np.clip(img, 0, 255).astype(np.uint8), hdr)
    assert sip > 0 and 'A_ORDER' not in tan
    wl = WCS(fits.Header(tan))
    for i, j in pts:
        ra, dec = ws.all_pix2world(i, j, 1)
        ti, tj = wl.all_world2pix(ra, dec, 1)
        r0, c0 = int(round(500 - tj)), int(round(ti - 1))
        cut = out[r0 - 5:r0 + 6, c0 - 5:c0 + 6].astype(float) - 30
        cut[cut < 0] = 0
        cy, cx = np.mgrid[r0 - 5:r0 + 6, c0 - 5:c0 + 6]
        dr = (cy * cut).sum() / cut.sum() - (500 - tj)
        dc = (cx * cut).sum() / cut.sum() - (ti - 1)
        assert np.hypot(dr, dc) < 0.25, (i, j, dr, dc)   # bilinear: ~0.2 px at worst


def test_no_data_mask_keeps_isolated_bg_pixels():
    img = np.full((50, 60), 100, np.uint8)
    img[10, 10] = Z.BG                          # one sky pixel at BG by chance
    img[30:, 40:] = Z.BG                        # a real no-data block
    m = Z._no_data(img)
    assert not m[10, 10]
    assert m[30:, 40:].all() and m.sum() == 20 * 20
    rgb = np.dstack([img, img, img])
    rgb[35, 45, 1] = 7                          # not BG in every band
    m3 = Z._no_data(rgb)
    assert not m3[35, 45] and m3[30, 40]


def _fits(path, n=600, nan_corner=True):
    rng = np.random.default_rng(1)
    img = rng.normal(1, 0.05, (n, n)).astype(np.float32)
    img[100:110, 50:400] += 5                   # a bar: shows the orientation
    if nan_corner:
        img[-100:, -100:] = np.nan
    hdr = _wcs(True, n).to_header(relax=True)
    fits.PrimaryHDU(img, hdr).writeto(path, overwrite=True)
    return img


@pytest.mark.parametrize('px', [2048, 256])
def test_export_writes_overlay(tmp_path, px):
    img = _fits(tmp_path / 'im.fits')
    out = Z.export(str(tmp_path / 'im.fits'), out_dir=str(tmp_path), overlay_px=px)
    zdir = os.path.dirname(out['html'])
    html = open(out['html']).read()
    cfg = json.loads(re.search(r'const C = (\{.*?\});\n', html).group(1))
    ov = cfg['aladin']['overlay']
    k = 1 if px == 2048 else 4                  # 600 px -> 150 px at 256
    assert ov['k'] == k and ov['file'] == 'aladin_overlay.js'
    assert ov['wcs']['NAXIS1'] == -(-600 // k) and ov['wcs']['CTYPE1'] == 'RA---TAN'
    assert not any(key.startswith('A_') for key in ov['wcs']) and 0 < ov['sip_arcsec'] < 1
    assert cfg['aladin']['hips'] == []          # a FITS file has no HiPS
    assert len(cfg['aladin']['simbad_tap']) == 2 and cfg['aladin']['js_module'].startswith('https://')
    js = open(os.path.join(zdir, 'aladin_overlay.js')).read()
    m = re.match(r'window\.RZ_OVERLAY = "data:image/webp;base64,([A-Za-z0-9+/=]+)";\n$', js)
    assert m
    import base64
    import io
    from PIL import Image
    im = np.asarray(Image.open(io.BytesIO(base64.b64decode(m.group(1)))))
    assert im.shape == (-(-600 // k), -(-600 // k), 4)
    # row 0 of the file = the top of the picture = the last FITS row; the
    # NaN corner (last FITS rows, last columns) is the top right, transparent
    c = 100 // k
    assert (im[:c - 1, -(c - 1):, 3] == 0).all()
    assert (im[c + 2:, :, 3] == 255).all()
    # the bright bar (FITS rows 100-109) = file rows 490-499 from the top
    rows = im[..., 0].astype(float).mean(axis=1)
    assert 490 / k - 1 <= np.argmax(rows) <= 499 / k + 1


def test_export_no_overlay(tmp_path):
    _fits(tmp_path / 'im.fits')
    out = Z.export(str(tmp_path / 'im.fits'), out_dir=str(tmp_path), overlay_px=2048)
    zdir = os.path.dirname(out['html'])
    assert os.path.exists(os.path.join(zdir, 'aladin_overlay.js'))
    out = Z.export(str(tmp_path / 'im.fits'), out_dir=str(tmp_path), overlay_px=0)
    html = open(out['html']).read()
    assert '"overlay": null' in html
    assert not os.path.exists(os.path.join(zdir, 'aladin_overlay.js'))   # stale file removed
