"""Workflow 6: a gap-filled mosaic, viewed in the browser (README "Workflows").

roman-mosaic puts the two dithered F158 exposures on one north-up sky grid
(a crop around the field, --near), --from-tiles re-renders it without
re-reading the inputs, roman-zoom makes the browser tile pyramid, and
roman-fits --stack co-adds the same exposures per SCA.
"""
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

import synthetic
from conftest import run_tool


def _mosaic(l2_dir, env, out):
    run_tool('roman-mosaic', '--l2-dir', l2_dir, '--program', 999, '--filter', 'F158',
             '--near', synthetic.RA0, synthetic.DEC0, '--radius', 1.5, '--north-up',
             '--no-clean', '--no-hips', '--out-dir', out, env=env)
    (d,) = [p for p in out.iterdir() if p.is_dir()]
    return d


def test_mosaic_list(l2_dir, env):
    out = run_tool('roman-mosaic', '--l2-dir', l2_dir, '--program', 999,
                   '--filter', 'F158', '--list', env=env)
    assert '2 exposure' in out.stdout + out.stderr or 'n02' in out.stdout + out.stderr


def test_mosaic_zoom_and_retile(l2_dir, env, tmp_path):
    d = _mosaic(l2_dir, env, tmp_path / 'mosaics')
    (f,) = d.glob('*_bin1.fits')
    with fits.open(f) as h:
        hdu = next(x for x in h if x.data is not None and x.data.ndim == 2)
        data, w = hdu.data, WCS(hdu.header)
    assert np.isfinite(data).mean() > 0.2          # 2 small SCAs in a 3' box
    # Stars of the synthetic sky are where the mosaic's WCS puts them.
    ra, dec, flux, sig = synthetic.sky_sources()
    x, y = w.all_world2pix(ra, dec, 0)
    ny, nx = data.shape
    on = (sig < 2) & (x > 6) & (x < nx - 7) & (y > 6) & (y < ny - 7) & (flux > 300)
    assert on.sum() >= 5
    for xi, yi in zip(x[on], y[on]):
        box = data[int(round(yi)) - 3:int(round(yi)) + 4, int(round(xi)) - 3:int(round(xi)) + 4]
        if not np.isfinite(box).all():
            continue
        j, i = np.unravel_index(np.nanargmax(box), box.shape)
        assert abs(i - 3 + round(xi) - xi) <= 1.0 and abs(j - 3 + round(yi) - yi) <= 1.0
    assert (d / 'mosaic_members.csv').exists() and list(d.glob('*_bin1.png'))

    # New look from the saved tiles: no inputs read.
    run_tool('roman-mosaic', '--from-tiles', d, '--stretch', 'sqrt', env=env)

    # Browser zoom.
    run_tool('roman-zoom', d, env=env)
    (html,) = d.glob('*_zoom/index.html')
    assert 'html' in html.read_text().lower()


def test_fits_stack_of_repeats(env, tmp_path):
    """Repeats at one pointing are added pixel by pixel per SCA. (Dithered
    stacks reproject onto full 4088 px SCA grids, too big for a unit test.)"""
    l2 = tmp_path / 'l2'
    synthetic.make_visit(l2, visit_id='0099904001001001001', exposures=(1, 2, 3), scas=(1,))
    run_tool('roman-fits', '--l2-dir', l2, '--visit-id', '0099904001001001001', '--stack',
             '--scas', 1, '--out-dir', tmp_path / 'stack', env=env)
    (f,) = (tmp_path / 'stack').rglob('sca_01*.fits')
    with fits.open(f) as h:
        data = next(x.data for x in h if x.data is not None and x.data.ndim == 2)
    one = synthetic.render(synthetic.make_gwcs(synthetic.RA0 - 0.5 * 512 * synthetic.PIXSCALE
                                               * 1.05 / np.cos(np.radians(synthetic.DEC0)),
                                               synthetic.DEC0, (512, 512)),
                           (512, 512), noise=False)[0]
    # The mean of 3 noisy repeats is close to the noise-free sky, and closer
    # than one exposure's noise (~0.07 MJy/sr on the sky).
    resid = np.nanstd((data - one)[50:-50, 50:-50])
    assert resid < 0.06
