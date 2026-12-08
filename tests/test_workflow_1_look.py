"""Workflow 1: find an exposure and look at it (README "Workflows").

roman-mast lists what was taken, roman-fits writes FITS with a WCS,
roman-metadata writes every header keyword as CSV, roman-color and
roman-view-sca make pictures. Offline: the synthetic L2 is read through
--l2-dir exactly as MAST data would be.
"""
import csv

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

import synthetic
from conftest import SCAS, VISIT_F062, VISIT_F158, run_tool


def test_list_exposures(l2_dir, env):
    out = run_tool('roman-mast', '--l2-dir', l2_dir, env=env).stdout
    assert VISIT_F158 in out and VISIT_F062 in out
    assert 'Exposures     : 3' in out
    # Filters narrow the list the same way as on MAST.
    out = run_tool('roman-mast', '--l2-dir', l2_dir, '--visit-id', VISIT_F158,
                   '--exposure', 2, env=env).stdout
    assert 'Exposures     : 1' in out and VISIT_F062 not in out


def test_fits_has_working_wcs(l2_dir, env, tmp_path):
    run_tool('roman-fits', '--l2-dir', l2_dir, '--visit-id', VISIT_F158, '--exposures', 1,
             '--scas', 1, '--out-dir', tmp_path / 'fits', env=env)
    (f,) = (tmp_path / 'fits').glob('*/sca_01.fits')
    with fits.open(f) as h:
        data, w = h[0].data, WCS(h[0].header)
    assert data.shape == (512, 512)
    # The brightest synthetic star on this SCA lands where the WCS says.
    ra, dec, flux, sig = synthetic.sky_sources()
    x, y = w.all_world2pix(ra, dec, 0)
    on = (sig < 2) & (x > 10) & (x < 500) & (y > 10) & (y < 500)
    i = np.flatnonzero(on)[np.argmax(flux[on])]
    yy, xx = np.unravel_index(np.argmax(data[int(y[i]) - 4:int(y[i]) + 5,
                                             int(x[i]) - 4:int(x[i]) + 5]), (9, 9))
    assert abs(int(x[i]) - 4 + xx - x[i]) <= 1.0 and abs(int(y[i]) - 4 + yy - y[i]) <= 1.0
    assert (f.parent / f'metadata_{VISIT_F158}_exp01.csv').exists()


def test_metadata_csv(l2_dir, env, tmp_path):
    out = tmp_path / 'meta.csv'
    run_tool('roman-metadata', '--l2-dir', l2_dir, '--visit-id', VISIT_F158,
             '--exposures', 1, '-o', out, env=env)
    rows = list(csv.DictReader(open(out)))
    assert sorted(int(r['sca']) for r in rows) == list(SCAS)
    assert {r['meta.instrument.optical_element'] for r in rows} == {'F158'}


def test_gray_picture(l2_dir, env, tmp_path):
    from PIL import Image
    run_tool('roman-color', '--sca', 1, '--l2-dir', l2_dir, '--program', 999,
             '--gray', 'F158', '--exposure', 1, '--out-dir', tmp_path, env=env)
    (png,) = tmp_path.glob('*_gray_sca01.png')
    im = np.asarray(Image.open(png).convert('L'))
    assert im.shape[1] == 512                      # full resolution, plus title bar
    assert im.std() > 10                           # not blank


def test_view_sca_png(l2_dir, env, tmp_path):
    fn = synthetic.cal_name(VISIT_F158, 1, 1, 'F158')
    png = tmp_path / 'view.png'
    run_tool('roman-view-sca', l2_dir, fn, '--save-png', png, '--grid', env=env)
    assert png.stat().st_size > 10_000
