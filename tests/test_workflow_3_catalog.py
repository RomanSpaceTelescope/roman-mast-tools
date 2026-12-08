"""Workflow 3: one catalog for a whole program (README "Workflows").

roman-catalog merges the roman-phot catalogs of every exposure into one
source list (offline: --no-gaia), roman-catalog-plots draws its diagnostics
and roman-sky puts every program of the output root on one sky map.
"""
import numpy as np
import pandas as pd

import synthetic
from conftest import run_tool


def test_catalog_merges_exposures(phot_root, env):
    prog = phot_root / '00999'
    listing = run_tool('roman-catalog', prog, '--list', env=env)
    assert '0099901001001002001_0001_f062' in listing.stdout + listing.stderr
    run_tool('roman-catalog', prog, '--no-gaia', '--max-sources', 0, env=env)
    cat = pd.read_csv(prog / 'catalog' / '00999_catalog.csv')
    det = pd.read_csv(prog / 'catalog' / '00999_detections.csv')
    exps = pd.read_csv(prog / 'catalog' / '00999_exposures.csv')
    assert len(exps) == 3 and len(det) > len(cat) > 40
    # The two dithered F158 exposures see the same stars: most catalog
    # sources were detected more than once.
    assert (cat['n_det'] > 1).mean() > 0.5
    assert set(det['roman_source_id']) == set(cat['roman_source_id'])
    # Every star of the synthetic sky that roman-phot saw is one source:
    # no source is closer than the match radius to another.
    ra_c, dec_c = 'ra', 'dec'
    cosd = np.cos(np.radians(synthetic.DEC0))
    dx = (cat[ra_c].values[:, None] - cat[ra_c].values[None]) * cosd * 3600
    dy = (cat[dec_c].values[:, None] - cat[dec_c].values[None]) * 3600
    d = np.hypot(dx, dy) + np.eye(len(cat)) * 99
    assert d.min() > 0.25


def test_catalog_plots_and_sky_map(phot_root, env):
    prog = phot_root / '00999'
    if not (prog / 'catalog' / '00999_catalog.csv').exists():
        run_tool('roman-catalog', prog, '--no-gaia', '--max-sources', 0, env=env)
    run_tool('roman-catalog-plots', prog, env=env)
    pngs = list((prog / 'catalog').rglob('*.png')) + list((prog / 'analysis').rglob('*.png'))
    assert pngs
    run_tool('roman-sky', phot_root, '--no-html', env=env)
    assert (phot_root / 'analysis' / 'sky' / 'sky_galactic.png').exists()
