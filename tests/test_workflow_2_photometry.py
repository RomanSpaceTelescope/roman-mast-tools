"""Workflow 2: photometry of an exposure (README "Workflows").

roman-phot on the synthetic L2 must find the injected stars where they
are, at consistent magnitudes, and measure the injected sky; roman-zodi
predicts the zodiacal light for a pointing.
"""
import numpy as np
import pandas as pd

import synthetic
from conftest import VISIT_F158, run_tool


def _exposure_dir(phot_root, visit=VISIT_F158, exp=1, filt='f158'):
    return phot_root / '00999' / 'exposures' / f'{visit}_{exp:04d}_{filt}'


def test_outputs_and_summary(phot_root):
    d = _exposure_dir(phot_root)
    label = d.name
    for suffix in ('summary.csv', 'point_sources.csv', 'extended_sources.csv',
                   'sources.csv', 'timing.json', 'image_mosaic.png'):
        assert (d / f'{label}_{suffix}').exists(), suffix
    s = pd.read_csv(d / f'{label}_summary.csv')
    assert list(s['sca']) == [1, 2]
    assert (s['n_point'] >= 15).all() and (s['n_sources'] >= 20).all()
    # Background: the synthetic sky is flat at SKY_MJYSR before any
    # zeropoint scaling; roman-phot's level must be within 25 % of it.
    assert np.allclose(s['bkg_fit_median'], synthetic.SKY_MJYSR, rtol=0.25)
    assert not (d / f'{label}_errors.json').exists()


def test_point_sources_are_the_injected_stars(phot_root):
    d = _exposure_dir(phot_root)
    pts = pd.read_csv(d / f'{d.name}_point_sources.csv')
    ra_col = 'ra' if 'ra' in pts else [c for c in pts if c.lower().startswith('ra')][0]
    dec_col = 'dec' if 'dec' in pts else [c for c in pts if c.lower().startswith('dec')][0]
    ra, dec, flux, sig = synthetic.sky_sources()
    stars = sig < 2
    cosd = np.cos(np.radians(synthetic.DEC0))
    sep = np.hypot((pts[ra_col].values[:, None] - ra[stars][None]) * cosd,
                   pts[dec_col].values[:, None] - dec[stars][None]) * 3600
    best = sep.min(axis=1)
    assert np.median(best) < 0.05              # arcsec: astrometry from the WCS
    assert (best < 0.2).mean() > 0.9           # nearly all are real stars
    # Magnitudes follow the injected fluxes: slope -2.5 in log10(flux).
    mag_col = next(c for c in ('mag_ab', 'mag', 'mag_aper') if c in pts)
    j = sep.argmin(axis=1)[best < 0.2]
    m = pts[mag_col].values[best < 0.2]
    f = flux[stars][j]
    ok = np.isfinite(m)
    slope = np.polyfit(np.log10(f[ok]), m[ok], 1)[0]
    assert abs(slope + 2.5) < 0.1


def test_zodi_prediction(env):
    out = run_tool('roman-zodi', '--ra', 150.1, '--dec', 2.2, '--time',
                   '2026-10-01T00:00:00', '--filter', 'F158', env=env).stdout
    row = out.strip().splitlines()[-1].split(',')
    assert row[5] == 'F158' and 0.1 < float(row[6]) < 10      # MJy/sr
