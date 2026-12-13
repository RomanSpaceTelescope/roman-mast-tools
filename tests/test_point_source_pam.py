"""Pixel-area factor for point sources (roman_photometry.point_source_pam)."""
import numpy as np
from astropy.io import fits
from astropy.table import Table

import roman_photometry as rp


def _hdr(scale_arcsec=0.11, sip_a20=0.0):
    h = fits.Header()
    h['NAXIS'] = 2
    h['NAXIS1'] = h['NAXIS2'] = 4088
    h['CTYPE1'], h['CTYPE2'] = ('RA---TAN-SIP', 'DEC--TAN-SIP') if sip_a20 else ('RA---TAN', 'DEC--TAN')
    h['CRPIX1'] = h['CRPIX2'] = 2044.5
    h['CRVAL1'], h['CRVAL2'] = 270.0, 66.0
    h['CD1_1'], h['CD2_2'] = -scale_arcsec / 3600, scale_arcsec / 3600
    h['CD1_2'] = h['CD2_1'] = 0.0
    if sip_a20:
        h['A_ORDER'] = h['B_ORDER'] = 2
        h['A_2_0'] = sip_a20          # x' = u + a u^2  →  dx'/du = 1 + 2 a u
        h['B_ORDER'] = 2
    return h


def test_area_matches_tangent_plane():
    nom = (0.11 / 206264.806) ** 2
    a = rp.wcs_pixel_area_sr(_hdr(), [2043.5], [2043.5])
    assert abs(a[0] / nom - 1) < 1e-6


def test_sip_stretch_gives_expected_ratio():
    a20 = 2e-6
    nom = (0.11 / 206264.806) ** 2
    u = 1500.0                       # pixels right of CRPIX
    x = 2043.5 + u
    r = rp.point_source_pam(_hdr(sip_a20=a20), [x, 2043.5], [2043.5, 2043.5], nom)
    assert abs(r[0] - (1 + 2 * a20 * u)) < 1e-4
    assert abs(r[1] - 1) < 1e-6


def test_no_wcs_is_one():
    assert np.all(rp.point_source_pam(None, [1, 2], [1, 2], 1e-12) == 1)


def test_apply_scales_flux_and_mag_and_off_switch():
    import roman_phot
    nom = (0.11 / 206264.806) ** 2
    hdr = _hdr(sip_a20=2e-6)
    def tbl():
        return Table({'x': [3543.5], 'y': [2043.5], 'flux_psf': [100.0],
                      'flux_psf_err': [1.0], 'mag_ab': [20.0], 'mag_ab_err': [0.01],
                      'flux_method': ['psf']})
    t, d = tbl(), {}
    roman_phot._apply_point_source_pam(t, None, d, phot_kwargs={}, wcs_hdr=hdr, pixel_area=nom)
    pam = 1 + 2 * 2e-6 * 1500
    assert abs(t['pam'][0] - pam) < 1e-4 and d['pam_applied']
    assert abs(t['flux_psf'][0] - 100 * pam) < 1e-2
    assert abs(t['mag_ab'][0] - (20 + -2.5 * np.log10(pam))) < 1e-4
    assert t['mag_ab_err'][0] == 0.01
    t, d = tbl(), {}
    roman_phot._apply_point_source_pam(t, None, d, phot_kwargs={'apply_pam': False},
                                       wcs_hdr=hdr, pixel_area=nom)
    assert t['pam'][0] == 1 and t['flux_psf'][0] == 100 and not d['pam_applied']
