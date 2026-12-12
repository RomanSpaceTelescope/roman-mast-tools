"""roman_l4_stats on synthetic roman-phot folders with the L4 merge."""

import os

import numpy as np
import pandas as pd
import pytest

import roman_l4_stats as S

VISIT = '0104306001001002001'


def _sky(x, y, ra0=294.4, dec0=46.4, scale=0.11):
    """Inverse gnomonic projection of a 0.11\"/px tangent-plane grid."""
    xi = np.radians((x - 2044) * scale / 3600)
    eta = np.radians((y - 2044) * scale / 3600)
    r0, d0 = np.radians(ra0), np.radians(dec0)
    den = np.cos(d0) - eta * np.sin(d0)
    ra = r0 + np.arctan2(xi, den)
    dec = np.arctan2(np.sin(d0) + eta * np.cos(d0), np.hypot(xi, den))
    return np.degrees(ra), np.degrees(dec)


def _write_exposure(root, exp, filt, rng, *, n=400, dpsf=0.05, daper=-0.01, zp_dmag=0.02,
                    n_l4_only=50, sat=10, area_scale=1.0):
    lab = f'{VISIT}_{exp:04d}_{filt}'
    d = os.path.join(root, 'exposures', lab)
    os.makedirs(d)
    m = np.linspace(17.0, 24.0, n)                  # true magnitudes
    err = 0.002 + 0.02 * 10 ** (0.4 * (m - 22))     # quoted error, both catalogs
    pos = np.random.default_rng(7)                  # same stars in every exposure
    x, y = pos.uniform(0, 4088, n), pos.uniform(0, 4088, n)
    ra, dec = _sky(x, y)                            # 0.11"/px on the tangent plane
    noise = lambda: rng.normal(0, 1, n) * err   # noqa: E731
    phot = m + noise()
    kind_sat = np.arange(n) < sat                   # brightest: roman-phot bright stars
    pt = pd.DataFrame(dict(x=x, y=y, ra=ra, dec=dec, sca=1, mag_ab=phot + zp_dmag, mag_err=err,
                           mag_aper=phot + zp_dmag, mag_aper_err=err, mag_psf=phot + zp_dmag,
                           mag_psf_err=err, flux_method='psf', bs_flag='', psf_fit_flag='',
                           l4_label=np.arange(n), l4_sep_mas=3.0, l4_class='point',
                           l4_mag_psf=m + dpsf + noise(), l4_mag_psf_err=err,
                           l4_mag_aper=m + daper + noise(), l4_mag_aper_err=err * 1.2,
                           l4_mag_kron=m + 0.1, l4_mag_kron_err=err))
    pt.loc[kind_sat, 'bs_flag'] = 'bright_star'
    pt[~kind_sat].to_csv(os.path.join(d, f'{lab}_point_sources.csv'), index=False)
    pt[kind_sat].to_csv(os.path.join(d, f'{lab}_bright_stars.csv'), index=False)
    # L4: the same stars (same positions, a 1 mas RA offset) + faint ones roman-phot missed
    k = n_l4_only
    l4 = pd.DataFrame(dict(sca=1, label=np.arange(n + k),
                           x=np.r_[x + 0.01, rng.uniform(0, 4088, k)],
                           y=np.r_[y, rng.uniform(0, 4088, k)],
                           ra=np.r_[ra + 1.0 / 3.6e6 / np.cos(np.radians(dec)),
                                    294.4 + rng.uniform(0, 0.05, k)],
                           dec=np.r_[dec, 46.4 + rng.uniform(0, 0.05, k)], **{'class': 'point'},
                           mag_psf=np.r_[pt.l4_mag_psf, np.full(k, 25.0)],
                           mag_psf_err=np.r_[err, np.full(k, 0.2)],
                           mag_aper=np.r_[pt.l4_mag_aper, np.full(k, 25.0)],
                           mag_aper_err=np.r_[err * 1.2, np.full(k, 0.2)],
                           mag_kron=np.r_[pt.l4_mag_kron, np.full(k, 25.0)],
                           mag_kron_err=0.01, warning_flags=0, psf_flags=0,
                           image_flags=np.r_[np.where(kind_sat, 2, 0), np.zeros(k, int)],
                           psf_gof=1.0, sharpness=0.7, roundness1=0.0, fwhm=0.2,
                           phot_table=np.r_[np.where(kind_sat, 'bright_star', 'point'),
                                            np.full(k, '')]))
    l4.to_csv(os.path.join(d, f'{lab}_l4.csv'), index=False)
    nominal = (0.11 / 206264.806) ** 2 / area_scale
    pd.DataFrame(dict(sca=[1], zp_correction_dmag=[zp_dmag], pixel_area_sr=[nominal])).to_csv(
        os.path.join(d, f'{lab}_summary.csv'), index=False)
    return d


@pytest.fixture
def program(tmp_path):
    rng = np.random.default_rng(1)
    for exp in (2, 3):
        _write_exposure(str(tmp_path), exp, 'f062', rng)
    return str(tmp_path)


def test_offsets_completeness_and_repeat(program, tmp_path):
    out = str(tmp_path / 'out')
    summary = S.run([program], out, snr_min=50, color='none', plots=False, quiet=True)
    assert len(summary) == 1
    r = summary[0]
    assert r['filter'] == 'F062' and r['n_exposures'] == 2
    # zp correction taken off roman-phot: the offsets are the injected ones
    assert r['dpsf_median'] == pytest.approx(0.05, abs=0.003)
    assert r['daper_median'] == pytest.approx(-0.01, abs=0.003)
    assert r['dkron_median'] == pytest.approx(0.10, abs=0.003)
    assert r['dra_mas'] == pytest.approx(1.0, abs=0.05)
    assert r['pam_min'] == pytest.approx(1.0, abs=1e-3) and r['pam_max'] == pytest.approx(1.0, abs=1e-3)
    assert r['dpsf_pam_median'] == pytest.approx(r['dpsf_median'], abs=1e-3)
    assert r['ddec_mas'] == pytest.approx(0.0, abs=0.05)
    assert r['dx_pix'] == pytest.approx(0.01, abs=1e-6)
    assert r['err_ratio_aper'] == pytest.approx(1.2, abs=1e-6)
    # every roman-phot star has an L4 match; 50 faint L4 sources per file do not
    assert r['phot_star_in_l4'] == 1.0
    assert r['l4_point_in_phot'] == pytest.approx(400 / 450)
    # repeatability: both catalogs carry noise = their quoted error -> pull ~ 1
    assert r['pull_phot'] == pytest.approx(1.0, abs=0.25)
    assert r['pull_l4_psf'] == pytest.approx(1.0, abs=0.25)
    for name in ('summary', 'mag', 'completeness', 'classes', 'sca', 'flags', 'repeat',
                 'matches'):
        assert os.path.exists(os.path.join(out, f'l4_stats_{name}.csv')), name
    assert os.path.exists(os.path.join(out, 'l4_stats_report.md'))
    flags = pd.read_csv(os.path.join(out, 'l4_stats_flags.csv'))
    sat = flags[flags.flag == 'L4 image_flags SATURATED']
    assert int(sat.n.iloc[0]) == 20           # 10 per exposure
    # saturated stars are not in the clean sample
    assert r['n_hi'] < 2 * 390


def test_pixel_area(tmp_path):
    rng = np.random.default_rng(2)
    for exp in (2, 3):
        _write_exposure(str(tmp_path), exp, 'f062', rng, area_scale=1.01)
    r = S.run([str(tmp_path)], str(tmp_path / 'o'), color='none', plots=False, quiet=True)[0]
    assert r['pam_min'] == pytest.approx(1.01, abs=2e-3)
    # roman-phot on the pixel-area convention: 1 % more flux -> offset 2.5 log10(1.01) higher
    assert r['dpsf_pam_median'] - r['dpsf_median'] == pytest.approx(2.5 * np.log10(1.01), abs=1e-3)


def test_keep_zp_correction(program, tmp_path):
    summary = S.run([program], str(tmp_path / 'out2'), color='none', plots=False, quiet=True,
                    keep_zp_correction=True)
    assert summary[0]['dpsf_median'] == pytest.approx(0.03, abs=0.003)


def test_depth_extrapolates_past_faintest_bin():
    mag = np.linspace(18, 22, 400)
    err = 1.0857 / (1000 * 10 ** (-0.4 * (mag - 18)))   # SNR 1000 at 18, 25 at 22
    d = S.depth(mag, err)
    assert d['extrap10'] and d['extrap5']
    assert d[10] == pytest.approx(23.0, abs=0.15)
    assert d[5] == pytest.approx(23.75, abs=0.15)
    d = S.depth(np.r_[mag, mag + 4], np.r_[err, err * 10 ** 1.6])
    assert not d['extrap10'] and d[10] == pytest.approx(23.0, abs=0.15)


def test_plots(program, tmp_path):
    out = str(tmp_path / 'out3')
    S.run([program], out, color='none', quiet=True)
    assert os.path.exists(os.path.join(out, 'l4_stats_f062.png'))
    assert os.path.exists(os.path.join(out, 'l4_stats_overview.png'))


def test_no_merge_is_an_error(tmp_path):
    os.makedirs(tmp_path / 'exposures' / f'{VISIT}_0002_f062')
    with pytest.raises(SystemExit):
        S.run([str(tmp_path)], str(tmp_path / 'o'), quiet=True, plots=False)
