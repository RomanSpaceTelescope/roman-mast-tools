"""WFI zp correction is skipped for romancal >= 1.2.0 + CRDS >= roman_0102 (2026-12-01)."""
import csv
import types

import pytest

import roman_zp_correct as z


@pytest.mark.parametrize('cal, want', [
    (None, True), (('', ''), True),
    (('1.0.3', ''), True), (('1.0.3', 'roman_0077.pmap'), True),
    (('1.2.0', ''), True), (('1.2.0', 'roman_0101.pmap'), True),
    (('1.1.9', 'roman_0104.pmap'), True),
    (('1.2.0', 'roman_0102.pmap'), False), (('1.2.0', 'crds://roman_0104.pmap'), False),
    (('1.3.1.dev4', 'roman_0110.pmap'), False),
])
def test_needs_correction(cal, want):
    assert z.needs_correction(cal) is want


def test_lookup_skips_new_cal():
    spec = {'table': 't.ecsv', 'dmag': {('F146', 1): 0.24}}
    assert z.lookup(spec, 'F146', 'WFI01', 25.0, l2_cal=('1.0.3', 'roman_0077.pmap')) == (0.24, 't.ecsv')
    assert z.lookup(spec, 'F146', 'WFI01', 25.0, l2_cal=('1.2.0', 'roman_0102.pmap')) == (0.0, '')


def _summary(tmp_path, rows):
    label = '0101802001001003093_0001_f146'
    folder = tmp_path / label
    folder.mkdir()
    with open(folder / f'{label}_summary.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, rows[0].keys())
        w.writeheader()
        w.writerows(rows)
    return str(folder), label


def test_plan_exposure_new_cal(tmp_path):
    corr = types.SimpleNamespace(name='t.ecsv', get=lambda f, s: 0.24)
    base = dict(detector='WFI01', zp_correction_table='')
    folder, label = _summary(tmp_path, [
        dict(base, sca=1, zp_ab=26.0, zp_correction_dmag=0.0,
             calibration_software_version='1.2.0', crds_context='roman_0102.pmap'),
        dict(base, sca=2, zp_ab=26.0, zp_correction_dmag=0.0,
             calibration_software_version='1.0.3', crds_context='roman_0077.pmap'),
        dict(base, sca=3, zp_ab=26.24, zp_correction_dmag=0.24, zp_correction_table='t.ecsv',
             calibration_software_version='1.2.0', crds_context='roman_0104.pmap'),
    ])
    plan, _ = z.plan_exposure(folder, label, corr)
    assert plan[1]['status'] == 'new_cal' and plan[1]['delta'] == 0.0
    assert plan[2]['status'] == 'applied' and plan[2]['delta'] == pytest.approx(0.24)
    assert plan[3]['status'] == 'removed' and plan[3]['delta'] == pytest.approx(-0.24)


def test_mosaic_needs_zp():
    from astropy.io import fits
    import roman_mosaic as m
    h = fits.Header()
    assert m._needs_zp(types.SimpleNamespace(header=h))
    h['CALVER'], h['CRDSCTX'] = '1.2.0', 'roman_0102.pmap'
    assert not m._needs_zp(types.SimpleNamespace(header=h))
    h['CALVER'] = '1.0.3'
    assert m._needs_zp(types.SimpleNamespace(header=h))
