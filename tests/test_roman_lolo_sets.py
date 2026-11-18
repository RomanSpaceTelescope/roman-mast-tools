"""roman_lolo_fit set finding: one set per pointing when an observation
takes several pointings (program 1024 pass 34), unchanged otherwise."""
import numpy as np

import roman_lolo_fit as L

# Pass 34 layout: every observation = 3 pointings x 2 exposures; obs 2 is
# lamp off, 3-4 lamp on, obs 5 = one more lamp-on exposure at pointing 1
# only, obs 9 = a lamp-off exposure at pointing 1 after everything else.
POINT = [(69.1781, -61.6390), (69.2470, -61.6869), (69.3700, -61.7700)]


def _fi(obs, exp, lamp, counts, ip, minute, sca=2):
    ra, dec = POINT[ip]
    vid = f'0102406034001{obs:03d}001'
    return L.FileInfo(
        key=f'r{vid}_{exp:04d}_wfi{sca:02d}_f106_cal.asdf', source='local',
        visit_id=vid, exposure=exp, sca=sca, filter='F106',
        exp_type='WFI_LOLO' if lamp else 'WFI_IMAGE', rcs_active=lamp,
        led='3' if lamp else '', counts=counts, exptime=47.4,
        start=f'2026-11-13T19:{minute:02d}:00', ra_v1=ra + 1e-5 * exp,
        dec_v1=dec)


def _pass34():
    out, t = [], 0
    for obs, lamp, counts in ((2, False, 0), (3, True, 60), (4, True, 300)):
        for exp in range(1, 7):
            out.append(_fi(obs, exp, lamp, counts, (exp - 1) // 2, t))
            t += 1
    out.append(_fi(5, 1, True, 15000, 0, t))
    out.append(_fi(9, 1, False, 0, 0, t + 1))
    return out


def test_pass34_one_set_per_pointing():
    sets = L.find_sets(_pass34())
    assert [s.label for s in sets] == [
        '0102406034001002001_f106_p1', '0102406034001002001_f106_p2',
        '0102406034001002001_f106_p3']
    p1, p2, p3 = sets
    assert [s.pointing for s in sets] == [1, 2, 3]
    # The 15000-count exposure exists at pointing 1 only; the trailing
    # lamp-off (obs 9) has no lamp-on after it, so it starts no set.
    assert p1.on_visits == ['0102406034001003001', '0102406034001004001',
                            '0102406034001005001']
    assert p2.on_visits == p3.on_visits == p1.on_visits[:2]
    assert [f.exposure for f in p1.exposures(p1.off_visit, 2)] == [1, 2]
    assert [f.exposure for f in p2.exposures(p2.off_visit, 2)] == [3, 4]
    assert [f.exposure for f in p3.exposures('0102406034001004001', 2)] == [5, 6]
    assert p1.scas() == [2]


def test_single_pointing_label_unchanged():
    files = [f for f in _pass34() if f.exposure in (1, 2)]
    for f in files:          # pass 27 style: one pointing per observation
        f.ra_v1, f.dec_v1 = POINT[0]
    sets = L.find_sets(files)
    assert [s.label for s in sets] == ['0102406034001002001_f106']
    assert sets[0].pointing == 0


def test_missing_pointing_is_one_pointing():
    files = _pass34()
    for f in files:          # an old lolo_files.csv without ra_v1/dec_v1
        f.ra_v1 = f.dec_v1 = np.nan
    sets = L.find_sets(files)
    assert len(sets) == 1 and sets[0].label == '0102406034001002001_f106'


def test_inventory_round_trip(tmp_path):
    infos = _pass34()
    sets = L.find_sets(infos)
    L.write_inventory(str(tmp_path), infos, sets)
    back = L.read_inventory(str(tmp_path / 'lolo_files.csv'))
    order = sorted(infos, key=lambda x: (x.visit_id, x.exposure, x.sca))
    assert np.allclose([f.ra_v1 for f in back], [f.ra_v1 for f in order])
    assert [s.label for s in L.find_sets(back)] == [s.label for s in sets]
