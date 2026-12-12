"""Where the MAST L4 parquets go in a roman-phot exposure folder (issue #242).

roman-phot and `roman-l4 merge` put them in <exp>/l4/ (they went to
<exp>/l2/ before). Older <exp>/l2/ folders are still read. No MAST: every
file is already on disk, so nothing is downloaded.
"""
import types

import pytest

pytest.importorskip('pyarrow')

import roman_l4                      # noqa: E402
import roman_phot                    # noqa: E402

VISIT = '0104303001001001001'
EXP = types.SimpleNamespace(visit_id=VISIT, exposure=2, optical_element='F062')


def _name(sca):
    return roman_l4.l4_filename(VISIT, 2, sca, 'F062')


def _exp_dir(tmp_path):
    d = tmp_path / '01043' / 'exposures' / f'{VISIT}_0002_f062'
    d.mkdir(parents=True)
    return d


def test_exposure_l4_dirs(tmp_path):
    dest, old = roman_l4.exposure_l4_dirs(str(tmp_path))
    assert dest == str(tmp_path / 'l4')
    assert old == [str(tmp_path / 'l2')]


def test_roman_phot_copies_from_program_cache_into_l4(tmp_path):
    exp_dir = _exp_dir(tmp_path)
    cache = tmp_path / '01043' / 'l2'
    cache.mkdir()
    for sca in (1, 10):
        (cache / _name(sca)).write_bytes(b'parquet %d' % sca)
    paths = roman_phot.exposure_l4(EXP, [1, 10], str(exp_dir),
                                   program_dir=str(tmp_path / '01043'), quiet=True)
    assert paths == {s: str(exp_dir / 'l4' / _name(s)) for s in (1, 10)}
    assert (exp_dir / 'l4' / _name(10)).read_bytes() == b'parquet 10'
    assert not (exp_dir / 'l2').exists()


def test_roman_phot_reads_old_exposure_l2(tmp_path):
    """An exposure folder made before #242 (catalogs in <exp>/l2/), run again."""
    exp_dir = _exp_dir(tmp_path)
    (exp_dir / 'l2').mkdir()
    (exp_dir / 'l2' / _name(3)).write_bytes(b'old')
    paths = roman_phot.exposure_l4(EXP, [3], str(exp_dir), quiet=True)
    assert paths == {3: str(exp_dir / 'l4' / _name(3))}
    assert (exp_dir / 'l4' / _name(3)).read_bytes() == b'old'
    assert (exp_dir / 'l2' / _name(3)).exists()          # left as it was


def test_l4_folder_wins_over_old_l2(tmp_path):
    exp_dir = _exp_dir(tmp_path)
    for sub, data in (('l4', b'new'), ('l2', b'old')):
        (exp_dir / sub).mkdir()
        (exp_dir / sub / _name(5)).write_bytes(data)
    paths = roman_phot.exposure_l4(EXP, [5], str(exp_dir), quiet=True)
    assert open(paths[5], 'rb').read() == b'new'
