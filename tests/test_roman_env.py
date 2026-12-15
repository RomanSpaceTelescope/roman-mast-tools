"""Project folders under ~ after the rename from roman-mast-tools (issue #250)."""
import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))

import roman_env  # noqa: E402

CASES = [(roman_env.state_dir, '.roman-wfi-tools', '.roman-mast-tools'),
         (roman_env.cache_dir, '.cache/roman-wfi-tools', '.cache/roman-mast-tools')]


@pytest.mark.parametrize('func, new, old', CASES)
def test_new_name_unless_only_the_old_folder_exists(func, new, old, tmp_path, monkeypatch):
    monkeypatch.setenv('HOME', str(tmp_path))
    new, old = tmp_path / new, tmp_path / old
    assert func() == str(new)            # fresh machine
    old.mkdir(parents=True)
    assert func() == str(old)            # used before the rename: nothing lost
    new.mkdir(parents=True)
    assert func() == str(new)            # moved (or both): the new one


def test_tools_use_the_project_folders(tmp_path, monkeypatch):
    monkeypatch.setenv('HOME', str(tmp_path))
    for v in ('ROMAN_CMDLOG_DIR', 'ROMAN_RBT_CACHE', 'ROMAN_APCORR_CACHE_DIR'):
        monkeypatch.delenv(v, raising=False)
    import roman_cmdlog
    import roman_photometry
    import roman_rbt
    key = ('F158', 'WFI01', 3.0, 3, (4088, 4088), 4, 101)
    assert roman_cmdlog.log_dir() == str(tmp_path / '.roman-wfi-tools')
    cache = str(tmp_path / '.cache' / 'roman-wfi-tools') + os.sep
    assert roman_rbt.cache_dir().startswith(cache)
    assert roman_photometry._apcorr_disk_cache_path(key).startswith(cache)
