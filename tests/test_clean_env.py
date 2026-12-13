"""The tools work without any site setup script (no ~/env.sh): CRDS gets
Roman defaults, and roman-phot without usable STPSF data stops at start with
a message instead of writing magnitudes without an aperture correction."""
import os
import subprocess
import sys
from pathlib import Path

SRC = Path(__file__).resolve().parents[1] / 'src'


def _clean_env(**extra):
    env = {'PATH': os.environ.get('PATH', '/usr/bin:/bin'),
           'HOME': os.environ.get('HOME', '/tmp'), 'PYTHONPATH': str(SRC),
           'MPLBACKEND': 'Agg'}
    env.update(extra)
    return env


def test_crds_defaults_in_clean_env(tmp_path):
    code = 'import os, roman_photometry; print(os.environ["CRDS_SERVER_URL"])'
    p = subprocess.run([sys.executable, '-c', code], env=_clean_env(HOME=str(tmp_path)),
                       capture_output=True, text=True, timeout=300)
    assert p.returncode == 0, p.stderr
    assert p.stdout.strip() == 'https://roman-crds.stsci.edu'


def test_user_crds_setting_is_kept(tmp_path):
    code = 'import os, roman_env; roman_env.apply_defaults(); print(os.environ["CRDS_SERVER_URL"])'
    p = subprocess.run([sys.executable, '-c', code],
                       env=_clean_env(CRDS_SERVER_URL='https://example.org'),
                       capture_output=True, text=True, timeout=120)
    assert p.stdout.strip() == 'https://example.org'


def test_roman_phot_stops_without_stpsf_data(tmp_path):
    code = 'import roman_phot; roman_phot.main()'
    p = subprocess.run([sys.executable, '-c', code, '--program', '999', '--l2-dir', str(tmp_path)],
                       env=_clean_env(STPSF_PATH=str(tmp_path / 'no_stpsf_data'), HOME=str(tmp_path)),
                       capture_output=True, text=True, timeout=300)
    assert p.returncode != 0
    assert 'needs STPSF' in p.stderr and '--no-stpsf' in p.stderr
