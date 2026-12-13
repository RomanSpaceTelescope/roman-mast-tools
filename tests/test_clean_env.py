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


def test_nea_without_telemetry_does_not_fail_the_exposure(monkeypatch):
    """No FAC telemetry (anonymous EDB, not guiding): NEA is skipped, not fatal."""
    import pandas as pd
    import roman_nea
    import roman_phot
    empty = pd.DataFrame({f'{a}_mas': [] for a in roman_nea.NEA_AXES})
    monkeypatch.setattr(roman_nea, 'exposure_nea', lambda *a, **k: ({'n': 0}, empty))
    assert roman_phot.exposure_nea('2026-10-05T17:19:07', '2026-10-05T17:24:05') is None
    out = roman_nea.sample_arrays(empty, '2026-10-05T17:19:07')
    assert len(out['t_s']) == 0


def test_nea_warning_says_when_the_edb_did_not_answer(monkeypatch, capsys):
    """An EDB outage (HTTP 503) must not be reported as 'not guiding?'."""
    import pandas as pd
    import roman_nea
    import roman_telem

    def fail(self, mnemonics, *a, **k):
        self.last_errors = ['WFIF_FAC_EPSILON: 503 Server Error: Service Unavailable for url: x']
        return pd.DataFrame()
    monkeypatch.setattr(roman_telem.MASTEngDBQuery, 'query_multiple_mnemonics', fail)
    stats, _ = roman_nea.exposure_nea('2026-12-07T01:22:10', '2026-12-07T01:27:07')
    err = capsys.readouterr().err
    assert stats['nea_n_samples'] == 0
    assert 'did not answer' in err and '503' in err and 'not guiding' not in err
