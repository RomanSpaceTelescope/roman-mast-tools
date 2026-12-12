"""roman_token: where every tool finds the MAST token (optional), and
roman-mast's --save-token / --check-token without a token. No network."""
import os
import stat
import subprocess
import sys

import pytest

import roman_token as T


@pytest.fixture(autouse=True)
def clean(monkeypatch, tmp_path):
    monkeypatch.delenv('MAST_API_TOKEN', raising=False)
    monkeypatch.setenv('MAST_TOKEN_FILE', str(tmp_path / 'tok'))
    monkeypatch.chdir(tmp_path)


def test_no_token(tmp_path):
    assert T.get_token() is None and T.token_source() is None
    assert T.auth_headers() == {}
    with pytest.raises(RuntimeError, match='--save-token'):
        T.require_token()


def test_auth_headers(monkeypatch):
    monkeypatch.setenv('MAST_API_TOKEN', 'env')
    assert T.auth_headers() == {'Authorization': 'token env'}
    assert T.auth_headers('cli') == {'Authorization': 'token cli'}


class _FakeMissions:
    """Stands in for astroquery's MastMissions: records login calls."""
    calls = []
    refuse = False

    def __init__(self, mission):
        self._service_api_connection = None

    def login(self, token=None):
        if self.refuse:
            raise RuntimeError('refused')
        self.calls.append({'token': token})


def test_connect_without_token_is_anonymous(monkeypatch):
    """connect() needs no token: no login call, a usable session."""
    import roman_mast
    monkeypatch.setattr(roman_mast, 'MastMissions', _FakeMissions)
    calls = _FakeMissions.calls = []
    _FakeMissions.refuse = False
    m = roman_mast.connect()
    assert calls == [] and m is not None
    monkeypatch.setenv('MAST_API_TOKEN', 'env')
    roman_mast.connect()
    assert calls == [{'token': 'env'}]


def test_connect_bad_token_falls_back(monkeypatch):
    import roman_mast
    monkeypatch.setattr(roman_mast, 'MastMissions', _FakeMissions)
    monkeypatch.setattr(_FakeMissions, 'refuse', True)
    monkeypatch.setenv('MAST_API_TOKEN', 'bad')
    assert roman_mast.connect() is not None          # warns, goes on anonymously
    with pytest.raises(RuntimeError, match='refused'):
        roman_mast.connect(strict=True)


def test_order(monkeypatch, tmp_path):
    (tmp_path / T.LEGACY_TOKEN_FILE).write_text('legacy\n')
    assert T.get_token() == 'legacy'
    (tmp_path / 'tok').write_text('  file \n')
    assert T.get_token() == 'file' and T.token_source() == str(tmp_path / 'tok')
    monkeypatch.setenv('MAST_API_TOKEN', 'env')
    assert T.get_token() == 'env' and T.token_source() == '$MAST_API_TOKEN'
    assert T.get_token(' cli ') == 'cli' and T.token_source('cli') == 'the command line'


def test_save_token_is_private(tmp_path):
    p = T.save_token(' abc \n')
    assert p == str(tmp_path / 'tok')
    assert open(p).read() == 'abc\n'
    assert stat.S_IMODE(os.stat(p).st_mode) == 0o600
    with pytest.raises(ValueError):
        T.save_token('  ')


def test_check_token_without_token_says_optional(tmp_path):
    env = {k: v for k, v in os.environ.items() if k != 'MAST_API_TOKEN'}
    env['MAST_TOKEN_FILE'] = str(tmp_path / 'tok')
    p = subprocess.run([sys.executable, '-c', 'import roman_mast; roman_mast.main()',
                        '--check-token'], env=env, cwd=tmp_path,
                       capture_output=True, text=True, timeout=120)
    assert p.returncode == 0
    out = p.stdout + p.stderr
    assert 'roman-mast --save-token' in out and 'without one' in out
