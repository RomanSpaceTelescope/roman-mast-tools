"""roman_token: where every tool finds the MAST token, and roman-mast's
--save-token / --check-token without a token. No network."""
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
    with pytest.raises(RuntimeError, match='--save-token'):
        T.require_token()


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


def test_check_token_without_token_explains(tmp_path):
    env = {k: v for k, v in os.environ.items() if k != 'MAST_API_TOKEN'}
    env['MAST_TOKEN_FILE'] = str(tmp_path / 'tok')
    p = subprocess.run([sys.executable, '-c', 'import roman_mast; roman_mast.main()',
                        '--check-token'], env=env, cwd=tmp_path,
                       capture_output=True, text=True, timeout=120)
    assert p.returncode != 0
    assert 'roman-mast --save-token' in p.stdout + p.stderr
