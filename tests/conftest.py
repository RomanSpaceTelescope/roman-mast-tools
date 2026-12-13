"""Shared fixtures for the workflow tests (tests/test_workflow_*.py).

Every workflow test runs offline: the L2 inputs are synthetic `_cal.asdf`
files from tests/synthetic.py, read through `--l2-dir`, and anything that
would call MAST or the Engineering DB is replaced by a stand-in. The tools
are run as a user runs them, as console commands (`roman-phot ...`), in a
subprocess with a clean environment: no MAST token, outputs and logs under
pytest's temporary folder.

The slow fixtures (roman-phot over a few synthetic exposures) are built once
per test session and shared.

Tests marked `network` use real public data instead: MAST searches and
metadata, the Engineering DB, JPL Horizons (no token needed), with small
results cached in $ROMAN_TEST_CACHE (default ~/.cache/roman-mast-tools-tests).
They are skipped with `--offline`, with ROMAN_TESTS_OFFLINE=1, or when MAST
can't be reached; `-m network` runs only them.
"""
from __future__ import annotations

import os
import subprocess
import sys
import tomllib
from pathlib import Path

import pytest

OFFLINE_ENV = 'ROMAN_TESTS_OFFLINE'


def pytest_addoption(parser):
    parser.addoption('--offline', action='store_true',
                     help='skip the tests marked network (real MAST / EDB / JPL data)')


def pytest_configure(config):
    config.addinivalue_line(
        'markers', 'network: uses real public data from MAST, the Engineering DB or JPL '
                   'Horizons (no token); skipped with --offline, ROMAN_TESTS_OFFLINE=1 or '
                   'when MAST is unreachable')


def _mast_reachable(timeout=5.0) -> bool:
    import socket
    try:
        socket.create_connection(('mast.stsci.edu', 443), timeout=timeout).close()
        return True
    except OSError:
        return False


def pytest_collection_modifyitems(config, items):
    net = [it for it in items if 'network' in it.keywords]
    if not net:
        return
    if config.getoption('--offline') or os.environ.get(OFFLINE_ENV, '') not in ('', '0'):
        why = 'offline run (--offline / ROMAN_TESTS_OFFLINE)'
    elif not _mast_reachable():
        why = 'mast.stsci.edu unreachable'
    else:
        return
    for it in net:
        it.add_marker(pytest.mark.skip(reason=why))


@pytest.fixture(scope='session')
def real_cache() -> Path:
    """Folder for small real-data downloads shared between test runs."""
    d = Path(os.environ.get('ROMAN_TEST_CACHE')
             or Path.home() / '.cache' / 'roman-mast-tools-tests')
    d.mkdir(parents=True, exist_ok=True)
    return d


REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))      # synthetic.py

import synthetic  # noqa: E402

with open(REPO / 'pyproject.toml', 'rb') as _f:
    SCRIPTS = tomllib.load(_f)['project']['scripts']

# Visits used by most workflow tests (program 999 is not a real program).
VISIT_F158 = '0099901001001001001'      # 2 dithered exposures, F158
VISIT_F062 = '0099901001001002001'      # 1 exposure, F062, next day
SCAS = (1, 2)


def tool_env(tmp: Path, **extra) -> dict:
    """Environment for one tool run: no MAST token, logs and outputs in tmp."""
    env = {k: v for k, v in os.environ.items()
           if k not in ('MAST_API_TOKEN', 'ROMAN_PHOT_OUTPUT_ROOT')}
    env.update({
        'MAST_TOKEN_FILE': str(tmp / 'no_token'),     # never the real ~/.mast_token
        'ROMAN_CMDLOG_DIR': str(tmp / 'cmdlog'),
        'ROMAN_ZOO_STORE': str(tmp / 'zoo'),          # never the user's zoo model
        'MPLBACKEND': 'Agg',
        'ROMAN_SUN_SOURCE': 'astropy',                # pitch/roll offline (no JPL query)
        'PYTHONPATH': os.pathsep.join([str(REPO / 'src')] + [
            p for p in os.environ.get('PYTHONPATH', '').split(os.pathsep) if p]),
    })
    env.update({k: str(v) for k, v in extra.items()})
    return env


def run_tool(name: str, *args, env: dict, cwd=None, check=True, timeout=900):
    """Run console script `name` (from pyproject) with `args`; return the
    CompletedProcess (stdout and stderr captured as text)."""
    module, func = SCRIPTS[name].split(':')
    code = f'import sys, {module}; sys.exit({module}.{func}())'
    cmd = [sys.executable, '-c', code, *map(str, args)]
    p = subprocess.run(cmd, env=env, cwd=cwd, capture_output=True, text=True,
                       timeout=timeout)
    if check and p.returncode != 0:
        raise AssertionError(f'{name} {" ".join(map(str, args))} exited '
                             f'{p.returncode}\n--- stdout\n{p.stdout[-4000:]}'
                             f'\n--- stderr\n{p.stderr[-6000:]}')
    return p


@pytest.fixture(scope='session')
def work(tmp_path_factory) -> Path:
    return tmp_path_factory.mktemp('work')


@pytest.fixture(scope='session')
def l2_dir(work) -> Path:
    """Synthetic L2: two dithered F158 exposures and one F062 exposure, 2 SCAs."""
    d = work / 'l2'
    synthetic.make_visit(d, visit_id=VISIT_F158, exposures=(1, 2), scas=SCAS,
                         filters=('F158',), dithers={2: (3.0, 2.0)})
    synthetic.make_visit(d, visit_id=VISIT_F062, exposures=(1,), scas=SCAS,
                         filters=('F062',), start='2026-10-02T00:00:00')
    return d


@pytest.fixture(scope='session')
def phot_root(work, l2_dir) -> Path:
    """roman-phot outputs for every exposure in l2_dir (shared, ~30 s)."""
    root = work / 'phot'
    env = tool_env(work, ROMAN_PHOT_OUTPUT_ROOT=root)
    run_tool('roman-phot', '--l2-dir', l2_dir, '--program', 999, '--scas', '1,2',
             '--workers', 1, '--no-rbt', '--no-nea', '--zoo-stamps-fits', '--quiet',
             env=env, cwd=work)
    return root


@pytest.fixture
def env(tmp_path) -> dict:
    return tool_env(tmp_path, ROMAN_PHOT_OUTPUT_ROOT=tmp_path / 'phot')
