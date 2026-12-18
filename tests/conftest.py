"""Shared test options.

Tests marked `network` use real public data: MAST searches (anonymous, no
token), JPL Horizons, with small results cached in $ROMAN_TEST_CACHE
(default ~/.cache/roman-mast-tools-tests). They are skipped with
`--offline`, with ROMAN_TESTS_OFFLINE=1, or when MAST can't be reached;
`-m network` runs only them.
"""
from __future__ import annotations

import os
from pathlib import Path

import pytest

OFFLINE_ENV = 'ROMAN_TESTS_OFFLINE'


def pytest_addoption(parser):
    parser.addoption('--offline', action='store_true',
                     help='skip the tests marked network (real MAST / JPL data)')


def pytest_configure(config):
    config.addinivalue_line(
        'markers', 'network: uses real public data from MAST or JPL Horizons (no '
                   'token); skipped with --offline, ROMAN_TESTS_OFFLINE=1 or when '
                   'MAST is unreachable')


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


def tool_env(tmp: Path, **extra) -> dict:
    """Environment for one tool run: no MAST token, logs in tmp, the Sun from
    astropy (no JPL query), this checkout's modules first."""
    env = {k: v for k, v in os.environ.items()
           if k not in ('MAST_API_TOKEN', 'ROMAN_PHOT_OUTPUT_ROOT')}
    env.update({
        'ROMAN_CMDLOG_DIR': str(tmp / 'cmdlog'),
        'MPLBACKEND': 'Agg',
        'ROMAN_SUN_SOURCE': 'astropy',
        'PYTHONPATH': os.pathsep.join([str(REPO)] + [
            p for p in os.environ.get('PYTHONPATH', '').split(os.pathsep) if p]),
    })
    env.update({k: str(v) for k, v in extra.items()})
    return env


def run_tool(name: str, *args, env: dict, cwd=None, check=True, timeout=900):
    """Run console script `name` (from pyproject) with `args`; return the
    CompletedProcess (stdout and stderr captured as text)."""
    import subprocess
    import sys
    import tomllib
    with open(REPO / 'pyproject.toml', 'rb') as f:
        scripts = tomllib.load(f)['project']['scripts']
    module, func = scripts[name].split(':')
    code = f'import sys, {module}; sys.exit({module}.{func}())'
    p = subprocess.run([sys.executable, '-c', code, *map(str, args)], env=env, cwd=cwd,
                       capture_output=True, text=True, timeout=timeout)
    if check and p.returncode != 0:
        raise AssertionError(f'{name} {" ".join(map(str, args))} exited '
                             f'{p.returncode}\n--- stdout\n{p.stdout[-4000:]}'
                             f'\n--- stderr\n{p.stderr[-6000:]}')
    return p
