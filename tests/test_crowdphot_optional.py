"""CrowdPhot.jl is an optional dependency (issue #247): everything imports and
runs without it, --crowdphot stops early with the install command, and the
Julia driver scripts + the pinned dependency ship as package data."""
import builtins
import json
import sys

import pytest

import roman_crowdphot as rcp
import roman_crowdphot_jl


def test_package_data_present():
    assert roman_crowdphot_jl.RUNNER.is_file()
    assert roman_crowdphot_jl.BUILD_EPSF.is_file()
    assert (roman_crowdphot_jl.HERE / 'epsf_seed.jl').is_file()
    deps = json.loads(roman_crowdphot_jl.DEPS_FILE.read_text())
    cp = deps['packages']['CrowdPhot']
    assert cp['uuid'] == 'ad925fdb-984f-459a-854d-8ffe66f81286'
    assert cp['url'] == 'https://github.com/crowdphot/CrowdPhot.jl'
    assert len(cp['rev']) == 40


@pytest.fixture
def no_juliapkg(monkeypatch):
    """As if the [crowd] extra were not installed."""
    monkeypatch.delenv('ROMAN_CROWDPHOT_PROJECT', raising=False)
    monkeypatch.delitem(sys.modules, 'juliapkg', raising=False)
    real_import = builtins.__import__

    def fake_import(name, *a, **k):
        if name == 'juliapkg' or name.startswith('juliapkg.'):
            raise ImportError('no juliapkg')
        return real_import(name, *a, **k)
    monkeypatch.setattr(builtins, '__import__', fake_import)


def test_without_juliapkg(no_juliapkg):
    assert rcp.project_dir() is None
    with pytest.raises(RuntimeError) as e:
        rcp.check_install(quiet=True)
    msg = str(e.value)
    assert 'juliapkg is not installed' in msg
    assert 'roman-mast-tools[crowd]' in msg and 'roman-crowdphot-install' in msg
    with pytest.raises(RuntimeError, match='roman-crowdphot-install'):
        rcp.julia_cmd(rcp.RUNNER, 'job')


def test_project_from_env(monkeypatch, tmp_path):
    monkeypatch.setenv('ROMAN_CROWDPHOT_PROJECT', str(tmp_path))
    assert rcp.project_dir() == tmp_path


def test_no_julia_needed_for_flags(tmp_path):
    """The quality flags are plain Python (roman-crowdphot-flag)."""
    import numpy as np
    from astropy.table import Table
    n = 200
    rng = np.random.default_rng(1)
    t = Table(dict(x=rng.uniform(0, 4000, n), y=rng.uniform(0, 4000, n),
                   flux_psf=10 ** rng.uniform(1, 4, n), flux_psf_err=np.full(n, 1.0),
                   mag_ab=rng.uniform(16, 24, n), cp_chisq=np.ones(n),
                   cp_spread_model=np.zeros(n)))
    t['snr_psf'] = t['flux_psf'] / t['flux_psf_err']
    counts = rcp.quality_flags(t)
    assert sum(counts.values()) == n
    assert 'cp_flag' in t.colnames


def test_roman_phot_crowdphot_stops_early(tmp_path):
    """roman-phot --crowdphot on, with no CrowdPhot anywhere: exits before
    any MAST access, with the install command in the message."""
    import os
    from conftest import REPO, run_tool, tool_env
    # a juliapkg that cannot be imported, first on the path, hides any installed one
    hide = tmp_path / 'nojuliapkg'
    hide.mkdir()
    (hide / 'juliapkg.py').write_text("raise ImportError('hidden for the test')\n")
    env = tool_env(tmp_path, ROMAN_CROWDPHOT_PROJECT='', ROMAN_JULIA='',
                   PYTHONPATH=os.pathsep.join([str(hide), str(REPO / 'src')]))
    p = run_tool('roman-phot', '--visit-id', '0108404003001008001', '--exposures', '4',
                 '--scas', '10', '--crowdphot', 'on', env=env, check=False, timeout=300)
    out = p.stdout + p.stderr
    assert p.returncode != 0
    assert 'roman-crowdphot-install' in out, out[-2000:]
    assert 'roman_mast' not in out      # stopped before any MAST access
