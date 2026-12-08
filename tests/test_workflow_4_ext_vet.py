"""Workflow 4: are these extended sources real? (README "Workflows").

roman-ext-vet judges every extended source from the catalogs on disk;
roman-zoo-align puts the same objects on one grid in every exposure from
the stamps roman-phot --zoo-stamps-fits saved. (roman-zoo-force re-streams
from MAST and is not covered offline.)
"""
import pandas as pd

from conftest import run_tool


def test_ext_vet_verdicts(phot_root, env):
    prog = phot_root / '00999'
    p = run_tool('roman-ext-vet', prog, env=env)
    out = prog / 'analysis' / 'ext_vet'
    csvs = sorted(out.glob('00999_ext_vet*.csv'))
    assert csvs, p.stderr
    main = next(c for c in csvs if c.name == '00999_ext_vet.csv')
    v = pd.read_csv(main)
    assert len(v) > 0 and 'verdict' in v
    # The two F158 exposures are dithered, so detector-fixed features can be
    # told from the sky (no "no exposure sees ... on different pixels").
    assert 'different pixels' not in p.stderr
    # The synthetic galaxies are on the sky: none can be a detector feature.
    assert not v['verdict'].astype(str).str.contains('detector').any()


def test_zoo_align(phot_root, env, tmp_path):
    p = run_tool('roman-zoo-align', '--program', 999, '--nexus-dir', phot_root,
                 '--n-objects', 6, env=env, check=False)
    assert p.returncode == 0, p.stderr[-3000:]
    assert list((phot_root / '00999').rglob('*align*')), p.stderr[-2000:]
