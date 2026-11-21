"""roman-mosaic --l3 on synthetic skycell tiles (no MAST).

Two visit coadds, each two tiles of one projection cell that share a
50-px margin. The second tile of each visit is offset by a constant (as
MAST's tiles are: each skycell is sky-matched on its own) and the second
visit's sky is higher. The mosaic must come out without a step at the
tile edge, with NEXP counting visits, not tiles."""

import types

import numpy as np
import pytest

import roman_mosaic as rm
import roman_mosaic_l3 as l3
from roman_fits import _grid_wcs

S = 0.11 / 3600.0
PARAMS = ((150.0, 2.0), (-S, S), (1.0, 0.0, 0.0, 1.0), 180.0)
TILE = 300
ORIGINS = [(0, 0), (0, 250)]          # 50-px shared margin in y
SKY = {1: 0.10, 2: 0.15}
TILE_OFFSET = {1: 0.0, 2: 0.01}       # tile 2 of every visit reads high


def _scene(ny, nx, seed=0):
    rng = np.random.default_rng(seed)
    yy, xx = np.mgrid[0:ny, 0:nx]
    img = np.zeros((ny, nx), np.float32)
    for _ in range(40):
        x0, y0, f = rng.uniform(20, nx - 20), rng.uniform(20, ny - 20), rng.uniform(0.2, 2)
        img += f * np.exp(-((xx - x0) ** 2 + (yy - y0) ** 2) / (2 * 1.2 ** 2))
    return img


SCENE = _scene(ORIGINS[-1][1] + TILE, TILE)


def _tile(visit, k, noise=1e-3):
    ox, oy = ORIGINS[k - 1]
    rng = np.random.default_rng(10 * visit + k)
    data = (SCENE[oy:oy + TILE, ox:ox + TILE] + SKY[visit] + TILE_OFFSET[k]
            + rng.normal(0, noise, (TILE, TILE))).astype(np.float32)
    var = np.full_like(data, noise ** 2)
    return dict(grid={'cell': 'c'}, data=data, var=var,
                mask=np.ones_like(data),
                wcs=l3._TanWcs(_grid_wcs(PARAMS, 1, ox, oy)), meta={})


def _visit(v):
    tiles = [types.SimpleNamespace(filenames=[f'r00001_p_v{v:014d}_c{k}x1y1_f158_coadd.asdf'],
                                   ra=150.0, dec=2.0) for k in (1, 2)]
    g = types.SimpleNamespace(program=1, visit_id=f'00001{v:014d}',
                              optical_element='F158', exposure_start_time=f'2026-01-0{v}',
                              exposure_time=100.0, tiles=tiles, ra=150.0, dec=2.0,
                              label=f'r00001_p_v{v:014d}_f158')
    return l3.L3Visit(g)


@pytest.fixture
def fake_read(monkeypatch):
    def read_tile(fn, missions, b):
        visit = int(fn.split('_v')[1][:14])
        k = int(fn.split('_c')[1][0])
        return _tile(visit, k)
    monkeypatch.setattr(l3, 'read_tile', read_tile)


def _run(tmp_path, sky):
    w = _grid_wcs(PARAMS, 1, 0, 0)
    grid = rm.MosaicGrid(w, TILE, ORIGINS[-1][1] + TILE)
    acc = rm._Accumulators(grid, str(tmp_path))
    vis = [np.lib.format.open_memmap(str(tmp_path / f'v{x}.npy'), mode='w+',
                                     dtype=np.float32, shape=(grid.ny, grid.nx))
           for x in 'ab']
    store = rm._OverlapStore(str(tmp_path)) if sky.startswith('overlap') else None
    visits = [_visit(1), _visit(2)]
    members, rows, skies = l3.accumulate_visits(
        visits, None, grid, acc, *vis, sky=sky, b=1, workers=1, store=store)
    if store is not None:
        rm.sky_overlap(store, acc, groups=[it['row']['visit_id']
                                           for it in store.items])
    sky0 = float(np.median(skies)) if (skies and sky == 'match') else 0.0
    sci, err, nexp = rm._finish(acc, slice(0, grid.ny), slice(0, grid.nx), sky0)
    return sci, nexp, rows


@pytest.mark.parametrize('sky', ['keep', 'match', 'overlap'])
def test_tiles_join_without_step(tmp_path, fake_read, sky):
    sci, nexp, rows = _run(tmp_path, sky)
    inner = (slice(5, -5), slice(5, -5))
    resid = (sci - SCENE)[inner]
    # One constant over the whole mosaic: no step at the tile edge (y=250..300).
    assert np.nanstd(resid) < 2e-3
    above = np.nanmedian((sci - SCENE)[260:290, 5:-5])
    below = np.nanmedian((sci - SCENE)[200:240, 5:-5])
    assert abs(above - below) < 5e-4
    # NEXP counts visits (2), never the duplicated margin (would be 4).
    assert nexp[inner].max() == 2 and nexp[inner].min() == 2
    offs = [r['tile_offset'] for r in rows if 'tile_offset' in r]
    assert len(offs) == 2 and all(abs(o + 0.01) < 5e-4 for o in offs)


def test_match_level_is_median_of_visits(tmp_path, fake_read):
    sci, _, _ = _run(tmp_path, 'match')
    lvl = np.nanmedian((sci - SCENE)[5:-5, 5:-5])
    # Both visits are brought to the median of their levels (0.10, 0.15).
    assert abs(lvl - 0.125) < 2e-3


def test_bin_tile_nan_aware():
    data = np.arange(16, dtype=np.float32).reshape(4, 4)
    data[0, 0] = np.nan
    var = np.ones_like(data)
    d, v, m, j0 = l3._bin_tile(data, var, (0, 0), 2)
    assert j0 == (0, 0)
    assert d[0, 0] == pytest.approx((1 + 4 + 5) / 3)
    assert v[0, 0] == pytest.approx(3 / 9)
    assert m[0, 0] == pytest.approx(0.75) and m[1, 1] == 1.0
    # Odd origin: blocks stay on the cell grid.
    d, v, m, j0 = l3._bin_tile(np.ones((4, 4), np.float32), np.ones((4, 4)), (3, 1), 2)
    assert j0 == (1, 0) and d.shape == (3, 3)


def test_group_visits():
    a, b = _visit(1), _visit(2)
    b.ra = 150.5                       # 30' away: another field
    g = l3.group_visits([a, b], 'dither', 600)
    assert [len(vs) for _, vs in g] == [1, 1]
    assert g[0][0] == 'prog00001_filter_F158_l3field01'
    assert [len(vs) for _, vs in l3.group_visits([a, b], 'filter')] == [2]
    assert [len(vs) for _, vs in l3.group_visits([a, b], 'visit_id')] == [1, 1]
    with pytest.raises(ValueError):
        l3.group_visits([a], 'exposure')
