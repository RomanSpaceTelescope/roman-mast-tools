"""`roman-mosaic --l3`: sky mosaics made from MAST's L3 visit coadds.

MAST serves each imaging visit, per filter, as an L3 visit coadd: romancal's
own L2 → L3 mosaic (flux, skymatch, outlier detection, drizzle), cut into
~100 skycell tiles of 5000 x 5000 px at 0.055"/px (MJy/sr). `roman-fits
--coadd` shows one visit coadd. This module puts **several** visit coadds
(or a crop of one) on a roman-mosaic grid, through the same accumulators,
so they come out as an ordinary roman-mosaic folder: full-resolution tiles,
binned FITS, PNG, NEXP map, HiPS, `--zoom`, and everything that reads those
(`--from-tiles`, roman-zoom, roman-color, roman-hips, Pixel Clarity).

With ``--grid-from`` the L3 mosaic lands on the same pixels as a
roman-mosaic mosaic of the same L2 files, so the two compare pixel by
pixel (docs/workflows/mosaic-from-l3.md).

Per visit coadd, per skycell tile
---------------------------------

1. Tiles: the ones whose 5000-px square (from MAST's tile centre) touches
   the grid. Each streams once (data + err; ~200 MB in memory per worker).
2. Bin: when the grid pixel is >= 1.5 x the tile's (0.11"/px default vs
   0.055"), the tile is block-averaged on its own projection-cell grid
   first (b = round(scale ratio)): a mean over b x b pixels, NaN-aware, so
   the resampling that follows doesn't alias the noise. Blocks are aligned
   to the projection cell, so every tile of a cell bins the same way.
3. Resample: roman_stack's normalized bilinear resampler (`_resample`)
   with the tile's exact TAN WCS in place of an SCA's gwcs. No
   registration: romancal aligned the visit to Gaia already, and tiles of
   one visit are the same image.
4. One copy per visit: neighbouring tiles overlap by 200 px with the same
   pixels, and a visit straddling two projection cells is coadded on both.
   A per-visit map of what is already on the grid keeps the first tile's
   pixels only, so NEXP counts visits and ERR stays honest.
5. Units: MJy/sr as served, times the WFI flux-scale correction's
   **filter level** (the geometric-mean k over the SCAs; `ZpCorrection`
   mode 'level'): a coadd mixes SCAs, so the per-SCA steps (and the
   L-flat, which is per SCA too) can't be taken out.
6. Weight: one scalar per tile, 1 / median(err²) (``--weight ivar``), or 1
   (``equal``). Not per pixel: romancal's per-pixel ivm weights bias star
   fluxes (PR #132).
7. Sky (``--sky``):
   * ``match`` (default): each visit coadd's sky (the median of its tiles'
     clipped medians on the grid) is subtracted and the median over visits
     added back: one level per visit, never per tile, so tile edges inside
     a visit don't step;
   * ``keep``: as served (romancal's skymatch keeps the visit's lowest
     input level);
   * ``overlap`` / ``overlap-gain``: one offset (and gain) per visit coadd,
     fitted where visit coadds overlap (`roman_mosaic.sky_overlap` with
     ``groups`` = visit), so it needs >= 2 overlapping visits.

Not with --l3: --split-stage, --selfcal, --destripe, --clean, --feather,
--edge-trim, --flat-correction, --scas, --exposures, --l2-dir (all work on
L2 SCAs).
"""

from __future__ import annotations

import math
import os
import shutil
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from roman_mast import _log, _mean_radec
import roman_mosaic as rm
from roman_stack import _COARSE_STEP, _Input, _accumulate, _resample

L3_PIXEL_SCALE = 0.055               # arcsec / px of MAST's skycell tiles
TILE_NPIX = 5000                     # skycell tile side (px)
_TILE_HALF_DEG = 0.5 * TILE_NPIX * L3_PIXEL_SCALE / 3600.0
_BYTES_PER_PX = rm._BYTES_PER_PX + 8  # + the per-visit Σ W·A, Σ W·B maps
GROUP_BY_L3 = ('dither', 'field', 'filter', 'visit', 'none')


# ---------------------------------------------------------------------------
# One visit coadd, shaped like an Exposure for roman_mosaic's writers
# ---------------------------------------------------------------------------

class L3Visit:
    """One L3 visit coadd (a `roman_mast.CoaddGroup`) and its tiles, with the
    Exposure attributes `roman_mosaic.write_products` and the grouping use:
    the pointing is the centre of its tiles."""

    exposure = 0
    ra_v1 = dec_v1 = pa_v3 = None
    scas = ()

    def __init__(self, group, tiles=None):
        self.group = group
        self.tiles = list(group.tiles if tiles is None else tiles)
        self.program = group.program
        self.visit_id = group.visit_id
        self.optical_element = group.optical_element
        self.exposure_start_time = group.exposure_start_time
        self.exposure_time = group.exposure_time
        self.ra, self.dec = _mean_radec(self.tiles or group.tiles)
        if self.ra is None:
            self.ra, self.dec = group.ra, group.dec

    @property
    def label(self):
        return self.group.label

    @property
    def files(self):
        return [fn for t in self.tiles for fn in t.filenames
                if fn.endswith('_coadd.asdf')]


def _sep_arcsec(a, b):
    ra1, dec1, ra2, dec2 = map(math.radians, (a.ra, a.dec, b.ra, b.dec))
    c = (math.sin(dec1) * math.sin(dec2)
         + math.cos(dec1) * math.cos(dec2) * math.cos(ra1 - ra2))
    return math.degrees(math.acos(max(-1.0, min(1.0, c)))) * 3600.0


def group_visits(visits, group_by='dither', radius_arcsec=600.0):
    """[(label, [L3Visit])]: which visit coadds make one mosaic.

    'dither' / 'field' (default): same program + filter, visit centres
    within `radius_arcsec` of the group's first (as roman-mosaic's dither
    groups, on the visit centres); 'filter': all visits of a program +
    filter; 'visit': one mosaic per visit coadd; 'none': everything."""
    gb = (group_by or 'none').strip().lower()
    gb = {'visit_id': 'visit', 'program,filter': 'filter'}.get(gb, gb)
    if gb not in GROUP_BY_L3:
        raise ValueError(f"--l3 --group-by {group_by!r}: one of "
                         f"{', '.join(GROUP_BY_L3)}")
    if gb == 'none':
        return [('all_l3', list(visits))] if visits else []
    if gb == 'visit':
        return [(f'{v.label}_l3', [v]) for v in visits]
    by_filter = {}
    for v in visits:
        key = (int(v.program), str(v.optical_element or '?').upper())
        by_filter.setdefault(key, []).append(v)
    out = []
    for (prog, filt), vs in by_filter.items():
        base = f'prog{prog:05d}_filter_{filt}_l3'
        if gb == 'filter':
            out.append((base, vs))
            continue
        fields = []
        for v in vs:
            for f in fields:
                if (v.ra is not None and f[0].ra is not None
                        and _sep_arcsec(v, f[0]) <= radius_arcsec):
                    f.append(v)
                    break
            else:
                fields.append([v])
        for k, f in enumerate(fields, start=1):
            out.append((f'{base}field{k:02d}', f))
    return out


# ---------------------------------------------------------------------------
# The grid
# ---------------------------------------------------------------------------

def _tile_corners(tile, slack=1.05):
    """(ra[4], dec[4]) of a skycell tile's square from its centre (tiles are
    north-up to within a few degrees, hence the slack)."""
    h = _TILE_HALF_DEG * slack
    dx = np.array([-h, h, h, -h])
    dy = np.array([-h, -h, h, h])
    dec = tile.dec + dy
    ra = tile.ra + dx / np.cos(np.radians(np.clip(dec, -89.9, 89.9)))
    return ra % 360.0, dec


def plan_l3_grid(visits, *, pixel_scale=rm.DEFAULT_PIXEL_SCALE, near=None,
                 near_radius_arcmin=0.0, grid=None, margin_px=8):
    """North-up TAN grid over every tile of `visits` (or `grid`, e.g. from
    `--grid-from`, as is), cropped to `near`. Returns (MosaicGrid, tiles)
    where tiles = {visit_id: [CoaddTile reaching the grid]}."""
    foot, owner = {}, {}
    for v in visits:
        for t in v.tiles:
            if t.ra is None or t.dec is None:
                continue
            ra, dec = _tile_corners(t)
            k = len(foot)
            foot[k] = dict(ra=ra, dec=dec, jac=np.eye(2))
            owner[k] = (v.visit_id, t)
    if not foot:
        raise RuntimeError("no L3 tile with a known centre")
    ref = visits[0]
    g, predicted = rm.plan_grid(foot, [ref], ref, pixel_scale=pixel_scale,
                                north_up=True, margin_px=margin_px, near=near,
                                near_radius_arcmin=near_radius_arcmin,
                                grid=grid)
    boxes = predicted[(ref.visit_id, ref.exposure)]
    keep = {}
    for k, (x0, x1, y0, y1) in boxes.items():
        if x1 >= 0 and y1 >= 0 and x0 <= g.nx - 1 and y0 <= g.ny - 1:
            vid, t = owner[k]
            keep.setdefault(vid, []).append(t)
    return g, keep


def covered_px(grid, visits) -> int:
    """Grid px in the BLOCK x BLOCK blocks the visits' tiles reach."""
    B = rm.BLOCK
    occ = np.zeros((-(-grid.ny // B), -(-grid.nx // B)), bool)
    for v in visits:
        for t in v.tiles:
            ra, dec = _tile_corners(t)
            x, y = grid.to_pixel(ra, dec)
            x0, x1 = max(0, math.floor(x.min())), min(grid.nx - 1, math.ceil(x.max()))
            y0, y1 = max(0, math.floor(y.min())), min(grid.ny - 1, math.ceil(y.max()))
            if x1 >= x0 and y1 >= y0:
                occ[y0 // B:y1 // B + 1, x0 // B:x1 // B + 1] = True
    return int(occ.sum()) * B * B


# ---------------------------------------------------------------------------
# One tile → an roman_stack _Input
# ---------------------------------------------------------------------------

class _TanWcs:
    """An astropy TAN WCS called like a gwcs (what `_resample` and the
    window code use): (x, y) → (ra, dec) and `invert`, 0-based pixels."""

    def __init__(self, w):
        self.w = w

    def __call__(self, x, y, with_bounding_box=False):
        return self.w.wcs_pix2world(np.asarray(x, float), np.asarray(y, float), 0)

    def invert(self, ra, dec, with_bounding_box=False):
        return self.w.wcs_world2pix(np.asarray(ra, float),
                                    np.asarray(dec, float), 0)


def _bin_tile(data, var, origin, b):
    """Block-average data (NaN = no data) and var by `b` on the projection
    cell's grid. Returns (data_b, var_b, frac, (j0x, j0y)): mean of the
    finite pixels, Σvar/n² (independent pixels), n / b² as the mask."""
    ok = np.isfinite(data) & np.isfinite(var)
    if b == 1:
        return (np.where(ok, data, 0.0).astype(np.float32),
                np.where(ok, var, 0.0).astype(np.float32),
                ok.astype(np.float32), tuple(origin))
    ox, oy = origin
    j0x, j0y = ox // b, oy // b
    px, py = ox - j0x * b, oy - j0y * b
    ny, nx = data.shape
    h, w = -(-(ny + py) // b), -(-(nx + px) // b)

    def blocks(a):
        buf = np.zeros((h * b, w * b), np.float32)
        buf[py:py + ny, px:px + nx] = a
        return buf.reshape(h, b, w, b).sum(axis=(1, 3), dtype=np.float32)

    n = blocks(ok.astype(np.float32))
    sd = blocks(np.where(ok, data, 0.0))
    sv = blocks(np.where(ok, var, 0.0))
    with np.errstate(divide='ignore', invalid='ignore'):
        d = np.where(n > 0, sd / n, 0.0).astype(np.float32)
        v = np.where(n > 0, sv / (n * n), 0.0).astype(np.float32)
    return d, v, (n / float(b * b)).astype(np.float32), (j0x, j0y)


def read_tile(fn, missions, b):
    """Stream one `_coadd.asdf` tile and reduce it: (arrays, TAN WCS, meta)
    as a dict, or None when it can't be read or its WCS is not a skycell
    TAN grid."""
    import roman_datamodels as rdm
    from roman_fits import _coadd_grid, _coadd_tile_meta, _grid_wcs, _retry_stream

    def attempt():
        dm = rdm.open(missions.read_product(fn))
        try:
            grid = _coadd_grid(dm)
            if grid is None:
                _log(f"  {fn}: WCS is not a skycell TAN grid; skipped")
                return {'grid': None}
            meta = _coadd_tile_meta(dm)
            data = np.asarray(dm.data[...], dtype=np.float32)
            err = np.asarray(dm.err[...], dtype=np.float32)
        finally:
            dm.close()
        var = err * err
        del err
        d, v, m, j0 = _bin_tile(data, var, grid['origin'], b)
        del data, var
        return dict(grid=grid, data=d, var=v, mask=m,
                    wcs=_TanWcs(_grid_wcs(grid['params'], b, *j0)), meta=meta)
    return _retry_stream(f"L3 tile {fn}", attempt)


def _as_input(visit, k, t, weight='ivar', zp=None):
    """roman_stack `_Input` of a reduced tile (data × the zp level)."""
    kz, dmag = 1.0, 0.0
    if zp is not None:
        kz, dmag = zp.lookup(visit.optical_element, 0)
    data, var, mask = t['data'], t['var'], t['mask']
    if kz != 1.0:
        data *= np.float32(kz)
        var *= np.float32(kz * kz)
    w = 1.0
    if weight == 'ivar':
        good = (mask > 0.99) & (var > 0)
        if good.any():
            med = float(np.median(var[good][::7]))
            if med > 0:
                w = 1.0 / med
    ny, nx = data.shape
    centre = t['wcs']((nx - 1) / 2.0, (ny - 1) / 2.0)
    inp = _Input(exp=visit, sca=k, data=data, mask=mask,
                 jump=np.zeros(data.shape, np.uint8), var=var, weight=w,
                 gwcs=t['wcs'], header=None,
                 center=(float(centre[0]), float(centre[1])))
    return inp, kz, dmag


def _window(acc, inp, margin=2 * _COARSE_STEP):
    """roman_mosaic `_Window` around a tile's footprint, or None."""
    ny, nx = inp.data.shape
    ex = rm._EDGE * (nx - 1)
    ey = np.roll(rm._EDGE, 2) * (ny - 1)
    ra, dec = inp.gwcs(ex, ey)
    x, y = acc.grid.to_pixel(ra, dec)
    if (x.max() + margin < 0 or y.max() + margin < 0
            or x.min() - margin > acc.grid.nx - 1
            or y.min() - margin > acc.grid.ny - 1):
        return None

    def idx(c, lo, hi):
        i0 = max(int(np.searchsorted(c, lo, side='right')) - 2, 0)
        i1 = min(int(np.searchsorted(c, hi, side='left')) + 2, len(c))
        return i0, i1

    ix = idx(acc.cx, x.min() - margin, x.max() + margin)
    iy = idx(acc.cy, y.min() - margin, y.max() + margin)
    if ix[1] - ix[0] < 2 or iy[1] - iy[0] < 2:
        return None
    return rm._Window(acc, ix, iy)


def _iter_tiles(files, missions, b, workers):
    """(k, filename, reduced tile or None) in `files` order (so the tile
    chain of `accumulate_visits` is reproducible), with up to `workers`
    tiles streaming ahead."""
    pending = list(enumerate(files, start=1))
    with ThreadPoolExecutor(max_workers=max(1, workers)) as pool:
        queue = []
        while pending or queue:
            while pending and len(queue) < workers:
                k, fn = pending.pop(0)
                queue.append((k, fn, pool.submit(read_tile, fn, missions, b)))
            k, fn, fut = queue.pop(0)
            yield k, fn, fut.result()


# ---------------------------------------------------------------------------
# Accumulate the visits of one group
# ---------------------------------------------------------------------------

_TILE_MIN_COMMON = 2000              # common px to measure a tile offset


def accumulate_visits(visits, missions, grid, acc, vis_a, vis_b, *,
                      weight='ivar', sky='match', zp=None, b=2, workers=2,
                      store=None):
    """Put every tile of `visits` on `grid` (into `acc`). `vis_a`, `vis_b`:
    float32 memmaps of the grid, zero on entry: Σ W·A and Σ W·B of the
    current visit, for its tile offsets, one copy per visit and its sky.
    Returns (members, rows, skies) as `roman_mosaic.accumulate_group`.

    Tile offsets: MAST makes each skycell tile of a visit coadd from the L2
    files that touch it, sky-matched on their own, so neighbouring tiles
    of one visit carry the same pixels up to a constant (1084: −0.0036
    MJy/sr, zero scatter, on a shared 200-px margin). Each tile after the
    first is shifted by the median difference to the visit's tiles already
    on the grid, where they overlap."""
    members, rows, skies = [], [], []
    ref = visits[0]
    t0 = time.perf_counter()
    for i, v in enumerate(visits):
        off = rm.pointing_offset(v, ref) or (np.nan,) * 4
        files = v.files
        members.append(dict(
            index=i, visit_id=v.visit_id, exposure=0,
            filter=v.optical_element, start=str(v.exposure_start_time),
            exptime=v.exposure_time, dx_arcsec=round(off[0], 1),
            dy_arcsec=round(off[1], 1), dpa_deg=0.0, n_tiles=len(files),
            coadd=v.label, ra=v.ra, dec=v.dec))
        _log(f"[{i + 1}/{len(visits)}] {v.label}: {len(files)} tile(s) "
             f"on the grid, centre offset dx={off[0]:.0f}\" dy={off[1]:.0f}\"")
        touched, levels = [], []
        for k, fn, t in _iter_tiles(files, missions, b, workers):
            t_in = time.perf_counter()
            skycell = fn.split('_')[3] if fn.count('_') >= 4 else ''
            row = dict(visit_id=v.visit_id, exposure=0, in_sca=k,
                       skycell=skycell, file=fn, weight=np.nan, used=False,
                       registered=False, px_used=0, note='')
            if t is None or t.get('grid') is None:
                row['note'] = 'could not be read; left out'
                rows.append(row)
                continue
            inp, kz, dmag = _as_input(v, k, t, weight=weight, zp=zp)
            del t
            row.update(weight=inp.weight, zp_k=round(kz, 6),
                       zp_dmag=round(dmag, 5))
            win = _window(acc, inp)
            res = None if win is None else _resample(win, inp)
            del inp
            if res is None:
                row['note'] = 'does not reach the grid'
                rows.append(row)
                continue
            ys, xs, A, B, C = res
            # The visit's pixels already on the grid (an earlier tile's
            # 200-px margin, or the visit's other projection cell) win;
            # first, this tile is brought to their sky level.
            vb = np.asarray(vis_b[ys, xs])
            dup = vb > 0
            sel = dup & (B > 0.99)
            offset, n_common = 0.0, int(sel.sum())
            if n_common >= _TILE_MIN_COMMON:
                prev = np.asarray(vis_a[ys, xs])[sel] / vb[sel]
                diff = (A[sel] / B[sel] - prev)[::max(1, n_common // 200_000)]
                offset = -float(np.median(diff))
                A += np.float32(offset) * B
                row['tile_offset'] = round(offset, 7)
                row['tile_offset_mad'] = round(1.4826 * float(np.median(
                    np.abs(diff + offset))), 7)
                del prev, diff
            elif touched:
                row['note'] = 'no overlap with the visit\'s other tiles: own sky; '
            row['n_common'] = n_common
            del vb
            if dup.any():
                A[dup] = 0.0
                B[dup] = 0.0
                C[dup] = 0.0
            if not (B > 0).any():
                row['note'] = 'all its pixels came from an earlier tile'
                rows.append(row)
                continue
            w = row['weight']
            _accumulate(win, (ys, xs, A, B, C), w)
            acc.mark(ys, xs)
            vis_a[ys, xs] += np.float32(w) * A
            vis_b[ys, xs] += np.float32(w) * B
            touched.append((ys, xs))
            with np.errstate(divide='ignore', invalid='ignore'):
                val = np.where(B > 0.5, A / B, np.nan)[::7, ::7]
            val = val[np.isfinite(val)]
            lev = rm._clipped_median(val) if val.size > 100 else np.nan
            n_px = int((B > 0.5).sum())
            levels.append((lev, n_px))
            row.update(used=True, px_used=n_px, x0=xs.start, y0=ys.start,
                       tile_sky=round(float(lev), 6) if np.isfinite(lev) else np.nan,
                       seconds=round(time.perf_counter() - t_in, 1),
                       note=row['note'] + 'WCS only (L3, already on Gaia)')
            if store is not None:
                store.add((ys, xs, A, B, C), w, row)
            rows.append(row)
            _log(f"  tile {k:02d} {skycell}: {A.shape[1]}x{A.shape[0]} px "
                 f"on the grid, {n_px / 1e6:.2f} Mpx new, sky {lev:.5g}, "
                 f"W {w:.4g}"
                 + (f", offset {offset:+.5f} to the visit's other tiles "
                    f"({n_common} px)" if 'tile_offset' in row else ''))
            del res, A, B, C, win
        # One sky level per visit: the median of its tiles' levels, by the
        # pixels each brought.
        lv = np.array([l for l, n in levels if np.isfinite(l)])
        wt = np.array([n for l, n in levels if np.isfinite(l)], float)
        level = 0.0
        if len(lv):
            o = np.argsort(lv)
            c = np.cumsum(wt[o])
            level = float(lv[o][np.searchsorted(c, 0.5 * c[-1])])
        members[-1]['sky'] = round(level, 6)
        for r in rows:
            if r['visit_id'] == v.visit_id:
                r['sky'] = round(level, 6) if sky == 'match' else 0.0
        if touched and sky == 'match':
            skies.append(level)
        for ys, xs in touched:
            # Each pixel once: vis_b is zeroed right after.
            vb = np.asarray(vis_b[ys, xs])
            if sky == 'match' and level:
                acc.sum_wd[ys, xs] -= np.float32(level) * vb
            vis_a[ys, xs] = 0.0
            vis_b[ys, xs] = 0.0
        acc.flush()
        n_used = sum(1 for r in rows if r['visit_id'] == v.visit_id and r['used'])
        _log(f"  visit coadd {i + 1}/{len(visits)} done: {n_used} tile(s) "
             f"used, sky {level:.5g}"
             + (' (subtracted)' if sky == 'match' else '')
             + f"; {(time.perf_counter() - t0) / 60:.1f} min so far")
    return members, rows, skies


def l3_title(label, visits, grid, b, n_tiles) -> str:
    first, last = visits[0], visits[-1]
    ra, dec = grid.wcs.wcs.crval
    return rm._title(
        label, prog=first.program,
        filt=','.join(sorted({v.optical_element or '?' for v in visits})),
        n_exp=len(visits), n_point=len(visits), ra=ra, dec=dec,
        start=str(first.exposure_start_time).split('.')[0],
        end=str(last.exposure_start_time).split('.')[0],
        nx=grid.nx, ny=grid.ny,
        scale=abs(np.linalg.det(grid.wcs.pixel_scale_matrix)) ** 0.5 * 3600.0,
        b=b, what=f"mosaic of {len(visits)} L3 visit coadd(s) "
                  f"({n_tiles} skycell tiles)")


def make_l3_mosaic(visits, missions, out_dir, label, *,
                   pixel_scale=rm.DEFAULT_PIXEL_SCALE, near=None,
                   near_radius_arcmin=0.0, grid_from=None, weight='ivar',
                   sky='match', zp=None, workers=2, max_mpix=1500.0,
                   scratch_dir=None, tile=4096, bin_='auto', png=True,
                   compress=False, display=None, tiles_mode='full', zoom=None,
                   hips=None, overlap_opts=None, max_tiles=200):
    """Plan, accumulate and write one mosaic of L3 visit coadds. Returns a
    summary dict like `roman_mosaic.make_mosaic`."""
    t0 = time.perf_counter()
    os.makedirs(out_dir, exist_ok=True)
    shared = rm.read_grid(grid_from) if grid_from else None
    grid, reach = plan_l3_grid(visits, pixel_scale=pixel_scale, near=near,
                               near_radius_arcmin=near_radius_arcmin,
                               grid=shared)
    visits = [L3Visit(v.group, reach[v.visit_id]) for v in visits
              if reach.get(v.visit_id)]
    if not visits:
        raise ValueError(f"{label}: no L3 tile reaches the grid")
    n_tiles = sum(len(v.files) for v in visits)
    if n_tiles > max_tiles:
        raise ValueError(f"{label}: {n_tiles} L3 tiles reach the grid "
                         f"(--max-tiles {max_tiles}); crop with --near, "
                         f"pick --groups or raise --max-tiles")
    scale = abs(np.linalg.det(grid.wcs.pixel_scale_matrix)) ** 0.5 * 3600.0
    ratio = scale / L3_PIXEL_SCALE
    b = int(round(ratio)) if ratio >= 1.5 else 1
    cov = covered_px(grid, visits) / 1e6
    _log(f"{label}: {len(visits)} L3 visit coadd(s), {n_tiles} tile(s) → "
         f"{out_dir}")
    _log(f"grid: {grid.nx}x{grid.ny} px at {scale:.4g}\"/px"
         + (f", shared from {grid_from}" if grid_from else ', north up')
         + f"; tiles binned x{b} first ({L3_PIXEL_SCALE * b:.3g}\"/px); "
         f"they reach {cov:.0f} Mpx ({cov * _BYTES_PER_PX / 1e3:.1f} GB of "
         f"scratch at most)")
    if cov > max_mpix:
        raise ValueError(f"{label}: the tiles reach {cov:.0f} Mpx of the "
                         f"grid, above --max-mpix {max_mpix:g}; crop with "
                         f"--near or use a coarser --pixel-scale")
    overlap = sky.startswith('overlap')
    if overlap and len(visits) < 2:
        _log(f"{label}: --sky {sky} needs >= 2 overlapping visit coadds; "
             f"one here, so the sky is kept as served")
    extra = (int(cov * 1e6) * rm._OVERLAP_BYTES_PER_PX * 2) if overlap else 0
    scratch = rm._scratch_for(grid, label, scratch_dir,
                              int(cov * 1e6 * _BYTES_PER_PX / rm._BYTES_PER_PX),
                              extra)
    try:
        acc = rm._Accumulators(grid, scratch)
        vis_a, vis_b = (np.lib.format.open_memmap(
            os.path.join(scratch, f'visit_{x}.npy'), mode='w+',
            dtype=np.float32, shape=(grid.ny, grid.nx)) for x in 'ab')
        store = rm._OverlapStore(scratch) if overlap and len(visits) > 1 else None
        members, rows, skies = accumulate_visits(
            visits, missions, grid, acc, vis_a, vis_b, weight=weight, sky=sky,
            zp=zp, b=b, workers=workers, store=store)
        del vis_a, vis_b
        if store is not None:
            used = [r for r in rows if r['used']]
            rm.sky_overlap(store, acc, gain=sky == 'overlap-gain',
                           out_dir=out_dir, units='MJy/sr',
                           groups=[it['row']['visit_id'] for it in store.items],
                           anchor=(overlap_opts or {}).get('anchor'),
                           gain_prior=(overlap_opts or {}).get('gain_prior'))
            del used
        if not any(r['used'] for r in rows):
            raise RuntimeError(f"{label}: no L3 tile landed on the grid")
        sky0 = float(np.median(skies)) if (skies and sky == 'match') else 0.0
        bb = (max(1, math.ceil(max(grid.nx, grid.ny) / 8192))
              if str(bin_).lower() == 'auto' else int(bin_))
        header = {
            'MOSINP': ('L3', 'Inputs: MAST L3 visit coadd skycell tiles'),
            'NTILES': (sum(1 for r in rows if r['used']),
                       'L3 skycell tiles used'),
            'MOSL3BIN': (b, 'Tiles block-averaged by this before resampling'),
            'NCOMBINE': (len(visits), 'L3 visit coadds in the mosaic'),
            'NINPUTS': (sum(1 for r in rows if r['used']), 'L3 tiles used'),
            'MOSREF': (visits[0].label, 'First visit coadd'),
        }
        summary = rm.write_products(
            acc, visits, out_dir, label, members, rows, 'MJy/sr', sky0,
            weight=weight, register=False, sky=sky, edge_trim=0, tile=tile,
            bin_=bin_, png=png, compress=compress, display=display,
            tiles_mode=tiles_mode, zoom=zoom, hips=hips, zp=zp,
            title=l3_title(label, visits, grid, bb, header['NTILES'][0]),
            header=header)
    finally:
        shutil.rmtree(scratch, ignore_errors=True)
    el = time.perf_counter() - t0
    _log(f"{label}: done in {el / 60:.1f} min, {summary['n_inputs']} tile "
         f"row(s), {summary['n_left_out']} not used (mosaic_inputs.csv)")
    return dict(summary, minutes=el / 60)


# ---------------------------------------------------------------------------
# CLI glue (called from roman_mosaic._cli with --l3)
# ---------------------------------------------------------------------------

L2_ONLY = (('split_stage', '--split-stage'), ('selfcal', '--selfcal'),
           ('selfcal_from', '--selfcal-from'), ('destripe', '--destripe'),
           ('feather', '--feather'), ('flat_correction', '--flat-correction'),
           ('scas', '--scas'), ('exposures', '--exposures'),
           ('l2_dir', '--l2-dir'))


def check_args(args, error):
    """Refuse the L2-only options (`error` = argparse's p.error)."""
    bad = [flag for attr, flag in L2_ONLY if getattr(args, attr, None)]
    if bad:
        error(f"--l3 mosaics MAST's L3 visit coadds: {', '.join(bad)} "
              f"work on L2 SCAs only")
    if args.sky_gain_per == 'sca':
        error("--l3: --sky-gain-per sca has no meaning (one gain per visit "
              "coadd)")


def run_cli(args, p, *, display, zoom, hips, zp):
    """The --l3 branch of roman-mosaic: list, --write-grid or make the
    mosaics. Returns the process exit code."""
    from roman_fits import _phot_output_root, _select_groups, select_coadd_tiles
    from roman_mast import list_data_from_args, print_coadd_groups, print_summary

    check_args(args, p.error)
    args.kinds = 'coadd'
    args.sca_only = False
    args.product_type = None
    res = list_data_from_args(args)
    groups_l3 = res.coadd_groups
    if not groups_l3:
        print_summary(res, max_rows=args.max_rows)
        print("\nNo L3 visit coadds match — nothing to mosaic.")
        return 0
    # Coarse cut on MAST's tile centres; plan_l3_grid makes the exact one.
    sel = select_coadd_tiles(groups_l3, near=args.near,
                             radius_arcmin=args.radius + 0.5 if args.near else 0.0)
    visits = [L3Visit(g, tiles) for g, tiles in sel]
    gb = args.group_by if args.group_by else 'dither'
    try:
        groups = _select_groups(group_visits(visits, gb, args.dither_radius),
                                args.groups)
    except ValueError as e:
        p.error(str(e))

    if args.list:
        print_coadd_groups(groups_l3, max_rows=args.max_rows)
        print(f"\nroman-mosaic --l3: {len(visits)} visit coadd(s) → "
              f"{len(groups)} mosaic(s) by {gb}")
        for k, label, vs in groups:
            n_t = sum(len(v.files) for v in vs)
            print(f"  {k}. {label}: {len(vs)} visit coadd(s), {n_t} tile(s)"
                  + (' near the position' if args.near else ''))
            for v in vs:
                off = rm.pointing_offset(v, vs[0])
                print(f"     - {v.label}  {len(v.files):3d} tiles  centre "
                      f"RA {v.ra:.4f} Dec {v.dec:+.4f}  dx={off[0]:+7.0f}\" "
                      f"dy={off[1]:+7.0f}\"  {str(v.exposure_start_time)[:19]}")
        return 0

    if args.write_grid:
        everyone = [v for _k, _l, vs in groups for v in vs]
        grid, _ = plan_l3_grid(everyone, pixel_scale=args.pixel_scale,
                               near=args.near, near_radius_arcmin=args.radius)
        rm.write_grid(args.write_grid, grid, pixel_scale=args.pixel_scale,
                      north_up=True, reference=everyone[0].label,
                      groups=[f'{l}_n{len(vs):02d}' for _k, l, vs in groups])
        _log(f"grid: {grid.nx}x{grid.ny} px ({grid.npix / 1e6:.0f} Mpx) → "
             f"{args.write_grid}")
        return 0

    if not args.north_up and not args.grid_from:
        _log("--l3: grids are north up (skycells are)")
    if args.edge_trim not in (0, 7):
        _log("--l3: --edge-trim ignored (no detector edges in a coadd)")
    if zp is not None:
        _log(f"--l3 flux-scale correction: {zp.describe()}; no L-flat (a "
             f"coadd mixes SCAs)")
    workers = max(1, min(args.workers, 3))
    summaries, failed = [], []
    for _k, label, vs in groups:
        try:
            _, reach = plan_l3_grid(vs, pixel_scale=args.pixel_scale,
                                    near=args.near,
                                    near_radius_arcmin=args.radius,
                                    grid=rm.read_grid(args.grid_from)
                                    if args.grid_from else None)
        except (ValueError, RuntimeError) as e:
            _log(f"{label}: {e}")
            failed.append(label)
            continue
        vs = [v for v in vs if reach.get(v.visit_id)]
        name = f'{label}_n{len(vs):02d}'
        if not vs:
            _log(f"{name}: no L3 tile reaches the grid")
            failed.append(name)
            continue
        if args.out_dir:
            out_dir = os.path.join(args.out_dir, name)
        else:
            out_dir = os.path.join(_phot_output_root(quiet=True),
                                   f'{int(vs[0].program):05d}', 'mosaics', name)
        try:
            summaries.append(make_l3_mosaic(
                vs, res.missions, out_dir, name,
                pixel_scale=args.pixel_scale, near=args.near,
                near_radius_arcmin=args.radius, grid_from=args.grid_from,
                weight=args.weight, sky=args.sky, zp=zp, workers=workers,
                max_mpix=args.max_mpix, scratch_dir=args.scratch_dir,
                tile=args.tile_size, bin_=args.bin, png=not args.no_png,
                compress=args.compress, display=display,
                tiles_mode='none' if not args.tile_size else args.tiles,
                zoom=zoom, hips=hips, max_tiles=args.max_tiles,
                overlap_opts=dict(anchor=args.sky_anchor,
                                  gain_prior=args.sky_gain_prior)))
        except (ValueError, RuntimeError) as e:
            _log(f"{name}: {e}")
            failed.append(name)
    for s in summaries:
        cov = s['coverage']
        print(f"{s['label']}: {s['grid'][0]}x{s['grid'][1]} px, "
              f"{s['n_inputs'] - s['n_left_out']} L3 tile(s) used, covered "
              f"{cov.get('covered_px', 0) / 1e6:.0f} Mpx, ≥2 visits on "
              f"{100 * cov.get('frac_ge2', 0):.1f}%, {s['minutes']:.1f} min")
    if failed:
        _log(f"{len(failed)} of {len(groups)} mosaic(s) failed: "
             f"{', '.join(failed)}")
        return 1
    return 0
