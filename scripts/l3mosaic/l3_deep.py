"""Deep mosaic of one program from MAST L3 visit coadds (local *_coadd.asdf), in parallel.

An L3 tile = one visit, one filter, one skycell (5000x5000 px at 0.055"/px, sky kept,
`weight` = inverse variance). A deep mosaic = for every skycell, the weighted mean over
all visits; then the skycells pasted on one projection-cell grid.

  index  L3DIR OUT [--filters F158,...] [--bin 2]   -> OUT/index.json (task list)
  tile   OUT --task-id I --n-tasks N                -> OUT/<F>/sums/<skycell>.npz (array task)
  merge  OUT --filter F                             -> OUT/<F>/l3deep_<F>_bin<b>.fits

Per tile we accumulate on the cell grid binned by b:
  Sw   = sum w,  Swd = sum w*d,  Sws = sum w*(d - sky_tile),  nvis = visits
sky_tile = sigma-clipped median of that visit's tile, so 'tilesky' removes visit-to-visit
sky (zodi) changes, 'keep' leaves the sky as MAST calibrated it.
"""
import argparse, glob, json, os, re, sys, time
import numpy as np

sys.path.insert(0, '/home/mrizzo/roman-mast-tools')
NAME = re.compile(r'r(\d{5})_p_v(\d+)_(\d{3}[pm]\d{2})x(\d+)y(\d+)_(f\d{3})_coadd\.asdf$')


def log(*a):
    print(time.strftime('%H:%M:%S'), *a, flush=True)


def cmd_index(a):
    rows = {}
    for f in sorted(glob.glob(os.path.join(a.l3dir, '*_coadd.asdf'))):
        m = NAME.search(os.path.basename(f))
        if not m:
            continue
        filt = m.group(6).upper()
        if a.filters and filt not in a.filters.split(','):
            continue
        sky = f'{m.group(3)}x{m.group(4)}y{m.group(5)}'
        rows.setdefault((filt, sky), []).append(f)
    tasks = [dict(filter=k[0], skycell=k[1], files=v) for k, v in sorted(rows.items())]
    os.makedirs(a.out, exist_ok=True)
    json.dump(dict(bin=a.bin, tasks=tasks), open(f'{a.out}/index.json', 'w'))
    per = {}
    for t in tasks:
        p = per.setdefault(t['filter'], [0, 0]); p[0] += 1; p[1] += len(t['files'])
    for k, (n, nf) in sorted(per.items()):
        log(f'{k}: {n} skycells, {nf} tiles')
    log(f'{len(tasks)} skycell tasks -> {a.out}/index.json')


def _open(f):
    import roman_datamodels as rdm
    return rdm.open(f, lazy_tree=True) if 'lazy_tree' in rdm.open.__code__.co_varnames else rdm.open(f)


def _binsum(arr, origin, b):
    """Block SUM of `arr` on the cell grid binned by b (aligned to the cell grid)."""
    ox, oy = origin
    j0x, j0y = ox // b, oy // b
    px, py = ox - j0x * b, oy - j0y * b
    ny, nx = arr.shape
    h, w = -(-(ny + py) // b) * b, -(-(nx + px) // b) * b
    buf = np.zeros((h, w), np.float64)
    buf[py:py + ny, px:px + nx] = arr
    return buf.reshape(h // b, b, w // b, b).sum(axis=(1, 3)), (j0x, j0y)


def cmd_tile(a):
    from roman_fits import _coadd_grid
    from astropy.stats import sigma_clipped_stats
    idx = json.load(open(f'{a.out}/index.json'))
    b, tasks = idx['bin'], idx['tasks']
    mine = tasks[a.task_id::a.n_tasks]
    log(f'task {a.task_id}/{a.n_tasks}: {len(mine)} skycells')
    for t in mine:
        out = f"{a.out}/{t['filter']}/sums/{t['skycell']}.npz"
        if os.path.exists(out):
            continue
        os.makedirs(os.path.dirname(out), exist_ok=True)
        acc, grid, j0, skies, nvis = None, None, None, [], None
        t0 = time.time()
        for f in t['files']:
            with _open(f) as dm:
                g = _coadd_grid(dm)
                if g is None:
                    log(f'  {os.path.basename(f)}: no TAN grid, skipped'); continue
                d = np.asarray(dm.data, np.float32)
                w = np.asarray(dm.weight, np.float32)
            ok = np.isfinite(d) & np.isfinite(w) & (w > 0)
            if ok.sum() < 1e4:
                continue
            _, sky, _ = sigma_clipped_stats(d[ok][::17], sigma=3, maxiters=5)
            w = np.where(ok, w, 0); d = np.where(ok, d, 0)
            Sw, jj = _binsum(w, g['origin'], b)
            Swd, _ = _binsum(w * d, g['origin'], b)
            Sws = Swd - Sw * sky
            nv, _ = _binsum(ok.astype(np.float32), g['origin'], b)
            if acc is None:
                acc, grid, j0 = [Sw, Swd, Sws], g, jj
                nvis = (nv > 0).astype(np.int16)
            else:
                if g['cell'] != grid['cell'] or jj != j0 or Sw.shape != acc[0].shape:
                    log(f'  {os.path.basename(f)}: different grid, skipped'); continue
                acc[0] += Sw; acc[1] += Swd; acc[2] += Sws; nvis += (nv > 0)
            skies.append(float(sky))
        if acc is None:
            continue
        crval, cdelt, pc, lonpole = grid['params']
        np.savez(out, Sw=acc[0].astype(np.float32), Swd=acc[1].astype(np.float32),
                 Sws=acc[2].astype(np.float32), nvis=nvis, j0=np.array(j0),
                 crval=crval, cdelt=cdelt, pc=pc, lonpole=lonpole, skies=np.array(skies))
        log(f"  {t['filter']} {t['skycell']}: {len(skies)} visits, sky "
            f"{np.median(skies):.4f} (spread {np.ptp(skies):.4f}) MJy/sr, {time.time() - t0:.0f} s")


def cmd_merge(a):
    from roman_fits import _grid_wcs
    from astropy.io import fits
    idx = json.load(open(f'{a.out}/index.json'))
    b = idx['bin']
    fs = sorted(glob.glob(f'{a.out}/{a.filter}/sums/*.npz'))
    log(f'{a.filter}: {len(fs)} skycells')
    hdr = []
    for f in fs:
        z = np.load(f)
        cell = (tuple(np.round(z['crval'], 9)), tuple(np.round(z['pc'], 9)))
        hdr.append((f, cell, tuple(z['j0']), z['Sw'].shape))
    from collections import Counter
    main = Counter(h[1] for h in hdr).most_common(1)[0][0]
    zmain = np.load(next(h[0] for h in hdr if h[1] == main))
    params = (tuple(zmain['crval']), tuple(zmain['cdelt']), tuple(zmain['pc']), float(zmain['lonpole']))
    # canvas: the main cell's skycells (+ margin for reprojected others)
    mains = [h for h in hdr if h[1] == main]
    X0 = min(h[2][0] for h in mains); Y0 = min(h[2][1] for h in mains)
    X1 = max(h[2][0] + h[3][1] for h in mains); Y1 = max(h[2][1] + h[3][0] for h in mains)
    # extend the canvas over the skycells of other projection cells (their
    # footprints on the main grid), so nothing is clipped
    w_abs = _grid_wcs(params, b, 0, 0)          # pixel = absolute binned index
    for f, cell, (jx, jy), shp in hdr:
        if cell == main:
            continue
        z = np.load(f)
        own = _grid_wcs((tuple(z['crval']), tuple(z['cdelt']), tuple(z['pc']), float(z['lonpole'])),
                        b, jx, jy)
        fp = own.calc_footprint(axes=(shp[1], shp[0]))
        px, py = w_abs.all_world2pix(fp[:, 0], fp[:, 1], 0)
        X0 = min(X0, int(px.min()) - 2); X1 = max(X1, int(px.max()) + 3)
        Y0 = min(Y0, int(py.min()) - 2); Y1 = max(Y1, int(py.max()) + 3)
    W, H = X1 - X0, Y1 - Y0
    log(f'canvas {W} x {H} px at bin {b} ({W * H / 1e9:.2f} Gpx)')
    wcs = _grid_wcs(params, b, X0, Y0)
    os.makedirs(f'{a.out}/{a.filter}/_mm', exist_ok=True)
    mm = {k: np.lib.format.open_memmap(f'{a.out}/{a.filter}/_mm/{k}.npy', 'w+', np.float32, (H, W))
          for k in ('Sw', 'Swd', 'Sws', 'nvis')}
    n_re = 0
    for f, cell, (jx, jy), shp in hdr:
        z = np.load(f)
        if cell == main:
            x, y = jx - X0, jy - Y0
            sl = (slice(y, y + shp[0]), slice(x, x + shp[1]))
            for k in ('Sw', 'Swd', 'Sws'):
                mm[k][sl] += z[k]
            mm['nvis'][sl] = np.maximum(mm['nvis'][sl], z['nvis'])
        else:
            # another projection cell: reproject its mean images onto the main grid
            from reproject import reproject_interp
            own = _grid_wcs((tuple(z['crval']), tuple(z['cdelt']), tuple(z['pc']), float(z['lonpole'])),
                            b, jx, jy)
            with np.errstate(invalid='ignore', divide='ignore'):
                keep = z['Swd'] / z['Sw']; tsky = z['Sws'] / z['Sw']
            fp = own.calc_footprint(axes=(shp[1], shp[0]))
            px, py = wcs.all_world2pix(fp[:, 0], fp[:, 1], 0)
            x0, x1 = int(max(0, px.min() - 2)), int(min(W, px.max() + 3))
            y0, y1 = int(max(0, py.min() - 2)), int(min(H, py.max() + 3))
            if x1 <= x0 or y1 <= y0:
                continue
            sub = wcs[y0:y1, x0:x1]
            outs = [reproject_interp((v.astype(np.float32), own), sub, shape_out=(y1 - y0, x1 - x0),
                                     return_footprint=False) for v in (z['Sw'], keep, tsky)]
            sw = np.nan_to_num(outs[0])
            sl = (slice(y0, y1), slice(x0, x1))
            mm['Sw'][sl] += sw
            mm['Swd'][sl] += sw * np.nan_to_num(outs[1])
            mm['Sws'][sl] += sw * np.nan_to_num(outs[2])
            n_re += 1
    log(f'pasted {len(hdr)} skycells ({n_re} reprojected from other projection cells)')
    skies = np.concatenate([np.load(f)['skies'] for f in fs])
    sky0 = float(np.median(skies))
    h = wcs.to_header()
    h['BUNIT'] = 'MJy/sr'; h['FILTER'] = a.filter; h['BINNING'] = b
    h['SKY0'] = (sky0, 'median visit sky added back to tilesky')
    h['NSKYCEL'] = len(fs)
    base = f'{a.out}/{a.filter}/l3deep_{a.filter}_bin{b}'
    rows = 2048
    for kind in ('keep', 'tilesky'):
        img = np.lib.format.open_memmap(f'{a.out}/{a.filter}/_mm/img_{kind}.npy', 'w+', np.float32, (H, W))
        for r in range(0, H, rows):
            sw = np.asarray(mm['Sw'][r:r + rows])
            num = np.asarray(mm['Swd' if kind == 'keep' else 'Sws'][r:r + rows])
            with np.errstate(invalid='ignore', divide='ignore'):
                v = np.where(sw > 0, num / sw, np.nan)
            img[r:r + rows] = v + (sky0 if kind == 'tilesky' else 0)
        h['SKYMODE'] = kind
        fits.writeto(f'{base}_{kind}.fits', img, h, overwrite=True)
        del img
        log(f'wrote {base}_{kind}.fits')
    fits.writeto(f'{base}_weight.fits', np.asarray(mm['Sw']), h, overwrite=True)
    fits.writeto(f'{base}_nvis.fits', np.asarray(mm['nvis']).astype(np.int16), h, overwrite=True)
    import shutil; shutil.rmtree(f'{a.out}/{a.filter}/_mm', ignore_errors=True)
    log('done')


p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
sp = p.add_subparsers(dest='cmd', required=True)
q = sp.add_parser('index'); q.add_argument('l3dir'); q.add_argument('out')
q.add_argument('--filters'); q.add_argument('--bin', type=int, default=2)
q = sp.add_parser('tile'); q.add_argument('out')
q.add_argument('--task-id', type=int, default=int(os.environ.get('SLURM_ARRAY_TASK_ID', 0)))
q.add_argument('--n-tasks', type=int, default=1)
q = sp.add_parser('merge'); q.add_argument('out'); q.add_argument('--filter', required=True)
a = p.parse_args()
dict(index=cmd_index, tile=cmd_tile, merge=cmd_merge)[a.cmd](a)
