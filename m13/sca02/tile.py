# Whole-SCA02 master list, one tile: the step-3 recipe (step3.py, M13_TAG=v5 M13_PSF=full) on a
# 512² native tile of the ×4 drizzle, padded by PAD native px. Saturated stars fitted on their wings and
# subtracted, then CrowdPhot detection. Writes tiles/tile_RR_CC.csv (all sources in the padded tile,
# `in_core` = inside the unpadded tile) and, with M13_PNG=1, check PNGs (data + residual + circles).
# Tile k = SLURM_ARRAY_TASK_ID or M13_TILE (row-major over the 8x8 grid, k = 8*row + col).
# near_saturated is set in merge.py on the merged catalog (masks reach across tiles).
import os, sys, json, time, shutil, tempfile
from pathlib import Path
REPO = Path('/home/mrizzo/roman-mast-tools')
os.chdir(REPO)
nb = json.load(open(REPO / 'notebooks/m13_timeseries_sca02.ipynb'))
code = [''.join(c['source']) for c in nb['cells'] if c['cell_type'] == 'code']
exec(code[0]); exec(code[1])                       # constants (DRZ, OS, UP, OUT, ...) + model functions
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy import ndimage

W = Path(__file__).resolve().parent
TILES = W / 'tiles'; TILES.mkdir(exist_ok=True)
T_NAT, PAD, NSCA = 512, 48, 4088                   # tile size, padding (native px), SCA size
ALPHA, FLOOR = 0.01, 0.05                          # fit-error terms (step 3)
DEBUG = os.environ.get('M13_DEBUG') == '1'
SAT_MIN = 3000.0                                   # min wing flux (native DN/s) of a saturated star
FLUX_SCALE = 1.0                                   # synthetic recovered/injected = 1.0000 (step 3)
A = np.load(OUT / 'psf_drz_full.npy').astype(np.float64)      # step-2 core + empirical outer PSF
HALF = A.shape[0] // (2 * UP)
FIT = dict(fit_type='simultaneous', fit_rad=8.0, kernel_rad=12, bkg_box_size=100, min_separation=2.0,
           detect_sigma=5.0, max_iter=4, blend_threshold=0.25, blend_threshold_initial=0.5,
           blend_passes=2, min_iter=1, few_sources=100, max_step=1.0)


def block_up(a, b, func, shape):
    """func over b x b blocks (NaN-padded to a multiple of b), returns the block grid."""
    ny, nx = -(-a.shape[0] // b), -(-a.shape[1] // b)
    p = np.full((ny * b, nx * b), np.nan); p[:a.shape[0], :a.shape[1]] = a
    blk = func(p.reshape(ny, b, nx, b).transpose(0, 2, 1, 3).reshape(ny, nx, -1))
    blk = np.where(np.isfinite(blk), blk, np.nanmedian(blk))
    return blk


def tile_box(k):
    r, c = divmod(k, 8)
    x0, y0 = c * T_NAT, r * T_NAT
    return r, c, (x0, min(x0 + T_NAT, NSCA), y0, min(y0 + T_NAT, NSCA))


def run(k, png=False):
    r_, c_, (cx0, cx1, cy0, cy1) = tile_box(k)
    name = f'tile_{r_}_{c_}'
    dst = TILES / f'{name}.csv'
    px0, px1, py0, py1 = max(cx0 - PAD, 0), min(cx1 + PAD, NSCA), max(cy0 - PAD, 0), min(cy1 + PAD, NSCA)
    X0, X1, Y0, Y1 = OS * px0, OS * px1, OS * py0, OS * py1
    t0 = time.time()
    s = np.s_[Y0:Y1, X0:X1]
    with fits.open(DRZ) as h:
        data = np.array(h[0].section[s], np.float64); err = np.array(h['ERR'].section[s], np.float64)
        nexp = np.array(h['NEXP'].section[s], float)
        bad = (np.array(h['DQ'].section[s]) > 0) | (nexp == 0) | ~np.isfinite(data) | ~np.isfinite(err) | (err <= 0)
    print(f'{name}: core native x {cx0}-{cx1} y {cy0}-{cy1}, padded {data.shape} drz, bad {bad.mean():.2e}, '
          f'median {np.nanmedian(np.where(bad, np.nan, data)):.2f}, read {time.time() - t0:.0f} s', flush=True)
    if bad.mean() > 0.99:
        Table(names=('x_nat',)).write(dst, overwrite=True); return
    # sky: 20th percentile per 128-px block, median-filtered, bilinear
    blk = block_up(np.where(bad, np.nan, data), 128, lambda v: np.nanpercentile(v, 20, axis=-1), data.shape)
    blk = ndimage.median_filter(blk, 3)
    sky = ndimage.zoom(blk, 128, order=1)[:data.shape[0], :data.shape[1]]
    err_fit = np.sqrt(err**2 + (ALPHA * np.clip(data - sky, 0, None))**2 + FLOOR**2)
    # saturated stars: NEXP well below its local value. Flux from the wings, subtracted before CrowdPhot.
    lb = block_up(np.where(nexp > 0, nexp, np.nan), 8, lambda v: np.nanmedian(v, axis=-1), data.shape)
    loc = ndimage.zoom(ndimage.median_filter(lb, 9), 8, order=1)[:data.shape[0], :data.shape[1]]
    rel = nexp / np.maximum(loc, 1)
    satmask = ndimage.binary_dilation(rel < 0.9, iterations=2) | ~np.isfinite(data)
    lab, nlab = ndimage.label((rel < 0.5) & (nexp > 0))
    sz = np.bincount(lab.ravel())[1:]
    cy, cx = np.array(ndimage.center_of_mass(np.ones_like(lab), lab, range(1, nlab + 1))).reshape(-1, 2).T
    keep = sz >= 4
    cx, cy, sz = cx[keep], cy[keep], sz[keep]
    psf_big = ImagePSF(A, oversampling=UP)
    work = np.nan_to_num(data) - sky
    HS = 60
    yyb, xxb = np.mgrid[-HS:HS + 1, -HS:HS + 1]
    sat_rows = []
    # a hole is a saturated star only if the drizzle peaks on it (not a defect / a neighbour's wing)
    # and the wing flux is high enough to saturate (sky-fixed NEXP holes without a star exist)
    dyw, dxw = np.mgrid[-24:25, -24:25]; rw = np.hypot(dxw, dyw)
    n_rej = 0
    accepted = []
    for q in np.argsort(-sz):
        x, y = cx[q], cy[q]
        i, j = int(round(y)), int(round(x))
        if i < HS or j < HS or i > data.shape[0] - HS - 1 or j > data.shape[1] - HS - 1:
            continue
        # the light must fall off away from the hole (the core itself can be NaN / depressed)
        win = data[i - 24:i + 25, j - 24:j + 25] - sky[i, j]
        a6, a16 = np.nanmedian(win[(rw >= 6) & (rw < 10)]), np.nanmedian(win[(rw >= 16) & (rw < 24)])
        if DEBUG: print('hole', round(x), round(y), sz[q], 'ring 6-10', a6, '16-24', a16)
        if not a6 > 3 * max(a16, 0.1):
            n_rej += 1; continue
        # and be centred on it: light-weighted centroid of the 6-10 px ring within 3 drz px
        ring_ = (rw >= 6) & (rw < 10) & np.isfinite(win)
        wv = np.clip(win[ring_], 0, None)
        if wv.sum() <= 0 or np.hypot((wv * dxw[ring_]).sum() / wv.sum(), (wv * dyw[ring_]).sum() / wv.sum()) > 3:
            n_rej += 1; continue
        sl = np.s_[i - HS:i + HS + 1, j - HS:j + HS + 1]
        unit = psf_big.evaluate(xxb + j, yyb + i, flux=1.0, x_0=x, y_0=y)
        rr = np.hypot(xxb + j - x, yyb + i - y)
        ring = (rr > 16) & (rr < HS)
        use = (~satmask[sl]) & ring & (unit > np.percentile(unit[ring], 75))
        if use.sum() < 50:
            continue
        f = float(np.median(work[sl][use] / unit[use]))
        ferr = float(1.4826 * np.median(np.abs(work[sl][use] / unit[use] - f)) / np.sqrt(use.sum()))
        if DEBUG: print('   wing flux_nat', f / OS**2, 'use', use.sum())
        if f / OS**2 < SAT_MIN:
            n_rej += 1; continue
        accepted.append((i, j))
        sl2 = np.s_[max(i - HALF, 0):min(i + HALF + 1, data.shape[0]), max(j - HALF, 0):min(j + HALF + 1, data.shape[1])]
        gy, gx = np.mgrid[sl2]
        work[sl2] -= psf_big.evaluate(gx, gy, flux=f, x_0=x, y_0=y)
        sat_rows.append((x, y, f, ferr))
    sat = Table(rows=sat_rows, names=('x', 'y', 'flux', 'flux_err')) if sat_rows else \
        Table(names=('x', 'y', 'flux', 'flux_err'))
    # mask only the NEXP depressions of accepted saturated stars
    lab9, _ = ndimage.label(rel < 0.9)
    keep_lab = np.unique([lab9[i, j] for i, j in accepted]) if accepted else np.array([], int)
    satmask = ndimage.binary_dilation(np.isin(lab9, keep_lab[keep_lab > 0]), iterations=2) | ~np.isfinite(data)
    print(f'{name}: {len(sat)} saturated stars fitted on their wings, {n_rej} NEXP holes rejected '
          f'({time.time() - t0:.0f} s)', flush=True)
    data_cp = work + sky
    bad = bad | satmask
    jobdir = Path(tempfile.mkdtemp(prefix=f'm13_{name}_', dir=os.environ.get('TMPDIR', '/tmp')))
    cat, run_ = rcp.run_psf_job(data_cp, err_fit, bad.astype(np.uint8), A, UP, fit=FIT, jobdir=jobdir,
                                write_residual=png)
    info = {kk: run_[kk] for kk in ('n_sources', 'n_failed', 'n_passes', 'residual_median', 'residual_mad', 't_fit')}
    print(f'{name}: CrowdPhot', info, f'{time.time() - t0:.0f} s', flush=True)
    cat = cat['x', 'y', 'flux', 'flux_err', 'significance', 'qfit', 'crowding', 'pass_number']
    cat['flux'] = np.asarray(cat['flux'], float) * FLUX_SCALE
    cat['flux_err'] = np.asarray(cat['flux_err'], float) * FLUX_SCALE
    cat['saturated'] = False
    for c in ('significance', 'qfit', 'crowding'):
        sat[c] = np.full(len(sat), np.nan)
    sat['pass_number'] = np.zeros(len(sat), int)
    sat['saturated'] = np.ones(len(sat), bool)
    from astropy.table import vstack
    cat = vstack([cat, sat])
    cat['x_drz'] = np.asarray(cat['x'], float) + X0; cat['y_drz'] = np.asarray(cat['y'], float) + Y0
    cat['x_nat'] = (cat['x_drz'] + 0.5) / OS - 0.5; cat['y_nat'] = (cat['y_drz'] + 0.5) / OS - 0.5
    cat['flux_nat'] = cat['flux'] / OS**2
    cat['tile'] = name
    cat['in_core'] = ((cat['x_nat'] >= cx0 - 0.5) & (cat['x_nat'] < cx1 - 0.5)
                      & (cat['y_nat'] >= cy0 - 0.5) & (cat['y_nat'] < cy1 - 0.5))
    cat['local_nexp'] = loc[np.clip(np.asarray(cat['y'], int), 0, data.shape[0] - 1),
                            np.clip(np.asarray(cat['x'], int), 0, data.shape[1] - 1)]
    cat.write(dst, overwrite=True)
    json.dump(dict(info, n_saturated=len(sat), n_core=int(cat['in_core'].sum()), seconds=time.time() - t0,
                   box_native=[cx0, cx1, cy0, cy1]), open(TILES / f'{name}.json', 'w'))
    if png:
        res = np.fromfile(jobdir / 'residual.f32', np.float32).reshape(data.shape)
        for (ox, oy, w, tag) in ((data.shape[1] // 2 - 300, data.shape[0] // 2 - 300, 600, 'centre'),
                                 (0, 0, data.shape[1], 'tile')):
            sl = np.s_[oy:oy + w, ox:ox + w]
            fig, ax = plt.subplots(1, 2, figsize=(15, 7.5))
            lo, hi = np.nanpercentile(data[sl], [5, 99.7])
            ax[0].imshow(np.arcsinh((data[sl] - lo) / 0.5), origin='lower', cmap='gray', vmin=0,
                         vmax=np.arcsinh((hi - lo) / 0.5))
            ax[1].imshow(res[sl], origin='lower', cmap='gray', vmin=-2.5, vmax=2.5)
            xx, yy = np.asarray(cat['x']) - ox, np.asarray(cat['y']) - oy
            inn = (xx >= 0) & (xx < w) & (yy >= 0) & (yy < w)
            ms = 8 if w <= 600 else 0.5
            for a in ax:
                a.scatter(xx[inn & ~cat['saturated']], yy[inn & ~cat['saturated']], s=ms, facecolors='none', edgecolors='r', lw=.5)
                a.scatter(xx[inn & cat['saturated']], yy[inn & cat['saturated']], s=4 * ms + 20, facecolors='none', edgecolors='y', lw=.8)
                a.set_xlim(0, w); a.set_ylim(0, w)
            ax[0].set_title(f'{name} {tag}: {inn.sum()} sources (yellow = saturated)')
            ax[1].set_title(f'CrowdPhot residual (MAD {info["residual_mad"]:.2f})')
            plt.tight_layout(); fig.savefig(TILES / f'{name}_{tag}.png', dpi=70); plt.close(fig)
    shutil.rmtree(jobdir, ignore_errors=True)


if __name__ == '__main__':
    k = int(os.environ.get('SLURM_ARRAY_TASK_ID', os.environ.get('M13_TILE', 0)))
    run(k, png=os.environ.get('M13_PNG') == '1')
