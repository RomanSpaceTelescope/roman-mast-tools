# Whole-SCA02 aperture photometry of the master list (merge.py) on every L2 exposure, no annulus.
# Per exposure: master (reference native px) -> sky with exposure 004001_0001's gwcs -> this exposure's
# px with its own gwcs, then a polynomial correction (M13_ORDER, default 1 = affine) fitted to free
# photutils PSF fits of bright isolated clean stars over the whole SCA (residuals per 512-px tile in the
# json). Aperture sums r 1.5 / 2.5 on (data + dumo) x area map; bad = BAD_DQ_BITS | GW_AFFECTED_DATA |
# not finite, bad pixels count 0 and bad{r} = number of them in the aperture.
# Writes parts/<exp>.npz (rows = master ids: x, y, raw{r}, err{r} float32, bad{r} uint8) + <exp>.json.
# SLURM task K of M13_NTASK takes files[K::N]; finished exposures are skipped.
import os, sys, json, time
from pathlib import Path
import numpy as np, asdf
from astropy.table import Table
from scipy.spatial import cKDTree
from photutils.aperture import CircularAperture, aperture_photometry
from photutils.psf import ImagePSF, PSFPhotometry
from photutils.background import LocalBackground, MMMBackground
import warnings; warnings.filterwarnings('ignore', module='photutils')
sys.path.insert(0, '/home/mrizzo/roman-mast-tools')
import roman_crowdphot as rcp
from roman_datamodels.dqflags import pixel as _P

W = Path(__file__).resolve().parent
L2 = Path('/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/l2_mast/F146_wfi02')
OUT = W / os.environ.get('M13_PHOT', 'phot') / 'parts'; OUT.mkdir(parents=True, exist_ok=True)
R_AP = (1.5, 2.5)
ORDER = int(os.environ.get('M13_ORDER', 1))
N_ASTRO = int(os.environ.get('M13_NASTRO', 4000))
BAD_BITS = rcp.BAD_DQ_BITS | int(_P.GW_AFFECTED_DATA)
UPN = 4
psfN = ImagePSF(np.load(W.parent / 'step4' / 'psf_native.npy').astype(float), oversampling=UPN)

m = Table.read(W / os.environ.get('M13_MASTER', 'master_sca02.csv'))
flag = lambda c: np.array([str(v) == 'True' for v in m[c]])
sat, near = flag('saturated'), flag('near_saturated')
fl = np.asarray(m['flux_nat'], float)
xr, yr = np.asarray(m['x_nat'], float), np.asarray(m['y_nat'], float)
files = sorted(L2.glob('*_cal.asdf'))
# astrometric stars: clean, nothing > 10 % of them within 5 px, 300-5000 DN/s (no saturated cores),
# spread evenly: at most N_ASTRO / 64 per tile
tr = cKDTree(np.c_[xr, yr])
cand = np.flatnonzero(~sat & ~near & (fl > 300) & (fl < 5000))
iso5 = np.array([not any(fl[j] > 0.1 * fl[i] for j in tr.query_ball_point((xr[i], yr[i]), 5) if j != i) for i in cand])
cand = cand[iso5]
rng = np.random.default_rng(0)
tile_of = (np.clip(yr // 512, 0, 7) * 8 + np.clip(xr // 512, 0, 7)).astype(int)
astro = np.sort(np.concatenate([rng.permutation(cand[tile_of[cand] == t])[:N_ASTRO // 64] for t in range(64)]))


def poly(x, y, order):
    x, y = (x - 2044) / 2044, (y - 2044) / 2044
    cols = [np.ones_like(x)] + [x**(d - k) * y**k for d in range(1, order + 1) for k in range(d + 1)]
    return np.stack(cols, 1)


def one(f, ra, dec, area):
    name = f.name[1:25]
    with asdf.open(f, lazy_load=True, memmap=False) as af:
        r = af['roman']
        d = (np.array(r['data'], np.float64) + np.array(r['dumo'], np.float64)) * area
        e = np.array(r['err'], np.float64) * area
        dq = np.array(r['dq'])
        start = str(r['meta']['exposure']['start_time'])
        xp, yp = r['meta']['wcs'].invert(ra, dec)
    bad = ((dq & BAD_BITS) != 0) | ~np.isfinite(d) | ~np.isfinite(e) | (e <= 0)
    del dq
    # position refinement
    a = astro[np.isfinite(xp[astro]) & (xp[astro] > 5) & (xp[astro] < 4082) & (yp[astro] > 5) & (yp[astro] < 4082)]
    init = Table({'x': xp[a], 'y': yp[a], 'flux': fl[a]})
    phot = PSFPhotometry(psfN, fit_shape=(5, 5), aperture_radius=2,
                         localbkg_estimator=LocalBackground(8, 12, MMMBackground()))
    res = phot(np.where(bad, 0, d), error=np.where(bad, 1e10, e), mask=bad, init_params=init)
    dx, dy = np.asarray(res['x_fit']) - xp[a], np.asarray(res['y_fit']) - yp[a]
    ok = np.isfinite(dx) & np.isfinite(dy) & (np.hypot(dx, dy) < 1.5) & (np.asarray(res['flags']) == 0)
    X = poly(xp[a], yp[a], ORDER)
    for it in range(4):
        cx_, *_ = np.linalg.lstsq(X[ok], dx[ok], rcond=None); cy_, *_ = np.linalg.lstsq(X[ok], dy[ok], rcond=None)
        rx, ry = dx - X @ cx_, dy - X @ cy_
        s = 1.4826 * np.median(np.hypot(rx, ry)[ok])
        ok &= np.hypot(rx, ry) < 3 * s
    fin = np.isfinite(xp) & np.isfinite(yp)
    Xa = poly(np.where(fin, xp, 0), np.where(fin, yp, 0), ORDER)
    xp, yp = xp + Xa @ cx_, yp + Xa @ cy_
    ta = tile_of[a]
    per_tile = {int(t): [int((ok & (ta == t)).sum()), float(np.median(rx[ok & (ta == t)])), float(np.median(ry[ok & (ta == t)]))]
                for t in np.unique(ta[ok]) if (ok & (ta == t)).sum() >= 5}
    info = dict(start=start, order=ORDER, n=int(ok.sum()), shift_x=float(np.median(dx[ok])), shift_y=float(np.median(dy[ok])),
                rms_after=float(np.sqrt(np.mean(rx[ok]**2 + ry[ok]**2))), coef_x=cx_.tolist(), coef_y=cy_.tolist(),
                tile_resid_max=float(max(np.hypot(v[1], v[2]) for v in per_tile.values())), per_tile=per_tile)
    # apertures
    inside = fin & (xp > 3) & (xp < 4084) & (yp > 3) & (yp < 4084)
    out = dict(x=np.full(len(m), np.nan, np.float32), y=np.full(len(m), np.nan, np.float32))
    out['x'][inside], out['y'][inside] = xp[inside], yp[inside]
    xy = np.c_[xp[inside], yp[inside]]
    dz, ez = np.where(bad, 0, d), np.where(bad, 0, e)
    for rap in R_AP:
        ap = CircularAperture(xy, rap)
        t = aperture_photometry(dz, ap, error=ez)
        nb = aperture_photometry(bad.astype(np.float32), ap, method='center')['aperture_sum']
        for k, v, dt in (('raw', t['aperture_sum'], np.float32), ('err', t['aperture_sum_err'], np.float32),
                         ('bad', nb, np.uint8)):
            col = np.full(len(m), np.nan if dt is np.float32 else 255, dt)
            col[inside] = np.minimum(np.asarray(v), 254) if dt is np.uint8 else np.asarray(v)
            out[f'{k}{rap:g}'] = col
    np.savez(OUT / f'{name}.npz', **out)
    json.dump(info, open(OUT / f'{name}.json', 'w'))
    return name, info


if __name__ == '__main__':
    K = int(os.environ.get('SLURM_ARRAY_TASK_ID', os.environ.get('M13_TASK', 0)))
    NT = int(os.environ.get('M13_NTASK', 1))
    todo = [f for f in files[K::NT] if not (OUT / f'{f.name[1:25]}.json').exists()]
    if len(sys.argv) > 1:
        todo = todo[:int(sys.argv[1])]
    t0 = time.time()
    with asdf.open(files[0], lazy_load=True) as af:
        ra, dec = af['roman']['meta']['wcs'](xr, yr)
        start0 = str(af['roman']['meta']['exposure']['start_time'])
    with asdf.open(rcp.crds_references('WFI02', 'F146', start0, ('area',))['area']) as fa:
        area = np.array(fa['roman']['data'], np.float64)
    print(f'{len(m)} master sources, {len(astro)} astrometric stars, {len(todo)} exposures; setup {time.time() - t0:.0f} s', flush=True)
    for f in todo:
        t1 = time.time()
        name, info = one(f, ra, dec, area)
        print(name, {k: (round(v, 4) if isinstance(v, float) else v) for k, v in info.items()
                     if k in ('n', 'shift_x', 'shift_y', 'rms_after', 'tile_resid_max')}, f'{time.time() - t1:.0f} s', flush=True)
