# Difference-image photometry (DIA) of the master list, one pointing (12 visits x 6 exposures = 72) per task.
# The 10 exposures of a pointing (one per observation 4-13) land on the same pixels to <= 0.08 px, so:
#   R_j  = median of the other 9 exposures of the pointing (leave-one-out), var_R = (pi/2) mean(err^2) / 9
#   D_j  = I_j - z R_j - c, with z, c fitted robustly on the pixels of each 512-px tile
#   dF   = sum w P D / sum w P^2 on 5x5 px around the star, w = 1 / (err_j^2 + var_R), P = native PSF at the
#          star's sub-pixel position (phot.py's refined x, y in this exposure; step4/psf_native.npy, 4 samples/px)
# M13_GRAD=1 also fits F*dP/dx, F*dP/dy (the star's own residual shift); dF is then the first of 3 parameters.
# I = (data + dumo) x area, err x area, bad = BAD_DQ_BITS | GW_AFFECTED_DATA | not finite (as phot.py).
# M13_TILES="3_3,3_5" (row_col, k = 8 row + col) restricts to master stars in those tiles (default: all).
# M13_INJECT=file.csv (id, depth, dur_min, t0_mjd; dia_inject_plan.py): before anything else, subtract depth x flux_nat x
# PSF (+-7 px) at the star's position from the pixels of every exposure whose mid-time is inside the box event, so the
# test includes what the leave-one-out reference absorbs.
# Writes <M13_DIA>/parts/<exp>.npz (ids, dF, eF, nbad = bad px in the 3x3 core, chi2 of the 5x5 fit) + <exp>.json.
# SLURM task K = pointing K of the 72 (sorted visit_exposure keys); finished pointings are skipped.
import os, sys, json, time
from pathlib import Path
from collections import defaultdict
import numpy as np, asdf
from astropy.table import Table
from scipy.ndimage import map_coordinates
sys.path.insert(0, '/home/mrizzo/roman-mast-tools')
import roman_crowdphot as rcp
from roman_datamodels.dqflags import pixel as _P

W = Path(__file__).resolve().parent
L2 = Path('/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/l2_mast/F146_wfi02')
POS = W / 'phot' / 'parts'
OUT = W / os.environ.get('M13_DIA', 'dia') / 'parts'; OUT.mkdir(parents=True, exist_ok=True)
BAD_BITS = rcp.BAD_DQ_BITS | int(_P.GW_AFFECTED_DATA)
GRAD = os.environ.get('M13_GRAD', '0') == '1'
UPN, HB = 4, 2                                   # PSF samples per px; fit box half-size (5x5)
PSF = np.load(W.parent / 'step4' / 'psf_native.npy').astype(np.float64)
C0 = PSF.shape[0] // 2

m = Table.read(W / os.environ.get('M13_MASTER', 'master_sca02.csv'))
xr, yr = np.asarray(m['x_nat'], float), np.asarray(m['y_nat'], float)
fl = np.asarray(m['flux_nat'], float)
tile_of = (np.clip(yr // 512, 0, 7) * 8 + np.clip(xr // 512, 0, 7)).astype(int)
TILES = os.environ.get('M13_TILES', 'all')
if TILES == 'all':
    ids = np.arange(len(m))
else:
    keep = [8 * int(t.split('_')[0]) + int(t.split('_')[1]) for t in TILES.split(',')]
    ids = np.flatnonzero(np.isin(tile_of, keep))

files = sorted(L2.glob('*_cal.asdf'))
groups = defaultdict(list)                        # pointing = visit + exposure, e.g. '001_0001'
for f in files:
    n = f.name[1:25]
    groups[n[16:19] + n[19:]].append(f)
POINTINGS = sorted(groups)


INJ = None
if os.environ.get('M13_INJECT'):
    INJ = Table.read(os.environ['M13_INJECT'])


def inject(d, name, start):
    from astropy.time import Time
    tmid = Time(start.replace(' ', 'T')).mjd + 33 / 86400
    on = np.abs(tmid - np.asarray(INJ['t0_mjd'])) <= np.asarray(INJ['dur_min']) / 2 / 1440
    if not on.any():
        return 0
    pos = np.load(POS / f'{name}.npz')
    ii = np.asarray(INJ['id'])[on]; dep = np.asarray(INJ['depth'])[on]
    x, y = pos['x'][ii].astype(float), pos['y'][ii].astype(float)
    o = np.arange(-7, 8)
    for xi, yi, a in zip(x, y, dep * fl[ii]):
        if not (np.isfinite(xi) and 8 < xi < d.shape[1] - 9 and 8 < yi < d.shape[0] - 9):
            continue
        ix, iy = int(round(xi)), int(round(yi))
        gy, gx = np.meshgrid(iy + o, ix + o, indexing='ij')
        P = map_coordinates(PSF, [(C0 + UPN * (gy - yi)).ravel(), (C0 + UPN * (gx - xi)).ravel()], order=3).reshape(gy.shape)
        d[iy - 7:iy + 8, ix - 7:ix + 8] -= (a * P).astype(np.float32)
    return int(on.sum())


def load(f, area):
    with asdf.open(f, lazy_load=True, memmap=False) as af:
        r = af['roman']
        d = (np.array(r['data'], np.float32) + np.array(r['dumo'], np.float32)) * area
        e = np.array(r['err'], np.float32) * area
        bad = (np.array(r['dq']) & BAD_BITS) != 0
        start = str(r['meta']['exposure']['start_time'])
    if INJ is not None:
        inject(d, f.name[1:25], start)
    bad |= ~np.isfinite(d) | ~np.isfinite(e) | (e <= 0)
    d[bad] = np.nan
    return d, e, bad, start


def robust_zc(i, r, nit=5):
    """z, c of i = z r + c over pixels (clipped least squares)."""
    ok = np.isfinite(i) & np.isfinite(r)
    z, c = 1.0, 0.0
    for _ in range(nit):
        if ok.sum() < 1000:
            break
        A = np.c_[r[ok], np.ones(ok.sum())]
        (z, c), *_ = np.linalg.lstsq(A, i[ok], rcond=None)
        res = i - (z * r + c)
        s = 1.4826 * np.nanmedian(np.abs(res[ok]))
        ok &= np.abs(res) < 4 * s
    return float(z), float(c)


def psf_boxes(x, y):
    """P (n, 5, 5) at the stars' positions, the boxes' lower-left pixel (ix0, iy0), and dP/dx, dP/dy."""
    ix, iy = np.round(x).astype(int), np.round(y).astype(int)
    o = np.arange(-HB, HB + 1)
    dx = (ix[:, None, None] + o[None, None, :]) - x[:, None, None]       # pixel centre - star, along x
    dy = (iy[:, None, None] + o[None, :, None]) - y[:, None, None]
    dx, dy = np.broadcast_to(dx, (len(x), 2 * HB + 1, 2 * HB + 1)), np.broadcast_to(dy, (len(x), 2 * HB + 1, 2 * HB + 1))
    ev = lambda ddx, ddy: map_coordinates(PSF, [(C0 + UPN * ddy).ravel(), (C0 + UPN * ddx).ravel()], order=3).reshape(dx.shape)
    P = ev(dx, dy)
    if not GRAD:
        return P, ix - HB, iy - HB, None, None
    h = 0.05                                       # derivative w.r.t. star position = -dP/d(pixel offset)
    Px = -(ev(dx + h, dy) - ev(dx - h, dy)) / (2 * h)
    Py = -(ev(dx, dy + h) - ev(dx, dy - h)) / (2 * h)
    return P, ix - HB, iy - HB, Px, Py


def gather(img, ix0, iy0):
    o = np.arange(2 * HB + 1)
    yy = np.clip(iy0[:, None, None] + o[None, :, None], 0, img.shape[0] - 1)
    xx = np.clip(ix0[:, None, None] + o[None, None, :], 0, img.shape[1] - 1)
    return img[yy, xx]


def run_pointing(key, area):
    fs = groups[key]
    names = [f.name[1:25] for f in fs]
    t0 = time.time()
    stack = [load(f, area) for f in fs]
    D = np.stack([s[0] for s in stack]); E2 = np.stack([s[1] for s in stack]) ** 2
    starts = [s[3] for s in stack]; del stack
    t_load = time.time() - t0
    n = len(fs)
    for j, name in enumerate(names):
        others = [k for k in range(n) if k != j]
        R = np.empty(D.shape[1:], np.float32)
        for y0 in range(0, R.shape[0], 512):            # chunked median (memory)
            R[y0:y0 + 512] = np.nanmedian(D[others, y0:y0 + 512], 0)
        nR = np.isfinite(D[others]).sum(0)
        varR = (np.pi / 2) * np.nanmean(np.where(np.isfinite(D[others]), E2[others], np.nan), 0) / np.maximum(nR, 1)
        I = D[j]
        # z, c per 512-px tile (subsample of pixels for speed)
        zc = {}
        Dif = np.full_like(I, np.nan)
        for ty in range(8):
            for tx in range(8):
                sl = (slice(ty * 512, (ty + 1) * 512), slice(tx * 512, (tx + 1) * 512))
                ii, rr = I[sl][::2, ::2].ravel(), R[sl][::2, ::2].ravel()
                z, c = robust_zc(ii.astype(np.float64), rr.astype(np.float64))
                zc[8 * ty + tx] = (z, c)
                Dif[sl] = I[sl] - z * R[sl] - c
        w = 1.0 / (E2[j] + z_sq(zc, R.shape) * varR)
        w[~np.isfinite(Dif) | ~np.isfinite(w) | (nR < 5)] = 0
        Dif = np.where(w > 0, Dif, 0)
        # stars
        pos = np.load(POS / f'{name}.npz')
        x, y = pos['x'][ids].astype(float), pos['y'][ids].astype(float)
        ok = np.isfinite(x) & np.isfinite(y) & (x > HB + 1) & (x < I.shape[1] - HB - 2) & (y > HB + 1) & (y < I.shape[0] - HB - 2)
        dF = np.full(len(ids), np.nan, np.float32); eF = dF.copy(); chi2 = dF.copy(); nbad = np.full(len(ids), 255, np.uint8)
        k = np.flatnonzero(ok)
        for c0 in range(0, len(k), 200000):
            kk = k[c0:c0 + 200000]
            P, ix0, iy0, Px, Py = psf_boxes(x[kk], y[kk])
            d = gather(Dif, ix0, iy0); ww = gather(w, ix0, iy0)
            if GRAD:
                Fk = fl[ids[kk]][:, None, None]
                B = np.stack([P, Fk * Px, Fk * Py], 1).reshape(len(kk), 3, -1)       # (n, 3, 25)
                wv, dv = ww.reshape(len(kk), -1), d.reshape(len(kk), -1)
                A = np.einsum('nap,np,nbp->nab', B, wv, B) + 1e-12 * np.eye(3)
                b = np.einsum('nap,np,np->na', B, wv, dv)
                good = np.linalg.det(A) > 0
                sol = np.full((len(kk), 3), np.nan); cov = np.full((len(kk), 3, 3), np.nan)
                cov[good] = np.linalg.inv(A[good]); sol[good] = np.einsum('nab,nb->na', cov[good], b[good])
                a, ea = sol[:, 0], np.sqrt(cov[:, 0, 0])
                model = np.einsum('na,nap->np', sol, B).reshape(d.shape)
            else:
                sPP = (ww * P * P).sum((1, 2))
                a = np.where(sPP > 0, (ww * P * d).sum((1, 2)) / np.where(sPP > 0, sPP, 1), np.nan)
                ea = np.where(sPP > 0, 1 / np.sqrt(np.where(sPP > 0, sPP, 1)), np.nan)
                model = a[:, None, None] * P
            dF[kk], eF[kk] = a, ea
            chi2[kk] = (ww * (d - model) ** 2).sum((1, 2)) / np.maximum((ww > 0).sum((1, 2)) - (3 if GRAD else 1), 1)
            nbad[kk] = np.minimum((ww[:, HB - 1:HB + 2, HB - 1:HB + 2] == 0).sum((1, 2)), 254)
        np.savez(OUT / f'{name}.npz', ids=ids.astype(np.int32), dF=dF, eF=eF, chi2=chi2, nbad=nbad)
        zz = np.array([v[0] for v in zc.values()]); cc = np.array([v[1] for v in zc.values()])
        info = dict(start=starts[j], pointing=key, grad=GRAD, n_ref=n - 1, z_tile=zz.tolist(), c_tile=cc.tolist(),
                    z_median=float(np.median(zz)), c_median=float(np.median(cc)), n_fit=int(ok.sum()),
                    diff_mad=float(1.4826 * np.nanmedian(np.abs(Dif[w > 0] * np.sqrt(w[w > 0])))))
        json.dump(info, open(OUT / f'{name}.json', 'w'))
        print(name, f"z {info['z_median']:.4f} c {info['c_median']:.4f} norm-diff MAD {info['diff_mad']:.3f} "
              f"stars {info['n_fit']}", flush=True)
    return t_load, time.time() - t0


def z_sq(zc, shape):
    """z^2 per pixel from the tile z's (for the reference variance)."""
    zt = np.array([[zc[8 * ty + tx][0] for tx in range(8)] for ty in range(8)])
    return np.kron(zt ** 2, np.ones((512, 512), np.float32))[:shape[0], :shape[1]]


if __name__ == '__main__':
    K = int(os.environ.get('SLURM_ARRAY_TASK_ID', os.environ.get('M13_TASK', 0)))
    key = POINTINGS[K]
    if all((OUT / f'{f.name[1:25]}.json').exists() for f in groups[key]):
        sys.exit(f'pointing {key} done')
    with asdf.open(files[0], lazy_load=True) as af:
        start0 = str(af['roman']['meta']['exposure']['start_time'])
    with asdf.open(rcp.crds_references('WFI02', 'F146', start0, ('area',))['area']) as fa:
        area = np.array(fa['roman']['data'], np.float32)
    print(f'pointing {key} ({K}): {len(groups[key])} exposures, {len(ids)} stars (tiles {TILES}), grad {GRAD}', flush=True)
    tl, tt = run_pointing(key, area)
    print(f'load {tl:.0f} s, total {tt:.0f} s', flush=True)
