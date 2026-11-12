# One (SCA, pointing) task: stream the pointing's 10 exposures (one per observation 4-13, same pixels to
# <= 0.08 px) from MAST once and run on them
#   phot  (sca02/phot.py): master (REF native px) -> sky with REF's gwcs -> this exposure's px with its own
#         gwcs, + a polynomial (M13_ORDER, 1 = affine) fitted to free PSF fits of <= M13_NASTRO isolated clean
#         300-5000 DN/s stars spread over the 64 tiles; aperture sums r 1.5 / 2.5 on (data + dumo) x area,
#         no annulus; bad{r} = flagged pixels in the aperture.  -> scaNN/phot/parts/<exp>.npz/.json
#   DIA   (sca02/dia.py, M13_GRAD=1 by default): reference = median of the other 9 exposures, z, c per
#         512-px tile, linear PSF (+ shift terms) fit at phot's refined position on 5x5 px of the
#         difference.                                            -> scaNN/dia/parts/<exp>.npz/.json
# Nothing else is kept. Same file formats as sca02/, so lc.py / dia_lc.py / search.py read them unchanged.
#   M13_SCA=N SLURM_ARRAY_TASK_ID=K python pointing.py       (K = pointing 0..71; finished ones are skipped)
import os, sys, json, time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from astropy.table import Table
from scipy.spatial import cKDTree
from scipy.ndimage import map_coordinates
from photutils.aperture import CircularAperture, aperture_photometry
from photutils.psf import ImagePSF, PSFPhotometry
from photutils.background import LocalBackground, MMMBackground
import warnings; warnings.filterwarnings('ignore', module='photutils')
sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C

R_AP = (1.5, 2.5)
ORDER = int(os.environ.get('M13_ORDER', 1))
N_ASTRO = int(os.environ.get('M13_NASTRO', 4000))
GRAD = os.environ.get('M13_GRAD', '1') == '1'
NTHREAD = int(os.environ.get('M13_STREAM_THREADS', 3))
UPN, HB = C.UPN, 2
POUT = C.S / 'phot' / 'parts'; DOUT = C.S / 'dia' / 'parts'
PSF = C.native_psf()
C0 = PSF.shape[0] // 2
psfN = ImagePSF(PSF, oversampling=UPN)

m = C.master()
sat, near = np.asarray(m['saturated']), np.asarray(m['near_saturated'])
fl = np.asarray(m['flux_nat'], float)
xr, yr = np.asarray(m['x_nat'], float), np.asarray(m['y_nat'], float)
tile_of = C.tile_of(xr, yr)
ids = np.arange(len(m))
tr = cKDTree(np.c_[xr, yr])
cand = np.flatnonzero(~sat & ~near & (fl > 300) & (fl < 5000))
iso5 = np.array([not any(fl[j] > 0.1 * fl[i] for j in tr.query_ball_point((xr[i], yr[i]), 5) if j != i) for i in cand], bool)
cand = cand[iso5] if len(cand) else cand
rng = np.random.default_rng(0)
astro = np.sort(np.concatenate([rng.permutation(cand[tile_of[cand] == t])[:N_ASTRO // 64] for t in range(64)])).astype(int)


def poly(x, y, order):
    x, y = (x - 2044) / 2044, (y - 2044) / 2044
    return np.stack([np.ones_like(x)] + [x**(d - k) * y**k for d in range(1, order + 1) for k in range(d + 1)], 1)


# ---------------------------------------------------------------- phot (sca02/phot.py)
def phot_one(name, r, ra, dec):
    d, e, bad = r['d'].astype(np.float64), r['e'].astype(np.float64), r['bad']
    xp, yp = r['wcs'].invert(ra, dec)
    xp, yp = np.asarray(xp, float), np.asarray(yp, float)
    a = astro[np.isfinite(xp[astro]) & (xp[astro] > 5) & (xp[astro] < 4082) & (yp[astro] > 5) & (yp[astro] < 4082)]
    info = dict(start=r['start'], order=ORDER, t_read=r['t_read'])
    cx_ = np.zeros(poly(np.zeros(1), np.zeros(1), ORDER).shape[1]); cy_ = cx_.copy()
    if len(a) >= 20:
        phot = PSFPhotometry(psfN, fit_shape=(5, 5), aperture_radius=2,
                             localbkg_estimator=LocalBackground(8, 12, MMMBackground()))
        res = phot(np.where(bad, 0, d), error=np.where(bad, 1e10, e), mask=bad,
                   init_params=Table({'x': xp[a], 'y': yp[a], 'flux': fl[a]}))
        dx, dy = np.asarray(res['x_fit']) - xp[a], np.asarray(res['y_fit']) - yp[a]
        ok = np.isfinite(dx) & np.isfinite(dy) & (np.hypot(dx, dy) < 1.5) & (np.asarray(res['flags']) == 0)
        X = poly(xp[a], yp[a], ORDER)
        for it in range(4):
            cx_, *_ = np.linalg.lstsq(X[ok], dx[ok], rcond=None); cy_, *_ = np.linalg.lstsq(X[ok], dy[ok], rcond=None)
            rx, ry = dx - X @ cx_, dy - X @ cy_
            s = 1.4826 * np.median(np.hypot(rx, ry)[ok])
            ok &= np.hypot(rx, ry) < 3 * s
        ta = tile_of[a]
        per_tile = {int(t): [int((ok & (ta == t)).sum()), float(np.median(rx[ok & (ta == t)])), float(np.median(ry[ok & (ta == t)]))]
                    for t in np.unique(ta[ok]) if (ok & (ta == t)).sum() >= 5}
        info.update(n=int(ok.sum()), shift_x=float(np.median(dx[ok])), shift_y=float(np.median(dy[ok])),
                    rms_after=float(np.sqrt(np.mean(rx[ok]**2 + ry[ok]**2))),
                    tile_resid_max=float(max((np.hypot(v[1], v[2]) for v in per_tile.values()), default=np.nan)),
                    per_tile=per_tile)
    else:
        info.update(n=0, warning='fewer than 20 astrometric stars: gwcs only')
    info.update(coef_x=list(map(float, cx_)), coef_y=list(map(float, cy_)))
    fin = np.isfinite(xp) & np.isfinite(yp)
    Xa = poly(np.where(fin, xp, 0), np.where(fin, yp, 0), ORDER)
    xp, yp = xp + Xa @ cx_, yp + Xa @ cy_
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
    np.savez(POUT / f'{name}.npz', **out)
    json.dump(info, open(POUT / f'{name}.json', 'w'))
    return out['x'], out['y'], info


# ---------------------------------------------------------------- DIA (sca02/dia.py)
def robust_zc(i, r, nit=5):
    ok = np.isfinite(i) & np.isfinite(r)
    z, c = 1.0, 0.0
    for _ in range(nit):
        if ok.sum() < 1000:
            break
        (z, c), *_ = np.linalg.lstsq(np.c_[r[ok], np.ones(ok.sum())], i[ok], rcond=None)
        res = i - (z * r + c)
        ok &= np.abs(res) < 4 * 1.4826 * np.nanmedian(np.abs(res[ok]))
    return float(z), float(c)


def psf_boxes(x, y):
    ix, iy = np.round(x).astype(int), np.round(y).astype(int)
    o = np.arange(-HB, HB + 1)
    dx = np.broadcast_to((ix[:, None, None] + o[None, None, :]) - x[:, None, None], (len(x), 2 * HB + 1, 2 * HB + 1))
    dy = np.broadcast_to((iy[:, None, None] + o[None, :, None]) - y[:, None, None], (len(x), 2 * HB + 1, 2 * HB + 1))
    ev = lambda ddx, ddy: map_coordinates(PSF, [(C0 + UPN * ddy).ravel(), (C0 + UPN * ddx).ravel()], order=3).reshape(dx.shape)
    P = ev(dx, dy)
    if not GRAD:
        return P, ix - HB, iy - HB, None, None
    h = 0.05
    return P, ix - HB, iy - HB, -(ev(dx + h, dy) - ev(dx - h, dy)) / (2 * h), -(ev(dx, dy + h) - ev(dx, dy - h)) / (2 * h)


def gather(img, ix0, iy0):
    o = np.arange(2 * HB + 1)
    return img[np.clip(iy0[:, None, None] + o[None, :, None], 0, img.shape[0] - 1),
               np.clip(ix0[:, None, None] + o[None, None, :], 0, img.shape[1] - 1)]


def z_sq(zc, shape):
    zt = np.array([[zc[8 * ty + tx][0] for tx in range(8)] for ty in range(8)])
    return np.kron(zt ** 2, np.ones((512, 512), np.float32))[:shape[0], :shape[1]]


def dia(key, names, D, E2, starts, pos):
    n = len(names)
    for j, name in enumerate(names):
        if (DOUT / f'{name}.json').exists():
            continue
        others = [k for k in range(n) if k != j]
        R = np.empty(D.shape[1:], np.float32)
        for y0 in range(0, R.shape[0], 512):
            R[y0:y0 + 512] = np.nanmedian(D[others, y0:y0 + 512], 0)
        fin = np.isfinite(D[others])
        nR = fin.sum(0)
        varR = (np.pi / 2) * np.nanmean(np.where(fin, E2[others], np.nan), 0) / np.maximum(nR, 1)
        del fin
        I = D[j]
        zc = {}
        Dif = np.full_like(I, np.nan)
        for ty in range(8):
            for tx in range(8):
                sl = (slice(ty * 512, (ty + 1) * 512), slice(tx * 512, (tx + 1) * 512))
                zc[8 * ty + tx] = robust_zc(I[sl][::2, ::2].ravel().astype(np.float64), R[sl][::2, ::2].ravel().astype(np.float64))
                Dif[sl] = I[sl] - zc[8 * ty + tx][0] * R[sl] - zc[8 * ty + tx][1]
        w = 1.0 / (E2[j] + z_sq(zc, R.shape) * varR)
        w[~np.isfinite(Dif) | ~np.isfinite(w) | (nR < min(5, n - 1))] = 0
        Dif = np.where(w > 0, Dif, 0)
        x, y = pos[name][0][ids].astype(float), pos[name][1][ids].astype(float)
        ok = np.isfinite(x) & np.isfinite(y) & (x > HB + 1) & (x < I.shape[1] - HB - 2) & (y > HB + 1) & (y < I.shape[0] - HB - 2)
        dF = np.full(len(ids), np.nan, np.float32); eF = dF.copy(); chi2 = dF.copy(); nbad = np.full(len(ids), 255, np.uint8)
        k = np.flatnonzero(ok)
        for c0 in range(0, len(k), 200000):
            kk = k[c0:c0 + 200000]
            P, ix0, iy0, Px, Py = psf_boxes(x[kk], y[kk])
            d = gather(Dif, ix0, iy0); ww = gather(w, ix0, iy0)
            if GRAD:
                Fk = fl[ids[kk]][:, None, None]
                B = np.stack([P, Fk * Px, Fk * Py], 1).reshape(len(kk), 3, -1)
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
        np.savez(DOUT / f'{name}.npz', ids=ids.astype(np.int32), dF=dF, eF=eF, chi2=chi2, nbad=nbad)
        zz = np.array([v[0] for v in zc.values()]); cc = np.array([v[1] for v in zc.values()])
        info = dict(start=starts[j], pointing=key, grad=GRAD, n_ref=n - 1, z_tile=zz.tolist(), c_tile=cc.tolist(),
                    z_median=float(np.median(zz)), c_median=float(np.median(cc)), n_fit=int(ok.sum()),
                    diff_mad=float(1.4826 * np.nanmedian(np.abs(Dif[w > 0] * np.sqrt(w[w > 0])))))
        json.dump(info, open(DOUT / f'{name}.json', 'w'))
        print(name, f"DIA z {info['z_median']:.4f} c {info['c_median']:.4f} norm-diff MAD {info['diff_mad']:.3f} "
              f"stars {info['n_fit']}", flush=True)


def main():
    POUT.mkdir(parents=True, exist_ok=True); DOUT.mkdir(parents=True, exist_ok=True)
    K = int(os.environ.get('SLURM_ARRAY_TASK_ID', os.environ.get('M13_TASK', 0)))
    g = C.groups()
    key = list(g)[K]
    fs = g[key]
    names = [C.name_of(f) for f in fs]
    if all((DOUT / f'{n}.json').exists() and (POUT / f'{n}.json').exists() for n in names):
        sys.exit(f'{C.DET} pointing {key} done')
    t0 = time.time()
    area = C.area_map()
    ra, dec = C.ref_wcs()(xr, yr)
    print(f'{C.DET} pointing {key} ({K}): {len(fs)} exposures, {len(m)} master stars, {len(astro)} astrometric, '
          f'grad {GRAD}; setup {time.time() - t0:.0f} s', flush=True)
    D = np.empty((len(fs), 4088, 4088), np.float32); E2 = np.empty_like(D)
    starts, pos = [None] * len(fs), {}

    def work(j):
        r = C.read(fs[j], area)
        x, y, info = phot_one(names[j], r, ra, dec)
        D[j] = np.where(r['bad'], np.nan, r['d']); E2[j] = r['e'] ** 2
        starts[j], pos[names[j]] = r['start'], (x, y)
        print(names[j], f"read {r['t_read']:.0f} s, phot n {info.get('n')} shift ({info.get('shift_x', np.nan):+.3f}, "
              f"{info.get('shift_y', np.nan):+.3f}) rms {info.get('rms_after', np.nan):.3f} tile max "
              f"{info.get('tile_resid_max', np.nan):.3f}", flush=True)

    with ThreadPoolExecutor(NTHREAD) as ex:
        list(ex.map(work, range(len(fs))))
    t1 = time.time()
    dia(key, names, D, E2, starts, pos)
    print(f'{C.DET} pointing {key}: stream + phot {t1 - t0:.0f} s, DIA {time.time() - t1:.0f} s', flush=True)


if __name__ == '__main__':
    main()
