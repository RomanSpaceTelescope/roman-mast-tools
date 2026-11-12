# Light curves from dia.py. Per exposure j, star k (reference units of the exposure's own leave-one-out reference):
#   L_jk = dF_jk / z_j,tile          (z = pixel-level scale of the reference onto exposure j, per 512-px tile)
# then a residual scale/offset per exposure and 512-px tile over constant stars (clean, 30-20000 DN/s, > 80 % coverage):
#   L_jk = a_j,t F_k + b_j,t  (robust line vs F_k = flux_nat), subtracted. Per tile because the pixel-level z of a
#   sparse (sky-dominated) tile is off by ~0.85 % rms per exposure (6_6: bright-star rms 0.59 -> 0.29 %); tiles with
#   < 30 fit stars use the fit over all measured stars (M13_ZP=sca: that fit everywhere).
#   F_jk = flux_nat_k + L_jk - median_j(L_jk),  E_jk = eF_jk / z_j,tile.
# NaN where the 3x3 core has a bad pixel (nbad > 0) or the star is off the detector.
# Rows = master rows (NaN for stars not measured, e.g. outside M13_TILES), so m13_lc_tools.load(folder,
# master=master_sca02.csv) and search.py / var.py read it unchanged; positions.npz is a link to phot/lc_r2.5's.
# star_light = aperture_light = flux_nat (no aperture: the search's own-light cut is 1 for every star).
#   M13_DIA=dia_test python dia_lc.py    -> <dia>/lc/
import os, glob, json
from pathlib import Path
import numpy as np
from astropy.table import Table
from astropy.time import Time

import sys as _s; _s.path.insert(0, str(Path(__file__).resolve().parent)); import common as _C   # all-SCA copy (m13_allsca_plan.md)
W = _C.S
SRC = W / os.environ.get('M13_DIA', 'dia')
MASTER = W / os.environ.get('M13_MASTER', 'master.csv')


def robust_line(x, y, nit=5):
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 20:
        return 0.0, 0.0
    for _ in range(nit):
        a, b = np.polyfit(x[ok], y[ok], 1)
        res = y - (a * x + b)
        s = 1.4826 * np.median(np.abs(res[ok]))
        ok &= np.abs(res) < 3 * s
    return a, b


def main():
    m = Table.read(MASTER)
    flag = lambda col: np.array([str(v) == 'True' for v in m[col]])
    clean = ~flag('saturated') & ~flag('near_saturated')
    fn = np.asarray(m['flux_nat'], float)
    xr, yr = np.asarray(m['x_nat'], float), np.asarray(m['y_nat'], float)
    tile = (np.clip(yr // 512, 0, 7) * 8 + np.clip(xr // 512, 0, 7)).astype(int)
    parts = sorted(glob.glob(str(SRC / 'parts' / '*.npz')))
    infos = [json.load(open(p[:-4] + '.json')) for p in parts]
    mjd = np.array([Time(i['start'].replace(' ', 'T')).mjd for i in infos])
    o = np.argsort(mjd)
    parts, infos, mjd = [parts[k] for k in o], [infos[k] for k in o], mjd[o]
    exps = [Path(p).stem for p in parts]
    ids = np.load(parts[0])['ids']
    print(f'{len(exps)} exposures, {len(ids)} stars from {SRC}', flush=True)
    nk = len(ids)
    L = np.full((nk, len(exps)), np.nan, np.float32); E = L.copy()
    for j, (p, inf) in enumerate(zip(parts, infos)):
        d = np.load(p)
        assert np.array_equal(d['ids'], ids)
        zt = np.asarray(inf['z_tile'])[tile[ids]]
        good = (d['nbad'] == 0) & np.isfinite(d['dF'])
        L[:, j] = np.where(good, d['dF'] / zt, np.nan)
        E[:, j] = np.where(good, d['eF'] / zt, np.nan)
    cov = np.isfinite(L).mean(1)
    Fk = fn[ids]
    pool = np.flatnonzero(clean[ids] & (Fk > 30) & (Fk < 20000) & (cov > 0.8))
    def fit_ab(rows):
        a, b = np.zeros(len(exps)), np.zeros(len(exps))
        for it in range(3):                  # star medians first, then the line per exposure
            Lc = L[rows] - (a[None, :] * Fk[rows, None] + b[None, :])
            med = np.nanmedian(Lc, 1)
            for j in range(len(exps)):
                da, db = robust_line(Fk[rows], Lc[:, j] - med)
                a[j] += da; b[j] += db
        return a, b
    a, b = fit_ab(pool)
    tk = tile[ids]
    A, B = np.tile(a, (64, 1)), np.tile(b, (64, 1))
    if os.environ.get('M13_ZP', 'tile') == 'tile':
        for t in np.unique(tk):
            pt = pool[tk[pool] == t]
            if len(pt) >= 30:
                A[t], B[t] = fit_ab(pt)
                print(f'tile {t // 8}_{t % 8}: {len(pt)} fit stars, scale rms {np.std(A[t]):.4f}', flush=True)
    Lc = L - (A[tk] * Fk[:, None] + B[tk])
    F = np.full((len(m), len(exps)), np.nan, np.float32); EE = F.copy()
    F[ids] = (Fk[:, None] + Lc - np.nanmedian(Lc, 1)[:, None]).astype(np.float32)
    EE[ids] = E
    out = SRC / 'lc'
    out.mkdir(exist_ok=True)
    np.savez(out / 'lightcurves.npz', F=F, E=EE, mjd=mjd, zp=1 + a, sky_offset=b, zp_tile=1 + A, sky_offset_tile=B, exps=np.array(exps),
             star_light=fn, aperture_light=fn, measured=ids)
    if not (out / 'positions.npz').exists():
        os.symlink(W / 'phot' / 'lc_r2.5' / 'positions.npz', out / 'positions.npz')
    zt = np.array([i['z_median'] for i in infos])
    print(f'pixel z per exposure: rms {np.std(zt):.4f} ({zt.min():.4f}-{zt.max():.4f}); residual star scale a: rms '
          f'{np.std(a):.4f}, offset b rms {np.std(b):.3f} DN/s; {len(pool)} fit stars; coverage > 0.8: '
          f'{(cov > 0.8).mean():.3f} -> {out}', flush=True)


if __name__ == '__main__':
    main()
