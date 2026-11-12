# Whole-SCA02 light curves from phot.py (aper_lc.py generalised). Per exposure j, star i:
#   raw_ij = z_j * T_i + c_j        (T_i = star's whole in-aperture light, z_j zeropoint, c_j = sky change x area)
# fitted over the whole SCA by alternating clipped line fits (clean stars 30-20000 DN/s, M13_NFIT random);
# then the same fit per 512-px tile as a check (tile_zp.csv: tile z/c minus the SCA's). With M13_ZP=tile the
# per-tile z, c are applied instead. F_ij = S_i + (L_ij - T_i), S_i = flux_nat x EE(r) (psf_native.npy),
# so F / median is relative to the star's own light. No negative-flux guard (aper_lc.py lesson 4):
# NaN only where the aperture has a bad pixel or the star is off the detector.
# Writes <phot>/lc_r{r}/lightcurves.npz (F, E float32, mjd, exps, zp, sky_offset, star_light,
# aperture_light) + positions.npz (X, Y) for m13_lc_tools.load(folder, master=...).
import os, glob, json
from pathlib import Path
import numpy as np
from astropy.table import Table
from astropy.time import Time

import sys as _s; _s.path.insert(0, str(Path(__file__).resolve().parent)); import common as _C   # all-SCA copy (m13_allsca_plan.md)
W = _C.S
SRC = W / os.environ.get('M13_PHOT', 'phot')
MASTER = W / os.environ.get('M13_MASTER', 'master.csv')
PSF = Path(os.environ.get('M13_PSF') or W / 'psf_native.npy')
UPN = 4
NFIT = int(os.environ.get('M13_NFIT', 40000))
ZP_MODE = os.environ.get('M13_ZP', 'sca')


def ee(r):
    p = np.load(PSF).astype(float)
    c = p.shape[0] // 2
    t = (np.arange(p.shape[0]) - c) / UPN
    return p[np.hypot(*np.meshgrid(t, t)) <= r].sum() / UPN**2


def robust_line(x, y, nit=5):
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 20:
        return np.nan, np.nan
    for _ in range(nit):
        a, b = np.polyfit(x[ok], y[ok], 1)
        res = y - (a * x + b)
        s = 1.4826 * np.median(np.abs(res[ok]))
        ok &= np.abs(res) < 3 * s
    return a, b


def fit_zc(raw, fit):
    """z_j, c_j over the rows `fit` of raw (stars x exposures)."""
    R = raw[fit].astype(np.float64)
    nj = raw.shape[1]
    z, c = np.ones(nj), np.zeros(nj)
    for it in range(4):
        T = np.nanmedian((R - c) / z, 1)
        for j in range(nj):
            z[j], c[j] = robust_line(T, R[:, j])
        z /= np.nanmedian(z); c -= np.nanmedian(c)
    return z, c


def main():
    m = Table.read(MASTER)
    flag = lambda col: np.array([str(v) == 'True' for v in m[col]])
    clean = ~flag('saturated') & ~flag('near_saturated')
    fn = np.asarray(m['flux_nat'], float)
    xr, yr = np.asarray(m['x_nat'], float), np.asarray(m['y_nat'], float)
    tile = (np.clip(yr // 512, 0, 7) * 8 + np.clip(xr // 512, 0, 7)).astype(int)
    parts = sorted(glob.glob(str(SRC / 'parts' / '*.npz')))
    exps = [Path(p).stem for p in parts]
    print(f'{len(exps)} exposures, {len(m)} stars from {SRC}', flush=True)
    infos = [json.load(open(p[:-4] + '.json')) for p in parts]
    mjd = np.array([Time(i['start'].replace(' ', 'T')).mjd for i in infos])
    o = np.argsort(mjd); exps = [exps[k] for k in o]; parts = [parts[k] for k in o]; mjd = mjd[o]
    rng = np.random.default_rng(0)
    for r in ('1.5', '2.5'):
        A = np.pi * float(r)**2
        raw = np.empty((len(m), len(exps)), np.float32); err = raw.copy()
        X = raw.copy(); Y = raw.copy()
        for j, p in enumerate(parts):
            d = np.load(p)
            raw[:, j] = np.where(d[f'bad{r}'] == 0, d[f'raw{r}'], np.nan)
            err[:, j] = d[f'err{r}']
            X[:, j], Y[:, j] = d['x'], d['y']
        cov = np.isfinite(raw).mean(1)
        pool = np.flatnonzero(clean & (fn > 30) & (fn < 20000) & (cov > 0.8))
        fit = np.sort(rng.permutation(pool)[:NFIT])
        z, c = fit_zc(raw, fit)
        rows = []
        zt, ct = np.tile(z, (64, 1)), np.tile(c, (64, 1))
        for t in range(64):
            ft = pool[tile[pool] == t]
            if len(ft) < 100:
                continue
            ft = rng.permutation(ft)[:5000]
            zz, cc = fit_zc(raw, ft)
            zt[t], ct[t] = zz, cc
            rows.append(dict(tile=t, n=len(ft), z_rms_vs_sca=float(np.nanstd(zz - z)), z_maxdev=float(np.nanmax(np.abs(zz - z))),
                             c_rms_vs_sca=float(np.nanstd((cc - c) / A)), c_maxdev=float(np.nanmax(np.abs(cc - c)) / A)))
        out = SRC / f'lc_r{r}'
        out.mkdir(exist_ok=True)
        Table(rows).write(out / 'tile_zp.csv', overwrite=True)
        np.savez_compressed(out / 'tile_zp.npz', z=zt, c=ct / A)
        if ZP_MODE == 'tile':
            L = (raw - ct[tile]) / zt[tile]
        else:
            L = (raw - c) / z
        T = np.nanmedian(L, 1)
        S = fn * ee(float(r))
        F = (S[:, None] + (L - T[:, None])).astype(np.float32)
        E = (err / (zt[tile] if ZP_MODE == 'tile' else z)).astype(np.float32)
        np.savez(out / 'lightcurves.npz', F=F, E=E, mjd=mjd, zp=z, sky_offset=c / A, exps=np.array(exps),
                 star_light=S, aperture_light=T)
        np.savez(out / 'positions.npz', X=X, Y=Y)
        tz = Table(rows)
        tile_msg = (f'per tile vs SCA: z rms median {np.median(tz["z_rms_vs_sca"]):.4f} max {np.max(tz["z_rms_vs_sca"]):.4f}, '
                    f'c rms median {np.median(tz["c_rms_vs_sca"]):.4f} DN/s/px' if rows else 'no tile with >= 100 fit stars')
        print(f'r {r}: EE {ee(float(r)):.3f}; {len(fit)} fit stars; zp rms {np.std(z):.4f} ({z.min():.4f}-{z.max():.4f}); '
              f'sky offset rms {np.std(c / A):.4f} DN/s/px; {tile_msg} -> {out}', flush=True)


if __name__ == '__main__':
    main()
