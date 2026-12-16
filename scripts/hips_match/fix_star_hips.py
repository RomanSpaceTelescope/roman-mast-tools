"""Display-only fix of a saturated star core in one FITS HiPS (all orders): fit a power law
I = A r^-p to the median radial profile at R1..R2 arcsec (sky = median at R3..R4), and inside
RCORE replace the pixels by the fit (r capped at RMIN so the peak is finite), blended linearly
over RCORE-1..RCORE. All filters get the same shape, so the core keeps the star's colour.
Changed tiles are backed up to <hips>/_orig_tiles/ (re-running restores from there first).
usage: fix_star_hips.py HIPS RA DEC [--rcore 8] [--r1 8] [--r2 25] [--rmin 0.5]"""
import sys, os, glob, shutil, argparse, numpy as np
from astropy.io import fits
sys.path.insert(0, '/home/mrizzo/roman-mast-tools'); from roman_hips import tile_lonlat, _healpix
from astropy import units as u
ap = argparse.ArgumentParser(); ap.add_argument('hips'); ap.add_argument('ra', type=float); ap.add_argument('dec', type=float)
for k, v in [('rcore', 8), ('r1', 8), ('r2', 25), ('r3', 60), ('r4', 90), ('rmin', 0.5)]: ap.add_argument(f'--{k}', type=float, default=v)
ap.add_argument('--no-recentre', action='store_true')
A = ap.parse_args(); bk = f'{A.hips}/_orig_tiles'
c0 = np.cos(np.radians(A.dec))
def sep(ra, de): return np.hypot((ra - A.ra) * c0, de - A.dec) * 3600
def tiles_near(o, rad):
    hp = _healpix(o); return hp.cone_search_lonlat(A.ra * u.deg, A.dec * u.deg, rad * u.arcsec)
def read(o, n):
    p = f'{A.hips}/Norder{o}/Dir{(n // 10000) * 10000}/Npix{n}.fits'; b = p.replace(A.hips, bk)
    src = b if os.path.exists(b) else p
    return (p, b, fits.open(src)) if os.path.exists(src) else (p, b, None)
orders = sorted(int(x.split('Norder')[1]) for x in glob.glob(f'{A.hips}/Norder*'))
# profile at the deepest order
o = orders[-1]; R, V = [], []
for n in tiles_near(o, A.r4):
    p, b, h = read(o, int(n))
    if h is None: continue
    ra, de = tile_lonlat(o, int(n), h[0].data.shape[0]); r = sep(np.asarray(ra), np.asarray(de)); m = r < A.r4
    R.append(r[m]); V.append(h[0].data[m])
R = np.concatenate(R); V = np.concatenate(V).astype(float); ok = np.isfinite(V)
# recentre on the saturated plateau: pixels within 10" above 50 % of the core maximum
if not A.no_recentre:
    RA_, DE_ = [], []
    for n in tiles_near(o, 12):
        p_, b_, h_ = read(o, int(n))
        if h_ is None: continue
        ra_, de_ = tile_lonlat(o, int(n), h_[0].data.shape[0]); RA_.append(np.asarray(ra_).ravel()); DE_.append(np.asarray(de_).ravel()); V_ = h_[0].data.ravel()
        RA_[-1] = np.stack([RA_[-1], DE_[-1], V_])
    Q = np.concatenate(RA_, 1); r_ = sep(Q[0], Q[1]); m = (r_ < 10) & np.isfinite(Q[2]); top = m & (Q[2] > 0.5 * np.nanmax(Q[2][m]))
    ra_new, de_new = Q[0][top].mean(), Q[1][top].mean()
    print(f'recentred by {sep(ra_new, de_new):.2f}" to {ra_new:.6f} {de_new:.6f} ({top.sum()} plateau pixels)')
    A.ra, A.dec = ra_new, de_new
    R, V = [], []
    for n in tiles_near(o, A.r4):
        p_, b_, h_ = read(o, int(n))
        if h_ is None: continue
        ra_, de_ = tile_lonlat(o, int(n), h_[0].data.shape[0]); r_ = sep(np.asarray(ra_), np.asarray(de_)); mm = r_ < A.r4
        R.append(r_[mm]); V.append(h_[0].data[mm])
    R = np.concatenate(R); V = np.concatenate(V).astype(float); ok = np.isfinite(V)
sky = np.median(V[ok & (R > A.r3)])
edges = np.geomspace(A.r1, A.r2, 12); rc = np.sqrt(edges[1:] * edges[:-1])
pm = np.array([np.median(V[ok & (R >= a) & (R < b)]) - sky for a, b in zip(edges[:-1], edges[1:])])
g = pm > 0; slope, lnA = np.polyfit(np.log(rc[g]), np.log(pm[g]), 1)
model = lambda r: sky + np.exp(lnA) * np.maximum(r, A.rmin) ** slope
core_before = np.median(V[ok & (R < 2)])
print(f'{A.hips}: sky {sky:.4f}, power law slope {slope:.2f}, model at 2" {model(2.0):.3g} (was {core_before:.3g}), at {A.rcore}" {model(A.rcore):.3g}')
nt = 0
for o in orders:
    for n in tiles_near(o, A.rcore + 1):
        p, b, h = read(o, int(n))
        if h is None: continue
        d = h[0].data.astype(np.float32); ra, de = tile_lonlat(o, int(n), d.shape[0]); r = sep(np.asarray(ra), np.asarray(de))
        if not (r < A.rcore).any(): continue
        wgt = np.clip(A.rcore - r, 0, 1)                         # 1 inside rcore-1, 0 outside rcore
        new = np.where(wgt > 0, wgt * model(r) + (1 - wgt) * np.nan_to_num(d, nan=model(r)), d).astype(np.float32)
        if not os.path.exists(b): os.makedirs(os.path.dirname(b), exist_ok=True); shutil.copy(p, b)
        fits.writeto(p, new, h[0].header, overwrite=True); nt += 1
print(f'  replaced r < {A.rcore}" in {nt} tiles over orders {orders[0]}-{orders[-1]}; originals in {bk}')
