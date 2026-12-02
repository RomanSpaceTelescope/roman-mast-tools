"""1084 multi-filter coverage: overlap/gap maps and greedy 'where to point next' for the
filters that lag behind F158+F184. Inputs: <F>_nexp_bin24.npy (nexp_bin_all.py), the F158
first-exposure SCA outline (mosaic_footprint.csv). Outputs to notes/figures/cov1084/."""
import argparse, json, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.path import Path
from matplotlib.colors import ListedColormap, BoundaryNorm
from astropy.io import fits
from astropy.wcs import WCS
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif'})
P = 's3-nexus/01084/mosaics_selfcal/'; OUT = 'notes/figures/cov1084/'
F = {'F087': 'F087_n12', 'F106': 'F106_n12', 'F129': 'F129_n36', 'F158': 'F158_n185', 'F184': 'F184_n84'}
B = 24; PIX = 0.11 * B / 60.  # arcmin per binned px
ap = argparse.ArgumentParser()
ap.add_argument('--n158', type=float, default=20, help='F158 "good" = NEXP >= this')
ap.add_argument('--n184', type=float, default=8, help='F184 "good" = NEXP >= this')
ap.add_argument('--npoint', type=int, default=8, help='greedy pointings per filter')
ap.add_argument('--angles', default='0,28.2,53.5', help='roll offsets (deg) tried, = PAs used in 1084')
a = ap.parse_args()
import os; os.makedirs(OUT, exist_ok=True)
N = {k: np.nan_to_num(np.load(f'{P}filter_{v}/{v}_nexp_bin24.npy')) for k, v in F.items()}
ny, nx = N['F158'].shape; A = PIX**2
good = (N['F158'] >= a.n158) & (N['F184'] >= a.n184)
cov = {k: (v > 0) for k, v in N.items()}
stats = {'good_area_arcmin2': float(good.sum() * A)}
for k in F: stats[k] = dict(area=float(cov[k].sum() * A), frac_of_good=float((cov[k] & good).sum() / good.sum()),
                           median_nexp_in_good=float(np.median(N[k][good & cov[k]])) if (good & cov[k]).any() else 0)
nall = sum(cov[k] for k in F)
stats['area_all5'] = float((nall == 5).sum() * A)
# ---------- WFI outline (binned px), relative to its centroid ----------
fp = pd.read_csv(f'{P}filter_F158_n185/mosaic_footprint.csv')
polys = [g[['x', 'y']].values / B for _, g in fp.groupby('sca')]
c0 = np.vstack(polys).mean(0)
yy, xx = np.mgrid[0:ny, 0:nx]
def mask_at(cx, cy, ang):
    t = np.radians(ang); R = np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])
    m = np.zeros((ny, nx), bool)
    for p in polys:
        q = (p - c0) @ R.T + [cx, cy]
        x0, y0 = np.floor(q.min(0)).astype(int); x1, y1 = np.ceil(q.max(0)).astype(int)
        x0, y0 = max(x0, 0), max(y0, 0); x1, y1 = min(x1, nx), min(y1, ny)
        if x1 <= x0 or y1 <= y0: continue
        pts = np.c_[xx[y0:y1, x0:x1].ravel(), yy[y0:y1, x0:x1].ravel()] + 0.5
        m[y0:y1, x0:x1] |= Path(q).contains_points(pts).reshape(y1 - y0, x1 - x0)
    return m
# gain at every centre = (still-needed map) convolved with the WFI footprint mask (FFT)
from scipy.signal import fftconvolve
def kernel(ang):
    t = np.radians(ang); R = np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])
    q = [(p - c0) @ R.T for p in polys]; h = int(np.ceil(np.abs(np.vstack(q)).max())) + 1
    ky, kx = np.mgrid[-h:h + 1, -h:h + 1]; pts = np.c_[kx.ravel(), ky.ravel()]
    k = np.zeros(kx.size, bool)
    for p in q: k |= Path(p).contains_points(pts)
    return k.reshape(kx.shape).astype(np.float32)
angs = [float(s) for s in a.angles.split(',')]; K = {g: kernel(g) for g in angs}
greedy = {}
for k in ['F087', 'F106', 'F129']:
    seq = []; covered = cov[k].copy()
    for i in range(a.npoint):
        need = (good & ~covered).astype(np.float32); best = (0, None)
        for g in angs:
            c = fftconvolve(need, K[g][::-1, ::-1], mode='same'); j = np.unravel_index(np.argmax(c), c.shape)
            if c[j] > best[0]: best = (c[j], (int(j[1]), int(j[0]), g))
        if best[1] is None or best[0] < 1: break
        m = mask_at(*best[1]); gain = (m & good & ~covered).sum(); covered |= m
        seq.append(dict(cx=best[1][0], cy=best[1][1], ang=best[1][2], gain_arcmin2=float(gain * A),
                        frac_good=float((covered & good).sum() / good.sum())))
        print(k, i + 1, seq[-1], flush=True)
    greedy[k] = seq
w = WCS(fits.getheader(f'{P}filter_F158_n185/filter_F158_n185_bin1.fits'))
for k, s in greedy.items():
    for d in s:
        ra, dec = w.all_pix2world(d['cx'] * B + B / 2, d['cy'] * B + B / 2, 0); d['ra'], d['dec'] = float(ra), float(dec)
json.dump(dict(stats=stats, greedy=greedy, args=vars(a)), open(OUT + 'coverage_1084.json', 'w'), indent=1)
np.save(OUT + '_good.npy', good)
print(json.dumps(stats, indent=1))
