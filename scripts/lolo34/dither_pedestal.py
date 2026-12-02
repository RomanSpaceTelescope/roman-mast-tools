"""Pedestal map from 3 pointings (SCA 2): the lamp pattern is fixed on the detector,
the sky moves, so other dithers fill the masked cluster. Compare A: poly deg 4 (p1),
B: 64-px cells (p1), C: 64-px cells median of p1-p3, applied to p1.
usage: python scripts/lolo34/dither_pedestal.py RUN_DIR FIG_DIR [SCA]"""
import os, sys
import numpy as np
from scipy import ndimage
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, os.getcwd())
import roman_lolo_fit as L

run, fd = sys.argv[1], sys.argv[2]; SCA = int(sys.argv[3]) if len(sys.argv) > 3 else 2
CELL = 64; NC = 4088 // CELL
infos = L.read_inventory(f'{run}/lolo_files.csv')
sets = {s.label: s for s in L.find_sets(infos)}
rd = lambda f: L.read_arrays(f, None, 'data')
LEV = [60, 300, 600, 1200, 3000]

def cells(img, mask):
    a = np.where(mask, np.nan, img)[:NC * CELL, :NC * CELL].reshape(NC, CELL, NC, CELL).transpose(0, 2, 1, 3).reshape(NC, NC, -1)
    n = np.isfinite(a).sum(-1)
    with np.errstate(all='ignore'):
        m = np.nanmedian(a, -1)
    m[n < 0.3 * CELL * CELL] = np.nan
    return m

def fill(c):
    """NaN cells <- nearest valid cell."""
    bad = ~np.isfinite(c)
    if not bad.any(): return c
    idx = ndimage.distance_transform_edt(bad, return_distances=False, return_indices=True)
    return c[tuple(idx)]

def up(c):
    z = ndimage.zoom(fill(c), CELL, order=1)
    out = np.empty((4088, 4088), np.float32); out[:z.shape[0], :z.shape[1]] = z
    out[z.shape[0]:, :] = out[z.shape[0] - 1:z.shape[0], :]; out[:, z.shape[1]:] = out[:, z.shape[1] - 1:z.shape[1]]
    return out

def poly(c, deg=4):
    yy, xx = (np.mgrid[:NC, :NC] + 0.5) / NC * 2 - 1
    ok = np.isfinite(c)
    A = np.stack([xx[ok] ** i * yy[ok] ** j for i in range(deg + 1) for j in range(deg + 1 - i)], 1)
    co = np.linalg.lstsq(A, c[ok], rcond=None)[0]
    Y, X = (np.mgrid[:4088, :4088] + 0.5) / 4088 * 2 - 1
    return sum(co[n] * X ** i * Y ** j for n, (i, j) in enumerate((i, j) for i in range(deg + 1) for j in range(deg + 1 - i))).astype(np.float32)

shape_c, D1, mask1, S1 = {c: [] for c in LEV}, {}, None, None
for p in (1, 2, 3):
    ls = sets[f'0102406034001002001_f106_p{p}']
    O = [rd(f) for f in ls.exposures(ls.off_visit, SCA)]
    Om = (O[0][0] + O[1][0]) / 2; Oe = np.hypot(O[0][1], O[1][1]) / 2
    bad = L.bad_mask(O[0][2], O[1][2]) | ~np.isfinite(Om)
    src, sky = L.source_mask(Om, Oe, bad, nsig=3.0, grow=4)
    msk = src | bad
    print(f'p{p}: masked fraction {msk.mean():.3f}', flush=True)
    for v in ls.on_visits:
        fl = ls.exposures(v, SCA)
        if len(fl) < 2 or fl[0].counts not in LEV: continue
        N = [rd(f) for f in fl]
        D = (N[0][0] + N[1][0]) / 2 - Om
        m = msk | L.bad_mask(N[0][2], N[1][2]) | ~np.isfinite(D)
        cc = cells(D, m); med = np.nanmedian(cc)
        shape_c[fl[0].counts].append(cc / med)        # normalized lamp shape
        if p == 1:
            D1[fl[0].counts] = (D, m, med, cc)
        del N
    if p == 1:
        mask1, S1, sky1 = msk, Om - sky, sky
    del O

# consistency of the lamp shape between pointings
print('lamp shape (cells, normalized) rms of p2/p1-1, p3/p1-1 [%]:')
cons = {}
for c in LEV:
    s = shape_c[c]
    r = [100 * np.nanstd(s[k] / s[0] - 1) for k in (1, 2)]
    cons[c] = r; print(f'  {c}: {r[0]:.3f} {r[1]:.3f}')

cy, cx, H = 1365, 1595, 400
ys, xs = np.s_[cy - H:cy + H], np.s_[cx - H:cx + H]
fig, ax = plt.subplots(3, 5, figsize=(22, 13))
res = {}
for j, c in enumerate(LEV):
    D, m, med, cc1 = D1[c]
    s3 = np.nanmedian(np.stack(shape_c[c]), 0) * med
    Pm = {'A: poly deg 4, p1': poly(cc1), 'B: 64-px cells, p1': up(cc1), 'C: 64-px cells, p1+p2+p3': up(s3)}
    for i, (nm, P) in enumerate(Pm.items()):
        k = np.nanmedian(D[~m]) / np.nanmedian(P[~m])
        R = D - k * P
        res[(c, nm)] = R[ys, xs].copy()
        a = ax[i, j]; v = 0.15 if c < 1200 else 0.4
        a.imshow(ndimage.gaussian_filter(np.nan_to_num(R[ys, xs]), 4), origin='lower', cmap='RdBu_r', vmin=-v, vmax=v)
        a.contour(ndimage.gaussian_filter(S1[ys, xs], 8), [0.3, 3], colors='k', linewidths=.6)
        a.set_xticks([]); a.set_yticks([])
        sky_r = R[~m]; rms_sky = np.sqrt(np.mean(cells(R, m)[np.isfinite(cells(R, m))] ** 2))
        a.set_title(f'LED {c}, {nm}\n±{v} DN/s; sky-cell rms {rms_sky:.3f} DN/s', fontsize=9)
        print(f'{c} {nm}: sky-cell rms {rms_sky:.4f}', flush=True)
fig.suptitle('Abell cluster, SCA 2 p1: on − off − k·P with three pedestal maps (smoothed σ=4 px)')
fig.tight_layout(); fig.savefig(f'{fd}/dither_pedestal_maps.png', dpi=90); plt.close(fig)

# residual of galaxy pixels vs lamp-off rate per method
s = S1[ys, xs]; mm = mask1[ys, xs]
edges = np.geomspace(0.3, 100, 14)
fig, ax = plt.subplots(1, 3, figsize=(18, 5.2), sharey=True)
for i, nm in enumerate(['A: poly deg 4, p1', 'B: 64-px cells, p1', 'C: 64-px cells, p1+p2+p3']):
    for j, c in enumerate(LEV):
        R = res[(c, nm)]; xm, ym = [], []
        for lo, hi in zip(edges[:-1], edges[1:]):
            q = mm & (s >= lo) & (s < hi) & np.isfinite(R)
            if q.sum() > 50: xm.append(np.median(s[q])); ym.append(np.median(R[q]))
        ax[i].plot(xm, ym, 'o-', color=f'C{j}', label=f'LED {c}')
    ax[i].axhline(0, color='k', lw=.8); ax[i].set(xscale='log', title=nm, xlabel='lamp-off rate above sky (DN/s/px)'); ax[i].grid(alpha=.3)
ax[0].set_ylabel('median on − off − kP in the cluster (DN/s)'); ax[0].legend()
fig.suptitle('Cluster source pixels: does a pedestal from the other dithers remove the offset?')
fig.tight_layout(); fig.savefig(f'{fd}/dither_pedestal_resid_vs_rate.png', dpi=110); plt.close(fig)
