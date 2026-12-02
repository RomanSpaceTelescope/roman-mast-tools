"""Near-bright-source veto for vetted candidates (note §8.3).  On a 61x61 cut-out of the all-plan-median epoch image,
find the brightest pixel within 2.5 < r <= 15 px of the candidate; ratio = that pixel / the candidate's peak
difference pixel (21x21 diff stamp).  near_star = ratio > NEAR_MAX: a source that bright changes its PSF wings with roll.
  python scripts/sn1084/near_star.py   -> events/vet_final.csv"""
import os, sys, numpy as np, pandas as pd
from astropy.io import fits
sys.path.insert(0, os.path.dirname(__file__)); from events import epoch_tile_paths
ROOT = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/transients'; R = f'{ROOT}/events'; NEAR_MAX = 20; H = 30
P = pd.read_csv(f'{R}/vet_l2_peak.csv'); z = np.load(f'{R}/stamps.npz'); st = {k: z[k] for k in z.files}
sidx = {c: i for i, c in enumerate(st['cid'])}; paths = epoch_tile_paths(ROOT)
cd = pd.read_csv(f'{R}/candidates.csv').set_index('cid')
yy, xx = np.mgrid[-H:H + 1, -H:H + 1]; rr = np.hypot(xx, yy); m = (rr > 2.5) & (rr <= 15)
out = []
for cid in P.cid[P.pk_ok == True]:
    c = cd.loc[cid]; X0, Y0 = int(c.tile[1:3]) * 4096, int(c.tile[4:6]) * 4096; ix, iy = int(round(c.x - X0)), int(round(c.y - Y0))
    cuts = []
    for p in paths:
        f = paths[p].get(c.tile)
        if f is None: continue
        with fits.open(f, memmap=True) as h:
            A = h[0].data; cut = np.full((2 * H + 1,) * 2, np.nan)   # NaN-padded at tile edges
            y0, y1, x0, x1 = max(iy - H, 0), min(iy + H + 1, A.shape[0]), max(ix - H, 0), min(ix + H + 1, A.shape[1])
            cut[y0 - (iy - H):y1 - (iy - H), x0 - (ix - H):x1 - (ix - H)] = A[y0:y1, x0:x1]; cuts.append(cut)
    img = np.nanmedian(cuts, axis=0); img -= np.nanmedian(img)
    pk = np.nanmax(st['stamps'][sidx[cid]][2].astype(float)[8:13, 8:13])
    k = np.nanargmax(np.where(m, img, -np.inf))
    out.append(dict(cid=cid, near_ratio=img.ravel()[k] / pk, near_dist=rr.ravel()[k]))
P = P.merge(pd.DataFrame(out), on='cid', how='left')
P['near_star'] = P.near_ratio > NEAR_MAX; P['final'] = (P.pk_ok == True) & ~P.near_star
P.to_csv(f'{R}/vet_final.csv', index=False)
v = P[P.pk_ok == True].sort_values('peak_snr', ascending=False)
print('peak-plan pass', len(v), '| near_star', int(v.near_star.sum()), '| FINAL', int(v.final.sum()))
print(v[['cid', 'ra', 'dec', 'peak_plan', 'peak_snr', 'peak_mag', 'near_ratio', 'near_dist', 'final']].round(2).to_string(index=False))
