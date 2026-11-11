"""Hold-out test: shared shape (per-filter amplitude) vs one shape per filter. Checkerboard of 16x16-block cells."""
import numpy as np, sys
from numpy.polynomial import legendre as L
import os
D = os.environ.get('FLATTEN_D', '/mnt/roman-science-east-2/mrizzo/scratch3/mosaics/flatten_test')
F = ['F062', 'F106', 'F146', 'F158', 'F213']
bl = {f: np.load(f'{D}/blocks_{f}.npz') for f in F}
r = {}; 
for f in F: s = bl[f]['sky']; r[f] = s / np.nanmedian(s) - 1
ny, nx = r[F[0]].shape; yy, xx = np.mgrid[:ny, :nx]; u, v = 2*xx/(nx-1)-1, 2*yy/(ny-1)-1
good = np.all([np.isfinite(r[f]) & (bl[f]['frac'] > 0.25) for f in F], 0)
good &= np.hypot(xx - 0.47*nx, yy - 0.30*ny) > 40
# common outlier mask (sources): 3 sigma from a deg-3 own fit in any filter
def B(deg): 
    t = [(i, j) for i in range(deg+1) for j in range(deg+1-i) if i+j > 0]
    return np.stack([L.legval(u, np.eye(deg+1)[i]) * L.legval(v, np.eye(deg+1)[j]) for i, j in t], -1)
def fit_own(A, f, w):
    M = np.c_[A[w], np.ones(w.sum())]; x = np.linalg.lstsq(M, r[f][w], rcond=None)[0]; return A @ x[:-1] + x[-1]
A3 = B(3); w = good.copy()
for _ in range(5):
    bad = np.zeros_like(w)
    for f in F:
        res = r[f] - fit_own(A3, f, w); s = 1.4826*np.nanmedian(np.abs(res[w])); bad |= np.abs(res) > 3*s
    w = good & ~bad
def fit_shared(A, w):
    amp = np.ones(len(F)); nt = A.shape[-1]
    for _ in range(15):
        rows = []; rhs = []
        for k, f in enumerate(F):
            M = np.zeros((w.sum(), nt+len(F))); M[:, :nt] = amp[k]*A[w]; M[:, nt+k] = 1; rows.append(M); rhs.append(r[f][w])
        x = np.linalg.lstsq(np.vstack(rows), np.concatenate(rhs), rcond=None)[0]; P = A @ x[:nt]
        for k, f in enumerate(F): amp[k] = np.linalg.lstsq(np.c_[P[w], np.ones(w.sum())], r[f][w], rcond=None)[0][0]
    return {f: amp[k]*P + np.linalg.lstsq(np.c_[amp[k]*P[w], np.ones(w.sum())], r[f][w], rcond=None)[0] @ [0, 1] for k, f in enumerate(F)}
cell = ((yy // 16) + (xx // 16)) % 2
print('deg  model   ' + '  '.join(f'{f:>6}' for f in F) + '   (hold-out rms %, mean of both halves)')
for deg in (2, 3, 4, 5, 7):
    A = B(deg); out = {'shared': {f: [] for f in F}, 'own': {f: [] for f in F}}
    for h in (0, 1):
        tr, te = w & (cell == h), w & (cell != h)
        sh = fit_shared(A, tr)
        for f in F:
            out['shared'][f].append(np.std((r[f] - sh[f])[te]))
            out['own'][f].append(np.std((r[f] - fit_own(A, f, tr))[te]))
    for m in ('shared', 'own'):
        print(f'{deg:>3}  {m:7} ' + '  '.join(f'{100*np.mean(out[m][f]):6.3f}' for f in F))
# inside the excluded core: how much the models differ (they extrapolate there)
core = np.hypot(xx - 0.47*nx, yy - 0.30*ny) <= 40
print('\ninside the excluded core: model mean / range (%), shared vs own')
for deg in (3, 5, 7):
    A = B(deg); sh = fit_shared(A, w)
    for f in F:
        o = fit_own(A, f, w); d = (o - sh[f])[core]
        print(f'deg {deg} {f}: shared {100*np.mean(sh[f][core]):+5.2f}  own {100*np.mean(o[core]):+5.2f}  own-shared mean {100*d.mean():+5.2f} rng {100*d.min():+5.2f}..{100*d.max():+5.2f}')
