"""Shared fractional sky shape across filters on roman-mosaic block-sky maps."""
import numpy as np, sys, json
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from numpy.polynomial import legendre as L
D = '/mnt/roman-science-east-2/mrizzo/scratch3/mosaics/flatten_test'
F = ['F062', 'F106', 'F146', 'F158', 'F213']
deg = int(sys.argv[1]) if len(sys.argv) > 1 else 3
excl = float(sys.argv[2]) if len(sys.argv) > 2 else 0     # exclusion radius (blocks) around the cluster
cen = None
rank1 = len(sys.argv) > 3 and sys.argv[3] == 'rank1'
bl = {f: np.load(f'{D}/blocks_{f}.npz') for f in F}
sky = {f: bl[f]['sky'] for f in F}; frac = {f: bl[f]['frac'] for f in F}
ny, nx = sky[F[0]].shape
yy, xx = np.mgrid[:ny, :nx]
u, v = 2 * xx / (nx - 1) - 1, 2 * yy / (ny - 1) - 1
terms = [(i, j) for i in range(deg + 1) for j in range(deg + 1 - i) if i + j > 0]
def basis(u, v):
    return np.stack([L.legval(u, np.eye(deg + 1)[i]) * L.legval(v, np.eye(deg + 1)[j]) for i, j in terms], -1)
A0 = basis(u, v)
r = {}
for f in F:
    m = np.nanmedian(sky[f]); r[f] = sky[f] / m - 1
good = np.all([np.isfinite(r[f]) & (frac[f] > 0.25) for f in F], 0)
if excl > 0:
        # cluster core (block units) from the F062 residual / RGB: BCG pair at ~(0.47, 0.30) of the grid
    cx, cy = (float(t) for t in (sys.argv[4] if len(sys.argv) > 4 else f'{0.47*nx},{0.30*ny}').split(','))
    cen = (cx, cy)
    good &= np.hypot(xx - cx, yy - cy) > excl
w = good.copy()
nf = len(F)
amp = np.ones(nf)
for it in range(12):
    # unknowns: shared P coefs + per-filter offset c_f
    rows, rhs = [], []
    for k, f in enumerate(F):
        Af = np.zeros((w.sum(), len(terms) + nf)); Af[:, :len(terms)] = amp[k] * A0[w]; Af[:, len(terms) + k] = 1
        rows.append(Af); rhs.append(r[f][w])
    A = np.vstack(rows); b = np.concatenate(rhs)
    x, *_ = np.linalg.lstsq(A, b, rcond=None)
    res = b - A @ x; s = 1.4826 * np.median(np.abs(res))
    bad = (np.abs(res) > 3 * s).reshape(nf, -1).any(0)
    wn = w.copy(); wn[np.nonzero(w)[0][bad], np.nonzero(w)[1][bad]] = False
    P = A0 @ x[:len(terms)]
    if rank1:
        for k, f in enumerate(F):
            M = np.c_[P[wn], np.ones(wn.sum())]; amp[k] = np.linalg.lstsq(M, r[f][wn], rcond=None)[0][0]
        amp /= np.exp(np.mean(np.log(np.abs(amp))))
    w = wn
P = A0 @ x[:len(terms)]
out = {'deg': deg, 'excl': excl, 'cen': cen, 'n_blocks': int(w.sum()), 'P_rng_pct': [float(np.nanpercentile(P[good], 1) * 100), float(np.nanpercentile(P[good], 99) * 100)]}
own = {}
for k, f in enumerate(F):
    rr = r[f] - x[len(terms) + k]
    xo, *_ = np.linalg.lstsq(np.c_[A0[w], np.ones(w.sum())], r[f][w], rcond=None)
    Po = A0 @ xo[:-1]
    own[f] = Po
    out[f] = dict(before_rms=float(np.std(rr[w]) * 100), after_shared=float(np.std((rr - amp[k] * P)[w]) * 100),
                  after_own=float(np.std((r[f] - xo[-1] - Po)[w]) * 100),
                  own_vs_shared_rms=float(np.std((Po - amp[k] * P)[good]) * 100), amp=float(amp[k]))
print(json.dumps(out, indent=1))
json.dump(out, open(f'{D}/fit_deg{deg}_ex{int(excl)}{"_r1" if rank1 else ""}.json', 'w'), indent=1)
np.savez(f'{D}/fit_deg{deg}_ex{int(excl)}{"_r1" if rank1 else ""}.npz', P=P, x=x, terms=terms, w=w, good=good, **{f'own_{f}': own[f] for f in F})
fig, ax = plt.subplots(3, 6, figsize=(24, 9))
for k, f in enumerate(F + ['P']):
    if f == 'P':
        for a, im, t in zip(ax[:, k], [P, np.where(w, 1, 0), np.nanmean([own[g] for g in F], 0) - P], ['shared P', 'blocks used', 'mean own - P']):
            a.imshow(im * (100 if t != 'blocks used' else 1), origin='lower', cmap='RdBu_r', vmin=-5 if t != 'blocks used' else 0, vmax=5 if t != 'blocks used' else 1); a.set_title(t)
        continue
    rr = r[f] - x[len(terms) + k]
    for a, im, t in zip(ax[:, k], [rr, rr - amp[k] * P, own[f] - amp[k] * P], ['before', 'after shared', 'own - shared']):
        a.imshow(np.where(good, im, np.nan) * 100, origin='lower', cmap='RdBu_r', vmin=-5, vmax=5); a.set_title(f'{f} {t} (%)')
for a in ax.flat: a.set_xticks([]); a.set_yticks([])
plt.tight_layout(); plt.savefig(f'{D}/fit_deg{deg}_ex{int(excl)}{"_r1" if rank1 else ""}.png', dpi=60)
