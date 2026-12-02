"""Is the star-peak roll-off at high Q brighter-fatter (flux moves to neighbours) or a linearity residual (flux lost)?

usage: python scripts/lolo34/bfe_conservation.py OUT.png PIX_DIR [LEVELS]
PIX_DIR/pix_??.npz from diffs_pixels.py extract: cut (n_exp, n_star, 7, 7, n_diff) rates per difference, t_mid (n_exp, n_diff+1).
Per star and exposure (LEVELS = lamp counts to use, default 0,60 = lamp off + faintest lamp):
  background b_i = median of the 24 border pixels of the 7x7 stamp, per difference; subtracted from all pixels.
  components per difference: peak (centre), side (4), corner (4), ring 5x5-3x3 (16), box3 (3x3 sum), box7 (7x7 sum - 49 b).
  each component normalised: c_i / mean(c_3..end) - 1 (same as the flat superpixel test).
  x = Q of the peak pixel at mid-difference (accumulated, background included).
Median per bin of peak Q, stars with any NaN dropped.
"""
import sys, os, glob
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from diffs_pixels import accumulated
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
out, pdir = sys.argv[1:3]
lv = [int(v) for v in (sys.argv[3] if len(sys.argv) > 3 else '0,60').split(',')]
H = 3
yy, xx = np.mgrid[-H:H + 1, -H:H + 1]; r = np.maximum(abs(yy), abs(xx))
M = {'peak': (yy == 0) & (xx == 0), 'side': (abs(yy) + abs(xx) == 1), 'corner': (abs(yy) == 1) & (abs(xx) == 1),
     'ring 5x5-3x3': r == 2, 'box 3x3': r <= 1, 'box 7x7': r <= 3}
border = r == 3
X, Y = [], {k: [] for k in M}
for f in sorted(glob.glob(os.path.join(pdir, 'pix_*.npz'))):
    p = np.load(f)
    for k in np.nonzero(np.isin(p['counts'], lv))[0]:
        c = p['cut'][k].astype(float)                      # (ns, 7, 7, nd)
        ok = np.isfinite(c).all((1, 2, 3)); c = c[ok]
        b = np.median(c[:, border, :], 1)                  # (ns, nd)
        pk = c[:, H, H, :]
        X.append(accumulated(pk, p['t_mid'][k]))
        cs = c - b[:, None, None, :]
        for name, m in M.items():
            v = cs[:, m, :].sum(1)
            Y[name].append(v / v[:, 2:].mean(1, keepdims=True) - 1)
X = np.concatenate(X); Y = {k: np.concatenate(v) for k, v in Y.items()}
# keep stars with a well-measured box: positive mean in every component
good = np.all([np.isfinite(v).all(1) for v in Y.values()], 0)
X = X[good]; Y = {k: v[good] for k, v in Y.items()}
QB = np.logspace(3, 5, 17); qc = np.sqrt(QB[1:] * QB[:-1])
ib = np.digitize(X, QB) - 1
fig, axs = plt.subplots(1, 2, figsize=(16, 5.8))
print(f'{good.sum()} star-exposures, lamp levels {lv}')
print('peak Q   ', ' '.join(f'{v:7.0f}' for v in qc))
res = {}
for j, (name, v) in enumerate(Y.items()):
    med = np.full(len(qc), np.nan); n = np.zeros(len(qc), int); err = med.copy()
    for k in range(len(qc)):
        s = v[ib == k]; n[k] = s.size
        if s.size >= 30:
            med[k] = np.median(s); err[k] = 1.2533 * s.std() / np.sqrt(s.size)
    res[name] = med
    print(f'{name:13s}', ' '.join('      .' if not np.isfinite(m) else f'{100*m:+7.2f}' for m in med))
    ax = axs[0] if name in ('peak', 'side', 'corner', 'ring 5x5-3x3') else axs[1]
    ax.errorbar(qc, 100 * med, 100 * err, fmt='o-', ms=4, capsize=2, color=f'C{j}', label=name)
print('n        ', ' '.join(f'{v:7d}' for v in n))
for a, t in zip(axs, ['single pixels / rings: does the peak lose what the neighbours gain?',
                      'box totals: is flux conserved? (flat = brighter-fatter, falling = linearity residual)']):
    a.set_xscale('log'); a.grid(alpha=.3, which='both', lw=.4); a.axhline(0, color='k', lw=.6)
    a.set_xlabel('charge in the PEAK pixel at mid-difference (DN)'); a.set_ylabel('rate / mean(diffs 3..end) - 1 (%)')
    a.set_title(t, fontsize=10); a.legend(fontsize=8); a.set_ylim(-12, 6)
fig.suptitle(f'LOLO pass 27 F106, 18 SCAs, lamp counts {lv}: star stamps per consecutive difference (background = stamp border)')
fig.tight_layout(); fig.savefig(out, dpi=110)
import json; json.dump({'Q_peak': qc.round(0).tolist(), **{k: np.round(100 * v, 3).tolist() for k, v in res.items()}, 'n': n.tolist()},
                       open(out.replace('.png', '.json'), 'w'), indent=1)
