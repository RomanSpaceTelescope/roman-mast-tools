"""Where does the mosaic sky dome come from? Per-input sky offsets from roman-mosaic
--sky overlap (mosaic_inputs.csv) vs position on the grid, per detector, per exposure.
usage: sky_offsets.py OUT.png MOSAIC_DIR [MOSAIC_DIR ...]"""
import sys, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'serif'
out, dirs = sys.argv[1], sys.argv[2:]
fig, ax = plt.subplots(2, len(dirs), figsize=(4.3 * len(dirs), 8), squeeze=False)
for k, d in enumerate(dirs):
    t = pd.read_csv(f'{d}/mosaic_inputs.csv'); t = t[t.used]; lab = d.rstrip('/').split('/')[-1]
    xc, yc = t.x0 + 2044, t.y0 + 2044; o = t.sky_offset.values
    # dome test: quadratic in input centre
    u = (xc - xc.mean()) / np.ptp(xc); v = (yc - yc.mean()) / np.ptp(yc)
    X = np.stack([np.ones_like(u), u, v, u*u, u*v, v*v], 1); c = np.linalg.lstsq(X, o, rcond=None)[0]
    quad = X[:, 3:] @ c[3:]; r2 = 1 - np.var(o - X @ c) / np.var(o)
    # detector-fixed test: fraction of offset variance explained by the SCA alone
    per = t.groupby('in_sca').sky_offset.transform('mean'); f_sca = 1 - np.var(o - per) / np.var(o)
    per_e = t.groupby(['visit_id', 'exposure']).sky_offset.transform('mean'); f_exp = 1 - np.var(o - per_e) / np.var(o)
    a = ax[0, k]; s = a.scatter(xc, yc, c=o, cmap='RdBu_r', s=40, vmin=-np.percentile(abs(o), 95), vmax=np.percentile(abs(o), 95))
    a.set_aspect('equal'); a.set_title(f'{lab}\nsky offset per input (MJy/sr)', fontsize=10); plt.colorbar(s, ax=a, fraction=.046)
    a = ax[1, k]; a.boxplot([t.sky_offset[t.in_sca == i] for i in range(1, 19)]); a.axhline(0, c='k', lw=.5)
    a.set_xlabel('SCA'); a.set_title(f'quad. part ptp {np.ptp(quad):.3g}, R² quad {r2:.2f}\nvar explained: by SCA {f_sca:.2f}, by exposure {f_exp:.2f}', fontsize=9)
    print(f'{lab}: offsets ptp {np.ptp(o):.3g} rms {o.std():.3g}; quadratic-in-position part ptp {np.ptp(quad):.3g} (R2 {r2:.2f}); '
          f'var explained by SCA {f_sca:.2f}, by exposure {f_exp:.2f}; n={len(t)}')
fig.tight_layout(); fig.savefig(out, dpi=80); print(out)
