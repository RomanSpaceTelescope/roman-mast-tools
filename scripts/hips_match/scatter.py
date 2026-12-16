"""Pro 8-bit channel value vs our MJy/sr per filter, all overlapping pixels at one order."""
import sys; sys.path.insert(0, '/home/mrizzo/roman-mast-tools/scripts/hips_match')
from common import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
o = int(sys.argv[1]); out = sys.argv[2]
from roman_hips import tile_lonlat
P, X, RA, DE = [], {f: [] for f in OURS}, [], []
for n in pro_tiles(o):
    p = read_pro(o, n); d = {f: read_ours(f, o, n) for f in OURS}
    if any(v is None for v in d.values()): continue
    ok = (p[..., 3] == 255) & np.all([np.isfinite(v) for v in d.values()], 0)
    ra, de = tile_lonlat(o, n); RA.append(ra[ok]); DE.append(de[ok])
    P.append(p[ok][:, :3]); [X[f].append(d[f][ok]) for f in OURS]
P = np.concatenate(P); X = {f: np.concatenate(v) for f, v in X.items()}
RA = np.concatenate(RA); DE = np.concatenate(DE)
np.savez_compressed(out.replace('.png', '.npz'), pro=P, ra=RA, dec=DE, **X)
print('N pixels', len(P))
rk = lambda v: np.argsort(np.argsort(v))
plt.rcParams['font.family'] = 'serif'
fig, ax = plt.subplots(3, len(OURS), figsize=(4.5 * len(OURS), 12), sharey=True)
for i, c in enumerate('RGB'):
    for k, f in enumerate(OURS):
        x = X[f]; sky = np.median(x)
        a = ax[i, k]; a.hexbin(np.log10(np.clip(x - sky, 1e-4, None)), P[:, i], gridsize=150, bins='log', cmap='viridis')
        a.set_xlabel(f'log10({f} − sky) [MJy/sr]  (sky={sky:.3g})'); a.set_ylabel(f'pro {c}')
        g = x - sky > 1e-3
        a.set_title(f'{c} vs {f}: Spearman ρ={np.corrcoef(rk(x[g]), rk(P[g, i]))[0,1]:.3f}')
fig.tight_layout(); fig.savefig(out, dpi=80)
