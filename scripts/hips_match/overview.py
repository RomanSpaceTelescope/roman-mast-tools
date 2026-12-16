"""Side-by-side: pro composite vs our three filters, sampled on one TAN grid."""
import sys; sys.path.insert(0, '/home/mrizzo/roman-mast-tools/scripts/hips_match')
from common import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
ra0, dec0, fov, npx, o = [float(v) for v in sys.argv[1:5]] + [int(sys.argv[5])]
out = sys.argv[6]
r, d, w = tan_grid(ra0, dec0, fov, int(npx))
rd = {'pro': read_pro, **{f: (lambda f: lambda o, n: read_ours(f, o, n))(f) for f in OURS}}
S = sample(r, d, o, rd)
np.savez_compressed(out.replace('.png', '.npz'), **{k: v for k, v in S.items() if v is not None})
plt.rcParams['font.family'] = 'serif'
fig, ax = plt.subplots(1, 1 + len(OURS), figsize=(5 * (1 + len(OURS)), 5.5))
ax[0].imshow(S['pro'][..., :3].astype(np.uint8), origin='lower'); ax[0].set_title('pro composite')
for a, f in zip(ax[1:], OURS):
    v = S[f]; lo, hi = np.nanpercentile(v, [5, 99.5])
    a.imshow(np.arcsinh((v-lo)/(hi-lo)*10)/np.arcsinh(10), origin='lower', cmap='gray', vmin=0, vmax=1); a.set_title(f'ours {f} (asinh)')
for a in ax: a.set_xticks([]); a.set_yticks([])
fig.tight_layout(); fig.savefig(out, dpi=90)
