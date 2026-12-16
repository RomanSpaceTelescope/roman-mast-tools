"""Render pro vs our data with a fitted model (fit.py json) on one TAN grid, plus |difference|."""
import sys, json; sys.path.insert(0, '/home/mrizzo/roman-mast-tools/scripts/hips_match')
from common import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fitj = json.load(open(sys.argv[1])); ra0, dec0, fov, npx = map(float, sys.argv[2:6]); o = int(sys.argv[6]); out = sys.argv[7]
title = sys.argv[8] if len(sys.argv) > 8 else ''
r, d, w = tan_grid(ra0, dec0, fov, int(npx))
fs = fitj['filters']
S = sample(r, d, o, {'pro': read_pro, **{f: (lambda f: lambda o, n: read_ours(f, o, n))(f) for f in fs}})
lo, hi, a, M = [np.array(fitj[k]) for k in ('lo', 'hi', 'a', 'M')]
X = np.stack([S[f] for f in fs], -1)
x = np.clip((X - lo) / (hi - lo), 0, 1); y = np.log10(a * x + 1) / np.log10(a)
ours = np.clip(y @ M.T, 0, 1)
if fitj.get('sat', 1) != 1:
    from fit_look import look; sh = ours.shape; ours = look(ours.reshape(-1, 3), fitj['sat'], fitj['floor']).reshape(sh)
ours[~np.all(np.isfinite(X), -1)] = 0
pro = np.nan_to_num(S['pro'][..., :3]) / 255
plt.rcParams['font.family'] = 'serif'
fig, ax = plt.subplots(1, 3, figsize=(18, 6.3))
ax[0].imshow(pro, origin='lower'); ax[0].set_title('professional composite')
ax[1].imshow(ours, origin='lower'); ax[1].set_title('ours, fitted Pixel Clarity colours')
dd = (ours - pro).mean(-1) * 255; ok = np.all(np.isfinite(X), -1) & (S['pro'][..., 3] == 255)
im = ax[2].imshow(np.where(ok, dd, np.nan), origin='lower', cmap='RdBu_r', vmin=-40, vmax=40)
ax[2].set_title(f'ours − pro (mean of RGB, 8-bit); median |Δ| = {np.nanmedian(np.abs(dd[ok])):.1f}')
plt.colorbar(im, ax=ax[2], fraction=.046)
for A in ax: A.set_xticks([]); A.set_yticks([])
fig.suptitle(f'{title}  RA {ra0:.4f} Dec {dec0:.4f}, {fov*60:.1f}′ field, HiPS order {o}')
fig.tight_layout(); fig.savefig(out, dpi=80)
