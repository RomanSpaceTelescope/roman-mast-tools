"""Money plots for the 1084 coverage study (run after coverage.py)."""
import json, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif'})
P = 's3-nexus/01084/mosaics_selfcal/'; OUT = 'notes/figures/cov1084/'
F = {'F087': 'F087_n12', 'F106': 'F106_n12', 'F129': 'F129_n36', 'F158': 'F158_n185', 'F184': 'F184_n84'}
B = 24; PIX = 0.11 * B / 60.
N = {k: np.nan_to_num(np.load(f'{P}filter_{v}/{v}_nexp_bin24.npy')) for k, v in F.items()}
J = json.load(open(OUT + 'coverage_1084.json')); good = np.load(OUT + '_good.npy')
ny, nx = good.shape; ext = [0, nx * PIX, 0, ny * PIX]
fp = pd.read_csv(f'{P}filter_F158_n185/mosaic_footprint.csv')
polys = [g[['x', 'y']].values / B for _, g in fp.groupby('sca')]; c0 = np.vstack(polys).mean(0)
def outline(ax, cx, cy, ang, **kw):
    t = np.radians(ang); R = np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])
    for p in polys:
        q = ((p - c0) @ R.T + [cx, cy]) * PIX; q = np.vstack([q, q[:1]]); ax.plot(q[:, 0], q[:, 1], **kw)
ys, xs = np.where(N['F158'] > 0); pad = 20
lim = dict(x=((xs.min() - pad) * PIX, (xs.max() + pad) * PIX), y=((ys.min() - pad) * PIX, (ys.max() + pad) * PIX))
def frame(ax):
    ax.set_xlim(*lim['x']); ax.set_ylim(*lim['y']); ax.set_aspect('equal')
    ax.set_xlabel('mosaic x [arcmin]'); ax.set_ylabel('mosaic y [arcmin]')
# 1) per-filter depth maps
fig, axs = plt.subplots(1, 5, figsize=(22, 5), constrained_layout=True)
for ax, k in zip(axs, F):
    v = np.where(N[k] > 0, N[k], np.nan)
    im = ax.imshow(v, origin='lower', extent=ext, cmap='viridis', interpolation='nearest')
    ax.contour(good, [0.5], colors='w', linewidths=0.8, extent=ext)
    frame(ax); ax.set_title(f'{k}: {np.sum(N[k] > 0) * PIX**2:.0f} arcmin$^2$')
    fig.colorbar(im, ax=ax, shrink=0.8, label='N exposures')
fig.suptitle('PID 1084 depth per filter (white = F158 & F184 "good" region)')
fig.savefig(OUT + 'nexp_per_filter.png', dpi=130); plt.close(fig)
# 2) overlap map: how many filters cover each pixel, + which are missing in good region
nall = sum((N[k] > 0).astype(int) for k in F)
fig, axs = plt.subplots(1, 2, figsize=(15, 6.5), constrained_layout=True)
cm = ListedColormap(['#ffffff', '#fde0c5', '#facba6', '#f59e72', '#e15f41', '#7a1e1e'])
im = axs[0].imshow(np.where(nall > 0, nall, np.nan), origin='lower', extent=ext, cmap=cm, vmin=0.5, vmax=5.5, interpolation='nearest')
axs[0].contour(good, [0.5], colors='k', linewidths=1, extent=ext); frame(axs[0])
fig.colorbar(im, ax=axs[0], ticks=range(1, 6), label='number of filters with data')
axs[0].set_title(f'Filter overlap (black = good F158&F184, {J["stats"]["good_area_arcmin2"]:.0f} arcmin$^2$)')
code = np.zeros_like(nall)  # inside good region: which of the 3 short filters are missing
code = sum((N[k] == 0).astype(int) for k in ['F087', 'F106', 'F129'])
lab = {0: 'F087, F106, F129 all present', 1: 'one of them missing', 2: 'two missing', 3: 'all three missing'}
cm2 = ListedColormap(['#2a9d8f', '#e9c46a', '#f4a261', '#c1121f'])
axs[1].imshow(np.where(good, code, np.nan), origin='lower', extent=ext, cmap=cm2, vmin=-0.5, vmax=3.5, interpolation='nearest')
axs[1].contour(N['F158'] > 0, [0.5], colors='0.5', linewidths=0.6, extent=ext); frame(axs[1])
A = PIX**2
for c, col in enumerate(cm2.colors):
    axs[1].plot([], [], 's', color=col, ms=10, label=f'{lab[c]} ({np.sum(good & (code == c)) * A:.0f} arcmin$^2$)')
axs[1].plot([], [], '-', color='0.5', lw=0.8, label='F158 coverage edge (NEXP ≥ 1, incl. shallow outer pointings)')
axs[1].legend(loc='lower left', fontsize=9, framealpha=0.9); axs[1].set_title('Inside the good F158&F184 region: what is missing')
fig.savefig(OUT + 'overlap_gaps.png', dpi=130); plt.close(fig)
# 3) money plot: greedy pointings + cumulative coverage
fig = plt.figure(figsize=(22, 6.5), constrained_layout=True); gs = fig.add_gridspec(1, 4, width_ratios=[1, 1, 1, 0.8])
cols = {'F087': '#1f77b4', 'F106': '#9467bd', 'F129': '#2ca02c'}
for i, k in enumerate(['F087', 'F106', 'F129']):
    ax = fig.add_subplot(gs[i]); need = good & ~(N[k] > 0)
    ax.imshow(np.where(good, np.where(need, 1, 0), np.nan), origin='lower', extent=ext,
              cmap=ListedColormap(['#d9d9d9', '#f4a261']), vmin=-0.5, vmax=1.5, interpolation='nearest')
    for n, d in enumerate(J['greedy'][k][:4]):
        outline(ax, d['cx'], d['cy'], d['ang'], color=cols[k], lw=1.2 if n else 2, alpha=1 if n == 0 else 0.6)
        ax.text(d['cx'] * PIX, d['cy'] * PIX, str(n + 1), color=cols[k], fontsize=16, weight='bold', ha='center', va='center')
    frame(ax); ax.set_title(f'{k}: top 4 pointings\norange = good F158&F184 sky with no {k}')
ax = fig.add_subplot(gs[3])
for k in ['F087', 'F106', 'F129']:
    f = [J['stats'][k]['frac_of_good']] + [d['frac_good'] for d in J['greedy'][k]]
    ax.plot(range(len(f)), np.array(f) * 100, 'o-', color=cols[k], label=k)
ax.set_xlabel('added WFI pointings (each ≥1 exposure)'); ax.set_ylabel('% of good F158&F184 area covered')
ax.grid(alpha=0.3); ax.legend(); ax.set_ylim(0, 102); ax.set_title('Return per extra pointing')
fig.savefig(OUT + 'money_next_pointings.png', dpi=130); plt.close(fig)
print('ok')
