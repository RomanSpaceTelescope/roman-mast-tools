"""Plot + table for bg_methods_11umi.py output (NPZ prefix). Per feature: median over 2 arms x N exposures per
method; per-trace noise per radius (1.4826 MAD of traces - median); median cross-strip profile in band (Fourier
background subtracted) with its Gaussian, and off band."""
import sys, json, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import warnings; warnings.simplefilter('ignore', RuntimeWarning)
pre = sys.argv[1]
z = np.load(pre + '.npz'); meta = json.loads(str(z['meta'])); d = z['d']
METHODS = ['side', 'ring', 'fourier', 'fourier+opt', 'joint', 'fourier+opt+clip', 'joint+clip', 'fourier+opt+fill']
METHODS = [m for m in METHODS if f'A1__{m}' in z.files]
COL = dict(zip(['side', 'ring', 'fourier', 'fourier+opt', 'joint', 'fourier+opt+clip', 'joint+clip', 'fourier+opt+fill'], ['C0', 'C1', 'C4', 'C3', 'k', 'C2', 'C5', 'C6']))
K = {'A': 374.7, 'B': 590.4}; LO, HI = 1.13, 1.45
fig, ax = plt.subplots(2, 3, figsize=(17, 9), gridspec_kw=dict(width_ratios=[2.2, 1.4, 1]))
rows = []
for i, (f, arms) in enumerate([('A', ['A1', 'A2']), ('B', ['B1', 'B2'])]):
    r = z[f'{arms[0]}__r']; lam = r / K[f]
    a0, b0 = K[f] * LO, K[f] * HI; w = b0 - a0
    inb = (r > a0 + .1 * w) & (r < b0 - .1 * w)
    blue = (r > a0 - .25 * w) & (r < a0 - .04 * w); red = (r > b0 + .04 * w) & (r < b0 + .25 * w)
    for m in METHODS:
        T = np.vstack([z[f'{a}__{m}'] for a in arms])            # (2 N, n_r)
        med = np.nanmedian(T, 0)
        nz = 1.4826 * np.nanmedian(np.abs(T - med), 0)
        lev = np.nanmedian(med[inb]) - np.nanmedian(med[blue | red])
        per_exp = np.nanmean(T[:, inb], 1)                        # in-band mean per trace
        rows.append(dict(feature=f, method=m, level=lev, base_blue=np.nanmedian(med[blue]), base_red=np.nanmedian(med[red]),
                         noise_in=np.nanmedian(nz[inb]), noise_off=np.nanmedian(nz[blue | red]),
                         level_scatter_pct=100 * 1.4826 * np.nanmedian(np.abs(per_exp - np.nanmedian(per_exp))) / np.nanmedian(per_exp),
                         radii_lost=int((~np.isfinite(T)).all(0)[inb].sum()), snr_per_trace=lev / np.nanmedian(nz[inb])))
        ax[i, 0].plot(r, med, color=COL[m], lw=1.6 if 'clip' in m or m in ('fourier+opt', 'joint') else 1, label=m, alpha=.9)
        ax[i, 1].plot(r, nz, color=COL[m], lw=1.6 if 'clip' in m or m in ('fourier+opt', 'joint') else 1, label=m, alpha=.9)
    for a_ in ax[i, :2]:
        a_.axvline(a0, color='grey', ls=':'); a_.axvline(b0, color='grey', ls=':'); a_.axhline(0, color='grey', lw=.5)
        a_.set_xlabel('r from the star (px)')
    lv = [x['level'] for x in rows if x['feature'] == f and x['method'] == 'fourier'][0]
    ax[i, 0].set_ylim(-.25 * lv, 1.5 * lv); ax[i, 0].set_ylabel('DN/s per radial px')
    ax[i, 0].set_title(f'{f}: median over {len(arms)} arms × exposures', fontsize=10); ax[i, 0].legend(fontsize=7, ncol=4, loc='upper center')
    nzmax = max(np.nanpercentile(1.4826 * np.nanmedian(np.abs(np.vstack([z[f'{a}__side'] for a in arms]) - np.nanmedian(np.vstack([z[f'{a}__side'] for a in arms]), 0)), 0), 95), 1e-3)
    ax[i, 1].set_ylim(0, 1.6 * nzmax); ax[i, 1].set_ylabel('noise per trace (DN/s per radial px)')
    ax[i, 1].set_title(f'{f}: scatter of single traces about the median', fontsize=10)
    for a, ls in zip(arms, ['-', '--']):
        p, po, sg = z[f'{a}__prof'], z[f'{a}__prof_off'], meta[a]['sigma']
        g = np.exp(-.5 * (d / sg) ** 2); g *= np.nansum(p[np.abs(d) <= 6]) / g[np.abs(d) <= 6].sum()
        ax[i, 2].plot(d, p, 'C3' + ls, lw=1.3, label=f'{a} in band (σ {sg:.2f} px)')
        ax[i, 2].plot(d, g, color='grey', ls=ls, lw=.8)
        ax[i, 2].plot(d, po, 'C0' + ls, lw=1, label=f'{a} off band')
    for x_ in (5, 8, 12): ax[i, 2].axvspan(-x_, x_, color='grey', alpha=.05, lw=0)
    ax[i, 2].axhline(0, color='grey', lw=.5); ax[i, 2].set_xlabel('d across the strip, from the fitted trace (px)')
    ax[i, 2].set_ylabel('DN/s per px (Fourier background off)'); ax[i, 2].legend(fontsize=7)
    ax[i, 2].set_title(f'{f}: median cross-strip profile; shading = ±5, ±8, ±12 px', fontsize=10)
    yl = np.nanmax(p) * 1.15; ax[i, 2].set_ylim(-.12 * yl, yl)
fig.suptitle(f'11 UMi, F129: background + extraction methods ({T.shape[0] // 2} exposures). '
             'side/ring/fourier = background, box sum |d| ≤ 5; fourier+opt = Gaussian optimal extraction; '
             'joint = Gaussian + line fitted together, line smoothed along r', fontsize=10)
fig.tight_layout(); fig.savefig(pre + '.png', dpi=105)
t = pd.DataFrame(rows); t.to_csv(pre + '.csv', index=False)
print(t.round(4).to_string(index=False)); print('wrote', pre + '.png')
