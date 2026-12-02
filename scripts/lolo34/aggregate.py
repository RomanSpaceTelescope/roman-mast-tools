"""Aggregate roman-lolo fit.json of program 1024 pass 34 (18 SCAs x 3 pointings).
usage: python scripts/lolo34/aggregate.py RUN_DIR OUT_DIR"""
import json, glob, os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

run, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
U, LV = [], []
for f in sorted(glob.glob(f'{run}/0102406034001002001_f106_p*/sca_*/fit.json')):
    d = json.load(open(f))
    p = int(d['set'][-1]); s = d['sca']
    ef = {e['exposure']: e for e in d['exposure_flux']}
    row = dict(sca=s, p=p)
    for m in ('star', 'pixel'):
        row[f'a_{m}'] = d['joint'][m]['alpha']; row[f'e_{m}'] = d['joint'][m]['alpha_err']
        row[f'chi2_{m}'] = d['joint'][m]['chi2r']
        for o in ('1', '2'):
            row[f'a_{m}_off{o}'] = d['off_exposure_fits'][o]['joint'][m]['alpha']
    row['off2_pct'] = ef['off_2']['bright_pct']; row['off2_pct_err'] = ef['off_2']['bright_pct_err']
    U.append(row)
    for j, l in enumerate(d['levels']):
        c = l['counts']
        LV.append(dict(sca=s, p=p, counts=c, P=l['P_median'],
                       a_star=l['star']['alpha'], e_star=l['star']['alpha_err'],
                       a_pix=l['pixel']['alpha'], e_pix=l['pixel']['alpha_err'],
                       k_star=d['joint']['star']['k'][j], k_pix=d['joint']['pixel']['k'][j],
                       sx=l.get('shift_x', np.nan), sy=l.get('shift_y', np.nan),
                       width=l.get('width_change', np.nan),
                       flux1=ef.get(f'on{c}_1', {}).get('bright_pct', np.nan),
                       flux2=ef.get(f'on{c}_2', {}).get('bright_pct', np.nan)))
u = pd.DataFrame(U); lv = pd.DataFrame(LV)
u.to_csv(f'{out}/units.csv', index=False); lv.to_csv(f'{out}/levels.csv', index=False)
print(len(u), 'units')
w = lambda a, e: (np.sum(a / e**2) / np.sum(1 / e**2), np.sum(1 / e**2) ** -0.5)
for m in ('star', 'pixel'):
    print(m, 'median', u[f'a_{m}'].median().__round__(5), 'rms', u[f'a_{m}'].std().__round__(5),
          'median err', u[f'e_{m}'].median().__round__(5))
    for p in (1, 2, 3):
        g = u[u.p == p]; print('  p', p, 'median', g[f'a_{m}'].median().__round__(5), 'rms', g[f'a_{m}'].std().__round__(5))
print('off2-off1 bright flux pct by pointing:\n', u.groupby('p').off2_pct.describe()[['mean', 'std', 'min', 'max']].round(3))
for m in ('star', 'pixel'):
    du = u[f'a_{m}_off2'] - u[f'a_{m}_off1']
    r = np.corrcoef(u.off2_pct, du)[0, 1]
    print(m, 'alpha(off2)-alpha(off1) median', du.median().__round__(4), 'corr with off2 flux pct', round(r, 3))
    sl = np.polyfit(u.off2_pct, du, 1); print('   slope d(alpha)/d(off2 pct)', sl.round(5))
# SCA-to-SCA vs pointing-to-pointing decomposition (two-way)
for m in ('star', 'pixel'):
    t = u.pivot(index='sca', columns='p', values=f'a_{m}')
    sca_mean = t.mean(1); p_mean = t.mean(0); resid = t.sub(sca_mean, 0).sub(p_mean - p_mean.mean(), 1)
    print(m, 'pointing means', p_mean.round(5).tolist(), 'SCA-mean rms', sca_mean.std().__round__(5),
          'resid rms', round(float(np.sqrt((resid.values**2).mean())),5))
lvs = lv.groupby('counts')[['a_star', 'a_pix', 'sx', 'sy', 'width', 'flux1', 'flux2']].median()
print(lvs.round(5))

# ---------- figures
C = {1: '#1f77b4', 2: '#d62728', 3: '#2ca02c'}
fig, ax = plt.subplots(1, 2, figsize=(14, 4.8), sharey=True)
for a, m in zip(ax, ('star', 'pixel')):
    for p in (1, 2, 3):
        g = u[u.p == p]
        a.errorbar(g.sca + (p - 2) * 0.22, g[f'a_{m}'], g[f'e_{m}'], fmt='o', ms=4, color=C[p], label=f'pointing {p}')
    a.axhline(1, color='0.5', lw=.8); a.set_xticks(range(1, 19)); a.grid(alpha=.3)
    a.set(xlabel='SCA', title=f'{m} mode: joint α per SCA and pointing')
ax[0].set_ylabel('α (1 = linear)'); ax[0].legend()
fig.suptitle('Program 1024 pass 34, F106: count-rate non-linearity α, all 54 units'); fig.tight_layout()
fig.savefig(f'{out}/alpha_all_units.png', dpi=110)

fig, ax = plt.subplots(1, 2, figsize=(13, 5))
for a, m in zip(ax, ('star', 'pixel')):
    du = u[f'a_{m}_off2'] - u[f'a_{m}_off1']
    for p in (1, 2, 3):
        g = u.p == p
        a.scatter(u.off2_pct[g], du[g], color=C[p], label=f'p{p}', s=22)
    sl = np.polyfit(u.off2_pct, du, 1); xx = np.linspace(u.off2_pct.min(), u.off2_pct.max(), 10)
    a.plot(xx, np.polyval(sl, xx), 'k--', lw=1, label=f'slope {sl[0]:.4f} per %')
    a.axhline(0, color='.5', lw=.8); a.axvline(0, color='.5', lw=.8); a.grid(alpha=.3)
    a.set(xlabel='lamp-off exp 2 vs exp 1: bright-star flux (%)', ylabel='α(ref = off 2) − α(ref = off 1)',
          title=f'{m} mode: α depends on which lamp-off you subtract')
    a.legend(fontsize=8)
fig.tight_layout(); fig.savefig(f'{out}/alpha_vs_offref.png', dpi=110)

fig, ax = plt.subplots(2, 3, figsize=(16, 8.5))
for i, (c, lab) in enumerate((('a_star', 'star α per level'), ('a_pix', 'pixel α per level'), ('sy', 'mean star shift y (px)'))):
    for j, p in enumerate((1, 2, 3)):
        pass
    a = ax[0, i]
    for (s, p), g in lv.groupby(['sca', 'p']):
        a.plot(g.counts, g[c], '-', color=C[p], alpha=.25, lw=.8)
    med = lv.groupby(['p', 'counts'])[c].median().unstack(0)
    for p in (1, 2, 3):
        a.plot(med.index, med[p], 'o-', color=C[p], lw=2.5, label=f'p{p} median of 18 SCAs')
    a.set(xscale='log', xlabel='LED counts', title=lab); a.grid(alpha=.3)
    if c != 'sy': a.axhline(1, color='k', lw=.6)
ax[0, 0].legend(fontsize=8)
for i, (c, lab) in enumerate((('sx', 'mean star shift x (px)'), ('width', 'star width change (frac)'), ('flux1', 'bright-star flux, on exp 1 vs off 1 (%)'))):
    a = ax[1, i]
    for (s, p), g in lv.groupby(['sca', 'p']):
        a.plot(g.counts, g[c], '-', color=C[p], alpha=.25, lw=.8)
    med = lv.groupby(['p', 'counts'])[c].median().unstack(0)
    for p in (1, 2, 3):
        a.plot(med.index, med[p], 'o-', color=C[p], lw=2.5)
    a.set(xscale='log', xlabel='LED counts', title=lab); a.grid(alpha=.3)
fig.suptitle('Per lamp level, all 54 units (thin: one SCA, thick: median per pointing)'); fig.tight_layout()
fig.savefig(f'{out}/per_level_all.png', dpi=110)

fig, ax = plt.subplots(figsize=(6, 5.5))
for p in (1, 2, 3):
    g = u[u.p == p]; ax.errorbar(g.a_pixel, g.a_star, g.e_star, g.e_pixel, fmt='o', color=C[p], ms=4, label=f'p{p}')
ax.plot([.993, 1.004], [.993, 1.004], 'k:', lw=1); ax.grid(alpha=.3)
ax.set(xlabel='pixel-mode α', ylabel='star-mode α', title='two estimators, 54 units'); ax.legend()
fig.tight_layout(); fig.savefig(f'{out}/star_vs_pixel.png', dpi=110)
