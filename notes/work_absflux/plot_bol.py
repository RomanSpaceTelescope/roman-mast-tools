"""Standards ratio per SCA in three stages: as delivered | × CRDS flat median | × flat median ÷ (BOL CBE / v8 in-band mean).
BOL CBE = observatory throughput incl. QE, photons from the sky to detected electrons (× π (2.37/2)² m²), as given 2026-11-04.
v8 in-band mean = mean of the v8 effective area where it is > half its peak, mean over the 18 SCAs, ÷ 4.412 m².
python -I notes/work_absflux/plot_bol.py FLATCORR_DETECTIONS_CSV EFFAREA_DIR OUT_PREFIX [ice_factor_column]"""
import os, sys
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import effarea_zp as E
src, eadir, out = sys.argv[1:4]
icecol = sys.argv[4] if len(sys.argv) > 4 else None
BOL = dict(F062=.46, F087=.59, F106=.63, F129=.61, F146=.64, F158=.63, F184=.60, F213=.57)
EOL = dict(F062=.42, F087=.54, F106=.58, F129=.56, F146=.59, F158=.58, F184=.55, F213=.53)
P = np.pi * (2.37 / 2) ** 2
ea = E.read_effarea(eadir)
v8 = {}
for f in BOL:
    m = []
    for s in range(1, 19):
        a = np.asarray(ea[s][1][f], float)
        m.append(a[a > 0.5 * a.max()].mean())
    v8[f] = np.mean(m) / P
d = pd.read_csv(src)
d['bol_over_v8'] = d['filter'].map(lambda f: BOL[f] / v8[f])
d['r_bol'] = d.r_after / d.bol_over_v8
stages = [('r_before', 'as delivered'), ('r_after', '× flat median'), ('r_bol', '× flat median ÷ BOL/v8')]
if icecol:
    d['r_bol_ice'] = d.r_bol / d[icecol]          # measured = true × P_ice → divide by P
    stages.append(('r_bol_ice', f'… ÷ ice ({icecol})'))
colors = {'WD1657+343': '#1a9a1a', 'WDFS1557+55': '#17b5b5', 'SNAP-2': '#e000e0', 'NGC2506-G31': 'k',
          'WD1057+719': '#e08000', 'WDFS0458-56': '#3060e0'}
filters = [f for f in BOL if f in set(d['filter'])]


def panel(ax, g, c, title):
    for name, cc in colors.items():
        s = g[g.standard == name].groupby('sca')[c].median()
        if len(s):
            ax.plot(s.index, s, 'o', color=cc, ms=5, label=name)
    m = g.groupby('sca')[c].median()
    ax.plot(m.index, m, '_', color='r', ms=14, mew=2, label='SCA median')
    ax.axhline(1, color='k', lw=0.8)
    ax.axhline(m.median(), color='r', lw=0.8, ls='--')
    rms = np.std(2.5 * np.log10(m)) * 1e3
    ax.text(0.01, 0.95, f'{title}: median {m.median():.3f}, SCA rms {rms:.0f} mmag', transform=ax.transAxes,
            fontweight='bold', fontsize=9, va='top')
    ax.grid(color='0.75', lw=0.5); ax.set_xticks(range(1, 19)); ax.set_xlim(0.6, 18.4)
    return m.median(), rms


rows = []
fig, axs = plt.subplots(len(filters), len(stages), figsize=(7.5 * len(stages), 3.0 * len(filters)), sharex=True, sharey=True)
for i, f in enumerate(filters):
    g = d[d['filter'] == f]
    row = dict(filter=f, v8_inband=round(v8[f], 4), bol=BOL[f], eol=EOL[f], bol_over_v8=round(BOL[f] / v8[f], 4))
    for j, (c, t) in enumerate(stages):
        med, rms = panel(axs[i, j], g, c, f'{f} {t}')
        row[f'median_{c}'] = round(med, 4); row[f'rms_mmag_{c}'] = round(rms, 1)
    axs[i, 0].set_ylabel('Roman / CALSPEC')
    rows.append(row)
axs[0, 0].set_ylim(0.85, 1.35)
for ax in axs[-1]: ax.set_xlabel('WFI')
axs[0, 0].legend(fontsize=7, ncol=4, loc='lower left')
fig.tight_layout(); fig.savefig(f'{out}_grid.png', dpi=80); plt.close(fig)

fig, ax = plt.subplots(figsize=(7, 4.5))      # median per filter vs wavelength, every stage
piv = dict(F062=0.62, F087=0.87, F106=1.06, F129=1.29, F146=1.46, F158=1.58, F184=1.84, F213=2.13)
for c, t in stages:
    ax.plot([piv[f] for f in filters], [r[f'median_{c}'] for r in rows], 'o-', label=t)
ax.axhline(1, color='k', lw=0.8)
ax.set(xlabel='filter pivot (µm)', ylabel='median Roman / CALSPEC', title='standards: grey level per filter')
for f in filters: ax.annotate(f, (piv[f], 0.99), fontsize=7, ha='center')
ax.legend(fontsize=8); ax.grid(color='0.8'); fig.tight_layout(); fig.savefig(f'{out}_levels.png', dpi=120)
pd.DataFrame(rows).to_csv(f'{out}_summary.csv', index=False)
print(pd.DataFrame(rows).to_string())
