"""Count-rate ratio (measured / CALSPEC synthetic) per SCA, one panel per filter."""
import sys, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
src, out = sys.argv[1], sys.argv[2]
d = pd.read_csv(src)
d = d[(d.table != 'none') & (d.exp_start >= '2026-10-01')].dropna(subset=['dmag_model'])
d = d[d.dmag_model.abs() < 0.6]                       # drops the wrong 1093 matches
d['ratio'] = 10 ** (-0.4 * d.dmag_model)
colors = {'WD1657+343': '#1a9a1a', 'WDFS1557+55': '#17b5b5', 'SNAP-2': '#e000e0', 'NGC2506-G31': 'k',
          'WD1057+719': '#e08000', 'WDFS0458-56': '#3060e0'}
filters = ['F062', 'F087', 'F106', 'F129', 'F146', 'F158', 'F184', 'F213']
fig, axes = plt.subplots(8, 1, figsize=(15, 30), sharex=True)
for ax, f in zip(axes, filters):
    g = d[d['filter'] == f]
    for k, (name, c) in enumerate(colors.items()):
        s = g[g.standard == name].groupby('sca').ratio
        if not len(s.size()):
            continue
        m, e, n = s.median(), s.std(), s.size()
        x = m.index + (k - 2.5) * 0.06
        ax.errorbar(x, m, yerr=e / np.sqrt(n), fmt='o', color=c, ms=7, lw=1, label=name)
    ax.set_ylabel(f'Count rate ratio ({f})', fontweight='bold')
    ax.grid(color='0.7', lw=0.6); ax.set_xticks(range(1, 19)); ax.set_xlim(0.5, 18.5)
    ax.legend(loc='upper right', fontsize=10)
axes[-1].set_xlabel('WFI', fontweight='bold')
fig.suptitle('Roman / CALSPEC synthetic (model SED, per-SCA throughput), median of 4 exposures; error = std/sqrt(n)',
             fontsize=12)
fig.tight_layout(rect=(0, 0, 1, 0.995)); fig.savefig(out, dpi=110)
# one PNG per filter too
for f in filters:
    fig, ax = plt.subplots(figsize=(19, 7))
    g = d[d['filter'] == f]
    for k, (name, c) in enumerate(colors.items()):
        s = g[g.standard == name].groupby('sca').ratio
        if len(s.size()):
            ax.plot(s.median().index, s.median(), 'o', color=c, ms=8, label=name)
    ax.set_ylabel(f'Count Rate ratio ({f})', fontweight='bold'); ax.set_xlabel('WFI', fontweight='bold')
    ax.grid(color='0.7', lw=0.6); ax.set_xticks(range(1, 19)); ax.set_xlim(0.7, 18.3); ax.set_ylim(0.9, 1.4)
    ax.legend(loc='upper right'); fig.tight_layout(); fig.savefig(out.replace('.png', f'_{f}.png'), dpi=100); plt.close(fig)
