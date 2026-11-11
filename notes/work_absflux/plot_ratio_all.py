"""All filters: (1) 4x2 grid of per-filter panels like the F062 plot, (2) one panel, colour = filter (median over standards)."""
import sys, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
src, out = sys.argv[1], sys.argv[2]
d = pd.read_csv(src)
d = d[(d.table != 'none') & (d.exp_start >= '2026-10-01')].dropna(subset=['dmag_model'])
d = d[d.dmag_model.abs() < 0.6]
col = sys.argv[3] if len(sys.argv) > 3 else 'dmag_model'
d = d.dropna(subset=[col]); d['ratio'] = 10 ** (-0.4 * d[col])
colors = {'WD1657+343': '#1a9a1a', 'WDFS1557+55': '#17b5b5', 'SNAP-2': '#e000e0', 'NGC2506-G31': 'k',
          'WD1057+719': '#e08000', 'WDFS0458-56': '#3060e0'}
filters = ['F062', 'F087', 'F106', 'F129', 'F146', 'F158', 'F184', 'F213']
fig, axes = plt.subplots(4, 2, figsize=(20, 16), sharex=True, sharey=True)
for ax, f in zip(axes.T.ravel(), filters):
    g = d[d['filter'] == f]
    for name, c in colors.items():
        s = g[g.standard == name].groupby('sca').ratio.median()
        if len(s):
            ax.plot(s.index, s, 'o', color=c, ms=6, label=name)
    ax.text(0.01, 0.95, f, transform=ax.transAxes, fontweight='bold', fontsize=13, va='top')
    ax.grid(color='0.7', lw=0.6); ax.set_xticks(range(1, 19)); ax.set_xlim(0.7, 18.3); ax.set_ylim(0.9, 1.4)
for ax in axes[:, 0]:
    ax.set_ylabel('Count Rate ratio', fontweight='bold')
for ax in axes[-1]:
    ax.set_xlabel('WFI', fontweight='bold')
h, l = axes[0, 0].get_legend_handles_labels()
for ax in axes.ravel():
    for hh, ll in zip(*ax.get_legend_handles_labels()):
        if ll not in l: h.append(hh); l.append(ll)
fig.legend(h, l, loc='upper center', ncol=6, fontsize=12)
fig.tight_layout(rect=(0, 0, 1, 0.97)); fig.savefig(out.replace('.png', '_grid.png'), dpi=100); plt.close(fig)

cmap = plt.get_cmap('turbo')
fig, ax = plt.subplots(figsize=(19, 7))
per = d.groupby(['filter', 'sca', 'standard']).ratio.median()
for k, f in enumerate(filters):
    s = per.loc[f].groupby('sca')
    m, lo, hi = s.median(), s.min(), s.max()
    x = m.index + (k - 3.5) * 0.08
    ax.errorbar(x, m, yerr=[m - lo, hi - m], fmt='o', ms=7, lw=1, color=cmap(0.05 + 0.9 * k / 7), label=f)
ax.set_ylabel('Count Rate ratio (median over standards)', fontweight='bold'); ax.set_xlabel('WFI', fontweight='bold')
ax.grid(color='0.7', lw=0.6); ax.set_xticks(range(1, 19)); ax.set_xlim(0.5, 18.5); ax.set_ylim(0.9, 1.4)
ax.legend(loc='upper right', ncol=4)
ax.set_title('Roman / CALSPEC synthetic; bars = range over standards')
fig.tight_layout(); fig.savefig(out.replace('.png', '_filters.png'), dpi=100)
