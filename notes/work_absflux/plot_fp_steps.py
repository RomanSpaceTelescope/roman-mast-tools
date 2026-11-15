"""Focal-plane mini-mosaics of the standards residual (per-SCA median Roman/CALSPEC − 1, %) per filter (rows) after each step (columns):
as delivered | × flat median | ÷ BOL/v8 | ÷ ice (v3) | ÷ cog (per filter).
python -I notes/work_absflux/plot_fp_steps.py ICE_CSV BOL_SUMMARY COG_SUMMARY OUT_PNG [--no-cog]"""
import os, sys
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from roman_phot import _WFI_SCA_LAYOUT as L
ice, bol, cog, out = sys.argv[1:5]
no_cog = '--no-cog' in sys.argv[5:]
d = pd.read_csv(ice)
b = pd.read_csv(bol).set_index('filter').bol_over_v8
c = pd.read_csv(cog).set_index('filter').ee_ratio_vs_apcorr
d['s1'] = d.r_before
d['s2'] = d.r_after
d['s3'] = d.s2 / d['filter'].map(b)
d['s4'] = d.s3 / d.ice_P
d['s5'] = d.s4 / d['filter'].map(c)
steps = [('s1', 'as delivered'), ('s2', '× flat median'), ('s3', '÷ BOL/v8'), ('s4', '÷ ice (v3)'), ('s5', '÷ cog')]
if no_cog:
    steps = steps[:-1]
filters = ['F062', 'F087', 'F106', 'F129', 'F146', 'F158', 'F184', 'F213']
lim, w = 15.0, 40.88
norm, cm = plt.Normalize(-lim, lim), plt.get_cmap('RdBu_r')
xs = [-v[0] for v in L.values()]; ys = [v[1] for v in L.values()]
fig, axs = plt.subplots(len(filters), len(steps), figsize=(3.1 * len(steps), 2.05 * len(filters)))
for i, f in enumerate(filters):
    g = d[d['filter'] == f]
    for j, (k, t) in enumerate(steps):
        ax = axs[i, j]
        m = 100 * (g.groupby('sca')[k].median() - 1)
        for s, v in m.items():
            cx, cy, _ = L[int(s)]
            ax.add_patch(Rectangle((-cx - w / 2, cy - w / 2), w * 0.92, w * 0.92, color=cm(norm(v)), ec='0.3', lw=0.3))
            ax.text(-cx - w / 2 + w * 0.46, cy - w / 2 + w * 0.40, f'{v:+.0f}', ha='center', va='center', fontsize=5.5,
                    color='w' if abs(v) > 0.6 * lim else 'k')
        ax.set(xlim=(min(xs) - w * 0.6, max(xs) + w * 0.6), ylim=(min(ys) - w * 0.6, max(ys) + w * 0.6), aspect='equal',
               xticks=[], yticks=[])
        rms = np.std(m)
        ax.set_title(f'median {np.median(m):+.1f} %, rms {rms:.1f} %', fontsize=7, pad=2)
        if i == 0:
            ax.text(0.5, 1.28, t, transform=ax.transAxes, ha='center', fontsize=10, fontweight='bold')
        if j == 0:
            ax.set_ylabel(f, fontsize=11, fontweight='bold')
fig.subplots_adjust(left=0.04, right=0.93, top=0.94, bottom=0.01, wspace=0.05, hspace=0.32)
cax = fig.add_axes([0.945, 0.3, 0.012, 0.4])
fig.colorbar(plt.cm.ScalarMappable(norm, cm), cax=cax, label='Roman / CALSPEC − 1 (%, per-SCA median)')
fig.suptitle('Standards residual per SCA after each step (focal-plane layout, SCAs 16–18 left; number = %)', fontsize=11)
fig.savefig(out, dpi=130); print('wrote', out)
