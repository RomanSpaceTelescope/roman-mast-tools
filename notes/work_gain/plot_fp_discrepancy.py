"""Focal-plane maps: standards per-SCA residual, measured gain, residual after -0.68*2.5log g.
python -I notes/work_gain/plot_fp_discrepancy.py GAIN_DIR"""
import csv, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from roman_phot import _WFI_SCA_LAYOUT as L

d = sys.argv[1]
st = {int(r['sca']): float(r['standards_resid']) for r in csv.DictReader(open(f'{d}/gain_vs_standards.csv'))}
gs = {int(r['sca']): r for r in csv.DictReader(open(f'{d}/gain_sca.csv'))}
s = np.arange(1, 19)
res = np.array([st[i] for i in s])
g = np.array([np.median([float(gs[i][f'gain_led{k}']) for k in range(2, 7)]) for i in s])
x = 2.5 * np.log10(g / np.exp(np.log(g).mean()))
b = np.polyfit(x, res, 1)
after = res - np.polyval(b, x)
panels = [('standards: Roman − CALSPEC (mmag)\nper SCA, filter median removed', 1e3 * res, 'RdBu_r', 200, '{:+.0f}'),
          ('measured gain, LEDs 2–6 (e⁻/DN)', g, 'viridis', None, '{:.2f}'),
          (f'residual after {b[0]:+.2f} × 2.5 log g (mmag)\nrms {1e3*res.std():.0f} → {1e3*after.std():.0f}', 1e3 * after, 'RdBu_r', 200, '{:+.0f}')]
w = 40.88
fig, axs = plt.subplots(1, 3, figsize=(15, 5.2))
for ax, (title, v, cmap, lim, fmt) in zip(axs, panels):
    norm = plt.Normalize(-lim, lim) if lim else plt.Normalize(v.min(), v.max())
    cm = plt.get_cmap(cmap)
    for i, val in zip(s, v):
        cx, cy, _ = L[i]
        ax.add_patch(Rectangle((-cx - w / 2, cy - w / 2), w * 0.92, w * 0.92, color=cm(norm(val)), ec='k', lw=0.5))
        ax.text(-cx - w / 2 + w * 0.46, cy - w / 2 + w * 0.6, f'{i}', ha='center', fontsize=8, color='0.25')
        ax.text(-cx - w / 2 + w * 0.46, cy - w / 2 + w * 0.3, fmt.format(val), ha='center', fontsize=10, weight='bold')
    xs = [-c[0] for c in L.values()]; ys = [c[1] for c in L.values()]
    ax.set(xlim=(min(xs) - w, max(xs) + w), ylim=(min(ys) - w, max(ys) + w), aspect='equal', xticks=[], yticks=[])
    ax.set_title(title, fontsize=10)
    fig.colorbar(plt.cm.ScalarMappable(norm, cm), ax=ax, orientation='horizontal', fraction=0.05, pad=0.03)
fig.suptitle('1027 pass 18 gain vs CALSPEC standards per SCA (focal-plane layout, SCAs 16–18 left)', fontsize=11)
fig.tight_layout()
out = f'{d}/gain_standards_focalplane.png'
fig.savefig(out, dpi=130); print('wrote', out, 'slope', b)
