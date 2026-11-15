"""Unbinned CMD of M13 SCA 2 (1055): every star as a point, no 2-D histogram.

Same selection as plot_cmd_hb.py (class star, mag_err < 0.1 in F087 and F213).
python -I notes/work_1055/plot_cmd_scatter.py CATALOG.csv OUT_PREFIX
"""
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

cat, out = sys.argv[1], sys.argv[2]
cols = ['class', 'f087_mag', 'f087_mag_err', 'f213_mag', 'f213_mag_err']
d = pd.read_csv(cat, usecols=cols)
d = d[(d['class'] == 'star') & (d.f087_mag_err < 0.1) & (d.f213_mag_err < 0.1)]
d = d[np.isfinite(d.f087_mag) & np.isfinite(d.f213_mag)]
x = (d.f087_mag - d.f213_mag).to_numpy()
y = d.f213_mag.to_numpy()
XR, YR = (-3.0, 4.5), (12.5, 24.5)

fig, ax = plt.subplots(figsize=(8, 10), facecolor='white')
ax.scatter(x, y, s=0.4, c='black', alpha=0.25, lw=0, rasterized=True)
ax.set_xlim(XR); ax.set_ylim(YR[1], YR[0])
ax.set_xlabel('F087 − F213 (AB)'); ax.set_ylabel('F213 (AB)')
ax.text(0.03, 0.97, f'N = {len(x):,} stars (unbinned)', transform=ax.transAxes, va='top', fontsize=9)
ax.grid(alpha=0.3)
fig.suptitle('M13 (APT 1055), SCA 2, CrowdPhot data + dumo, detections with cp_chisq < 5 — stars, mag errors < 0.1', fontsize=9)
fig.tight_layout()
fig.savefig(out + '.png', dpi=150, facecolor='white')
fig.savefig(out + '.pdf', facecolor='white')
