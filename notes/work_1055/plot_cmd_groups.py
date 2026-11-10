"""F146 vs F087 - F213 CMD of M13 SCA 2 with the evolutionary groups highlighted (by-eye boundaries, see GROUPS).
Ridge = median colour in 0.25-mag F146 bins (smoothed), width s = (p84 - p16) / 2; d = colour - ridge.
python -I plot_cmd_groups.py EXPORT.csv OUT_PREFIX"""
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

src, pre = sys.argv[1:3]
e = pd.read_csv(src, low_memory=False)
st, tg = e[e.target_id.isna()].copy(), e[e.target_id.notna()]
st['c'] = st.f087_mag - st.f213_mag
m, c = st.f146_mag.to_numpy(), st.c.to_numpy()

# ridge line + width
edges = np.arange(15.75, 24.26, 0.25)
mid, med, wid = [], [], []
for lo in edges[:-1]:
    s = (m >= lo) & (m < lo + 0.25)
    if s.sum() < 30:
        continue
    cc = c[s]
    md = np.median(cc)
    for _ in range(3):                                   # clip HB / blue stragglers / binaries out of the width
        k = cc[np.abs(cc - md) < max(0.25, 0)]
        md = np.median(k)
    q = np.percentile(k, [16, 50, 84])
    mid.append(lo + 0.125); med.append(q[1]); wid.append((q[2] - q[0]) / 2)
mid, med, wid = map(np.array, (mid, med, wid))
med = np.convolve(np.pad(med, 1, mode='edge'), [0.25, 0.5, 0.25], 'valid')   # light smoothing
ridge = np.interp(m, mid, med)
sig = np.maximum(np.interp(m, mid, wid), 0.03)
d = c - ridge
on = np.abs(d) < 3 * sig
TO_MAG = mid[np.argmin(np.where(mid < 21, med, 9))]
TO_COL = np.interp(TO_MAG, mid, med)
print(f'turnoff (bluest ridge point): F146 {TO_MAG:.2f}, F087-F213 {TO_COL:.2f}')

g = np.full(len(st), 'other', dtype=object)
g[on & (m > TO_MAG + 0.6)] = 'main sequence'
g[on & (m >= TO_MAG - 0.35) & (m <= TO_MAG + 0.6)] = 'turnoff'
g[on & (m >= 17.6) & (m < TO_MAG - 0.35)] = 'subgiant branch'
g[on & (m < 17.6)] = 'red giant branch'
g[(m < 17.4) & (d < -3 * sig) & (d > -0.3)] = 'AGB candidates'
bs = (m > 16.9) & (m < TO_MAG - 0.1) & (c < TO_COL - 0.08) & (c > -1.02)
g[bs] = 'blue stragglers'
hb = (m < 21.5) & (c < -1.02)
hb |= (m < 16.9) & (c < -0.75) & ~((d > -0.3) & (d < 3 * sig))
g[hb & (g == 'other')] = 'horizontal branch'
g[hb & np.isin(g, ['blue stragglers'])] = 'horizontal branch'
g[(g == 'other') & (d > 3 * sig) & (m > TO_MAG + 0.6) & (d < 0.75 - 0 * m)] = 'binary / red of MS'
st['group'] = g
STYLE = {  # colour, size, zorder, label position (x, y) in data, text
    'main sequence': ('#4c72b0', 0.5, 1, (0.45, 22.6)),
    'turnoff': ('#dd8452', 0.8, 2, (-0.2, 18.9)),
    'subgiant branch': ('#55a868', 1.5, 3, (-0.1, 18.15)),
    'red giant branch': ('#c44e52', 2.0, 3, (0.1, 16.9)),
    'AGB candidates': ('#8172b3', 6, 4, (-0.25, 15.55)),
    'blue stragglers': ('#17becf', 6, 4, (-0.95, 18.75)),
    'horizontal branch': ('#1f3fbf', 6, 4, (-1.55, 15.75)),
    'binary / red of MS': ('#937860', 2, 2, (0.55, 20.9)),
    'other': ('#bbbbbb', 1.5, 0, None),
}
fig, ax = plt.subplots(figsize=(8, 10), facecolor='white')
for name, (col, sz, z, lab) in STYLE.items():
    k = st[st.group == name]
    ax.scatter(k.c, k.f146_mag, s=sz, c=col, lw=0, zorder=z, rasterized=True, alpha=0.8 if sz < 2 else 1,
               label=f'{name} ({len(k):,})')
    if lab:
        ax.text(*lab, name.replace(' / ', '\n/ ') if '/' in name else name, color=col, fontsize=10,
                fontweight='bold', ha='center', va='center',
                bbox=dict(fc='white', ec='none', alpha=0.7, pad=1))
ax.plot(med, mid, color='k', lw=0.8, ls='--', zorder=6, label='ridge line (median colour)')
rr = tg[(tg.target_label == 'RR*')]
ax.scatter(rr.f087_mag - rr.f213_mag, rr.f146_mag, marker='X', s=90, c='#ffd400', edgecolor='k', lw=0.8,
           zorder=8, label=f'RR Lyrae (SIMBAD, forced) ({np.isfinite(rr.f146_mag).sum()})')
ax.text(-0.95, 15.2, 'RR Lyrae', color='#b38f00', fontsize=10, fontweight='bold', ha='center')
ax.plot([TO_COL], [TO_MAG], marker='o', ms=12, mfc='none', mec='k', mew=1.5, zorder=9)
ax.set_xlim(-2.05, 1.05); ax.set_ylim(24.6, 14.8)
ax.set_xlabel('F087 − F213 (AB)'); ax.set_ylabel('F146 (AB)'); ax.grid(alpha=0.25)
from matplotlib.lines import Line2D
h = [Line2D([], [], ls='', marker='o', ms=5, mfc=STYLE[n][0], mec='none', label=f'{n} ({(st.group == n).sum():,})')
     for n in STYLE]
h += [Line2D([], [], color='k', ls='--', lw=0.8, label='ridge line (median colour)'),
      Line2D([], [], ls='', marker='X', ms=9, mfc='#ffd400', mec='k', label=f'RR Lyrae (SIMBAD; forced mags) ({np.isfinite(rr.f146_mag).sum()})'),
      Line2D([], [], ls='', marker='o', ms=10, mfc='none', mec='k', mew=1.5, label='turnoff (bluest point of the ridge)')]
ax.legend(handles=h, fontsize=7.5, loc='lower left', framealpha=0.9)
ax.set_title('M13 (1055) SCA 2: evolutionary groups (boundaries set by eye around the ridge line)\n'
             f'{len(st):,} clean stars; open circle = turnoff (F146 {TO_MAG:.2f})', fontsize=9)
fig.tight_layout()
for ext in ('png', 'pdf'):
    fig.savefig(f'{pre}_cmd_groups_f146_vs_f087-f213.{ext}', dpi=150, facecolor='white')
st[['roman_source_id', 'ra', 'dec', 'f146_mag', 'c', 'group']].rename(columns={'c': 'f087_f213'}).to_csv(
    f'{pre}_cmd_groups.csv', index=False)
print(st.group.value_counts().to_string())
