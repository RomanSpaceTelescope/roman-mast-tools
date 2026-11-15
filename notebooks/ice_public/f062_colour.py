#!/usr/bin/env python
"""Per-star corrected residual (v3, aper_dumo) vs star colour / Pickles Teff / A_V
(handoff step 3). Inputs: `roman-ice-public stars` star_changes.parquet (change since
each segment's first epoch, same SCA) and seds_pickles/sed_fit.csv.

    python -I f062_colour.py STAR_CHANGES SED_FIT OUT_DIR

Writes per filter x epoch x bin medians (`colour_bins.csv`), a per-SCA linear slope
of corr_pct vs teff bins (`colour_slopes.csv`) and `colour_bins.png`.
"""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sc, sedf, out = sys.argv[1:4]
os.makedirs(out, exist_ok=True)
d = pd.read_parquet(sc)
d = d[d.err_pct < 0.5]
sed = pd.read_csv(sedf, usecols=['roman_source_id', 'teff_type', 'av', 'chi2r'])
d = d.merge(sed, on='roman_source_id', how='inner')
d = d[d.chi2r < 20]
edges = np.array([3000, 4000, 4600, 5100, 5600, 6200, 7500, 12000])
d['tbin'] = pd.cut(d.teff_type, edges)
d['avbin'] = pd.cut(d.av, [-0.01, 0.3, 0.6, 1.0, 3.0])

rows = []
for by in ('tbin', 'avbin'):
    for (f, e, b), g in d.groupby(['filter', 'epoch', by], observed=True):
        if len(g) < 30:
            continue
        rows.append(dict(by=by, filter=f, epoch=e, bin=str(b), n=len(g),
                         med_corr_pct=g.corr_pct.median(), med_raw_pct=g.raw_pct.median(),
                         err_pct=1.25 * g.corr_pct.std() / np.sqrt(len(g))))
bins = pd.DataFrame(rows)
bins.to_csv(os.path.join(out, 'colour_bins.csv'), index=False)

# per SCA: slope of corr_pct vs log10 Teff (in % per 1000 K around 5000 K)
sl = []
for (f, e, s), g in d.groupby(['filter', 'epoch', 'sca']):
    if len(g) < 50:
        continue
    t = g.teff_type / 1000.0
    a = np.polyfit(t, g.corr_pct, 1)
    sl.append(dict(filter=f, epoch=e, sca=s, n=len(g), slope_pct_per_kK=a[0],
                   spread_pct=1.4826 * np.median(np.abs(g.corr_pct - g.corr_pct.median()))))
pd.DataFrame(sl).to_csv(os.path.join(out, 'colour_slopes.csv'), index=False)

fs = sorted(d['filter'].unique())
eps = sorted(d.epoch.unique())
fig, axs = plt.subplots(2, 4, figsize=(16, 7), sharex=True)
centres = 0.5 * (edges[1:] + edges[:-1])
for ax, f in zip(axs.ravel(), fs):
    b = bins[(bins.by == 'tbin') & (bins['filter'] == f)]
    for e, g in b.groupby('epoch'):
        x = [centres[[str(c) for c in pd.cut([1], edges).categories].index(v)] for v in g.bin]
        ax.errorbar(x, g.med_corr_pct, g.err_pct, marker='o', ms=3, label=e)
    ax.axhline(0, color='k', lw=0.5)
    ax.set_title(f.upper())
    ax.set_xlabel('Pickles Teff (K)')
axs[0, 0].set_ylabel('corrected change (%)')
axs[0, 0].legend(fontsize=6)
fig.tight_layout()
fig.savefig(os.path.join(out, 'colour_bins.png'), dpi=110)
print(bins[(bins.by == 'tbin') & bins['filter'].isin(['f062', 'f087'])]
      .pivot_table(index=['filter', 'epoch'], columns='bin', values='med_corr_pct').round(2).to_string())
print(bins[(bins.by == 'avbin') & (bins['filter'] == 'f062')]
      .pivot_table(index='epoch', columns='bin', values='med_corr_pct').round(2).to_string())
