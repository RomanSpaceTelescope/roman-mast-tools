"""Which SCAs are worse? Per run: rms over epochs of (SCA change - field change), filter x SCA.

    python -I plot_sca_resid.py OUT_DIR NAME=TREND_DIR [NAME=TREND_DIR ...]
Writes OUT_DIR/sca_resid.csv (run, filter, sca, rms_pct, mean_pct, n_epochs) and sca_resid.png.
"""
import sys
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
runs = [a.split('=', 1) for a in sys.argv[2:]]
rows = []
for name, d in runs:
    t = pd.read_csv(f'{d}/01043_aper_dumo_trend.csv')
    t = t[(t.cell_x == -1) & (t.epoch != t.ref_epoch)]
    fld = t[t.sca == 0].set_index(['filter', 'epoch']).pct
    s = t[t.sca > 0].copy()
    s['d'] = s.pct.to_numpy() - fld.reindex(pd.MultiIndex.from_frame(s[['filter', 'epoch']])).to_numpy()
    g = s.groupby(['filter', 'sca']).d
    r = pd.DataFrame(dict(rms_pct=g.apply(lambda v: np.sqrt(np.nanmean(v ** 2))), mean_pct=g.mean(),
                          n_epochs=g.count())).reset_index()
    r['run'] = name
    rows.append(r)
res = pd.concat(rows)
res.to_csv(f'{out}/sca_resid.csv', index=False)
filters = sorted(res['filter'].unique())
fig, ax = plt.subplots(len(runs), 1, figsize=(12, 2.3 * len(runs) + 0.8), squeeze=False)
for a, (name, _) in zip(ax[:, 0], runs):
    m = res[res.run == name].pivot(index='filter', columns='sca', values='rms_pct').reindex(filters)
    im = a.imshow(m.to_numpy(), cmap='magma_r', vmin=0, vmax=1.0, aspect='auto')
    for (i, j), v in np.ndenumerate(m.to_numpy()):
        a.text(j, i, f'{v:.2f}', ha='center', va='center', fontsize=6, color='w' if v > 0.6 else 'k')
    a.set_yticks(range(len(filters)), [f.upper() for f in filters], fontsize=7)
    a.set_xticks(range(m.shape[1]), [f'{c}' for c in m.columns], fontsize=7)
    a.set_title(f'{name}: rms over epochs of SCA change - field change (%)', fontsize=9)
ax[-1, 0].set_xlabel('SCA')
fig.colorbar(im, ax=ax[:, 0], shrink=0.6, label='%')
fig.savefig(f'{out}/sca_resid.png', dpi=110, bbox_inches='tight')
w = res.pivot_table(index='sca', columns='run', values='rms_pct', aggfunc='median')
print('median over filters of the per-SCA rms (%):'); print(w[[n for n, _ in runs]].round(2).to_string())
f = res.pivot_table(index=['filter', 'sca'], columns='run', values='rms_pct')
print('\nworst 3 SCAs per filter in', runs[1][0]); print(f[runs[1][0]].groupby(level=0, group_keys=False).nlargest(3).round(2).to_string())
