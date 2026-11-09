"""NEA (std of guiding epsilon/delta/zeta, mas) vs time for one program's roman-phot metadata."""
import sys, glob, os
import pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root, out = sys.argv[1], sys.argv[2]
rows = [pd.read_csv(f).iloc[0] for f in sorted(glob.glob(f'{root}/exposures/*/*_metadata.csv'))]
d = pd.DataFrame(rows)
d['t'] = pd.to_datetime(d['exp_start'])
d['filt'] = d['exp_label'].str.rsplit('_', n=1).str[-1].str.upper()
d = d.sort_values('t')
print(len(d), d[['nea_epsilon_mas','nea_delta_mas','nea_zeta_mas']].describe())
fig, ax = plt.subplots(3, 1, figsize=(9, 8), sharex=True)
for a, (c, n) in zip(ax, [('nea_epsilon_mas','ε'),('nea_delta_mas','δ'),('nea_zeta_mas','ζ')]):
    for f, g in d.groupby('filt'):
        a.plot(g['t'], g[c], 'o', ms=4, label=f)
    a.set_ylabel(f'NEA {n} (mas)'); a.grid(alpha=.3)
ax[0].legend(ncol=4, fontsize=8); ax[0].set_title(f"Program {os.path.basename(root.rstrip('/')).lstrip('0')}: guiding NEA per exposure")
ax[-1].set_xlabel('Exposure start (UTC)'); fig.autofmt_xdate(); fig.tight_layout()
fig.savefig(out, dpi=150)
