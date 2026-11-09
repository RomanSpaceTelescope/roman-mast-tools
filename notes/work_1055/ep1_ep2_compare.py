"""EP1 vs EP2 star photometry in the M13 (1055) super catalog: F087/F146/F158/F213.
Per source and epoch: inverse-variance mean flux of its in_mean point detections.
dmag = EP2 - EP1 vs magnitude, distance from the M13 centre, sky position; per-EP2-exposure zp vs EP1."""
import sys, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
cat_dir, out = sys.argv[1], sys.argv[2]
import os; os.makedirs(out, exist_ok=True)
RA0, DE0 = 250.4235, 36.4613
F = ['f087', 'f146', 'f158', 'f213']
d = pd.read_csv(f'{cat_dir}/01055_detections.csv',
                usecols=['roman_source_id', 'exp_label', 'filter', 'kind', 'ra', 'dec', 'flux', 'flux_err', 'in_mean'])
d = d[d['filter'].isin(F) & d['in_mean'] & (d['kind'] == 'point') & (d.flux > 0) & (d.flux_err > 0)]
d['ep'] = d.exp_label.str[6].astype(int)
d['w'] = 1 / d.flux_err**2; d['wf'] = d.w * d.flux
d['r'] = 60 * np.hypot((d.ra - RA0) * np.cos(np.radians(DE0)), d.dec - DE0)  # arcmin
g = d.groupby(['roman_source_id', 'filter', 'ep']).agg(w=('w', 'sum'), wf=('wf', 'sum'), n=('w', 'size'),
                                                       r=('r', 'median'), ra=('ra', 'median'), dec=('dec', 'median'))
g['f'] = g.wf / g.w; g['e'] = 1 / np.sqrt(g.w)
p = g.unstack('ep').dropna(subset=[('f', 1), ('f', 2)])
s = pd.DataFrame({'m1': 23.9 - 2.5 * np.log10(p[('f', 1)]), 'm2': 23.9 - 2.5 * np.log10(p[('f', 2)]),
                  'e': 1.0857 * np.hypot(p[('e', 1)] / p[('f', 1)], p[('e', 2)] / p[('f', 2)]),
                  'n2': p[('n', 2)], 'r': p[('r', 2)], 'ra': p[('ra', 2)], 'dec': p[('dec', 2)]}).reset_index()
s['dm'] = s.m2 - s.m1
s.to_csv(f'{out}/ep1_ep2_pairs.csv.gz', index=False)
rob = lambda x: 1.4826 * np.median(np.abs(x - np.median(x))) if len(x) > 5 else np.nan
rows = []; RB = [0, 1, 2, 4, 10]; MB = np.arange(15, 25.5, 0.5)
fig, ax = plt.subplots(3, 4, figsize=(18, 12))
for j, f in enumerate(F):
    t = s[s['filter'] == f]
    for k in range(len(RB) - 1):
        u = t[(t.r >= RB[k]) & (t.r < RB[k + 1])]
        mc, md, ms = [], [], []
        for a, b in zip(MB[:-1], MB[1:]):
            v = u[(u.m2 >= a) & (u.m2 < b)]
            rows.append(dict(filter=f, r_lo=RB[k], r_hi=RB[k + 1], mag_lo=a, n=len(v), dm_med=np.median(v.dm) if len(v) else np.nan,
                             dm_rstd=rob(v.dm), err_med=np.median(v.e) if len(v) else np.nan))
            if len(v) > 20: mc.append((a + b) / 2); md.append(np.median(v.dm)); ms.append(rob(v.dm))
        lab = f'{RB[k]}-{RB[k+1]}\''
        ax[0, j].plot(mc, md, 'o-', label=lab); ax[1, j].plot(mc, ms, 'o-', label=lab)
    eb = [np.median(t.e[(t.m2 >= a) & (t.m2 < b)]) if ((t.m2 >= a) & (t.m2 < b)).sum() else np.nan for a, b in zip(MB[:-1], MB[1:])]
    ax[1, j].plot(MB[:-1] + .25, eb, 'k--', label='quoted err')
    ax[0, j].set(title=f'{f.upper()} EP2-EP1', ylim=(-0.3, 0.3), xlabel='EP2 mag'); ax[0, j].axhline(0, c='k', lw=.5)
    ax[1, j].set(yscale='log', ylim=(3e-3, 1), xlabel='EP2 mag', ylabel='robust std'); ax[0, j].legend(fontsize=8); ax[1, j].legend(fontsize=7)
    b = t[(t.m2 < 21) & (t.m2 > 17.5)]
    sc = ax[2, j].scatter(b.ra, b.dec, c=b.dm, s=1, vmin=-0.1, vmax=0.1, cmap='RdBu_r')
    ax[2, j].invert_xaxis(); ax[2, j].set(title=f'{f.upper()} 17.5-21 mag: EP2-EP1', xlabel='RA', ylabel='Dec'); plt.colorbar(sc, ax=ax[2, j])
fig.tight_layout(); fig.savefig(f'{out}/ep1_ep2_dmag.png', dpi=110)
tab = pd.DataFrame(rows); tab.to_csv(f'{out}/ep1_ep2_bins.csv', index=False)
# per-EP2-exposure zeropoint vs EP1 means (bright, r > 2')
br = s[(s.m1 > 17.5) & (s.m1 < 21) & (s.r > 2)][['roman_source_id', 'filter', 'm1']]
x = d[d.ep == 2].merge(br, on=['roman_source_id', 'filter'])
x['dm'] = 23.9 - 2.5 * np.log10(x.flux) - x.m1
z = x.groupby(['filter', 'exp_label']).dm.agg(['median', 'size']); z.to_csv(f'{out}/ep2_exposure_zp_vs_ep1.csv')
print(z.to_string())
print(tab[(tab.mag_lo.isin([18, 19, 20, 22, 23]))].to_string(index=False))
