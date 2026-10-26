"""Plots from a roman-psf-grating trace table: per-star rows (r vs star) and the in-band mean."""
import sys, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
path, out, title = sys.argv[1], sys.argv[2], sys.argv[3]
t = pd.read_csv(path)
fig, ax = plt.subplots(2, 2, figsize=(13, 8))
for i, feat in enumerate('AB'):
    s = t[(t.feature == feat) & (t.clipped == 0)]
    key = s.label + ':' + s.star.astype(str) + ':' + s.arm
    s = s.assign(key=key)
    order = s.groupby('key').n_sat.first().sort_values(ascending=False).index
    piv = s.pivot_table(index='key', columns='r_px', values='flux_halo').reindex(order)
    a = ax[i, 0]
    v = np.nanpercentile(np.abs(piv.values), 90)
    a.imshow(piv.values, aspect='auto', cmap='RdBu_r', vmin=-v, vmax=v, interpolation='nearest',
             extent=[piv.columns.min(), piv.columns.max(), len(piv), 0])
    lo, hi = s[s.in_band == 1].r_px.min(), s[s.in_band == 1].r_px.max()
    for x in (lo, hi): a.axvline(x, color='k', ls=':')
    a.set(xlabel='r (px)', ylabel='star x arm (brightest on top)', title=f'{feat}: flux / halo per trace row ({len(piv)} rows)')
    # weighted mean profile
    w = 1 / s.err_halo**2
    g = (s.flux_halo * w).groupby(s.r_px).sum() / w.groupby(s.r_px).sum()
    e = 1 / np.sqrt(w.groupby(s.r_px).sum())
    med = s.groupby('r_px').flux_halo.median()
    b = ax[i, 1]
    b.plot(g.index, g.values, label='inverse-variance mean'); b.fill_between(g.index, g - e, g + e, alpha=.3)
    b.plot(med.index, med.values, label='median', alpha=.7)
    for x in (lo, hi): b.axvline(x, color='k', ls=':')
    b.axhline(0, color='grey', lw=.5); b.legend(); b.set(xlabel='r (px)', ylabel='flux / halo', title=f'{feat}: all trace rows')
    q = np.nanpercentile(np.r_[g.values, med.values], [1, 99]); b.set_ylim(q[0] - .2*abs(q[0]), q[1]*1.3)
fig.suptitle(title); fig.tight_layout(); fig.savefig(out, dpi=110); print('wrote', out)
