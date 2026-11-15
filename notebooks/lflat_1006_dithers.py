"""Dither pattern of program 1006 from the L4 metadata (pointing + roll per exposure)."""
import glob, os, sys, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
root, out = sys.argv[1], sys.argv[2]
rows = []
for f in sorted(glob.glob(f'{root}/*/*_metadata.csv')):
    m = pd.read_csv(f).iloc[0]; lab = m['exp_label']
    rows.append(dict(label=lab, visit=lab[:16], filt=lab.split('_')[-1].upper(), ra=m.ra_deg, dec=m.dec_deg, pa=m.pa_v3_deg, t=m.exp_start))
d = pd.DataFrame(rows)
d['visit_n'] = d.visit.str[5:8] + '-' + d.visit.str[8:11]       # program-less obs/visit tag
ra0, dec0 = d.ra.median(), d.dec.median()
d['dx'] = (d.ra - ra0) * np.cos(np.radians(dec0)) * 3600
d['dy'] = (d.dec - dec0) * 3600
print(len(d), 'exposures;', d.visit.nunique(), 'visit ids;', 'roll range', d.pa.min(), d.pa.max())
print(d.groupby(['filt']).agg(n=('label', 'size'), dx_rms=('dx', 'std'), dy_rms=('dy', 'std')))
d.to_csv(out + '.csv', index=False)
fig, ax = plt.subplots(1, 3, figsize=(16, 5))
f62 = d[d.filt == 'F062']
sc = ax[0].scatter(f62.dx, f62.dy, c=pd.to_datetime(f62.t).astype('int64') / 1e9, s=18)
ax[0].set(xlabel='dRA cos(dec) (arcsec)', ylabel='dDec (arcsec)', title=f'F062 pointing offsets (n={len(f62)}); colour = time'); ax[0].set_aspect('equal')
for flt, g in d.groupby('filt'): ax[1].scatter(g.dx, g.dy, s=8, label=flt)
ax[1].set(xlabel='dRA cos(dec) (arcsec)', ylabel='dDec (arcsec)', title='all filters'); ax[1].legend(fontsize=7, ncol=2); ax[1].set_aspect('equal')
ax[2].scatter(pd.to_datetime(d.t), d.pa, s=8, c='k'); ax[2].set(ylabel='PA_V3 (deg)', title='roll vs time'); fig.autofmt_xdate()
fig.tight_layout(); fig.savefig(out + '.png', dpi=120)
