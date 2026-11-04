"""Scorecard per F062 - F213 colour group (roman-trend *_trend_color.csv), F062 + F087.
notes/ice_public_flight_qe_2026-11-03.md"""
import glob, sys
import numpy as np, pandas as pd
T = 's3-nexus/01043/analysis/ice_public/trends/'
RUNS = ['R0', 'R1_v3', 'R1_v3qe_noS0', 'R1_v3qe_noS0_bump', 'R1_v3qe_noS0_flat']
rows, per_ep = [], []
for flux in ('aper_dumo', 'aper_dumo_ee'):
    for run in RUNS:
        f = glob.glob(f'{T}{run}_{flux}_auto/*_trend_color.csv')[0]
        t = pd.read_csv(f)
        t = t[~t.epoch.eq(t.ref_epoch) & ~(t.epoch.eq(t.seg_ref_epoch) & (t.segment > 1))]
        t = t[t.cell_x < 0]
        for (filt, g), d in t.groupby(['filter', 'color_group']):
            if filt not in ('f062', 'f087'):
                continue
            fld = d[d.sca == 0].set_index('epoch')
            sca = d[d.sca > 0]
            rms = sca.groupby('epoch').pct.apply(lambda p: np.sqrt(np.mean(p ** 2)))
            rows.append(dict(flux=flux, run=run, filter=filt, color=d.color_label.iloc[0],
                             bias_max=fld.pct.abs().max(), bias_rms=np.sqrt((fld.pct ** 2).mean()),
                             sca_rms_med=rms.median(), n_stars=int(fld.n_stars.median())))
            for ep, p in fld.pct.items():
                per_ep.append(dict(flux=flux, run=run, filter=filt, color_group=g, epoch=ep, pct=p))
s = pd.DataFrame(rows)
s.to_csv('notes/work_qe/score_by_color.csv', index=False)
pd.DataFrame(per_ep).to_csv('notes/work_qe/score_by_color_epochs.csv', index=False)
s['cell'] = s.bias_max.map('{:.2f}'.format) + ' / ' + s.sca_rms_med.map('{:.2f}'.format)
for (flux, filt), d in s.groupby(['flux', 'filter']):
    print(f'\n{filt} {flux}: max |field bias| / median per-SCA rms (%)')
    print(d.pivot(index='run', columns='color', values='cell').reindex(RUNS).to_string())
e = pd.DataFrame(per_ep)
e = e[(e['filter'] == 'f062') & (e.flux == 'aper_dumo') & e.run.isin(['R1_v3', 'R1_v3qe_noS0_bump'])]
print('\nF062 field bias per epoch (%), aper_dumo')
print(e.pivot_table(index='epoch', columns=['run', 'color_group'], values='pct').round(2).to_string())
