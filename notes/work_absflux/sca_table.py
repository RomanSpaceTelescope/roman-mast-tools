import sys, pandas as pd, numpy as np
d = pd.read_csv(sys.argv[1]); d = d[d.table != 'none'].dropna(subset=['dmag_model'])
d = d[d.exp_start >= '2026-10-01']
print('table counts', d.table.value_counts().to_dict(), 'flux_method', d.flux_method.value_counts().to_dict())
# per standard x filter x SCA median, then subtract standard x filter median -> SCA pattern
g = d.groupby(['standard', 'filter', 'sca']).dmag_model.median().rename('m').reset_index()
g['rel'] = g.m - g.groupby(['standard', 'filter']).m.transform('median')
p = g.pivot_table(index='sca', columns='standard', values='rel', aggfunc='median')
print((p * 1000).round(0).to_string())
# correlation of SCA pattern between standards
print(p.corr().round(2).to_string())
# filter offsets, median over standards (model and stis)
f = d.groupby(['filter', 'standard']).agg(m=('dmag_model', 'median'), s=('dmag_stis', 'median')).reset_index()
print((f.pivot(index='filter', columns='standard', values='m') * 1000).round(0).to_string())
# WD1657 over time
w = d[d.standard == 'WD1657+343'].copy(); w['day'] = w.exp_start.str[:10]
print((w.groupby(['filter', 'day']).dmag_model.median().unstack() * 1000).round(0).to_string())
# vs within-exposure repeat: same SCA, 4 exposures -> scatter
d['vis'] = d.exp_label.str[:19]
r = d.groupby(['standard', 'filter', 'sca']).mag_ab.std()
print('within-SCA std of 4 exposures, median mmag:', round(1000 * r.median(), 1), ' median err', round(1000 * d.mag_err.median(), 1))
