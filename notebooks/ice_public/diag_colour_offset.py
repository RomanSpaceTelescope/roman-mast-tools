"""Why does the model colour term add a median offset in F146/F158? (2026-11-11)
Data dm (per star, v3 truth vs flat-F_nu pipeline) vs neighbour colour c_n on the worst pass,
with the model curve b1 c + b2 c^2 (fit through the origin on the 80-SED library).
notes/sed_blind_colour_offset_2026-11-11.md"""
import sys, glob
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, 'notebooks/ice_public')
import sed_blind_pipeline as sb
O = 's3-nexus/01043/analysis/ice_public/sed_blind_v3_tcal20261027'
DAY = {'F146': '2026-10-18', 'F158': '2026-10-18', 'F129': '2026-10-18', 'F184': '2026-10-18'}
t = pd.concat([pd.read_parquet(p, columns=['roman_source_id', 'exp_label', 'filter', 'sca', 't_mid',
                                           'dm_mmag', 'reportable'])
               for p in sorted(glob.glob(f'{O}/parts/sca*.parquet'))], ignore_index=True)
t = t[t.reportable]; t['filter'] = t['filter'].str.upper(); t['day'] = t.t_mid.str[:10]
ab = sb._ab()
z = np.load(f'{O}/{sb.LIBNPZ}', allow_pickle=True); lab = sb._lib_ab(z)
tab = pd.read_csv(f'{O}/{sb.MODEL_TABLE}'); tab = tab[tab.cell == -1]
fig, ax = plt.subplots(2, 4, figsize=(18, 8), constrained_layout=True)
rows = []
for j, (f, day) in enumerate(DAY.items()):
    b1, b2 = sb.NEIGH[f]
    g = t[(t['filter'] == f) & (t.day == day)].merge(ab[['roman_source_id', b1, b2]], on='roman_source_id')
    g['c'] = g[b1] - g[b2]
    g = g.merge(tab[['exp_label', 'sca', 'b1_n', 'b2_n', 'cmin_n', 'cmax_n']], on=['exp_label', 'sca'])
    cc = g.c.clip(g.cmin_n, g.cmax_n)
    g['pred'] = g.b1_n * cc + g.b2_n * cc ** 2
    g['res'] = g.dm_mmag - g.pred
    # per-SCA: optimal constant-free check -- what intercept would the data need?
    s = g.sample(min(len(g), 40000), random_state=1)
    a0 = ax[0, j]
    a0.scatter(s.c, s.dm_mmag, s=1, alpha=.15, color='#c8402a', label='data dm (no colour corr.)')
    a0.scatter(s.c, s.pred, s=1, alpha=.15, color='#2a6fdb', label='model prediction b1 c + b2 c²')
    a0.axvline(0, color='k', lw=.6); a0.axhline(0, color='k', lw=.6)
    a0.axvline(g.c.median(), color='0.4', ls='--', lw=1, label=f'median star colour {g.c.median():.2f}')
    a0.set_title(f'{f}, {day}: error vs {b1}−{b2}'); a0.set_xlabel(f'{b1} − {b2} [mag]')
    a0.set_ylabel('error [mmag]'); a0.legend(fontsize=7, markerscale=8)
    a1 = ax[1, j]
    per = g.groupby('sca').agg(med_dm=('dm_mmag', 'median'), med_res=('res', 'median'), med_pred=('pred', 'median'))
    a1.plot(per.index, per.med_dm, 'o-', color='#c8402a', label='median error, no colour corr.')
    a1.plot(per.index, per.med_res, 's-', color='#2a6fdb', label='median error after model colour term')
    a1.axhline(0, color='k', lw=.6); a1.set_xlabel('SCA'); a1.set_ylabel('median [mmag]')
    a1.set_title(f'{f}: per detector'); a1.legend(fontsize=7)
    # library colour range vs data
    lc = lab[b1] - lab[b2]
    rows.append(dict(filter=f, day=day, n=len(g), c_med_data=g.c.median(), c_med_lib=np.median(lc),
                     c_p05=g.c.quantile(.05), c_p95=g.c.quantile(.95), lib_min=lc.min(), lib_max=lc.max(),
                     frac_clipped=float((g.c != cc).mean()), med_dm=g.dm_mmag.median(),
                     med_res=g.res.median(), rms_dm=np.sqrt((g.dm_mmag ** 2).mean()),
                     rms_res=np.sqrt((g.res ** 2).mean()),
                     corr_dm_c=np.corrcoef(g.c, g.dm_mmag)[0, 1], corr_dm_pred=np.corrcoef(g.pred, g.dm_mmag)[0, 1],
                     slope_data_on_pred=np.polyfit(g.pred, g.dm_mmag, 1)[0]))
fig.savefig(f'{O}/figures/diag_colour_offset.png', dpi=110)
r = pd.DataFrame(rows); r.to_csv(f'{O}/figures/diag_colour_offset.csv', index=False, float_format='%.4g')
print(r.T.to_string())
