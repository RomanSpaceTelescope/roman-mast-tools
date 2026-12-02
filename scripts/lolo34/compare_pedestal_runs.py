"""Compare two roman-lolo pass-34 runs (e.g. polynomial vs 3-dither pedestal).
usage: python scripts/lolo34/compare_pedestal_runs.py OLD_DIR NEW_DIR FIG_DIR"""
import glob, json, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
old, new, fd = sys.argv[1:4]
c44 = lambda a: 100 * (10 ** (4.4 * (np.asarray(a) - 1)) - 1)

def load(d):
    U, V = [], []
    for f in glob.glob(f'{d}/0102406034001002001_f106_p*/sca_*/fit.json'):
        j = json.load(open(f)); p = int(j['set'][-1]); s = j['sca']
        r = dict(p=p, sca=s)
        for m in ('star', 'pixel'):
            r[m] = j['joint'][m]['crnl_pct_4p4dex']; r[m + '_err'] = j['joint'][m]['crnl_pct_4p4dex_err']
            r[m + '_chi2'] = j['joint'][m]['chi2r']; r[m + '_chi2bin'] = j['joint'][m].get('chi2_bin', np.nan)
            for o in ('1', '2'):
                r[f'{m}_off{o}'] = c44(j['off_exposure_fits'][o]['joint'][m]['alpha'])
        U.append(r)
        for l in j['levels']:
            V.append(dict(p=p, sca=s, counts=l['counts'], prms=l['P_cell_rms'],
                          star=l['star']['crnl_pct_4p4dex'], pixel=l['pixel']['crnl_pct_4p4dex']))
    return pd.DataFrame(U).set_index(['p', 'sca']).sort_index(), pd.DataFrame(V).set_index(['p', 'sca', 'counts']).sort_index()

uo, vo = load(old); un, vn = load(new)
print(len(uo), len(un), 'units')
for m in ('star', 'pixel'):
    for nm, u in (('old', uo), ('new', un)):
        print(f'{m:5s} {nm}: median {u[m].median():+.2f}  rms {u[m].std():.2f}  median err {u[m + "_err"].median():.2f}  '
              f'off2-off1 {np.median(u[m + "_off2"] - u[m + "_off1"]):+.2f}  chi2_bin {u[m + "_chi2bin"].median():.2f}')
    t = un[m].unstack('p'); sm = t.mean(1); pm = t.mean(0); res = t.sub(sm, 0).sub(pm - pm.mean(), 1)
    t0 = uo[m].unstack('p'); sm0 = t0.mean(1); pm0 = t0.mean(0); res0 = t0.sub(sm0, 0).sub(pm0 - pm0.mean(), 1)
    print(f'   SCA×pointing rest rms: old {np.sqrt(np.nanmean(res0.values ** 2)):.2f}  new {np.sqrt(np.nanmean(res.values ** 2)):.2f}')
print('pedestal cell rms (%), median per level  old / new:')
print(pd.concat([vo.prms.groupby('counts').median() * 100, vn.prms.groupby('counts').median() * 100], axis=1, keys=['old', 'new']).round(3).to_string())
print('per-level CRNL median (% per 4.4 dex):')
print(pd.concat([vo.groupby('counts')[['star', 'pixel']].median(), vn.groupby('counts')[['star', 'pixel']].median()], axis=1,
                keys=['old', 'new']).round(2).to_string())
for s in (9, 18):
    print(f'SCA {s}: pixel old', uo.xs(s, level='sca').pixel.round(2).tolist(), 'new', un.xs(s, level='sca').pixel.round(2).tolist())

C = {1: '#1f77b4', 2: '#d62728', 3: '#2ca02c'}
fig, ax = plt.subplots(1, 3, figsize=(18, 5.3))
for a, m in zip(ax[:2], ('star', 'pixel')):
    for p in (1, 2, 3):
        a.errorbar(uo.xs(p)[m], un.xs(p)[m], un.xs(p)[m + '_err'], uo.xs(p)[m + '_err'], fmt='o', ms=4, color=C[p], label=f'p{p}')
        for s in (9, 18):
            a.annotate(str(s), (uo.loc[(p, s), m], un.loc[(p, s), m]), fontsize=7)
    lim = [-8, 8]; a.plot(lim, lim, 'k:', lw=1); a.axhline(0, color='.6', lw=.6); a.axvline(0, color='.6', lw=.6)
    a.set(xlim=lim, ylim=lim, xlabel='old: degree-4 polynomial (% per 4.4 dex)', ylabel='new: 3-dither cell map (% per 4.4 dex)',
          title=f'{m} mode, joint CRNL, 54 units'); a.grid(alpha=.3); a.legend(fontsize=8)
a = ax[2]
for m, mk in (('star', 'o'), ('pixel', 's')):
    for nm, v, ls in (('old', vo, ':'), ('new', vn, '-')):
        med = v.groupby('counts')[m].median()
        a.plot(med.index, med.values, mk + ls, label=f'{m}, {nm}')
a.axhline(0, color='k', lw=.8); a.set(xscale='log', xlabel='LED counts', ylabel='per-level CRNL, median of 54 (% per 4.4 dex)',
                                     title='per-level shape'); a.grid(alpha=.3); a.legend(fontsize=8)
fig.tight_layout(); fig.savefig(f'{fd}/pedestal_rerun_compare.png', dpi=110)
