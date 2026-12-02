"""PID 1025 (CAR 173) RCS DARK-filter ramps, LED bands 1-3: old (ground) vs new (0093 in-flight) classical linearity.
Inputs: <root>/resid_{old,new}/<tag>.npz (superpix_resid.py) and <root>/cal_{old,new}/<tag>.npz (cal_superpix.py), tasks.csv.
usage: python plot_1025.py ROOT TASKS_CSV OUTDIR"""
import sys, os, json, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'serif'
root, tasks, od = sys.argv[1:4]; os.makedirs(od, exist_ok=True)
T = pd.read_csv(tasks, dtype={'vid': str}); rows, curves = [], []
for t in T.itertuples():
    tag = f'{t.vid}_{t.exp:04d}_wfi{t.sca:02d}'
    for v in ('old', 'new'):
        fr, fc = f'{root}/resid_{v}/{tag}.npz', f'{root}/cal_{v}/{tag}.npz'
        if not os.path.exists(fc): continue
        c = np.load(fc); rate = float(np.nanmedian(c['rate']))
        if os.path.exists(fr):      # 3-read ramps (9.5 s) have no ramp-shape file: slope only
            r = np.load(fr); e = r['eps_corr'][2:]; Q = r['Q'][2:]; nd = e.shape[0]
            mx = np.nanmax(np.abs(e), 0) * 100 if nd >= 2 else np.full((32, 32), np.nan); qend = float(np.nanmedian(r['Q'][-1]))
        else:
            nd, mx, qend = 0, np.full((32, 32), np.nan), rate * float(c['texp'])
        rows.append(dict(sca=t.sca, led=t.led, counts=t.counts, texp=t.texp, v=v, ndiff=nd, rate=rate, Q_end=qend,
                         maxeps_med=float(np.nanmedian(mx)), rate_spx=c['rate']))
        if nd >= 4:
            curves.append(dict(sca=t.sca, led=t.led, counts=t.counts, texp=t.texp, v=v, rate=rate,
                               Q=np.nanmedian(Q, (1, 2)), eps=np.nanmedian(e, (1, 2)) * 100))
D = pd.DataFrame(rows); C = pd.DataFrame(curves)
print(len(D), 'rows', D.groupby('v').size().to_dict())
fig, ax = plt.subplots(2, 3, figsize=(19, 11)); ax = ax.ravel()
cm = {1: plt.cm.Blues, 2: plt.cm.Greens, 3: plt.cm.Reds}; LN = {1: 'LED band 1', 2: 'LED band 2', 3: 'LED band 3'}
for k, v in enumerate(('old', 'new')):
    a = ax[k]; q = C[C.v == v]
    for (led, counts, texp), g in q.groupby(['led', 'counts', 'texp']):
        Qm = np.nanmedian(np.vstack(g.Q.values), 0); em = np.nanmedian(np.vstack(g.eps.values), 0)
        col = cm[led](0.35 + 0.6 * np.log10(g.rate.median() / 30) / np.log10(3000 / 30))
        a.plot(Qm / 1e3, em, '-', color=col, lw=1.2, alpha=.85)
    a.axhline(0, c='k', lw=.6); a.set_ylim(-1, 1); a.set_xlabel('accumulated charge Q (10³ DN)')
    a.set_ylabel('median ε over superpixels and SCAs (%)')
    a.set_title(f"({'ab'[k]}) ramp residual, {'old: ground linearity (CRDS choice)' if v == 'old' else 'new: 0093 in-flight linearity (forced)'}")
for led in (1, 2, 3): ax[0].plot([], [], color=cm[led](.75), label=f'{LN[led]} (darker = higher rate)')
ax[0].legend(fontsize=8)
# (c) per SCA max|eps| at ramps with >= 4 diffs: old vs new
a = ax[2]; q = D[D.ndiff >= 4].pivot_table(index=['sca', 'led', 'counts', 'texp'], columns='v', values='maxeps_med').dropna()
for led in (1, 2, 3):
    s = q.xs(led, level='led'); a.scatter(s.old, s.new, s=10, color=cm[led](.75), label=LN[led], alpha=.7)
a.plot([0, 3], [0, 3], 'k--', lw=.7); a.set(xlim=(0, 2), ylim=(0, 2), xlabel='max|ε| old (%)', ylabel='max|ε| new (%)',
  title='(c) per SCA × exposure: largest ramp residual'); a.legend(fontsize=8)
per_sca = q.groupby('sca').median().round(3); per_sca.to_csv(f'{od}/maxeps_per_sca.csv')
# (d) reciprocity: fluence = rate × texp, normalised to the median of its (led, counts) group, per SCA, vs rate
a = ax[3]
for v, mk in (('old', 'o'), ('new', 's')):
    q = D[D.v == v].copy(); q['F'] = q.rate * q.texp; q['tier'] = np.round(np.log10(q.F)).astype(int)   # one lamp setting has 2 charge levels
    q['Fn'] = q.groupby(['sca', 'led', 'counts', 'tier']).F.transform(lambda x: x / np.median(x)) - 1
    g = q.groupby(['led', 'counts', 'texp']).agg(rate=('rate', 'median'), Fn=('Fn', 'median'), lo=('Fn', lambda x: np.percentile(x, 16)), hi=('Fn', lambda x: np.percentile(x, 84))).reset_index()
    for led in (1, 2, 3):
        s = g[g.led == led]
        a.errorbar(s.rate, s.Fn * 100, yerr=[(s.Fn - s.lo) * 100, (s.hi - s.Fn) * 100], fmt=mk, ms=4, capsize=0, lw=.6,
                   color=cm[led](.75 if v == 'new' else .45), mfc='none' if v == 'old' else None, label=f'{LN[led]} {v}')
a.set_xscale('log'); a.axhline(0, c='k', lw=.6); a.set(xlabel='count rate (DN/s)', ylabel='rate × t_exp / group median − 1 (%)',
  title='(d) reciprocity: rate × t per (band, counts, charge level) vs rate'); a.legend(fontsize=6, ncol=2)
# (e) new/old slope ratio vs Q_end, per SCA
a = ax[4]; P = D.pivot_table(index=['sca', 'led', 'counts', 'texp'], columns='v', values=['rate', 'Q_end']).dropna()
P['ratio'] = (P[('rate', 'new')] / P[('rate', 'old')] - 1) * 100
for sca, g in P.groupby(level='sca'):
    a.scatter(g[('Q_end', 'old')] / 1e3, g.ratio, s=6, color=plt.cm.tab20((sca - 1) % 20), label=f'{sca}')
a.axhline(0, c='k', lw=.6); a.set_xscale('log'); a.set(xlabel='charge at end of ramp (10³ DN)', ylabel='L2 slope new / old − 1 (%)',
  title='(e) how much the new file changes the L2 rate'); a.legend(ncol=6, fontsize=6, title='SCA', title_fontsize=7)
# (f) per SCA median max|eps| old vs new (bars)
a = ax[5]; x = np.arange(1, 19); ps = per_sca.reindex(x)
a.bar(x - .2, ps.old, .4, color='#999', label='old'); a.bar(x + .2, ps.new, .4, color='#2a7', label='new')
a.set(xticks=x, xlabel='SCA', ylabel='median over exposures of max|ε| (%)', title='(f) per SCA, ramps with ≥ 4 differences'); a.legend()
fig.suptitle('PID 1025 (CAR 173) RCS flats, LED bands 1–3, counts 123 / 553 / 2491: ground vs 0093 in-flight classical linearity', fontsize=13)
fig.tight_layout(); fig.savefig(f'{od}/lin1025_money.png', dpi=120)
s = dict(n=len(D), per_sca=per_sca.to_dict(), ratio_pct=P.ratio.describe().round(3).to_dict(),
         by_setting=D.groupby(['v', 'led', 'counts', 'texp'])[['rate', 'Q_end', 'maxeps_med']].median().round(3).reset_index().to_dict('records'))
json.dump(s, open(f'{od}/lin1025_summary.json', 'w'), indent=1, default=float)
print(per_sca.to_string()); print(P.ratio.describe().round(3))
