"""Before/after figure on PID 1025 (CAR 173, independent of both linearity fits): ground (CRDS choice) vs 0093 in-flight (forced).
usage: python before_after_1025.py ROOT TASKS_CSV OUT_PNG"""
import sys, os, json, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 11})
OLD, NEW = '#8c8c8c', '#1b9e77'; root, tasks, out = sys.argv[1:4]
T = pd.read_csv(tasks, dtype={'vid': str}); rec = []
for t in T.itertuples():
    tag = f'{t.vid}_{t.exp:04d}_wfi{t.sca:02d}'
    for v in ('old', 'new'):
        fr, fc = f'{root}/resid_{v}/{tag}.npz', f'{root}/cal_{v}/{tag}.npz'
        if not (os.path.exists(fr) and os.path.exists(fc)): continue
        r = np.load(fr); c = np.load(fc)
        e = r['eps_corr']; Q = r['Q']
        if e.shape[0] < 3: continue
        rec.append(dict(sca=t.sca, led=t.led, counts=t.counts, texp=t.texp, v=v, rate=float(np.nanmedian(c['rate'])),
                        Q=np.nanmedian(Q, (1, 2)), eps=np.nanmedian(e, (1, 2)) * 100,
                        mx=float(np.nanmedian(np.nanmax(np.abs(e[2:]), 0))) * 100 if e.shape[0] >= 4 else np.nan))
D = pd.DataFrame(rec); print(len(D), D.groupby('v').size().to_dict())
bins = np.geomspace(600, 3e4, 28); qc = np.sqrt(bins[1:] * bins[:-1])
def binned(q):
    Qa = np.concatenate(q.Q.values); Ea = np.concatenate(q.eps.values); m, lo, hi = [], [], []
    for a, b in zip(bins[:-1], bins[1:]):
        s = Ea[(Qa >= a) & (Qa < b)]
        m.append(np.median(s) if len(s) >= 20 else np.nan); lo.append(np.percentile(s, 16) if len(s) >= 20 else np.nan); hi.append(np.percentile(s, 84) if len(s) >= 20 else np.nan)
    return np.array(m), np.array(lo), np.array(hi)
fig, ax = plt.subplots(2, 2, figsize=(15, 10.5)); ax = ax.ravel()
a = ax[0]
for v, col, lab in (('old', OLD, 'before: ground file (CRDS default)'), ('new', NEW, 'after: 0093 in-flight file (forced)')):
    m, lo, hi = binned(D[D.v == v]); a.fill_between(qc, lo, hi, color=col, alpha=.2, lw=0); a.plot(qc, m, '-o', color=col, ms=4, lw=2, label=lab)
a.axhline(0, c='k', lw=.6); a.axvspan(600, 2000, color='#f4a582', alpha=.25, lw=0)
a.text(650, .85, 'Q < 2×10³ DN\n(LOLO star pedestals)', fontsize=9, va='top')
a.set_xscale('log'); a.set_xlim(600, 3e4); a.set_ylim(-1, 1)
a.set(xlabel='accumulated charge Q (DN)', ylabel='rate residual ε = r / r̄ − 1 (%)',
      title='(a) all ramps: median over SCAs, rates, LED bands\n(band: 16–84 %)'); a.legend(fontsize=9, loc='lower right')
a = ax[1]; LC = {1: '#4c72b0', 2: '#55a868', 3: '#c44e52'}
for led in (1, 2, 3):
    for v, ls in (('old', ':'), ('new', '-')):
        m, _, _ = binned(D[(D.v == v) & (D.led == led)]); a.plot(qc, m, ls, color=LC[led], lw=1.8, label=f'LED band {led}, {"before" if v == "old" else "after"}')
a.axhline(0, c='k', lw=.6); a.axvspan(600, 2000, color='#f4a582', alpha=.25, lw=0); a.set_xscale('log'); a.set_xlim(600, 3e4); a.set_ylim(-1, 1)
a.set(xlabel='accumulated charge Q (DN)', ylabel='ε (%)', title='(b) per LED band: same ripple in every band, same change'); a.legend(fontsize=8, ncol=2, loc='lower right')
a = ax[2]; x = np.arange(1, 19); P = D[D.mx.notna()].groupby(['sca', 'v']).mx.median().unstack()
a.bar(x - .2, P.loc[x, 'old'], .4, color=OLD, label=f"before (median {P.old.median():.2f} %)"); a.bar(x + .2, P.loc[x, 'new'], .4, color=NEW, label=f"after (median {P.new.median():.2f} %)")
a.set(xticks=x, xlabel='SCA', ylabel='largest |ε|, differences 3–end (%)', title='(c) worst-case ramp residual per SCA\n(median over ramps with ≥ 4 differences)'); a.legend(fontsize=9)
a = ax[3]; R = D.pivot_table(index=['sca', 'led', 'counts', 'texp'], columns='v', values='rate').dropna()
qend = D[D.v == 'old'].set_index(['sca', 'led', 'counts', 'texp']).Q.map(lambda q: q[-1]).reindex(R.index)
ratio = (R.new / R.old - 1) * 100
for sca in x:
    s = ratio.xs(sca, level='sca'); a.scatter(qend.xs(sca, level='sca') / 1e3, s, s=8, color=plt.cm.tab20((sca - 1) % 20), label=str(sca))
a.axhline(0, c='k', lw=.6); a.set_xscale('log')
a.set(xlabel='charge at the end of the ramp (10³ DN)', ylabel='L2 slope, after / before − 1 (%)', title='(d) L2 count-rate change\n(−0.2 % at 1.5×10³ DN, −0.4…−0.9 % at 2×10⁴ DN)')
a.legend(ncol=6, fontsize=7, title='SCA', title_fontsize=8, loc='lower left')
fig.suptitle('PID 1025 (CAR 173) RCS flats, LED bands 1–3, 58–2200 DN/s, 810 ramps per file: classical linearity before / after', fontsize=14)
fig.text(.5, .005, '1025 was not used to fit either file. After: flatter above 2×10³ DN on 16 of 18 SCAs; the ±0.25 % ripple (charge only, every band and rate) remains.',
         ha='center', fontsize=10, style='italic')
fig.tight_layout(rect=(0, .02, 1, .97)); fig.savefig(out, dpi=140)
lo = D[D.v == 'old']; ln = D[D.v == 'new']; mo, _, _ = binned(lo); mn, _, _ = binned(ln)
json.dump(dict(qc=qc.tolist(), eps_old=mo.tolist(), eps_new=mn.tolist(), maxeps_per_sca=P.round(3).to_dict()), open(out.replace('.png', '.json'), 'w'), indent=1, default=float)
print(pd.DataFrame({'Q': qc.round(0), 'old': np.round(mo, 3), 'new': np.round(mn, 3)}).dropna().to_string(index=False)); print(P.median().round(3))
