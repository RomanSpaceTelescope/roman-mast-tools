"""Compare two lin_resid runs (e.g. CRDS roman_0078 vs roman_0093) superpixel by superpixel.
usage: python scripts/lin1027/compare_contexts.py OLD_DIR NEW_DIR OUT_PNG"""
import sys, json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'serif'
A, B, out = sys.argv[1:4]
rows, fig, ax = [], *plt.subplots(1, 2, figsize=(12, 4.5))
for s in range(1, 19):
    a, b = np.load(f'{A}/sca{s:02d}.npz'), np.load(f'{B}/sca{s:02d}.npz')
    ea, eb = a['eps_corr'][2:], b['eps_corr'][2:]           # diffs 3..end, as in the metric
    ma, mb = np.nanmax(abs(ea), 0) * 100, np.nanmax(abs(eb), 0) * 100
    d = (eb - ea) * 100
    rows.append(dict(sca=s, lin_old=str(a['lin_ref']), lin_new=str(b['lin_ref']),
                     med_old=float(np.nanmedian(ma)), med_new=float(np.nanmedian(mb)),
                     p95_old=float(np.nanpercentile(ma, 95)), p95_new=float(np.nanpercentile(mb, 95)),
                     max_abs_deps=float(np.nanmax(abs(d))), rms_deps=float(np.sqrt(np.nanmean(d**2))),
                     ngood_old=int(np.isfinite(ma).sum()), ngood_new=int(np.isfinite(mb).sum())))
    ax[0].scatter(ma.ravel(), mb.ravel(), s=1, alpha=.3)
    Q = np.nanmedian(b['Q'][2:], (1, 2)); ax[1].plot(Q / 1e3, np.nanmedian(d, (1, 2)), lw=1, label=f'{s}')
ax[0].plot([0, 2], [0, 2], 'k--', lw=.8); ax[0].set(xlim=(0, 1.5), ylim=(0, 1.5),
  xlabel='max |ε| per superpixel, roman_0078 (%)', ylabel='max |ε| per superpixel, roman_0093 (%)',
  title='(a) every superpixel, all 18 SCAs')
ax[1].axhline(0, c='k', lw=.8); ax[1].set(xlabel='accumulated charge Q (10³ DN)', ylabel='median ε(0093) − ε(0078) (%)',
  title='(b) change in the residual curve, per SCA'); ax[1].legend(ncol=6, fontsize=6)
fig.suptitle('PID 1011 classical-linearity residual: CRDS roman_0093 vs roman_0078'); fig.tight_layout(); fig.savefig(out, dpi=130)
json.dump(rows, open(out.replace('.png', '.json'), 'w'), indent=1)
for r in rows: print(r)
