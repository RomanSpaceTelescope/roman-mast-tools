"""Pass 27 F106: full 16-resultant ramp (romancal 1.2.0) vs the first 8 resultants (--keep-resultants 8).
(a) CRNL per level (star, dumo), per SCA; (b) residual vs F; (c) residual vs accumulated charge F * t_last;
(d) star counts vs F (how many bright stars come back).
usage: python keep8_compare.py <full run> <keep8 run> <out.png>"""
import sys, glob, json
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt

rf, rk, out = sys.argv[1:4]
T_LAST = {'full (16 res, 145 s)': 145.5, 'keep 8 (70 s)': 69.6}
RUNS = dict(zip(T_LAST, (rf, rk)))
COL = {300: '#4c72b0', 600: '#dd8452', 1200: '#55a868'}
e = np.geomspace(3, 8000, 19); xc = np.sqrt(e[:-1] * e[1:])


def load(run):
    rows, cur, F_all = [], {}, {}
    for fj in sorted(glob.glob(f'{run}/*f106/sca_*/dumo/fit.json')):
        js = json.load(open(fj)); s = pd.read_csv(fj.rsplit('/', 1)[0] + '/stars.csv')
        s = s[s['kept_joint' if 'kept_joint' in s else 'kept'] == 1]
        for i, l in enumerate(js['levels']):
            c = int(l['counts']); t = s[s.level == i]
            r = 100 * (t.delta_sum - t.model_sum) / t.pedestal_sum
            r = r - np.median(r[t.flux_off < t.flux_off.quantile(1 / 3)])
            cur.setdefault(c, []).append(pd.DataFrame({'F': t.flux_off.values, 'r': r.values}))
            F_all.setdefault(c, []).append(t.flux_off.values)
    summ = pd.read_csv(f'{run}/lolo_summary.csv')
    summ = summ[(summ.method == 'star') & (summ.image == 'dumo') & summ.level.astype(str).isin(['0', '1', '2'])]
    med = {c: np.array([pd.concat(L).pipe(lambda g: g.r[(g.F >= lo) & (g.F < hi)].median()
                                          if ((g.F >= lo) & (g.F < hi)).sum() >= 40 else np.nan) for lo, hi in zip(e[:-1], e[1:])])
           for c, L in cur.items()}
    return summ, med, {c: np.concatenate(v) for c, v in F_all.items()}


D = {k: load(v) for k, v in RUNS.items()}
fig, ax = plt.subplots(1, 4, figsize=(24, 5.4))
tab = []
for j, (k, (summ, med, Fa)) in enumerate(D.items()):
    for c in COL:
        q = summ[summ.counts == c].set_index('sca').crnl_pct_4p4dex
        ax[0].scatter(np.full(len(q), list(COL).index(c) + (j - .5) * .3) + np.random.default_rng(j).normal(0, .03, len(q)),
                      q, s=10, color=COL[c], alpha=.35, marker='o' if j == 0 else 's')
        ax[0].errorbar(list(COL).index(c) + (j - .5) * .3, q.median(), 1.4826 * (q - q.median()).abs().median() / np.sqrt(len(q)),
                       fmt='o' if j == 0 else 's', color=COL[c], mec='k', ms=9, capsize=3)
        tab.append(dict(run=k, counts=c, crnl_median=q.median(), sca_rms=q.std(), n_stars=len(Fa[c]),
                        n_bright_gt1000=int((Fa[c] > 1000).sum()), F_max_p99=np.percentile(Fa[c], 99.9)))
        ls = '-' if j == 0 else '--'
        ax[1].plot(xc, med[c], ls, marker='o' if j == 0 else 's', ms=3.5, color=COL[c], lw=2 if j == 0 else 1.5, label=f'LED {c}, {k}')
        ax[2].plot(xc * T_LAST[k], med[c], ls, marker='o' if j == 0 else 's', ms=3.5, color=COL[c], lw=2 if j == 0 else 1.5, label=f'LED {c}, {k}')
        h, _ = np.histogram(Fa[c], e)
        ax[3].step(xc, h, ls, where='mid', color=COL[c], lw=1.6 if j == 0 else 1.2, label=f'LED {c}, {k}')
ax[0].axhline(0, c='k', lw=.6); ax[0].set_xticks(range(3)); ax[0].set_xticklabels([f'LED {c}' for c in COL])
ax[0].set_ylabel('star CRNL (% per 4.4 dex), dumo, r = 3 px'); ax[0].set_title('(a) CRNL per level: o full, □ keep 8\n(dots = SCAs, big = median ± error of median)', fontsize=10, loc='left')
for a, xl in ((ax[1], 'lamp-off aperture flux F (DN/s, r = 3 px)'), (ax[2], 'accumulated charge in the aperture F × t_last (DN)')):
    a.axhline(0, c='k', lw=.6); a.set_xscale('log'); a.set_ylim(-.15, .3); a.legend(fontsize=7, ncol=2, loc='upper left'); a.set_xlabel(xl)
ax[1].set_ylabel('(Δ − per-level model) / ΣP, %  (median of 18 SCAs)')
ax[1].set_title('(b) residual vs rate: if the dip is a count-rate effect\nthe two runs line up here', fontsize=10, loc='left')
ax[2].set_title('(c) residual vs accumulated charge: if it is a charge effect\nthe two runs line up here', fontsize=10, loc='left')
ax[3].set_xscale('log'); ax[3].set_yscale('log'); ax[3].set_xlabel('lamp-off aperture flux F (DN/s)'); ax[3].set_ylabel('stars used (18 SCAs)')
ax[3].legend(fontsize=7); ax[3].set_title('(d) stars kept by the fit', fontsize=10, loc='left')
fig.suptitle('Pass 27 F106 (Kepler field), romancal 1.2.0: full 16-resultant ramp vs first 8 resultants (roman-l1-batch --keep-resultants 8)', fontsize=12)
fig.tight_layout(); fig.savefig(out, dpi=130, bbox_inches='tight'); print(out)
t = pd.DataFrame(tab); t.to_csv(out.replace('.png', '.csv'), index=False); print(t.round(3).to_string())
pd.DataFrame({f'{k}|{c}': D[k][1][c] for k in D for c in COL}, index=xc).round(4).to_csv(out.replace('.png', '_resid.csv'))
