"""Panel (c) residual (Δ − per-level power-law model)/ΣP vs lamp-off aperture flux, pass 34 vs pass 27.
usage: python resid_p34.py <pass 34 dumo run> <pass 27 dumo run> <out.png>"""
import sys, glob, json
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt

r34, r27, out = sys.argv[1:4]
COL = {300: '#4c72b0', 600: '#dd8452', 1200: '#55a868', 3000: '#8172b2', 15000: '#c44e52'}
e = np.geomspace(3, 6000, 18); xc = np.sqrt(e[:-1] * e[1:])


def curves(run):
    cur, Pm = {}, {}
    for fj in sorted(glob.glob(f'{run}/*f106*/sca_*/dumo/fit.json')):
        js = json.load(open(fj)); s = pd.read_csv(fj.rsplit('/', 1)[0] + '/stars.csv')
        s = s[s['kept_joint' if 'kept_joint' in s else 'kept'] == 1]
        for i, l in enumerate(js['levels']):
            t = s[s.level == i]
            if len(t) < 50:
                continue
            r = 100 * (t.delta_sum - t.model_sum) / t.pedestal_sum
            r = r - np.median(r[t.flux_off < t.flux_off.quantile(1 / 3)])
            c = int(l['counts']); cur.setdefault(c, []).append(pd.DataFrame({'F': t.flux_off.values, 'r': r.values}))
            Pm.setdefault(c, []).append(np.median(t.pedestal_sum) / 29)   # ~29 px in a 3 px aperture
    med = {}
    for c, L in cur.items():
        g = pd.concat(L)
        med[c] = [g.r[(g.F >= lo) & (g.F < hi)].median() if ((g.F >= lo) & (g.F < hi)).sum() >= 40 else np.nan
                  for lo, hi in zip(e[:-1], e[1:])]
    return med, {c: np.median(v) for c, v in Pm.items()}


m34, P34 = curves(r34); m27, P27 = curves(r27)
rows = [dict(pass_=p, counts=c, F=x, resid=v, P=PP[c]) for p, M, PP in ((34, m34, P34), (27, m27, P27))
        for c, vals in M.items() for x, v in zip(xc, vals)]
pd.DataFrame(rows).to_csv(out.replace('.png', '.csv'), index=False)
fig, ax = plt.subplots(1, 2, figsize=(15, 5.5), sharey=True)
for a, M, PP, ttl in ((ax[0], m27, P27, 'pass 27 (l = 73°, 145 s, 1 pointing)'), (ax[1], m34, P34, 'pass 34 (l = 272°, 47 s, 3 pointings)')):
    for c in sorted(M):
        a.plot(xc, M[c], 'o-', c=COL.get(c, 'k'), lw=2, ms=4, label=f'LED {c} (P ≈ {PP[c]:.0f} DN/s/px)')
        a.axvline(4 * PP[c], c=COL.get(c, 'k'), ls=':', lw=.8)
    a.axhline(0, c='k', lw=.6); a.set_xscale('log'); a.set_ylim(-.15, .25); a.legend(fontsize=8, loc='upper left')
    a.set_xlabel('lamp-off aperture flux F (DN/s, r = 3 px)'); a.set_title(ttl, fontsize=10)
ax[0].set_ylabel('(Δ − per-level CRNL model) / ΣP, %  (median of SCAs)')
fig.suptitle('F106 dumo star mode: residual after the per-level power-law fit; faint third = 0.  '
             'Dotted: F ≈ 4P, where the peak pixel (≈ 25 % of F) ≈ pedestal', fontsize=10)
fig.tight_layout(); fig.savefig(out, dpi=130, bbox_inches='tight'); print(out)
print(pd.DataFrame(rows).pivot_table(index='F', columns=['pass_', 'counts'], values='resid').round(3).to_string())
