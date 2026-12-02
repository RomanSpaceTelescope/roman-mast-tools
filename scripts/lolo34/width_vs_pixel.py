"""Does pixel-mode CRNL track the PSF size change lamp-off -> lamp-on?
Reads fit.json + lolo_star_residuals.csv (login node).
usage: python scripts/lolo34/width_vs_pixel.py OUT_DIR RUN:TAG [RUN:TAG ...]"""
import json, glob, os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
out = sys.argv[1]; os.makedirs(out, exist_ok=True)
c44 = lambda a: 100 * (10 ** (4.4 * (a - 1)) - 1)
rows = []
for spec in sys.argv[2:]:
    run, tag = spec.split(':')
    sr = pd.read_csv(f'{run}/lolo_star_residuals.csv')
    for f in sorted(glob.glob(f'{run}/*/sca_*/fit.json')):
        d = json.load(open(f))
        if tag.startswith('p34') and '6034' not in d['set']:
            continue
        for lv in d['levels']:
            if not (lv.get('pixel') and lv.get('star')):
                continue
            q = sr[(sr.set == d['set']) & (sr.sca == d['sca']) & (sr.counts == lv['counts'])]
            q = q[q.n >= 30].nlargest(4, 'flux_med')          # bright half of the bins
            w = 1 / q.size_change_err ** 2
            rows.append(dict(run=tag, set=d['set'], sca=d['sca'], counts=lv['counts'],
                             pix=c44(lv['pixel']['alpha']), star=c44(lv['star']['alpha']),
                             w_mom=lv.get('width_change', np.nan),
                             s_dec=float((q.size_change * w).sum() / w.sum()) if len(q) else np.nan,
                             s_dec_err=float(w.sum() ** -0.5) if len(q) else np.nan,
                             a_dec=float(np.median(q.alpha_m1)) if len(q) else np.nan))
D = pd.DataFrame(rows); D['dps'] = D.pix - D.star
D.to_csv(f'{out}/width_vs_pixel.csv', index=False)
fig, ax = plt.subplots(1, 2, figsize=(12, 4.8))
for a, (xk, lab) in zip(ax, (('w_mom', 'moment width change (fraction)'),
                             ('s_dec', 'decomposition size change (fraction)'))):
    for (tag, c), q in D.groupby(['run', 'counts']):
        a.scatter(1e3 * q[xk], q.dps, s=22, marker='o' if 'p27' in tag else '^',
                  label=f'{tag} {c}')
    g = D[np.isfinite(D[xk])]
    r = np.corrcoef(g[xk], g.dps)[0, 1]
    sl = np.polyfit(g[xk], g.dps, 1)
    xx = np.linspace(g[xk].min(), g[xk].max(), 2)
    a.plot(1e3 * xx, np.polyval(sl, xx), 'k--', lw=1)
    a.set_title(f'r = {r:.2f}, slope = {sl[0] / 1e3:.2f} % per 1e-3')
    a.set_xlabel(lab + ' ×1e3'); a.axhline(0, c='grey', lw=.5)
    print(xk, 'r', round(r, 3), 'slope %/1e-3', round(sl[0] / 1e3, 3))
    for tag, q in g.groupby('run'):
        print('  ', tag, 'r', round(np.corrcoef(q[xk], q.dps)[0, 1], 3))
ax[0].set_ylabel('pixel − star CRNL (% / 4.4 dex)'); ax[0].legend(fontsize=7, ncol=2)
fig.tight_layout(); fig.savefig(f'{out}/pixel_minus_star_vs_width.png', dpi=130)
print(D.groupby(['run', 'counts'])[['dps', 'w_mom', 's_dec', 'a_dec']].median().round(4))
