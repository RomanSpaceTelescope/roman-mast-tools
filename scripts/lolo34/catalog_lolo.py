"""Catalog-level LOLO from roman-phot point_sources.csv (program 1024 pass 34).
Per (pointing, SCA, lamp-on exposure): match PSF positions (<1 px) to the lamp-off
mean, ratio r = F_on / F_off; fit r = k (1 + g log10(F/F_med)), g in %/dex.
usage: python scripts/lolo34/catalog_lolo.py EXP_DIR RUN_DIR FIG_DIR"""
import glob, json, os, sys
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

ed, run, fd = sys.argv[1:4]
COLS = ['sca', 'x_psf', 'y_psf', 'flux_psf', 'flux_psf_err', 'flux_aper', 'flux_aper_err', 'snr_psf',
        'psf_fit_flag', 'bs_flag', 'psf_chi2r']
VIS = {'002': 0, '003': 60, '004': 300, '005': 600, '006': 1200, '007': 3000, '009': 'off9'}

def load(visit, exp):
    f = glob.glob(f'{ed}/0102406034001{visit}001_{exp:04d}_f106/*_point_sources.csv')
    if not f: return None
    d = pd.read_csv(f[0], usecols=COLS)
    ok = (d.snr_psf > 20) & d.psf_fit_flag.isna() & ~d.bs_flag.fillna(False).astype(bool) & (d.flux_psf > 0)
    return d[ok]

rows, pts = [], []
for p in (1, 2, 3):
    e1, e2 = 2 * p - 1, 2 * p
    O1, O2 = load('002', e1), load('002', e2)
    targets = [('off2/off1', 0, '002', e2)]
    for v, c in VIS.items():
        if v in ('002', '009'): continue
        targets += [(f'{c}:1', c, v, e1), (f'{c}:2', c, v, e2)]
    if p == 1: targets.append(('off9', -1, '009', 1))
    for tag, c, v, e in targets:
        N = load(v, e)
        if N is None: continue
        for sca in range(1, 19):
            o1, o2, n = O1[O1.sca == sca], O2[O2.sca == sca], N[N.sca == sca]
            if min(len(o1), len(o2), len(n)) < 20: continue
            t2, tn = cKDTree(o2[['x_psf', 'y_psf']].values), cKDTree(n[['x_psf', 'y_psf']].values)
            d2, i2 = t2.query(o1[['x_psf', 'y_psf']].values); dn, inn = tn.query(o1[['x_psf', 'y_psf']].values)
            m = (d2 < 1) & (dn < 1)
            for col in ('flux_psf', 'flux_aper'):
                f1 = o1[col].values[m]; f2 = o2[col].values[i2[m]]; fn = n[col].values[inn[m]]
                ref = f1 if tag == 'off2/off1' else 0.5 * (f1 + f2)
                num = f2 if tag == 'off2/off1' else fn
                r = num / ref
                good = np.isfinite(r) & (ref > 0)
                r, F = r[good], ref[good]
                med = np.median(r); keep = np.abs(r - med) < 5 * 1.4826 * np.median(np.abs(r - med))
                r, F = r[keep], F[keep]
                lx = np.log10(F / np.median(F))
                A = np.c_[np.ones_like(lx), lx]
                co, *_ = np.linalg.lstsq(A, r, rcond=None)
                res = r - A @ co; s2 = np.sum(res ** 2) / max(len(r) - 2, 1)
                cov = s2 * np.linalg.inv(A.T @ A)
                q = np.percentile(F, [33.3, 66.7])
                rows.append(dict(p=p, sca=sca, tag=tag, counts=c, col=col, n=len(r), k=co[0],
                                 g_pct_dex=100 * co[1] / co[0], g_err=100 * np.sqrt(cov[1, 1]) / co[0],
                                 r_faint=np.median(r[F < q[0]]), r_bright=np.median(r[F > q[1]])))
                if col == 'flux_psf':
                    pts.append(pd.DataFrame(dict(p=p, sca=sca, tag=tag, counts=c, F=F, r=r / np.median(r))))
T = pd.DataFrame(rows); T.to_csv(f'{fd}/catalog_lolo_fits.csv', index=False)
P = pd.concat(pts); P.to_csv(f'{fd}/catalog_lolo_points.csv.gz', index=False)

# compare with roman-lolo star mode: crnl_pct_dex per level
tool = []
for f in glob.glob(f'{run}/0102406034001002001_f106_p*/sca_*/fit.json'):
    d = json.load(open(f))
    for l in d['levels']:
        tool.append(dict(p=int(d['set'][-1]), sca=d['sca'], counts=l['counts'], tool_pct_dex=l['star']['crnl_pct_dex'],
                         P=l['P_median']))
tool = pd.DataFrame(tool)

ORDER = ['off2/off1', '60:1', '60:2', '300:1', '300:2', '600:1', '600:2', '1200:1', '1200:2', '3000:1', '3000:2', 'off9']
print(T[T.col == 'flux_psf'].groupby('tag')[['n', 'k', 'g_pct_dex', 'g_err', 'r_faint', 'r_bright']].median().reindex(ORDER).round(4).to_string())
print(T[T.col == 'flux_aper'].groupby('tag')[['k', 'g_pct_dex', 'g_err']].median().reindex(ORDER).round(4).to_string())

C = {1: '#1f77b4', 2: '#d62728', 3: '#2ca02c'}
fig, ax = plt.subplots(1, 3, figsize=(18, 5.3))
a = ax[0]
for j, t in enumerate(['off2/off1', '60:1', '300:1', '600:1', '1200:1', '3000:1']):
    g = P[P.tag == t]
    e = np.geomspace(np.percentile(g.F, 1), np.percentile(g.F, 99.5), 14)
    b = pd.cut(g.F, e); s = g.groupby(b, observed=True).r.agg(['median', 'count', lambda v: 1.2533 * 1.4826 * np.median(np.abs(v - np.median(v))) / np.sqrt(len(v))])
    xc = np.sqrt(e[:-1] * e[1:])[:len(s)]
    a.errorbar(xc, 100 * (s['median'] - 1), 100 * s.iloc[:, 2], fmt='o-', ms=4, color='k' if j == 0 else f'C{j}', label=t)
a.axhline(0, color='.5', lw=.8); a.set(xscale='log', xlabel='lamp-off PSF flux (catalog units)', ylabel='F_on / F_off − 1 (%), median-normalized',
      title='catalog ratio vs flux, all SCAs and pointings'); a.grid(alpha=.3); a.legend(fontsize=8)
a = ax[1]
g = T[T.col == 'flux_psf']
for p in (1, 2, 3):
    gg = g[g.p == p]
    for i, t in enumerate(ORDER):
        v = gg[gg.tag == t].g_pct_dex
        a.scatter(np.full(len(v), i) + 0.2 * (p - 2), v, s=7, color=C[p], alpha=.6, label=f'p{p}' if i == 0 else None)
a.axhline(0, color='k', lw=.8); a.set_xticks(range(len(ORDER))); a.set_xticklabels(ORDER, rotation=40, fontsize=8)
a.set(ylabel='slope g (%/dex)', title='catalog CRNL slope per exposure (dot = SCA)'); a.grid(alpha=.3); a.legend(fontsize=8)
a = ax[2]
g1 = g[g.counts.isin([60, 300, 600, 1200, 3000])].groupby(['p', 'sca', 'counts']).g_pct_dex.mean().reset_index()
mm = g1.merge(tool, on=['p', 'sca', 'counts'])
for j, c in enumerate([60, 300, 600, 1200, 3000]):
    q = mm[mm.counts == c]; a.scatter(q.tool_pct_dex, q.g_pct_dex, s=10, color=f'C{j}', label=f'LED {c}')
a.plot([-3, 3], [-3, 3], 'k:', lw=1); a.set(xlim=(-3, 3), ylim=(-3, 3), xlabel='roman-lolo star mode, per level (%/dex)',
       ylabel='catalog slope g (%/dex)', title='catalog vs pixel-level star mode'); a.grid(alpha=.3); a.legend(fontsize=8)
print('corr catalog vs tool:', round(np.corrcoef(mm.tool_pct_dex, mm.g_pct_dex)[0, 1], 3))
fig.tight_layout(); fig.savefig(f'{fd}/catalog_lolo.png', dpi=110); plt.close(fig)
