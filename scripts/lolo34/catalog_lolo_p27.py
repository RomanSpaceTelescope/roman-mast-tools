"""Catalog-level check of panel (c) for pass 27 F106 (visits 012 off, 013 LED 60, 014 LED 600, 015 LED 300,
016 LED 1200; 2 exposures each, one pointing), from roman-phot point_sources.csv (background, incl. the
lamp pedestal, already subtracted by roman-phot's local background).
Per SCA and lamp-on exposure: stars with snr_psf > 20, no psf_fit_flag / bs_flag, matched (< 1 px) to both
lamp-off exposures; r = F_on / mean(F_off1, F_off2) with 3 px aperture fluxes (flux_aper). Null: off2/off1 and
on2/on1 within each level.
Plots r − 1 (each SCA × exposure set to 0 on its faint third, as in panel c) vs lamp-off flux, in % of F and in
% of ΣP (× F / (P_med · 28 px), P_med from roman-lolo fit.json) next to roman-lolo's panel (c) points.
usage: python catalog_lolo_p27.py EXP_DIR LOLO_RUN FIG_PREFIX"""
import glob, json, sys
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
ed, run, fp = sys.argv[1:4]
COLS = ['sca', 'x_psf', 'y_psf', 'flux_psf', 'flux_aper', 'flux_aper_err', 'snr_psf', 'psf_fit_flag', 'bs_flag']
VIS = {'013': 60, '014': 600, '015': 300, '016': 1200}
def load(v, e):
    f = glob.glob(f'{ed}/0102405027001{v}001_{e:04d}_f106/*_point_sources.csv')
    if not f: print('missing', v, e); return None
    d = pd.read_csv(f[0], usecols=lambda c: c in COLS)
    ok = (d.snr_psf > 20) & d.psf_fit_flag.isna() & ~d.bs_flag.fillna(False).astype(bool) & (d.flux_aper > 0)
    return d[ok]
Pmed = {}
for f in glob.glob(f'{run}/*f106/sca_*/dumo/fit.json'):
    d = json.load(open(f)); Pmed.update({(d['sca'], l['counts']): l['P_median'] for l in d['levels']})
O1, O2 = load('012', 1), load('012', 2)
tg = [('off2/off1', 0, '012', 2)] + [(f'{c}:{e}', c, v, e) for v, c in VIS.items() for e in (1, 2)]
pts, nul = [], []
for sca in range(1, 19):
    o1, o2 = O1[O1.sca == sca], O2[O2.sca == sca]
    t2 = cKDTree(o2[['x_psf', 'y_psf']].values)
    d2, i2 = t2.query(o1[['x_psf', 'y_psf']].values)
    for tag, c, v, e in tg:
        N = load(v, e) if tag != 'off2/off1' else O2
        n = N[N.sca == sca]
        if len(n) < 20: continue
        dn, inn = cKDTree(n[['x_psf', 'y_psf']].values).query(o1[['x_psf', 'y_psf']].values)
        m = (d2 < 1) & (dn < 1)
        f1, f2, fn = o1.flux_aper.values[m], o2.flux_aper.values[i2[m]], n.flux_aper.values[inn[m]]
        ref = f1 if tag == 'off2/off1' else 0.5 * (f1 + f2)
        r = fn / ref; g = np.isfinite(r)
        r, F = r[g], ref[g]
        md = np.median(r); k = np.abs(r - md) < 5 * 1.4826 * np.median(np.abs(r - md)); r, F = r[k], F[k]
        r0 = np.median(r[F < np.quantile(F, 1 / 3)])
        P = Pmed.get((sca, c), np.nan) if c else np.nan
        pts.append(pd.DataFrame(dict(sca=sca, tag=tag, counts=c, F=F, x=100 * (r / r0 - 1),
                                     xP=100 * (r / r0 - 1) * F / (P * 28) if c else np.nan)))
    print('SCA', sca, 'matched', m.sum())
D = pd.concat(pts); D.to_csv(f'{fp}_points.csv.gz', index=False)
e = np.geomspace(max(D.F.quantile(.005), 5), D.F.quantile(.998), 13); xc = np.sqrt(e[:-1] * e[1:])
def b(g, y):
    m, er = [], []
    for lo, hi in zip(e[:-1], e[1:]):
        v = g[y][(g.F >= lo) & (g.F < hi)].dropna()
        if len(v) < 15: m.append(np.nan); er.append(np.nan); continue
        md = v.median(); m.append(md); er.append(1.858 * (v - md).abs().median() / np.sqrt(len(v)))
    return np.array(m), np.array(er)
# roman-lolo panel (c) points (data, per (SCA, level) faint third = 0), same bins
L = []
for f in glob.glob(f'{run}/*f106/sca_*/dumo/fit.json'):
    d = json.load(open(f)); s = pd.read_csv(f.rsplit('/', 1)[0] + '/stars.csv'); s = s[s.kept_joint == 1]
    for i, l in enumerate(d['levels']):
        t = s[s.level == i]; y = t.delta_sum / t.pedestal_sum; fa = t.flux_off < t.flux_off.quantile(1 / 3)
        L.append(pd.DataFrame(dict(counts=l['counts'], F=t.flux_off, xP=100 * (y / np.median(y[fa]) - 1))))
L = pd.concat(L)
cols = {300: '#4c72b0', 600: '#dd8452', 1200: '#55a868', 60: '#bbb', 0: 'k'}
fig, axs = plt.subplots(1, 3, figsize=(19, 5.4))
summ = {}
for tag in [t[0] for t in tg]:
    g = D[D.tag == tag]; c = int(g.counts.iloc[0]) if len(g) else 0
    m, er = b(g, 'x'); ls = '-' if tag.endswith(':1') or tag == 'off2/off1' else '--'
    axs[0].errorbar(xc, m, er, fmt='o' + ls, ms=4, c=cols[c], label=f'{tag} (n={len(g)})'); summ[tag] = np.round(m, 3).tolist()
    if c in (300, 600, 1200):
        m2, er2 = b(g, 'xP'); axs[1].errorbar(xc, m2, er2, fmt='o' + ls, ms=4, c=cols[c], label=f'catalog {tag}')
for c in (300, 600, 1200):
    m3, er3 = b(L[L.counts == c], 'xP'); axs[1].plot(xc, m3, 's', mfc='none', ms=9, c=cols[c], label=f'roman-lolo panel (c), LED {c}')
# within-level null: exposure 2 vs exposure 1 of the same lamp level
for v, c in VIS.items():
    a, b2 = D[D.tag == f'{c}:1'], D[D.tag == f'{c}:2']
    if c == 60: continue
    m1, _ = b(a, 'x'); m2, _ = b(b2, 'x'); axs[2].plot(xc, m2 - m1, 'o-', c=cols[c], label=f'LED {c}: exp 2 − exp 1')
m0, _ = b(D[D.tag == 'off2/off1'], 'x'); axs[2].plot(xc, m0, 'ko-', label='off2 / off1')
for a in axs: a.axhline(0, c='0.5', lw=.7); a.set_xscale('log'); a.set_xlabel('lamp-off aperture flux, roman-phot (catalog units)'); a.legend(fontsize=7)
axs[0].set_ylabel('F_on / F_off − 1, % of star flux (faint third = 0)'); axs[0].set_title('catalog ratio per exposure (solid exp 1, dashed exp 2)')
axs[1].set_ylabel('% of ΣP (× F / (P_med · 28 px))'); axs[1].set_title('in panel (c) units, vs roman-lolo')
axs[2].set_ylabel('% of star flux'); axs[2].set_title('nulls: two exposures of the same level')
axs[0].set_ylim(-2, 2); axs[2].set_ylim(-2, 2)
fig.suptitle('Catalog LOLO, pass 27 F106, roman-phot aperture fluxes, 18 SCAs'); fig.tight_layout(); fig.savefig(f'{fp}.png', dpi=115)
print('bins', np.round(xc, 1).tolist())
for k, v in summ.items(): print(k, v)
