"""Sanity check: does a local-annulus background change panel (c)?
From the per-star stamps (dump_star_stamps.py; R = on − off − P, T = off − global sky, 15×15 px):
  as now:      F = Σ_ap T,              Δ − ΣP = Σ_ap R
  annulus:     F' = Σ_ap (T − t_ann),   Δ' − ΣP = Σ_ap (R − r_ann)     (t_ann, r_ann = median at 5 ≤ r ≤ 7 px)
y = (Δ − ΣP)/ΣP with ΣP ≈ P_med · N_ap (pedestal stamp not stored), set to 0 on the faint third of each
(SCA, level) as in panel (c). Plotted against F and F'. Stamps are the isolated-star subset of stars.csv.
usage: python panel_c_annulus.py STAMP_DIR OUT_PNG"""
import glob, re, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sd, out = sys.argv[1:3]
o = np.arange(-7, 8); yy, xx = np.meshgrid(o, o, indexing='ij'); rr = np.hypot(xx, yy)
AP, ANN = rr <= 3, (rr >= 5) & (rr <= 7); nap = AP.sum()
rows = []
for f in sorted(glob.glob(f'{sd}/*_sca*_c*.npz')):
    m = re.search(r'_sca(\d+)_c(\d+)\.npz', f); sca, c = int(m[1]), int(m[2])
    z = np.load(f); R, T = z['R'].astype(float), z['T'].astype(float); P = float(z['P_med'])
    t_ann = np.nanmedian(T[:, ANN], 1); r_ann = np.nanmedian(R[:, ANN], 1)
    F = np.nansum(T[:, AP], 1); F2 = F - nap * t_ann
    dR = np.nansum(R[:, AP], 1); dR2 = dR - nap * r_ann
    sp = P * nap
    d = pd.DataFrame({'sca': sca, 'c': c, 'F': F, 'F2': F2, 'y': 100 * dR / sp, 'y2': 100 * dR2 / sp,
                      't_ann': t_ann, 'r_ann_pctP': 100 * r_ann / P})
    for col, fc in (('y', 'F'), ('y2', 'F2')):
        fa = d[fc] < d[fc].quantile(1 / 3); d[col] -= d[col][fa].median()
    rows.append(d)
D = pd.concat(rows)
e = np.geomspace(3, 2500, 16); xc = np.sqrt(e[:-1] * e[1:])
def b(g, x, y):
    m, er = [], []
    for lo, hi in zip(e[:-1], e[1:]):
        v = g[y][(g[x] >= lo) & (g[x] < hi)]
        if len(v) < 20: m.append(np.nan); er.append(np.nan); continue
        md = v.median(); m.append(md); er.append(1.858 * (v - md).abs().median() / np.sqrt(len(v)))
    return np.array(m), np.array(er)
cols = {300: '#4c72b0', 600: '#dd8452', 1200: '#55a868'}
fig, axs = plt.subplots(1, 3, figsize=(18, 5.3))
for c in sorted(D.c.unique()):
    g = D[D.c == c]
    m1, e1 = b(g, 'F', 'y'); m2, e2 = b(g, 'F2', 'y2')
    axs[0].errorbar(xc, m1, e1, fmt='o-', c=cols[c], label=f'LED {c}: as now (global sky)')
    axs[0].errorbar(xc * 1.04, m2, e2, fmt='s--', mfc='none', c=cols[c], label=f'LED {c}: local annulus')
    axs[1].plot(xc, m2 - m1, 'o-', c=cols[c], label=f'LED {c}')
    mt, _ = b(g, 'F', 't_ann'); mr, _ = b(g, 'F', 'r_ann_pctP')
    axs[2].plot(xc, mr, 'o-', c=cols[c], label=f'LED {c}: on−off−P annulus, % of P')
    axs[2].plot(xc, 100 * mt / np.where(xc > 0, xc, 1), 's:', c=cols[c], label=f'LED {c}: lamp-off annulus × 1, % of F / px')
    print(c, 'as now', np.round(m1, 3).tolist()); print(c, 'annulus', np.round(m2, 3).tolist())
for a in axs: a.axhline(0, c='k', lw=.5); a.set_xscale('log'); a.set_xlabel('lamp-off aperture flux (DN/s)')
axs[0].set_ylabel('(Δ − ΣP)/ΣP, % (faint third = 0)'); axs[0].legend(fontsize=7); axs[0].set_title('panel (c) quantity, isolated stars, 18 SCAs')
axs[1].set_ylabel('annulus − as now (% of ΣP)'); axs[1].legend(fontsize=8); axs[1].set_title('what the local annulus changes')
axs[2].set_ylabel('annulus level'); axs[2].legend(fontsize=7); axs[2].set_title('the annulus levels themselves')
fig.suptitle('Sanity check: global sky vs local 5–7 px annulus for star flux and Δ (pass 27 F106 dumo)')
fig.tight_layout(); fig.savefig(out, dpi=120)
