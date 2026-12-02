"""Star-mode CRNL with the global pedestal map vs with a local annulus only (no pedestal map), pass 27 stamps.

Per SCA and level, fit alpha (+ k) with roman_lolo_fit.fit_lolo on 3 px aperture sums:
  global   D = sum_ap(on - off); pedestal P = the SCA's map (P_med: the stamp P is not stored)
  annulus  same D; pedestal per star = median of (on - off) at 5-7 px around that star
Then the panel (c) residual (faint third = 0) for both.
usage: python annulus_vs_global.py <stamps dir> <out.png>"""
import sys, os, glob
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import roman_lolo_fit as L

sdir, out = sys.argv[1:3]
yy, xx = np.mgrid[-7:8, -7:8]; rr = np.hypot(xx, yy); ap = rr <= 3; ann = (rr >= 5) & (rr <= 7)
e = np.geomspace(3, 2500, 16); xc = np.sqrt(e[:-1] * e[1:])
COL = {300: '#4c72b0', 600: '#dd8452', 1200: '#55a868'}


def curve(F, D, M, Psum):
    r = 100 * (D - M) / Psum; r = r - np.median(r[F < np.quantile(F, 1 / 3)])
    return np.array([np.median(r[(F >= lo) & (F < hi)]) if ((F >= lo) & (F < hi)).sum() >= 15 else np.nan
                     for lo, hi in zip(e[:-1], e[1:])])


rows, cur = [], {}
for f in sorted(glob.glob(f'{sdir}/*_f106_sca*_c*.npz')):
    z = np.load(f); sca = int(f.split('_sca')[1][:2]); c = int(f.split('_c')[-1][:-4])
    T, R, sig, sky, P = z['T'], z['R'], z['sig'], float(z['sky']), float(z['P_med'])
    Dpix = R + P                                   # on - off (R = on - off - P)
    p_loc = np.nanmedian(Dpix[:, ann], axis=1)     # local pedestal from the annulus
    g = np.isfinite(T[:, ap]).all(1) & np.isfinite(R[:, ap]).all(1) & np.isfinite(sig[:, ap]).all(1) & np.isfinite(p_loc)
    T, Dpix, sig, p_loc = T[g][:, ap].astype(float), Dpix[g][:, ap].astype(float), sig[g][:, ap].astype(float), p_loc[g]
    S = T + sky; F = T.sum(1); D = Dpix.sum(1); sD = np.sqrt((sig ** 2).sum(1)); n = ap.sum()
    for name, Pm in (('global', np.full_like(S, P)), ('annulus', np.repeat(p_loc[:, None], n, 1))):
        b = dict(kind='star', S=S, P=Pm, D=D, sig=sD, sky=sky)
        res = L.fit_lolo([b]); M = L._block_model(b, res['alpha'], res['k'][0], L.S_CAL_DEFAULT)
        rows.append(dict(sca=sca, counts=c, method=name, n=len(S), crnl_4p4=float(L.crnl_pct_per_4p4dex(res['alpha'])),
                         err=float(L.crnl_pct_per_4p4dex(res['alpha'] + res['alpha_err']) - L.crnl_pct_per_4p4dex(res['alpha'])),
                         k=res['k'][0], chi2r=res.get('chi2r', np.nan)))
        cur.setdefault((name, c), []).append(curve(F, D, M, Pm.sum(1)))
    print(sca, c, len(S), flush=True)

t = pd.DataFrame(rows); t.to_csv(out.replace('.png', '_fits.csv'), index=False)
w = t.pivot_table(index=['sca', 'counts'], columns='method', values='crnl_4p4').reset_index()
w['diff'] = w['annulus'] - w['global']
fig, ax = plt.subplots(1, 3, figsize=(19, 5.4))
for c in COL:
    q = w[w.counts == c]
    ax[0].scatter(q['global'], q['annulus'], c=COL[c], s=25, label=f'LED {c}: median Δ = {q["diff"].median():+.2f}, rms {q["diff"].std():.2f}')
lim = [min(w['global'].min(), w['annulus'].min()) - .3, max(w['global'].max(), w['annulus'].max()) + .3]
ax[0].plot(lim, lim, 'k-', lw=.6); ax[0].set_xlim(lim); ax[0].set_ylim(lim); ax[0].legend(fontsize=8)
ax[0].set_xlabel('CRNL, global pedestal map (% per 4.4 dex)'); ax[0].set_ylabel('CRNL, local 5–7 px annulus only')
ax[0].set_title('(a) per SCA and level (pass 27 F106 dumo, r = 3 px)', fontsize=10, loc='left')
e_g = t[t.method == 'global'].groupby('counts').err.median(); e_a = t[t.method == 'annulus'].groupby('counts').err.median()
for i, c in enumerate(COL):
    ax[1].bar(i - .2, e_g[c], .4, color='0.6', label='global' if i == 0 else None)
    ax[1].bar(i + .2, e_a[c], .4, color=COL[c], label='annulus' if i == 0 else None)
ax[1].set_xticks(range(3)); ax[1].set_xticklabels([f'LED {c}' for c in COL]); ax[1].legend(fontsize=8)
ax[1].set_ylabel('formal CRNL error per SCA (% per 4.4 dex)'); ax[1].set_title('(b) formal error, median over SCAs', fontsize=10, loc='left')
for (name, c), L_ in cur.items():
    ax[2].plot(xc, np.nanmedian(np.array(L_), 0), 'o-' if name == 'global' else 's--', c=COL[c], ms=3.5,
               lw=2 if name == 'global' else 1.4, label=f'LED {c}, {name}')
ax[2].axhline(0, c='k', lw=.6); ax[2].set_xscale('log'); ax[2].set_ylim(-.12, .2); ax[2].legend(fontsize=7, ncol=2)
ax[2].set_xlabel('lamp-off aperture flux F (DN/s, r = 3 px)'); ax[2].set_ylabel('(Δ − model) / ΣP, %  (median of 18 SCAs)')
ax[2].set_title('(c) residual after each fit (faint third = 0)', fontsize=10, loc='left')
fig.tight_layout(); fig.savefig(out, dpi=130, bbox_inches='tight'); print(out)
print(w.groupby('counts')[['global', 'annulus', 'diff']].agg(['median', 'std']).round(3).to_string())
print('formal err', e_g.round(3).to_dict(), e_a.round(3).to_dict())
