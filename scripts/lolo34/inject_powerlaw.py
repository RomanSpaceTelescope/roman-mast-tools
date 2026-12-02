"""Test 3: does the star-mode CRNL fit return a flat residual when the data ARE a pure power law?

Uses the real pass 27 F106 LED 300 dumo stamps (lamp-off template T, sky, pedestal, per-pixel sigma).
Cases, each fitted with roman_lolo_fit.fit_lolo exactly as star mode does (aperture r = 3 px, sum of per-pixel model):
  real          D = sum(R + P) observed; model input = lamp-off S           (should reproduce the panel (c) dip)
  inj_clean     D = power law of S (alpha_in) + noise; model input = S       (only the fit machinery)
  inj_noisy     same D, model input = S + lamp-off noise (sig/sqrt2)         (noisy model input, as in real data)
usage: python inject_powerlaw.py <stamps dir> <out.png> [alpha_in ...]
"""
import sys, os, glob
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import roman_lolo_fit as L

sdir, out = sys.argv[1:3]
alphas = [float(a) for a in sys.argv[3:]] or [0.999, 0.99]
yy, xx = np.mgrid[-7:8, -7:8]; ap = (xx ** 2 + yy ** 2) <= 9
e = np.geomspace(3, 2500, 16); xc = np.sqrt(e[:-1] * e[1:])
rng = np.random.default_rng(7)


def curve(F, D, M, Psum):
    r = 100 * (D - M) / Psum; r = r - np.median(r[F < np.quantile(F, 1 / 3)])
    return np.array([np.median(r[(F >= lo) & (F < hi)]) if ((F >= lo) & (F < hi)).sum() >= 15 else np.nan
                     for lo, hi in zip(e[:-1], e[1:])])


rows, curves = [], {}
for f in sorted(glob.glob(f'{sdir}/*_f106_sca*_c300.npz')):
    z = np.load(f); sca = int(f.split('_sca')[1][:2])
    T, R, sig, sky, P = z['T'], z['R'], z['sig'], float(z['sky']), float(z['P_med'])
    g = np.isfinite(T[:, ap]).all(1) & np.isfinite(R[:, ap]).all(1) & np.isfinite(sig[:, ap]).all(1)
    T, R, sig = T[g][:, ap].astype(float), R[g][:, ap].astype(float), sig[g][:, ap].astype(float)
    S = T + sky; F = T.sum(1); Pm = np.full_like(S, P); Psum = Pm.sum(1); sD = np.sqrt((sig ** 2).sum(1))
    cases = {'real': (R.sum(1) + Psum, S)}
    for a in alphas:
        phi = L.true_pedestal(Pm, sky, a, 1.0)
        D = L.delta_model(S, phi, a).sum(1) + rng.normal(0, 1, len(S)) * sD
        cases[f'inj_clean a={a}'] = (D, S)
        cases[f'inj_noisy a={a}'] = (D, S + rng.normal(0, 1, S.shape) * sig / np.sqrt(2))
    for name, (D, Sin) in cases.items():
        b = dict(kind='star', S=Sin, P=Pm, D=D, sig=sD, sky=sky)
        res = L.fit_lolo([b])
        M = L._block_model(b, res['alpha'], res['k'][0], L.S_CAL_DEFAULT)
        curves.setdefault(name, []).append(curve(F, D, M, Psum))
        rows.append(dict(sca=sca, case=name, alpha=res['alpha'], alpha_err=res['alpha_err'],
                         crnl_4p4=float(L.crnl_pct_per_4p4dex(res['alpha']))))
    print(sca, len(S), flush=True)

t = pd.DataFrame(rows); t.to_csv(out.replace('.png', '_fits.csv'), index=False)
med = {k: np.nanmedian(np.array(v), 0) for k, v in curves.items()}
pd.DataFrame(med, index=xc).to_csv(out.replace('.png', '_curves.csv'))
fig, ax = plt.subplots(1, 2, figsize=(14, 5.2), gridspec_kw=dict(width_ratios=[1.4, 1]))
sty = {'real': dict(c='k', lw=2.6)}
cols = plt.cm.tab10.colors
for i, a in enumerate(alphas):
    sty[f'inj_clean a={a}'] = dict(c=cols[i], ls='--', lw=1.6); sty[f'inj_noisy a={a}'] = dict(c=cols[i], lw=1.8)
for k, m in med.items():
    ax[0].plot(xc, m, marker='o', ms=3.5, label=k, **sty[k])
ax[0].axhline(0, c='0.5', lw=.6); ax[0].set_xscale('log'); ax[0].set_ylim(-.12, .2)
ax[0].set_xlabel('lamp-off aperture flux F (DN/s, r = 3 px)'); ax[0].set_ylabel('(Δ − fitted model) / ΣP, %  (median of 18 SCAs)')
ax[0].legend(fontsize=8); ax[0].set_title('pass 27 F106 LED 300 stamps: real data vs injected pure power law\n'
                                         'dashed = noiseless model input, solid = model input with lamp-off noise', fontsize=10, loc='left')
s = t.groupby('case').agg(m=('crnl_4p4', 'median'), sd=('crnl_4p4', 'std'))
for i, (k, r) in enumerate(s.iterrows()):
    ax[1].errorbar(r.m, i, xerr=r.sd, fmt='o', c=sty[k]['c'])
for a in alphas:
    ax[1].axvline(float(L.crnl_pct_per_4p4dex(a)), c='0.6', ls=':', lw=1)
ax[1].set_yticks(range(len(s))); ax[1].set_yticklabels(s.index, fontsize=8)
ax[1].set_xlabel('fitted CRNL (% per 4.4 dex); dotted = injected'); ax[1].set_title('recovered CRNL (median ± SCA scatter)', fontsize=10)
fig.tight_layout(); fig.savefig(out, dpi=130, bbox_inches='tight'); print(out); print(s.round(3))
