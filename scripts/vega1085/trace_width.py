"""Does the grating trace broaden with λ, and what does the fixed-P optimal
extraction lose? From the side-subtracted strips saved per exposure (Z_side,
|d| <= 20 px, fitted trace). Per filter and feature, in λ bins: stack the
normalised cross profiles (median over exposures and arms), measure the
Gaussian σ and the second moment within |d| <= 8, and compare the fixed-P
amplitude (P = in-band median, |d| <= 4, as in extract.py) with a box sum over
|d| <= 8 minus a linear background from 9..14 px.
Usage: python trace_width.py OUT FIGDIR"""
import os, sys, glob, json, numpy as np, pandas as pd, matplotlib, warnings
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from scipy.ndimage import binary_dilation
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import roman_psf_grating as g
warnings.filterwarnings('ignore'); plt.rcParams.update({'font.family': 'serif', 'font.size': 10})
out, figs = sys.argv[1:3]
D = json.load(open(f'{out}/dispersion_refit.json'))
PS = pd.read_csv(f'{out}/platescale.csv', dtype={'visit': str})
SC = {'A': 'scale_60', 'B': 'scale_0'}
CASES = [('F062', 'B'), ('F087', 'A'), ('F087', 'B'), ('F146', 'A'), ('F146', 'B')]
acc = {c: [] for c in CASES}
for p in sorted(glob.glob(f'{out}/parts/*.npz')):
    z = np.load(p); m = json.loads(str(z['meta'])); f = m['filter'].upper()
    ps = PS[PS.visit == m['visit']]
    for feat in 'AB':
        if (f, feat) not in acc:
            continue
        th, r0 = D[f'{f}_{feat}']['full']['theta'], D[f'{f}_{feat}']['full']['rho0']
        s = float(ps[SC[feat]].iloc[0]) if len(ps) else PS[SC[feat]].median()
        lam = (z['r'] * s - r0) / th
        for arm in (feat + '1', feat + '2'):
            Z = z[arm + '_Z_side'].astype(float)
            bad = binary_dilation(z[arm + '_satfrac'] > 0, iterations=3)
            Z[bad] = np.nan
            acc[(f, feat)].append((lam, Z, z[arm + '_P']))
d = np.arange(-20, 21, dtype=float)
gauss = lambda x, a, mu, sg, c: a * np.exp(-0.5 * ((x - mu) / sg) ** 2) + c
res = {}
fig, ax = plt.subplots(2, 2, figsize=(14, 9))
cols = {'F062': '#4060c0', 'F087': '#30a060', 'F146': '#c04040'}
for (f, feat), L in acc.items():
    lo, hi, _ = g.band(f)
    edges = np.linspace(lo + 0.01, hi - 0.01, 9 if f != 'F146' else 15)
    rows = []
    for a, b in zip(edges[:-1], edges[1:]):
        prof, ropt, rbox = [], [], []
        for lam, Z, P in L:
            sel = (lam >= a) & (lam < b)
            if sel.sum() < 3:
                continue
            V = Z[sel]
            # linear background from 9..14 px both sides, per row
            side = (np.abs(d) >= 9) & (np.abs(d) <= 14)
            for v in V:
                ok = side & np.isfinite(v)
                if ok.sum() < 6 or not np.isfinite(v[np.abs(d) <= 8]).all():
                    continue
                c = np.polyfit(d[ok], v[ok], 1)
                w = v - np.polyval(c, d)
                box = w[np.abs(d) <= 8].sum()
                on = np.abs(d) <= 4
                opt = (w[on] * P).sum() / (P ** 2).sum()
                if box > 0:
                    prof.append(w / box); ropt.append(opt); rbox.append(box)
        if len(prof) < 20:
            continue
        mp = np.nanmedian(prof, 0)
        try:
            q, _ = curve_fit(gauss, d, mp, p0=[mp.max(), 0, 1.5, 0])
            sg = abs(q[2])
        except RuntimeError:
            sg = np.nan
        core = np.abs(d) <= 8
        m2 = np.sqrt(np.sum(np.clip(mp[core], 0, None) * d[core] ** 2) / np.sum(np.clip(mp[core], 0, None)))
        rows.append({'lam': 0.5 * (a + b), 'sigma_gauss': sg, 'rms_8px': m2,
                     'opt_over_box': float(np.median(np.array(ropt) / np.array(rbox))),
                     'frac_in_4px': float(np.sum(mp[np.abs(d) <= 4]) / np.sum(mp[core])), 'n': len(prof)})
    R = pd.DataFrame(rows); res[f'{f}_{feat}'] = R.to_dict('list')
    i = 'AB'.index(feat)
    ax[0, i].plot(R.lam, R.sigma_gauss, 'o-', c=cols[f], label=f'{f} Gaussian σ')
    ax[0, i].plot(R.lam, R.rms_8px, 's--', c=cols[f], mfc='none', label=f'{f} rms within ±8 px')
    ax[1, i].plot(R.lam, R.opt_over_box / np.nanmedian(R.opt_over_box), 'o-', c=cols[f],
                  label=f'{f}: fixed-P amplitude ÷ ±8 px box (÷ median)')
    ax[1, i].plot(R.lam, R.frac_in_4px / np.nanmedian(R.frac_in_4px), 's--', c=cols[f], mfc='none',
                  label=f'{f}: fraction within ±4 px (÷ median)')
for i, feat in enumerate('AB'):
    ax[0, i].set_title(f'feature {feat}: cross-trace width vs λ'); ax[0, i].set_ylabel('px'); ax[0, i].legend(fontsize=7)
    ax[1, i].set_title(f'feature {feat}: chromatic loss of the fixed-P extraction'); ax[1, i].axhline(1, c='k', lw=0.5)
    ax[1, i].set_xlabel('λ (µm)'); ax[1, i].legend(fontsize=7); ax[1, i].set_ylim(0.85, 1.1)
    for a in ax[:, i]:
        a.grid(alpha=0.3)
plt.tight_layout(); plt.savefig(f'{figs}/trace_width_vs_lambda.png', dpi=110)
json.dump(res, open(f'{out}/trace_width.json', 'w'), indent=1, default=float)
for k, v in res.items():
    R = pd.DataFrame(v)
    print(k, R[['lam', 'sigma_gauss', 'rms_8px', 'opt_over_box', 'frac_in_4px']].round(3).iloc[[0, len(R) // 2, -1]].to_string(index=False))
