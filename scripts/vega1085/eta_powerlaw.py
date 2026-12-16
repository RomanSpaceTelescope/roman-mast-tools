"""η(λ) per arm (A1, A2, B1, B2) from mf_glow, fitted with η = η0·(λ/1 µm)^q:
joint fit over all filters (in band, ±0.02 µm from the edges) and per filter.
Usage: python eta_powerlaw.py OUT FIGDIR  -> money_eta_powerlaw.png, OUT/matched/eta_powerlaw.json"""
import os, sys, json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import roman_psf_grating as g
plt.rcParams.update({'font.family': 'serif', 'font.size': 10})
out, figs = sys.argv[1:3]
FC = {'F062': '#4060c0', 'F087': '#30a060', 'F146': '#c04040'}
res = {}
fig, ax = plt.subplots(2, 2, figsize=(14, 10), sharex=True)
for k, arm in enumerate(('A1', 'A2', 'B1', 'B2')):
    a = ax[k // 2, k % 2]; X, Y, GW = [], [], []; res[arm] = {}
    for f in ('F062', 'F087', 'F146'):
        if f == 'F062' and arm[0] == 'A':
            continue                                   # saturated
        z = np.load(f'{out}/matched/matched_{f}_{arm[0]}.npz')
        grid = z['grid']; lo, hi, _ = g.band(f)
        sel = z['arm'] == arm
        E = z['eta_mf_glow'][sel]
        med = np.nanmedian(E, 0)
        lo16, hi84 = np.nanpercentile(E, [16, 84], 0)
        w = (grid > lo + 0.02) & (grid < hi - 0.02) & np.isfinite(med) & (med > 0)
        a.fill_between(grid[w], lo16[w], hi84[w], color=FC[f], alpha=0.2, lw=0)
        a.plot(grid[w], med[w], c=FC[f], lw=1.5, label=f'{f} ({sel.sum()} traces, 16–84 %)')
        q, l0 = np.polyfit(np.log(grid[w]), np.log(med[w]), 1)
        res[arm][f] = float(q)
        a.plot(grid[w], np.exp(l0) * grid[w] ** q, c=FC[f], ls=':', lw=1, label=f'{f} alone: q = {q:+.2f}')
        X.append(np.log(grid[w])); Y.append(np.log(med[w])); GW.append(grid[w])
    # common slope, free scale per filter (filters differ by a constant factor)
    n = len(X); Fi = np.concatenate([np.full(len(x), i) for i, x in enumerate(X)])
    Xc, Yc = np.concatenate(X), np.concatenate(Y)
    cc, *_ = np.linalg.lstsq(np.c_[Xc, np.eye(n)[Fi]], Yc, rcond=None)
    rr = Yc - np.c_[Xc, np.eye(n)[Fi]] @ cc
    res[arm]['common_q'] = float(cc[0]); res[arm]['common_rms_dex'] = float(np.std(rr) / np.log(10))
    res[arm]['scale_vs_F146'] = {f_: float(np.exp(cc[1 + i] - cc[n])) for i, f_ in
                                 enumerate([f for f in ('F062', 'F087', 'F146') if not (f == 'F062' and arm[0] == 'A')])}
    for i, gw in enumerate(GW):
        a.plot(gw, np.exp(cc[1 + i]) * gw ** cc[0], c='orange', lw=2.2, alpha=0.9,
               label=f'common slope + scale per filter: q = {cc[0]:+.2f} (rms {res[arm]["common_rms_dex"]:.3f} dex)' if i == 0 else None)
    X, Y = Xc, Yc
    q, l0 = np.polyfit(X, Y, 1)
    q2 = np.median(Y + 2 * X)                          # best λ^-2 normalisation
    res[arm]['joint'] = float(q); res[arm]['joint_rms_dex'] = float(np.std(Y - (q * X + l0)) / np.log(10))
    res[arm]['lam-2_rms_dex'] = float(np.std(Y - (q2 - 2 * X)) / np.log(10))
    L = np.linspace(0.45, 2.05, 100)
    a.plot(L, np.exp(l0) * L ** q, 'k-', lw=1.2, label=f'joint fit: q = {q:+.2f}  (rms {res[arm]["joint_rms_dex"]:.3f} dex)')
    a.plot(L, np.exp(q2) * L ** -2.0, 'm--', lw=1.2, label=f'λ$^{{-2}}$  (rms {res[arm]["lam-2_rms_dex"]:.3f} dex)')
    a.set_xscale('log'); a.set_yscale('log'); a.grid(alpha=0.3, which='both')
    a.set_xticks([0.5, 0.6, 0.8, 1.0, 1.2, 1.5, 2.0]); a.set_xticklabels(['0.5', '0.6', '0.8', '1.0', '1.2', '1.5', '2.0'])
    a.set_title(f'arm {arm}: η(λ) = η$_0$ λ$^q$'); a.legend(fontsize=7.5, loc='lower left')
    a.set_ylabel("η: fraction of Vega's light in this arm")
for a in ax[1]: a.set_xlabel('λ (µm)')
fig.suptitle('PID 1085 Vega: grating efficiency per arm (mf_glow), power-law fits', y=0.995)
plt.tight_layout(); plt.savefig(f'{figs}/money_eta_powerlaw.png', dpi=130); plt.close()
json.dump(res, open(f'{out}/matched/eta_powerlaw.json', 'w'), indent=1)
print(json.dumps(res, indent=1))
