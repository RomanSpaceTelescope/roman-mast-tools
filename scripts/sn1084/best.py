"""Rank F158 candidates into a 'gold' list and draw its gallery.
gold = class transient|variable_point, peak SNR >= 10, >= 2 light-curve epochs at >= 3 sigma,
       quiet epochs chi2/dof < 3, seed-stamp elongation <= 1.3.
python scripts/sn1084/best.py [--root R] [--n 18]"""
import argparse, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 9})
ap = argparse.ArgumentParser(); ap.add_argument('--root', default='/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/transients')
ap.add_argument('--n', type=int, default=18); ap.add_argument('--cids', default=None, help='comma list: plot only these, in this order'); ap.add_argument('--name', default='gold'); ap.add_argument('--out', default='notes/figures/sn1084/real')
a = ap.parse_args()
cd = pd.read_csv(f'{a.root}/events/candidates.csv'); lc = pd.read_csv(f'{a.root}/events/lightcurves.csv')
lc['sig'] = lc.dflux / lc.dflux_err
g = lc.groupby('cid')
n3 = g.sig.apply(lambda s: int((s >= 3).sum())).rename('n_ep3')
chi = g.sig.apply(lambda s: float(np.mean(s[s < 3] ** 2)) if (s < 3).sum() else np.nan).rename('quiet_chi2')
cd = cd.join(n3, on='cid').join(chi, on='cid')
gold = cd[cd['class'].isin(['transient', 'variable_point']) & (cd.peak_snr >= 10) & (cd.n_ep3 >= 2)
          & (cd.quiet_chi2 < 3) & (cd.elong <= 1.3)].sort_values('peak_snr', ascending=False)
gold.to_csv(f'{a.root}/events/gold.csv', index=False)
print(len(cd), 'candidates ->', len(gold), 'gold'); print(gold.peak_plan.value_counts().sort_index().to_dict())
print(gold.head(a.n)[['cid', 'class', 'ra', 'dec', 'peak_plan', 'peak_snr', 'peak_mag', 'n_ep3', 'quiet_chi2', 'elong']].to_string(index=False))
st = np.load(f'{a.root}/events/stamps.npz'); sidx = {c: i for i, c in enumerate(st['cid'])}
sub = gold.set_index('cid').loc[[int(c) for c in a.cids.split(',')]].reset_index() if a.cids else gold.head(a.n); t0 = lc.mjd.min(); per = 6
for g0 in range(0, len(sub), per):
    s6 = sub.iloc[g0:g0 + per]
    fig, ax = plt.subplots(len(s6), 4, figsize=(11, 2.2 * len(s6)), gridspec_kw={'width_ratios': [1, 1, 1, 2.4]}, squeeze=False)
    for r, (_, c) in enumerate(s6.iterrows()):
        s = st['stamps'][sidx[c.cid]].astype(float); lo, hi = np.nanpercentile(s[1], [5, 99.7]); lim = np.nanpercentile(np.abs(s[2]), 99.5)
        for j, t in enumerate([f'plan {int(c.peak_plan):02d}', 'reference', 'difference']):
            ax[r, j].imshow(s[j], origin='lower', cmap='gray_r' if j < 2 else 'RdBu_r', vmin=lo if j < 2 else -lim, vmax=hi if j < 2 else lim)
            ax[r, j].set_xticks([]); ax[r, j].set_yticks([]); ax[r, j].set_title(t, fontsize=8)
        ax[r, 0].set_ylabel(f"#{c.cid} {c['class']}\nSNR {c.peak_snr:.0f}, {c.peak_mag:.1f} AB", fontsize=8)
        l = lc[lc.cid == c.cid].sort_values('mjd')
        ax[r, 3].errorbar(l.mjd - t0, l.dflux * 1e3, l.dflux_err * 1e3, fmt='o-', color='#d62728', ms=4, lw=1)
        ax[r, 3].axhline(0, color='k', lw=.5); ax[r, 3].set_ylabel('ΔF (10⁻³ MJy/sr·px)', fontsize=7)
        ax[r, 3].set_title(f'RA {c.ra:.5f} Dec {c.dec:+.5f}   {c.n_ep3} epochs ≥3σ', fontsize=8)
    ax[-1, 3].set_xlabel('days since 2026-10-01')
    fig.tight_layout(); fig.savefig(f'{a.out}/{a.name}_{g0 // per:02d}.png', dpi=110); plt.close(fig)
