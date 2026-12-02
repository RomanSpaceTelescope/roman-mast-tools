"""Vet an external transient list (RT26* names) with single-L2-exposure photometry in F129/F158/F184.
Reads <root>/events/l2_points_<F>_rt26/part*.pkl (from l2_points.py --pos-csv ... --tag rt26).
Per object and filter: baseline = median aperture flux in plans before 2026-10-20 (plans 02-08) that are 'quiet';
per plan: inverse-variance mean change, S/N, fraction of exposures >= 3 sigma, number of distinct detector pixel groups
(SCA, 3x3 px) among exposures >= 3 sigma, and the largest share of positive flux on one pixel group.
  python scripts/sn1084/rt26_vet.py
"""
import glob, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 8})
ROOT = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/transients/events'
FIG = '/home/mrizzo/roman-mast-tools/notes/figures/sn1084/real'
L = pd.read_csv(f'{ROOT}/rt26_list.tsv', sep='\t').set_index('name')
COL = {'F129': '#2ca02c', 'F158': '#1f77b4', 'F184': '#d62728'}; t0 = 61314.47
D = {}
for F in COL:
    parts = sorted(glob.glob(f'{ROOT}/l2_points_{F}_rt26/part*.pkl'))
    if parts:
        D[F] = pd.DataFrame(sum([pd.read_pickle(f) for f in parts], []))
        D[F].drop(columns='stamp').to_csv(f'{ROOT}/l2_points_{F}_rt26/exposures.csv', index=False)
BASE = ['02', '03', '04', '05', '06', '08']           # day 0-13; all reported first_seen are >= day 28 except RT26kxl (day 4)

def per_plan(g, base_pl):
    b = g[g.plan.isin(base_pl)]
    base = b.ap_flux.median() if len(b) else np.nan
    g = g.assign(dF=g.ap_flux - base, eF=np.hypot(g.ap_err, 0.03 * abs(base)))
    g['sig'] = g.dF / g.eF; g['pix'] = list(zip(g.sca, (g.x // 3).astype(int), (g.y // 3).astype(int)))
    rows = []
    for p, q in g.groupby('plan'):
        w = 1 / q.eF ** 2; m = (q.dF * w).sum() / w.sum(); e = 1 / np.sqrt(w.sum())
        sc = q.dF.std() / np.sqrt(len(q)) if len(q) > 2 else e
        pos = q[q.dF > 0]; ff = pos.groupby('pix').dF.sum().max() / pos.dF.sum() if len(pos) else np.nan
        rows.append(dict(plan=p, mjd=q.mjd.mean(), n=len(q), dF=m, err=max(e, sc), snr=m / max(e, sc),
                         frac3=float((q.sig >= 3).mean()), npix3=q[q.sig >= 3].pix.nunique(), top_pix_ff=ff))
    return pd.DataFrame(rows), g

S, G = [], {}
for name in L.index:
    for F, d in D.items():
        g = d[d.cid == name]
        if not len(g): continue
        # if the object is already 'on' in a baseline plan (RT26kxl first_seen day 4) keep only plans 02-04 as baseline
        bp = ['02', '03'] if L.loc[name, 'first_seen'] < '2026-10-10' else BASE
        P, gg = per_plan(g, bp); G[name, F] = (P, gg)
        for _, r in P.iterrows(): S.append(dict(name=name, filter=F, **r))
S = pd.DataFrame(S); S.to_csv(f'{ROOT}/rt26_perplan.csv', index=False)

# verdict per object: an 'on' plan = S/N >= 5, frac3 >= 0.5, >= 2 pixel groups at >= 3 sigma, top_pix_ff <= 0.6
S['on'] = (S.snr >= 5) & (S.frac3 >= 0.5) & (S.npix3 >= 2) & (S.top_pix_ff <= 0.6)
S['on1pix'] = (S.snr >= 5) & (S.frac3 >= 0.5) & ~S['on']                 # bright but only one pixel group
V = []
for name in L.index:
    s = S[S.name == name]
    late = s[s.mjd - t0 > 20]
    V.append(dict(name=name, broker=L.loc[name, 'lc_real_bogus'], filters_broker=L.loc[name, 'filters'],
                  on_plans=' '.join(f'{r['filter'][1:]}:{r.plan}' for _, r in s[s.on].iterrows()),
                  onepix_plans=' '.join(f'{r['filter'][1:]}:{r.plan}' for _, r in s[s.on1pix].iterrows()),
                  n_on=int(s.on.sum()), n_filt_on=s[s.on]['filter'].nunique(),
                  max_snr=s.snr.max(), early_max_snr=s[s.mjd - t0 < 14].snr.abs().max()))
V = pd.DataFrame(V)
V['verdict'] = np.select([(V.n_filt_on >= 2), (V.n_on >= 2), (V.n_on == 1), V.onepix_plans.str.len() > 0],
                         ['real: >= 2 filters', 'real: 1 filter, >= 2 plans', 'weak: 1 plan', 'artefact: one detector pixel'], 'not detected')
V.to_csv(f'{ROOT}/rt26_verdict.csv', index=False); print(V.to_string()); print()
print(S[S.mjd - t0 > 20].round(2).to_string())

# figure: one row per object, light curve (all 3 filters) + early/late mean stamp in the brightest late filter
n = len(L); fig, ax = plt.subplots(n, 2, figsize=(12, 2.0 * n), gridspec_kw={'width_ratios': [1.8, 1]}, squeeze=False)
for r, name in enumerate(L.index):
    A = ax[r, 0]; best = None
    for F in COL:
        if (name, F) not in G: continue
        P, gg = G[name, F]
        A.plot(gg.mjd - t0, gg.dF, '.', color=COL[F], alpha=.2, ms=2)
        A.errorbar(P.mjd - t0, P.dF, P.err, fmt='o-', color=COL[F], ms=4, lw=1, label=F)
        lp = P[P.mjd - t0 > 20]
        if len(lp) and (best is None or lp.snr.max() > best[1]): best = (F, lp.snr.max())
    A.axhline(0, color='k', lw=.4); A.set_ylabel('ΔF r=2px'); A.legend(fontsize=6, loc='upper left', ncol=3)
    v = V.set_index('name').loc[name]
    A.set_title(f'{name}  ({L.loc[name, "lc_real_bogus"]} in list; {L.loc[name, "filters"]})  →  {v.verdict}', fontsize=8, loc='left')
    if r == n - 1: A.set_xlabel('days since 2026-10-01')
    B = ax[r, 1]; B.axis('off')
    if best:
        gg = G[name, best[0]][1]; e = gg[gg.mjd - t0 < 14]; l = gg[gg.mjd - t0 > 20]
        if len(e) and len(l):
            Es = np.nanmean(np.stack(e.stamp.values), 0); Ls = np.nanmean(np.stack(l.stamp.values), 0)
            sep = np.full((15, 1), np.nan); vmax = np.nanpercentile(Ls, 99.5)
            B.imshow(np.hstack([Es, sep, Ls, sep, Ls - Es]), origin='lower', cmap='gray_r', vmin=-.3 * vmax, vmax=vmax)
            B.set_title(f'{best[0]} mean L2: day<14 | day>20 | diff', fontsize=7)
fig.tight_layout(); fig.savefig(f'{FIG}/rt26_vet.png', dpi=110); print('wrote', f'{FIG}/rt26_vet.png')
