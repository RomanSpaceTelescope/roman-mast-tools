"""F184 confirmation of F158 gold candidates (note §7).
For each gold candidate: forced PSF photometry in every F184 epoch mosaic (same grid, same method as events.py:
local sky from an 8-14 px annulus, empirical PSF of the tile's all-epoch F184 image, sub-pixel shift).
Baseline = inverse-variance mean of F184 epochs whose plan is quiet in F158 (F158 dflux < 3 sigma);
plan 03 (no F158) is measured but kept out of the baseline.
confirmed = some plan with F158 >= 3 sigma also has F184 dflux >= 3 sigma.
  python scripts/sn1084/confirm_f184.py     -> <root184>/events/confirm_f184.csv, lc_f184.csv; money plot"""
import argparse, os, sys, numpy as np, pandas as pd
from scipy import ndimage
sys.path.insert(0, os.path.dirname(__file__))
from diff import load, empirical_psf
from events import epoch_tile_paths
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 10})
ap = argparse.ArgumentParser()
ap.add_argument('--root158', default='/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/transients')
ap.add_argument('--root184', default='/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/transients_F184')
ap.add_argument('--fig', default='notes/figures/sn1084/real')
a = ap.parse_args()
gold = pd.read_csv(f'{a.root158}/events/gold.csv')
lc158 = pd.read_csv(f'{a.root158}/events/lightcurves.csv'); lc158['sig'] = lc158.dflux / lc158.dflux_err
paths = epoch_tile_paths(a.root184); plans = sorted(paths)
print('F184 plans', plans, '| gold', len(gold))
yy, xx = np.mgrid[-15:16, -15:16]; ann = (np.hypot(xx, yy) >= 8) & (np.hypot(xx, yy) <= 14)
rows = []
for tile, cs in gold.groupby('tile'):
    have = [p for p in plans if tile in paths[p]]
    if not have:
        continue
    S, W, E = {}, {}, {}
    for p in have:
        S[p], W[p], _, _ = load(paths[p][tile]); E[p] = np.where(W[p] > 0, 1 / np.sqrt(np.maximum(W[p], 1e-30)), np.inf)
    Ws = sum(W.values()); C = sum(S[p] * W[p] for p in have) / np.maximum(Ws, 1e-30)
    P, npsf = empirical_psf(C, Ws); h = P.shape[0] // 2
    X0, Y0 = int(tile[1:3]) * 4096, int(tile[4:6]) * 4096
    for _, c in cs.iterrows():
        lx, ly = c.x - X0, c.y - Y0; ix, iy = int(round(lx)), int(round(ly))
        if not (15 <= ix < 4081 and 15 <= iy < 4081):
            continue
        Ps = ndimage.shift(P, (ly - iy, lx - ix), order=3)
        for p in have:
            s = S[p][iy - 15:iy + 16, ix - 15:ix + 16].astype(float); e = E[p][iy - 15:iy + 16, ix - 15:ix + 16]
            core = (slice(15 - h, 16 + h),) * 2
            if not np.isfinite(e[core]).all():
                continue
            cut = s[core] - np.median(s[ann]); wgt = Ps / e[core] ** 2
            rows.append(dict(cid=c.cid, plan=p, flux=(cut * wgt).sum() / (Ps * wgt).sum(), flux_err=1 / np.sqrt((Ps * wgt).sum())))
    print(tile, len(cs), 'cands, PSF from', npsf, flush=True)
lc = pd.DataFrame(rows); lc['plan'] = lc.plan.astype(str).str.zfill(2)
lc158['plan'] = lc158.plan.astype(str).str.zfill(2)
out = []
for cid, l in lc.groupby('cid'):
    f8 = lc158[lc158.cid == cid].set_index('plan')
    quiet = [p for p in l.plan if p in f8.index and f8.loc[p, 'sig'] < 3]
    on = [p for p in l.plan if p in f8.index and f8.loc[p, 'sig'] >= 3]
    q = l[l.plan.isin(quiet)]
    if len(q) == 0 or not on:
        out.append(dict(cid=cid, n_on=len(on), confirmed=np.nan)); continue
    wq = 1 / q.flux_err ** 2; base = (q.flux * wq).sum() / wq.sum(); eb = 1 / np.sqrt(wq.sum())
    idx = lc.cid == cid
    lc.loc[idx, 'dflux'] = lc.loc[idx, 'flux'] - base; lc.loc[idx, 'dflux_err'] = np.hypot(lc.loc[idx, 'flux_err'], eb)
    lo = lc[idx & lc.plan.isin(on)]; s184 = lo.dflux / lo.dflux_err
    best = lo.loc[s184.idxmax()]
    out.append(dict(cid=cid, n_on=len(on), n_quiet=len(quiet), f184_max_sig=float(s184.max()), plan_max=best.plan,
                    dflux184=float(best.dflux), dflux158=float(f8.loc[best.plan, 'dflux']),
                    quiet_chi2=float(np.mean(((q.flux - base) / q.flux_err) ** 2)), confirmed=bool(s184.max() >= 3)))
res = gold.merge(pd.DataFrame(out), on='cid', how='left')
os.makedirs(f'{a.root184}/events', exist_ok=True)
res.to_csv(f'{a.root184}/events/confirm_f184.csv', index=False); lc.to_csv(f'{a.root184}/events/lc_f184.csv', index=False)
t = res[res.confirmed.notna()]
print('testable', len(t), 'confirmed', int(t.confirmed.sum()))
print(t.groupby('peak_plan').confirmed.agg(['size', 'sum']).to_string())
# money plot: F184 vs F158 change in the brightest-F158 epoch measured in both filters
fig, ax = plt.subplots(1, 2, figsize=(12, 5))
for k, col in [(True, '#d62728'), (False, '#7f7f7f')]:
    s = t[t.confirmed == k]
    ax[0].loglog(s.dflux158.clip(1e-3), s.dflux184.clip(1e-3), '.', color=col, ms=4, label=f"{'confirmed' if k else 'not confirmed'} ({len(s)})")
x = np.logspace(-3, 1, 10); ax[0].plot(x, x, 'k:', lw=1, label='same flux density')
ax[0].set_xlabel('F158 ΔF (MJy/sr·px)'); ax[0].set_ylabel('F184 ΔF, same plan'); ax[0].legend(); ax[0].set_title('a real change shows up in both filters')
ax[1].hist(t.f184_max_sig.clip(-10, 60), bins=70, color='#1f77b4'); ax[1].axvline(3, color='k', ls=':')
ax[1].set_xlabel('F184 significance in an F158-on epoch'); ax[1].set_ylabel('gold candidates'); ax[1].set_yscale('log')
ax[1].set_title(f"{int(t.confirmed.sum())} / {len(t)} testable gold candidates confirmed")
fig.tight_layout(); fig.savefig(f'{a.fig}/f184_confirm.png', dpi=130)
