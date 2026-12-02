"""Money plot for the 4 promising 1084 transients (note §11): F158 + F184 from single L2 exposures.
Per candidate (one row): F158 and F184 mean L2 stamps (baseline plans 02-06 | late plans 09+10 | difference), and both
light curves in uJy (r = 2 px aperture, not aperture-corrected), AB magnitude on the right axis.
  python scripts/sn1084/money_f158_f184.py --cids 25190,3131,31660,31594"""
import argparse, glob, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 9})
ROOT = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/transients/events'
ap = argparse.ArgumentParser(); ap.add_argument('--cids', default='25190,3131,31660,31594')
ap.add_argument('--out', default='/home/mrizzo/roman-mast-tools/notes/figures/sn1084/real/money_f158_f184.png')
a = ap.parse_args(); cids = [int(c) for c in a.cids.split(',')]
PIX = 0.11                                        # arcsec, WFI L2 pixel (nominal)
TO_UJY = 1e12 * (PIX / 206264.806) ** 2           # MJy/sr * px -> uJy  (~0.284)
BASE, LATE, T0 = ['02', '03', '04', '05', '06'], ['09', '10'], 61314.47
cd = pd.read_csv(f'{ROOT}/candidates.csv').set_index('cid').loc[cids]

def load(pattern, dtype_plan=True):
    rows = []
    for f in sorted(glob.glob(pattern)):
        rows += [r for r in pd.read_pickle(f) if int(r['cid']) in cids]
    D = pd.DataFrame(rows); D['plan'] = D.plan.astype(str).str.zfill(2)
    if 'mjd' not in D:
        D['mjd'] = pd.to_datetime(D.start.str[:23]).map(lambda t: t.to_julian_date() - 2400000.5)
    return D
B = {'F158': load(f'{ROOT}/vet_l2/part*.pkl'), 'F184': load(f'{ROOT}/l2_points_F184/part*.pkl')}
COL = {'F158': '#1f5fa8', 'F184': '#c0392b'}

def per_plan(g):  # same estimator as l2_points.py --merge
    base = g[g.plan.isin(BASE)].ap_flux.median()
    g = g.assign(dF=(g.ap_flux - base) * TO_UJY, eF=np.hypot(g.ap_err, 0.03 * abs(base)) * TO_UJY)
    rows = []
    for p, q in g.groupby('plan'):
        w = 1 / q.eF ** 2; m = (q.dF * w).sum() / w.sum(); e = 1 / np.sqrt(w.sum())
        sc = q.dF.std() / np.sqrt(len(q)) if len(q) > 2 else e
        rows.append(dict(plan=p, mjd=q.mjd.mean(), dF=m, err=max(e, sc)))
    return pd.DataFrame(rows), g

fig = plt.figure(figsize=(15, 3.3 * len(cids)))
gs = fig.add_gridspec(len(cids), 4, width_ratios=[1, 1, 0.12, 1.9], wspace=0.08, hspace=0.42)
for r, cid in enumerate(cids):
    for c, band in enumerate(['F158', 'F184']):
        g = B[band][B[band].cid == cid]
        st = lambda pl: np.nanmean(np.stack([s.astype(float) for s in g[g.plan.isin(pl)].stamp]), axis=0)
        b, l = st(BASE), st(LATE); gap = np.full((b.shape[0], 1), np.nan)
        v = np.nanpercentile(l, 99.5)
        A = fig.add_subplot(gs[r, c]); A.imshow(np.hstack([b, gap, l, gap, l - b]), origin='lower', cmap='gray_r',
                                                vmin=-0.3 * v, vmax=v, interpolation='nearest')
        A.set_xticks([7, 23, 39]); A.set_xticklabels(['days 0–13', 'days 28–36', 'late − early'], fontsize=8); A.set_yticks([])
        for x0 in (32,): A.add_patch(plt.Circle((x0 + 7, 7), 2, fill=False, color=COL[band], lw=1))
        A.set_title(f'#{cid} {band}: mean of {len(g)} L2 exp', fontsize=8.5, color=COL[band])
    A = fig.add_subplot(gs[r, 3]); A.set_anchor('E')
    for band in ['F158', 'F184']:
        P, g = per_plan(B[band][B[band].cid == cid])
        A.plot(g.mjd - T0, g.dF, '.', color=COL[band], alpha=.2, ms=3)
        A.errorbar(P.mjd - T0, P.dF, P.err, fmt='o-', color=COL[band], ms=5, lw=1.3, capsize=2, label=f'{band}')
    A.axhline(0, color='k', lw=.5); A.set_ylabel('ΔF in r = 2 px (μJy)')
    lo, hi = A.get_ylim(); A.set_ylim(lo, hi)
    S = A.twinx(); S.set_ylim(lo, hi)
    mags = [25, 25.5, 26, 26.5, 27, 27.5]; fl = [10 ** (-0.4 * (m - 23.9)) for m in mags]
    S.set_yticks([f for f in fl if lo < f < hi]); S.set_yticklabels([f'{m}' for m, f in zip(mags, fl) if lo < f < hi])
    S.set_ylabel('AB mag (aperture)', fontsize=8)
    A.set_title(f'#{cid}  RA {cd.loc[cid].ra:.5f}  Dec {cd.loc[cid].dec:+.5f}', fontsize=9)
    A.legend(fontsize=8, loc='upper left', title='per-plan mean (big) / single L2 exposures (dots)', title_fontsize=7)
    if r == len(cids) - 1: A.set_xlabel('days since 2026-10-01 (MJD 61314.47)')
fig.suptitle('PID 1084: the 4 promising transients brighten in both F158 and F184 at the same epochs' + '\nstamps 15×15 L2 px (1.65″), circle = r = 2 px aperture', fontsize=12, y=0.93)
fig.savefig(a.out, dpi=120, bbox_inches='tight'); print(a.out)
