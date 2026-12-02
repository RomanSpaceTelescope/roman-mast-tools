"""Per-exposure L2 photometry at a few sky positions in any filter (note §10) — no mosaics needed.
Stage 1 (SLURM array over exposures): stream every SCA of every exposure of --filter in PID 1084, invert each SCA's gwcs at
the positions, keep 15x15 stamps and an r = 2 px aperture flux (sky = 5-7 px annulus median, DQ-clean pixels).
Stage 2 (--merge): change = flux - median of the baseline plans; inverse-variance mean per plan; light curve vs F158.
  python scripts/sn1084/l2_points.py --filter F184 --cids 25190,3131,31660,31594 --task-index i --ntasks 8
  python scripts/sn1084/l2_points.py --filter F184 --cids ... --merge [--base-plans 02,03,05,06]"""
import argparse, glob, os, sys, numpy as np, pandas as pd
ROOT = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/transients'
ap = argparse.ArgumentParser(); ap.add_argument('--filter', default='F184'); ap.add_argument('--cids', default='')
ap.add_argument('--pos-csv', default='', help='CSV/TSV with name,ra,dec: measure these instead of candidates.csv cids (stage 1 only)')
ap.add_argument('--tag', default='')
ap.add_argument('--task-index', type=int, default=0); ap.add_argument('--ntasks', type=int, default=1); ap.add_argument('--merge', action='store_true')
ap.add_argument('--base-plans', default='02,03,04,05,06'); ap.add_argument('--fig', default='/home/mrizzo/roman-mast-tools/notes/figures/sn1084/real')
a = ap.parse_args(); H = 7
OUT = f'{ROOT}/events/l2_points_{a.filter}' + (f'_{a.tag}' if a.tag else ''); os.makedirs(OUT, exist_ok=True)
if a.pos_csv:
    cd = pd.read_csv(a.pos_csv, sep=None, engine='python').rename(columns={'name': 'cid'}).set_index('cid'); cids = list(cd.index)
else:
    cids = [int(c) for c in a.cids.split(',')]; cd = pd.read_csv(f'{ROOT}/events/candidates.csv').set_index('cid').loc[cids]
if not a.merge:
    sys.path.insert(0, '/home/mrizzo/roman-mast-tools'); import roman_mast as rm, roman_fits as rf
    res = rm.list_data(program=1084, optical_element=a.filter, data_level=2)
    exps = sorted(res.exposures, key=lambda e: (e.visit_id, int(e.exposure)))[a.task_index::a.ntasks]
    yy, xx = np.mgrid[-H:H + 1, -H:H + 1]; rr = np.hypot(xx, yy); out = []
    for e in exps:
        scas = list(e.scas)
        for i0 in range(0, len(scas), 6):
            dms = rf.stream_materialized(e, res.missions, scas=scas[i0:i0 + 6], show_progress=False, max_workers=6)
            for sca, dm in dms.items():
                if dm is None: continue
                x, y = dm.meta.wcs.invert(cd.ra.values, cd.dec.values, with_bounding_box=False)
                for k, cid in enumerate(cids):
                    X, Y = float(np.atleast_1d(x)[k]), float(np.atleast_1d(y)[k])
                    if not (np.isfinite(X) and H <= X < 4087 - H and H <= Y < 4087 - H): continue
                    ix, iy = int(round(X)), int(round(Y)); sl = (slice(iy - H, iy + H + 1), slice(ix - H, ix + H + 1))
                    d = np.asarray(dm.data[sl], float); er = np.asarray(dm.err[sl], float); dq = np.asarray(dm.dq[sl], np.uint32)
                    sky = np.nanmedian(d[(rr >= 5) & (rr <= 7) & (dq == 0)]); ok = (rr <= 2) & np.isfinite(d)
                    out.append(dict(cid=cid, visit_id=e.visit_id, plan=e.visit_id[5:7], exposure=int(e.exposure), sca=int(sca), x=X, y=Y,
                                    ap_flux=float(np.nansum(d[ok] - sky)), ap_err=float(np.sqrt(np.nansum(er[ok] ** 2))),
                                    dq_or=int(np.bitwise_or.reduce(dq[H - 1:H + 2, H - 1:H + 2].ravel())),
                                    mjd=float(dm.meta.exposure.start_time.mjd), stamp=(d - sky).astype(np.float32)))
            dms.clear()
        print(e.visit_id, e.exposure, len(out), flush=True)
    pd.to_pickle(out, f'{OUT}/part{a.task_index:02d}.pkl'); sys.exit()
# ---------------- merge
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 9})
D = pd.DataFrame(sum([pd.read_pickle(f) for f in sorted(glob.glob(f'{OUT}/part*.pkl'))], []))
D.drop(columns='stamp').to_csv(f'{OUT}/exposures.csv', index=False)
V = pd.read_csv(f'{ROOT}/events/vet_l2_exposures.csv', dtype={'visit_id': str}); V['plan'] = V.plan.astype(str).str.zfill(2)
V['mjd'] = pd.to_datetime(V.start.str[:23]).map(lambda t: t.to_julian_date() - 2400000.5)
base_pl = a.base_plans.split(',')
def per_plan(g):
    b = g[g.plan.isin(base_pl)]; base = b.ap_flux.median(); g = g.assign(dF=g.ap_flux - base, eF=np.hypot(g.ap_err, 0.03 * abs(base)))
    rows = []
    for p, q in g.groupby('plan'):
        w = 1 / q.eF ** 2; m = (q.dF * w).sum() / w.sum(); e = 1 / np.sqrt(w.sum())
        sc = q.dF.std() / np.sqrt(len(q)) if len(q) > 2 else e          # scatter-based error (catches outliers)
        rows.append(dict(plan=p, mjd=q.mjd.mean(), n=len(q), dF=m, err=max(e, sc), frac3=float((q.dF / q.eF >= 3).mean())))
    return pd.DataFrame(rows), g
summ = []; t0 = 61314.47
fig, ax = plt.subplots(len(cids), 2, figsize=(13, 3.1 * len(cids)), gridspec_kw={'width_ratios': [1.6, 1]}, squeeze=False)
for r, cid in enumerate(cids):
    P184, g184 = per_plan(D[D.cid == cid]); P158, g158 = per_plan(V[V.cid == cid])
    A = ax[r, 0]
    for P, g, col, lab in [(P158, g158, '#1f77b4', 'F158'), (P184, g184, '#d62728', a.filter)]:
        A.plot(g.mjd - t0, g.dF, '.', color=col, alpha=.25, ms=3)
        A.errorbar(P.mjd - t0, P.dF, P.err, fmt='o-', color=col, ms=5, lw=1.2, label=f'{lab} (per-plan mean of single L2 exposures)')
    A.axhline(0, color='k', lw=.5); A.set_ylabel('ΔF, r = 2 px (MJy/sr · px)'); A.legend(fontsize=7, loc='upper left')
    A.set_title(f'#{cid}  RA {cd.loc[cid].ra:.5f} Dec {cd.loc[cid].dec:+.5f}', fontsize=9)
    if r == len(cids) - 1: A.set_xlabel('days since 2026-10-01')
    late = P184[P184.plan.isin(['08', '09', '10'])]; l158 = P158[P158.plan.isin(['08', '09', '10'])].set_index('plan')
    sig = (late.dF / late.err).values
    for _, q in late.iterrows():
        f8 = l158.dF.get(q.plan, np.nan); e8 = l158.err.get(q.plan, np.nan)
        summ.append(dict(cid=cid, plan=q.plan, n184=q.n, dF184=q.dF, err184=q.err, sig184=q.dF / q.err, frac3_184=q.frac3,
                         dF158=f8, err158=e8, sig158=f8 / e8, ratio_184_158=q.dF / f8 if f8 > 0 else np.nan))
    # stamps: mean F184 L2 stamp in baseline plans vs late plans, on the same scale
    gs = D[D.cid == cid]
    if len(gs):
        B = np.nanmean(np.stack(gs[gs.plan.isin(base_pl)].stamp.values), axis=0) if gs.plan.isin(base_pl).any() else None
        L = np.nanmean(np.stack(gs[gs.plan.isin(['09', '10'])].stamp.values), axis=0) if gs.plan.isin(['09', '10']).any() else None
        A = ax[r, 1]; A.axis('off')
        if B is not None and L is not None:
            v = np.nanpercentile(L, 99.5); img = np.hstack([B, np.full((B.shape[0], 1), np.nan), L, np.full((B.shape[0], 1), np.nan), L - B])
            A.imshow(img, origin='lower', cmap='gray_r', vmin=-0.3 * v, vmax=v, interpolation='nearest')
            A.set_title(f'{a.filter} L2 mean stamps (15 px): baseline | plans 09+10 | difference', fontsize=8)
S = pd.DataFrame(summ); S.to_csv(f'{OUT}/summary.csv', index=False)
fig.tight_layout(); fig.savefig(f'{a.fig}/l2_{a.filter.lower()}_confirm.png', dpi=110)
print(S.round(3).to_string(index=False))
