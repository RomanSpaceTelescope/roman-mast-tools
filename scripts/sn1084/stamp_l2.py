"""Per-exposure L2 stamps at the candidates' sky positions (note §7.6).
Streams only the (exposure, SCA) pairs listed in trace_pixels.csv, uses each file's own gwcs to find the exact
detector pixel, and saves 15x15 data / err / dq stamps plus an r = 2 px aperture flux (sky from a 5-7 px annulus).
SLURM array over exposures: --task-index i --ntasks n.  Merge + plots: --merge.
  python scripts/sn1084/stamp_l2.py --task-index 0 --ntasks 8
  python scripts/sn1084/stamp_l2.py --merge"""
import argparse, glob, os, sys, numpy as np, pandas as pd
ROOT = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/transients/events'
ap = argparse.ArgumentParser(); ap.add_argument('--task-index', type=int, default=0); ap.add_argument('--ntasks', type=int, default=1)
ap.add_argument('--merge', action='store_true'); ap.add_argument('--fig', default=os.path.abspath('notes/figures/sn1084/real'))
a = ap.parse_args(); H = 7
T = pd.read_csv(f'{ROOT}/trace_pixels.csv', dtype={'visit_id': str})
cd = pd.read_csv(f'{ROOT}/candidates.csv').set_index('cid')
os.makedirs(f'{ROOT}/l2stamps', exist_ok=True)
if not a.merge:
    sys.path.insert(0, os.getcwd())
    import roman_mast as rm, roman_fits as rf
    keys = T[['visit_id', 'exposure']].drop_duplicates().sort_values(['visit_id', 'exposure']).values.tolist()[a.task_index::a.ntasks]
    res = rm.list_data(program=1084, optical_element='F158', data_level=2)
    exps = {(e.visit_id, int(e.exposure)): e for e in res.exposures}
    yy, xx = np.mgrid[-H:H + 1, -H:H + 1]; rr = np.hypot(xx, yy)
    out = []
    for vid, ex in keys:
        e = exps.get((vid, int(ex)))
        if e is None:
            print('missing', vid, ex, flush=True); continue
        sub = T[(T.visit_id == vid) & (T.exposure == ex)]
        dms = rf.stream_materialized(e, res.missions, scas=sorted(sub.sca.unique()), show_progress=False, max_workers=4)
        for _, r in sub.iterrows():
            dm = dms.get(int(r.sca))
            if dm is None: continue
            c = cd.loc[r.cid]
            x, y = dm.meta.wcs.invert(c.ra, c.dec, with_bounding_box=False)
            ix, iy = int(round(float(x))), int(round(float(y)))
            if not (H <= ix < 4088 - H and H <= iy < 4088 - H): continue
            sl = (slice(iy - H, iy + H + 1), slice(ix - H, ix + H + 1))
            d = np.asarray(dm.data[sl], float); er = np.asarray(dm.err[sl], float); dq = np.asarray(dm.dq[sl], np.uint32)
            sky = np.nanmedian(d[(rr >= 5) & (rr <= 7) & (dq == 0)])
            ok = (rr <= 2) & np.isfinite(d)
            out.append(dict(cid=r.cid, plan=r.plan, visit_id=vid, exposure=int(ex), sca=int(r.sca), x=float(x), y=float(y),
                            ix=ix, iy=iy, affine_dx=float(x) - r.xdet, affine_dy=float(y) - r.ydet,
                            ap_flux=float(np.nansum(d[ok] - sky)), ap_err=float(np.sqrt(np.nansum(er[ok] ** 2))),
                            peak_frac=float((d[H, H] - sky) / max(np.nansum(d[ok] - sky), 1e-30)),
                            dq_center=int(dq[H - 1:H + 2, H - 1:H + 2].astype(np.uint64).sum() and np.bitwise_or.reduce(dq[H - 1:H + 2, H - 1:H + 2].ravel())),
                            start=str(dm.meta.exposure.start_time), stamp=d - sky, dq=dq))
        rf_close = getattr(rm, 'close_streams', None); dms.clear()
        print(vid, ex, len(sub), flush=True)
    pd.to_pickle(out, f'{ROOT}/l2stamps/part{a.task_index:02d}.pkl')
    sys.exit()
# ---- merge + plots
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 8})
rows = sum([pd.read_pickle(f) for f in sorted(glob.glob(f'{ROOT}/l2stamps/part*.pkl'))], [])
D = pd.DataFrame(rows); D['plan'] = D.plan.astype(str).str.zfill(2); D['t'] = pd.to_datetime(D.start.str[:23])
D['sig'] = D.ap_flux / D.ap_err; D['pix'] = D.sca.astype(str) + ':' + D.ix.astype(str) + ',' + D.iy.astype(str)
D.drop(columns=['stamp', 'dq']).to_csv(f'{ROOT}/l2stamps.csv', index=False)
summ = []
for cid, g in D.groupby('cid'):
    g = g.sort_values('t'); t0 = pd.Timestamp('2026-10-01')
    on_pl = set(T[(T.cid == cid) & T.on].plan.astype(str).str.zfill(2))
    g_on = g[g.plan.isin(on_pl)]
    summ.append(dict(cid=cid, n=len(g), n_on_exp=len(g_on), on_exp_ge3=int((g_on.sig >= 3).sum()), on_median_sig=g_on.sig.median(),
                     off_median_sig=g[~g.plan.isin(on_pl)].sig.median(), on_n_pix=g_on.pix.nunique(),
                     on_peak_frac=g_on.peak_frac.median(), on_dq_flagged=int((g_on.dq_center > 0).sum())))
    fig = plt.figure(figsize=(13, 7.5))
    ax = fig.add_axes([0.06, 0.62, 0.9, 0.33])
    for p, gp in g.groupby('plan'):
        col = '#d62728' if p in on_pl else '#7f7f7f'
        ax.errorbar((gp.t - t0).dt.total_seconds() / 86400, gp.ap_flux, gp.ap_err, fmt='o', ms=3, color=col)
    ax.axhline(0, color='k', lw=.5); ax.set_xlabel('days since 2026-10-01'); ax.set_ylabel('L2 aperture flux r=2 px (MJy/sr·px)')
    ax.set_title(f'#{cid}: every single L2 exposure at the candidate (red = plans where the mosaic says "on")')
    on = g_on.sort_values('t').head(40); n = len(on); ncol = 20
    lim = np.nanpercentile(np.abs(np.concatenate([s.ravel() for s in on.stamp])), 99) if n else 1
    for i, (_, r) in enumerate(on.iterrows()):
        a2 = fig.add_axes([0.03 + (i % ncol) * 0.047, 0.30 - (i // ncol) * 0.16, 0.044, 0.13])
        a2.imshow(r.stamp, origin='lower', cmap='gray_r', vmin=-lim * .3, vmax=lim); a2.set_xticks([]); a2.set_yticks([])
        a2.set_title(f'{r.plan} S{r.sca}\n{r.sig:.0f}σ', fontsize=6, color='r' if r.dq_center else 'k')
    fig.text(0.03, 0.47, 'L2 stamps (15×15 detector px, centred on the candidate) of the "on" exposures; title = plan, SCA, aperture S/N (red = DQ flag at centre)', fontsize=8)
    fig.savefig(f'{a.fig}/l2_{cid}.png', dpi=100); plt.close(fig)
S = pd.DataFrame(summ); S.to_csv(f'{ROOT}/l2stamps_summary.csv', index=False); print(S.to_string(index=False))
print('affine vs gwcs offset px: median', np.hypot(D.affine_dx, D.affine_dy).median())
