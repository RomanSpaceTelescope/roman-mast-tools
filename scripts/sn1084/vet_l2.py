"""Per-exposure consistency veto for all gold candidates (note §8).
Stage 1 (SLURM array over exposures): stream every (exposure, SCA) used in the F158 epoch mosaics, invert each SCA's
gwcs at all gold positions, and for each candidate on the SCA keep a 15x15 stamp + r=2 px aperture flux (sky 5-7 px).
Stage 2 (--merge): per candidate and "on" plan (F158 forced light curve >= 3 sigma):
   (aperture fluxes minus the median of the quiet-plan exposures at the same sky position: the CHANGE)
   frac_ge3   = fraction of covering exposures with aperture S/N >= 3
   top_pix_ff = fraction of the plan's positive flux carried by the single most common detector pixel (+-1 px)
   PASS if some on-plan has >= 4 covering exposures, frac_ge3 >= 0.6, top_pix_ff <= 0.5
  python scripts/sn1084/vet_l2.py --task-index i --ntasks 16
  python scripts/sn1084/vet_l2.py --merge"""
import argparse, glob, os, sys, numpy as np, pandas as pd
ROOT = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/transients'
ap = argparse.ArgumentParser(); ap.add_argument('--task-index', type=int, default=0); ap.add_argument('--ntasks', type=int, default=1)
ap.add_argument('--merge', action='store_true');  ap.add_argument('--fig', default='/home/mrizzo/roman-mast-tools/notes/figures/sn1084/real')
a = ap.parse_args(); H = 7; OUT = f'{ROOT}/events/vet_l2'; os.makedirs(OUT, exist_ok=True)
gold = pd.read_csv(f'{ROOT}/events/gold.csv')
inp = []
for f in glob.glob(f'{ROOT}/epochs/plan*/filter_*_n*/mosaic_inputs.csv'):
    m = pd.read_csv(f, dtype={'visit_id': str}); m = m[m.used]
    m['plan'] = os.path.basename(f.split('/filter_')[0])[4:]; inp.append(m[['plan', 'visit_id', 'exposure', 'in_sca']])
inp = pd.concat(inp)
if not a.merge:
    sys.path.insert(0, '/home/mrizzo/roman-mast-tools'); import roman_mast as rm, roman_fits as rf
    keys = inp[['visit_id', 'exposure', 'plan']].drop_duplicates().sort_values(['visit_id', 'exposure']).values.tolist()[a.task_index::a.ntasks]
    res = rm.list_data(program=1084, optical_element='F158', data_level=2)
    exps = {(e.visit_id, int(e.exposure)): e for e in res.exposures}
    yy, xx = np.mgrid[-H:H + 1, -H:H + 1]; rr = np.hypot(xx, yy); out = []
    for vid, ex, plan in keys:
        e = exps.get((vid, int(ex)))
        if e is None: print('missing', vid, ex, flush=True); continue
        scas = sorted(inp[(inp.visit_id == vid) & (inp.exposure == ex)].in_sca.unique())
        for i0 in range(0, len(scas), 6):           # 6 SCAs at a time keeps memory < 10 GB
            dms = rf.stream_materialized(e, res.missions, scas=scas[i0:i0 + 6], show_progress=False, max_workers=6)
            for sca, dm in dms.items():
                if dm is None: continue
                x, y = dm.meta.wcs.invert(gold.ra.values, gold.dec.values, with_bounding_box=False)
                x, y = np.asarray(x, float), np.asarray(y, float)
                for k in np.nonzero(np.isfinite(x) & (x >= H) & (x < 4088 - H - 1) & (y >= H) & (y < 4088 - H - 1))[0]:
                    ix, iy = int(round(x[k])), int(round(y[k])); sl = (slice(iy - H, iy + H + 1), slice(ix - H, ix + H + 1))
                    d = np.asarray(dm.data[sl], np.float32); er = np.asarray(dm.err[sl], float); dq = np.asarray(dm.dq[sl], np.uint32)
                    sky = np.nanmedian(d[(rr >= 5) & (rr <= 7) & (dq == 0)]); ok = (rr <= 2) & np.isfinite(d)
                    out.append(dict(cid=int(gold.cid.iloc[k]), plan=plan, visit_id=vid, exposure=int(ex), sca=int(sca),
                                    x=x[k], y=y[k], ap_flux=float(np.nansum(d[ok] - sky)), ap_err=float(np.sqrt(np.nansum(er[ok] ** 2))),
                                    dq_or=int(np.bitwise_or.reduce(dq[H - 1:H + 2, H - 1:H + 2].ravel())),
                                    start=str(dm.meta.exposure.start_time), stamp=(d - sky).astype(np.float16)))
            dms.clear()
        print(vid, ex, len(out), flush=True)
    pd.to_pickle(out, f'{OUT}/part{a.task_index:02d}.pkl'); sys.exit()
# ---------------- merge
rows = sum([pd.read_pickle(f) for f in sorted(glob.glob(f'{OUT}/part*.pkl'))], [])
D = pd.DataFrame(rows); D['plan'] = D.plan.astype(str).str.zfill(2); D['sig'] = D.ap_flux / D.ap_err
D.drop(columns='stamp').to_csv(f'{ROOT}/events/vet_l2_exposures.csv', index=False)
lc = pd.read_csv(f'{ROOT}/events/lightcurves.csv'); lc['plan'] = lc.plan.astype(str).str.zfill(2); lc['s'] = lc.dflux / lc.dflux_err
onp = lc[lc.s >= 3].groupby('cid').plan.apply(set).to_dict()
res = []
for cid, g in D.groupby('cid'):
    best = None
    # change, not total light: subtract the median aperture flux of the QUIET plans (F158 light curve < 3 sigma);
    # 3 % of that baseline added to the error for sub-pixel centring / PSF differences between rolls
    on_set = onp.get(cid, set()); qu = g[~g.plan.isin(on_set)]
    if len(qu) < 4: continue
    base = float(qu.ap_flux.median()); g = g.copy()
    g['ap_flux'] = g.ap_flux - base; g['sig'] = g.ap_flux / np.hypot(g.ap_err, 0.03 * abs(base))
    for p in sorted(onp.get(cid, set())):
        q = g[g.plan == p]
        if len(q) == 0: continue
        # group exposures by detector pixel (same SCA, within 1 px)
        lab = np.full(len(q), -1); qs = q.reset_index(drop=True)
        for i in range(len(qs)):
            if lab[i] >= 0: continue
            m = (qs.sca == qs.sca[i]) & (np.hypot(qs.x - qs.x[i], qs.y - qs.y[i]) < 1.0) & (lab < 0); lab[m.values] = i
        pos = qs.ap_flux.clip(lower=0); tot = pos.sum()
        ff = pos.groupby(lab).sum().max() / tot if tot > 0 else 1.0
        r = dict(plan=p, base=base, n_quiet=len(qu), n_cov=len(qs), n_pix=len(set(lab)), frac_ge3=float((qs.sig >= 3).mean()), top_pix_ff=float(ff),
                 med_sig=float(qs.sig.median()))
        r['pass'] = (r['n_cov'] >= 4) and (r['frac_ge3'] >= 0.6) and (r['top_pix_ff'] <= 0.5)
        if best is None or (r['pass'], r['frac_ge3']) > (best['pass'], best['frac_ge3']): best = r
    if best: res.append(dict(cid=cid, **best))
R = gold.merge(pd.DataFrame(res), on='cid', how='left'); R.to_csv(f'{ROOT}/events/vet_l2.csv', index=False)
print('gold', len(gold), '| vetted', R['pass'].notna().sum(), '| PASS', int(R['pass'].fillna(False).sum()))
print(R[R['pass'] == True].sort_values('peak_snr', ascending=False)[['cid', 'ra', 'dec', 'peak_plan', 'peak_snr', 'peak_mag', 'plan', 'n_cov', 'n_pix', 'frac_ge3', 'top_pix_ff', 'med_sig']].head(40).to_string(index=False))
# money plot
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 10})
v = R[R['pass'].notna()]
fig, ax = plt.subplots(figsize=(7, 5.5))
ax.scatter(v.top_pix_ff, v.frac_ge3, c=np.where(v['pass'] == True, '#d62728', '#7f7f7f'), s=10, alpha=.7)
ax.axvline(.5, color='k', ls=':'); ax.axhline(.6, color='k', ls=':')
ax.set_xlabel('fraction of the epoch\'s flux on ONE detector pixel'); ax.set_ylabel('fraction of covering exposures ≥ 3σ')
ax.set_title(f"1084 F158 gold candidates: {int(v['pass'].sum())} / {len(v)} pass the per-exposure veto\n(sky sources: top-left; warm pixels: right)")
fig.tight_layout(); fig.savefig(f'{a.fig}/vet_l2_money.png', dpi=130)
