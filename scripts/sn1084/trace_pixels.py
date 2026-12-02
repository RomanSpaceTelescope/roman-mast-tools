"""Trace candidates back to their detector pixel (SCA, x, y) in every F158 exposure (note §7.6).
For each exposure that went into an epoch mosaic (mosaic_inputs.csv, used=True) and each SCA, fit an affine
map (tangent-plane xi, eta -> detector x, y) to the roman-phot point sources of that SCA within 90" of the
candidate, and predict the candidate's detector position.  Residual rms of the fit is kept (typ. < 0.1 px).
  python scripts/sn1084/trace_pixels.py --cids 18695,9524,18841,2272,18934,12514
-> <root>/events/trace_pixels.csv, figures/sn1084/real/trace_<cid>.png, trace_summary.png"""
import argparse, glob, os, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 9})
ap = argparse.ArgumentParser(); ap.add_argument('--root', default='/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/transients')
ap.add_argument('--exp', default='/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/exposures')
ap.add_argument('--cids', required=True); ap.add_argument('--fig', default='notes/figures/sn1084/real'); a = ap.parse_args()
cids = [int(c) for c in a.cids.split(',')]
cd = pd.read_csv(f'{a.root}/events/candidates.csv').set_index('cid').loc[cids]
lc = pd.read_csv(f'{a.root}/events/lightcurves.csv'); lc['plan'] = lc.plan.astype(str).str.zfill(2); lc['sig'] = lc.dflux / lc.dflux_err
# exposures + SCAs used per plan
inp = []
for f in glob.glob(f'{a.root}/epochs/plan*/filter_*_n*/mosaic_inputs.csv'):
    m = pd.read_csv(f, dtype={'visit_id': str}); m = m[m.used]
    m['plan'] = os.path.basename(f.split('/filter_')[0])[4:]; inp.append(m[['plan', 'visit_id', 'exposure', 'in_sca']])
inp = pd.concat(inp); print(len(inp), 'used (exposure, SCA) pairs')
def tan(ra, dec, ra0, dec0):
    ra, dec, ra0, dec0 = map(np.radians, (ra, dec, ra0, dec0))
    c = np.sin(dec) * np.sin(dec0) + np.cos(dec) * np.cos(dec0) * np.cos(ra - ra0)
    return (np.cos(dec) * np.sin(ra - ra0) / c, (np.sin(dec) * np.cos(dec0) - np.cos(dec) * np.sin(dec0) * np.cos(ra - ra0)) / c)
rows = []
for (vid, ex), g in inp.groupby(['visit_id', 'exposure']):
    f = glob.glob(f'{a.exp}/{vid}_{ex:04d}_f158/*_point_sources.csv')
    if not f: continue
    ps = pd.read_csv(f[0], usecols=['x', 'y', 'sca', 'ra', 'dec', 'snr', 'x_psf', 'y_psf', 'mag_ab'])
    ps = ps[np.isfinite(ps.ra) & (ps.snr > 10)]
    xc = np.where(np.isfinite(ps.x_psf), ps.x_psf, ps.x); yc = np.where(np.isfinite(ps.y_psf), ps.y_psf, ps.y)
    for cid, c in cd.iterrows():
        xi, eta = tan(ps.ra.values, ps.dec.values, c.ra, c.dec); r = np.hypot(xi, eta) * 206265
        for sca in g.in_sca:
            m = (ps.sca.values == sca) & (r < 90)
            if m.sum() < 8: continue
            A = np.c_[xi[m], eta[m], np.ones(m.sum())]
            px, *_ = np.linalg.lstsq(A, xc[m], rcond=None); py, *_ = np.linalg.lstsq(A, yc[m], rcond=None)
            X, Y = px[2], py[2]
            if not (-2 <= X < 4090 and -2 <= Y < 4090): continue
            rms = np.sqrt(np.mean((A @ px - xc[m]) ** 2 + (A @ py - yc[m]) ** 2))
            # nearest roman-phot detection to the candidate in this exposure (did roman-phot see it?)
            k = np.argmin(np.where(m, r, np.inf)) if m.any() else None
            rmin = r[(ps.sca.values == sca)].min()
            p = g.plan.iloc[0]; s = lc[(lc.cid == cid) & (lc.plan == p)].sig
            rows.append(dict(cid=cid, plan=p, visit_id=vid, exposure=ex, sca=sca, xdet=X, ydet=Y, fit_rms=rms, nstar=int(m.sum()),
                             near_src_arcsec=float(rmin), f158_sig=float(s.iloc[0]) if len(s) else np.nan))
T = pd.DataFrame(rows); T['on'] = T.f158_sig >= 3
T['pix'] = T.sca.astype(str) + ':' + T.xdet.round().astype(int).astype(str) + ',' + T.ydet.round().astype(int).astype(str)
T.to_csv(f'{a.root}/events/trace_pixels.csv', index=False)
summ = []
for cid in cids:
    t = T[T.cid == cid]; on = t[t.on]
    top = on.pix.value_counts()
    same = on.pix.isin(top.index[:1]).mean() if len(on) else np.nan
    # do OFF exposures land on the dominant ON pixel (within 1 px)?
    if len(on):
        s0, x0, y0 = on.sca.mode()[0], on[on.sca == on.sca.mode()[0]].xdet.median(), on[on.sca == on.sca.mode()[0]].ydet.median()
        d = np.where(t.sca == s0, np.hypot(t.xdet - x0, t.ydet - y0), np.inf)
        off_same = t[(~t.on) & (d < 1)]
    summ.append(dict(cid=cid, n_exp=len(t), n_on=len(on), n_on_pix=on.pix.nunique(), on_frac_top_pix=same,
                     top_pix=top.index[0] if len(top) else '', on_plans='+'.join(sorted(on.plan.unique())),
                     off_on_same_pix=len(off_same), off_same_plans='+'.join(sorted(off_same.plan.unique())),
                     median_fit_rms=t.fit_rms.median()))
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.5))
    for k, (col, lab) in enumerate([('#7f7f7f', 'F158 off (< 3σ)'), ('#d62728', 'F158 on (≥ 3σ)')]):
        s = t[t.on == bool(k)]
        ax[0].scatter(s.xdet, s.ydet, c=col, s=18, label=lab)
        for _, r in s.iterrows(): ax[0].annotate(f'{r.sca}/{r.plan}', (r.xdet, r.ydet), fontsize=6, color=col)
    ax[0].set_xlim(-50, 4140); ax[0].set_ylim(-50, 4140); ax[0].set_aspect('equal'); ax[0].legend(fontsize=8)
    ax[0].set_xlabel('detector x (px)'); ax[0].set_ylabel('detector y (px)'); ax[0].set_title(f'#{cid}: detector position per exposure (label SCA/plan)')
    if len(on):
        s = t[t.sca == s0]
        ax[1].scatter(s.xdet - x0, s.ydet - y0, c=np.where(s.on, '#d62728', '#7f7f7f'), s=25)
        for _, r in s.iterrows(): ax[1].annotate(r.plan, (r.xdet - x0, r.ydet - y0), fontsize=7)
        ax[1].set_xlim(-12, 12); ax[1].set_ylim(-12, 12); ax[1].set_aspect('equal'); ax[1].grid(alpha=.3)
        ax[1].set_title(f'zoom on SCA {s0} around ({x0:.1f}, {y0:.1f})'); ax[1].set_xlabel('Δx (px)'); ax[1].set_ylabel('Δy (px)')
    fig.tight_layout(); fig.savefig(f'{a.fig}/trace_{cid}.png', dpi=110); plt.close(fig)
S = pd.DataFrame(summ); S.to_csv(f'{a.root}/events/trace_summary.csv', index=False); print(S.to_string(index=False))
