"""Grating A/B in windows fixed by the 1028 k (r = k x band edges), per filter, from spectra_*.npz.
Per star x arm: profile / halo; step = mean(in window) - mean(flanks, 25 % of the width on each side);
error = flank scatter / sqrt(n). Per filter: clipped mean of steps (unweighted, error from the scatter of
steps) and an inverse-variance mean with the errors scaled by sqrt(chi2r). Writes CSV + a plot."""
import sys, json, glob, os, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
run, out, tag = sys.argv[1], sys.argv[2], sys.argv[3]
NSATMIN = float(os.environ.get('NSATMIN', 0))
K = {'A': 374.38, 'B': 590.40}
disp = pd.read_csv(f'{run}/grating_dispersion.csv'); band = disp[disp['filter'] != 'all'].drop_duplicates('filter').set_index('filter')
files = sorted(glob.glob(f'{run}/spectra_F*.npz'))
fig, ax = plt.subplots(len(files), 2, figsize=(13, 2.1 * len(files)), squeeze=False)
rows = []
for i, fn in enumerate(files):
    z = np.load(fn, allow_pickle=True); f = str(z['filter']); r = z['r']
    meta = pd.DataFrame(json.loads(str(z['rows'])))
    halo = meta['halo'].to_numpy(float)[:, None]
    nsat = meta['n_sat'].to_numpy(float)
    lo, hi = band.loc[f, 'lam_lo_um'], band.loc[f, 'lam_hi_um']
    for j, feat in enumerate('AB'):
        a, b = K[feat] * lo, K[feat] * hi; w = b - a
        fl = np.concatenate([z['flux'][:, 2*j], z['flux'][:, 2*j+1]]).astype(float)
        hh = np.concatenate([halo, halo]); ns = np.concatenate([nsat, nsat])
        p = fl / hh
        p[~np.isfinite(hh[:, 0]) | (hh[:, 0] <= 0)] = np.nan
        inb = (r >= a) & (r <= b); off = ((r >= a - .25*w) & (r < a)) | ((r > b) & (r <= b + .25*w))
        if r.max() < b + .25*w or r.min() > a - .25*w:
            print(f, feat, 'window outside the extracted radii'); continue
        mi, mo = np.nanmean(p[:, inb], 1), np.nanmean(p[:, off], 1)
        so = np.nanstd(p[:, off], 1) * np.sqrt(1/np.maximum(np.isfinite(p[:, inb]).sum(1), 1) + 1/np.maximum(np.isfinite(p[:, off]).sum(1), 1))
        d = mi - mo; ok = np.isfinite(d) & np.isfinite(so) & (so > 0)
        d, so, pk, nk = d[ok], so[ok], p[ok], ns[ok]
        med = np.median(d); mad = 1.4826*np.median(np.abs(d - med)); c = np.abs(d - med) < 5*mad
        um, ue = d[c].mean(), d[c].std()/np.sqrt(c.sum())
        wt = 1/so[c]**2; wm = (d[c]*wt).sum()/wt.sum(); chi = np.sum((d[c]-wm)**2*wt)/(c.sum()-1); we = np.sqrt(chi/wt.sum())
        for gname, g in [('all', np.ones_like(nk, bool)), ('<20', nk < 20), ('20-100', (nk >= 20) & (nk < 100)), ('>=100', nk >= 100)]:
            gg = g[c] if True else None
            dd, ww = d[c][gg], wt[gg]
            if len(dd) < 5: continue
            m = (dd*ww).sum()/ww.sum(); ch = np.sum((dd-m)**2*ww)/(len(dd)-1)
            rows.append(dict(filter=f, feature=feat, group=gname, n=len(dd), r_lo=a, r_hi=b,
                             mean=dd.mean(), mean_err=dd.std()/np.sqrt(len(dd)), snr_mean=dd.mean()/(dd.std()/np.sqrt(len(dd))),
                             wmean=m, wmean_err=np.sqrt(ch/ww.sum()), snr_w=m/np.sqrt(ch/ww.sum()), chi2r=ch))
        # profile: per-r clipped mean over star-arms, median-filtered display
        b_ = c & (nk >= NSATMIN); ww_ = 1/so[b_]**2; P = pk[b_]
        prof = np.nansum(P*ww_[:, None], 0)/np.nansum(np.isfinite(P)*ww_[:, None], 0)
        sel = (r > a - w) & (r < b + w)
        A_ = ax[i, j]; A_.plot(r[sel], prof[sel], lw=.8); A_.axvspan(a, b, color='orange', alpha=.2)
        A_.axhline(0, color='grey', lw=.5)
        s = rows[-4] if rows[-4]['group'] == 'all' else [x for x in rows if x['filter'] == f and x['feature'] == feat and x['group'] == 'all'][0]
        g_ = [x for x in rows if x['filter'] == f and x['feature'] == feat and x['group'] == ('>=100' if NSATMIN >= 100 else 'all')][0]
        A_.set_title(f"{f} {feat}: window {a:.0f}-{b:.0f} px, weighted step {g_['wmean']:.4f} ± {g_['wmean_err']:.4f} ({g_['snr_w']:.1f}σ, N={g_['n']})", fontsize=9)
        q = np.nanpercentile(prof[sel], [2, 98]); A_.set_ylim(q[0] - .5*np.ptp(q), q[1] + .5*np.ptp(q))
for a_ in ax[-1]: a_.set_xlabel('r (px)')
for a_ in ax[:, 0]: a_.set_ylabel('flux / halo')
fig.suptitle(f'{tag}: inverse-variance profile over stars with n_sat >= {NSATMIN:.0f}; shaded = 1028 window (k_A 374.4, k_B 590.4 × band)'); fig.tight_layout()
fig.savefig(out + '.png', dpi=100); pd.DataFrame(rows).to_csv(out + '.csv', index=False); print('wrote', out)
print(pd.DataFrame(rows).query("group=='all'")[['filter','feature','n','r_lo','r_hi','mean','mean_err','snr_mean','snr_w','chi2r']].round(4).to_string(index=False))
