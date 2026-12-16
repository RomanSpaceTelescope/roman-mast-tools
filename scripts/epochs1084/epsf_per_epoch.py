"""ePSF stats per 1084 plan (epoch) and filter, from roman-phot per-exposure summaries (+ NEA from FAC telemetry).
usage: python epsf_per_epoch.py OUTPNG  -> also OUTPNG .csv"""
import glob, os, sys, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'serif'
R = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/exposures'
rows = []
for p in sorted(glob.glob(f'{R}/*/*_summary.csv')):
    lab = os.path.basename(os.path.dirname(p)); filt = lab.split('_')[-1].upper(); plan = int(lab[5:7])
    s = pd.read_csv(p); s = s[s.epsf_n_stars.fillna(0) >= 10]
    if s.empty: continue
    m = p.replace('_summary.csv', '_metadata.csv'); n = p.replace('_summary.csv', '_nea.csv')
    t = pd.read_csv(m, usecols=['exp_start']).exp_start.iloc[0] if os.path.exists(m) else None
    nea = np.nan
    if os.path.exists(n):
        a = pd.read_csv(n)  # FAC pointing error (mas): NEA = rms about the mean, both axes
        nea = float(np.hypot(a.epsilon_mas.std(), a.delta_mas.std()))
    rows.append(dict(exp=lab, filter=filt, plan=plan, t=t, fwhmc=s.get('epsf_fwhm').median(), ee50=s.epsf_ee50.median(),
                     ee80=s.epsf_ee80.median(), ellip=s.epsf_ellip.median(), nea=nea, n_psf=s.n_psf_stars.median(), bkg=s.bkg_level_mjysr.median(), n_sca=len(s)))
x = pd.DataFrame(rows); out = sys.argv[1]; x.to_csv(out.replace('.png', '_exposures.csv'), index=False)
g = x.groupby(['filter', 'plan']).agg(n=('exp', 'size'), ee50=('ee50', 'median'), ee50_sd=('ee50', 'std'),
        ee80=('ee80', 'median'), ellip=('ellip', 'median'), nea=('nea', 'median')).reset_index()
g.to_csv(out.replace('.png', '.csv'), index=False); print(g.round(4).to_string(index=False))
F = ['F087', 'F106', 'F129', 'F158', 'F184']
fig, ax = plt.subplots(1, 3, figsize=(12, 3.8))
for i, f in enumerate(F):
    d = x[x['filter'] == f]
    if d.empty: continue
    for k, col in enumerate(['ee50', 'ellip', 'nea']):
        ax[k].scatter(d.plan + (i - 2) * 0.08, d[col] / (d.ee50.median() if col == 'ee50' else 1), s=8, label=f, alpha=.7)
for a, l in zip(ax, ['EE50 radius / filter median', 'ePSF ellipticity (median SCA)', 'NEA rms (mas, FAC telemetry)']):
    a.set_xlabel('1084 plan (epoch)'); a.set_ylabel(l)
ax[0].legend(fontsize=7); fig.tight_layout(); fig.savefig(out, dpi=150); print(out)
