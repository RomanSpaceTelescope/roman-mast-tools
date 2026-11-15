"""What sets the repeat-scatter floor? One SCA, one filter, tight dither grid: star scatter vs SNR, PSF vs aper04."""
import sys, numpy as np, pandas as pd
from scipy.spatial import cKDTree
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
root, dith, filt, sca, out = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5]
d = pd.read_csv(dith); d = d[(d.filt == filt) & (d.dx.abs() < 300) & (d.dy.abs() < 300)]
labs = d.label.tolist()[:30]
cols = ['sca', 'ra', 'dec', 'flux_corrected', 'flux_corrected_err', 'l4_aper04_flux', 'l4_psf_gof', 'l4_nn_distance', 'x', 'y']
fr = []
for i, lab in enumerate(labs):
    t = pd.read_csv(f'{root}/{lab}/{lab}_point_sources.csv', usecols=cols); t = t[t.sca == sca].copy(); t['exp'] = i; fr.append(t)
a = pd.concat(fr, ignore_index=True)
a = a[(a.flux_corrected > 0) & (a.l4_aper04_flux > 0) & (a.x.between(40, 4048)) & (a.y.between(40, 4048))]
ra0, de0 = a.ra.median(), a.dec.median()
xyz = np.column_stack([(a.ra - ra0) * np.cos(np.radians(de0)) * 3600, (a.dec - de0) * 3600])
tree = cKDTree(xyz); lab_ = -np.ones(len(a), int); k = 0
for i in range(len(a)):
    if lab_[i] >= 0: continue
    nb = [j for j in tree.query_ball_point(xyz[i], 0.2) if lab_[j] < 0]; lab_[nb] = k; k += 1
a['star'] = lab_; n = a.groupby('star').exp.transform('nunique'); a = a[n >= 8]
a['mp'] = -2.5 * np.log10(a.flux_corrected); a['ma'] = -2.5 * np.log10(a.l4_aper04_flux)
a['snr'] = a.flux_corrected / a.flux_corrected_err
res = {}
for c in ('mp', 'ma'): a['r_' + c] = a[c] - a.groupby('star')[c].transform('median')
g = a.groupby('star').agg(snr=('snr', 'median'), sp=('r_mp', lambda v: 1.4826 * np.median(np.abs(v - np.median(v)))), sa=('r_ma', lambda v: 1.4826 * np.median(np.abs(v - np.median(v)))), nn=('l4_nn_distance', 'median'), gof=('l4_psf_gof', 'median'))
g['pred'] = 1.0857 / g.snr
bins = [50, 70, 100, 150, 250, 500, 2000]; g['b'] = pd.cut(g.snr, bins)
tab = g.groupby('b', observed=True).agg(n=('snr', 'size'), psf_mmag=('sp', lambda v: 1000 * v.median()), aper04_mmag=('sa', lambda v: 1000 * v.median()), photon_mmag=('pred', lambda v: 1000 * v.median()), gof_med=('gof', 'median'))
print(f'{filt} SCA{sca}: {len(labs)} exposures, {len(g)} stars with >=8 detections'); print(tab.round(1).to_string())
tab.to_csv(out + '.csv')
fig, ax = plt.subplots(figsize=(6.5, 5)); m = g.snr > 10
ax.scatter(g.snr, 1000 * g.sp, s=3, alpha=.3, label='PSF flux'); ax.scatter(g.snr, 1000 * g.sa, s=3, alpha=.3, label='aper04 flux')
s = np.logspace(1.4, 3, 50); ax.plot(s, 1085.7 / s, 'k', label='photon error 1.086/SNR')
ax.set(xscale='log', yscale='log', xlim=(30, 3000), ylim=(1, 300), xlabel='median SNR', ylabel='repeat scatter per star (mmag)', title=f'1006 {filt} SCA{sca}: repeats over {len(labs)} dithers (no flat)')
ax.legend(); fig.tight_layout(); fig.savefig(out + '.png', dpi=120)
