# Variability search over the whole SCA: per star, light curve / median binned in time (12 exposures ~ one visit),
# compared with what the per-exposure scatter predicts. Dither systematics repeat per observation; real variables
# change between observations, so also score the spread of per-observation medians.
import numpy as np, pandas as pd, sys
S = sys.argv[1]
LCD = sys.argv[2] if len(sys.argv) > 2 else f'{S}/phot/lc_r2.5'
OD = sys.argv[3] if len(sys.argv) > 3 else f'{S}/var'
import os; os.makedirs(OD, exist_ok=True)
d = np.load(f'{LCD}/lightcurves.npz', allow_pickle=True)
F, mjd, exps = d['F'], d['mjd'], d['exps']
m = pd.read_csv(f'{S}/master.csv', usecols=['id','x_nat','y_nat','flux_nat','saturated','near_saturated','iso'])
med = np.nanmedian(F, 1)
cov = np.isfinite(F).mean(1)
sel = (cov > 0.8) & (m.flux_nat.values > 30) & (m.flux_nat.values < 5000) & ~m.saturated.values
idx = np.where(sel)[0]
R = F[idx] / med[idx, None]
order = np.argsort(mjd); R = R[:, order]; t = (mjd[order] - mjd.min()) * 24
obs = np.array([str(e)[13:16] for e in exps[order]])
def rrms(a, ax=1): q = np.nanpercentile(a, [16, 84], axis=ax); return (q[1] - q[0]) / 2
s1 = rrms(R)                                    # per-exposure scatter
nb = 12; nbin = R.shape[1] // nb
B = np.nanmedian(R[:, :nbin*nb].reshape(len(R), nbin, nb), 2)
amp = np.nanmax(B, 1) - np.nanmin(B, 1)          # peak-to-peak of binned curve
sb = np.nanstd(B, 1)
uo = np.unique(obs)
O = np.stack([np.nanmedian(R[:, obs == o], 1) for o in uo], 1)
so = np.nanstd(O, 1)
ratio = sb / (s1 / np.sqrt(nb) + 1e-9)          # binned spread vs white-noise expectation
out = m.iloc[idx].copy()
out['median_F'] = med[idx]; out['coverage'] = cov[idx]; out['rms_exp'] = s1; out['amp_binned'] = amp
out['std_binned'] = sb; out['std_obs'] = so; out['ratio'] = ratio
out.to_csv(f'{OD}/var_stats.csv', index=False)
np.savez(f'{OD}/binned.npz', idx=idx, B=B, tb=np.nanmedian(t[:nbin*nb].reshape(nbin, nb), 1), O=O, uo=uo)
print(len(out), 'stars; ratio percentiles 50/99/99.9:', np.nanpercentile(ratio, [50, 99, 99.9]))
print(out.sort_values('ratio', ascending=False).head(40).to_string())
