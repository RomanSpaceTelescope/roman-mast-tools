# Lomb-Scargle 0.3-12 h on the var_stats selection; task K of N takes rows K::N
import numpy as np, pandas as pd, sys, os
from astropy.timeseries import LombScargle
S = sys.argv[1]; K = int(os.environ.get('SLURM_ARRAY_TASK_ID', 0)); N = int(sys.argv[2])
LCD = sys.argv[3] if len(sys.argv) > 3 else f'{S}/phot/lc_r2.5'
OD = sys.argv[4] if len(sys.argv) > 4 else f'{S}/var'
v = pd.read_csv(f'{OD}/var_stats.csv', usecols=['id'])
ids = v.id.values[K::N]
d = np.load(f'{LCD}/lightcurves.npz', mmap_mode='r', allow_pickle=True)
t = (d['mjd'] - d['mjd'].min()) * 24; F = d['F']
fr = np.linspace(1/12, 1/0.3, 4000)
out = []
for i in ids:
    r = np.asarray(F[i]) / np.nanmedian(F[i]); ok = np.isfinite(r)
    # clip the two-state / single-exposure outliers so they don't drive the periodogram
    med = np.nanmedian(r); s = 1.4826 * np.nanmedian(np.abs(r - med)); ok &= np.abs(r - med) < 6 * s + 0.02
    if ok.sum() < 300: continue
    p = LombScargle(t[ok], r[ok]).power(fr, method='fast')
    q = np.argmax(p); bg = np.median(p)
    m = LombScargle(t[ok], r[ok]).model(t[ok], fr[q])
    out.append((i, 1/fr[q], p[q], p[q]/bg, np.ptp(m), s, ok.sum()))
pd.DataFrame(out, columns=['id','period_h','power','power_over_median','amp_model','mad_rms','n']).to_csv(f'{OD}/ls_{K:02d}.csv', index=False)
