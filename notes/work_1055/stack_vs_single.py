import sys, numpy as np, pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
a, b = sys.argv[1:3]   # stack catalog, single-exposure catalog
F = ('f087', 'f146', 'f158', 'f213')
cols = ['ra', 'dec'] + [f'{f}_{k}' for f in F for k in ('mag', 'mag_err')]
A = pd.read_csv(a, usecols=cols); B = pd.read_csv(b, usecols=cols)
idx, sep, _ = SkyCoord(A.ra.values*u.deg, A.dec.values*u.deg).match_to_catalog_sky(SkyCoord(B.ra.values*u.deg, B.dec.values*u.deg))
ok = sep.arcsec < 0.1
for f in F:
    x = B[f'{f}_mag'].values[idx][ok]; d = A[f'{f}_mag'].values[ok] - x
    g = np.isfinite(d)
    print(f'== {f.upper()} (stack - single), {g.sum()} stars')
    for lo in np.arange(15, 24, 1.0):
        s = g & (x >= lo) & (x < lo + 1)
        if s.sum() > 30:
            print(f'  {lo:4.1f}-{lo+1:4.1f} n={s.sum():6d} median {np.median(d[s]):+.3f}  rstd {1.4826*np.median(np.abs(d[s]-np.median(d[s]))):.3f}')
