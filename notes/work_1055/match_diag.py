import sys, numpy as np, pandas as pd
from astropy.io import fits
from astropy.coordinates import SkyCoord
import astropy.units as u
dia, cat, cand = sys.argv[1:4]
s = fits.getdata(dia, 'STARS')
t = pd.DataFrame({k: np.asarray(s[k]).astype(float) for k in ('star_id', 'ra', 'dec', 'mag_ab')})
d = pd.read_csv(cat, usecols=['ra', 'dec', 'f146_mag', 'f146_mag_err', 'f146_nobs'])
d = d[np.isfinite(d.f146_mag)]
dc = SkyCoord(d.ra.values*u.deg, d.dec.values*u.deg)
idx, sep, _ = SkyCoord(t.ra.values*u.deg, t.dec.values*u.deg).match_to_catalog_sky(dc)
t['sep'] = sep.arcsec; t['dm'] = d.f146_mag.values[idx] - t.mag_ab
print('DIA stars', len(t), '; F146 catalog sources', len(d))
print('mag bin   n  frac_sep<0.1"  frac_sep<0.25"  median_sep"  dm_med  dm_rstd  frac|dm|<0.3 (sep<0.1)')
for lo in np.arange(17, 24, 0.5):
    m = t.mag_ab.between(lo, lo + 0.5)
    g = m & (t.sep < 0.1)
    if m.sum() < 20: continue
    dm = t.dm[g]
    print(f'{lo:4.1f}-{lo+.5:4.1f} {m.sum():6d} {np.mean(t.sep[m]<0.1):6.2f} {np.mean(t.sep[m]<0.25):6.2f} '
          f'{np.median(t.sep[m]):7.3f} {np.median(dm):+7.3f} {1.4826*np.median(np.abs(dm-np.median(dm))):6.3f} {np.mean(np.abs(dm)<0.3):6.2f}')
c = pd.read_csv(cand)
print('\ncandidates: offset in drizzle px (0.0269") and F146 diff')
print(c[['star_id', 'f146_lc_mag', 'sep_arcsec', 'sep2_arcsec', 'dmag_f146', 'match_ok']].assign(
    sep_drz_px=c.sep_arcsec/0.0269).to_string(index=False, float_format=lambda v: f'{v:.3f}'))
