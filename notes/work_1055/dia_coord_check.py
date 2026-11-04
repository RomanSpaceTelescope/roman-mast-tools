"""Are the DIA STARS ra/dec right? (1) vs the CrowdPhot catalog, all bright stars; (2) centroid on the
drizzle at the DIA ra/dec; (3) x_ref/y_ref vs the native SCA 2 pixels of the catalog/WCS."""
import sys
import numpy as np, pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
dia, drz, cat, nat = sys.argv[1:5]
s = fits.getdata(dia, 'STARS')
t = pd.DataFrame({k: np.asarray(s[k]).astype(float) for k in ('star_id', 'ra', 'dec', 'x_ref', 'y_ref', 'mag_ab')})
b = t[t.mag_ab.between(18.5, 20.5)].sample(3000, random_state=1)
d = pd.read_csv(cat, usecols=['ra', 'dec', 'f146_mag'])
idx, sep, _ = SkyCoord(b.ra.values*u.deg, b.dec.values*u.deg).match_to_catalog_sky(SkyCoord(d.ra.values*u.deg, d.dec.values*u.deg))
m = d.iloc[idx]
dra = (b.ra.values - m.ra.values) * np.cos(np.radians(36.46)) * 3600; ddec = (b.dec.values - m.dec.values) * 3600
ok = sep.arcsec < 0.3
print(f'(1) DIA - catalog, {ok.sum()} bright stars: dRA*cos {np.median(dra[ok]):+.3f}" dDec {np.median(ddec[ok]):+.3f}"  '
      f'(MAD {1.4826*np.median(np.abs(dra[ok]-np.median(dra[ok]))):.3f}", sep median {np.median(sep.arcsec[ok]):.3f}")')
h = fits.open(drz, memmap=True); w = WCS(h[0].header); data = h[0].data
sc = 3600*np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))
x, y = w.all_world2pix(b.ra, b.dec, 0); R = 24; out = []
for xc, yc in zip(x, y):
    xi, yi = int(round(xc)), int(round(yc))
    st = np.array(data[yi-R:yi+R+1, xi-R:xi+R+1], float)
    if st.shape != (2*R+1, 2*R+1) or not np.isfinite(st).all(): continue
    jy, jx = np.unravel_index(np.argmax(st), st.shape)
    out.append(((jx - R) + xi - xc, (jy - R) + yi - yc))
o = np.array(out)
print(f'(2) drizzle peak - DIA position: dx {np.median(o[:,0]):+.2f} dy {np.median(o[:,1]):+.2f} drizzle px '
      f'({np.median(o[:,0])*sc:+.3f}", {np.median(o[:,1])*sc:+.3f}"); within 3 px: {np.mean(np.hypot(*o.T) < 3):.0%}')
hn = fits.open(nat); wn = WCS(hn[0].header)
xn, yn = wn.all_world2pix(b.ra, b.dec, 0)
print(f'(3) x_ref - native(ra,dec): dx {np.median(b.x_ref - xn):+.2f} dy {np.median(b.y_ref - yn):+.2f} px; '
      f'x_ref - (native+1): {np.median(b.x_ref - xn - 1):+.2f}; swapped? x_ref - yn {np.median(b.x_ref - yn):+.1f}')
