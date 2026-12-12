"""Robust growth curve of the deep-mosaic PSF: median stack of flux-normalised star stamps
(neighbours rejected by the median), sky from a 45-60 px annulus of the stack.
Usage: python scripts/phot1084/stack_growth.py POINT_CSV TILE_FITS TILE OUTPNG"""
import sys, json, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits
from scipy.ndimage import shift
from scipy.spatial import cKDTree
plt.rcParams.update({'font.family': 'serif'})
csv, tif, tile, outp = sys.argv[1:5]
p = pd.read_csv(csv); h = fits.open(tif); sci = h[0].data.astype(float); X0, Y0 = h[0].header['MOSX0'], h[0].header['MOSY0']
t = p[p.tile == tile].copy(); t['xt'] = t.x_mosaic - X0; t['yt'] = t.y_mosaic - Y0
d, _ = cKDTree(p[['x_mosaic', 'y_mosaic']].to_numpy()).query(t[['x_mosaic', 'y_mosaic']].to_numpy(), k=2)
H = 60
s = t[(t.snr > 300) & (t.snr < 3000) & (d[:, 1] > 12) & t.bs_flag.isna() & (t.xt > H+2) & (t.yt > H+2)
      & (t.xt < sci.shape[1]-H-2) & (t.yt < sci.shape[0]-H-2)]
yy0, xx0 = np.mgrid[-H:H+1, -H:H+1]; RR = np.hypot(xx0, yy0)
st = []
for _, r in s.iterrows():
    i, j = int(round(r.xt)), int(round(r.yt))
    c = sci[j-H:j+H+1, i-H:i+H+1].copy()
    c = shift(c, (j - r.yt, i - r.xt), order=3, mode='nearest')
    c = c - np.nanmedian(c[RR > 45])
    st.append(c / r.flux_bkgsub)
st = np.array(st); med = np.nanmedian(st, axis=0)
yy, xx = np.mgrid[-H:H+1, -H:H+1]; rr = np.hypot(xx, yy)
med = med - np.nanmedian(med[(rr > 45) & (rr < 60)])
R = np.arange(1, 45.1, 0.5); cg = np.array([med[rr <= r].sum() for r in R])
tot = cg[-1]
ee = cg / tot
e = lambda r: float(np.interp(r, R, ee))
res = dict(tile=tile, n_stars=len(s), ee_3=e(3), ee_3p75=e(3.75), ee_10=e(10), ee_20=e(20),
           r3_over_r10=e(3)/e(10), apcorr_3p75_to_45px=1/e(3.75))
print(json.dumps(res, indent=1))
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
ax[0].imshow(np.log10(np.clip(med, 1e-6, None)), origin='lower', cmap='magma', extent=(-H*.11, H*.11, -H*.11, H*.11))
ax[0].set(title=f'median stack, {len(s)} stars, tile {tile}', xlabel='arcsec', ylabel='arcsec')
ax[1].plot(R*0.11, ee, 'k-', label='deep F158 mosaic (median stack)')
ax[1].axhline(1/1.2307, c='C3', ls='--', label='STPSF EE(3.75 px) used by roman-phot = 0.813')
ax[1].axvline(3.75*0.11, c='0.5', ls=':', label='roman-phot aperture 3.75 px')
ax[1].plot(3.75*0.11, e(3.75), 'o', c='C0', label=f'mosaic EE(3.75 px) = {e(3.75):.3f}')
ax[1].set(xlabel='radius [arcsec]', ylabel='EE(r) / EE(4.95″)', ylim=(0, 1.05), title='F158 deep mosaic growth curve'); ax[1].legend(fontsize=8)
fig.tight_layout(); fig.savefig(outp, dpi=150)
json.dump(res, open(outp.replace('.png', '.json'), 'w'), indent=1)
