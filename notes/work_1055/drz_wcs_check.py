"""Offset of the F146 drizzle WCS vs the CrowdPhot catalog: centroid isolated catalog stars on the drizzle."""
import sys
import numpy as np, pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
img, cat = sys.argv[1:3]
h = fits.open(img, memmap=True); w = WCS(h[0].header); data = h[0].data
d = pd.read_csv(cat, usecols=['ra', 'dec', 'class', 'f146_mag', 'f146_mag_err'])
d = d[(d['class'] == 'star') & d.f146_mag.between(18.5, 20.5) & (d.f146_mag_err < 0.03)]
x, y = w.all_world2pix(d.ra, d.dec, 0)
rng = np.random.default_rng(1); sel = rng.choice(len(d), min(3000, len(d)), replace=False)
out = []
R = 24  # search box half-width, drizzle px (0.65")
for i in sel:
    xi, yi = int(round(x[i])), int(round(y[i]))
    if not (R < xi < data.shape[1] - R and R < yi < data.shape[0] - R):
        continue
    st = np.array(data[yi - R:yi + R + 1, xi - R:xi + R + 1], float)
    if not np.isfinite(st).all():
        continue
    jy, jx = np.unravel_index(np.argmax(st), st.shape)
    if not (3 <= jx <= 2 * R - 3 and 3 <= jy <= 2 * R - 3):
        continue
    sub = st[jy - 3:jy + 4, jx - 3:jx + 4] - np.median(st)
    sub = np.clip(sub, 0, None); yy, xx = np.mgrid[-3:4, -3:4]
    cx = jx + (sub * xx).sum() / sub.sum() - R; cy = jy + (sub * yy).sum() / sub.sum() - R
    out.append((x[i], y[i], cx + xi - x[i], cy + yi - y[i]))
o = np.array(out); s = 3600 * np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))
dx, dy = o[:, 2], o[:, 3]
print(f'{len(o)} stars; median offset dx={np.median(dx):.2f} dy={np.median(dy):.2f} drizzle px '
      f'= ({np.median(dx)*s:.3f}", {np.median(dy)*s:.3f}"), MAD {1.4826*np.median(np.abs(dx-np.median(dx))):.2f}/{1.4826*np.median(np.abs(dy-np.median(dy))):.2f} px')
for q in range(3):
    for p in range(3):
        m = (o[:, 0] // (data.shape[1] / 3) == p) & (o[:, 1] // (data.shape[0] / 3) == q)
        if m.sum() > 10:
            print(f'zone x{p} y{q}: n={m.sum():4d} dx={np.median(dx[m]):+.2f} dy={np.median(dy[m]):+.2f} px')
