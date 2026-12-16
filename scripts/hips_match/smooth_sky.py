"""Smooth large-scale sky of a bin1 mosaic: block medians -> one-sided clipped
polynomial in (u, v) = tangent offsets / 0.5 deg about the field centre.
usage: smooth_sky.py MOSAIC.fits OUT.json [--block 32] [--deg 2] [--clip 1.5]"""
import sys, json, argparse, numpy as np
from astropy.io import fits; from astropy.wcs import WCS
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
ap = argparse.ArgumentParser(); ap.add_argument('mosaic'); ap.add_argument('out')
ap.add_argument('--block', type=int, default=32); ap.add_argument('--deg', type=int, default=2)
ap.add_argument('--clip', type=float, default=1.5); ap.add_argument('--center', default='50.6817,-37.2472'); A = ap.parse_args()
RA0, DE0 = map(float, A.center.split(','))
h = fits.open(A.mosaic, memmap=True); img = h[0].data; w = WCS(h[0].header)
b = A.block; ny, nx = img.shape[0] // b, img.shape[1] // b
med = np.full((ny, nx), np.nan); frac = np.zeros((ny, nx))
for j in range(ny):
    row = np.asarray(img[j*b:(j+1)*b, :nx*b], np.float32).reshape(b, nx, b).transpose(1, 0, 2).reshape(nx, -1)
    fin = np.isfinite(row); frac[j] = fin.mean(1)
    with np.errstate(all='ignore'):
        med[j] = np.nanmedian(np.where(fin, row, np.nan), 1)
yy, xx = np.mgrid[0:ny, 0:nx]; ra, de = w.wcs_pix2world(xx*b + b/2 - .5, yy*b + b/2 - .5, 0)
u = (ra - RA0) * np.cos(np.radians(DE0)) / 0.5; v = (de - DE0) / 0.5
terms = [(i, k) for i in range(A.deg+1) for k in range(A.deg+1-i)]
Bm = np.stack([u**i * v**k for i, k in terms], -1)
ok = np.isfinite(med) & (frac > 0.8)
for it in range(15):
    c = np.linalg.lstsq(Bm[ok], med[ok], rcond=None)[0]; r = med - Bm @ c
    s = 1.4826 * np.median(np.abs(r[ok])); new = np.isfinite(med) & (frac > 0.8) & (r < A.clip * s) & (r > -4 * s)
    if (new == ok).all(): break
    ok = new
sky = Bm @ c
json.dump(dict(terms=terms, coef=c.tolist(), ra0=RA0, dec0=DE0, scale_deg=0.5, block=b, rms=float(s),
               kept=float(ok.sum() / np.isfinite(med).sum())), open(A.out, 'w'), indent=1)
print(A.mosaic, 'coef', dict(zip(map(str, terms), np.round(c, 4))), 'rms', s, 'kept', ok.sum() / np.isfinite(med).sum())
plt.rcParams['font.family'] = 'serif'
fig, ax = plt.subplots(1, 3, figsize=(18, 5))
lo, hi = np.nanpercentile(med, [1, 90])
for a, im, t in zip(ax, [med, np.where(np.isfinite(med), sky, np.nan), np.where(ok, med - sky, np.nan)],
                    ['block medians', f'fitted sky (deg {A.deg})', 'residual, blocks used in the fit']):
    m = a.imshow(im, origin='lower', vmin=(lo if t != 'residual, blocks used in the fit' else -3*s), vmax=(hi if t != 'residual, blocks used in the fit' else 3*s), cmap='magma' if 'resid' not in t else 'RdBu_r'); a.set_title(t); plt.colorbar(m, ax=a, label='MJy/sr')
fig.suptitle(A.mosaic.split('/')[-1]); fig.tight_layout(); fig.savefig(A.out.replace('.json', '.png'), dpi=80)
