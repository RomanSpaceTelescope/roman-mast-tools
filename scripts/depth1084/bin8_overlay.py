"""Bin-8 mosaic from tiles + PNG with integration-time overlay.
Usage: python bin8_overlay.py FILTERDIR EXPTIME_FITS OUTPNG [B]
Writes FILTERDIR/<label>_bin<B>.fits (NaN-aware block mean of tile SCI)."""
import glob, os, sys, warnings
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from astropy.io import fits
from astropy.wcs import WCS
from astropy.visualization import AsinhStretch, ImageNormalize
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif'})
warnings.simplefilter('ignore', RuntimeWarning)
d, tpath, png = sys.argv[1].rstrip('/'), sys.argv[2], sys.argv[3]
B = int(sys.argv[4]) if len(sys.argv) > 4 else 8
label = os.path.basename(d)
out = f'{d}/{label}_bin{B}.fits'
h1 = fits.getheader(glob.glob(d + '/*_bin1.fits')[0])
nx, ny = h1['NAXIS1'] // B, h1['NAXIS2'] // B
if not os.path.exists(out):
    img = np.full((ny + 513, nx + 513), np.nan, np.float32)
    for t in sorted(glob.glob(d + '/tiles/*.fits')):
        with fits.open(t, memmap=True) as f:
            x0, y0 = f[0].header['MOSX0'], f[0].header['MOSY0']
            a = f[0].data.astype(np.float32)
        hy, hx = a.shape[0] // B, a.shape[1] // B
        b = np.nanmean(a[:hy * B, :hx * B].reshape(hy, B, hx, B), axis=(1, 3))
        img[y0 // B:y0 // B + hy, x0 // B:x0 // B + hx] = b
    img = img[:ny, :nx]
    hb = WCS(h1)[::B, ::B].to_header()
    for k in ('BUNIT', 'FILTER', 'PROGRAM', 'MOSLABEL', 'NCOMBINE'):
        if k in h1: hb[k] = h1[k]
    hb['BINFAC'] = (B, 'block-mean (NaN-aware) of tiles')
    fits.writeto(out, img, hb, overwrite=True)
img = fits.getdata(out); w = WCS(fits.getheader(out))
t = fits.getdata(tpath)[:ny, :nx] / 3600.0
v = img[np.isfinite(img)]
lo, med, hi = np.percentile(v, [1, 50, 99.7])
norm = ImageNormalize(vmin=med - 3 * (med - lo) / 3, vmax=hi, stretch=AsinhStretch(0.02))
fig = plt.figure(figsize=(12, 9.5)); ax = fig.add_subplot(projection=w)
ax.imshow(img, origin='lower', cmap='gray', norm=norm, interpolation='nearest')
ax.set_facecolor('k')
tt = np.where(t > 0, t, np.nan)
ax.imshow(tt, origin='lower', cmap='magma', norm=LogNorm(max(np.nanmin(tt), 0.01), np.nanmax(tt)),
          alpha=0.15, interpolation='nearest')
from scipy.ndimage import gaussian_filter
ts = gaussian_filter(np.nan_to_num(t), 40)  # 40 bin-8 px = 35": depth regions, not dither edges
LEV = tuple(range(1, 9)) if ts.max() < 10 else (4, 6, 8, 9, 10, 11, 12, 13, 14, 15, 16)
levels = [l for l in LEV if l < ts.max()] or [l for l in (0.25, 0.5, 1, 2) if l < ts.max()]
if len(levels) < 2: levels = sorted(set([0.5] + levels))
cs = ax.contour(ts, levels=levels, cmap=matplotlib.colors.ListedColormap(plt.cm.turbo(np.linspace(0.12, 1, 256))), linewidths=0.9)
cb = fig.colorbar(cs, ax=ax, fraction=0.035, pad=0.02); cb.set_label('integration-time contours [h]')
cb.lines[0].set_linewidth(6) if cb.lines else None
ax.coords[0].set_axislabel('RA'); ax.coords[1].set_axislabel('Dec')
ax.set_title(f"PID 1084 {h1.get('FILTER', label)} mosaic (bin {B}) with integration time "
             f"(α=0.15 wash; contours of the map smoothed by 35\u2033)")
fig.savefig(png, dpi=150, bbox_inches='tight'); print(png, out)
