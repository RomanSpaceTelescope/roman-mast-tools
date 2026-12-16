"""Paper Fig. 3: integration-time maps per filter + sum, with the 1-deg2 box. usage: python fig_exptime.py MAPDIR MOSDIR OUT_STEM"""
import sys, glob, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from astropy.io import fits
from astropy.wcs import WCS
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif', 'font.size': 8})
md, mos, out = sys.argv[1:4]
D = 2
def load(p):
    d, h = fits.getdata(p), fits.getheader(p); ny, nx = d.shape[0]//D*D, d.shape[1]//D*D
    return d[:ny, :nx].reshape(ny//D, D, nx//D, D).mean((1, 3))/3600., WCS(h)[::D, ::D], h
bh = fits.getheader(glob.glob(mos + '/filter_F158_n*/filter_F158_n*_bin1.fits')[0]); N1, N2 = bh['NAXIS1'], bh['NAXIS2']
wb = WCS(bh)
files = sorted(glob.glob(md + '/exptime_filter_*_bin8.fits')) + glob.glob(md + '/exptime_all_filters_bin8.fits')
fig = plt.figure(figsize=(7.2, 6.4)); vmax = 18
for k, f in enumerate(files):
    t, w, h = load(f); ax = fig.add_subplot(2, 3, k+1, projection=w)
    last = k == len(files)-1
    im = ax.imshow(np.where(t > 0, t, np.nan), origin='lower', cmap='magma', norm=LogNorm(0.05, 32 if last else vmax))
    ax.set_facecolor('0.88'); ax.coords.grid(color='w', alpha=.25, ls=':')
    cx = np.array([.5, N1+.5, N1+.5, .5, .5]); cy = np.array([.5, .5, N2+.5, N2+.5, .5])
    ra, de = wb.pixel_to_world_values(cx, cy); px, py = w.world_to_pixel_values(ra, de)
    ax.plot(px, py, color='c', lw=.9)
    ax.coords[0].set_axislabel('RA' if k >= 3 else ' '); ax.coords[1].set_axislabel('Dec' if k % 3 == 0 else ' ')
    ax.coords[0].set_ticklabel(size=6); ax.coords[1].set_ticklabel(size=6)
    if k % 3: ax.coords[1].set_ticklabel_visible(False)
    if k < 3: ax.coords[0].set_ticklabel_visible(False)
    flt = h['FILTER'] if not last else 'All filters'
    ax.set_title(f"{flt}: median {np.median(t[t>0]):.2f} h, max {t.max():.1f} h", fontsize=7)
    if last: fig.colorbar(im, ax=ax, fraction=.04, pad=.02).set_label('integration time [h]')
fig.tight_layout(); fig.savefig(out + '.pdf', dpi=200); fig.savefig(out + '.png', dpi=200); print('done')
