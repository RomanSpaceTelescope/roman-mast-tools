"""Figures for the 1084 exposure-time maps. Usage: python plot_exptime.py MAPDIR FIGDIR"""
import glob, os, sys
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from astropy.io import fits
from astropy.wcs import WCS
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif'})
md, fd = sys.argv[1], sys.argv[2]
D = 2  # extra display binning
def load(p):
    d, h = fits.getdata(p), fits.getheader(p)
    ny, nx = d.shape[0] // D * D, d.shape[1] // D * D
    d = d[:ny, :nx].reshape(ny // D, D, nx // D, D).mean(axis=(1, 3))
    return d / 3600.0, WCS(h)[::D, ::D], h
files = sorted(glob.glob(md + '/exptime_filter_*_bin*.fits'))
allp = glob.glob(md + '/exptime_all_filters_bin*.fits')[0]
# money plot: all filters
t, w, h = load(allp)
fig = plt.figure(figsize=(10, 7.6)); ax = fig.add_subplot(projection=w)
im = ax.imshow(np.where(t > 0, t, np.nan), origin='lower', cmap='magma',
               norm=LogNorm(0.05, np.nanmax(t)))
ax.set_facecolor('0.85')
ax.coords[0].set_axislabel('RA'); ax.coords[1].set_axislabel('Dec')
ax.coords.grid(color='w', alpha=0.25, ls=':')
cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02); cb.set_label('cumulative integration time [h]')
ax.set_title('PID 1084: total integration time, all filters (F087+F106+F129+F158+F184)')
fig.savefig(f'{fd}/exptime_all_filters.png', dpi=150, bbox_inches='tight'); plt.close(fig)
# per filter grid on a common scale
fig = plt.figure(figsize=(16, 10))
vmax = max(fits.getdata(f).max() for f in files) / 3600
for k, f in enumerate(files):
    t, w, h = load(f)
    ax = fig.add_subplot(2, 3, k + 1, projection=w)
    im = ax.imshow(np.where(t > 0, t, np.nan), origin='lower', cmap='magma', norm=LogNorm(0.05, vmax))
    ax.set_facecolor('0.85'); ax.coords.grid(color='w', alpha=0.25, ls=':')
    ax.coords[0].set_axislabel('RA'); ax.coords[1].set_axislabel('Dec')
    cov = t > 0
    ax.set_title(f"{h['FILTER']}: {h['EXPNOTE']}\nmedian {np.median(t[cov]):.2f} h, max {t.max():.1f} h", fontsize=10)
cax = fig.add_axes([0.70, 0.12, 0.012, 0.32]); cb = fig.colorbar(im, cax=cax); cb.set_label('integration time [h]')
fig.savefig(f'{fd}/exptime_per_filter.png', dpi=130, bbox_inches='tight'); plt.close(fig)
# area vs depth (cumulative)
fig, ax = plt.subplots(figsize=(7, 4.8))
for f in files + [allp]:
    d, h = fits.getdata(f), fits.getheader(f)
    pa = (h['BINFAC'] * 0.11 / 3600) ** 2
    v = np.sort(d[d > 0].ravel())[::-1] / 3600
    ax.step(v, np.arange(1, v.size + 1) * pa, where='post', label=h['FILTER'], lw=2 if f == allp else 1.3,
            color='k' if f == allp else None)
ax.set_xscale('log'); ax.set_xlabel('integration time $\\geq t$ [h]'); ax.set_ylabel('area [deg$^2$]')
ax.legend(); ax.grid(alpha=0.3); ax.set_title('PID 1084: area reaching a given integration time')
fig.savefig(f'{fd}/exptime_area_curve.png', dpi=150, bbox_inches='tight'); plt.close(fig)
# F158 validation: N_long footprint vs NEXP
nl = glob.glob(md + '/nlong_*F158*.fits')[0]; ne = glob.glob(md + '/nexp_*F158*.fits')[0]
NL, NE = fits.getdata(nl), fits.getdata(ne)
fig, axs = plt.subplots(1, 2, figsize=(14, 5.5))
axs[0].imshow(np.where(NE > 0, NE, np.nan), origin='lower', cmap='viridis', norm=LogNorm(1, NE.max()))
axs[0].contour(NL, levels=[0.5, 6.5, 12.5], colors=['w', 'c', 'r'], linewidths=0.6)
axs[0].set_title('F158 NEXP (tiles) + rasterised 601 s coverage (white >0, cyan >6, red >12)')
bad = (NL >= NE) & (NL > 0)
axs[1].imshow(np.where(NL > 0, NE - NL, np.nan), origin='lower', cmap='coolwarm', vmin=-5, vmax=40)
axs[1].set_title(f'NEXP − N_long inside 601 s area (clipped at 0 in {bad.mean()/max((NL>0).mean(),1e-9):.2%} of it)')
for a in axs: a.set_xlabel('x [bin-8 px]'); a.set_ylabel('y [bin-8 px]')
fig.savefig(f'{fd}/exptime_f158_long_check.png', dpi=130, bbox_inches='tight'); plt.close(fig)
print('done')
