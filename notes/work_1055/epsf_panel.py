"""Panel of SCA ePSFs (log stretch, radial profile) from roman-phot exposure folders: python -I epsf_panel.py OUT.png FITS..."""
import sys, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits
out, fs = sys.argv[1], sys.argv[2:]
fig, ax = plt.subplots(2, len(fs), figsize=(3.2 * len(fs), 6.4))
for j, f in enumerate(fs):
    h = fits.open(f)[0]; a = h.data.astype(float); o = int(h.header['OVERSAMP']); a = a / a.sum()
    c = (np.array(a.shape) - 1) / 2; yy, xx = np.indices(a.shape)
    cy, cx = (a * yy).sum(), (a * xx).sum()
    ax[0, j].imshow(np.log10(np.clip(a / a.max(), 1e-4, 1)), origin='lower', cmap='magma')
    ax[0, j].set_title(f.split('/')[-1].replace('_epsf.fits', '')[-24:] + f'\ncentroid off {(cx - c[1]) / o:+.2f},{(cy - c[0]) / o:+.2f} px', fontsize=7)
    r = np.hypot(xx - c[1], yy - c[0]) / o
    for lo in np.arange(0, 12, 0.5): pass
    rb = np.arange(0, 12.5, 0.5); prof = [a[(r >= x) & (r < x + .5)].mean() for x in rb]
    ax[1, j].semilogy(rb + .25, np.array(prof) / prof[0]); ax[1, j].set(ylim=(1e-5, 1.2), xlabel='r (native px)')
fig.tight_layout(); fig.savefig(out, dpi=100)
