"""Bin-2 zooms around given mosaic boxes for several crop variants, plus the
column-median profile across the feature (y), to measure width and depth."""
import sys, glob
import numpy as np
from astropy.io import fits
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 9})
root, out = sys.argv[1:3]
V = ['keep', 'overlap_plane_selfcal_strong', 'old_mosaics_selfcal_n185']
BOX = {'A_y4000': (5600, 9800, 3850, 4150), 'B_y1750': (3200, 6400, 1600, 1900)}
for name, (x0, x1, y0, y1) in BOX.items():
    fig, ax = plt.subplots(len(V) + 1, 1, figsize=(13, 2.6 * (len(V) + 1)))
    for i, v in enumerate(V):
        f = glob.glob(f'{root}/{v}/filter_*/filter_*_bin1.fits')[0]
        a = fits.getdata(f, memmap=True)[y0:y1, x0:x1].astype(np.float32)
        sky = np.nanmedian(a); s = 1.4826 * np.nanmedian(np.abs(a - sky))
        a2 = np.nanmean(a[:(a.shape[0]//2)*2, :(a.shape[1]//2)*2].reshape(a.shape[0]//2, 2, a.shape[1]//2, 2), axis=(1, 3))
        ax[i].imshow(a2, origin='lower', cmap='gray', vmin=sky - 1.5 * s, vmax=sky + 1.5 * s,
                     extent=[x0, x1, y0, y1], aspect='auto')
        ax[i].set_title(v, fontsize=8)
        p = np.nanmedian(a, axis=1)
        ax[-1].plot(np.arange(y0, y1), (p - np.nanmedian(p)) / sky * 100, label=v, lw=0.8)
    ax[-1].set_xlabel('mosaic y (px)'); ax[-1].set_ylabel('row median, % of sky'); ax[-1].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(f'{out}/zoom_{name}.png', dpi=100)
    print(name, 'done')
