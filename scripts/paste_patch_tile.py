"""Fill NaN pixels of one mosaic tile from a patch mosaic made with --grid-from (same WCS, cropped).
usage: paste_patch_tile.py TILE PATCH_bin1.fits [--apply]   (dry run unless --apply; backs up TILE to TILE.orig)"""
import sys, shutil, numpy as np
from astropy.io import fits
tp, pp = sys.argv[1], sys.argv[2]; apply = '--apply' in sys.argv
th = fits.getheader(tp, 0); ph = fits.getheader(pp, 0)
ox = int(round(th['CRPIX1'] - ph['CRPIX1'])); oy = int(round(th['CRPIX2'] - ph['CRPIX2']))  # tile px = patch px + (ox, oy)
# patch px p -> tile px p + ox  (CRPIX_tile - CRPIX_patch = -(x0_tile-x0_patch))... verified below by sky-level overlap check
ox, oy = int(round(ph['CRPIX1'] - th['CRPIX1'])) * -1, int(round(ph['CRPIX2'] - th['CRPIX2'])) * -1
print('offset patch->tile', ox, oy)
with fits.open(tp) as t, fits.open(pp) as p:
    S, N = t[0].data, t['NEXP'].data; PS = p[0].data; PN = p['NEXP'].data
    ny, nx = S.shape; py, px = PS.shape
    ys, xs = np.mgrid[0:py, 0:px]; ty, tx = ys + oy, xs + ox
    ok = (ty >= 0) & (ty < ny) & (tx >= 0) & (tx < nx)
    v = PS[ok]; a = S[ty[ok], tx[ok]]
    both = np.isfinite(v) & np.isfinite(a)
    print('overlap px', both.sum(), 'median diff patch-tile', np.nanmedian(v[both] - a[both]), 'rms', np.nanstd(v[both] - a[both]))
    off = np.nanmedian(v[both] - a[both]); v = v - off  # match the tile's sky level
    fill = np.isnan(a) & np.isfinite(v); print('NaN pixels to fill', fill.sum())
    if apply:
        shutil.copy(tp, tp + '.orig')
        idx = (ty[ok][fill], tx[ok][fill])
        S[idx] = v[fill]; N[idx] = PN[ok][fill]
        t.writeto(tp, overwrite=True); print('written', tp)
