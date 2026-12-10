"""Square crop box (centre RA/Dec, half-width) enclosing F158 regions above depth thresholds.
Box is in mosaic-grid axes (same axes as roman-grids/p01084*.json, ref 0108402001_0001)."""
import sys, numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter, label
f = sys.argv[1]; h = fits.getheader(f); w = WCS(h); B = h['BINFAC']
t = gaussian_filter(fits.getdata(f) / 3600.0, 40); px = B * 0.11 / 60  # arcmin per bin px
for thr in (2, 4, 6, 8, 10):
    m = t >= thr
    lab, n = label(m); big = lab == (np.bincount(lab.ravel())[1:].argmax() + 1)   # main connected region
    ys, xs = np.nonzero(big)
    x0, x1, y0, y1 = xs.min(), xs.max(), ys.min(), ys.max()
    c = w.pixel_to_world((x0 + x1) / 2, (y0 + y1) / 2)
    half = max(x1 - x0, y1 - y0) / 2 * px
    raw = fits.getdata(f)[y0:y1 + 1, x0:x1 + 1] / 3600
    print(f"t>={thr:2d} h: region {big.sum()*px**2/3600:.3f} deg2, box {(x1-x0)*px:.1f}x{(y1-y0)*px:.1f}', "
          f"centre {c.ra.deg:.5f} {c.dec.deg:+.5f}, --radius {half:.1f}  "
          f"box {(2*half/60)**2*1e3/ (0.11/3600)**-2*0+ (2*half*60/0.11)**2/1e6:.0f} Mpx, "
          f"median t in box {np.median(raw[raw>0]):.1f} h")
