"""Best ~1 deg² rectangle (grid axes) maximising F158 integration time; coverage stats for all filters.
Usage: python best_box.py MAPDIR [AREA_DEG2]"""
import sys, glob, numpy as np
from astropy.io import fits; from astropy.wcs import WCS
md = sys.argv[1]; A = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
f158 = glob.glob(md + '/exptime_filter_F158*_bin8.fits')[0]
h = fits.getheader(f158); w = WCS(h); B = h['BINFAC']; pa = B * 0.11 / 60      # arcmin per bin px
t = fits.getdata(f158) / 3600.0
maps = {fits.getheader(f)['FILTER']: fits.getdata(f) / 3600 for f in sorted(glob.glob(md + '/exptime_filter_*_bin8.fits'))}
I = np.pad(t, ((1, 0), (1, 0))).cumsum(0).cumsum(1)
best = []
for ar in (1.0, 4 / 3, 3 / 4, 3 / 2, 2 / 3):
    W = int(round(np.sqrt(A * 3600 * ar) / pa)); H = int(round(A * 3600 / (W * pa * pa)))
    if W >= t.shape[1] or H >= t.shape[0]: continue
    S = I[H:, W:] - I[:-H, W:] - I[H:, :-W] + I[:-H, :-W]
    y0, x0 = np.unravel_index(S.argmax(), S.shape)
    best.append((S.max(), ar, x0, y0, W, H))
for s, ar, x0, y0, W, H in sorted(best, reverse=True):
    c = w.pixel_to_world(x0 + W / 2 - 0.5, y0 + H / 2 - 0.5)
    box = t[y0:y0 + H, x0:x0 + W]
    edge = (x0 == 0) | (y0 == 0) | (x0 + W >= t.shape[1]) | (y0 + H >= t.shape[0])
    cov = ' '.join(f"{k}:{(v[y0:y0+H, x0:x0+W] > 0).mean():.0%}" for k, v in maps.items())
    print(f"aspect {ar:.2f}: {W*pa:.1f}x{H*pa:.1f}' centre {c.ra.deg:.5f} {c.dec.deg:+.5f}  "
          f"F158 sum {s*pa*pa/3600:.2f} h·deg², median {np.median(box):.2f} h, >=4h {np.mean(box>=4):.0%}, "
          f">=8h {np.mean(box>=8):.0%}, touches old-grid edge {edge}; coverage {cov}")
