"""Mean NEXP (full resolution) inside the two cutout boxes for the 4 colour mosaics."""
import numpy as np
from astropy.io import fits; from astropy.wcs import WCS
M = 's3-nexus/01084/mosaics_selfcal/'
H = lambda h, m, s: 15 * (h + m / 60 + s / 3600); D = lambda d, m, s: d + m / 60 + s / 3600
BOX = {'Cutout 1': (H(17, 40, 0.1), H(17, 40, 46.2), D(73, 5, 7), D(73, 8, 15)),
       'Cutout 2': (H(17, 33, 15.8), H(17, 34, 18.6), D(72, 57, 8), D(73, 0, 30))}
for lab in ['F087_n12', 'F129_n36', 'F158_n185', 'F184_n84']:
    with fits.open(f'{M}filter_{lab}/filter_{lab}_bin1.fits', memmap=True) as h:
        w = WCS(h[0].header); n = h['NEXP'].data
        for k, (r0, r1, d0, d1) in BOX.items():
            x, y = w.wcs_world2pix([r0, r1, r0, r1], [d0, d0, d1, d1], 0)
            s = np.asarray(n[int(y.min()):int(y.max()), int(x.min()):int(x.max())], float)
            yy, xx = np.indices(s.shape)          # keep only pixels inside the RA/Dec box
            ra, de = w.wcs_pix2world(xx + int(x.min()), yy + int(y.min()), 0)
            s = s[(ra > r0) & (ra < r1) & (de > d0) & (de < d1)]
            print(f'{lab:10s} {k}: NEXP mean {s.mean():6.1f}  min {s.min():4.0f}  max {s.max():4.0f}', flush=True)
