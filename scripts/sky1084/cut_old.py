"""Cut an old full-field 1084 mosaic onto the 20' crop grid (same p01084 grid,
so an integer offset from CRPIX) as a score_crop.py variant folder."""
import os, sys
import numpy as np
from astropy.io import fits

old, ref, outdir = sys.argv[1:4]
ho = fits.getheader(old); hr = fits.getheader(ref)
assert (ho['CRVAL1'], ho['CRVAL2']) == (hr['CRVAL1'], hr['CRVAL2'])
x0 = int(round(ho['CRPIX1'] - hr['CRPIX1'])); y0 = int(round(ho['CRPIX2'] - hr['CRPIX2']))
nx, ny = hr['NAXIS1'], hr['NAXIS2']
a = fits.getdata(old, memmap=True)[y0:y0 + ny, x0:x0 + nx].astype(np.float32)
h = hr.copy(); h['HISTORY'] = f'cut from {old} at x0={x0} y0={y0}'
for k in ho:
    if k.startswith('MOS') and k not in ('MOSNX', 'MOSNY'):
        h[k] = ho[k]
lab = ho['MOSLABEL']
os.makedirs(f'{outdir}/{lab}', exist_ok=True)
fits.writeto(f'{outdir}/{lab}/{lab}_bin1.fits', a, h, overwrite=True)
print('cut', a.shape, 'x0', x0, 'y0', y0, 'finite', np.isfinite(a).mean())
