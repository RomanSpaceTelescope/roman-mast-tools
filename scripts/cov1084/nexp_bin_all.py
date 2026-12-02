"""Bin the NEXP HDU of each 1084 filter mosaic 24x24 (mean). All mosaics share one grid."""
import sys, numpy as np
from astropy.io import fits
P = 's3-nexus/01084/mosaics_selfcal/'
f = sys.argv[1]; b = 24
with fits.open(f'{P}filter_{f}/filter_{f}_bin1.fits', memmap=True) as h:
    d = h['NEXP'].data; ny, nx = d.shape
    out = np.zeros((ny // b, nx // b), np.float32)
    for j in range(ny // b):
        s = np.asarray(d[j*b:(j+1)*b, :(nx//b)*b], np.float32)
        out[j] = s.reshape(b, nx // b, b).mean((0, 2))
np.save(f'{P}filter_{f}/{f}_nexp_bin24.npy', out); print(f, 'max', out.max())
