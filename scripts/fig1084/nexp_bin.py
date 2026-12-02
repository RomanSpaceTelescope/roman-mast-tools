"""Bin the NEXP extension of the 1084 F158 mosaic (24x24 mean) to find the deepest sky."""
import numpy as np
from astropy.io import fits
P = 's3-nexus/01084/mosaics_selfcal/filter_F158_n185/'
b = 24
with fits.open(P + 'filter_F158_n185_bin1.fits', memmap=True) as h:
    d = h['NEXP'].data; ny, nx = d.shape
    out = np.zeros((ny // b, nx // b), np.float32)
    for j in range(ny // b):
        s = np.asarray(d[j*b:(j+1)*b, :(nx//b)*b], np.float32)
        out[j] = s.reshape(b, nx // b, b).mean((0, 2))
np.save(P + 'F158_nexp_bin24.npy', out); print('max', out.max())
