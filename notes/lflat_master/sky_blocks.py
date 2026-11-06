"""Block sky (128 px clipped median) + 16x binned mean image of a roman-mosaic bin1 FITS -> npz."""
import sys, glob, os, numpy as np
from astropy.io import fits
B, b = 128, 16
mdir, out = sys.argv[1], sys.argv[2]
f = glob.glob(os.path.join(mdir, '*_bin1.fits'))[0]
d = fits.open(f, memmap=True)[0].data
ny, nx = d.shape
sky = np.full((ny // B, nx // B), np.nan, np.float32); frac = np.zeros_like(sky)
img = np.full((ny // b, nx // b), np.nan, np.float32)
for j in range(ny // B):
    s = np.asarray(d[j*B:(j+1)*B, :nx//B*B], np.float32)
    with np.errstate(all='ignore'):
        img[j*8:(j+1)*8, :nx//B*8] = np.nanmean(s.reshape(8, b, nx//B*8, b), axis=(1, 3))
    s = s.reshape(B, nx//B, B).transpose(1, 0, 2).reshape(nx//B, -1)
    for i in range(nx // B):
        v = s[i]; v = v[np.isfinite(v)]
        if v.size < 0.3 * B * B: continue
        m = np.median(v); r = 1.4826 * np.median(np.abs(v - m))
        n0 = v.size
        for _ in range(4):
            v = v[np.abs(v - m) < 2.5 * r] if _ else v[v < m + 2 * r]
            m = np.median(v); r = 1.4826 * np.median(np.abs(v - m))
        sky[j, i] = m; frac[j, i] = v.size / (B * B)
np.savez(out, sky=sky, frac=frac, img=img, shape=(ny, nx))
print(out, np.nanmedian(sky))
