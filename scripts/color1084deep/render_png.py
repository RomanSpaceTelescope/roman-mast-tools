"""Colour PNG of the 1084 deep 1 deg^2 mosaics with a Pixel Clarity JSON.
Usage: python render_png.py MOSAIC_DIR JSON OUT_PREFIX [BIN ...]"""
import sys, glob, os, numpy as np
from astropy.io import fits
from PIL import Image
import roman_pixclarity as pc
Image.MAX_IMAGE_PIXELS = None
mdir, jpath, outp = sys.argv[1:4]
bins = [int(b) for b in sys.argv[4:]] or [1, 4]
sch = pc.ColorScheme.load(jpath); print(sch.describe(), flush=True)
arrs = []
for ch in sch.channels:
    f = glob.glob(f'{mdir}/filter_{ch.filter}_n*/filter_{ch.filter}_n*_bin1.fits')[0]
    print(ch.filter, f, flush=True)
    arrs.append(fits.open(f, memmap=True)[0].data)
ny, nx = arrs[0].shape
for b in bins:
    oy, ox = ny // b, nx // b
    rgb = np.zeros((oy, ox, 3), np.uint8)
    step = max(1, 2048 // b)               # output rows per strip
    for r0 in range(0, oy, step):
        r1 = min(oy, r0 + step)
        pix = []
        for a in arrs:
            s = np.asarray(a[r0*b:r1*b, :ox*b], np.float64)
            if b > 1:
                with np.errstate(invalid='ignore'):
                    s = np.nanmean(s.reshape(r1-r0, b, ox, b), axis=(1, 3))
            pix.append([s])
        rgb[r0:r1], _ = sch.render(pix)
        print(f'bin{b} rows {r1}/{oy}', flush=True)
    out = f'{outp}_bin{b}.png'
    Image.fromarray(rgb[::-1]).save(out, optimize=False, compress_level=3)  # FITS y up -> PNG top
    print('wrote', out, flush=True)
