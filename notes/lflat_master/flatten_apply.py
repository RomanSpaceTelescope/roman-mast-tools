"""Subtract sky_f * model_f (flatten_proposed.py, 128-px block grid) from every full-res tile of a roman-mosaic folder.
Writes a new mosaic folder (tiles + CSVs, model FITS); ERR/NEXP copied. Usage: SRC_DIR FILTER FIT_DIR OUT_PARENT"""
import sys, os, glob, shutil, numpy as np
from astropy.io import fits
from scipy.ndimage import map_coordinates
src, filt, fitd, outp = sys.argv[1:5]
Bk = 128
model = np.load(f'{fitd}/proposed_deg3.npz')[filt].astype(np.float64)
sky = float(np.nanmedian(np.load(f'{fitd}/blocks_{filt}.npz')['sky']))
name = os.path.basename(src.rstrip('/')); out = os.path.join(outp, name)
os.makedirs(f'{out}/tiles', exist_ok=True)
for f in glob.glob(f'{src}/*.csv'): shutil.copyfile(f, os.path.join(out, os.path.basename(f)))
g0 = None
for t in sorted(glob.glob(f'{src}/tiles/*.fits')):
    with fits.open(t) as h:
        hd = h[0].header
        if g0 is None:            # global CRPIX from the bin1 header
            g0 = fits.getheader(glob.glob(f'{src}/*_bin1.fits')[0])
        x0 = int(round(g0['CRPIX1'] - hd['CRPIX1'])); y0 = int(round(g0['CRPIX2'] - hd['CRPIX2']))
        ny, nx = h[0].data.shape
        Y, X = np.mgrid[y0:y0 + ny, x0:x0 + nx].astype(np.float32)
        M = map_coordinates(model, [(Y + 0.5) / Bk - 0.5, (X + 0.5) / Bk - 0.5], order=1, mode='nearest').astype(np.float32)
        h[0].data = h[0].data - sky * M
        h[0].header['FLATSKY'] = (sky, 'flatten: sky level the model scales (MJy/sr)')
        h[0].header['HISTORY'] = 'flatten_apply.py: subtracted sky * order-3 shared+per-filter large-scale model'
        h.writeto(f'{out}/tiles/{os.path.basename(t)}', overwrite=True)
    print(os.path.basename(t), x0, y0, flush=True)
hdr = g0.copy()
for k in ('CRPIX1', 'CRPIX2'): hdr[k] = (hdr[k] + 0.5) / Bk + 0.5
for k in ('PC1_1', 'PC1_2', 'PC2_1', 'PC2_2'):
    if k in hdr: hdr[k] = hdr[k] * Bk
fits.writeto(f'{out}/{name}_flatten_model.fits', (sky * model).astype(np.float32), hdr, overwrite=True)
print('done', out)
