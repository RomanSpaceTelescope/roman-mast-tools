"""Full-resolution 5-filter colour PNG of the cleaned F087-box mosaics, with USM σ=15 px ×1.0 on the display luminance.
Same recipe as render_clean_usm.py (pilot). Works in row strips with a 6σ overlap so memory stays bounded.
Pixels with no F087 data (outside its footprint) are transparent.
usage: python render_box_usm.py MOSDIR OUT.png [SIGMA AMOUNT]"""
import sys, os, glob, numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter
from PIL import Image
sys.path.insert(0, os.getcwd()); import roman_pixclarity as pc
Image.MAX_IMAGE_PIXELS = None
mos, out = sys.argv[1], sys.argv[2]
SIG, AMT = (float(sys.argv[3]), float(sys.argv[4])) if len(sys.argv) > 4 else (15.0, 1.0)
F = [('F184', 0, 0.136283, 5.99616), ('F158', 60, 0.115207, 5.91649), ('F129', 120, 0.114016, 5.22999),
     ('F106', 180, 0.122111, 3.50422), ('F087', 240, 0.106486, 2.43535)]
A = 0.006
def hue_rgb(h):
    k = (np.array([5, 3, 1]) + h / 60.0) % 6
    return (1 - np.clip(np.minimum(k, 4 - k), 0, 1)).astype(np.float32)
H = {}; shp = None
for f, *_ in F:
    p = glob.glob(f'{mos}/filter_{f}_n*/filter_{f}_n*_bin1.fits')[0]
    H[f] = fits.open(p, memmap=True)[0]
    s = H[f].data.shape; shp = s if shp is None else shp
    assert s == shp, (f, s, shp)
NY, NX = shp; print('mosaic', NX, 'x', NY, 'USM', SIG, AMT)
W = np.zeros(3, np.float32)
for f, hue, *_ in F: W += hue_rgb(hue)
outimg = np.zeros((NY, NX, 4), np.uint8)
S, M = 2048, int(6 * SIG)
for y0 in range(0, NY, S):
    a, b = max(y0 - M, 0), min(y0 + S + M, NY)
    rgb = np.zeros((b - a, NX, 3), np.float32); ok = np.ones((b - a, NX), bool); has087 = None
    for f, hue, lo, hi in F:
        d = np.array(H[f].data[a:b], np.float32)
        fin = np.isfinite(d) & (d != 0)
        if f == 'F087': has087 = fin
        ok &= fin
        x = np.clip((np.nan_to_num(d) - lo) / (hi - lo), 0, None)
        rgb += (np.arcsinh(x / A) / np.arcsinh(1 / A))[..., None] * hue_rgb(hue)
    rgb /= W
    Y = rgb @ np.asarray(pc.LUMA, np.float32); Yb = gaussian_filter(Y, SIG)
    Y2 = np.clip(Y + AMT * (Y - Yb), 0, None)
    rgb *= (Y2 / np.maximum(Y, 1e-6))[..., None]
    o = pc.apply_look(np.floor(np.clip(rgb, 0, 1) * 255 + .5), 2.5, 0.02).astype(np.uint8)
    o[~ok] = 0
    r0, r1 = y0 - a, y0 - a + min(S, NY - y0)
    outimg[y0:y0 + (r1 - r0), :, :3] = o[r0:r1]; outimg[y0:y0 + (r1 - r0), :, 3] = np.where(has087[r0:r1], 255, 0)
    print('rows', y0, 'done', flush=True)
outimg = outimg[::-1]                      # FITS y up -> image row 0 at top
# crop to the F087 pixels
rows = np.nonzero(outimg[..., 3].any(1))[0]; cols = np.nonzero(outimg[..., 3].any(0))[0]
outimg = outimg[rows[0]:rows[-1] + 1, cols[0]:cols[-1] + 1]
Image.fromarray(outimg, 'RGBA').save(out, compress_level=6)
Image.fromarray(outimg).reduce(16).save(out.replace('.png', '_bin16.png'))
print('wrote', out, outimg.shape[1], 'x', outimg.shape[0])
