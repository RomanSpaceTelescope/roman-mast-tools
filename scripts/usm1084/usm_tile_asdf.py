"""Write before/after unsharp-mask images of one tile into one ASDF file."""
import sys, numpy as np, asdf
from astropy.io import fits
from scipy.ndimage import gaussian_filter
tile, out = sys.argv[1], sys.argv[2]
with fits.open(tile) as h:
    hdu = next(x for x in h if x.data is not None and x.data.ndim == 2)
    d = hdu.data.astype(np.float32); hdr = hdu.header
ok = np.isfinite(d) & (d != 0)
sky = float(np.median(d[ok])); rms = float(1.4826*np.median(np.abs(d[ok]-sky)))
L = np.clip(np.arcsinh(np.where(ok, d-sky, 0)/rms/3)/np.arcsinh(2000/3), -0.02, 1).astype(np.float32)
w200 = None
def usm(s, a=1.0):
    w = gaussian_filter(ok.astype(np.float32), s)
    g = gaussian_filter(np.where(ok, L, 0), s)/np.maximum(w, 1e-3)
    return np.clip(L + a*(L-g), 0, 1).astype(np.float32)
af = asdf.AsdfFile({
  "source_tile": tile, "units_data": "MJy/sr", "sky": sky, "rms": rms,
  "stretch": "L = clip(asinh((f-sky)/rms/3)/asinh(2000/3), -0.02, 1)",
  "usm": "L' = clip(L + a*(L - G_sigma L), 0, 1), gap-normalised Gaussian",
  "wcs_fits_header": {k: hdr[k] for k in hdr if k and k not in ("COMMENT", "HISTORY")},
  "data": d,                     # original pixels
  "before": L,                   # stretched display image
  "after_sigma200_a1": usm(200), # Orion recipe scale (22")
  "after_sigma25_a1": usm(25),
})
af.write_to(out, all_array_compression="zlib"); print("wrote", out)
