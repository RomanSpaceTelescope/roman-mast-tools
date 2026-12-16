"""Score one cropped test mosaic against the pro composite.
1. sky flatness: 16-px block medians, one-sided clipped plane fit; report the
   rms of the residual sky blocks (SCA steps + structure) and the plane slope.
2. pro match: bin1 4x4-averaged, pro luminance Y (Rec.709 of the 8-bit RGB) sampled
   at the same sky positions (HiPS order 10); Spearman rho, and the rms of Y about
   its binned-median curve vs asinh(x) (how one-to-one the mapping is).
usage: score_variant.py MOSAIC_bin1.fits LABEL OUT.json"""
import sys, json, numpy as np; sys.path.insert(0, '/home/mrizzo/roman-mast-tools/scripts/hips_match')
from common import read_pro, sample
from astropy.io import fits; from astropy.wcs import WCS
from scipy.stats import spearmanr
path, label, out = sys.argv[1:4]
h = fits.open(path, memmap=True); img = np.asarray(h[0].data, np.float32); w = WCS(h[0].header).celestial
def blocks(a, b, f):
    ny, nx = a.shape[0] // b, a.shape[1] // b
    v = a[:ny*b, :nx*b].reshape(ny, b, nx, b).transpose(0, 2, 1, 3).reshape(ny, nx, -1)
    with np.errstate(all='ignore'): return f(v, -1), np.isfinite(v).mean(-1)
# 1. flatness
med, fr = blocks(img, 16, np.nanmedian)
yy, xx = np.mgrid[0:med.shape[0], 0:med.shape[1]].astype(float)
B = np.stack([np.ones_like(xx), xx, yy], -1)
ok = np.isfinite(med) & (fr > 0.8)
for _ in range(20):
    c = np.linalg.lstsq(B[ok], med[ok], rcond=None)[0]; r = med - B @ c
    s = 1.4826 * np.median(np.abs(r[ok])); new = np.isfinite(med) & (fr > 0.8) & (r < 1.0 * s) & (r > -4 * s)
    if (new == ok).all(): break
    ok = new
sky_rms = float(np.std(r[ok])); slope = float(np.hypot(c[1], c[2]) * med.shape[1])  # MJy/sr across the crop width
np.save(out.replace('.json', '_skyres.npy'), np.where(ok, r, np.nan))
# 2. pro match
m4, f4 = blocks(img, 4, np.nanmean)
yy, xx = np.mgrid[0:m4.shape[0], 0:m4.shape[1]]
ra, de = w.wcs_pix2world(xx * 4 + 1.5, yy * 4 + 1.5, 0)
P = sample(ra, de, 10, {'pro': read_pro})['pro']
good = np.isfinite(m4) & (f4 == 1) & (P[..., 3] == 255)
Y = (P[..., :3] @ np.array([0.2126, 0.7152, 0.0722]))[good]; x = m4[good]
rho = float(spearmanr(x, Y).statistic)
sky0 = c[0]; z = np.arcsinh((x - sky0) / 0.01)
edges = np.quantile(z, np.linspace(0, 1, 61)); idx = np.clip(np.digitize(z, edges) - 1, 0, 59)
medY = np.array([np.median(Y[idx == i]) for i in range(60)])
scat = float(np.median(np.abs(Y - medY[idx])))
res = dict(label=label, sky_resid_rms=sky_rms, sky_plane_across_crop=slope, sky_level=float(sky0),
           spearman_pro_Y=rho, med_abs_Y_about_curve=scat, n_px=int(good.sum()))
json.dump(res, open(out, 'w'), indent=1); print(res)
