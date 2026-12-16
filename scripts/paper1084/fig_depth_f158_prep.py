"""Step 1 of 2 (SLURM, once): every layer of the PID 1084 F158 depth figure -> one .npz.
usage: python fig_depth_f158_prep.py FILTERDIR DEPTH5_FITS AREA_JSON OUT_NPZ [EXPTIME_DIR] [PRISM_CSV] [DS=2]
The npz is north-up (TAN), bin 8*DS. Draw it with fig_depth_f158_plot.py (login node, seconds).
With PRISM_CSV (prism_footprints.py): prism SCA footprints, hatched.
With EXPTIME_DIR: outlines of where F106/F129/F184 overlap F158 (F087 left out).
Builds FILTERDIR/<label>_bin8.fits from tiles if missing (NaN-aware block mean)."""
import glob, os, sys, json, warnings
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter
warnings.simplefilter('ignore')
d, dpath, apath = sys.argv[1].rstrip('/'), *sys.argv[2:4]
B = 8; label = os.path.basename(d); bpath = f'{d}/{label}_bin{B}.fits'
h1 = fits.getheader(glob.glob(d + '/*_bin1.fits')[0]); nx, ny = h1['NAXIS1'] // B, h1['NAXIS2'] // B
if not os.path.exists(bpath):
    img = np.full((ny + 513, nx + 513), np.nan, np.float32)
    for t in sorted(glob.glob(d + '/tiles/*.fits')):
        with fits.open(t, memmap=True) as f:
            x0, y0 = f[0].header['MOSX0'], f[0].header['MOSY0']; a = f[0].data.astype(np.float32)
        hy, hx = a.shape[0] // B, a.shape[1] // B
        img[y0//B:y0//B+hy, x0//B:x0//B+hx] = np.nanmean(a[:hy*B, :hx*B].reshape(hy, B, hx, B), axis=(1, 3))
    hb = WCS(h1)[::B, ::B].to_header(); hb['BINFAC'] = B
    fits.writeto(bpath, img[:ny, :nx], hb, overwrite=True)
img = fits.getdata(bpath); w = WCS(fits.getheader(bpath))
dep = fits.getdata(dpath)[:ny, :nx].astype(float)
# smooth depth (NaN-aware, σ = 12 bin-8 px ≈ 10″) so contours follow depth regions, not single dither edges
# smooth in flux-noise space (σ5 ∝ 10^(-0.4 m)), σ = 36 bin-8 px ≈ 32″: bridges SCA gaps, keeps depth regions
SM = 36; ok = np.isfinite(dep) & np.isfinite(img); f5 = np.where(ok, 10 ** (0.4 * dep), 0)
num = gaussian_filter(f5, SM); den = gaussian_filter(ok * 1., SM)
ds = np.where(np.isfinite(img) | (den > 0.5), 2.5 * np.log10(np.maximum(num, 1e-30) / np.maximum(den, 1e-9)), np.nan)
ds[den < 0.15] = np.nan
# coverage masks: F158 itself + other filters (exposure time > 0, closed over SCA gaps), all on the F158 grid
cov = {}
def close(t):
    return gaussian_filter((np.nan_to_num(t) > 0) * 1., 20) > 0.5
cov['F158'] = close(np.where(np.isfinite(img), 1, 0))
if len(sys.argv) > 5 and sys.argv[5] != '-':
    for flt in ('F106', 'F129', 'F184'):
        q = glob.glob(f'{sys.argv[5]}/exptime_filter_{flt}_n*_bin8.fits')[0]
        cov[flt] = close(fits.getdata(q)[:ny, :nx]) & cov['F158']
# north-up: reproject image + smoothed depth onto a TAN grid with the same pixel scale, cropped to the data
from reproject import reproject_interp
from astropy.wcs.utils import proj_plane_pixel_scales
ys, xs = np.nonzero(np.isfinite(img)); rr, dd = w.pixel_to_world_values(xs[::97], ys[::97])
rc, dc = np.median(rr), np.median(dd); sc = proj_plane_pixel_scales(w)[0]
wn = WCS(naxis=2); wn.wcs.ctype = ['RA---TAN', 'DEC--TAN']; wn.wcs.crval = [rc, dc]; wn.wcs.cdelt = [-sc, sc]
px, py = wn.wcs_world2pix(rr, dd, 0); pad = 40
nx, ny = int(px.max() - px.min()) + 2 * pad, int(py.max() - py.min()) + 2 * pad
wn.wcs.crpix = [-px.min() + pad + 1, -py.min() + pad + 1]
img, _ = reproject_interp((img, w), wn, (ny, nx), order='bilinear')
ds, _ = reproject_interp((ds, w), wn, (ny, nx), order='bilinear')
cov = {k: np.nan_to_num(reproject_interp((m * 1., w), wn, (ny, nx), order='bilinear')[0]) for k, m in cov.items()}
w = wn
if len(sys.argv) > 6:  # prism: rasterise the SCA polygons of one exposure per pointing
    import pandas as pd
    from matplotlib.path import Path
    P = pd.read_csv(sys.argv[6]); P = P[P.exposure == P.exposure.min()]
    npr = np.zeros((ny, nx), np.int16)
    for _, q in P.iterrows():
        vx, vy = w.wcs_world2pix([q[f'ra{i}'] for i in range(4)], [q[f'dec{i}'] for i in range(4)], 0)
        x0, x1 = max(int(vx.min()), 0), min(int(vx.max()) + 2, nx); y0, y1 = max(int(vy.min()), 0), min(int(vy.max()) + 2, ny)
        yy, xx = np.mgrid[y0:y1, x0:x1]
        npr[y0:y1, x0:x1] += Path(np.c_[vx, vy]).contains_points(np.c_[xx.ravel(), yy.ravel()]).reshape(yy.shape)
    cov['prism'] = (gaussian_filter((npr > 0) * 1., 20) > 0.5) * 1.   # union, closed over SCA gaps
    n_prism = P.visit_id.nunique()
else:
    npr = np.zeros((ny, nx), np.int16); n_prism = 0
# downsample by DS for a light npz (block mean; masks stay fractions, contour them at 0.5)
DS = int(sys.argv[7]) if len(sys.argv) > 7 else 2
def blk(a, f=np.nanmean):
    yy, xx = a.shape[0] // DS * DS, a.shape[1] // DS * DS
    return f(a[:yy, :xx].reshape(yy // DS, DS, xx // DS, DS), axis=(1, 3)).astype(np.float32)
wd = w.deepcopy(); wd.wcs.cdelt = w.wcs.cdelt * DS; wd.wcs.crpix = (w.wcs.crpix - 0.5) / DS + 0.5
pxa = (abs(w.wcs.cdelt[0])) ** 2
areas = {k: float((m > 0.5).sum() * pxa) for k, m in cov.items()}
areas['prism_raw'] = float((npr > 0).sum() * pxa); areas['prism_ge3'] = float((npr >= 3).sum() * pxa)
areas['prism_on_m27.5'] = float(((npr > 0) & (ds >= 27.5)).sum() * pxa)
print('areas deg2:', json.dumps(areas))
np.savez_compressed(sys.argv[4], img=blk(img), depth=blk(ds), npr=blk(npr * 1., np.max),
                    **{f'cov_{k}': blk(m, np.mean) for k, m in cov.items()},
                    wcs=wd.to_header_string(), areas=json.dumps(areas), depth_areas=open(apath).read(), n_prism=n_prism)
print('wrote', sys.argv[4])
