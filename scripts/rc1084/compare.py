"""Compare romancal skycell coadds (0.055") with our 0.11" strong-mask crop on the
skycell's footprint. Everything measured in arcsec-sized boxes so the two pixel
scales compare fairly.

Metrics per version:
  sky_rms_1.76 / sky_rms_7   residual sky after a clipped plane fit, block medians of 1.76"/7" boxes, % of sky
  plane_pct                  plane amplitude across the cell, % of sky
  noise_px                   pixel MAD in sky boxes (MJy/sr)
  noise_0.22                 σ of 0.22"-box means (MAD) — the same area for both scales, shows noise correlation
  corr1                      lag-1 autocorrelation of sky pixels
  fwhm_arcsec, ee50_arcsec   median over isolated unsaturated stars (same stars in every version)
  spikes_per_arcmin2         isolated single-pixel > 8σ spikes (leftover CR / hot pixels)
"""
import sys, glob, json, os
import numpy as np
import roman_datamodels as rdm
from astropy.io import fits
from astropy.wcs import WCS
from reproject import reproject_interp
from scipy.ndimage import median_filter, maximum_filter
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 9})

work, crop_fits, out = sys.argv[1:4]
os.makedirs(out, exist_ok=True)
V = ['rc_default', 'rc_raw_sub', 'rc_ours']
LAB = {'rc_default': 'romancal defaults (MAST-like)\npixfrac 1, sky kept', 'rc_raw_sub': 'romancal, skymatch subtract\npixfrac 0.7',
       'rc_ours': 'our corrections → romancal\npixfrac 0.7', 'ours_011': 'our 0.11″ mosaic (strong)\nbilinear, reprojected'}
img, wcs, scale = {}, {}, {}
for v in V:
    f = glob.glob(f'{work}/{v}/*_coadd.asdf')
    if not f:
        continue
    with rdm.open(f[0]) as dm:
        img[v] = np.asarray(dm.data, dtype=np.float32)
        wt = np.asarray(dm.weight)
        img[v][~(wt > 0)] = np.nan
        w = dm.meta.wcs
        # FITS-like WCS of the skycell from the coadd's own header keywords if present, else via gwcs → fits approx
        try:
            hs = w.to_fits_sip(degree=2)
            wcs[v] = WCS(hs[0] if isinstance(hs, tuple) else hs)   # gwcs returns Header (new) or (Header, ...) (old)
        except Exception as e:
            print(v, 'WCS conversion failed:', repr(e), flush=True); wcs[v] = None
    scale[v] = 0.055
    print(v, img[v].shape, 'finite', np.isfinite(img[v]).mean(), flush=True)
ref = next(v for v in V if v in img)
# our 0.11" crop reprojected onto the skycell grid (bilinear) for the side-by-side view and star matching
h = fits.getheader(crop_fits)
crop = fits.getdata(crop_fits).astype(np.float32)
oy, _ = reproject_interp((crop, WCS(h)), wcs[ref], shape_out=img[ref].shape, order='bilinear')
img['ours_011'] = oy.astype(np.float32); scale['ours_011'] = 0.055   # resampled: metrics below use native too
native = dict(ours_011=(crop, 0.11, WCS(h)))


def blocks(a, b, f):
    ny, nx = a.shape[0] // b, a.shape[1] // b
    v = a[:ny * b, :nx * b].reshape(ny, b, nx, b).transpose(0, 2, 1, 3).reshape(ny, nx, -1)
    with np.errstate(all='ignore'):
        return f(v, -1), np.isfinite(v).mean(-1)


def plane_resid(med, fr):
    yy, xx = np.mgrid[0:med.shape[0], 0:med.shape[1]].astype(float)
    B = np.stack([np.ones_like(xx), xx, yy], -1)
    ok = np.isfinite(med) & (fr > 0.8)
    for _ in range(20):
        c = np.linalg.lstsq(B[ok], med[ok], rcond=None)[0]
        r = med - B @ c
        s = 1.4826 * np.median(np.abs(r[ok]))
        new = np.isfinite(med) & (fr > 0.8) & (r < 1.0 * s) & (r > -4 * s)
        if (new == ok).all():
            break
        ok = new
    return c, np.where(ok, r, np.nan)


def metrics(a, px):
    out = {}
    b1, b7 = int(round(1.76 / px)), int(round(7.04 / px))
    m1, f1 = blocks(a, b1, np.nanmedian); c, r1 = plane_resid(m1, f1)
    m7, f7 = blocks(a, b7, np.nanmedian); _, r7 = plane_resid(m7, f7)
    sky = c[0]
    out.update(sky=float(sky), sky_rms_176=float(np.nanstd(r1) / sky * 100), sky_rms_7=float(np.nanstd(r7) / sky * 100),
               plane_pct=float(np.hypot(c[1], c[2]) * m1.shape[1] / sky * 100))
    # sky pixels: inside blocks kept by the plane fit
    ok = np.isfinite(r1)
    ny, nx = m1.shape
    sub = a[:ny * b1, :nx * b1].reshape(ny, b1, nx, b1).transpose(0, 2, 1, 3)[ok].reshape(ok.sum(), -1)
    mad = np.nanmedian(np.abs(sub - np.nanmedian(sub, 1, keepdims=True)), 1) * 1.4826
    out['noise_px'] = float(np.nanmedian(mad))
    k = int(round(0.22 / px))
    s2 = sub.reshape(len(sub), b1, b1)[:, :b1 // k * k, :b1 // k * k]
    s2 = s2.reshape(len(sub), b1 // k, k, b1 // k, k).mean(axis=(2, 4)).reshape(len(sub), -1)
    out['noise_022'] = float(np.nanmedian(np.nanmedian(np.abs(s2 - np.nanmedian(s2, 1, keepdims=True)), 1) * 1.4826))
    z = sub.reshape(len(sub), b1, b1) - np.nanmedian(sub, 1)[:, None, None]
    zz = z[:, :, :-1] * z[:, :, 1:]
    out['corr1'] = float(np.nanmean(zz) / np.nanmean(z ** 2))
    # isolated single-pixel spikes
    bg = median_filter(np.nan_to_num(a, nan=sky), size=5)
    d = (a - bg) / out['noise_px']
    neigh = maximum_filter(np.where(np.isfinite(d), d, 0), size=3, mode='constant')
    d2 = np.where(np.isfinite(d), d, 0)
    second = maximum_filter(np.where(d2 == neigh, -np.inf, d2), size=3)   # rough: brightest other pixel
    spikes = (d2 > 8) & (d2 == neigh) & (second < 2)
    area = np.isfinite(a).sum() * (px / 60) ** 2
    out['spikes_per_arcmin2'] = float(spikes.sum() / area)
    return out


S = {}
for v in V:
    if v in img:
        S[v] = metrics(img[v], 0.055)
# native 0.11" metrics on the skycell footprint: reproject the skycell mask onto the crop grid and cut its bbox
cr, px, cw = native['ours_011']
msk, _ = reproject_interp((np.isfinite(img[ref]).astype(np.float32), wcs[ref]), cw, shape_out=cr.shape, order='nearest-neighbor')
yy, xx = np.where(msk > 0.5)
cut = cr[yy.min():yy.max() + 1, xx.min():xx.max() + 1].copy(); cut[~(msk[yy.min():yy.max() + 1, xx.min():xx.max() + 1] > 0.5)] = np.nan
S['ours_011'] = metrics(cut, 0.11)

# ---- stars: isolated, unsaturated, found on rc_ours (or ref), measured in every version ----
from photutils.detection import DAOStarFinder
base = 'rc_ours' if 'rc_ours' in img else ref
a = img[base]; sky = S[base]['sky']; sg = S[base]['noise_px']
tab = DAOStarFinder(fwhm=3.0, threshold=50 * sg, exclude_border=True)(np.nan_to_num(a - sky, nan=0))
xy = np.c_[tab['xcentroid'], tab['ycentroid']]; pk = np.asarray(tab['peak'])
from scipy.spatial import cKDTree
dd, _ = cKDTree(xy).query(xy, k=2)
sel = (dd[:, 1] > 60) & (pk < np.percentile(pk, 90)) & (pk > 100 * sg)
xy = xy[sel][:300]


def star_shape(a, x, y, px, sky):
    r = int(round(1.5 / px)); xi, yi = int(round(x)), int(round(y))
    st = a[yi - r:yi + r + 1, xi - r:xi + r + 1] - sky
    if st.shape != (2 * r + 1, 2 * r + 1) or not np.isfinite(st).all():
        return np.nan, np.nan
    yy, xx = np.mgrid[-r:r + 1, -r:r + 1]
    cy, cx = np.unravel_index(np.argmax(st), st.shape)
    rr = np.hypot(xx - (cx - r), yy - (cy - r)) * px
    pkv = st.max()
    # FWHM from the area above half max (≈ circular)
    fw = 2 * np.sqrt((st > pkv / 2).sum() * px * px / np.pi)
    o = np.argsort(rr.ravel()); cs = np.cumsum(st.ravel()[o]); tot = cs[-1]
    ee50 = rr.ravel()[o][np.searchsorted(cs, 0.5 * tot)] if tot > 0 else np.nan
    return fw, ee50


for v in list(S):
    aa = img[v] if v != 'ours_011' else img['ours_011']
    fw = np.array([star_shape(aa, x, y, 0.055, S[v]['sky']) for x, y in xy])
    S[v]['n_stars'] = int(np.isfinite(fw[:, 0]).sum())
    S[v]['fwhm_arcsec'] = float(np.nanmedian(fw[:, 0])); S[v]['ee50_arcsec'] = float(np.nanmedian(fw[:, 1]))
# native 0.11" star shapes (no second resampling)
xy11 = np.column_stack(cw.world_to_pixel(wcs[ref].pixel_to_world(xy[:, 0], xy[:, 1])))
fw = np.array([star_shape(cr, x, y, 0.11, S['ours_011']['sky']) for x, y in xy11])
S['ours_011'].update(fwhm_native_arcsec=float(np.nanmedian(fw[:, 0])), ee50_native_arcsec=float(np.nanmedian(fw[:, 1])))
json.dump(S, open(f'{out}/scores.json', 'w'), indent=1)
for v, s in S.items():
    print(v, json.dumps({k: round(x, 5) if isinstance(x, float) else x for k, x in s.items()}))

# ---- money plots ----
order = [v for v in ['rc_default', 'rc_raw_sub', 'rc_ours', 'ours_011'] if v in img]
fig, ax = plt.subplots(1, len(order), figsize=(4.2 * len(order), 4.6), constrained_layout=True)
for a_, v in zip(ax, order):
    b = blocks(img[v], 16, np.nanmedian)[0]; s = S[v]
    a_.imshow((b - s['sky']) / s['sky'] * 100, origin='lower', cmap='gray', vmin=-1, vmax=3)
    a_.set_title(f"{LAB[v]}\nsky rms 1.76″ {s['sky_rms_176']:.3f} %, plane {s['plane_pct']:.2f} %", fontsize=8)
    a_.set_xticks([]); a_.set_yticks([])
fig.suptitle('PID 1084 F158, skycell 261p72x37y67 (4.6′), 0.88″ block medians, −1…+3 % of sky')
fig.savefig(f'{out}/skycell_sky.png', dpi=110)
# zoom: 30" around the median-brightness star nearest the centre with a galaxy-rich field
cy, cx = np.array(img[ref].shape) // 2
z = int(15 / 0.055)
fig, ax = plt.subplots(1, len(order), figsize=(4.2 * len(order), 4.4), constrained_layout=True)
for a_, v in zip(ax, order):
    st = img[v][cy - z:cy + z, cx - z:cx + z] - S[v]['sky']; sg = S[v]['noise_px']
    a_.imshow(np.arcsinh(st / (3 * sg)), origin='lower', cmap='gray', vmin=-1, vmax=6)
    a_.set_title(f"{LAB[v]}\nFWHM {S[v]['fwhm_arcsec']:.3f}″, EE50 {S[v]['ee50_arcsec']:.3f}″", fontsize=8)
    a_.set_xticks([]); a_.set_yticks([])
fig.suptitle('30″ zoom at the skycell centre (asinh, same scale in σ)')
fig.savefig(f'{out}/skycell_zoom.png', dpi=110)
print('done', out)
