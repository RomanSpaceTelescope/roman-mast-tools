"""Money plots for docs/workflows/mosaic-sky-and-l3.md.

Compares, on one 6'x6' box where SCAs 1, 2, 4, 5 meet (program 1084,
visit 0108410003001001001, F158, 6 exposures):
  - the MAST L3 visit coadd (romancal), stitched by `roman-fits --coadd`
  - roman-mosaic --sky keep / match / overlap / overlap-gain

Usage:  python scripts/docs/plot_sky_modes.py RUN_DIR [PLOT_DIR]
RUN_DIR holds l3/ and mosaics/sky_<mode>/ from the commands in the doc.

Writes to PLOT_DIR (default RUN_DIR/plots):
  sky_modes_panels.png   the five images, same tight stretch, SCA outlines
  sky_modes_steps.png    sky level inside each SCA footprint, per image
  sky_modes_flux.png     star flux ratio roman-mosaic / L3 vs L3 flux
  sky_modes_summary.json the numbers quoted in the doc
"""
import glob
import json
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.path import Path
from astropy.io import fits
from astropy.wcs import WCS
from astropy.stats import sigma_clipped_stats
from astropy.visualization import AsinhStretch, ImageNormalize
from reproject import reproject_interp
from photutils.detection import DAOStarFinder
from photutils.aperture import CircularAperture, CircularAnnulus, aperture_photometry

R = os.path.expanduser(sys.argv[1])
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(R, 'plots')
os.makedirs(OUT, exist_ok=True)
MODES = ['keep', 'match', 'overlap', 'overlap-gain']
LABEL = 'prog01084_filter_F158_dither01_n06'

# ---------------------------------------------------------------- load
imgs, wcs0 = {}, None
for m in MODES:
    f = os.path.join(R, 'mosaics', f'sky_{m}', LABEL, f'{LABEL}_bin1.fits')
    with fits.open(f) as h:
        imgs[m] = h[0].data.astype('f8')
        w = WCS(h[0].header).celestial
        if wcs0 is None:
            wcs0, shape = w, h[0].data.shape
            nexp = h['NEXP'].data
l3f = glob.glob(os.path.join(R, 'l3/coadd/*/*_bin2.fits'))[0]
with fits.open(l3f) as h:
    l3, _ = reproject_interp((h[0].data, WCS(h[0].header).celestial), wcs0,
                             shape_out=shape, order='bilinear')
imgs = {'L3 coadd (MAST)': l3, **{f'--sky {m}': imgs[m] for m in MODES}}
valid = (nexp > 0) & np.isfinite(l3)
for k in imgs:
    imgs[k] = np.where(valid, imgs[k], np.nan)

# SCA outlines (first exposure) on the mosaic grid
fp = np.genfromtxt(os.path.join(R, 'mosaics/sky_keep', LABEL, 'mosaic_footprint.csv'),
                   delimiter=',', names=True)
polys = {int(s): np.c_[fp['x'][fp['sca'] == s], fp['y'][fp['sca'] == s]]
         for s in np.unique(fp['sca'])}
yy, xx = np.mgrid[0:shape[0], 0:shape[1]]
pts = np.c_[xx.ravel(), yy.ravel()]
# shrink each footprint by ~40 px so the masks don't touch the gaps
masks = {}
for s, p in polys.items():
    c = p.mean(0)
    inner = c + (p - c) * 0.97
    masks[s] = Path(inner).contains_points(pts).reshape(shape) & valid

# ---------------------------------------------------------------- sky per SCA
sky = {k: {} for k in imgs}
for k, im in imgs.items():
    for s, mk in masks.items():
        if mk.sum() < 1e4:
            continue
        _, med, _ = sigma_clipped_stats(im[mk][::7], sigma=2.5, maxiters=10)
        sky[k][s] = float(med)
scas = sorted(next(iter(sky.values())).keys())

# ---------------------------------------------------------------- panels
fig, axs = plt.subplots(1, 5, figsize=(20, 4.6), constrained_layout=True)
for ax, (k, im) in zip(axs, imgs.items()):
    _, med, std = sigma_clipped_stats(im[valid][::11], sigma=2.5)
    norm = ImageNormalize(vmin=med - 4 * std, vmax=med + 25 * std, stretch=AsinhStretch(0.1))
    ax.imshow(im, origin='lower', cmap='gray', norm=norm, interpolation='nearest')
    for s, p in polys.items():
        ax.plot(*np.r_[p, p[:1]].T, color='tab:orange', lw=0.7, alpha=0.8)
        c = p.mean(0)
        if 0 < c[0] < shape[1] and 0 < c[1] < shape[0]:
            ax.text(*c, f'SCA{s:02d}', color='tab:orange', ha='center', fontsize=9)
    spread = np.ptp([sky[k][s] for s in scas]) * 1e3
    ax.set_title(f'{k}\nSCA-to-SCA sky spread {spread:.2f} kJy/sr', fontsize=10)
    ax.set_xlim(0, shape[1]); ax.set_ylim(0, shape[0])
    ax.set_xticks([]); ax.set_yticks([])
fig.suptitle('Program 1084, visit 0108410003001001001, F158, 6 × 294 s, 6′×6′ box where SCAs 1, 2, 4, 5 meet '
             '(north up; stretch −4σ … +25σ around each image\'s sky)', fontsize=11)
fig.savefig(os.path.join(OUT, 'sky_modes_panels.png'), dpi=80)
plt.close(fig)

# ---------------------------------------------------------------- steps bar chart
# L3 sky times each SCA's zero-point correction zp_k (what roman-mosaic
# multiplies that SCA by): shows the L3 step is the per-SCA flux scale.
inp = np.genfromtxt(os.path.join(R, 'mosaics/sky_keep', LABEL, 'mosaic_inputs.csv'),
                    delimiter=',', names=True, dtype=None, encoding=None)
zpk_sca = {s: float(np.median(inp['zp_k'][inp['in_sca'] == s])) for s in scas}
sky_l3zp = {s: sky['L3 coadd (MAST)'][s] * zpk_sca[s] for s in scas}
bars = dict(list(sky.items())[:1] + [('L3 × zp_k', sky_l3zp)] + list(sky.items())[1:])
fig, ax = plt.subplots(figsize=(8.5, 4.4), constrained_layout=True)
nb = len(bars)
wbar = 0.8 / nb
colors = ['C0', 'lightsteelblue', 'C1', 'C2', 'C3', 'C4']
for i, (k, d) in enumerate(bars.items()):
    ref = np.mean([d[s] for s in scas])
    ax.bar(np.arange(len(scas)) + (i - nb / 2 + 0.5) * wbar,
           [(d[s] - ref) * 1e3 for s in scas], wbar, color=colors[i],
           label=f'{k} (mean {ref:.4f} MJy/sr, spread {np.ptp([d[s] for s in scas]) * 1e3:.1f} kJy/sr)')
ax.axhline(0, color='k', lw=0.6)
ax.set_xticks(range(len(scas)), [f'SCA{s:02d}' for s in scas])
ax.set_ylabel('sky − mean over the 4 SCAs  [kJy/sr]')
ax.set_title('Sky level inside each SCA footprint (2.5σ-clipped median)')
ax.legend(fontsize=8)
fig.savefig(os.path.join(OUT, 'sky_modes_steps.png'), dpi=100)
plt.close(fig)

# ---------------------------------------------------------------- star fluxes
def detect(im, nsig=30):
    _, med, std = sigma_clipped_stats(im[valid][::11], sigma=2.5)
    t = DAOStarFinder(fwhm=2.0, threshold=nsig * std, exclude_border=True)(np.where(valid, im - med, 0))
    return np.c_[t['xcentroid'], t['ycentroid']]


# Sources found in both the L3 coadd and the --sky match mosaic, matched
# within 2 px (0.22"). L3-only detections are mostly hot pixels and cosmic
# rays that roman-mosaic masks (its DQ + --clean); they are counted, not used.
xy3, xym = detect(l3), detect(imgs['--sky match'])
from scipy.spatial import cKDTree
d, j = cKDTree(xym).query(xy3, distance_upper_bound=2.0)
n_l3_only = int(np.sum(~np.isfinite(d)))
xy = xy3[np.isfinite(d)]


def clean_box(x, y, h=26):
    sl = (slice(int(y) - h, int(y) + h + 1), slice(int(x) - h, int(x) + h + 1))
    return all(np.all(np.isfinite(im[sl])) for im in imgs.values())


xy = xy[[clean_box(x, y) for x, y in xy]]
ap, an = CircularAperture(xy, r=10), CircularAnnulus(xy, r_in=16, r_out=24)


def flux(im):
    im = np.nan_to_num(im)
    a = aperture_photometry(im, ap)['aperture_sum']
    b = aperture_photometry(im, an)['aperture_sum'] / an.area
    return np.asarray(a - b * ap.area)


f3 = flux(l3)
ratios = {}
for m in MODES:
    r = flux(imgs[f'--sky {m}']) / f3
    good = (f3 > 0) & np.isfinite(r)
    ratios[m] = dict(n=int(good.sum()), median=float(np.median(r[good])),
                     mad=float(np.median(np.abs(r[good] - np.median(r[good])))))
inp = np.genfromtxt(os.path.join(R, 'mosaics/sky_keep', LABEL, 'mosaic_inputs.csv'),
                    delimiter=',', names=True, dtype=None, encoding=None)
zpk = [float(x) for x in inp['zp_k']]
# All four --sky modes give the same ratios (the annulus removes the sky),
# so plot --sky match only, one colour per SCA, with that SCA's
# zero-point correction zp_k as a line of the same colour.
r_match = flux(imgs['--sky match']) / f3
ix, iy = np.round(xy[:, 0]).astype(int), np.round(xy[:, 1]).astype(int)
per_sca = {}
fig, ax = plt.subplots(figsize=(7.5, 4.5), constrained_layout=True)
for (s, mk), c in zip(sorted(masks.items()), ['C0', 'C1', 'C2', 'C3', 'C4', 'C5']):
    on = mk[iy, ix] & (f3 > 0) & np.isfinite(r_match)
    if on.sum() < 5:
        continue
    rr = r_match[on]
    k = float(np.median(inp['zp_k'][inp['in_sca'] == s]))
    per_sca[s] = dict(n=int(on.sum()), median=float(np.median(rr)),
                      mad=float(np.median(np.abs(rr - np.median(rr)))), zp_k=k)
    ax.semilogx(f3[on], rr, 'o', ms=3.5, color=c, alpha=0.8,
                label=f'SCA{s:02d}: {on.sum()} sources, median {np.median(rr):.3f}, zp_k {k:.3f}')
    ax.axhline(k, color=c, ls='--', lw=1.2)
ax.axhline(1, color='gray', lw=0.6)
ax.set_ylim(0.6, 1.2)
ax.set_xlabel('L3 source flux in r = 10 px (1.1″) aperture  [MJy/sr · px]')
ax.set_ylabel('roman-mosaic (--sky match) / L3')
ax.set_title('Sources ≥ 30σ in both images; dashed: each SCA\'s zp correction zp_k', fontsize=10)
ax.legend(fontsize=8, loc='lower right')
fig.savefig(os.path.join(OUT, 'sky_modes_flux.png'), dpi=100)
plt.close(fig)

json.dump(dict(sky_per_sca=sky, sky_l3_times_zpk=sky_l3zp, zp_k_per_sca=zpk_sca, flux_ratio=ratios, per_sca=per_sca, zp_k_median=float(np.median(zpk)),
               n_stars=int(len(f3)), n_l3=int(len(xy3)), n_mosaic=int(len(xym)), n_l3_only=n_l3_only, shape=list(shape)),
          open(os.path.join(OUT, 'sky_modes_summary.json'), 'w'), indent=1)
print(json.dumps(dict(per_sca=per_sca, flux_ratio=ratios, n_l3=len(xy3), n_mosaic=len(xym), n_l3_only=n_l3_only, n_used=len(f3)), indent=1))
