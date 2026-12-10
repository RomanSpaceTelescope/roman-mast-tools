"""Base vs --outlier-reject mosaic of the same crop: money plot + numbers.

    python compare_outlier.py BASE_DIR OUTLIER_DIR RA DEC OUT_PREFIX

Metrics (same pixels in both, NEXP >= 3 in base):
  spikes   : pixels > 10σ above a 7x7 median, isolated (3x3 max; ≤ 2 neighbours > 5σ) = CR-like
  sky σ    : 1.4826 MAD of (image − 7x7 median) on sky pixels
  star flux: r = 4 px aperture − annulus, bright isolated stars, outlier/base − 1
  changed  : pixels where |outlier − base| > 3σ_pixel
"""
import glob, json, sys
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage as nd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 9})

base_dir, out_dir, ra, dec, prefix = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), sys.argv[5]


def load(d):
    f = sorted(glob.glob(f'{d}/filter_*/filter_*_bin1.fits'))[0]
    h = fits.open(f)
    names = [x.name for x in h]
    sci = h['SCI'].data.astype(np.float32) if 'SCI' in names else h[0].data.astype(np.float32)
    nexp = h['NEXP'].data if 'NEXP' in names else None
    w = WCS(h['SCI'].header if 'SCI' in names else h[0].header)
    return f, sci, nexp, w


fb, B, NB, w = load(base_dir)
fo, O, NO, _ = load(out_dir)
ok = np.isfinite(B) & np.isfinite(O) & ((NB >= 3) if NB is not None else True)
medB = nd.median_filter(np.nan_to_num(B), 7)
medO = nd.median_filter(np.nan_to_num(O), 7)
rB, rO = B - medB, O - medO
sky = ok & (np.abs(rB) < 5 * 1.4826 * np.nanmedian(np.abs(rB[ok])))
sB = 1.4826 * np.median(np.abs(rB[sky])); sO = 1.4826 * np.median(np.abs(rO[sky]))


def spikes(r, s):
    hi = (r > 10 * s) & ok & (r == nd.maximum_filter(r, 3))
    nb = nd.convolve((r > 5 * s).astype(int), np.ones((3, 3), int), mode='constant') - 1
    return hi & (nb <= 2)


kB, kO = spikes(rB, sB), spikes(rO, sO)
area = ok.sum() * (0.11 / 60) ** 2
changed = ok & (np.abs(O - B) > 3 * sB)
# stars: bright local maxima, isolated
pk = (rB > 200 * sB) & (rB == nd.maximum_filter(rB, 25)) & ok
ys, xs = np.nonzero(pk)
yy, xx = np.mgrid[-12:13, -12:13]; rr = np.hypot(yy, xx)
ratio = []
for y, x in zip(ys, xs):
    if 12 <= y < B.shape[0] - 12 and 12 <= x < B.shape[1] - 12:
        sb, so = B[y - 12:y + 13, x - 12:x + 13], O[y - 12:y + 13, x - 12:x + 13]
        fl = [np.nansum(s[rr <= 4]) - np.nanmedian(s[(rr > 8) & (rr <= 12)]) * (rr <= 4).sum() for s in (sb, so)]
        if fl[0] > 0:
            ratio.append(fl[1] / fl[0] - 1)
ratio = np.array(ratio)
res = dict(base=fb, outlier=fo, sky_sigma_base=float(sB), sky_sigma_outlier=float(sO),
           spikes_per_arcmin2_base=float(kB.sum() / area), spikes_per_arcmin2_outlier=float(kO.sum() / area),
           n_spikes_base=int(kB.sum()), n_spikes_outlier=int(kO.sum()),
           frac_changed_3sigma=float(changed.sum() / ok.sum()), n_stars=len(ratio),
           star_flux_ratio_median=float(np.median(ratio)) if len(ratio) else None,
           star_flux_ratio_p5_p95=[float(np.percentile(ratio, 5)), float(np.percentile(ratio, 95))] if len(ratio) else None,
           nexp_mean_base=float(NB[ok].mean()) if NB is not None else None,
           nexp_mean_outlier=float(NO[ok].mean()) if NO is not None else None)
json.dump(res, open(prefix + '_scores.json', 'w'), indent=1)
print(json.dumps(res, indent=1))

x0, y0 = w.world_to_pixel_values(ra, dec)
x0, y0 = int(round(float(x0))), int(round(float(y0)))
h = 60
sl = (slice(max(y0 - h, 0), y0 + h), slice(max(x0 - h, 0), x0 + h))
fig, ax = plt.subplots(2, 3, figsize=(11, 7.4))
v0, v1 = np.nanmedian(B) - 3 * sB, np.nanmedian(B) + 15 * sB
for a, img, t in ((ax[0, 0], B, 'base (no outlier step)'), (ax[0, 1], O, '--outlier-reject')):
    a.imshow(img[sl], origin='lower', cmap='gray', vmin=v0, vmax=v1)
    a.set_title(f'{t}\nstreak at 17:42:07.86 +73:07:43.3 (13″ box)')
d = (O - B)[sl]
ax[0, 2].imshow(d, origin='lower', cmap='RdBu_r', vmin=-10 * sB, vmax=10 * sB)
ax[0, 2].set_title('outlier − base (±10σ)')
for a in ax[0]:
    a.set_xticks([]); a.set_yticks([])
# whole crop: spike maps
ax[1, 0].imshow(B, origin='lower', cmap='gray', vmin=v0, vmax=v1)
yb, xb = np.nonzero(kB); ax[1, 0].plot(xb, yb, 'o', mfc='none', mec='r', ms=4, mew=0.6)
ax[1, 0].set_title(f'base: {kB.sum()} isolated >10σ spikes ({kB.sum() / area:.1f}/arcmin²)')
ax[1, 1].imshow(O, origin='lower', cmap='gray', vmin=v0, vmax=v1)
yo, xo = np.nonzero(kO); ax[1, 1].plot(xo, yo, 'o', mfc='none', mec='r', ms=4, mew=0.6)
ax[1, 1].set_title(f'outlier: {kO.sum()} spikes ({kO.sum() / area:.1f}/arcmin²)')
for a in ax[1, :2]:
    a.set_xticks([]); a.set_yticks([])
if len(ratio):
    ax[1, 2].hist(100 * ratio, bins=30, color='0.3')
    ax[1, 2].set_xlabel('star flux (r = 4 px): outlier / base − 1 [%]')
    ax[1, 2].set_title(f'{len(ratio)} bright stars, median {100 * np.median(ratio):+.3f} %')
fig.suptitle(f'PID 1084 F184, 6′ crop: roman-mosaic with vs without --outlier-reject '
             f'(sky σ {sB:.2e} → {sO:.2e} MJy/sr)')
fig.tight_layout()
fig.savefig(prefix + '_money.png', dpi=130)
print('wrote', prefix + '_money.png')
