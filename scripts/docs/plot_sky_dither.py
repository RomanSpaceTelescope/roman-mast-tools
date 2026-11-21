"""Money plots for the dithered part of docs/workflows/mosaic-sky-and-l3.md.

roman-mosaic --sky keep / match / overlap / overlap-gain on one box of a
dithered selection (program 1084, visit 0108402002001001001, F158,
exposures 1, 4, 7, 10 = one per pointing).

Usage:  python scripts/docs/plot_sky_dither.py RUN_DIR [PLOT_DIR]
RUN_DIR holds sky_<mode>/<label>/ (one roman-mosaic --out-dir per mode).

Writes to PLOT_DIR (default RUN_DIR/plots):
  sky_dither_maps.png     top: the mosaics; bottom: their large-scale sky
                          (sigma-clipped median in 64x64 px blocks)
  sky_dither_pairs.png    sky difference of every overlapping input pair,
                          as calibrated and after the --sky overlap fit
  sky_dither_summary.json numbers quoted in the doc
"""
import glob
import json
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.stats import sigma_clip
from astropy.visualization import AsinhStretch, ImageNormalize

R = os.path.expanduser(sys.argv[1])
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(R, 'plots')
os.makedirs(OUT, exist_ok=True)
MODES = ['keep', 'match', 'overlap', 'overlap-gain']
B = 64   # block size for the large-scale sky map (7")


def folder(mode):
    return sorted(glob.glob(os.path.join(R, f'sky_{mode}', 'prog*')))[0]


def load(mode):
    d = folder(mode)
    f = glob.glob(os.path.join(d, '*_bin1.fits'))[0]
    with fits.open(f) as h:
        return h[0].data.astype('f4'), h['NEXP'].data


def block_sky(im):
    ny, nx = (im.shape[0] // B) * B, (im.shape[1] // B) * B
    cube = im[:ny, :nx].reshape(ny // B, B, nx // B, B).swapaxes(1, 2).reshape(ny // B, nx // B, B * B)
    m = sigma_clip(cube, sigma=2.5, maxiters=5, axis=2, masked=True)
    out = np.ma.median(m, axis=2).filled(np.nan)
    good = np.isfinite(cube).sum(2) > 0.8 * B * B
    return np.where(good, out, np.nan)


imgs, maps, stats = {}, {}, {}
for m in MODES:
    im, nexp = load(m)
    im[nexp == 0] = np.nan
    imgs[m] = im
    maps[m] = block_sky(im)
    v = maps[m][np.isfinite(maps[m])]
    stats[m] = dict(sky_median=float(np.median(v)),
                    block_rms=float(np.std(sigma_clip(v, sigma=4))),
                    block_p95_p5=float(np.percentile(v, 95) - np.percentile(v, 5)))

fig, axs = plt.subplots(2, 4, figsize=(17, 9), constrained_layout=True)
for k, m in enumerate(MODES):
    im = imgs[m]
    med = stats[m]['sky_median']
    sd = np.nanstd(sigma_clip(im[::17, ::17], sigma=2.5).filled(np.nan))
    axs[0, k].imshow(im, origin='lower', cmap='gray', interpolation='nearest',
                     norm=ImageNormalize(vmin=med - 4 * sd, vmax=med + 25 * sd, stretch=AsinhStretch(0.1)))
    axs[0, k].set_title(f'--sky {m}', fontsize=12)
    r = axs[1, k].imshow((maps[m] - med) * 1e3, origin='lower', cmap='RdBu_r', vmin=-4, vmax=4,
                         interpolation='nearest')
    axs[1, k].set_title(f'large-scale sky − median: rms {stats[m]["block_rms"] * 1e3:.2f} kJy/sr', fontsize=10)
    for a in axs[:, k]:
        a.set_xticks([]); a.set_yticks([])
fig.colorbar(r, ax=axs[1, :], shrink=0.8, label='kJy/sr (64×64 px block medians)')
fig.suptitle('Program 1084, visit 0108402002001001001, F158, exposures 1, 4, 7, 10 (4 pointings ~3′ apart), '
             '8′×8′ box, north up', fontsize=12)
fig.savefig(os.path.join(OUT, 'sky_dither_maps.png'), dpi=70)
plt.close(fig)

# pair differences, before and after the overlap fit
pairs = {}
fig, ax = plt.subplots(figsize=(7, 4.2), constrained_layout=True)
bins = np.linspace(-6, 6, 49)
for m, c in [('overlap', 'C3'), ('overlap-gain', 'C4')]:
    t = np.genfromtxt(os.path.join(folder(m), 'mosaic_overlaps.csv'), delimiter=',', names=True,
                      dtype=None, encoding=None)
    t = t[t['used'].astype(str) == 'True']
    same = t['i_sca'] == t['j_sca']
    pairs[m] = dict(n=int(len(t)), n_cross_sca=int((~same).sum()),
                    diff_rms=float(np.sqrt(np.mean(t['diff'] ** 2))),
                    resid_rms=float(np.sqrt(np.mean(t['resid'] ** 2))))
    if m == 'overlap':
        ax.hist(t['diff'] * 1e3, bins, histtype='stepfilled', color='0.7',
                label=f'as calibrated: rms {pairs[m]["diff_rms"] * 1e3:.2f} kJy/sr')
    ax.hist(t['resid'] * 1e3, bins, histtype='step', lw=2, color=c,
            label=f'after --sky {m}: rms {pairs[m]["resid_rms"] * 1e3:.3f} kJy/sr')
ax.set_xlabel('sky difference between two overlapping inputs  [kJy/sr]')
ax.set_ylabel('input pairs')
n = pairs['overlap']
ax.set_title(f'{n["n"]} overlapping pairs, {n["n_cross_sca"]} of them between different SCAs')
ax.legend(fontsize=9)
fig.savefig(os.path.join(OUT, 'sky_dither_pairs.png'), dpi=100)
plt.close(fig)

summary = dict(maps=stats, pairs=pairs)
json.dump(summary, open(os.path.join(OUT, 'sky_dither_summary.json'), 'w'), indent=1)
print(json.dumps(summary, indent=1))
