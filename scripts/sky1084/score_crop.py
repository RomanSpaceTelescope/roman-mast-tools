"""Score the 1084 F158 crop variants (no pro reference): sky flatness + what each correction removed.

For each variant mosaic (bin1 FITS):
  1. 16-px block medians, one-sided clipped plane fit (same as scripts/hips_match/score_variant.py):
     rms of the residual sky blocks (steps + structure), plane amplitude across the crop.
  2. 64-px block residual rms (large-scale structure only).
  3. pixel noise: robust std of 1-px sky (MAD) in source-free blocks.
  4. difference to 'keep' smoothed by 64-px blocks: what the sky method / selfcal removed.
     Galaxy-shaped residues there = the method eats real light.
Figures: money plot (hard stretch, bin 8), residual-sky maps, difference maps, selfcal patterns.

usage: score_crop.py ROOT OUTDIR      (ROOT = .../skytest_crop/F158)
"""
import sys, os, json, glob
import numpy as np
from astropy.io import fits
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 9})

root, out = sys.argv[1:3]
os.makedirs(out, exist_ok=True)
V = [v for v in ['keep', 'selfcal_old', 'overlap_plane', 'overlap_plane_selfcal',
                  'overlap_plane_selfcal_strong', 'old_mosaics_selfcal_n185'] if glob.glob(f'{root}/{v}/filter_*/filter_*_bin1.fits')]
LAB = {'keep': '--sky keep', 'selfcal_old': '--selfcal --destripe (old)',
       'overlap_plane': 'overlap + plane', 'overlap_plane_selfcal': 'overlap + plane + selfcal',
       'overlap_plane_selfcal_strong': 'overlap + plane + selfcal (strong mask)',
       'old_mosaics_selfcal_n185': 'old full-field n185 (11-08)'}


def blocks(a, b, f):
    ny, nx = a.shape[0] // b, a.shape[1] // b
    v = a[:ny * b, :nx * b].reshape(ny, b, nx, b).transpose(0, 2, 1, 3).reshape(ny, nx, -1)
    with np.errstate(all='ignore'):
        return f(v, -1), np.isfinite(v).mean(-1)


def plane_fit(med, fr):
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
    return c, np.where(ok, r, np.nan), ok


img, res, res64, b8, stats = {}, {}, {}, {}, {}
for v in V:
    f = glob.glob(f'{root}/{v}/filter_*/filter_*_bin1.fits')[0]
    a = fits.getdata(f, memmap=True).astype(np.float32)
    med, fr = blocks(a, 16, np.nanmedian)
    c, r, ok = plane_fit(med, fr)
    m64, f64 = blocks(a, 64, np.nanmedian)
    c64, r64, ok64 = plane_fit(m64, f64)
    # pixel noise in blocks kept as sky by the 16-px fit
    ny, nx = med.shape
    sub = a[:ny * 16, :nx * 16].reshape(ny, 16, nx, 16).transpose(0, 2, 1, 3)[ok]
    sub = sub.reshape(len(sub), -1)
    mad = np.nanmedian(np.abs(sub - np.nanmedian(sub, 1, keepdims=True)), 1) * 1.4826
    stats[v] = dict(sky_level=float(c[0]),
                    sky_rms16=float(np.nanstd(r)), sky_rms64=float(np.nanstd(r64)),
                    plane_across=float(np.hypot(c[1], c[2]) * med.shape[1]),
                    pix_noise=float(np.nanmedian(mad)))
    img[v], res[v], res64[v] = a, r, r64
    b8[v] = blocks(a, 8, np.nanmean)[0]
    print(v, stats[v], flush=True)

# differences to keep (64-px block medians, mean removed)
diff = {}
for v in V[1:]:
    d, _ = blocks(img[v] - img['keep'], 64, np.nanmedian)
    diff[v] = d - np.nanmedian(d)
    stats[v]['diff_keep_rms64'] = float(np.nanstd(diff[v]))
json.dump(stats, open(f'{out}/scores.json', 'w'), indent=1)

# --- money plot: hard stretch, bin 8 -----------------------------------------
sky = stats['keep']['sky_level']; sig = stats['keep']['pix_noise'] / 8.0  # noise per bin-8 px
fig, ax = plt.subplots(2, len(V), figsize=(3.75 * len(V), 7.8), constrained_layout=True)
for i, v in enumerate(V):
    s = stats[v]
    x = b8[v] - s['sky_level']
    ax[0, i].imshow(x, origin='lower', cmap='gray', vmin=-3 * sig, vmax=12 * sig)
    ax[0, i].set_title(f"{LAB[v]}\nsky rms16 {s['sky_rms16']*1e3:.2f}e-3, rms64 {s['sky_rms64']*1e3:.2f}e-3 MJy/sr")
    im = ax[1, i].imshow(res[v] / s['sky_level'] * 100, origin='lower', cmap='RdBu_r', vmin=-1, vmax=1)
    ax[1, i].set_title(f"residual sky (16-px blocks), plane {s['plane_across']*1e3:.1f}e-3")
for a_ in ax.flat:
    a_.set_xticks([]); a_.set_yticks([])
fig.colorbar(im, ax=ax[1, :], shrink=0.7, label='% of sky')
fig.suptitle("PID 1084 F158, 20' crop, 213 exposures: hard stretch (top, −3…+12σ) and residual sky after a plane (bottom)")
fig.savefig(f'{out}/crop_money.png', dpi=110)

# --- what each method removed relative to keep --------------------------------
fig, ax = plt.subplots(1, len(V) - 1, figsize=(4.4 * (len(V) - 1), 4.6), constrained_layout=True)
for i, v in enumerate(V[1:]):
    im = ax[i].imshow(diff[v] / sky * 100, origin='lower', cmap='RdBu_r', vmin=-1, vmax=1)
    ax[i].set_title(f"{LAB[v]} − keep\nrms {stats[v]['diff_keep_rms64']/sky*100:.2f} % of sky")
    ax[i].set_xticks([]); ax[i].set_yticks([])
fig.colorbar(im, ax=ax, shrink=0.8, label='% of sky (64-px blocks)')
fig.savefig(f'{out}/crop_diff_vs_keep.png', dpi=110)

# --- selfcal patterns -----------------------------------------------------------
for v in ['selfcal_old', 'overlap_plane_selfcal', 'overlap_plane_selfcal_strong']:
    fs = sorted(glob.glob(f'{root}/{v}/patterns/pattern_sca*.fits'))
    if not fs:
        continue
    fig, ax = plt.subplots(3, 6, figsize=(14, 7.4), constrained_layout=True)
    for a_ in ax.flat:
        a_.axis('off')
    for f in fs:
        n = int(os.path.basename(f)[11:13])
        p = fits.getdata(f).astype(np.float32)
        pb = blocks(p, 16, np.nanmedian)[0]
        a_ = ax.flat[n - 1]
        im = a_.imshow(pb, origin='lower', cmap='RdBu_r', vmin=-0.02, vmax=0.02)
        a_.set_title(f'WFI{n:02d}  rms {np.nanstd(pb):.4f}')
    fig.colorbar(im, ax=ax, shrink=0.6, label='pattern (DN/s, 16-px medians)')
    fig.suptitle(f'selfcal pattern per SCA ({LAB[v]})')
    fig.savefig(f'{out}/patterns_{v}.png', dpi=100)
# --- basic vs strong mask (same overlap + plane solve) -------------------------
if 'overlap_plane_selfcal_strong' in V:
    d, _ = blocks(img['overlap_plane_selfcal'] - img['overlap_plane_selfcal_strong'], 16, np.nanmedian)
    d -= np.nanmedian(d)
    fig, ax = plt.subplots(1, 3, figsize=(15, 5), constrained_layout=True)
    for a_, v in zip(ax[:2], ['overlap_plane_selfcal', 'overlap_plane_selfcal_strong']):
        a_.imshow(res[v] / sky * 100, origin='lower', cmap='RdBu_r', vmin=-0.5, vmax=0.5)
        a_.set_title(f"{LAB[v]}\nresidual sky rms16 {stats[v]['sky_rms16']/sky*100:.3f} % of sky")
    im = ax[2].imshow(d / sky * 100, origin='lower', cmap='RdBu_r', vmin=-0.5, vmax=0.5)
    ax[2].set_title(f'basic − strong (16-px medians)\nrms {np.nanstd(d)/sky*100:.3f} % of sky')
    for a_ in ax:
        a_.set_xticks([]); a_.set_yticks([])
    fig.colorbar(im, ax=ax, shrink=0.8, label='% of sky')
    fig.savefig(f'{out}/crop_basic_vs_strong.png', dpi=110)
    stats['overlap_plane_selfcal_strong']['basic_minus_strong_rms16'] = float(np.nanstd(d))
    json.dump(stats, open(f'{out}/scores.json', 'w'), indent=1)
print('done', out)
