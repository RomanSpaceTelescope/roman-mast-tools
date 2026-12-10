"""Show the isolated single-pixel > 8σ spikes counted in compare.py (spikes_per_arcmin2).

For each romancal version: find the spikes (same rule as compare.py), then
  - stamps (1.65" = 31 px at 0.055") of the 24 brightest rc_ours spikes in all versions + the 0.11" crop
  - spike map over the skycell, on top of the drizzle weight
  - weight at spikes vs all pixels, peak-σ histogram, and how many rc_ours spikes recur in rc_raw_sub / rc_default
Usage: python spikes.py WORK CROP_FITS OUT
"""
import sys, glob, json, os
import numpy as np
import roman_datamodels as rdm
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import median_filter, maximum_filter
from scipy.spatial import cKDTree
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 8})

work, crop_fits, out = sys.argv[1:4]
os.makedirs(out, exist_ok=True)
V = ['rc_default', 'rc_raw_sub', 'rc_ours']
TIT = {'rc_default': 'romancal defaults\npixfrac 1', 'rc_raw_sub': 'romancal sky subtract\npixfrac 0.7',
       'rc_ours': 'ours → romancal\npixfrac 0.7', 'ours_011': 'our 0.11″ mosaic'}
img, wt, wcs = {}, {}, {}
for v in V:
    with rdm.open(glob.glob(f'{work}/{v}/*_coadd.asdf')[0]) as dm:
        a = np.asarray(dm.data, dtype=np.float32); w = np.asarray(dm.weight, dtype=np.float32)
        a[~(w > 0)] = np.nan; img[v], wt[v] = a, w
        hs = dm.meta.wcs.to_fits_sip(degree=2); wcs[v] = WCS(hs[0] if isinstance(hs, tuple) else hs)
crop = fits.getdata(crop_fits).astype(np.float32); cw = WCS(fits.getheader(crop_fits))


def find_spikes(a):
    sky = np.nanmedian(a); fin = np.isfinite(a)
    samp = a[fin][::97]; noise = 1.4826 * np.nanmedian(np.abs(samp - np.nanmedian(samp)))
    bg = median_filter(np.nan_to_num(a, nan=sky), size=5)
    d2 = np.where(fin, (a - bg) / noise, 0)
    neigh = maximum_filter(d2, size=3, mode='constant')
    second = maximum_filter(np.where(d2 == neigh, -np.inf, d2), size=3)
    sp = (d2 > 8) & (d2 == neigh) & (second < 2)
    y, x = np.nonzero(sp)
    return x, y, d2[y, x], d2, noise, sky


res = {}
for v in V:
    x, y, s, d2, noise, sky = find_spikes(img[v])
    res[v] = dict(x=x, y=y, s=s, noise=noise, sky=sky, d2=d2)
    print(v, 'spikes', len(x), 'noise', noise, flush=True)

o = res['rc_ours']
# recurrence: same sky position (within 1 px) in the other versions?
summary = {}
for v in V:
    r = res[v]
    summary[v] = dict(n=int(len(r['x'])), weight_median_all=float(np.nanmedian(wt[v][wt[v] > 0][::97])),
                      weight_median_spikes=float(np.median(wt[v][r['y'], r['x']])) if len(r['x']) else None,
                      sigma_median=float(np.median(r['s'])) if len(r['s']) else None)
    if v != 'rc_ours' and len(r['x']):
        dd, _ = cKDTree(np.c_[r['x'], r['y']]).query(np.c_[o['x'], o['y']])
        summary[v]['frac_of_rc_ours_spikes_also_here'] = float((dd <= 1.5).mean())
# what do the other versions show at rc_ours spike pixels (σ, own noise)?
for v in ['rc_default', 'rc_raw_sub']:
    summary[v]['median_sigma_at_rc_ours_spikes'] = float(np.median(res[v]['d2'][o['y'], o['x']]))
json.dump(summary, open(f'{out}/spikes_summary.json', 'w'), indent=1)
print(json.dumps(summary, indent=1))

# ---- 1: stamps of the 24 brightest rc_ours spikes ----
k = np.argsort(o['s'])[::-1][:24]
r = 12   # 1.3" stamps
cols = V + ['ours_011']
nrow = 6; per = 4                     # 6 rows × 4 spikes, each spike = 4 panels
fig, ax = plt.subplots(nrow, per * len(cols), figsize=(17, 6.6), gridspec_kw=dict(wspace=0.03, hspace=0.25))
for i, j in enumerate(k):
    xi, yi = o['x'][j], o['y'][j]
    sky_c = wcs['rc_ours'].pixel_to_world(xi, yi)
    cx, cy = [float(t) for t in cw.world_to_pixel(sky_c)]
    for c, v in enumerate(cols):
        a_ = ax[i // per, (i % per) * len(cols) + c]
        if v == 'ours_011':
            rr = r // 2; X, Y = int(round(cx)), int(round(cy))
            st = crop[Y - rr:Y + rr + 1, X - rr:X + rr + 1]; sky, nz = np.nanmedian(crop), 0.00073
        else:
            st = img[v][yi - r:yi + r + 1, xi - r:xi + r + 1]; sky, nz = res[v]['sky'], res[v]['noise']
        if v == 'ours_011':
            st = np.rot90(st, 2)   # crop grid is rotated 180° w.r.t. the skycell (orientation 3.13 rad)
        med = np.nanmedian(st); mad = 1.4826 * np.nanmedian(np.abs(st - med)) + 1e-12
        a_.imshow(np.arcsinh((st - med) / mad), origin='lower', cmap='gray',
                  vmin=-2, vmax=np.arcsinh(30), interpolation='nearest')
        if v != 'ours_011':
            a_.plot(r, r, 'o', mfc='none', mec='r', ms=9, mew=0.6)
        else:
            a_.plot(rr - (cx - X), rr - (cy - Y), 'o', mfc='none', mec='r', ms=9, mew=0.6)
        a_.set_xticks([]); a_.set_yticks([])
        if c == 0:
            a_.set_title(f'{o["s"][j]:.0f}σ  ({xi},{yi})', fontsize=7, loc='left')
for c, v in enumerate(cols):
    ax[0, c].set_xlabel(TIT[v].split('\n')[0], fontsize=6); ax[0, c].xaxis.set_label_position('top')
    ax[0, c].xaxis.labelpad = 14
fig.suptitle('PID 1084 F158 skycell: 24 brightest isolated spikes in rc_ours. Each group, left→right: '
             'romancal defaults | romancal sky-subtract | ours→romancal | our 0.11″ mosaic.  1.3″ stamps, asinh in local σ; crop rotated 180°', fontsize=9)
fig.savefig(f'{out}/spike_stamps.png', dpi=120, bbox_inches='tight')

# ---- 2: map + weight + histograms ----
fig, ax = plt.subplots(1, 3, figsize=(15, 4.8), constrained_layout=True)
w = wt['rc_ours'][::8, ::8]
im = ax[0].imshow(w, origin='lower', cmap='viridis', extent=(0, 5000, 0, 5000))
ax[0].plot(o['x'], o['y'], '.', ms=2, color='r')
fig.colorbar(im, ax=ax[0], label='drizzle weight (rc_ours)')
ax[0].set_title(f'rc_ours spikes (red, N={len(o["x"])}) on the weight map')
for v, col in zip(V, ['0.5', 'C0', 'C3']):
    ww = wt[v][wt[v] > 0][::97]; ref = np.median(ww)
    ax[1].hist(ww / ref, bins=np.linspace(0, 2.5, 60), histtype='step', color=col, density=True, ls=':')
    if len(res[v]['x']):
        ax[1].hist(wt[v][res[v]['y'], res[v]['x']] / ref, bins=np.linspace(0, 2.5, 60), histtype='step',
                   color=col, density=True, lw=1.5, label=f'{v} ({len(res[v]["x"])})')
    ax[2].hist(res[v]['s'], bins=np.geomspace(8, 2000, 40), histtype='step', color=col, lw=1.5, label=v)
ax[1].set_xlabel('weight / median weight'); ax[1].set_ylabel('density')
ax[1].set_title('weight at spikes (solid) vs all pixels (dotted)'); ax[1].legend(fontsize=7)
ax[2].set_xscale('log'); ax[2].set_yscale('log'); ax[2].set_xlabel('spike height (σ above 5×5 median)')
ax[2].set_ylabel('N'); ax[2].legend(fontsize=7); ax[2].set_title('spike heights')
fig.savefig(f'{out}/spike_map_hist.png', dpi=120)
print('done', out)
