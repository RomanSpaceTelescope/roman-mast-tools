"""Find dark horizontal streaks in a crop mosaic: 4-px bins, minus a 64-px
running median (background), then a row profile per 512-px column segment.
Writes candidate rows/segments + zoom stamps."""
import sys, json
import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter, uniform_filter1d
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 9})

f, out = sys.argv[1:3]
a = fits.getdata(f).astype(np.float32)
b = 4
ny, nx = a.shape[0] // b, a.shape[1] // b
a4 = np.nanmedian(a[:ny*b, :nx*b].reshape(ny, b, nx, b), axis=(1, 3))
bg = median_filter(np.nan_to_num(a4, nan=np.nanmedian(a4)), size=17)
r = a4 - bg
sig = 1.4826 * np.nanmedian(np.abs(r))
# horizontal structure: median along x in 128-bin (512 px) segments, smoothed 1 bin in y
seg = 128
cand = []
for s0 in range(0, nx - seg + 1, seg // 2):
    prof = np.nanmedian(r[:, s0:s0 + seg], axis=1)
    ps = 1.4826 * np.nanmedian(np.abs(prof - np.nanmedian(prof)))
    for y in np.where(prof < -5 * ps)[0]:
        cand.append((int(y), s0, float(prof[y] / sig), float(prof[y])))
# group into streaks: same y (±2 bins)
cand.sort()
groups = []
for y, s0, z, v in cand:
    if groups and abs(groups[-1]['y'][-1] - y) <= 2:
        g = groups[-1]; g['y'].append(y); g['x'].append(s0); g['v'].append(v)
    else:
        groups.append(dict(y=[y], x=[s0], v=[v]))
res = []
for g in groups:
    xs = sorted(set(g['x']))
    if len(xs) < 2:
        continue
    res.append(dict(y_px=int(np.median(g['y']) * b), x_from=int(min(xs) * b), x_to=int((max(xs) + seg) * b),
                    depth_mjysr=float(np.min(g['v'])), depth_pct_sky=float(np.min(g['v']) / np.nanmedian(a4) * 100)))
print(json.dumps(res, indent=1))
json.dump(res, open(f'{out}/streaks.json', 'w'), indent=1)
fig, ax = plt.subplots(1, 1, figsize=(9, 9))
ax.imshow(r, origin='lower', cmap='gray', vmin=-3 * sig, vmax=3 * sig)
for k, s in enumerate(res):
    ax.plot([s['x_from'] / b, s['x_to'] / b], [s['y_px'] / b + 15] * 2, 'r-', lw=1)
    ax.text(s['x_from'] / b, s['y_px'] / b + 25, str(k), color='r')
ax.set_title('crop (strong mask) − 64 px median, 4-px bins; red = dark horizontal candidates')
fig.savefig(f'{out}/streaks_overview.png', dpi=110, bbox_inches='tight')
for k, s in enumerate(res[:6]):
    y = s['y_px']; x0, x1 = s['x_from'], min(s['x_to'], a.shape[1])
    st = a[max(y - 60, 0):y + 60, x0:x1]
    fig, ax = plt.subplots(2, 1, figsize=(12, 4), sharex=True)
    m = np.nanmedian(st); sd = 1.4826 * np.nanmedian(np.abs(st - m))
    ax[0].imshow(st, origin='lower', cmap='gray', vmin=m - 2 * sd, vmax=m + 4 * sd, aspect='auto',
                 extent=[x0, x1, max(y - 60, 0), y + 60])
    ax[1].plot(np.arange(max(y - 60, 0), max(y - 60, 0) + st.shape[0]), np.nanmedian(st, axis=1))
    ax[1].set_xlabel('mosaic y (px)') ; ax[1].set_ylabel('row median (MJy/sr)')
    fig.savefig(f'{out}/streak_{k}.png', dpi=100, bbox_inches='tight'); plt.close(fig)
