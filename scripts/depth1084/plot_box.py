"""Bin-8 mosaic + smoothed exptime contours + the --near/--box cutout, optionally rotated.
Usage: python plot_box.py BIN8_FITS EXPTIME_FITS RA DEC W_ARCMIN H_ARCMIN OUTPNG [ROT_DEG ...]
ROT_DEG: counter-clockwise on the figure (grid pixel frame); several = several boxes."""
import sys, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from astropy.io import fits; from astropy.wcs import WCS
from astropy.visualization import AsinhStretch, ImageNormalize
from scipy.ndimage import gaussian_filter
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif'})
im_p, t_p, ra, dec, bw, bh, png = sys.argv[1], sys.argv[2], *map(float, sys.argv[3:7]), sys.argv[7]
rots = [float(a) for a in sys.argv[8:]] or [0.0]
img = fits.getdata(im_p); h = fits.getheader(im_p); w = WCS(h); B = h['BINFAC']
t = fits.getdata(t_p)[:img.shape[0], :img.shape[1]] / 3600
ts = gaussian_filter(np.nan_to_num(t), 40)
v = img[np.isfinite(img)]; lo, med, hi = np.percentile(v, [1, 50, 99.7])
fig = plt.figure(figsize=(12, 9.5)); ax = fig.add_subplot(projection=w)
ax.imshow(img, origin='lower', cmap='gray', norm=ImageNormalize(vmin=lo, vmax=hi, stretch=AsinhStretch(0.02)))
ax.set_facecolor('k')
lev = (4, 6, 8, 10, 12, 14, 16) if ts.max() >= 10 else tuple(range(1, 9))
cmap = matplotlib.colors.ListedColormap(plt.cm.turbo(np.linspace(0.12, 1, 256)))
cs = ax.contour(ts, levels=[l for l in lev if l < ts.max()], cmap=cmap, linewidths=0.8)
cb = fig.colorbar(cs, ax=ax, fraction=0.035, pad=0.02); cb.set_label(f"{h['FILTER']} integration time (35″ smoothed) [h]")
cx, cy = w.wcs_world2pix([[ra, dec]], 0)[0]
px = B * 0.11 / 60                    # arcmin per bin px
hw, hh = bw / 2 / px, bh / 2 / px
yy, xx = np.mgrid[0:t.shape[0], 0:t.shape[1]]
styles = ['--', ':', '-.', '-']
for k, rot in enumerate(rots):
    a = np.radians(rot)
    u = (xx - cx) * np.cos(a) + (yy - cy) * np.sin(a); v_ = -(xx - cx) * np.sin(a) + (yy - cy) * np.cos(a)
    inside = t[(abs(u) <= hw) & (abs(v_) <= hh)]
    corners = np.array([[-hw, -hh], [hw, -hh], [hw, hh], [-hw, hh], [-hw, -hh]])
    R = np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
    c = corners @ R.T + [cx, cy]
    n_box = 4 * hw * hh                       # full box area in bin px (part may lie off the map)
    full = np.concatenate([inside, np.zeros(max(int(round(n_box)) - inside.size, 0))])
    lab = (f"rot {rot:+g}°: {h['FILTER']} median {np.median(full):.1f} h, ≥4 h {np.mean(full >= 4):.0%}, "
           f"≥8 h {np.mean(full >= 8):.0%}, no data {np.mean(full <= 0):.0%} ({1 - inside.size / n_box:.0%} off the old grid)")
    ax.plot(c[:, 0], c[:, 1], color='w', lw=2, ls=styles[k % 4], label=lab); print(lab)
ax.plot(cx, cy, '+', color='w', ms=12)
leg = ax.legend(loc='lower left', fontsize=9, facecolor='k', labelcolor='w', framealpha=0.7)
ax.coords[0].set_axislabel('RA'); ax.coords[1].set_axislabel('Dec')
ax.set_title(f"PID 1084 {h['FILTER']} (bin {B}): {bw:g}×{bh:g}′ cutout at {ra} {dec}")
fig.savefig(png, dpi=140, bbox_inches='tight'); print(png)
