"""Map of exposure count (NEXP, 24x binned) over the F158_figure crop, with the deepest point."""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits; from astropy.wcs import WCS
from reproject import reproject_interp; from reproject.mosaicking import find_optimal_celestial_wcs
plt.rcParams.update({'font.family': 'serif'})
P = 's3-nexus/01084/mosaics_selfcal/filter_F158_n185/'; b = 24
n = np.load(P + 'F158_nexp_bin24.npy')
hdr = fits.Header.fromstring(str(np.load(P + 'F158_figure_bin24.npz')['header']))
w = WCS(hdr).slice((slice(None, None, b), slice(None, None, b)))
wn, shp = find_optimal_celestial_wcs([(n, w)], projection='TAN')
img, _ = reproject_interp((n, w), wn, shape_out=shp, order='nearest-neighbor')
xs, ys = wn.wcs_world2pix([15*17.494, 15*17.738]*2, [72.815]*2 + [73.485]*2, 0)
x0, x1, y0, y1 = int(xs.min()), int(xs.max()), int(ys.min()), int(ys.max())
img, wn = img[y0:y1, x0:x1], wn[y0:y1, x0:x1]
fig = plt.figure(figsize=(9, 6)); ax = fig.add_subplot(projection=wn)
im = ax.imshow(img, origin='lower', cmap='viridis', vmin=0)
ax.contour(img, levels=[0.9 * np.nanmax(img)], colors='w', linewidths=1)
j, i = np.unravel_index(np.nanargmax(img), img.shape)
ax.plot(i, j, 'r+', ms=14, mew=2)
ax.coords[0].set_major_formatter('hh:mm'); ax.coords[1].set_major_formatter('dd:mm')
ax.set_xlabel('Right Ascension (ICRS)'); ax.set_ylabel('Declination (ICRS)')
fig.colorbar(im, ax=ax, pad=0.01, fraction=0.03).set_label('exposures (NEXP)')
ax.set_title('1084 F158: exposure count; white = 90 % of max, + = deepest')
fig.savefig(P + 'F158_nexp_map.png', dpi=200, bbox_inches='tight'); print('ok')
