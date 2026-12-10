"""Publication 3-colour figure of the 1054 GC mosaic (F213/F146/F087 = R/G/B).

Colour = Pixel Clarity JSON pipeline (lo/hi -> curve -> mix -> 8-bit -> 'look' saturation).
Usage: python scripts/gc1054_rgb/gc_rgb_figure.py MOSAIC_DIR COLOR_JSON OUT_STEM [--width-pt 504]
"""
import argparse, json
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.wcs import WCS

ap = argparse.ArgumentParser()
ap.add_argument('mosdir'); ap.add_argument('color_json'); ap.add_argument('out_stem')
ap.add_argument('--width-pt', type=float, default=504)
ap.add_argument('--fontsize', type=float, default=6.5)
ap.add_argument('--bg', default='white', help='figure + gap colour')
ap.add_argument('--scale-arcmin', type=float, default=5)
ap.add_argument('--dpi', type=int, default=600)
ap.add_argument('--no-grid', action='store_true', help='RA/Dec ticks on the frame only, no grid lines')
ap.add_argument('--ra-step', type=float, default=10, help='RA tick spacing (arcmin of RA, i.e. x4 s)')
ap.add_argument('--dec-step', type=float, default=10, help='Dec tick spacing (arcmin)')
a = ap.parse_args()

cj = json.load(open(a.color_json))
rgb = None; wcs = None; valid = None
for ch in cj['channels']:
    f = ch['filter']; lab = f'filter_{f}_n05'
    with fits.open(f'{a.mosdir}/{lab}/{lab}_bin4.fits') as h:
        d = h[0].data.astype(np.float32); hdr = h[0].header
    if wcs is None:
        wcs = WCS(hdr); rgb = np.zeros(d.shape + (3,), np.float32); valid = np.ones(d.shape, bool)
    inp = ch['inputs'][0]; d = inp.get('gain', 1) * d + inp.get('offset', 0)
    valid &= np.isfinite(d)
    x = np.clip((d - ch['lo']) / (ch['hi'] - ch['lo']), 0, 1)
    curve = np.asarray(ch['curve'], np.float32)
    y = np.interp(np.nan_to_num(x), np.linspace(0, 1, len(curve)), curve).astype(np.float32)
    if ch.get('invert'): y = 1 - y
    for c in range(3): rgb[..., c] += ch['mix'][c] * y
    print(f, ch['lo'], ch['hi'], np.nanpercentile(d, [5, 50, 95]))
rgb = np.floor(255 * np.clip(rgb, 0, 1) + 0.5) / 255
# --- 'look': luminance-dependent saturation boost (see JSON 'look.formula')
lk = cj['look']; s_max, fl = lk['saturation'], lk['floor']
Y = 0.2126 * rgb[..., 0] + 0.7152 * rgb[..., 1] + 0.0722 * rgb[..., 2]
t = np.clip((Y - fl) / 0.15, 0, 1); s = 1 + (s_max - 1) * t * t * (3 - 2 * t)
dlt = s[..., None] * (rgb - Y[..., None])
with np.errstate(divide='ignore', invalid='ignore'):
    kup = np.where(dlt > 0, (1 - Y[..., None]) / dlt, np.inf)
    kdn = np.where(dlt < 0, -Y[..., None] / dlt, np.inf)
k = np.minimum(1, np.minimum(kup, kdn).min(axis=-1))
rgb = np.floor(255 * np.clip(Y[..., None] + k[..., None] * dlt, 0, 1) + 0.5).astype(np.uint8)
rgba = np.dstack([rgb, np.where(valid, 255, 0).astype(np.uint8)])

# crop to data
rows = np.where(valid.any(1))[0]; cols = np.where(valid.any(0))[0]
pad = 60
r0, r1 = max(rows[0] - pad, 0), rows[-1] + pad; c0, c1 = max(cols[0] - pad, 0), cols[-1] + pad
rgba = rgba[r0:r1, c0:c1]; H, W = rgba.shape[:2]

# SCA centres from the footprint (full grid / 4)
fp = np.genfromtxt(f'{a.mosdir}/filter_F146_n05/mosaic_footprint.csv', delimiter=',', names=True)
cen = {}
for sca in range(1, 19):
    m = fp['sca'] == sca
    cen[sca] = (fp['x'][m].mean() / 4 - c0, fp['y'][m].mean() / 4 - r0,
                (fp['y'][m].max() - fp['y'][m].min()) / 4)
top_up = cen[1][1] > cen[3][1]     # with origin='lower', is WFI01 above WFI03?

import roman_fpa_figure as rff
fs = a.fontsize
wsub = wcs.deepcopy(); wsub.wcs.crpix = wsub.wcs.crpix - [c0, r0]   # WCS of the cropped image
mpp0 = W / (a.width_pt - sum(rff.margins_pt(fs)[:2]))
mg = 1.6 * fs * mpp0                         # WFI label margin top/bottom (px)
fig, ax, mpp = rff.fpa_axes(wsub, W, H, width_pt=a.width_pt, fontsize=fs, label_margin_px=mg, bg=a.bg)
ax.imshow(rgba, origin='lower', interpolation='none')
rff.style_radec(ax, fontsize=fs, bg=a.bg, ra_step_arcmin=a.ra_step, dec_step_arcmin=a.dec_step, grid=not a.no_grid)
rff.add_sca_labels(ax, cen, fontsize=fs, bg=a.bg, px_per_pt=mpp)
# filter legend: one line in the top gap between WFI13 and WFI04
xm = 0.5 * (cen[13][0] + cen[4][0]); ym = cen[13][1] + cen[13][2] / 2 + 3.2 * fs * mpp
items = [(ch['filter'], {'red': '#d62728', 'green': '#2ca02c', 'blue': '#1f5fd8'}[ch['color']]) for ch in cj['channels'][::-1]]
for i, (f, col) in enumerate(items):
    ax.text(xm + (i - 1) * 6 * fs * mpp, ym, f, color=col, fontsize=fs + 1, ha='center', va='center', weight='bold')
rff.add_scale_bar(ax, wsub, (cen[18][0] - cen[18][2] / 2, cen[18][1] - cen[18][2] / 2 - 4.5 * fs * mpp),
                  arcmin=a.scale_arcmin, fontsize=fs, bg=a.bg, px_per_pt=mpp)
rff.add_compass(ax, wsub, (cen[9][0], cen[9][1] - cen[9][2] / 2 - 5.5 * fs * mpp), length_px=0.05 * H, fontsize=fs, bg=a.bg)
pxs = rff.pixel_scale_arcsec(wsub)
fig.savefig(a.out_stem + '.png', dpi=a.dpi, facecolor=a.bg)
fig.savefig(a.out_stem + '.pdf', dpi=a.dpi, facecolor=a.bg)
print('wrote', a.out_stem, W, H, f'{pxs:.3f}"/px', 'top_up', top_up)
