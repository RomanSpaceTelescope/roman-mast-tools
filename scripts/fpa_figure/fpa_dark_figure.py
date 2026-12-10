"""18-SCA WFI focal-plane image of one exposure, no labels, paper-ready.

Usage: python scripts/fpa_figure/fpa_dark_figure.py L2_DIR OUT_STEM [--lo 0.2 --hi 5 --bin 4 --width-pt 242.28]
Layout = roman_color._focal_plane_canvas (WFI09 on the right, +Y up).
"""
import argparse, glob, re
import numpy as np, asdf
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from roman_color import _focal_plane_canvas
from roman_phot import _WFI_SCA_LAYOUT

ap = argparse.ArgumentParser()
ap.add_argument('l2_dir'); ap.add_argument('out_stem')
ap.add_argument('--lo', type=float, default=0.2); ap.add_argument('--hi', type=float, default=4.5)
ap.add_argument('--bin', type=int, default=4)
ap.add_argument('--width-pt', type=float, default=242.28)
ap.add_argument('--labels', action='store_true', help='WFInn above top two rows, below bottom row')
ap.add_argument('--colorbar', action='store_true', help='vertical DN/s colorbar on the right')
ap.add_argument('--color-json', default=None, help='Pixel Clarity colour JSON (single gray channel): lo/hi/curve/lut override --lo/--hi')
ap.add_argument('--binstat', choices=('median', 'mean'), default='median')
ap.add_argument('--ticks', default=None, help='comma list of colorbar ticks (DN/s)')
ap.add_argument('--fontsize', type=float, default=4.5)
ap.add_argument('--radec', action='store_true', help='RA/Dec axes, scale bar, compass (roman_fpa_figure standard)')
ap.add_argument('--no-grid', action='store_true'); ap.add_argument('--scale-arcmin', type=float, default=5)
ap.add_argument('--ra-step', type=float, default=10); ap.add_argument('--dec-step', type=float, default=10)
a = ap.parse_args()
cj = None
if a.color_json:
    import json
    cj = json.load(open(a.color_json))['channels'][0]
    assert cj.get('contrast', 1) == 1 or 'curve' in cj
    a.lo, a.hi = float(cj['lo']), float(cj['hi'])
    gains = {int(i['detector'][3:]): (i.get('gain', 1), i.get('offset', 0)) for i in cj['inputs']}

b = a.bin
g = _focal_plane_canvas(b, pad_mm=1.0)
canvas = np.full((g.height, g.width), np.nan, np.float32)
PIX, SKY = [], []
for f in sorted(glob.glob(f'{a.l2_dir}/*_wfi??_*_cal.asdf')):
    sca = int(re.search(r'_wfi(\d\d)_', f).group(1))
    with asdf.open(f, lazy_load=False, memmap=False) as af:
        d = np.asarray(af['roman']['data'], dtype=np.float32)
        gw = af['roman']['meta']['wcs'] if a.radec else None
    n = d.shape[0]
    pad = (4096 - n) // 2                      # trimmed 4088 -> centre in 4096 footprint
    m = (n // b) * b
    if cj:
        gn, of = gains.get(sca, (1, 0)); d = gn * d + of
    red = np.nanmedian if a.binstat == 'median' else np.nanmean   # median: hot pixels don't bloom
    t = red(d[:m, :m].reshape(m // b, b, m // b, b), axis=(1, 3))
    t = np.flipud(t)                           # same orientation as roman-color
    cx, cy, _ = _WFI_SCA_LAYOUT[sca]
    c0, r0 = g.px(cx + g.half, cy + g.half)
    c0 += pad // b; r0 += pad // b
    canvas[r0:r0 + t.shape[0], c0:c0 + t.shape[1]] = t
    if gw is not None:     # sample detector -> sky, and detector -> canvas (origin lower)
        xx, yy = np.meshgrid(np.linspace(50, n - 50, 7), np.linspace(50, n - 50, 7))
        ra, de = gw(xx.ravel(), yy.ravel())
        col = c0 + (xx.ravel() + 0.5) / b - 0.5
        row_up = r0 + t.shape[0] - (yy.ravel() + 0.5) / b - 0.5
        PIX.append(np.c_[col, g.height - 1 - row_up]); SKY.append(np.c_[ra, de])
    print(sca, np.nanpercentile(t, [5, 50, 95]))

import roman_fpa_figure as rff
H, W = g.height, g.width
canvas = np.flipud(canvas)                     # display with origin='lower' (WCSAxes)
wcs = None
if a.radec:
    wcs, rms = rff.fit_canvas_wcs(np.vstack(PIX), np.vstack(SKY))
    print(f'canvas TAN WCS fit: rms {rms:.2f} arcsec over {sum(len(p) for p in PIX)} points')
mg0 = (W / (a.width_pt - (sum(rff.margins_pt(a.fontsize)[:2]) if a.radec else 0)))
m = (a.fontsize * 1.6 * mg0) if a.labels else 0   # label margin, canvas px
fig, ax, mpp = rff.fpa_axes(wcs, W, H, width_pt=a.width_pt, fontsize=a.fontsize,
                            label_margin_px=m, radec=a.radec)
cmap = plt.get_cmap('gray').copy(); cmap.set_bad('white')
norm = LogNorm(a.lo, a.hi)
if cj:   # Pixel Clarity pipeline: x = clip((v-lo)/(hi-lo)), y = interp(x, curve), colour = lut[round(255 y)]
    from matplotlib.colors import FuncNorm, ListedColormap
    curve = np.asarray(cj['curve']); xs = np.linspace(0, 1, len(curve))
    lo, hi = a.lo, a.hi
    fwd = lambda v: np.interp(np.clip((np.asarray(v) - lo) / (hi - lo), 0, 1), xs, curve)
    inv = lambda y: lo + (hi - lo) * np.interp(np.asarray(y), curve, xs)
    norm = FuncNorm((fwd, inv), vmin=lo, vmax=hi)
    lut = np.array([[int(h[i:i + 2], 16) / 255 for i in (1, 3, 5)] for h in json.load(open(a.color_json))['colormap']['lut']])
    cmap = ListedColormap(lut); cmap.set_bad('white')
im = ax.imshow(np.clip(canvas, a.lo, a.hi), cmap=cmap, norm=norm,
          origin='lower', interpolation='nearest')
hpx = 2 * g.half / g.mm_per_px
def cen(sca):                                  # SCA centre in display px (origin lower)
    cx, cy, _ = _WFI_SCA_LAYOUT[sca]; x, y = g.px(cx, cy); return x, H - 1 - y
if a.labels:
    rff.add_sca_labels(ax, {s_: (*cen(s_), hpx) for s_ in _WFI_SCA_LAYOUT}, fontsize=a.fontsize, px_per_pt=mpp)
if a.radec:
    rff.style_radec(ax, fontsize=a.fontsize, ra_step_arcmin=a.ra_step, dec_step_arcmin=a.dec_step, grid=not a.no_grid)
    x18, y18 = cen(18); x9, y9 = cen(9)
    ysb = y18 - hpx / 2 - 4.5 * a.fontsize * mpp
    rff.add_scale_bar(ax, wcs, (x18 - hpx / 2, ysb), arcmin=a.scale_arcmin, fontsize=a.fontsize, px_per_pt=mpp)
    rff.add_compass(ax, wcs, (x9, y9 - hpx / 2 - 5.5 * a.fontsize * mpp), length_px=0.05 * H, fontsize=a.fontsize)
if a.colorbar:
    # horizontal bar in the top gap between WFI16 and WFI07, above WFI13..WFI04
    from matplotlib.ticker import FixedLocator, FixedFormatter
    fs = a.fontsize * mpp
    xl, _ = g.px(_WFI_SCA_LAYOUT[13][0], 0); xr, _ = g.px(_WFI_SCA_LAYOUT[4][0], 0)
    _, y13 = g.px(0, _WFI_SCA_LAYOUT[13][1] + g.half); y13 = H - 1 - y13
    hb = 0.7 * a.fontsize * mpp
    yb = y13 + 2.4 * fs                       # bar bottom, clear of the WFI13/04 labels
    cax = ax.inset_axes([xl, yb, xr - xl, hb], transform=ax.transData)
    cb = fig.colorbar(im, cax=cax, orientation='horizontal', extend='both', extendfrac=0.03)
    t = [float(v) for v in a.ticks.split(',')] if a.ticks else [v for v in (0.15, 0.2, 0.3, 0.5, 0.7, 1.0) if a.lo <= v <= a.hi]
    cax.xaxis.set_ticks_position('top'); cax.xaxis.set_label_position('top')
    cax.xaxis.set_major_locator(FixedLocator(t))
    cax.xaxis.set_major_formatter(FixedFormatter([f'{v:g}' for v in t]))
    cax.xaxis.set_minor_locator(FixedLocator([]))
    cax.tick_params(labelsize=a.fontsize, length=1.5, width=0.4, pad=1)
    cb.outline.set_linewidth(0.4)
    ax.text(xl - 0.04 * (xr - xl), yb + hb / 2, 'DN/s', ha='right', va='center', fontsize=a.fontsize)
for ext in ('pdf', 'png'):
    fig.savefig(f'{a.out_stem}.{ext}', dpi=600)
print('wrote', a.out_stem)
