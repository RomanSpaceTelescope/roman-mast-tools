"""5-filter colour render of the 1084 clean pilot box, identical recipe for the old (--no-clean) and the cleaned mosaics,
with and without an unsharp mask (USM) on the display luminance.
usage: python render_clean_usm.py OUTDIR"""
import sys, os, numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter
from PIL import Image
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, os.getcwd()); import roman_pixclarity as pc
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif'})
R = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/'; NEW = R + 'mosaics_clean_pilot_20261214/'; OLD = R + 'mosaics_full_satjump_20261212/'
out = sys.argv[1]; os.makedirs(out, exist_ok=True)
# Filters with the Pixel Clarity view's limits and hues (get_view of view 21194.2)
F = [('F184', 'filter_F184_n108', 0, 0.136283, 5.99616), ('F158', 'filter_F158_n213', 60, 0.115207, 5.91649),
     ('F129', 'filter_F129_n48', 120, 0.114016, 5.22999), ('F106', 'filter_F106_n24', 180, 0.122111, 3.50422),
     ('F087', 'filter_F087_n12', 240, 0.106486, 2.43535)]
DX, DY = 32090 - 2029, 45006 + 1463          # pilot pixel (0-based) + (DX, DY) = full-mosaic pixel (same grid)
def load(which):
    d = {}
    for f, lab, *_ in F:
        if which == 'new':
            d[f] = fits.getdata(f'{NEW}{lab}/{lab}_bin1.fits').astype(np.float32)
        else:
            with fits.open(f'{OLD}{lab}/{lab}_bin1.fits', memmap=True) as h:
                d[f] = np.array(h[0].data[DY:DY + 1366, DX:DX + 1911], np.float32)
    return d
def hue_rgb(h):   # pure hue on the colour wheel, unit max
    k = (np.array([5, 3, 1]) + h / 60.0) % 6
    return 1 - np.clip(np.minimum(k, 4 - k), 0, 1)
A = 0.006   # asinh softening: y = asinh(x/A)/asinh(1/A) (strong stretch, close to the Auto-enhanced view)
def render(d, usm=None):
    rgb = 0; w = 0
    for f, lab, hue, lo, hi in F:
        x = np.clip((d[f] - lo) / (hi - lo), 0, None)
        y = np.arcsinh(x / A) / np.arcsinh(1 / A)
        c = hue_rgb(hue); rgb = rgb + y[..., None] * c; w = w + c
    rgb = rgb / w                                  # equal-weight white for equal channels
    ok = np.all([np.isfinite(d[f]) for f, *_ in F], 0)
    rgb = np.nan_to_num(rgb)
    if usm:                                        # USM on luminance, colour ratios kept
        sig, amt = usm[:2]; prot = usm[2] if len(usm) > 2 else None
        Y = rgb @ np.array(pc.LUMA)
        # protect: blur a copy clipped at `prot` so bright cores don't raise the base (no dark moats / white discs)
        Yb = gaussian_filter(np.minimum(Y, prot) if prot else Y, sig)
        if prot: Yb = np.where(Y > prot, Y, Yb)
        Y2 = np.clip(Y + amt * (Y - Yb), 0, None)
        rgb = rgb * (Y2 / np.maximum(Y, 1e-6))[..., None]
    o = np.clip(rgb, 0, 1) * 255
    o = pc.apply_look(np.floor(o + .5), 2.5, 0.02)  # saturation 2.5 as in the view
    o[~ok] = 0
    return np.flipud(o.astype(np.uint8))          # FITS y up -> image row 0 at top
imgs = {}
for which in ('old', 'new'):
    d = load(which)
    for name, usm in [('', None), ('_usm25', (25, 1.0)), ('_usm15', (15, 1.0)), ('_usm10p', (10, 1.0, 0.5)), ('_usm3', (3, 0.7))]:
        k = which + name; imgs[k] = render(d, usm)
        Image.fromarray(imgs[k]).save(f'{out}/pilot_{k}.png'); print('wrote', k)
# money plot: 2x3 of a zoomed region round the brightest stars, plus full frames
fig, ax = plt.subplots(2, 3, figsize=(15, 7.4))
for i, which in enumerate(('old', 'new')):
    for j, (name, t) in enumerate([('', 'no USM'), ('_usm25', 'USM σ=25 px, ×1.0'), ('_usm3', 'USM σ=3 px, ×0.7')]):
        ax[i, j].imshow(imgs[which + name]); ax[i, j].set_axis_off()
        ax[i, j].set_title(f"{'no clean (current mosaics)' if which == 'old' else 'roman-mosaic --clean'}, {t}", fontsize=10)
fig.tight_layout(); fig.savefig(f'{out}/pilot_compare.png', dpi=110)

# zooms on the stars --clean changed most (scripts/color1084/clean_diff.py, F158 blobs; FITS x, y 0-based)
Z = [(464, 659, 'brightest star (peak 2951 → 2617 MJy/sr)'), (154, 109, 'star 2'), (877, 147, 'star 3')]
H = 1366; h = 70
cols = [('new', '--clean, no USM'), ('new_usm25', 'USM σ 25'), ('new_usm15', 'USM σ 15'), ('new_usm10p', 'USM σ 10, cores protected'), ('new_usm3', 'USM σ 3 ×0.7')]
fig, ax = plt.subplots(len(Z), len(cols), figsize=(3.1 * len(cols), 3.25 * len(Z)))
for i, (x, y, t) in enumerate(Z):
    r = H - 1 - y
    for j, (k, tt) in enumerate(cols):
        ax[i, j].imshow(imgs[k][max(r - h, 0):r + h, max(x - h, 0):x + h], interpolation='nearest'); ax[i, j].set_xticks([]); ax[i, j].set_yticks([])
        if i == 0: ax[i, j].set_title(tt, fontsize=11)
    ax[i, 0].set_ylabel(t, fontsize=9)
fig.suptitle('PID 1084, 5-filter colour (F087–F184), 140×140 px = 15.4″ boxes, same stretch in every panel', fontsize=11)
fig.tight_layout(); fig.savefig(f'{out}/pilot_zoom_usm.png', dpi=110); print('wrote zoom')

# galaxy-field zoom (no bright star), 400x300 px, all USM versions
fig, ax = plt.subplots(1, len(cols), figsize=(4.2 * len(cols), 3.6))
for j, (k, tt) in enumerate(cols):
    ax[j].imshow(imgs[k][380:680, 1000:1400], interpolation='nearest'); ax[j].set_axis_off(); ax[j].set_title(tt, fontsize=11)
fig.tight_layout(); fig.savefig(f'{out}/pilot_zoom_galaxies.png', dpi=110); print('wrote galaxies')
