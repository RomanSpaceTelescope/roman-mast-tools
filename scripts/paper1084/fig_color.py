"""Paper Fig. 2: colour composite of the 1084 1-deg2 box from the five-filter... four-channel Pixel Clarity JSON.
usage: python fig_color.py MOSDIR COLOR_JSON OUT_STEM [--bin 16]"""
import sys, json, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.wcs import WCS
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif'})
mos, cj_path, out = sys.argv[1:4]; B = int(sys.argv[5]) if len(sys.argv) > 5 else 16
cj = json.load(open(cj_path)); rgb = None; valid = None
for ch in cj['channels']:
    f = ch['filter']; lab = [l for l in __import__('os').listdir(mos) if l.startswith(f'filter_{f}_n') and '.' not in l][0]
    with fits.open(f'{mos}/{lab}/{lab}_bin1.fits', memmap=True) as h:
        hdr = h[0].header; dat = h[0].data; ny, nx = dat.shape; ny //= B; nx //= B
        d = np.empty((ny, nx), np.float32)
        for r in range(0, ny, 64):                 # block-mean in strips (memmap)
            s = np.asarray(dat[r*B:min(r+64, ny)*B, :nx*B], np.float32)
            d[r:r+64] = np.nanmean(s.reshape(-1, B, nx, B), axis=(1, 3)) if np.isfinite(s).any() else np.nan
    if rgb is None:
        rgb = np.zeros((ny, nx, 3), np.float32); valid = np.ones((ny, nx), bool); wcs = WCS(hdr)[::B, ::B]
    valid &= np.isfinite(d)
    x = np.clip((np.nan_to_num(d) - ch['lo']) / (ch['hi'] - ch['lo']), 0, 1)
    y = np.interp(x, np.linspace(0, 1, len(ch['curve'])), ch['curve']).astype(np.float32)
    for c in range(3): rgb[..., c] += ch['mix'][c] * y
    print(f, np.nanpercentile(d, [5, 50, 95]), flush=True)
rgb = np.floor(255 * np.clip(rgb, 0, 1) + .5) / 255
lk = cj['look']; Y = .2126*rgb[..., 0] + .7152*rgb[..., 1] + .0722*rgb[..., 2]
t = np.clip((Y - lk['floor']) / .15, 0, 1); s = 1 + (lk['saturation'] - 1) * t*t*(3 - 2*t)
dl = s[..., None] * (rgb - Y[..., None])
with np.errstate(divide='ignore', invalid='ignore'):
    k = np.minimum(1, np.minimum(np.where(dl > 0, (1-Y[..., None])/dl, np.inf), np.where(dl < 0, -Y[..., None]/dl, np.inf)).min(-1))
img = (255*np.clip(Y[..., None] + k[..., None]*dl, 0, 1) + .5).astype(np.uint8)
img[~valid] = 0
fig = plt.figure(figsize=(7, 7.2)); ax = fig.add_subplot(projection=wcs)
ax.imshow(img, origin='lower', interpolation='nearest'); ax.set_facecolor('k')
ax.coords[0].set_axislabel('RA'); ax.coords[1].set_axislabel('Dec'); ax.coords.grid(color='w', alpha=.2, ls=':')
# 5 arcmin bar and filter legend
pix = abs(wcs.wcs.cdelt[0] if wcs.wcs.cdelt[0] else 1) ; sc = np.sqrt(abs(np.linalg.det(wcs.pixel_scale_matrix)))*3600
L = 300/sc; ax.plot([img.shape[1]*.05, img.shape[1]*.05+L], [img.shape[0]*.04]*2, 'w', lw=2)
ax.text(img.shape[1]*.05+L/2, img.shape[0]*.055, "5'", color='w', ha='center')
for i, ch in enumerate(cj['channels']):
    ax.text(.02, .97-.035*i, ch['filter'], transform=ax.transAxes, color={'red':'#ff6060','yellow':'#ffd040','cyan':'#40e0e0','blue':'#7090ff'}[ch['color']], weight='bold', va='top')
fig.savefig(out + '.png', dpi=200, bbox_inches='tight'); fig.savefig(out + '.pdf', dpi=200, bbox_inches='tight'); print('done', img.shape, sc)
