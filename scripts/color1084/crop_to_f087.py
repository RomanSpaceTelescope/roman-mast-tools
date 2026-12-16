"""Crop a Pixel Clarity bin-1 'view' export of the 1084 colour mosaic to the F087 footprint.
The view plane is the HiPS TAN plane (0.100649"/px). Pixels outside F087 coverage (exptime map > 0) become transparent.
usage: python crop_to_f087.py IN.png OUT.png CX CY   (CX, CY = 1-based plane pixel of the view centre at export)"""
import sys, numpy as np
from PIL import Image
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import binary_closing, map_coordinates
Image.MAX_IMAGE_PIXELS = None
inp, out, cx, cy = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
im = np.asarray(Image.open(inp).convert('RGBA')); H, W = im.shape[:2]; print('input', W, H)
# plane WCS (from get_view: TAN at the mosaic centre, HiPS order-12 pixel scale)
p = WCS(naxis=2); p.wcs.ctype = ['RA---TAN', 'DEC--TAN']; p.wcs.crval = [264.162177, 73.068431]
p.wcs.crpix = [(68648 + 1) / 2, (64021 + 1) / 2]; s = 2.79581e-05; p.wcs.cdelt = [-s, s]
x0 = cx - W / 2; y0 = cy - H / 2              # first guess: 1-based plane coords of the PNG's bottom-left pixel edge
# register with bright stars (plane x, y from Pixel Clarity find_stars, F184 detections, ~70 of them)
import json
from scipy.ndimage import uniform_filter
STARS = json.load(open(sys.argv[5]))
L = im[..., :3].sum(-1, dtype=np.uint16)
def find(sx, sy, ox, oy, R):
    """Intensity-weighted centroid (saturated cores are flat 255 plateaus, so no argmax) in a +-R box."""
    c0 = int(round(sx - x0 - 0.5 + ox)); r0 = int(round(H - (sy - y0 - 0.5) + oy))
    if not (R <= r0 < H - R and R <= c0 < W - R): return None
    cut = L[r0 - R:r0 + R + 1, c0 - R:c0 + R + 1].astype(float)
    bg = np.median(np.r_[cut[0], cut[-1], cut[:, 0], cut[:, -1]])   # box edge = local sky
    w = np.clip(cut - bg, 0, None) ** 2
    if w.sum() == 0: return None
    yy, xx = np.mgrid[-R:R + 1, -R:R + 1]
    return (w * xx).sum() / w.sum() + ox, (w * yy).sum() / w.sum() + oy
# offsets of most stars cluster at (-7, -3) px (scripts/color1084/debug_offsets.py): two passes of +-25 then +-12 px
pts = []
for sx, sy in STARS:
    r = find(sx, sy, -7, -3, 25)
    if r: r = find(sx, sy, round(r[0]), round(r[1]), 12)
    if r: pts.append((sx, sy, r[0], r[1]))
P = np.array(pts, float).reshape(-1, 4); print('matched', len(P), 'of', len(STARS))
# robust linear fit per axis: d = a + b*coord, 3 clipping passes
ok = np.ones(len(P), bool)
for _ in range(4):
    ax_ = np.polyfit(P[ok, 0], P[ok, 2], 1); ay_ = np.polyfit(P[ok, 1], P[ok, 3], 1)
    rx = P[:, 2] - np.polyval(ax_, P[:, 0]); ry = P[:, 3] - np.polyval(ay_, P[:, 1])
    ok = (np.abs(rx) < max(3, 2.5 * np.std(rx[ok]))) & (np.abs(ry) < max(3, 2.5 * np.std(ry[ok])))
print('stars', len(P), 'kept', ok.sum(), 'fit dcol = %.3f + %.6f x, drow = %.3f + %.6f y' % (ax_[1], ax_[0], ay_[1], ay_[0]),
      'rms %.2f %.2f px' % (rx[ok].std(), ry[ok].std()))
def plane_to_png(x, y):   # 0-based png col, row (floats)
    c = x - x0 - 0.5; r = H - (y - y0 - 0.5)
    return c + np.polyval(ax_, x), r + np.polyval(ay_, y)
f = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/mosaics_full_satjump_20261212/exptime_maps/exptime_filter_F087_n12_bin8.fits'
e = fits.getdata(f) > 0; e = binary_closing(e, iterations=2); we = WCS(fits.getheader(f))
# F087 mask at 1/8 of the PNG resolution, then nearest-upsample. Invert plane_to_png by fixed-point iteration.
B = 8; jj, ii = np.mgrid[0:H:B, 0:W:B].astype(float); jj += B / 2; ii += B / 2
x = ii + x0 + 0.5; y = (H - jj) + y0 + 0.5
for _ in range(3):
    c, r = plane_to_png(x, y); x -= c - ii; y += r - jj
ra, de = p.pixel_to_world_values(x - 1, y - 1)
ex, ey = we.world_to_pixel_values(ra, de)
m = map_coordinates(e.astype(np.uint8), [ey, ex], order=0, cval=0).astype(bool)
M = np.repeat(np.repeat(m, B, 0), B, 1)[:H, :W]
r, c = np.nonzero(m); r0, r1, c0, c1 = r.min()*B, min((r.max()+1)*B, H), c.min()*B, min((c.max()+1)*B, W)
o = im[r0:r1, c0:c1].copy(); o[..., 3] = np.where(M[r0:r1, c0:c1], o[..., 3], 0)
o[~M[r0:r1, c0:c1], :3] = 0
Image.fromarray(o, 'RGBA').save(out, optimize=False, compress_level=6)
print('wrote', out, o.shape[1], 'x', o.shape[0], 'F087 fraction %.3f' % M[r0:r1, c0:c1].mean())
