"""Convert a colour HiPS (png/jpg tiles, e.g. a GigaViewer export) into a roman-zoom page.

Step 1 (render): every pixel of a roman-mosaic grid (--grid MOSAIC) gets the colour of the HiPS cell it falls in
  (deepest order, nearest cell). Result = <out>/<name>_rgb.npy, a top-down (ny, nx, 3) uint8 memmap.
Step 2 (export): roman_zoom.export with a small source object that gives the grid WCS (RA/Dec readout, Aladin
  layer) and the mosaic's SCA outlines.

Tile pixel <-> HEALPix (roman_hips.py docstring): image row r, column c of tile N (order k, width 2^n) is the
nested cell N*4^n + m of order k+n, with m's even bits = r and odd bits = c.

usage: hips_to_zoom.py HIPS_DIR --grid MOSAIC_DIR --name NAME --out DIR [--dest DIR] [--workers N]
"""
import sys, os, argparse, json, numpy as np
from functools import lru_cache
sys.path.insert(0, '/home/mrizzo/roman-mast-tools')
import roman_zoom as rz
import roman_hips as rh
from roman_mosaic import MosaicProducts
from astropy_healpix import HEALPix
from PIL import Image


def _compact(v):
    """Inverse of roman_hips._spread_bits: even bits of v packed together."""
    out = np.zeros_like(v)
    for k in range(31):
        out |= ((v >> (2 * k)) & 1) << k
    return out


def render(hips, mp, out_npy, band=256):
    props = rh.read_properties(hips)
    order, width = int(props['hips_order']), int(props.get('hips_tile_width', 512))
    ext = props.get('hips_tile_format', 'png').split()[0]
    n = int(round(np.log2(width)))
    hp = HEALPix(nside=1 << (order + n), order='nested')
    g = mp.grid; nx, ny = g.nx, g.ny
    img = np.lib.format.open_memmap(out_npy, 'w+', np.uint8, (ny, nx, 3))

    @lru_cache(maxsize=4096)
    def tile(npix):
        p = rh.tile_path(hips, order, int(npix), ext)
        if not os.path.exists(p):
            return None
        return np.asarray(Image.open(p).convert('RGB'))

    xs = np.arange(nx)
    for r0 in range(0, ny, band):
        r1 = min(ny, r0 + band)
        ygrid = ny - 1 - np.arange(r0, r1)                       # image row 0 = top = grid row ny-1
        X, Y = np.meshgrid(xs, ygrid)
        ra, dec = g.wcs.pixel_to_world_values(X.ravel(), Y.ravel())
        ok = np.isfinite(ra)
        idx = np.full(ra.shape, -1, np.int64)
        idx[ok] = hp.lonlat_to_healpix(_deg(ra[ok]), _deg(dec[ok]))
        out = np.zeros((ra.size, 3), np.uint8)
        tnum = idx >> (2 * n); m = idx & ((1 << (2 * n)) - 1)
        rr, cc = _compact(m), _compact(m >> 1)
        for t in np.unique(tnum[ok]):
            a = tile(t)
            if a is None:
                continue
            sel = ok & (tnum == t)
            out[sel] = a[rr[sel], cc[sel]]
        img[r0:r1] = out.reshape(r1 - r0, nx, 3)
        print(f'  rows {r1}/{ny}  tiles cached {tile.cache_info().currsize}', flush=True)
    img.flush()
    return props


def _deg(v):
    import astropy.units as u
    return np.asarray(v) * u.deg


class HipsRGBSource:
    bands = 3

    def __init__(self, npy, mp, name, out_dir, title):
        self.img = np.load(npy, mmap_mode='r'); self.mp = mp
        self.height, self.width = self.img.shape[:2]
        self.wcs = mp.grid.wcs; self.name = name; self.out_dir = out_dir; self.title = title

    def read(self, r0, r1):
        out = np.array(self.img[r0:r1])
        out[np.all(out == 0, -1)] = rz.BG                         # blank = roman-zoom background
        return out

    def colorbar(self): return None
    def to_grid(self): return 0, self.height

    def outlines(self):
        x0, y1 = self.to_grid()
        return {sca: ([x - x0 + 0.5 for x in xs], [y1 - 0.5 - y for y in ys])
                for sca, (xs, ys) in sorted(self.mp.footprint.items())}


ap = argparse.ArgumentParser()
ap.add_argument('hips'); ap.add_argument('--grid', required=True); ap.add_argument('--name', required=True)
ap.add_argument('--out', required=True); ap.add_argument('--dest', default=None)
ap.add_argument('--workers', type=int, default=8); ap.add_argument('--quality', type=int, default=90)
ap.add_argument('--overlay-px', type=int, default=4096)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
mp = MosaicProducts(a.grid)
npy = os.path.join(a.out, f'{a.name}_rgb.npy')
props = rh.read_properties(a.hips) if os.path.exists(npy) else render(a.hips, mp, npy)
src = HipsRGBSource(npy, mp, a.name, a.out,
                    f"{props.get('obs_title', a.name)}  |  from HiPS {os.path.basename(a.hips.rstrip('/'))} "
                    f"(order {props['hips_order']}, {props.get('hips_builder', '')})\n"
                    f"resampled to the {os.path.basename(a.grid.rstrip('/'))} grid, "
                    f"{mp.grid.nx}x{mp.grid.ny} px at 0.11\"/px; display colours, not calibrated data")
out = rz.export(src, formats=('html',), quality=a.quality, workers=a.workers, tool='scripts/hips2zoom/hips_to_zoom.py',
                work_dir=rz.default_work_dir(), dest=a.dest or a.out, overlay_px=a.overlay_px)
print(out)
