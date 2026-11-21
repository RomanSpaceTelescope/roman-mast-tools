"""HiPS export of roman-mosaic folders, for `roman-hips`.

HiPS (Hierarchical Progressive Survey, IVOA HiPS 1.0) is the tiled sky
format of Aladin (Desktop and Lite), and what Pixel Clarity is to read for
very large mosaics. Where roman-zoom cuts the picture as it is (the
mosaic's own pixel grid), a HiPS resamples it onto HEALPix: the sky is cut
into nested HEALPix cells, each order 4x finer than the last, and each
cell of the chosen order is one square tile of `width` x `width` pixels
(one pixel = one HEALPix cell `log2(width)` orders deeper). So:

  * every HiPS of the sky shares one pixel grid: mosaics of different
    filters (or programs, or epochs) line up pixel for pixel, with no
    `roman-mosaic --grid-from` needed; RGB is three tiles read at the same
    path;
  * any HiPS viewer opens it (Aladin Desktop/Lite, ESASky, Pixel Clarity),
    loading only the tiles on screen at the zoom shown.

Layout of one HiPS folder (written by `export_mosaic`):

    properties                       key = value metadata (HiPS 1.0)
    Norder{k}/Dir{D}/Npix{N}.fits    float32 tiles in the mosaic's units
                                     (MJy/sr), NaN = no data; D = N // 10000
                                     * 10000. Header: HPX WCS of the tile.
    Norder{k}/Dir{D}/Npix{N}.png     8-bit preview of the same tile, stretched
                                     as roman-mosaic's PNG (--stretch, --lo-
                                     sigma, ...), transparent outside the data
                                     (or .jpg, black outside)
    Moc.fits                         coverage (Multi-Order Coverage map, the
                                     tiles that have data)
    index.html                       Aladin Lite page for the folder (serve
                                     it over http, e.g. python -m http.server)

The deepest order is the one whose pixels are no larger than the mosaic's
(0.11" WFI pixels with 512-px tiles: order 12, 0.1006" pixels); each
coarser order is the 2x2 mean of the one below (NaN ignored), down to
order 0. Values at the deepest order are a normalized bilinear
interpolation of the full-resolution mosaic at each HEALPix cell centre
(surface brightness, so no flux rescaling).

`export_rgb` makes a colour HiPS (png/jpg tiles, dataproduct_subtype
color) from three of these folders, with roman-color's per-channel limits
(sky − LOW_SIGMA·rms … sky + GAIN_SIGMA·rms, or --red/green/blue-limits).

Tile pixel ↔ HEALPix: in a tile Npix N of order k and width 2^n, FITS
array pixel (row j, column i) is the nested cell N·4^n + m of order k + n,
with m's even bits = width − 1 − j and its odd bits = i (the layout of
astropy reproject's HiPS tiles and their HPX headers). PNG/JPEG rows run
top to bottom, so image row r = FITS row width − 1 − r.
"""

from __future__ import annotations

import math
import os
import re
import sys
import time
import warnings
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone

import numpy as np
from astropy.io import fits

import roman_cmdlog
from roman_mast import _log

TILE_WIDTH = 512
FORMATS = ('fits', 'png', 'jpg')
FORMAT_NAMES = {'fits': 'fits', 'png': 'png', 'jpg': 'jpeg'}   # properties
# Aladin Lite v3 (CDS) for index.html; same version as roman-zoom's panel.
ALADIN_JS = 'https://aladin.cds.unistra.fr/AladinLite/api/v3/3.8.2/aladin.js'
# hips_pixel_func values Aladin knows (for the FITS tiles' default display)
_ALADIN_FUNCS = {'linear': 'linear', 'sqrt': 'sqrt', 'log': 'log',
                 'asinh': 'asinh'}


# ---------------------------------------------------------------------------
# HEALPix geometry
# ---------------------------------------------------------------------------

def hips_pixel_arcsec(order: int, width: int = TILE_WIDTH) -> float:
    """Side of one HiPS pixel (sqrt of the HEALPix cell area) in arcsec."""
    return math.degrees(math.sqrt(math.pi / 3.0)) * 3600.0 / ((1 << order) * width)


def order_for_scale(scale_arcsec: float, width: int = TILE_WIDTH) -> int:
    """Lowest tile order whose pixels are no larger than `scale_arcsec`."""
    k = math.ceil(math.log2(hips_pixel_arcsec(0, width) / scale_arcsec) - 1e-9)
    return max(0, k)


def _spread_bits(v):
    """Bits of `v` moved to the even bit positions (b0→b0, b1→b2, ...)."""
    v = np.asarray(v, np.int64)
    out = np.zeros_like(v)
    for k in range(31):
        out |= ((v >> k) & 1) << (2 * k)
    return out


_SUB = {}


def sub_index(width: int) -> np.ndarray:
    """(width, width) nested sub-index m of FITS array pixel [j, i] within
    its tile: even bits = width − 1 − j, odd bits = i."""
    if width not in _SUB:
        j, i = np.mgrid[0:width, 0:width]
        _SUB[width] = _spread_bits(width - 1 - j) | (_spread_bits(i) << 1)
    return _SUB[width]


def _healpix(order: int):
    from astropy_healpix import HEALPix
    return HEALPix(nside=1 << order, order='nested')


def tile_lonlat(order: int, npix: int, width: int = TILE_WIDTH, sub=None):
    """(ra, dec) in degrees of the HEALPix cell centres that are the pixels
    of tile `npix` of `order`: (width, width) arrays in FITS array order, or
    the pixels of the sub-indices `sub` (`sub_index(width)[j, i]`)."""
    n = int(round(math.log2(width)))
    hp = _healpix(order + n)
    m = sub_index(width) if sub is None else np.asarray(sub, np.int64)
    lon, lat = hp.healpix_to_lonlat((np.int64(npix) * width * width + m).ravel())
    return lon.deg.reshape(m.shape), lat.deg.reshape(m.shape)


def tile_header(order: int, npix: int, width: int = TILE_WIDTH) -> fits.Header:
    """FITS header of one tile: its HPX WCS (as astropy reproject writes
    them), checked against the HEALPix cell centres; tiles across an HPX
    projection edge (no single valid header) get ORDER/NPIX only."""
    from astropy.wcs import WCS
    hdr = fits.Header()
    hdr['ORDER'] = (order, 'HiPS tile order')
    hdr['NPIX'] = (int(npix), 'HiPS tile index (HEALPix nested)')
    w = WCS(naxis=2)
    w.wcs.ctype = ['RA---HPX', 'DEC--HPX']
    w.wcs.crval = [0.0, 0.0]
    res = 45.0 / width / 2 ** order
    w.wcs.cd = [[-res, -res], [res, -res]]
    w.wcs.set_pv([(2, 1, 4), (2, 2, 3)])
    hp = _healpix(order)
    lon, lat = hp.healpix_to_lonlat([npix], dx=0.75, dy=0.25)
    ox, oy = w.wcs_world2pix(lon.deg, lat.deg, 0)
    w.wcs.crpix = [-ox[0] - 0.5 + width / 4, -oy[0] - 0.5 + width / 4]
    # Check corners and centre against the cell centres.
    jj = np.array([0, 0, width - 1, width - 1, width // 2])
    ii = np.array([0, width - 1, 0, width - 1, width // 2])
    ra, dec = tile_lonlat(order, npix, width, sub_index(width)[jj, ii])
    for cand in (w, None):
        if cand is None:
            # the transposed variant reproject uses for border tiles
            cand = w.deepcopy()
            c1, c2 = w.wcs.crpix
            cand.wcs.crpix = [-c2 + width + 1, -c1 + width + 1]
        with np.errstate(invalid='ignore'):
            r2, d2 = cand.wcs_pix2world(ii, jj, 0)
        dra = ((r2 - ra + 180.0) % 360.0 - 180.0) * np.cos(np.radians(dec))
        err = np.hypot(dra, d2 - dec) * 3600.0
        if np.all(np.isfinite(err)) and err.max() < 0.01 * hips_pixel_arcsec(order, width):
            hdr.update(cand.to_header())
            break
    return hdr


def tile_path(root, order, npix, ext) -> str:
    return os.path.join(root, f'Norder{order}', f'Dir{10000 * (npix // 10000)}',
                        f'Npix{npix}.{ext}')


def _tiles_on_disk(root, order, ext='fits') -> list:
    out = []
    d = os.path.join(root, f'Norder{order}')
    for dirpath, _, files in os.walk(d):
        for f in files:
            if f.startswith('Npix') and f.endswith('.' + ext):
                out.append(int(f[4:-len(ext) - 1]))
    return sorted(out)


# ---------------------------------------------------------------------------
# Mosaic -> deepest-order tiles
# ---------------------------------------------------------------------------

def _candidate_tiles(mp, order, width):
    """Tiles of `order` that may hold mosaic pixels: HEALPix cells under the
    finite pixels of the coarsest binned FITS roman-mosaic wrote (or a
    lattice over the whole grid), plus their neighbours (the lattice is
    coarser than the tile edges)."""
    hp = _healpix(order)
    nx, ny = mp.grid.nx, mp.grid.ny
    tile_px = width * hips_pixel_arcsec(order, width) / mp.pixel_scale
    if mp.binned:
        b = max(mp.binned)
        s = max(1, int(tile_px / 4.0 / b))      # lattice: 4+ points per tile
        d = fits.getdata(mp.binned[b], 0)[::s, ::s]
        jy, jx = np.nonzero(np.isfinite(d))
        x = jx * s * b + (b - 1) / 2.0
        y = jy * s * b + (b - 1) / 2.0
        how = f'finite pixels of the bin-{b} FITS'
    else:
        s = max(1.0, tile_px / 4.0)
        gx = np.r_[np.arange(0, nx, s), nx - 1]
        gy = np.r_[np.arange(0, ny, s), ny - 1]
        y, x = (a.ravel() for a in np.meshgrid(gy, gx, indexing='ij'))
        how = 'the grid'
    ra, dec = mp.grid.wcs.wcs_pix2world(x, y, 0)
    from astropy import units as u
    idx = np.unique(hp.lonlat_to_healpix(ra * u.deg, dec * u.deg))
    nb = hp.neighbours(idx).ravel()
    idx = np.unique(np.r_[idx, nb[nb >= 0]])
    _log(f"{mp.label}: {idx.size} candidate order-{order} tiles from {how}")
    return idx


def _bilinear(img, x, y, min_weight=0.5):
    """Normalized bilinear interpolation of `img` at 0-based (x, y): NaN and
    out-of-image neighbours are left out and the weights renormalized; NaN
    where less than `min_weight` of the weight is left."""
    ny, nx = img.shape
    x0 = np.floor(x)
    y0 = np.floor(y)
    fx = (x - x0).astype(np.float32)
    fy = (y - y0).astype(np.float32)
    x0 = x0.astype(np.int64)
    y0 = y0.astype(np.int64)
    num = np.zeros(x.shape, np.float32)
    den = np.zeros(x.shape, np.float32)
    for dy, wy in ((0, 1 - fy), (1, fy)):
        yi = y0 + dy
        iny = (yi >= 0) & (yi < ny)
        yi = np.clip(yi, 0, ny - 1)
        for dx, wx in ((0, 1 - fx), (1, fx)):
            xi = x0 + dx
            ok = iny & (xi >= 0) & (xi < nx)
            v = img[yi, np.clip(xi, 0, nx - 1)]
            ok &= np.isfinite(v)
            w = np.where(ok, wx * wy, 0.0).astype(np.float32)
            num += w * np.where(ok, v, 0.0)
            den += w
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.where(den >= min_weight, num / den, np.nan).astype(np.float32)


def _sample_tile(mp, order, npix, width):
    """Float32 (width, width) tile of the mosaic `mp`, or None if empty."""
    ra, dec = tile_lonlat(order, npix, width)
    with np.errstate(invalid='ignore'):
        x, y = mp.grid.wcs.wcs_world2pix(ra, dec, 0)
    good = np.isfinite(x) & np.isfinite(y)
    if not good.any():
        return None
    x0 = max(0, int(np.floor(x[good].min())) - 1)
    x1 = min(mp.grid.nx, int(np.ceil(x[good].max())) + 2)
    y0 = max(0, int(np.floor(y[good].min())) - 1)
    y1 = min(mp.grid.ny, int(np.ceil(y[good].max())) + 2)
    if x1 - x0 < 2 or y1 - y0 < 2:
        return None
    sci, _ = mp.load(1, (x0, x1, y0, y1), quiet=True)
    if not np.isfinite(sci).any():
        return None
    out = _bilinear(sci, np.where(good, x - x0, -10.0), np.where(good, y - y0, -10.0))
    return out if np.isfinite(out).any() else None


# ---------------------------------------------------------------------------
# Writing tiles
# ---------------------------------------------------------------------------

class _TileWriter:
    """Writes one tile (float32) as FITS and/or a stretched preview image.
    The FITS tile always goes to `float_root` (the HiPS folder, or a scratch
    folder when no FITS is wanted): coarser orders are made from it."""

    def __init__(self, root, formats, width, *, float_root=None,
                 header_extra=None, lo=None, hi=None, stretch='asinh',
                 quality=90):
        self.root, self.formats, self.width = root, formats, width
        self.float_root = float_root or root
        self.extra = header_extra or {}
        self.lo, self.hi, self.stretch, self.quality = lo, hi, stretch, quality
        self.n = self.bytes = 0
        self.vmin, self.vmax = np.inf, -np.inf
        self._made = set()

    def _path(self, order, npix, ext, root=None):
        p = tile_path(root or self.root, order, npix, ext)
        d = os.path.dirname(p)
        if d not in self._made:
            os.makedirs(d, exist_ok=True)
            self._made.add(d)
        return p

    def put(self, order, npix, data):
        """Write `data` (FITS array order); returns its (min, max)."""
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)
            lo, hi = float(np.nanmin(data)), float(np.nanmax(data))
        nbytes = 0
        hdr = (tile_header(order, npix, self.width) if 'fits' in self.formats
               else fits.Header())
        for k, v in self.extra.items():
            hdr[k] = v
        p = self._path(order, npix, 'fits', self.float_root)
        fits.PrimaryHDU(data.astype(np.float32), hdr).writeto(p, overwrite=True)
        if 'fits' in self.formats:
            nbytes += os.path.getsize(p)
        for ext in ('png', 'jpg'):
            if ext in self.formats:
                p = self._path(order, npix, ext)
                _preview_image(data, self.lo, self.hi, self.stretch, ext).save(
                    p, **({'quality': self.quality} if ext == 'jpg' else {}))
                nbytes += os.path.getsize(p)
        return lo, hi, nbytes

    def done(self, lo, hi, nbytes):
        self.n += 1
        self.bytes += nbytes
        self.vmin, self.vmax = min(self.vmin, lo), max(self.vmax, hi)


def _preview_image(data, lo, hi, stretch, ext):
    """8-bit gray PIL image of a float tile (rows flipped: image row 0 =
    top): PNG with alpha 0 where NaN, JPEG black there."""
    from PIL import Image
    from roman_color import _asinh_scale
    ok = np.isfinite(data)
    g = (255 * _asinh_scale(data, lo, hi, stretch) + 0.5).astype(np.uint8)
    g[~ok] = 0
    g, ok = np.flipud(g), np.flipud(ok)
    if ext == 'png':
        return Image.fromarray(np.dstack([g, np.where(ok, 255, 0).astype(np.uint8)]), 'LA')
    return Image.fromarray(g, 'L')


def _rgb_image(chans, limits, stretch, ext):
    """RGB(A) PIL image of three float tiles (red, green, blue order):
    pixels missing in any channel are transparent (PNG) / black (JPEG), as
    roman-color leaves them background."""
    from PIL import Image
    from roman_color import _asinh_scale
    ok = np.ones(chans[0].shape, bool)
    out = np.zeros(chans[0].shape + (4 if ext == 'png' else 3,), np.uint8)
    for k, (c, (lo, hi)) in enumerate(zip(chans, limits)):
        ok &= np.isfinite(c)
        out[..., k] = (255 * _asinh_scale(c, lo, hi, stretch) + 0.5).astype(np.uint8)
    out[~ok, :3] = 0
    if ext == 'png':
        out[..., 3] = np.where(ok, 255, 0)
    return Image.fromarray(np.flipud(out), 'RGBA' if ext == 'png' else 'RGB')


def _down2_nan(a):
    """2x2 mean of a float tile, NaN ignored (NaN where all four are)."""
    s = a.reshape(a.shape[0] // 2, 2, a.shape[1] // 2, 2)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        return np.nanmean(s, axis=(1, 3)).astype(np.float32)


def _quadrant(q, width):
    """FITS array slice of child `q` (0-3) inside its parent tile: the
    child's sub-index bits (even = width − 1 − row, odd = column)."""
    h = width // 2
    rows = slice(0, h) if q & 1 else slice(h, width)
    cols = slice(h, width) if q & 2 else slice(0, h)
    return rows, cols


def _parent_from_children(read, order, npix, width):
    """Tile `npix` of `order` from its four children of order + 1 (read by
    `read(order, npix)` → float array or None); None if none exist."""
    out = np.full((width, width), np.nan, np.float32)
    have = False
    for q in range(4):
        c = read(order + 1, 4 * npix + q)
        if c is None:
            continue
        have = True
        out[_quadrant(q, width)] = _down2_nan(c)
    return out if have else None


def _read_fits_tile(root):
    def read(order, npix):
        p = tile_path(root, order, npix, 'fits')
        if not os.path.exists(p):
            return None
        return fits.getdata(p).astype(np.float32)
    return read


# ---------------------------------------------------------------------------
# MOC, properties, landing page
# ---------------------------------------------------------------------------

def write_moc(path, order, tiles):
    """Multi-Order Coverage map (MOC 1.1 FITS, NUNIQ) of the tiles of
    `order`, with complete groups of four merged into their parent."""
    cells = {order: set(int(t) for t in tiles)}
    for k in range(order, 0, -1):
        full = {p for p in {c // 4 for c in cells[k]}
                if all(4 * p + q in cells[k] for q in range(4))}
        cells[k] -= {4 * p + q for p in full for q in range(4)}
        cells[k - 1] = full
    uniq = sorted(4 * 4 ** k + c for k, cs in cells.items() for c in cs)
    col = fits.Column(name='UNIQ', format='K', array=np.array(uniq, np.int64))
    hdu = fits.BinTableHDU.from_columns([col])
    h = hdu.header
    h['PIXTYPE'] = 'HEALPIX'
    h['ORDERING'] = 'NUNIQ'
    h['COORDSYS'] = ('C', 'equatorial (ICRS)')
    h['MOCORDER'] = order
    h['MOCVERS'] = '1.1'
    h['MOCDIM'] = 'SPACE'
    h['MOCTOOL'] = 'roman-hips'
    h['MOCTYPE'] = 'IMAGE'
    fits.HDUList([fits.PrimaryHDU(), hdu]).writeto(path, overwrite=True)
    return len(uniq)


def write_properties(path, props: dict):
    """HiPS `properties` file: `key = value`, one per line."""
    with open(path, 'w') as f:
        for k, v in props.items():
            if v is None:
                continue
            f.write(f'{k:22s} = {v}\n')


def read_properties(root) -> dict:
    out = {}
    with open(os.path.join(root, 'properties')) as f:
        for line in f:
            if line.strip() and not line.lstrip().startswith('#') and '=' in line:
                k, v = line.split('=', 1)
                out[k.strip()] = v.strip()
    return out


_INDEX_HTML = r"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>__TITLE__</title>
<script src="__ALADIN__" charset="utf-8"></script>
<style>html, body, #aladin { height: 100%; margin: 0; background: #1a1a1a; }
#note { position: absolute; bottom: 4px; left: 4px; z-index: 50; color: #ccc;
  font: 12px sans-serif; background: rgba(0,0,0,.5); padding: 2px 6px; }</style>
</head><body><div id="aladin"></div><div id="note"></div>
<script>
// HiPS landing page written by roman-hips: Aladin Lite on this folder. Serve
// the folder over http (python -m http.server); file:// can't load tiles.
const P = __PROPS__;
const note = document.getElementById("note");
if (location.protocol === "file:")
  note.textContent = "Open this page over http (in this folder: python -m http.server, then http://localhost:8000/)";
A.init.then(() => {
  const aladin = A.aladin("#aladin", { target: P.hips_initial_ra + " " + P.hips_initial_dec,
    fov: +P.hips_initial_fov, cooFrame: "ICRS", projection: "TAN", survey: "P/2MASS/color",
    showReticle: false, showCooGrid: false, showContextMenu: true, showLayersControl: true });
  const url = location.href.replace(/[#?].*$/, "").replace(/\/[^/]*$/, "");
  const hips = A.imageHiPS(url, { name: P.obs_title, imgFormat: P.hips_tile_format.split(" ")[0] });
  aladin.setOverlayImageLayer(hips, "roman");
  window.ALADIN = aladin;
  if (!note.textContent) note.textContent = P.obs_title;
});
</script></body></html>
"""


def write_index(root, props):
    import json
    title = props.get('obs_title', 'HiPS')
    with open(os.path.join(root, 'index.html'), 'w') as f:
        f.write(_INDEX_HTML.replace('__ALADIN__', ALADIN_JS)
                .replace('__PROPS__', json.dumps(props))
                .replace('__TITLE__', title.replace('&', '&amp;').replace('<', '&lt;')))


def _base_properties(*, title, did, order, width, formats, ra, dec, fov,
                     ntiles, extra=None):
    p = {
        'creator_did': did,
        'obs_title': title,
        'dataproduct_type': 'image',
        'hips_version': '1.4',
        'hips_builder': 'roman-hips (roman-mast-tools)',
        'hips_release_date': datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%MZ'),
        'hips_status': 'private master unclonable',
        'hips_frame': 'equatorial',
        'hips_order': order,
        'hips_order_min': 0,
        'hips_tile_width': width,
        'hips_tile_format': ' '.join(FORMAT_NAMES[f] for f in formats),
        'hips_pixel_scale': f'{hips_pixel_arcsec(order, width) / 3600.0:.6g}',
        'hips_initial_ra': f'{ra % 360.0:.6f}',
        'hips_initial_dec': f'{dec:.6f}',
        'hips_initial_fov': f'{fov:.5f}',
        'moc_sky_fraction': f'{ntiles / (12 * 4 ** order):.6g}',
    }
    p.update(extra or {})
    return p


def _mjd(iso):
    """MJD of an ISO time string (None if empty or unreadable)."""
    if not iso:
        return None
    try:
        from astropy.time import Time
        return f'{Time(iso, scale="utc").mjd:.6f}'
    except ValueError:
        return None


def _did_part(s) -> str:
    return ''.join(c if c.isalnum() or c in '-_.' else '_' for c in str(s))


def _ordered_formats(formats):
    """Image formats first: Aladin shows the first listed format by default."""
    return sorted(formats, key=lambda f: f == 'fits')


# ---------------------------------------------------------------------------
# One mosaic, end to end
# ---------------------------------------------------------------------------

def default_out(mosaic_root, name) -> str:
    return os.path.join(mosaic_root, f'{name}_hips')


def export_mosaic(path, *, out_dir=None, name=None, order=None,
                  width=TILE_WIDTH, formats=('fits', 'png'), display=None,
                  quality=90, workers=4, overwrite=True) -> str:
    """Write the HiPS of the roman-mosaic folder `path` (see the module
    doc). `out_dir` = the HiPS folder (default <mosaic>/<name>_hips).
    Returns the HiPS folder."""
    import shutil
    from roman_mosaic import (MosaicProducts, _display, _display_tag,
                              _stretch, unit_label)
    t0 = time.perf_counter()
    mp = (MosaicProducts(path) if isinstance(path, (str, os.PathLike)) else path)
    if not mp.has_pixels:
        raise ValueError(f"{mp.root}: no full-resolution tiles (made with "
                         f"--tile-size 0?); a HiPS needs them")
    if width & (width - 1) or not 64 <= width <= 4096:
        raise ValueError(f"tile width {width}: use a power of 2, 64-4096")
    if order is None:
        order = order_for_scale(mp.pixel_scale, width)
    if name is None:
        tag = _display_tag(display) if any(f != 'fits' for f in formats) else ''
        name = mp.label + (f'_{tag}' if tag else '')
    root = out_dir or default_out(mp.root, name)
    if os.path.exists(os.path.join(root, 'properties')):
        if not overwrite:
            raise FileExistsError(f"{root} exists")
        for d in os.listdir(root):          # only what this tool writes
            if d.startswith(('Norder', '.float_tiles_')):
                shutil.rmtree(os.path.join(root, d))
    os.makedirs(root, exist_ok=True)

    disp = _display(display)
    step = max(1, int(math.sqrt(mp.grid.npix / 2_000_000)))
    lo, hi, sky, rms = _stretch(mp.sample(mp.whole(), step), display)
    unit = unit_label(mp.units, mp.sky, mp.sky0, mp.header.get('MOSINP'))
    _log(f"{mp.label}: preview stretch sky={sky:.4g} rms={rms:.4g} → "
         f"[{lo:.4g}, {hi:.4g}] {unit} ({disp['stretch']})")
    _log(f"{mp.label}: {mp.grid.nx}x{mp.grid.ny} px at {mp.pixel_scale:.4f}\"/px"
         f" → HiPS order {order} ({width}-px tiles, "
         f"{hips_pixel_arcsec(order, width):.4f}\"/px), {', '.join(formats)}"
         f" → {root}")
    extra = {'BUNIT': mp.units, 'FILTER': mp.filter,
             'PROGRAM': str(mp.header.get('PROGRAM', '')),
             'MOSLABEL': mp.label}
    float_root = root
    if 'fits' not in formats:
        import tempfile
        float_root = tempfile.mkdtemp(prefix='.float_tiles_', dir=root)
    writer = _TileWriter(root, formats, width, float_root=float_root,
                         header_extra=extra, lo=lo, hi=hi,
                         stretch=disp['stretch'], quality=quality)

    # Deepest order: resample the mosaic.
    cand = _candidate_tiles(mp, order, width)
    written = []

    def one(npix):
        d = _sample_tile(mp, order, int(npix), width)
        if d is None:
            return None
        return int(npix), writer.put(order, int(npix), d)

    t1 = time.perf_counter()
    with ThreadPoolExecutor(max(1, workers)) as pool:
        for k, r in enumerate(pool.map(one, cand), 1):
            if r is not None:
                written.append(r[0])
                writer.done(*r[1])
            if k % 500 == 0 or k == len(cand):
                _log(f"{mp.label}: order {order}: {k}/{len(cand)} candidates, "
                     f"{len(written)} tiles ({time.perf_counter() - t1:.0f} s)")
    if not written:
        raise ValueError(f"{mp.label}: no tile has data")
    _log(f"{mp.label}: order {order}: {len(written)} tiles, "
         f"{writer.bytes / 1e6:.0f} MB")

    # Coarser orders: 2x2 means of the FITS tiles of the order below.
    deepest = written
    level = {}
    read = _read_fits_tile(writer.float_root)
    tiles = np.array(written)
    for o in range(order - 1, -1, -1):
        parents = np.unique(tiles // 4)

        def par(npix, o=o):
            d = _parent_from_children(read, o, int(npix), width)
            if d is None or not np.isfinite(d).any():
                return None
            return int(npix), writer.put(o, int(npix), d)

        with ThreadPoolExecutor(max(1, workers)) as pool:
            res = [r for r in pool.map(par, parents) if r is not None]
        for _, r in res:
            writer.done(*r)
        level[o] = len(res)
        tiles = np.array([n for n, _ in res])
        _log(f"{mp.label}: order {o}: {len(res)} tiles "
             f"({time.perf_counter() - t1:.0f} s)")
    _log(f"{mp.label}: orders {order - 1}-0: "
         f"{', '.join(str(level[o]) for o in sorted(level, reverse=True))} tiles")
    if writer.float_root != root:
        shutil.rmtree(writer.float_root, ignore_errors=True)

    nmoc = write_moc(os.path.join(root, 'Moc.fits'), order, deepest)
    x0, x1, y0, y1 = mp.whole()
    ra, dec = mp.grid.wcs.wcs_pix2world([(x0 + x1 - 1) / 2.0], [(y0 + y1 - 1) / 2.0], 0)
    fov = max(mp.grid.nx, mp.grid.ny) * mp.pixel_scale / 3600.0 * 1.1
    start, end = mp.times()
    props = _base_properties(
        title=f'{mp.label} {mp.filter}', order=order, width=width,
        did=(f"ivo://roman-mast-tools/P/roman/{_did_part(mp.header.get('PROGRAM', 'x'))}"
             f"/{_did_part(name)}"),
        formats=_ordered_formats(formats), ra=float(ra[0]), dec=float(dec[0]),
        fov=fov, ntiles=len(deepest), extra={
            'obs_description': re.sub(r',? shown binned x\d+', '',
                                      mp.title(1).replace('\n', ' | ')),
            'obs_collection': 'Roman WFI mosaics (roman-mosaic)',
            'obs_regime': 'Infrared' if mp.filter.upper() != 'F062' else 'Optical',
            'prov_progenitor': 'roman-mosaic ' + mp.label,
            't_min': _mjd(start), 't_max': _mjd(end),
            'hips_pixel_bitpix': -32 if 'fits' in formats else None,
            'hips_pixel_cut': f'{lo:.6g} {hi:.6g}',
            'hips_data_range': (f'{writer.vmin:.6g} {writer.vmax:.6g}'
                                if np.isfinite(writer.vmin) else None),
            'hips_pixel_func': _ALADIN_FUNCS.get(disp['stretch']),
            'roman_units': unit,
            'roman_program': mp.header.get('PROGRAM', ''),
            'roman_filter': mp.filter,
            'roman_mosaic': mp.label,
            'roman_exposures': mp.n_exposures(),
            'roman_mosaic_pixel_arcsec': f'{mp.pixel_scale:.5f}',
            'roman_sky': mp.sky,
            'roman_stretch': (f"{disp['stretch']} {lo:.6g} {hi:.6g}"
                              if any(f != 'fits' for f in formats) else None),
            'roman_moc_cells': nmoc,
        })
    write_properties(os.path.join(root, 'properties'), props)
    write_index(root, props)
    _log(f"{mp.label}: {writer.n} tiles, {writer.bytes / 1e6:.0f} MB, "
         f"{(time.perf_counter() - t0) / 60:.1f} min → {root}")
    return root


# ---------------------------------------------------------------------------
# RGB from three HiPS folders
# ---------------------------------------------------------------------------

def _channel_stats(root, order, width=TILE_WIDTH, max_tiles=64):
    """Sigma-clipped (median, std) of the deepest-order FITS tiles (up to
    `max_tiles` spread over the coverage)."""
    from astropy.stats import sigma_clipped_stats
    tiles = _tiles_on_disk(root, order)
    if not tiles:
        raise ValueError(f"{root}: no order-{order} FITS tiles (make it with "
                         f"roman-hips --format fits,...)")
    pick = tiles[::max(1, len(tiles) // max_tiles)]
    step = max(1, int(math.sqrt(len(pick) * width ** 2 / 2_000_000)))
    vals = []
    for n in pick:
        d = fits.getdata(tile_path(root, order, n, 'fits'))[::step, ::step]
        vals.append(d[np.isfinite(d)])
    v = np.concatenate(vals)
    if v.size == 0:
        raise ValueError(f"{root}: tiles are empty")
    return sigma_clipped_stats(v)[1:]


def rgb_name(props) -> str:
    """'<label without the filter>_<fB-fG-fR>_rgb' (labels joined with '+'
    when they differ beyond the filter), as roman-color names RGB PNGs."""
    rest = [re.sub(r'_?filter_[^_]+', '', props[ch].get('roman_mosaic', 'hips'))
            for ch in ('blue', 'green', 'red')]
    base = rest[0] if len(set(rest)) == 1 else '+'.join(rest)
    filt = '-'.join(props[ch].get('roman_filter', '?').lower()
                    for ch in ('blue', 'green', 'red'))
    return f'{base}_{filt}_rgb'


def export_rgb(blue, green, red, *, out_dir=None, name=None, fmt='png',
               stretch='asinh', quality=90, workers=4, overwrite=True,
               base_dir=None) -> str:
    """Colour HiPS (png or jpg tiles) from three HiPS folders with FITS tiles
    of the same order and tile width (roman-hips of three mosaics): every
    order, tile by tile, with roman-color's per-channel limits. Returns the
    folder (default <base_dir>/<name>_hips; base_dir defaults to the folder
    holding the blue HiPS)."""
    import shutil
    from roman_color import _channel_limits
    t0 = time.perf_counter()
    roots = {'blue': blue, 'green': green, 'red': red}
    props = {ch: read_properties(r) for ch, r in roots.items()}
    for ch, p in props.items():
        if 'fits' not in p.get('hips_tile_format', ''):
            raise ValueError(f"{roots[ch]}: no FITS tiles (hips_tile_format = "
                             f"{p.get('hips_tile_format')})")
    orders = {int(p['hips_order']) for p in props.values()}
    widths = {int(p['hips_tile_width']) for p in props.values()}
    if len(orders) > 1 or len(widths) > 1:
        raise ValueError(f"the three HiPS differ in order {sorted(orders)} or "
                         f"tile width {sorted(widths)}: rebuild with the same "
                         f"--order / --tile-width")
    order, width = orders.pop(), widths.pop()
    limits = {}
    for ch in ('blue', 'green', 'red'):
        med, std = _channel_stats(roots[ch], order, width)
        limits[ch] = _channel_limits(ch, med, std, tag='hips ')
    if name is None:
        name = rgb_name(props)
    root = out_dir or os.path.join(
        base_dir or os.path.dirname(os.path.abspath(blue)), f'{name}_hips')
    if os.path.exists(os.path.join(root, 'properties')):
        if not overwrite:
            raise FileExistsError(f"{root} exists")
        for d in os.listdir(root):
            if d.startswith('Norder'):
                shutil.rmtree(os.path.join(root, d))
    os.makedirs(root, exist_ok=True)
    _log(f"rgb: B {blue}\n     G {green}\n     R {red}\n  → {root} "
         f"(order {order}, {fmt})")
    n = nbytes = 0
    deepest = []
    for o in range(order, -1, -1):
        tiles = sorted(set().union(*(_tiles_on_disk(r, o) for r in roots.values())))
        made = set()

        def one(npix, o=o):
            chans = []
            for ch in ('red', 'green', 'blue'):
                p = tile_path(roots[ch], o, npix, 'fits')
                chans.append(fits.getdata(p).astype(np.float32)
                             if os.path.exists(p)
                             else np.full((width, width), np.nan, np.float32))
            if not all(np.isfinite(c).any() for c in chans):
                return None
            im = _rgb_image(chans, [limits[c] for c in ('red', 'green', 'blue')],
                            stretch, fmt)
            if not im.getbbox():
                return None
            p = tile_path(root, o, npix, fmt)
            d = os.path.dirname(p)
            if d not in made:
                os.makedirs(d, exist_ok=True)
                made.add(d)
            im.save(p, **({'quality': quality} if fmt == 'jpg' else {}))
            return npix, os.path.getsize(p)

        with ThreadPoolExecutor(max(1, workers)) as pool:
            res = [r for r in pool.map(one, tiles) if r is not None]
        n += len(res)
        nbytes += sum(b for _, b in res)
        if o == order:
            deepest = [t for t, _ in res]
        _log(f"rgb: order {o}: {len(res)} tiles")
    if not deepest:
        raise ValueError("the three HiPS have no tile in common")
    write_moc(os.path.join(root, 'Moc.fits'), order, deepest)
    b = props['blue']
    title = (f"{name.replace('_', ' ')} (R {props['red'].get('roman_filter')}, "
             f"G {props['green'].get('roman_filter')}, "
             f"B {props['blue'].get('roman_filter')})")
    out = _base_properties(
        title=title, order=order, width=width,
        did=f"ivo://roman-mast-tools/P/roman/rgb/{_did_part(name)}",
        formats=[fmt], ra=float(b['hips_initial_ra']),
        dec=float(b['hips_initial_dec']), fov=float(b['hips_initial_fov']),
        ntiles=len(deepest), extra={
            'dataproduct_subtype': 'color',
            'obs_collection': 'Roman WFI mosaics (roman-mosaic)',
            'obs_description': '; '.join(
                f"{ch[0].upper()}: {props[ch].get('roman_mosaic')} "
                f"{props[ch].get('roman_filter')} [{limits[ch][0]:.4g}, "
                f"{limits[ch][1]:.4g}] {props[ch].get('roman_units', '')}"
                for ch in ('red', 'green', 'blue')),
            'prov_progenitor': ' '.join(os.path.abspath(r) for r in (red, green, blue)),
            'roman_rgb_limits': ' '.join(f'{limits[ch][0]:.6g} {limits[ch][1]:.6g}'
                                         for ch in ('red', 'green', 'blue')),
            'roman_stretch': stretch,
        })
    write_properties(os.path.join(root, 'properties'), out)
    write_index(root, out)
    _log(f"rgb: {n} tiles, {nbytes / 1e6:.0f} MB, "
         f"{(time.perf_counter() - t0) / 60:.1f} min → {root}")
    return root


def _color_image(rgb, ok, ext):
    """PIL image of an (h, w, 3) uint8 FITS-ordered tile: transparent (PNG)
    / black (JPEG) where `ok` is False; rows flipped (image row 0 = top)."""
    from PIL import Image
    rgb = rgb.copy()
    rgb[~ok] = 0
    if ext == 'png':
        rgb = np.dstack([rgb, np.where(ok, 255, 0).astype(np.uint8)])
    return Image.fromarray(np.flipud(rgb), 'RGBA' if ext == 'png' else 'RGB')


def export_color(scheme, roots, *, out_dir=None, name=None, fmt='png',
                 quality=90, workers=4, base_dir=None) -> str:
    """Colour HiPS (png or jpg tiles) from HiPS folders with FITS tiles,
    coloured with a Pixel Clarity colour-settings file
    (`roman_pixclarity.ColorScheme`): `roots` = one list of HiPS folders
    per channel of `scheme` (one per channel input). Every order is
    rendered from the channels' own FITS tiles of that order, as Pixel
    Clarity draws a HiPS. Returns the folder (default
    <base_dir>/<name>_hips)."""
    import json
    import shutil
    import roman_pixclarity as pc
    t0 = time.perf_counter()
    if isinstance(scheme, (str, os.PathLike)):
        scheme = pc.ColorScheme.load(scheme)
    uniq = []
    for rs in roots:
        for r in rs:
            if r not in uniq:
                uniq.append(r)
    props = {r: read_properties(r) for r in uniq}
    for r, p in props.items():
        if 'fits' not in p.get('hips_tile_format', ''):
            raise ValueError(f"{r}: no FITS tiles (hips_tile_format = "
                             f"{p.get('hips_tile_format')})")
    orders = {int(p['hips_order']) for p in props.values()}
    widths = {int(p['hips_tile_width']) for p in props.values()}
    if len(orders) > 1 or len(widths) > 1:
        raise ValueError(f"the HiPS differ in order {sorted(orders)} or tile "
                         f"width {sorted(widths)}: rebuild with the same "
                         f"--order / --tile-width")
    order, width = orders.pop(), widths.pop()
    filters = [ch.filter or props[rs[0]].get('roman_filter', '')
               for ch, rs in zip(scheme.channels, roots)]
    name = name or pc.default_name(scheme, filters)
    root = out_dir or os.path.join(base_dir or os.path.dirname(uniq[0]),
                                   f'{name}_hips')
    if os.path.exists(os.path.join(root, 'properties')):
        for d in os.listdir(root):
            if d.startswith('Norder'):
                shutil.rmtree(os.path.join(root, d))
    os.makedirs(root, exist_ok=True)
    _log(scheme.describe())
    _log(f"color: → {root} (order {order}, {fmt})")
    n = nbytes = 0
    deepest = []
    for o in range(order, -1, -1):
        have = [set(_tiles_on_disk(r, o)) for r in uniq]
        tiles = sorted(set.intersection(*have) if scheme.require_all
                       else set.union(*have))
        made = set()

        def one(npix, o=o):
            cache = {}
            for r in uniq:
                p = tile_path(r, o, npix, 'fits')
                cache[r] = (fits.getdata(p).astype(np.float32)
                            if os.path.exists(p)
                            else np.full((width, width), np.nan, np.float32))
            rgb, ok = scheme.render([[cache[r] for r in rs] for rs in roots])
            if not ok.any():
                return None
            p = tile_path(root, o, npix, fmt)
            d = os.path.dirname(p)
            if d not in made:
                os.makedirs(d, exist_ok=True)
                made.add(d)
            _color_image(rgb, ok, fmt).save(
                p, **({'quality': quality} if fmt == 'jpg' else {}))
            return npix, os.path.getsize(p)

        with ThreadPoolExecutor(max(1, workers)) as pool:
            res = [r for r in pool.map(one, tiles) if r is not None]
        n += len(res)
        nbytes += sum(b for _, b in res)
        if o == order:
            deepest = [t for t, _ in res]
        _log(f"color: order {o}: {len(res)} tiles")
    if not deepest:
        raise ValueError("the HiPS have no tile in common")
    write_moc(os.path.join(root, 'Moc.fits'), order, deepest)
    b = props[uniq[0]]
    with open(os.path.join(root, 'pixel_clarity_color.json'), 'w') as f:
        json.dump(scheme.raw, f, indent=1)
    out = _base_properties(
        title=f"{name.replace('_', ' ')} (Pixel Clarity colour, "
              f"{', '.join(filters)})",
        order=order, width=width,
        did=f"ivo://roman-mast-tools/P/roman/color/{_did_part(name)}",
        formats=[fmt], ra=float(b['hips_initial_ra']),
        dec=float(b['hips_initial_dec']), fov=float(b['hips_initial_fov']),
        ntiles=len(deepest), extra={
            'dataproduct_subtype': 'color',
            'obs_collection': 'Roman WFI mosaics (roman-mosaic)',
            'obs_description': '; '.join(
                f"{ch.color}: " + '+'.join(
                    f"{props[r].get('roman_mosaic')} {props[r].get('roman_filter')}"
                    for r in rs)
                + f" [{ch.lo:.4g}, {ch.hi:.4g}] mix {' '.join(f'{m:g}' for m in ch.mix)}"
                for ch, rs in zip(scheme.channels, roots)),
            'prov_progenitor': ' '.join(uniq),
            'roman_color_json': os.path.basename(scheme.path or '') or None,
        })
    write_properties(os.path.join(root, 'properties'), out)
    write_index(root, out)
    _log(f"color: {n} tiles, {nbytes / 1e6:.0f} MB, "
         f"{(time.perf_counter() - t0) / 60:.1f} min → {root}")
    return root


def _is_hips(path) -> bool:
    return os.path.isfile(os.path.join(path, 'properties'))


def _hips_candidates(paths, *, rebuild=False, **kw):
    """(keys, filter, HiPS folder) for every HiPS / roman-mosaic folder in
    `paths` (or in folders holding them). A mosaic folder stands for its
    <label>_hips, made first (FITS tiles) unless it exists."""
    import roman_pixclarity as pc
    is_mosaic = pc.is_mosaic_dir
    out, seen = [], set()
    for p in pc.subdirs_or_self(paths, lambda q: _is_hips(q) or is_mosaic(q)):
        keys = [os.path.basename(p)]
        if not _is_hips(p):
            from roman_mosaic import MosaicProducts
            mp = MosaicProducts(p)
            h = default_out(mp.root, mp.label)
            keys += [mp.label, f'{mp.label}_hips']
            if _is_hips(h) and not rebuild:
                _log(f"color: reusing {h} (--rebuild to remake it)")
            else:
                h = export_mosaic(mp, out_dir=h, name=mp.label,
                                  formats=['fits'], **kw)
            p = h
        if p in seen:
            continue
        seen.add(p)
        pr = read_properties(p)
        if pr.get('roman_mosaic'):
            keys += [pr['roman_mosaic'], f"{pr['roman_mosaic']}_hips"]
        keys.append(os.path.basename(p))
        out.append((keys, pr.get('roman_filter', ''), p))
    return out


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def parse_formats(spec) -> list:
    fmts = []
    for s in str(spec).split(','):
        s = s.strip().lower()
        s = 'jpg' if s == 'jpeg' else s
        if s and s not in fmts:
            fmts.append(s)
    bad = [f for f in fmts if f not in FORMATS]
    if bad or not fmts:
        raise ValueError(f"unknown tile format(s) {bad or spec!r}; choose from "
                         f"{', '.join(FORMATS)}")
    if 'png' in fmts and 'jpg' in fmts:
        raise ValueError("pick one of png / jpg for the preview tiles")
    return fmts


@roman_cmdlog.logged('roman-hips')
def _cli():
    import argparse
    warnings.filterwarnings('ignore')
    from roman_mosaic import add_display_args, display_from_args

    p = argparse.ArgumentParser(
        description="Convert roman-mosaic folders (full-resolution FITS "
                    "tiles) to HiPS, the hierarchical HEALPix tile format "
                    "of Aladin and Pixel Clarity: float FITS tiles in MJy/sr "
                    "plus stretched PNG previews, every order down to 0, "
                    "MOC, properties and an Aladin Lite page.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""\
PATH is a roman-mosaic folder (<label>/ with tiles/). Each one becomes a HiPS
folder, by default inside it: <label>/<label>_hips/ (properties, Moc.fits,
index.html, Norder*/Dir*/Npix*.fits|png).

All HiPS share the HEALPix pixel grid, so HiPS of different filters line up
pixel for pixel: --rgb makes a colour HiPS from three of them (or from
three mosaic folders, converted first) with roman-color's channel limits.

To look at one in a browser: cd into the HiPS folder, run
`python -m http.server`, open http://localhost:8000/ (Aladin Lite). In
Aladin Desktop: File > Open > the folder. Copy the folder to any web
server to share it.

Examples:
  # One mosaic: FITS (science values) + PNG preview tiles
  roman-hips <out-dir>/<label>

  # FITS only (for Pixel Clarity / your own display), several mosaics
  roman-hips <F062 dir> <F129 dir> <F213 dir> --format fits

  # Colour HiPS from three mosaics (blue, green, red); each mosaic's HiPS
  # is made first unless it already exists
  roman-hips --rgb <F062 dir> <F129 dir> <F213 dir>

  # Colour HiPS with the colours set in Pixel Clarity (exported JSON), any
  # number of channels: the folder holding the mosaics (or the HiPS / mosaic
  # folders themselves)
  roman-hips --color-json mosaic_color.json <out-dir>
""")
    p.add_argument('paths', nargs='+', metavar='PATH')
    p.add_argument('--format', default='fits,png', metavar='FMT[,FMT]',
                   help='Tile formats: fits (float32, mosaic units), png '
                        '(8-bit preview, transparent outside the data) or '
                        'jpg (smaller, black outside). Default fits,png. '
                        '--rgb: png or jpg (default png) for the colour '
                        'tiles; the channels always get fits.')
    p.add_argument('--order', type=int, default=None,
                   help='Deepest HiPS order (default: the lowest whose pixels '
                        'are no larger than the mosaic\'s; 0.11"/px → 12, '
                        '0.1006"/px with 512-px tiles). Each order lower '
                        'halves the resolution.')
    p.add_argument('--tile-width', type=int, default=TILE_WIDTH, metavar='PX',
                   help='Tile width in pixels, a power of 2 (default 512, the '
                        'HiPS standard).')
    p.add_argument('--out-dir', default=None,
                   help='HiPS folder (one PATH, or --rgb: the colour HiPS; '
                        'default <mosaic>/<name>_hips, --rgb next to the '
                        'blue input).')
    p.add_argument('--name', default=None,
                   help='Product name (one PATH; default from the mosaic label '
                        'and display settings).')
    p.add_argument('--workers', type=int, default=4, metavar='N',
                   help='Threads (default 4).')
    p.add_argument('--quality', type=int, default=90,
                   help='JPEG quality (default 90).')
    p.add_argument('--rebuild', action='store_true',
                   help='--rgb with mosaic folders: rebuild their HiPS even '
                        'when one already exists.')
    rgb = p.add_argument_group(
        'colour (--rgb)', 'PATH = BLUE GREEN RED: three roman-mosaic folders '
        '(any grids; each is converted to a FITS HiPS first unless '
        '<mosaic>/<label>_hips exists) or three roman-hips folders with FITS '
        'tiles of the same order.')
    rgb.add_argument('--rgb', action='store_true',
                     help='PATHs are the blue, green and red inputs.')
    from roman_color import _limit_value
    for ch in ('red', 'green', 'blue'):
        rgb.add_argument(f'--{ch}-limits', nargs=2, type=_limit_value,
                         metavar=('LO', 'HI'), default=None,
                         help=f'--rgb: {ch} stretch limits (MJy/sr; "auto" '
                              'keeps one side), as roman-color.')
    pcg = p.add_argument_group(
        'Pixel Clarity colours (--color-json)',
        'Colour settings exported from Pixel Clarity (format '
        'pixel-clarity-color): a colour HiPS of any number of channels with '
        'their limits, curves, red/green/blue mix and "look". PATHs: the '
        'HiPS folders Pixel Clarity opened, their mosaic folders, or folders '
        'holding them; each channel is found by the folder name in the file, '
        'else by its filter.')
    pcg.add_argument('--color-json', default=None, metavar='JSON',
                     help='Pixel Clarity colour-settings file.')
    add_display_args(p, 'preview stretch (png/jpg tiles; --rgb uses --stretch only)')
    args = p.parse_args()
    try:
        formats = parse_formats(args.format)
    except ValueError as e:
        p.error(str(e))
    if ((args.name or args.out_dir) and len(args.paths) > 1
            and not (args.rgb or args.color_json)):
        p.error('--name / --out-dir take one PATH')
    kw = dict(order=args.order, width=args.tile_width, quality=args.quality,
              workers=args.workers)
    if args.color_json:
        if args.rgb:
            p.error('--color-json and --rgb: pick one')
        import roman_pixclarity as pc
        img = [f for f in formats if f != 'fits'] or ['png']
        try:
            scheme = pc.ColorScheme.load(args.color_json)
            cands = _hips_candidates(args.paths, rebuild=args.rebuild, **kw)
            roots = pc.match_inputs(scheme, cands)
            # next to the mosaics: the folder holding the first one
            base = os.path.dirname(roots[0][0])
            if pc.is_mosaic_dir(base):
                base = os.path.dirname(base)
            export_color(scheme, roots, out_dir=args.out_dir, name=args.name,
                         fmt=img[0], quality=args.quality,
                         workers=args.workers, base_dir=base)
        except (ValueError, FileNotFoundError, OSError) as e:
            _log(f"color: {e}")
            sys.exit(1)
        return
    if args.rgb:
        if len(args.paths) != 3:
            p.error('--rgb takes three PATHs: blue, green, red')
        img = [f for f in formats if f != 'fits'] or ['png']
        import roman_color
        for ch in ('blue', 'green', 'red'):
            lim = getattr(args, f'{ch}_limits')
            if lim is not None and (lim[0] is not None or lim[1] is not None):
                roman_color.CHANNEL_LIMITS[ch] = tuple(lim)
        try:
            roots = []
            for path in args.paths:
                path = os.path.abspath(os.path.expanduser(path))
                if _is_hips(path):
                    roots.append(path)
                    continue
                from roman_mosaic import MosaicProducts
                mp = MosaicProducts(path)
                h = default_out(mp.root, mp.label)
                if _is_hips(h) and not args.rebuild:
                    _log(f"rgb: reusing {h} (--rebuild to remake it)")
                else:
                    h = export_mosaic(mp, out_dir=h, name=mp.label,
                                      formats=['fits'], **kw)
                roots.append(h)
            # next to the blue input (mosaic folder or HiPS folder)
            base = os.path.dirname(os.path.abspath(
                os.path.expanduser(args.paths[0])).rstrip(os.sep))
            export_rgb(*roots, out_dir=args.out_dir, name=args.name,
                       fmt=img[0], stretch=args.stretch, quality=args.quality,
                       workers=args.workers, base_dir=base)
        except (ValueError, FileNotFoundError, OSError) as e:
            _log(f"rgb: {e}")
            sys.exit(1)
        return
    failed = 0
    for path in args.paths:
        try:
            export_mosaic(path, out_dir=args.out_dir, name=args.name,
                          formats=formats, display=display_from_args(args), **kw)
        except (ValueError, FileNotFoundError, OSError) as e:
            _log(f"{path}: {e}")
            failed += 1
    if failed:
        sys.exit(1)


main = _cli

if __name__ == '__main__':
    _cli()
