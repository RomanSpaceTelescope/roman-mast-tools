"""Deep-zoom export of very large images, for `roman-zoom` and
`roman-mosaic --zoom`.

A full-resolution roman-mosaic is ~28000 x 18000 px (500 Mpx). That is too
big for one PNG: Pillow refuses images above 179 Mpx, web browsers fail to
decode them or run out of memory, and most viewers load the whole image.
Instead, this module cuts the image into a pyramid of 256-px tiles (full
resolution, then 2x, 4x, ... coarser, down to one tile for the whole
image), so a viewer only loads the tiles on screen. One pass writes any of:

    html     <name>_zoom/index.html + tiles/{z}/{x}/{y}.jpg. Open
             index.html in any web browser (double-click; it works from
             disk) or copy the folder to any static web host. Pan and zoom
             down to single pixels, RA/Dec under the cursor, go to a
             position, the first exposure's SCA outlines, colorbar and N/E
             compass. Right-click: "what is this?" (nearest SIMBAD objects,
             links to Aladin Lite / SIMBAD / NED, an Aladin Lite panel on
             the same sky at the image's scale and orientation). Leaflet
             (map viewer, ~40 kB) comes from a CDN, Aladin Lite from CDS.
    mbtiles  <name>.mbtiles: the same tiles in one SQLite file (MBTiles
             1.3, XYZ pyramid with the image in the top-left corner of the
             "world"), for tile servers (tileserver-gl, mbview, ...), QGIS,
             or to hand around as one file.
    tiff     <name>_pyramid.tif: tiled BigTIFF (deflate), the coarser
             levels as reduced-resolution pages (the layout of vips /
             GDAL overviews / Cloud-Optimized GeoTIFF). Opens in QGIS,
             GDAL, vips, QuPath, Fiji. The FITS WCS of the image (row 0 at
             the top) is in the ImageDescription. Needs `tifffile`.

Inputs: a roman-mosaic output folder (read from the full-resolution FITS
tiles, 1024 rows at a time, and stretched with roman-mosaic's display
flags: limits measured on full-resolution pixels), any 2-D FITS image
(stretched the same way; its TAN WCS gives RA/Dec), or an image already
rendered (PNG/JPEG/TIFF from roman-color, roman-fits, roman-phot, ...;
loaded whole). All are shown with FITS row 0 at the bottom, like the PNGs.
Colour: `--rgb` (three mosaics on one grid, roman-color's limits) or
`--color-json` (any number of mosaics coloured with a Pixel Clarity
colour-settings file, `roman_pixclarity`; `ColorMosaicSource`).

Memory: besides the input strip, only the half-resolution level stays in
RAM (8 bits per pixel: ~130 MB for a full-field mosaic, x3 for RGB).
"""

from __future__ import annotations

import base64
import io
import json
import math
import os
import shutil
import sqlite3
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from astropy.io import fits

from roman_mast import _log

TILE = 256
STRIP_TILES = 4                 # full-resolution rows per read: 4 tiles
HALF_IN_RAM = 1_500_000_000     # bytes; bigger half levels go to TMPDIR
BG = 26                         # roman_color._GRAY_BG, '#1a1a1a'
FORMATS = ('html', 'mbtiles', 'tiff')
LEAFLET = 'https://unpkg.com/leaflet@1.9.4/dist'
# "What is this?" in the html viewer: Aladin Lite (CDS, loaded only when
# the preview is opened) and SIMBAD's TAP service (both answer file:// pages).
ALADIN_JS = 'https://aladin.cds.unistra.fr/AladinLite/api/v3/3.8.2/aladin.js'
SIMBAD_TAP = 'https://simbad.cds.unistra.fr/simbad/sim-tap/sync'
SIMBAD_HIPS = 'https://hipscat.cds.unistra.fr/HiPSCatService/Simbad'
ALADIN_SURVEYS = (      # HiPS id, menu label; the first is the default
    ('CDS/P/DSS2/color', 'DSS2 colour'),
    ('CDS/P/2MASS/color', '2MASS JHK'),
    ('CDS/P/PanSTARRS/DR1/color-z-zg-g', 'Pan-STARRS DR1 (dec > -30)'),
    ('CDS/P/DESI-Legacy-Surveys/DR10/color', 'Legacy Surveys DR10'),
    ('CDS/P/unWISE/color-W2-W1W2-W1', 'unWISE W1/W2'),
)


# ---------------------------------------------------------------------------
# Inputs: width, height, bands and read(r0, r1) -> uint8 display rows
# (row 0 = top of the picture = the last FITS row)
# ---------------------------------------------------------------------------

class _Stretched:
    """Shared part of the FITS-backed inputs: float rows -> uint8 with
    roman-mosaic's display limits."""
    bands = 1

    def _set_stretch(self, sample, display):
        from roman_mosaic import _display, _stretch
        self.display = _display(display)
        self.lo, self.hi, self.sky, self.rms = _stretch(sample, display)
        _log(f"{self.name}: stretch sky={self.sky:.4g} rms={self.rms:.4g} → "
             f"[{self.lo:.4g}, {self.hi:.4g}] {self.unit} "
             f"({self.display['stretch']}, full-resolution pixels)")

    def _to_uint8(self, sci):
        from roman_color import _asinh_scale
        out = (255 * _asinh_scale(sci, self.lo, self.hi,
                                  self.display['stretch']) + 0.5).astype(np.uint8)
        out[~np.isfinite(sci)] = BG
        return out

    def colorbar(self):
        return _colorbar_png(self.lo, self.hi, self.unit, self.display['stretch'])


class MosaicSource(_Stretched):
    """A roman-mosaic folder (MosaicProducts), whole or a --near box, at
    full resolution from its FITS tiles."""

    def __init__(self, path, *, near=None, radius_arcmin=0.0,
                 clip_to_scas=False, display=None):
        from roman_mosaic import MosaicProducts, unit_label
        # not isinstance: under `python -m roman_mosaic` its classes live in
        # __main__, a second copy of the module
        mp = (MosaicProducts(path) if isinstance(path, (str, os.PathLike))
              else path)
        if not mp.has_pixels:
            raise ValueError(f"{mp.root}: no full-resolution tiles (made with "
                             f"--tile-size 0?); export its binned FITS instead")
        self.mp = mp
        self.box = (mp.box_near(near[0], near[1], radius_arcmin)
                    if near is not None else mp.whole())
        x0, x1, y0, y1 = self.box
        self.width, self.height = x1 - x0, y1 - y0
        self.clip = bool(clip_to_scas)
        if self.clip:
            mp.outline(min(mp.footprint) if mp.footprint else 1)  # raises if none
        bits = [mp.label]
        if near is not None:
            bits.append(f'near{near[0]:.4f}{near[1]:+.4f}')
        if self.clip:
            bits.append('scas')
        self.name = '_'.join(bits)
        self.out_dir = mp.root
        self.unit = unit_label(mp.units, mp.sky, mp.sky0)
        self.title = mp.title(1, self.box).replace('shown binned x1',
                                                   'zoom to full resolution')
        self.wcs = mp.grid.wcs
        self._set_stretch(self._sample(), display)

    def _sample(self, n=2_000_000):
        """Full-resolution pixels on a regular sub-grid of the box (no block
        averaging, so the rms is the per-pixel noise the tiles show)."""
        step = max(1, int(math.sqrt(self.width * self.height / n)))
        return self.mp.sample(self.box, step)

    def read(self, r0, r1):
        x0, x1, _, y1 = self.box
        box = (x0, x1, y1 - r1, y1 - r0)
        sci, _ = self.mp.load(1, box)
        if self.clip:
            sci[~self.mp.outline_mask(sci.shape, 1, box)] = np.nan
        return self._to_uint8(np.flipud(sci))

    def to_grid(self):
        """(x0, y1): grid x = x0 + u − 0.5, y = y1 − 0.5 − v for display
        coordinates (u, v) (pixel edges, v down from the top)."""
        return self.box[0], self.box[3]

    def outlines(self):
        """{sca: (u, v)} of the first exposure's SCAs in display coords."""
        x0, y1 = self.to_grid()
        return {sca: ([x - x0 + 0.5 for x in xs], [y1 - 0.5 - y for y in ys])
                for sca, (xs, ys) in sorted(self.mp.footprint.items())}


class RGBMosaicSource:
    """Three roman-mosaic folders on the same grid (`roman-mosaic
    --grid-from` one grid file) as one RGB picture, at full resolution with
    no resampling: pixel (x, y) of each channel is the same sky. Stretch =
    roman-color's per-channel limits (sky − LOW_SIGMA·rms to sky +
    GAIN_SIGMA·rms, or --red/green/blue-limits) from full-resolution
    pixels, with `stretch` (asinh by default, as roman-color). A residual whole-pixel offset of green and red against blue is
    measured once by cross-correlation and applied (`shift`). Pixels
    missing in any channel are left background."""
    bands = 3
    CHANNELS = ('blue', 'green', 'red')

    def __init__(self, blue, green, red, *, near=None, radius_arcmin=0.0,
                 shift=True, stretch='asinh'):
        from roman_mosaic import MosaicProducts
        self.stretch = stretch
        self.mps = {ch: MosaicProducts(p) for ch, p in
                    zip(self.CHANNELS, (blue, green, red))}
        ref = self.mp = self.mps['blue']
        for ch, mp in self.mps.items():
            if not mp.has_pixels:
                raise ValueError(f"{mp.root}: no full-resolution tiles")
            if not _same_grid(ref.grid, mp.grid):
                raise ValueError(
                    f"{ch} ({mp.label}) is not on the blue mosaic's grid: make "
                    f"the three with roman-mosaic --grid-from the same "
                    f"--write-grid file (or use roman-color --*-mosaic, "
                    f"which resamples, for binned PNGs)")
        self.box = (ref.box_near(near[0], near[1], radius_arcmin)
                    if near is not None else ref.whole())
        x0, x1, y0, y1 = self.box
        self.width, self.height = x1 - x0, y1 - y0
        self.shifts = {ch: (0, 0) for ch in self.CHANNELS}
        if shift:
            for ch in ('green', 'red'):
                self.shifts[ch] = self._measure_shift(ch)
        self._set_limits()
        from roman_color import _mosaic_rgb_name
        self.name = _mosaic_rgb_name(self.mps)[:-len('.png')]
        if near is not None:
            self.name += f'_near{near[0]:.4f}{near[1]:+.4f}'
        self.out_dir = os.path.dirname(ref.root)
        lines = ['RGB composite  (one grid)']
        for ch, tag in (('red', 'R'), ('green', 'G'), ('blue', 'B')):
            m = self.mps[ch]
            lo, hi = self.limits[ch]
            lines.append(f'{tag}: {m.label}  {m.filter}  {m.n_exposures()} exp'
                         f'  [{lo:.3g}, {hi:.3g}] {m.units}')
        lines += ref.title(1, self.box).replace(
            'shown binned x1', 'zoom to full resolution').split('\n')[1:]
        self.title = '\n'.join(lines)
        self.wcs = ref.grid.wcs

    def _measure_shift(self, ch, size=2048):
        """(dy, dx) whole grid pixels to add to `ch`'s coordinates, from
        the central `size` px of the first exposure's middle SCA."""
        from roman_color import _mosaic_shift
        ref = self.mp
        fp = ref.footprint
        if fp:
            cx = np.mean([np.mean(x) for x, _ in fp.values()])
            cy = np.mean([np.mean(y) for _, y in fp.values()])
        else:
            cx, cy = ref.grid.nx / 2.0, ref.grid.ny / 2.0
        h = size // 2
        box = (max(0, int(cx) - h), min(ref.grid.nx, int(cx) + h),
               max(0, int(cy) - h), min(ref.grid.ny, int(cy) + h))
        a, _ = ref.load(1, box)
        b, _ = self.mps[ch].load(1, box)
        dy, dx = _mosaic_shift(a, b, size=size)
        _log(f"rgb: {ch} offset vs blue (dy, dx) = ({dy:+.0f}, {dx:+.0f}) px")
        return int(round(dy)), int(round(dx))

    def _set_limits(self, n=2_000_000):
        from astropy.stats import sigma_clipped_stats
        from roman_color import _channel_limits
        step = max(1, int(math.sqrt(self.width * self.height / n)))
        self.limits = {}
        for ch, mp in self.mps.items():
            d = mp.sample(self.box, step)
            med, std = (sigma_clipped_stats(d)[1:] if d.size else (0.0, 1.0))
            self.limits[ch] = _channel_limits(ch, med, std, tag='zoom ')

    def read(self, r0, r1):
        from roman_color import _asinh_scale
        x0, x1, _, y1 = self.box
        out = np.empty((r1 - r0, x1 - x0, 3), np.uint8)
        keep = None
        for k, ch in enumerate(('red', 'green', 'blue')):
            dy, dx = self.shifts[ch]
            # value at p = the channel at p − shift
            sci, _ = self.mps[ch].load(1, (x0 - dx, x1 - dx,
                                           y1 - r1 - dy, y1 - r0 - dy))
            sci = np.flipud(sci)
            ok = np.isfinite(sci)
            keep = ok if keep is None else keep & ok
            lo, hi = self.limits[ch]
            out[..., k] = (255 * _asinh_scale(sci, lo, hi, self.stretch) + 0.5)
        out[~keep] = BG
        return out

    def colorbar(self):
        return None

    def to_grid(self):
        return self.box[0], self.box[3]

    def outlines(self):
        x0, y1 = self.to_grid()
        return {sca: ([x - x0 + 0.5 for x in xs], [y1 - 0.5 - y for y in ys])
                for sca, (xs, ys) in sorted(self.mp.footprint.items())}


def _mosaic_candidates(paths):
    """(keys, filter, MosaicProducts) for every roman-mosaic folder in
    `paths`: mosaic folders, HiPS folders inside one (`<mosaic>/<label>_hips`,
    as roman-mosaic / roman-hips write them) or folders holding mosaics."""
    from roman_mosaic import MosaicProducts
    import roman_pixclarity as pc
    is_mosaic = pc.is_mosaic_dir

    def wanted(p):
        return is_mosaic(p) or (
            os.path.isfile(os.path.join(p, 'properties'))
            and is_mosaic(os.path.dirname(p)))
    out, seen = [], set()
    for p in pc.subdirs_or_self(paths, wanted):
        keys = [os.path.basename(p)]
        if not is_mosaic(p):                 # a HiPS folder: its mosaic
            p = os.path.dirname(p)
        if p in seen:
            continue
        seen.add(p)
        mp = MosaicProducts(p)
        keys = [mp.label, os.path.basename(p), f'{mp.label}_hips'] + keys
        out.append((keys, mp.filter, mp))
    return out


class _OnGrid:
    """Full-resolution pixels of mosaic `mp` on the grid `ref` (`MosaicGrid`).
    Same grid: read as is. Otherwise normalized bilinear resampling through
    the two TAN WCSs (the pixel mapping computed every `NODE` px and
    interpolated in between: < 1e-4 px off for TAN to TAN), NaN where `mp`
    has no data. Values are surface brightness, so no flux rescaling."""
    NODE = 32
    ROWS = 256              # resampled rows per pass (bounds the memory)

    def __init__(self, mp, ref):
        self.mp, self.ref = mp, ref
        self.same = _same_grid(ref, mp.grid)

    def load(self, x0, x1, y0, y1):
        if self.same:
            return self.mp.load(1, (x0, x1, y0, y1), quiet=True)[0]
        out = np.full((y1 - y0, x1 - x0), np.nan, np.float32)
        for r0 in range(y0, y1, self.ROWS):
            r1 = min(r0 + self.ROWS, y1)
            out[r0 - y0:r1 - y0] = self._resample(x0, x1, r0, r1)
        return out

    def _resample(self, x0, x1, y0, y1):
        from scipy.ndimage import map_coordinates
        n = self.NODE
        nx = np.r_[np.arange(x0, x1, n), x1 - 1].astype(np.float64)
        ny = np.r_[np.arange(y0, y1, n), y1 - 1].astype(np.float64)
        gx, gy = np.meshgrid(nx, ny)
        sx, sy = self.mp.grid.to_pixel(*self.ref.wcs.wcs_pix2world(gx, gy, 0))
        out = np.full((y1 - y0, x1 - x0), np.nan, np.float32)
        g = self.mp.grid
        if not (np.isfinite(sx).all() and np.isfinite(sy).all()):
            return out
        bx = (max(0, int(np.floor(sx.min())) - 2),
              min(g.nx, int(np.ceil(sx.max())) + 3),
              max(0, int(np.floor(sy.min())) - 2),
              min(g.ny, int(np.ceil(sy.max())) + 3))
        if bx[1] - bx[0] < 2 or bx[3] - bx[2] < 2:
            return out
        src = self.mp.load(1, bx, quiet=True)[0]
        valid = np.isfinite(src).astype(np.float32)
        src = np.where(valid > 0, src, 0.0).astype(np.float32)
        # node index of every output pixel, then the source pixel there
        u = np.interp(np.arange(x0, x1), nx, np.arange(len(nx)))
        v = np.interp(np.arange(y0, y1), ny, np.arange(len(ny)))
        vv, uu = np.meshgrid(v, u, indexing='ij')
        px = map_coordinates(sx, [vv, uu], order=1) - bx[0]
        py = map_coordinates(sy, [vv, uu], order=1) - bx[2]
        w = map_coordinates(valid, [py, px], order=1, cval=0.0)
        val = map_coordinates(src, [py, px], order=1, cval=0.0)
        with np.errstate(divide='ignore', invalid='ignore'):
            out[:] = np.where(w >= 0.5, val / w, np.nan)
        return out


class ColorMosaicSource:
    """Any number of roman-mosaic folders coloured with a Pixel Clarity
    colour-settings file (`roman_pixclarity.ColorScheme`): each channel of
    the file is found among `paths` by its folder name (`<label>_hips`, the
    HiPS Pixel Clarity opened) or its filter, and drawn on one grid at full
    resolution. Mosaics made on one grid (`roman-mosaic --write-grid` /
    `--grid-from`) are read pixel for pixel; others are resampled onto the
    grid of the largest one through their WCS. No cross-correlation shift:
    the HiPS Pixel Clarity showed are placed by WCS alone too."""
    bands = 3
    MAX_PIX = 2_000_000          # pixels rendered at a time (float64 work)

    def __init__(self, scheme, paths, *, near=None, radius_arcmin=0.0):
        import roman_pixclarity as pc
        self.scheme = (scheme if isinstance(scheme, pc.ColorScheme)
                       else pc.ColorScheme.load(scheme))
        _log(self.scheme.describe())
        cands = _mosaic_candidates(paths)
        per_ch = pc.match_inputs(self.scheme, cands)
        mps = []
        for objs in per_ch:
            for mp in objs:
                if not mp.has_pixels:
                    raise ValueError(f"{mp.root}: no full-resolution tiles")
                if all(mp is not m for m in mps):
                    mps.append(mp)
        ref = self.mp = max(mps, key=lambda m: m.grid.npix)
        self.on = {id(m): _OnGrid(m, ref.grid) for m in mps}
        self.inputs = [[self.on[id(m)] for m in objs] for objs in per_ch]
        for m in mps:
            _log(f"color: {m.label} ({m.filter}): "
                 + ('reference grid' if m is ref else
                    'same grid' if self.on[id(m)].same else
                    f'resampled onto {ref.label}\'s grid'))
        self.box = (ref.box_near(near[0], near[1], radius_arcmin)
                    if near is not None else ref.whole())
        x0, x1, y0, y1 = self.box
        self.width, self.height = x1 - x0, y1 - y0
        filters = [ch.filter for ch in self.scheme.channels]
        self.name = pc.default_name(self.scheme, filters)
        if near is not None:
            self.name += f'_near{near[0]:.4f}{near[1]:+.4f}'
        self.out_dir = os.path.dirname(ref.root)
        lines = [f'Pixel Clarity colour  ({os.path.basename(self.scheme.path or "")})']
        for ch, objs in zip(self.scheme.channels, per_ch):
            lines.append(f'{ch.color}: ' + ' + '.join(
                f'{m.label} {m.filter} {m.n_exposures()} exp' for m in objs)
                + f'  [{ch.lo:.3g}, {ch.hi:.3g}] {ref.units} {ch.stretch_name}')
        lines += ref.title(1, self.box).replace(
            'shown binned x1', 'zoom to full resolution').split('\n')[1:]
        self.title = '\n'.join(lines)
        self.wcs = ref.grid.wcs

    def read(self, r0, r1):
        x0, x1, _, y1 = self.box
        gy0, gy1 = y1 - r1, y1 - r0
        pix = [[np.flipud(o.load(x0, x1, gy0, gy1)) for o in objs]
               for objs in self.inputs]
        out = np.empty((r1 - r0, x1 - x0, 3), np.uint8)
        step = max(1, self.MAX_PIX // max(1, x1 - x0))
        for a in range(0, r1 - r0, step):
            b = min(a + step, r1 - r0)
            rgb, ok = self.scheme.render([[p[a:b] for p in ps] for ps in pix])
            rgb[~ok] = BG
            out[a:b] = rgb
        return out

    def colorbar(self):
        return None

    def to_grid(self):
        return self.box[0], self.box[3]

    def outlines(self):
        x0, y1 = self.to_grid()
        return {sca: ([x - x0 + 0.5 for x in xs], [y1 - 0.5 - y for y in ys])
                for sca, (xs, ys) in sorted(self.mp.footprint.items())}

    def tiff_meta(self):
        return {'pixel_clarity': self.scheme.raw}


def _same_grid(a, b) -> bool:
    wa, wb = a.wcs.wcs, b.wcs.wcs
    return (a.nx == b.nx and a.ny == b.ny
            and np.allclose(wa.crval, wb.crval, rtol=0, atol=1e-9)
            and np.allclose(wa.crpix, wb.crpix, rtol=0, atol=1e-6)
            and np.allclose(a.wcs.pixel_scale_matrix, b.wcs.pixel_scale_matrix,
                            rtol=1e-9, atol=0))


class FitsSource(_Stretched):
    """A 2-D FITS image (first HDU with 2-D data, or `hdu`)."""

    def __init__(self, path, *, hdu=None, display=None):
        from astropy.wcs import WCS
        self.hdul = fits.open(path, memmap=True)
        ext = hdu
        if ext is None:
            ext = next((k for k, h in enumerate(self.hdul)
                        if h.is_image and h.data is not None
                        and np.squeeze(h.data).ndim == 2), None)
            if ext is None:
                raise ValueError(f"{path}: no 2-D image HDU")
        elif str(ext).isdigit():
            ext = int(ext)
        h = self.hdul[ext]
        self.data = h.data
        while self.data.ndim > 2 and self.data.shape[0] == 1:
            self.data = self.data[0]
        if self.data.ndim != 2:
            raise ValueError(f"{path}[{ext}]: data are {self.data.ndim}-D")
        self.height, self.width = self.data.shape
        hdr = h.header
        self.name = os.path.basename(path).split('.fits')[0]
        self.out_dir = os.path.dirname(os.path.abspath(path))
        self.unit = str(hdr.get('BUNIT', self.hdul[0].header.get('BUNIT', '')))
        self.wcs = None
        try:
            w = WCS(hdr, naxis=2)
            if w.has_celestial and all(c.split('-')[-1] == 'TAN'
                                       or c.endswith('TAN-SIP')
                                       for c in w.wcs.ctype):
                self.wcs = w
        except Exception:
            pass
        bits = [os.path.basename(path)]
        for k in ('FILTER', 'OPT_ELEM'):
            v = hdr.get(k, self.hdul[0].header.get(k))
            if v:
                bits.append(str(v))
                break
        bits.append(f'{self.width}x{self.height} px')
        self.title = '  |  '.join(bits)
        step = max(1, int(math.sqrt(self.width * self.height / 2_000_000)))
        sample = np.asarray(self.data[::step, ::step], dtype=np.float32)
        self._set_stretch(sample[np.isfinite(sample)], display)

    def read(self, r0, r1):
        rows = np.asarray(self.data[self.height - r1:self.height - r0],
                          dtype=np.float32)
        return self._to_uint8(np.flipud(rows))

    def to_grid(self):
        return 0, self.height

    def outlines(self):
        return {}


class ImageSource:
    """An image already rendered (PNG, JPEG, TIFF, ...), loaded whole."""

    def __init__(self, path):
        from PIL import Image
        limit = Image.MAX_IMAGE_PIXELS
        Image.MAX_IMAGE_PIXELS = None       # big on purpose
        try:
            im = Image.open(path)
            mode = 'L' if im.mode in ('L', 'LA', '1') else 'RGB'
            if im.mode != mode:
                im = im.convert(mode)
            self.img = np.asarray(im)
            del im
        finally:
            Image.MAX_IMAGE_PIXELS = limit
        self.height, self.width = self.img.shape[:2]
        self.bands = 1 if self.img.ndim == 2 else 3
        self.name = os.path.splitext(os.path.basename(path))[0]
        self.out_dir = os.path.dirname(os.path.abspath(path))
        self.title = f'{os.path.basename(path)}  |  {self.width}x{self.height} px'
        self.wcs = None

    def read(self, r0, r1):
        return self.img[r0:r1]

    def colorbar(self):
        return None

    def to_grid(self):
        return 0, self.height

    def outlines(self):
        return {}


def open_source(path, *, near=None, radius_arcmin=0.0, clip_to_scas=False,
                display=None, hdu=None):
    """MosaicSource for a roman-mosaic folder (or its tiles/), FitsSource
    for a .fits/.fits.fz/.fit file, ImageSource otherwise."""
    p = os.path.abspath(os.path.expanduser(path))
    low = p.lower()
    if os.path.isdir(p):
        return MosaicSource(p, near=near, radius_arcmin=radius_arcmin,
                            clip_to_scas=clip_to_scas, display=display)
    if near is not None or clip_to_scas:
        raise ValueError(f"{path}: --near / --clip-to-scas need a roman-mosaic folder")
    if low.endswith(('.fits', '.fits.fz', '.fit', '.fts', '.fits.gz')):
        return FitsSource(p, hdu=hdu, display=display)
    return ImageSource(p)


# ---------------------------------------------------------------------------
# Legend images (base64 PNG in the HTML)
# ---------------------------------------------------------------------------

def _png_uri(im) -> str:
    buf = io.BytesIO()
    im.save(buf, 'PNG')
    return 'data:image/png;base64,' + base64.b64encode(buf.getvalue()).decode()


def _crop_to_content(im, pad=6):
    a = np.asarray(im)
    ys, xs = np.nonzero(a != BG)
    if ys.size == 0:
        return im
    return im.crop((max(xs.min() - pad, 0), max(ys.min() - pad, 0),
                    min(xs.max() + pad + 1, im.width),
                    min(ys.max() + pad + 1, im.height)))


def _colorbar_png(lo, hi, unit, stretch) -> str:
    """roman-color's PNG colorbar, alone on a small image."""
    from PIL import Image, ImageDraw
    from roman_color import _draw_colorbar
    im = Image.new('L', (440, 150), BG)
    draw = ImageDraw.Draw(im)
    _draw_colorbar(im, draw, lo, hi, unit, x0=40, y0=8, width=360, fs=14,
                   stretch=stretch)
    return _png_uri(_crop_to_content(im))


def _compass_png(cd) -> str:
    """roman-mosaic's N/E compass (picture row 0 = top, FITS row 0 at the
    bottom) for the pixel scale matrix `cd`."""
    from PIL import Image, ImageDraw
    from roman_mosaic import _compass
    im = Image.new('L', (120, 120), BG)
    _compass(ImageDraw.Draw(im), cd, 60, 60, 32, 15)
    return _png_uri(_crop_to_content(im))


# ---------------------------------------------------------------------------
# Tile sinks
# ---------------------------------------------------------------------------

class _DirSink:
    """tiles/{z}/{x}/{y}.ext (XYZ: y down from the top)."""

    def __init__(self, root, ext):
        self.root, self.ext, self.made = root, ext, set()

    def put(self, z, x, y, data):
        d = os.path.join(self.root, str(z), str(x))
        if d not in self.made:
            os.makedirs(d, exist_ok=True)
            self.made.add(d)
        with open(os.path.join(d, f'{y}.{self.ext}'), 'wb') as f:
            f.write(data)

    def close(self):
        pass


class _MBTilesSink:
    """MBTiles 1.3 (SQLite; TMS rows: y up from the bottom of the world)."""

    def __init__(self, path, metadata):
        if os.path.exists(path):
            os.remove(path)
        self.db = sqlite3.connect(path)
        self.db.executescript(
            'CREATE TABLE metadata (name text, value text);'
            'CREATE TABLE tiles (zoom_level integer, tile_column integer, '
            'tile_row integer, tile_data blob);'
            'CREATE UNIQUE INDEX tile_index on tiles '
            '(zoom_level, tile_column, tile_row);')
        self.db.executemany('INSERT INTO metadata VALUES (?, ?)',
                            [(k, str(v)) for k, v in metadata.items()])

    def put(self, z, x, y, data):
        self.db.execute('INSERT INTO tiles VALUES (?, ?, ?, ?)',
                        (z, x, (1 << z) - 1 - y, sqlite3.Binary(data)))

    def close(self):
        self.db.commit()
        self.db.close()


def _mbtiles_metadata(name, title, w, h, zmax, ext):
    """MBTiles metadata; `bounds` = where the picture sits on the Web
    Mercator world, which is 2^zmax tiles wide at full resolution."""
    world = TILE * (1 << zmax)

    def lon(x):
        return x / world * 360.0 - 180.0

    def lat(y):
        return math.degrees(math.atan(math.sinh(math.pi * (1 - 2 * y / world))))

    b = (lon(0), lat(h), lon(w), lat(0))
    return dict(name=name, format=ext, type='baselayer', version='1.3',
                minzoom=0, maxzoom=zmax,
                bounds=','.join(f'{v:.6f}' for v in b),
                center=f'{(b[0] + b[2]) / 2:.6f},{(b[1] + b[3]) / 2:.6f},'
                       f'{max(zmax - 3, 0)}',
                description=title.replace('\n', ' | '),
                attribution='roman-zoom (roman-mast-tools)')


# ---------------------------------------------------------------------------
# The pyramid
# ---------------------------------------------------------------------------

def n_levels(w, h, tile=TILE) -> int:
    """Highest zoom level: at 0 the whole picture fits in one tile, each
    level doubles the size, the last one is full resolution."""
    return max(0, math.ceil(math.log2(max(w, h) / tile)))


def _down2(a):
    """2x2 block mean of an even-sized uint8 picture, rounded."""
    s = (a[0::2, 0::2].astype(np.uint16) + a[1::2, 0::2] + a[0::2, 1::2]
         + a[1::2, 1::2])
    return ((s + 2) >> 2).astype(np.uint8)


def _padded(a, nty, ntx):
    """`a` padded with BG to nty x ntx tiles."""
    if a.shape[0] == nty * TILE and a.shape[1] == ntx * TILE:
        return a
    out = np.full((nty * TILE, ntx * TILE) + a.shape[2:], BG, np.uint8)
    out[:a.shape[0], :a.shape[1]] = a[:nty * TILE, :ntx * TILE]
    return out


def _encoder(fmt, quality):
    from PIL import Image

    def enc(t):
        buf = io.BytesIO()
        im = Image.fromarray(np.ascontiguousarray(t))
        if fmt == 'png':
            im.save(buf, 'PNG')
        else:
            im.save(buf, 'JPEG', quality=quality)
        return buf.getvalue()
    return enc


class _Writer:
    """Encodes every tile of each level array in threads and hands them to
    the sinks (empty ones too: a missing tile is a 404 on a web server)."""

    def __init__(self, sinks, fmt, quality, workers):
        self.sinks = sinks
        self.enc = _encoder(fmt, quality)
        self.pool = ThreadPoolExecutor(max(1, workers)) if sinks else None
        self.n = self.bytes = 0

    def level(self, a, z, ty0=0):
        if not self.sinks:
            return
        jobs = []
        for ty in range(a.shape[0] // TILE):
            for tx in range(a.shape[1] // TILE):
                jobs.append((tx, ty0 + ty,
                             a[ty * TILE:(ty + 1) * TILE, tx * TILE:(tx + 1) * TILE]))
        for (tx, ty, _), data in zip(jobs, self.pool.map(lambda j: self.enc(j[2]),
                                                          jobs)):
            for s in self.sinks:
                s.put(z, tx, ty, data)
            self.n += 1
            self.bytes += len(data)

    def close(self):
        if self.pool:
            self.pool.shutdown()
        for s in self.sinks:
            s.close()


def build_pyramid(src, writer, *, tiff=None, tiff_desc=''):
    """Write every level of `src` through `writer` (and to the BigTIFF
    `tiff`). Full resolution is read STRIP_TILES tiles of rows at a time;
    the half-resolution level is kept in RAM and halved again from there."""
    w, h, zmax = src.width, src.height, n_levels(src.width, src.height)
    ntx, nty = math.ceil(w / TILE), math.ceil(h / TILE)
    nx2, ny2 = math.ceil(ntx / 2), math.ceil(nty / 2)
    shape = () if src.bands == 1 else (src.bands,)
    half_shape = (ny2 * TILE, nx2 * TILE) + shape
    half_tmp = None
    if np.prod(half_shape) > HALF_IN_RAM:
        # A 12 Gpx mosaic's half level is 3 GB (9 GB in colour): on disk.
        import tempfile
        half_tmp = tempfile.mkdtemp(prefix='roman_zoom_')
        half = np.lib.format.open_memmap(os.path.join(half_tmp, 'half.npy'),
                                         mode='w+', dtype=np.uint8,
                                         shape=half_shape)
        for r in range(0, half_shape[0], 4096):
            half[r:r + 4096] = BG
    else:
        half = np.full(half_shape, BG, np.uint8)
    strip = STRIP_TILES * TILE

    def full_res():
        """Strips of the full-resolution level, padded to whole tiles;
        tiles go to the writer, tile rows to the TIFF, halves to `half`."""
        for r0 in range(0, nty * TILE, strip):
            r1 = min(r0 + strip, nty * TILE)
            a = np.full((r1 - r0, ntx * TILE) + shape, BG, np.uint8)
            a[:min(r1, h) - r0, :w] = src.read(r0, min(r1, h))
            writer.level(a, zmax, ty0=r0 // TILE)
            if zmax > 0:
                half[r0 // 2:r1 // 2, :ntx * TILE // 2] = _down2(a)
            _log(f"{src.name}: full resolution rows {r0}-{min(r1, h)} of {h}"
                 f" ({writer.n} tiles so far)")
            for ty in range((r1 - r0) // TILE):
                for tx in range(ntx):
                    yield a[ty * TILE:(ty + 1) * TILE, tx * TILE:(tx + 1) * TILE]

    tw = None
    if tiff:
        import tifffile
        tw = tifffile.TiffWriter(tiff, bigtiff=True)
        topts = dict(tile=(TILE, TILE), compression='zlib', metadata=None,
                     photometric='minisblack' if src.bands == 1 else 'rgb')
        tw.write(full_res(), shape=(h, w) + shape, dtype=np.uint8,
                 description=tiff_desc, **topts)
    else:
        for _ in full_res():
            pass
    a, z = half, zmax - 1
    while z >= 0:
        if isinstance(a, np.memmap):
            _level_in_strips(writer, a, z)
        else:
            writer.level(a, z)
        if tw is not None:
            k = 1 << (zmax - z)
            tw.write(np.ascontiguousarray(a[:math.ceil(h / k), :math.ceil(w / k)]),
                     subfiletype=1, **topts)
        if z > 0:
            nty_z, ntx_z = a.shape[0] // TILE, a.shape[1] // TILE
            if isinstance(a, np.memmap):
                d = np.empty((a.shape[0] // 2, a.shape[1] // 2) + a.shape[2:],
                             np.uint8)
                for r in range(0, a.shape[0], 4096):
                    d[r // 2:(r + 4096) // 2] = _down2(np.asarray(a[r:r + 4096]))
            else:
                d = _down2(a)
            a = _padded(d, math.ceil(nty_z / 2), math.ceil(ntx_z / 2))
        z -= 1
    if tw is not None:
        tw.close()
    if half_tmp:
        del a, half
        shutil.rmtree(half_tmp, ignore_errors=True)
    return zmax


def _level_in_strips(writer, a, z, rows=STRIP_TILES * TILE):
    """writer.level for a level on disk, a strip of tile rows at a time."""
    for r0 in range(0, a.shape[0], rows):
        writer.level(np.asarray(a[r0:r0 + rows]), z, ty0=r0 // TILE)


# ---------------------------------------------------------------------------
# WCS helpers
# ---------------------------------------------------------------------------

def _wcs_json(w):
    """TAN (+ SIP A/B as [p, q, coef] terms) for the viewer's RA/Dec."""
    if w is None:
        return None

    def terms(m):
        return [[int(i), int(j), float(m[i, j])]
                for i, j in zip(*np.nonzero(m))]
    sip = getattr(w, 'sip', None)
    return dict(crpix=[float(v) for v in w.wcs.crpix],
                crval=[float(v) for v in w.wcs.crval],
                cd=[[float(v) for v in row] for row in w.pixel_scale_matrix],
                a=terms(sip.a) if sip is not None else [],
                b=terms(sip.b) if sip is not None else [])


def picture_wcs(w, x0, y1):
    """FITS WCS of the exported picture (row 0 at the top, 1-based), from
    the grid WCS `w` and the grid offset (x0, y1) of `to_grid()`."""
    from astropy.wcs import WCS
    out = WCS(naxis=2)
    out.wcs.ctype = [c.replace('-SIP', '') for c in w.wcs.ctype]
    out.wcs.crval = list(w.wcs.crval)
    out.wcs.cunit = ['deg', 'deg']
    cd = np.array(w.pixel_scale_matrix)
    cd[:, 1] *= -1                      # picture rows run down
    out.wcs.cd = cd
    # Picture pixel i (1-based) = grid FITS x − x0; row j = y1 + 1 − grid y.
    out.wcs.crpix = [w.wcs.crpix[0] - x0, y1 + 1 - w.wcs.crpix[1]]
    return out


# ---------------------------------------------------------------------------
# The HTML viewer
# ---------------------------------------------------------------------------

_HTML = r"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>__TITLE__</title>
<link rel="stylesheet" href="__LEAFLET__/leaflet.css">
<script src="__LEAFLET__/leaflet.js"></script>
<style>
html, body, #map { height: 100%; margin: 0; background: #1a1a1a; }
body { display: flex; }
#map { flex: 1 1 auto; min-width: 0; }
.leaflet-container { background: #1a1a1a; font: 12px/1.35 "DejaVu Sans", Arial, sans-serif; }
.leaflet-tile { image-rendering: pixelated; }
.rz { background: rgba(0, 0, 0, 0.7); color: #ddd; padding: 5px 8px; border-radius: 4px; }
.rz-title { white-space: pre; text-align: center; font-size: 13px; }
.rz-coords { font-family: "DejaVu Sans Mono", Menlo, monospace; white-space: pre; min-width: 22em; }
.rz-goto input { width: 17em; background: #222; color: #eee; border: 1px solid #555; }
.rz-goto button { background: #333; color: #eee; border: 1px solid #555; }
.rz-legend { background: #1a1a1a; }
.rz-legend img { display: block; margin: 2px auto; }
.rz-sca { background: none; border: none; box-shadow: none; color: #9cf; font-weight: bold; }
.rz-sca::before { display: none; }
.rz-pop .leaflet-popup-content-wrapper, .rz-pop .leaflet-popup-tip { background: rgba(20, 20, 20, 0.92); color: #ddd; }
.rz-pop a, #al-bar a { color: #9cf; }
.rz-pop .leaflet-popup-content { margin: 8px 10px; }
.rz-what .pos { font-family: "DejaVu Sans Mono", Menlo, monospace; white-space: pre; }
.rz-what table { border-collapse: collapse; margin: 3px 0 5px; }
.rz-what td { padding: 1px 8px 1px 0; white-space: nowrap; }
.rz-what td.num { text-align: right; color: #aaa; }
.rz-what .res { margin-top: 4px; }
.rz-what .links { margin-top: 4px; }
.rz-what .links > * { margin-right: 9px; }
.rz-what button, #al-bar button, #al-bar select { background: #333; color: #eee; border: 1px solid #555; }
#al-panel { display: none; flex: 0 0 40%; min-width: 320px; flex-direction: column; background: #111; border-left: 1px solid #444; }
#al-panel.open { display: flex; }
#al-bar { display: flex; flex-wrap: wrap; gap: 4px 10px; align-items: center; padding: 4px 6px; color: #ddd; font: 12px/1.35 "DejaVu Sans", Arial, sans-serif; }
#al-bar select { max-width: 13em; }
#al-bar .x { margin-left: auto; }
#al { flex: 1 1 auto; position: relative; color: #ddd; font: 12px/1.35 "DejaVu Sans", Arial, sans-serif; }
</style></head>
<body><div id="map"></div>
<div id="al-panel"><div id="al-bar"><b>Aladin Lite</b>
<select id="al-survey" title="background survey"></select>
<label title="move with the image view"><input type="checkbox" id="al-follow" checked> follow</label>
<label title="turn and mirror the sky as in the image (off: north up, east left)"><input type="checkbox" id="al-orient" checked> same orientation</label>
<a id="al-tab" target="_blank" rel="noopener" href="#">new tab &#8599;</a>
<button class="x" id="al-close" title="close">&times;</button></div><div id="al"></div></div>
<script>
const C = __CONFIG__;
const BLANK = "data:image/gif;base64,R0lGODlhAQABAAAAACH5BAEKAAEALAAAAAABAAEAAAICTAEAOw==";
const D2R = Math.PI / 180;

// TAN (gnomonic) projection of the grid WCS with its SIP distortion, as
// astropy's all_pix2world. Grid pixels are 0-based; picture coordinates
// (u, v) are pixel edges from the top-left corner, so grid x = x0 + u - 0.5,
// y = y1 - 0.5 - v.
function poly(t, p, q) { let s = 0; for (const [i, j, c] of t) s += c * Math.pow(p, i) * Math.pow(q, j); return s; }
function pix2world(x, y) {
  const w = C.wcs, p0 = x + 1 - w.crpix[0], q0 = y + 1 - w.crpix[1];
  const p = p0 + poly(w.a, p0, q0), q = q0 + poly(w.b, p0, q0);
  const xi = (w.cd[0][0] * p + w.cd[0][1] * q) * D2R;
  const eta = (w.cd[1][0] * p + w.cd[1][1] * q) * D2R;
  const a0 = w.crval[0] * D2R, d0 = w.crval[1] * D2R;
  const den = Math.cos(d0) - eta * Math.sin(d0);
  let ra = (a0 + Math.atan2(xi, den)) / D2R;
  const dec = Math.atan2(Math.sin(d0) + eta * Math.cos(d0), Math.hypot(xi, den)) / D2R;
  ra = ((ra % 360) + 360) % 360;
  return [ra, dec];
}
function world2pix(ra, dec) {
  const w = C.wcs, a = ra * D2R, d = dec * D2R;
  const a0 = w.crval[0] * D2R, d0 = w.crval[1] * D2R;
  const cosc = Math.sin(d0) * Math.sin(d) + Math.cos(d0) * Math.cos(d) * Math.cos(a - a0);
  if (cosc <= 0) return null;
  const xi = Math.cos(d) * Math.sin(a - a0) / cosc / D2R;
  const eta = (Math.cos(d0) * Math.sin(d) - Math.sin(d0) * Math.cos(d) * Math.cos(a - a0)) / cosc / D2R;
  const m = w.cd, det = m[0][0] * m[1][1] - m[0][1] * m[1][0];
  const P = (m[1][1] * xi - m[0][1] * eta) / det, Q = (-m[1][0] * xi + m[0][0] * eta) / det;
  let p = P, q = Q;   // undo SIP: p + A(p, q) = P, q + B(p, q) = Q
  for (let k = 0; k < 50 && (w.a.length || w.b.length); k++) {
    const pn = P - poly(w.a, p, q), qn = Q - poly(w.b, p, q);
    const done = Math.abs(pn - p) + Math.abs(qn - q) < 1e-9;
    p = pn; q = qn; if (done) break;
  }
  return [p + w.crpix[0] - 1, q + w.crpix[1] - 1];
}
function sexa(v, hours) {
  let x = hours ? v / 15 : Math.abs(v);
  const s = hours ? "" : (v < 0 ? "-" : "+");
  let h = Math.floor(x), m = Math.floor((x - h) * 60), sec = ((x - h) * 60 - m) * 60;
  const nd = hours ? 2 : 1;
  if (sec.toFixed(nd) >= 60) { sec = 0; m += 1; } if (m >= 60) { m = 0; h += 1; }
  return s + String(h).padStart(2, "0") + ":" + String(m).padStart(2, "0") + ":" +
         sec.toFixed(nd).padStart(3 + nd, "0");
}
function parseRaDec(text) {
  const n = text.trim().replace(/[,hdms:°'"]/g, " ").split(/\s+/).filter(Boolean).map(Number);
  if (n.some(isNaN)) return null;
  if (n.length === 2) return n;
  if (n.length === 6) {
    const sign = /^\s*\S+\s+\S+\s+\S+\s+-/.test(text.replace(/[:hdms°'"]/g, " ")) || n[3] < 0 ? -1 : 1;
    return [15 * (n[0] + n[1] / 60 + n[2] / 3600), sign * (Math.abs(n[3]) + n[4] / 60 + n[5] / 3600)];
  }
  return null;
}

const map = L.map("map", { crs: L.CRS.Simple, minZoom: 0, maxZoom: C.zmax + 3,
                           zoomSnap: 1, attributionControl: false });
const un = (u, v) => map.unproject([u, v], C.zmax);
const toUV = (ll) => map.project(ll, C.zmax);
const bounds = L.latLngBounds(un(0, C.height), un(C.width, 0));
L.tileLayer("tiles/{z}/{x}/{y}." + C.ext, { tileSize: C.tile, minZoom: 0,
  maxNativeZoom: C.zmax, maxZoom: C.zmax + 3, noWrap: true, bounds: bounds,
  errorTileUrl: BLANK }).addTo(map);
map.setMaxBounds(bounds.pad(0.5));

function panel(pos, cls, html) {
  const c = L.control({ position: pos });
  c.onAdd = () => { const d = L.DomUtil.create("div", "rz " + cls); d.innerHTML = html;
                    L.DomEvent.disableClickPropagation(d); L.DomEvent.disableScrollPropagation(d); return d; };
  c.addTo(map); return c;
}
const esc = (s) => s.replace(/[&<>]/g, (ch) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;" }[ch]));
panel("topright", "rz-title", esc(C.title));
if (C.colorbar || C.compass)
  panel("bottomright", "rz-legend", (C.compass ? '<img src="' + C.compass + '">' : "") +
                                    (C.colorbar ? '<img src="' + C.colorbar + '">' : "") +
                                    '<div style="text-align:right;color:#888;font-size:10px">' + esc(C.tool) + "</div>");
const coords = panel("bottomleft", "rz-coords", C.wcs ?
  "move the cursor over the image\nright-click: what is this? (SIMBAD, Aladin)" : "").getContainer();

function describe(u, v) {
  const z = map.getZoom(), per = Math.pow(2, C.zmax - z);
  let s;
  if (C.wcs) {
    const x = C.x0 + u - 0.5, y = C.y1 - 0.5 - v, rd = pix2world(x, y);
    s = "RA " + rd[0].toFixed(5) + "  Dec " + (rd[1] >= 0 ? "+" : "") + rd[1].toFixed(5) +
        "\n   " + sexa(rd[0], true) + "  " + sexa(rd[1], false) +
        "\nx " + x.toFixed(1) + "  y " + y.toFixed(1) + "  (0-based, " + C.pixname + ")";
  } else {
    s = "x " + u.toFixed(1) + "  y " + v.toFixed(1) + "  (px from the top left)";
  }
  return s + "\nzoom " + z + ": 1 screen px = " + (per >= 1 ? per + " image px" : "1/" + (1 / per) + " image px") +
         (C.scale ? " (" + (per * C.scale).toPrecision(3) + '")' : "");
}
map.on("mousemove", (e) => { const p = toUV(e.latlng); coords.textContent = describe(p.x, p.y); });

let marker = null;
function goTo(u, v, z) {
  if (marker) marker.remove();
  marker = L.circleMarker(un(u, v), { radius: 12, color: "#ff5", weight: 2, fill: false }).addTo(map);
  map.setView(un(u, v), z === undefined ? Math.max(map.getZoom(), C.zmax) : z);
}
if (C.wcs) {
  const g = panel("topleft", "rz-goto",
    '<input placeholder="RA Dec (deg, or hh:mm:ss ±dd:mm:ss)"> <button>go</button><div class="msg"></div>').getContainer();
  const inp = g.querySelector("input"), msg = g.querySelector(".msg");
  const go = () => {
    const rd = parseRaDec(inp.value), xy = rd && world2pix(rd[0], rd[1]);
    if (!xy) { msg.textContent = "not a position"; return; }
    const u = xy[0] - C.x0 + 0.5, v = C.y1 - 0.5 - xy[1];
    msg.textContent = (u < 0 || v < 0 || u > C.width || v > C.height) ? "outside the image" : "";
    goTo(u, v);
  };
  g.querySelector("button").onclick = go;
  inp.addEventListener("keydown", (e) => { if (e.key === "Enter") go(); });
}

const overlays = {};
if (C.outlines.length) {
  const grp = L.layerGroup();
  for (const o of C.outlines) {
    L.polygon(o.u.map((u, k) => un(u, o.v[k])), { color: "#69c", weight: 1, fill: false, interactive: false })
      .bindTooltip("WFI" + String(o.sca).padStart(2, "0"), { permanent: true, direction: "center", className: "rz-sca" })
      .addTo(grp);
  }
  overlays["SCA outlines (first exposure)"] = grp;
  L.control.layers(null, overlays, { position: "topright", collapsed: false }).addTo(map);
}

// "What is this?" (right-click; long press on touch screens): SIMBAD objects
// near the point, as Aladin's own right-click query (radius 15 screen
// pixels, at least 2"), links to Aladin Lite / SIMBAD / NED in a new tab, and
// an Aladin Lite preview of the same sky in a side panel, at the image's
// scale and orientation. Aladin Lite is only loaded when the panel opens.
const AL = C.aladin, enc = encodeURIComponent;
const uvToRaDec = (u, v) => pix2world(C.x0 + u - 0.5, C.y1 - 0.5 - v);
const raDecToUV = (ra, dec) => { const xy = world2pix(ra, dec); return xy && [xy[0] - C.x0 + 0.5, C.y1 - 0.5 - xy[1]]; };
const arcsecPerScreenPx = () => Math.pow(2, C.zmax - map.getZoom()) * C.scale;
const fmtArcsec = (a) => a >= 60 ? (a / 60).toPrecision(3) + "′" : a.toPrecision(a < 10 ? 2 : 3) + "″";
const radec = (ra, dec) => ra.toFixed(6) + " " + (dec >= 0 ? "+" : "") + dec.toFixed(6);
const alSurvey = document.getElementById("al-survey");
const aladinUrl = (ra, dec, fov) => "https://aladin.cds.unistra.fr/AladinLite/?target=" + enc(radec(ra, dec)) +
  "&fov=" + fov.toPrecision(3) + "&survey=" + enc(alSurvey.value);
const simbadUrl = (ra, dec, r) => "https://simbad.cds.unistra.fr/simbad/sim-coo?Coord=" + enc(radec(ra, dec)) +
  "&CooFrame=ICRS&CooEpoch=2000&CooEqui=2000&Radius=" + r.toFixed(2) + "&Radius.unit=arcsec&submit=submit+query";
const nedUrl = (ra, dec, r) => "https://ned.ipac.caltech.edu/conesearch?search_type=Near%20Position%20Search" +
  "&in_csys=Equatorial&in_equinox=J2000&ra=" + ra.toFixed(6) + "d&dec=" + dec.toFixed(6) + "d&radius=" +
  (r / 60).toPrecision(3) + "&Z_CONSTRAINT=Unconstrained";
const ext = (url, text) => '<a target="_blank" rel="noopener" href="' + url + '">' + text + " &#8599;</a>";

let simbadAbort = null;
function simbadNear(ra, dec, r) {   // nearest first, at most 10; r in arcsec
  if (simbadAbort) simbadAbort.abort();
  simbadAbort = new AbortController();
  const pt = "POINT('ICRS', " + ra.toFixed(7) + ", " + dec.toFixed(7) + ")";
  const q = "SELECT TOP 10 b.main_id, b.otype, d.description, f.G, f.J, f.H, " +
    "DISTANCE(POINT('ICRS', b.ra, b.dec), " + pt + ") * 3600 AS sep " +
    "FROM basic AS b LEFT JOIN otypedef AS d ON b.otype = d.otype LEFT JOIN allfluxes AS f ON f.oidref = b.oid " +
    "WHERE CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', " + ra.toFixed(7) + ", " + dec.toFixed(7) + ", " +
    (r / 3600).toPrecision(6) + ")) = 1 ORDER BY sep";
  return fetch(AL.simbad_tap + "?request=doQuery&lang=adql&format=json&query=" + enc(q), { signal: simbadAbort.signal })
    .then((res) => { if (!res.ok) throw new Error("HTTP " + res.status); return res.json(); })
    .then((j) => { const k = j.metadata.map((m) => m.name);
                   return j.data.map((row) => Object.fromEntries(k.map((n, i) => [n, row[i]]))); });
}
function simbadTable(rows) {
  return "<table>" + rows.map((o) => {
    const name = o.main_id.replace(/\s+/g, " ");
    const mags = ["G", "J", "H"].filter((b) => o[b] !== null).map((b) => b + " " + o[b].toFixed(1)).join(" ");
    return '<tr><td><a target="_blank" rel="noopener" href="https://simbad.cds.unistra.fr/simbad/sim-id?Ident=' +
      enc(o.main_id) + '">' + esc(name) + "</a></td><td>" + esc(o.description || o.otype || "") +
      '</td><td class="num">' + fmtArcsec(o.sep) + '</td><td class="num">' + mags + "</td></tr>";
  }).join("") + "</table>";
}
function whatIsThis(latlng) {
  const p = toUV(latlng), [ra, dec] = uvToRaDec(p.x, p.y);
  const r = Math.min(3600, Math.max(2, 15 * arcsecPerScreenPx()));
  const fov = Math.max(map.getSize().x * arcsecPerScreenPx() / 3600, 0.01);
  const div = L.DomUtil.create("div", "rz-what");
  div.innerHTML = '<div class="pos">' + sexa(ra, true) + "  " + sexa(dec, false) + "\n" + radec(ra, dec) + "</div>" +
    '<div class="res">SIMBAD within ' + fmtArcsec(r) + ": asking…</div>" +
    '<div class="links"><button class="pv">Aladin preview</button>' + ext(aladinUrl(ra, dec, fov), "Aladin Lite") +
    ext(simbadUrl(ra, dec, r), "SIMBAD") + ext(nedUrl(ra, dec, Math.max(r, 6)), "NED") + "</div>";
  div.querySelector(".pv").onclick = () => openAladin(p.x, p.y);
  const pop = L.popup({ maxWidth: 520, className: "rz-pop" }).setLatLng(latlng).setContent(div).openOn(map);
  const res = div.querySelector(".res");
  // Nothing at the spot (e.g. the edge of a galaxy): one wider search, up to 1'.
  const r2 = Math.max(r, Math.min(5 * r, 60));
  const show = (rows, rr, none) => {
    res.innerHTML = rows.length ? none + "SIMBAD within " + fmtArcsec(rr) + (rows.length === 10 ? ", 10 nearest:" : ":") + simbadTable(rows)
                                : "Nothing in SIMBAD within " + fmtArcsec(rr) + ".";
    pop.update();
  };
  simbadNear(ra, dec, r).then((rows) => {
    if (rows.length || r2 === r) return show(rows, r, "");
    res.textContent = "Nothing in SIMBAD within " + fmtArcsec(r) + "; asking within " + fmtArcsec(r2) + "\u2026";
    return simbadNear(ra, dec, r2).then((rows2) => show(rows2, r2, "Nothing within " + fmtArcsec(r) + ". "));
  }).catch((e) => { if (e.name !== "AbortError") res.textContent = "SIMBAD did not answer (" + e.message + "); offline?"; });
  if (aladin && panelOpen()) showInAladin(p.x, p.y);
  window.RZ.last = { ra, dec, r };
}

// Aladin Lite side panel
const alPanel = document.getElementById("al-panel"), alDiv = document.getElementById("al");
const alFollow = document.getElementById("al-follow"), alOrient = document.getElementById("al-orient");
for (const [id, label] of AL.surveys) alSurvey.add(new Option(label, id));
let aladin = null, alLoading = null, alPoint = null, alBox = null, alAt = null;
const panelOpen = () => alPanel.classList.contains("open");
function loadAladin() {
  if (!alLoading) {
    alLoading = new Promise((ok, fail) => {
      const sc = document.createElement("script");
      sc.src = AL.js; sc.onload = ok; sc.onerror = () => fail(new Error("could not load " + AL.js));
      document.head.appendChild(sc);
    }).then(() => A.init).then(() => {
      aladin = A.aladin("#al", { survey: alSurvey.value, projection: "TAN", fov: 0.1, cooFrame: "ICRS",
                                 showContextMenu: true, showReticle: false, showCooGridControl: true });
      const foot = A.graphicOverlay({ name: "Roman image", color: "#69c", lineWidth: 2 });
      aladin.addOverlay(foot);
      const edge = [];   // picture outline, 16 points per side (TAN + SIP is not straight)
      for (let k = 0; k < 64; k++) {
        const t = (k % 16) / 16, side = Math.floor(k / 16);
        edge.push(uvToRaDec(...[[t * C.width, 0], [C.width, t * C.height], [(1 - t) * C.width, C.height], [0, (1 - t) * C.height]][side]));
      }
      foot.add(A.polygon(edge));
      if (C.outlines.length) {
        const sca = A.graphicOverlay({ name: "SCA outlines", color: "#9cf", lineWidth: 1 });
        aladin.addOverlay(sca);
        for (const o of C.outlines) sca.add(A.polygon(o.u.map((u, k) => uvToRaDec(u, o.v[k]))));
      }
      alBox = A.graphicOverlay({ name: "image view", color: "#ccc", lineWidth: 1, lineDash: [4, 4] });
      aladin.addOverlay(alBox);
      alPoint = A.catalog({ name: "clicked point", shape: "cross", color: "#ff5", sourceSize: 20 });
      aladin.addCatalog(alPoint);
      aladin.addCatalog(A.catalogHiPS(AL.simbad_hips, { name: "SIMBAD", shape: "circle", color: "#f8a",
                                                        sourceSize: 10, onClick: "showPopup" }));
    });
    alLoading.catch((e) => { alDiv.textContent = "Aladin Lite did not load (" + e.message + "); offline?"; alLoading = null; });
  }
  return alLoading;
}
function frameAt(u, v) {   // north angle (deg, counter-clockwise from up), parity and local "/px of the picture at (u, v)
  const [ra, dec] = uvToRaDec(u, v), d = 10 * C.scale / 3600;
  const n = raDecToUV(ra, dec + d), e = raDecToUV(ra + d / Math.cos(dec * D2R), dec);
  const N = [n[0] - u, n[1] - v], E = [e[0] - u, e[1] - v], area = N[0] * E[1] - N[1] * E[0];
  return { angle: Math.atan2(-N[0], -N[1]) / D2R, mirrored: area > 0, scale: d * 3600 / Math.sqrt(Math.abs(area)) };
}
function aladinView(u, v) {   // centre Aladin on (u, v) at the image's screen scale and orientation
  const [ra, dec] = uvToRaDec(u, v);
  alAt = [u, v];
  aladin.gotoRaDec(ra, dec);
  const f = frameAt(u, v), turn = alOrient.checked;
  aladin.setFoV(Math.max(aladin.getSize()[0], 1) * arcsecPerScreenPx() / C.scale * f.scale / 3600);
  aladin.reverseLongitude(turn && f.mirrored);
  aladin.setRotation((!turn ? 0 : f.mirrored ? -f.angle : f.angle) || 1e-9);   // Aladin ignores 0
  const b = map.getBounds(), a = toUV(b.getNorthWest()), c = toUV(b.getSouthEast());
  alBox.removeAll();
  alBox.add(A.polygon([[a.x, a.y], [c.x, a.y], [c.x, c.y], [a.x, c.y]].map(([x, y]) => uvToRaDec(x, y))));
  document.getElementById("al-tab").href = aladinUrl(ra, dec, aladin.getFov()[0]);
}
function showInAladin(u, v) {
  const [ra, dec] = uvToRaDec(u, v);
  alPoint.removeAll();
  alPoint.addSources([A.source(ra, dec)]);
  aladinView(u, v);
}
function openAladin(u, v) {
  if (!panelOpen()) {
    alPanel.classList.add("open");
    map.invalidateSize();
    if (!map.getBounds().contains(un(u, v))) map.panTo(un(u, v));
  }
  loadAladin().then(() => showInAladin(u, v), () => {});
}
document.getElementById("al-close").onclick = () => { alPanel.classList.remove("open"); map.invalidateSize(); };
alSurvey.onchange = () => { if (aladin) aladin.setBaseImageLayer(alSurvey.value); };
alOrient.onchange = () => { if (aladin && alAt) aladinView(...alAt); };
map.on("moveend", () => { if (aladin && panelOpen() && alFollow.checked) { const c = toUV(map.getCenter()); aladinView(c.x, c.y); } });
if (C.wcs) map.on("contextmenu", (e) => whatIsThis(e.latlng));

// View in the URL (#zoom/u/v): copy the address to share this view.
function fromHash() {
  const m = location.hash.match(/^#(-?\d+)\/(-?[\d.]+)\/(-?[\d.]+)$/);
  if (!m) return false;
  map.setView(un(+m[2], +m[3]), +m[1]); return true;
}
if (!fromHash()) map.fitBounds(bounds);
map.on("moveend", () => { const p = toUV(map.getCenter());
  history.replaceState(null, "", "#" + map.getZoom() + "/" + p.x.toFixed(0) + "/" + p.y.toFixed(0)); });
window.RZ = { pix2world, world2pix, parseRaDec, map, C, whatIsThis, openAladin, frameAt, get aladin() { return aladin; } };
</script></body></html>
"""


def write_html(path, src, *, zmax, ext, tool):
    x0, y1 = src.to_grid()
    w = src.wcs
    cfg = dict(
        title=src.title, width=src.width, height=src.height, zmax=zmax,
        tile=TILE, ext=ext, tool=tool, x0=x0, y1=y1, wcs=_wcs_json(w),
        pixname=('mosaic grid' if isinstance(src, MosaicSource)
                 else 'FITS array'),
        scale=(None if w is None else
               round(abs(np.linalg.det(w.pixel_scale_matrix)) ** 0.5 * 3600, 5)),
        colorbar=src.colorbar(),
        compass=None if w is None else _compass_png(w.pixel_scale_matrix),
        aladin=dict(js=ALADIN_JS, simbad_tap=SIMBAD_TAP,
                    simbad_hips=SIMBAD_HIPS,
                    surveys=[list(x) for x in ALADIN_SURVEYS]),
        outlines=[dict(sca=int(k), u=[round(x, 1) for x in u],
                       v=[round(y, 1) for y in v])
                  for k, (u, v) in src.outlines().items()])
    title = src.title.split('\n')[0]
    html = (_HTML.replace('__CONFIG__', json.dumps(cfg))
            .replace('__LEAFLET__', LEAFLET)
            .replace('__TITLE__', title.replace('&', '&amp;').replace('<', '&lt;')))
    with open(path, 'w') as f:
        f.write(html)


# ---------------------------------------------------------------------------
# One input, end to end
# ---------------------------------------------------------------------------

def parse_formats(spec) -> list:
    fmts = [s.strip().lower() for s in str(spec).split(',') if s.strip()]
    bad = [f for f in fmts if f not in FORMATS]
    if bad or not fmts:
        raise ValueError(f"unknown export format(s) {bad or spec!r}; "
                         f"choose from {', '.join(FORMATS)}")
    return fmts


def default_work_dir() -> str:
    """Local scratch for --work-dir: $ROMAN_SCRATCH, /scratch, $TMPDIR, /tmp."""
    for d in (os.environ.get('ROMAN_SCRATCH'), '/scratch',
              os.environ.get('TMPDIR'), '/tmp'):
        if d and os.path.isdir(d) and os.access(d, os.W_OK):
            return d
    return '/tmp'


def _ship(path, dest):
    """Copy one finished file to `dest` (s3://bucket/prefix or a folder, e.g.
    a Mountpoint-S3 mount). Returns where it went."""
    base = os.path.basename(path)
    if dest.startswith('s3://'):
        import boto3
        bucket, _, prefix = dest[5:].partition('/')
        key = '/'.join(s for s in (prefix.strip('/'), base) if s)
        _log(f"  upload {base} ({os.path.getsize(path) / 1e6:.0f} MB) "
             f"→ s3://{bucket}/{key}")
        boto3.client('s3').upload_file(path, bucket, key)
        return f's3://{bucket}/{key}'
    os.makedirs(dest, exist_ok=True)
    target = os.path.join(dest, base)
    if os.path.exists(target):     # Mountpoint-S3 refuses in-place overwrites
        os.remove(target)
    _log(f"  copy {base} ({os.path.getsize(path) / 1e6:.0f} MB) → {target}")
    shutil.copyfile(path, target)  # sequential write: fine on Mountpoint-S3
    return target


def _archive_html(zdir, archive) -> str:
    """One tar(.gz) of a <name>_zoom/ folder, next to it. The JPEG tiles are
    already compressed, so plain tar is nearly as small and much faster."""
    import tarfile
    path = zdir + ('.tar.gz' if archive == 'tgz' else '.tar')
    with tarfile.open(path, 'w:gz' if archive == 'tgz' else 'w') as tf:
        tf.add(zdir, arcname=os.path.basename(zdir))
    return path


def export(path_or_src, *, formats=('html',), out_dir=None, name=None,
           near=None, radius_arcmin=0.0, clip_to_scas=False, display=None,
           hdu=None, tile_format='jpg', quality=90, workers=4,
           tool='roman-zoom', work_dir=None, dest=None,
           archive='tar') -> dict:
    """Write the deep-zoom products of one input (see the module doc).
    With `work_dir` (or `dest`) everything is built in a private folder under
    `work_dir` (default `default_work_dir()`), the html folder is packed into
    one `<name>_zoom.tar` (`archive` 'tgz': .tar.gz), and the files go to
    `dest` (s3://bucket/prefix or a folder; default the usual out_dir); the
    scratch folder is removed once they have arrived.
    Returns {format: path}."""
    if work_dir is None and dest is None:
        return _export(path_or_src, formats=formats, out_dir=out_dir,
                       name=name, near=near, radius_arcmin=radius_arcmin,
                       clip_to_scas=clip_to_scas, display=display, hdu=hdu,
                       tile_format=tile_format, quality=quality,
                       workers=workers, tool=tool)
    import tempfile
    base = work_dir or default_work_dir()
    os.makedirs(base, exist_ok=True)
    tmp = tempfile.mkdtemp(prefix='roman_zoom_', dir=base)
    ok = False
    try:
        src_dir = {}
        built = _export(path_or_src, formats=formats, out_dir=tmp, name=name,
                        near=near, radius_arcmin=radius_arcmin,
                        clip_to_scas=clip_to_scas, display=display, hdu=hdu,
                        tile_format=tile_format, quality=quality,
                        workers=workers, tool=tool, _src_dir=src_dir)
        dest = dest or out_dir or src_dir['out_dir']
        out = {}
        for f, p in built.items():
            if f == 'html':
                zdir = os.path.dirname(p)
                _log(f"  pack {os.path.basename(zdir)}/ ({archive})")
                p = _archive_html(zdir, archive)
                shutil.rmtree(zdir)
            out[f] = _ship(p, dest)
            os.remove(p)
        ok = True
        return out
    finally:
        if ok:
            shutil.rmtree(tmp, ignore_errors=True)
        else:
            _log(f"  scratch kept for inspection: {tmp}")


def _export(path_or_src, *, formats=('html',), out_dir=None, name=None,
            near=None, radius_arcmin=0.0, clip_to_scas=False, display=None,
            hdu=None, tile_format='jpg', quality=90, workers=4,
            tool='roman-zoom', _src_dir=None) -> dict:
    import time
    t0 = time.perf_counter()
    if 'tiff' in formats:
        try:
            import tifffile  # noqa: F401
        except ImportError:
            raise RuntimeError("--format tiff needs tifffile "
                               "(pip install tifffile)") from None
    src = (path_or_src if hasattr(path_or_src, 'read') else
           open_source(path_or_src, near=near, radius_arcmin=radius_arcmin,
                       clip_to_scas=clip_to_scas, display=display, hdu=hdu))
    if name is None:
        name = src.name
        if isinstance(src, _Stretched):
            from roman_mosaic import _display_tag
            tag = _display_tag(display)
            name += f'_{tag}' if tag else ''
    if _src_dir is not None:
        _src_dir['out_dir'] = src.out_dir
    out_dir = out_dir or src.out_dir
    os.makedirs(out_dir, exist_ok=True)
    zmax = n_levels(src.width, src.height)
    ext = 'png' if tile_format == 'png' else 'jpg'
    _log(f"{name}: {src.width}x{src.height} px, {src.bands} band(s), "
         f"zoom 0-{zmax} ({TILE}-px {ext} tiles) → {', '.join(formats)}")
    sinks, out = [], {}
    if 'html' in formats:
        zdir = os.path.join(out_dir, f'{name}_zoom')
        tiles = os.path.join(zdir, 'tiles')
        # Only clear a folder this tool wrote (a smaller image or another
        # tile format would leave stale tiles behind).
        if os.path.exists(os.path.join(zdir, 'index.html')) and os.path.isdir(tiles):
            shutil.rmtree(tiles)
        os.makedirs(tiles, exist_ok=True)
        sinks.append(_DirSink(tiles, ext))
        out['html'] = os.path.join(zdir, 'index.html')
    if 'mbtiles' in formats:
        out['mbtiles'] = os.path.join(out_dir, f'{name}.mbtiles')
        sinks.append(_MBTilesSink(out['mbtiles'], _mbtiles_metadata(
            name, src.title, src.width, src.height, zmax, ext)))
    tiff_desc = ''
    if 'tiff' in formats:
        out['tiff'] = os.path.join(out_dir, f'{name}_pyramid.tif')
        meta = {'title': src.title, 'tool': tool}
        if src.wcs is not None:
            meta['wcs'] = dict(picture_wcs(src.wcs, *src.to_grid()).to_header())
        if isinstance(src, _Stretched):
            meta.update(unit=src.unit, lo=src.lo, hi=src.hi,
                        stretch=src.display['stretch'])
        if hasattr(src, 'tiff_meta'):
            meta.update(src.tiff_meta())
        tiff_desc = json.dumps(meta)
    writer = _Writer(sinks, ext, quality, workers)
    try:
        build_pyramid(src, writer, tiff=out.get('tiff'), tiff_desc=tiff_desc)
    finally:
        writer.close()
    if 'html' in out:
        write_html(out['html'], src, zmax=zmax, ext=ext, tool=tool)
        scheme = getattr(src, 'scheme', None)
        if scheme is not None:      # the colour settings used, for a rerun
            with open(os.path.join(os.path.dirname(out['html']),
                                   'pixel_clarity_color.json'), 'w') as f:
                json.dump(scheme.raw, f, indent=1)
    el = time.perf_counter() - t0
    _log(f"{name}: {writer.n} tiles, {writer.bytes / 1e6:.0f} MB, "
         f"{el / 60:.1f} min")
    for f, p in out.items():
        _log(f"  {f}: {p}")
    return out


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def add_zoom_args(p):
    """--tile-format/--quality/--zoom-workers (roman-zoom and roman-mosaic
    --zoom share them)."""
    g = p.add_argument_group('deep-zoom tiles (roman-zoom, roman-mosaic --zoom)')
    g.add_argument('--tile-format', choices=('jpg', 'png'), default='jpg',
                   help='Tile images: jpg (default, much smaller) or png '
                        '(lossless).')
    g.add_argument('--quality', type=int, default=90,
                   help='JPEG quality of the tiles (default 90).')
    g.add_argument('--zoom-workers', type=int, default=4, metavar='N',
                   help='Tile-encoding threads (default 4).')
    g.add_argument('--work-dir', nargs='?', const='auto', default=None,
                   metavar='DIR',
                   help='Build the products in a scratch folder on local disk '
                        '(bare flag: $ROMAN_SCRATCH, /scratch, $TMPDIR or '
                        '/tmp) instead of the output folder, pack the html '
                        'folder into one <name>_zoom.tar, then copy the '
                        'files to --dest and remove the scratch. For '
                        'filesystems (EFS, S3 mounts) that cope badly with '
                        'the ~100k tile files.')
    g.add_argument('--dest', default=None, metavar='S3URI|DIR',
                   help='Where the finished files go: s3://bucket/prefix '
                        '(boto3) or a folder, e.g. a Mountpoint-S3 mount '
                        '(default: the usual output folder). Implies '
                        '--work-dir.')
    g.add_argument('--archive', choices=('tar', 'tgz'), default='tar',
                   help='--work-dir: pack the html folder as .tar (default; '
                        'the JPEG tiles barely compress) or .tar.gz.')


def stage_kwargs(args) -> dict:
    """export() keywords for --work-dir/--dest/--archive."""
    wd = None if args.work_dir in (None, 'auto') else args.work_dir
    if args.work_dir is None and args.dest is None:
        return {}
    return dict(work_dir=wd or default_work_dir(), dest=args.dest,
                archive=args.archive)


def _cli():
    import argparse
    import warnings
    warnings.filterwarnings('ignore')
    from roman_mosaic import add_display_args, display_from_args

    p = argparse.ArgumentParser(
        description="Export very large images (roman-mosaic folders, FITS "
                    "images, big PNGs) as a deep-zoom tile pyramid that web "
                    "browsers open, plus MBTiles / pyramidal BigTIFF.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""\
PATH is a roman-mosaic folder (<label>/ with tiles/), a 2-D FITS image or an
image file (PNG, JPEG, TIFF, ...). Products go next to the input (--out-dir):

    <name>_zoom/index.html + tiles/{z}/{x}/{y}.jpg   --format html (default)
    <name>.mbtiles                                    --format mbtiles
    <name>_pyramid.tif                                --format tiff

Open index.html in a web browser (it works straight from disk; Leaflet is
loaded from unpkg.com), or copy the whole <name>_zoom/ folder to a web
server. The address bar keeps the view (#zoom/x/y), to share a spot.
Right-click a spot for "what is this?": nearest SIMBAD objects, links to
Aladin Lite / SIMBAD / NED, and an Aladin Lite preview of the same sky.

Examples:
  # Whole mosaic, browser viewer
  roman-zoom <out-dir>/<label>

  # All three formats, sqrt stretch, around one position
  roman-zoom <out-dir>/<label> --format html,mbtiles,tiff --stretch sqrt \\
      --near 264.35 73.18 --radius 6

  # Colour from three mosaics on one grid (roman-mosaic --grid-from)
  roman-zoom --rgb <F062 dir> <F158 dir> <F213 dir> --format html,mbtiles

  # Colours set in Pixel Clarity (exported JSON), any number of mosaics:
  # the folders holding them, or the mosaic / HiPS folders themselves
  roman-zoom --color-json mosaic_color.json <out-dir> --format html,tiff

  # A roman-color RGB PNG or a roman-fits stack SCA
  roman-zoom rgb_full.png
  roman-zoom stack/sca_04.fits
""")
    p.add_argument('paths', nargs='+', metavar='PATH')
    p.add_argument('--format', default='html', metavar='FMT[,FMT]',
                   help="What to write: html (folder with index.html + "
                        "tiles, opens in any browser), mbtiles (one SQLite "
                        "file of the same tiles), tiff (pyramidal BigTIFF, "
                        "needs tifffile). Comma-separated; default html.")
    p.add_argument('--out-dir', default=None,
                   help='Where the products go (default: next to the input; '
                        'the mosaic folder for a mosaic).')
    p.add_argument('--name', default=None,
                   help='Product name (one PATH only; default from the input, '
                        'region and display settings).')
    p.add_argument('--near', nargs=2, type=float, metavar=('RA', 'DEC'),
                   default=None, help='Mosaic: only a box around this position.')
    p.add_argument('--radius', type=float, default=0.0, metavar='ARCMIN',
                   help='--near: half-width of the box (default: half an SCA).')
    p.add_argument('--clip-to-scas', action='store_true',
                   help="Mosaic: blank everything outside the first "
                        "exposure's SCA outlines.")
    p.add_argument('--hdu', default=None,
                   help='FITS: HDU number or name (default: the first 2-D image).')
    rgb = p.add_argument_group(
        'colour (--rgb)', 'Three roman-mosaic folders made on one grid '
        '(roman-mosaic --write-grid, then --grid-from in each), given as '
        'PATH BLUE GREEN RED: one RGB pyramid at full resolution, no '
        "resampling, roman-color's per-channel limits, --stretch (default "
        "asinh) applied to each channel.")
    rgb.add_argument('--rgb', action='store_true',
                     help='PATHs are the blue, green and red mosaic folders.')
    rgb.add_argument('--no-shift', action='store_true',
                     help='--rgb: do not measure / apply a whole-pixel '
                          'offset of green and red against blue.')
    from roman_color import _limit_value
    for ch in ('red', 'green', 'blue'):
        rgb.add_argument(f'--{ch}-limits', nargs=2, type=_limit_value,
                         metavar=('LO', 'HI'), default=None,
                         help=f'--rgb: {ch} stretch limits (MJy/sr; "auto" '
                              'keeps one side), as roman-color.')
    pc = p.add_argument_group(
        'Pixel Clarity colours (--color-json)',
        'Colour settings exported from Pixel Clarity (format '
        'pixel-clarity-color) applied to the roman-mosaic folders behind the '
        'HiPS it showed: any number of channels, each with its limits, '
        'stretch curve and red/green/blue mix, plus its saturation "look". '
        'PATHs: mosaic folders, their <label>_hips folders, or folders '
        'holding them; each channel is found by the folder name in the file '
        '(inputs[].file, <label>_hips), else by its filter. Mosaics on one '
        'grid (roman-mosaic --grid-from) are used pixel for pixel, others '
        'resampled onto the largest one. Ignores --stretch and the display '
        'flags.')
    pc.add_argument('--color-json', default=None, metavar='JSON',
                    help='Pixel Clarity colour-settings file.')
    add_zoom_args(p)
    add_display_args(p, 'display (mosaics and FITS; image files are used as is)')
    args = p.parse_args()
    try:
        formats = parse_formats(args.format)
    except ValueError as e:
        p.error(str(e))
    if args.color_json:
        if args.rgb or args.clip_to_scas or args.hdu:
            p.error('--color-json does not combine with --rgb, '
                    '--clip-to-scas or --hdu')
        try:
            src = ColorMosaicSource(args.color_json, args.paths,
                                    near=args.near, radius_arcmin=args.radius)
            export(src, formats=formats, out_dir=args.out_dir, name=args.name,
                   tile_format=args.tile_format, quality=args.quality,
                   workers=args.zoom_workers, **stage_kwargs(args))
        except (ValueError, FileNotFoundError, RuntimeError, OSError,
                json.JSONDecodeError) as e:
            _log(f"color: {e}")
            sys.exit(1)
        return
    if args.rgb:
        if len(args.paths) != 3:
            p.error('--rgb takes three PATHs: blue, green, red')
        import roman_color
        for ch in ('blue', 'green', 'red'):
            lim = getattr(args, f'{ch}_limits')
            if lim is not None and (lim[0] is not None or lim[1] is not None):
                roman_color.CHANNEL_LIMITS[ch] = tuple(lim)
        try:
            src = RGBMosaicSource(*args.paths, near=args.near,
                                  radius_arcmin=args.radius,
                                  shift=not args.no_shift,
                                  stretch=args.stretch)
            export(src, formats=formats, out_dir=args.out_dir, name=args.name,
                   tile_format=args.tile_format, quality=args.quality,
                   workers=args.zoom_workers, **stage_kwargs(args))
        except (ValueError, FileNotFoundError, RuntimeError, OSError) as e:
            _log(f"rgb: {e}")
            sys.exit(1)
        return
    if args.name and len(args.paths) > 1:
        p.error('--name takes one PATH')
    failed = 0
    for path in args.paths:
        try:
            export(path, formats=formats, out_dir=args.out_dir, name=args.name,
                   near=args.near, radius_arcmin=args.radius,
                   clip_to_scas=args.clip_to_scas,
                   display=display_from_args(args), hdu=args.hdu,
                   tile_format=args.tile_format, quality=args.quality,
                   workers=args.zoom_workers, **stage_kwargs(args))
        except (ValueError, FileNotFoundError, RuntimeError, OSError) as e:
            _log(f"{path}: {e}")
            failed += 1
    if failed:
        sys.exit(1)


main = _cli

if __name__ == '__main__':
    _cli()
