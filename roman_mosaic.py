"""Gap-filled sky mosaics straight from MAST, for `roman-mosaic`.

`roman-fits --stack` keeps every product on a detector footprint: one
``sca_NN.fits`` per SCA of the first exposure, so the chip gaps stay empty
even when a gap-filling dither covers them. `roman-mosaic` resamples every
selected exposure onto **one** tangent-plane grid per group instead, so the
dithers fill the gaps, and writes products sized for looking at the sky:

    <out>/<label>/
        tiles/<label>_xNNyNN.fits   full resolution, SCI + ERR + NEXP
        <label>_binN.fits           whole mosaic, block-averaged (SCI + NEXP)
        <label>_binN.png            grayscale quick look, N/E compass
        <label>_nexp_binN.png       exposures per pixel (gap coverage)
        mosaic_members.csv          exposures in the group, pointing offsets
        mosaic_inputs.csv           one row per input SCA: sky, weight,
                                    registration shift, used or not
        mosaic_footprint.csv        the first exposure's SCA outlines on
                                    the grid (8 points per SCA)

Groups come from the same ``--group-by`` fields as roman-fits (default
``dither``: same program + filter, boresights within 10').

The grid
--------
TAN projection at native 0.11"/px (``--pixel-scale``), rotated to the
reference exposure's detector axes so each input SCA covers a ~4100-px
square of it; ``--north-up`` gives a north-up grid instead, where a rolled
SCA's bounding box is up to 1.4x wider and resampling needs up to 2x the
memory. The extent comes from opening the first exposure's SCAs (WCS only,
no pixels) and shifting that footprint by each member's MAST pointing
offset, plus a margin for roll changes.

Memory
------
Peak RAM does not grow with the number of exposures: inputs stream one
exposure at a time, ``--workers`` SCAs at a time (~0.25 GB each), and every
input SCA is resampled straight into disk-backed accumulators (memmaps in
TMPDIR, 18 bytes per output pixel: ~10 GB of disk for a full WFI field with
3' dithers). Tiles and binned products are then written from the memmaps
one tile or one strip at a time.

Split runs
----------
``--split-stage ref|K|merge --split-chunk N`` makes one group in several
jobs (roman-group-batch / slurm/submit_groups.sh ``--split N`` chain them):
'ref' plans the grid and puts the first exposure on it, parts K = 1, 2, ...
put N other exposures each on their own copy of the grid, registered
against the first exposure, and 'merge' adds the parts' sums and writes the
products. See `run_split_stage`.

Re-rendering
------------
``--from-tiles DIR`` reads a finished folder back (`MosaicProducts`) and
writes a new PNG with other display settings (``--stretch``, ``--lo-sigma``,
``--hi-pct``, ``--hi-sigma``, ``--lo``/``--hi``), bin, crop (``--near``) or
only the first exposure's SCA outlines (``--clip-to-scas``), one tile at a
time. roman-color uses the same reader for ``--mosaic-dir`` and
``--blue/--green/--red-mosaic``. ``--zoom`` (new mosaics and
``--from-tiles``) also exports the full-resolution mosaic as a deep-zoom
tile pyramid for web browsers (`roman_zoom`).

Every new mosaic also gets a HiPS folder, ``<label>/<label>_hips/``, the
one `roman_hips` makes from the tiles (``roman-hips <label>``), here sampled
straight from the accumulators (``--no-hips`` skips it; ``--hips-format``,
``--hips-order``). A failed HiPS export is logged and leaves the mosaic as
it is.

Per input SCA
-------------
The same steps as `roman_stack` (and its functions): DQ bad-pixel bits
dropped, JUMP_DET as a tie-break, gwcs-exact pixel maps, normalized bilinear
resampling, one scalar inverse-variance weight. In addition:

* ``--edge-trim N`` (default 7) drops the outer N rows and columns of every
  input SCA: the DQ flags miss a bright, noisy band along some SCA edges
  (SCA 1's top edge in 1084) that otherwise stitches in as lines;
* ``--destripe`` (off by default) first subtracts the SCA's row stripes on
  its own detector grid (`roman_destripe`; ``stripe_rms`` in
  mosaic_inputs.csv, DN/s);
* data and err are converted to MJy/sr with each SCA's PHOTMJSR, because
  detectors with different gains now land on the same pixel, and multiplied
  by the WFI flux-scale correction k[filter, SCA] (on by default,
  ``--zp-correction PATH`` / ``--no-zp-correction``; the newest
  ``calib/wfi_zp_correction_*.ecsv``, the table roman-phot adds to its
  zp_ab as dmag = -2.5 log10 k): the CRDS flats aren't normalised per SCA
  and photom is the end-of-life throughput, so uncorrected SCAs differ by
  up to ~20 % and the filter level is 3-12 % off. With an L-flat fitted on
  zp-corrected magnitudes (roman-phot catalogs, e.g. the calib/lflat 1006
  fits) both k[filter, SCA] and the L-flat are applied in full; with one
  fitted without it (MAST L4 catalogs: its SCA steps are the same per-SCA
  levels, 1059 F158 correlation 0.95) only the filter's mean k is
  (``flat_has_zp``). Recorded
  as ``zp_k`` / ``zp_dmag`` in mosaic_inputs.csv and MOSZPCOR / MOSZPMOD in
  the headers;
* ``--sky match`` (default) subtracts each input SCA's sigma-clipped median
  and adds back the median over all inputs, so detector-to-detector and
  exposure-to-exposure sky offsets don't draw the SCA outlines into the
  mosaic. Values stay MJy/sr, but the background is that common level
  everywhere; the PNG colorbar label says so. ``--sky keep`` leaves the
  data as is.
* ``--selfcal`` (off by default) first measures each SCA's fixed detector
  pattern from the group's own inputs (median over distinct pointings of
  the sky-subtracted, source-masked per-pointing means; see the section
  comment) and subtracts it on the detector grid before destriping;
  ``--selfcal-save`` / ``--selfcal-from`` keep and reuse it;
* ``--flat-correction PATH`` (default: calib/lflat/lflat_<FILTER>.json
  for each group's filter when present; ``--no-flat-correction`` = off) multiplies data and err by a
  per-SCA flat correction on the detector grid, after the selfcal pattern:
  a `roman-lflat fit` L-flat (JSON) or a `roman-lflat merge` folder that
  also brings in new per-pixel flats (`roman_lflat`);
* registration: each input SCA is cross-correlated (1024-px tiles, affine
  fit) against what is already on the grid, which starts as the first
  exposure and grows as registered inputs fill new sky. An SCA landing on
  empty sky borrows its exposure's median correction from the SCAs already
  measured, or stays on its WCS.
"""

from __future__ import annotations

import csv
import functools
import math
import os
import shutil
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from typing import Optional

import numpy as np
from astropy.io import fits

from roman_mast import _log, close_streams
from roman_stack import (
    FIELD_RADIUS_ARCSEC, SCA_SIZE, _COARSE_STEP, _Shift, _accumulate,
    _axis_samples, _iter_inputs, _measure_shift, _register_pair, _resample, _row,
    _value,
    pointing_offset,
)
import roman_cmdlog

DEFAULT_PIXEL_SCALE = 0.11       # arcsec / px, the WFI's own
_BYTES_PER_PX = 18               # 3 float32 sums + int16 NEXP + float32 ref
_EDGE = np.array([0.0, 0.5, 1.0, 1.0, 1.0, 0.5, 0.0, 0.0])
_EDGE_X = _EDGE * (SCA_SIZE - 1)
_EDGE_Y = np.roll(_EDGE, 2) * (SCA_SIZE - 1)


# ---------------------------------------------------------------------------
# Planning: reference footprint → one TAN grid for the group
# ---------------------------------------------------------------------------

def reference_footprint(exp, missions, *, scas=None, workers: int = 8) -> dict:
    """{sca: dict(ra, dec, jac)} for `exp`, opening each SCA file for its
    WCS only (no pixel download). ra/dec are 8 points around the SCA edge;
    jac is the 2x2 Jacobian d(ra cos dec, dec)/d(x, y) in deg/px at the SCA
    centre."""
    from roman_fits import _stream_one_sca

    found = {}
    c = (SCA_SIZE - 1) / 2.0

    def record(sca, dm):
        w = dm.meta.wcs
        ra, dec = w(_EDGE_X, _EDGE_Y, with_bounding_box=False)
        r3, d3 = w(np.array([c, c + 1, c]), np.array([c, c, c + 1]),
                   with_bounding_box=False)
        cosd = math.cos(math.radians(d3[0]))
        dra = (np.asarray(r3[1:]) - r3[0] + 180.0) % 360.0 - 180.0
        jac = np.array([[dra[0] * cosd, dra[1] * cosd],
                        [d3[1] - d3[0], d3[2] - d3[0]]])
        found[sca] = dict(ra=np.asarray(ra, float), dec=np.asarray(dec, float),
                          jac=jac)
        return False          # don't download the arrays

    pairs = [(s, f) for s, f in zip(exp.scas, exp.filenames)
             if scas is None or s in scas]
    with ThreadPoolExecutor(max_workers=max(1, min(workers, len(pairs)))) as pool:
        list(pool.map(lambda p: _stream_one_sca(
            p[0], p[1], missions, keep=lambda dm, s=p[0]: record(s, dm)), pairs))
    return found


def _polar(j):
    """Closest rotation (or rotation + flip, keeping parity) to matrix j."""
    u, _, vt = np.linalg.svd(j)
    return u @ vt


class MosaicGrid:
    """One TAN pixel grid: `wcs` (astropy, 0-based pixel calls), nx x ny."""

    def __init__(self, wcs, nx: int, ny: int):
        self.wcs, self.nx, self.ny = wcs, int(nx), int(ny)

    @property
    def npix(self) -> int:
        return self.nx * self.ny

    def header(self, x0: int = 0, y0: int = 0) -> fits.Header:
        """WCS header of the grid, or of the sub-image starting at (x0, y0)."""
        hdr = self.wcs.to_header()
        hdr['CRPIX1'] -= x0
        hdr['CRPIX2'] -= y0
        return hdr

    def to_pixel(self, ra, dec):
        x, y = self.wcs.wcs_world2pix(np.asarray(ra, float),
                                      np.asarray(dec, float), 0)
        return x, y


def _member_boxes(w, foot, members, ref, pixel_scale, margin_px):
    """{(visit_id, exposure): {sca: (x0, x1, y0, y1)}}: the reference
    footprint `foot` shifted to each member's MAST pointing, in the pixels
    of `w` (padded by `margin_px` + the roll swing)."""
    cd_inv = np.linalg.inv(w.pixel_scale_matrix)
    ref_px = {sca: np.array(w.wcs_world2pix(f['ra'], f['dec'], 0))
              for sca, f in foot.items()}
    predicted = {}
    for e in members:
        off = pointing_offset(e, ref)
        dx, dy, dpa = (0.0, 0.0, 0.0) if off is None else (off[0], off[1], off[3])
        shift = cd_inv @ np.array([dx, dy]) / 3600.0
        # A roll change swings the field edge by up to R·dPA; how it swings
        # depends on the WFI's offset from the boresight, so pad for it
        # instead of rotating.
        roll_px = FIELD_RADIUS_ARCSEC * abs(math.radians(dpa)) / pixel_scale
        pad = margin_px + roll_px
        boxes_e = {}
        for sca, p in ref_px.items():
            x, y = p[0] + shift[0], p[1] + shift[1]
            boxes_e[sca] = (x.min() - pad, x.max() + pad,
                            y.min() - pad, y.max() + pad)
        predicted[(e.visit_id, e.exposure)] = boxes_e
    return predicted


def plan_grid(foot: dict, members, ref, *, pixel_scale=DEFAULT_PIXEL_SCALE,
              north_up=False, margin_px=64, near=None,
              near_radius_arcmin=0.0, grid=None):
    """TAN grid covering the reference footprint `foot` shifted to every
    member's MAST pointing. Returns (MosaicGrid, predicted) where
    predicted[(visit_id, exposure)][sca] = (x0, x1, y0, y1), the expected
    bounding box of that input SCA on the grid (before roll margin).

    The tangent point is the centre of the reference footprint. Unless
    `north_up`, the pixel axes follow the detector axes of the reference SCA
    nearest that centre (same parity). `near` = (ra, dec) crops the grid to
    a box of half-width `near_radius_arcmin` (0: one SCA width) around it;
    a (half_x, half_y) pair gives a rectangle along the grid axes (--box).
    `grid` (a MosaicGrid, e.g. from `read_grid`) is used as is instead of
    planning one, so several mosaics share its pixels (`near` still crops).
    """
    from astropy.wcs import WCS

    if not foot:
        raise RuntimeError("no reference SCA could be opened for its WCS")
    if grid is not None:
        w = grid.wcs.deepcopy()
        pixel_scale = abs(np.linalg.det(w.pixel_scale_matrix)) ** 0.5 * 3600
        predicted = _member_boxes(w, foot, members, ref, pixel_scale, margin_px)
        x_lo, x_hi, y_lo, y_hi = 0, grid.nx - 1, 0, grid.ny - 1
    else:
        ra_all = np.concatenate([f['ra'] for f in foot.values()])
        dec_all = np.concatenate([f['dec'] for f in foot.values()])
        v = np.array([np.cos(np.radians(dec_all)) * np.cos(np.radians(ra_all)),
                      np.cos(np.radians(dec_all)) * np.sin(np.radians(ra_all)),
                      np.sin(np.radians(dec_all))]).mean(axis=1)
        ra0 = math.degrees(math.atan2(v[1], v[0])) % 360.0
        dec0 = math.degrees(math.atan2(v[2], math.hypot(v[0], v[1])))

        s = pixel_scale / 3600.0
        if north_up:
            cd = np.array([[-s, 0.0], [0.0, s]])
        else:
            def dist(f):
                dra = (f['ra'].mean() - ra0 + 180.0) % 360.0 - 180.0
                return math.hypot(dra * math.cos(math.radians(dec0)),
                                  f['dec'].mean() - dec0)
            central = min(foot.values(), key=dist)
            cd = s * _polar(central['jac'])

        w = WCS(naxis=2)
        w.wcs.ctype = ['RA---TAN', 'DEC--TAN']
        w.wcs.crval = [ra0, dec0]
        w.wcs.crpix = [1.0, 1.0]
        w.wcs.cd = cd
        w.wcs.cunit = ['deg', 'deg']
        predicted = _member_boxes(w, foot, members, ref, pixel_scale, margin_px)
        b = np.array([bx for boxes_e in predicted.values()
                      for bx in boxes_e.values()])
        x_lo, x_hi = math.floor(b[:, 0].min()), math.ceil(b[:, 1].max())
        y_lo, y_hi = math.floor(b[:, 2].min()), math.ceil(b[:, 3].max())

    if near is not None:
        r = near_radius_arcmin
        rx, ry = (r if isinstance(r, (tuple, list)) else (r, r))
        hx, hy = (((v * 60.0) if v > 0 else SCA_SIZE * pixel_scale / 2.0)
                  / pixel_scale for v in (rx, ry))
        cx, cy = w.wcs_world2pix(np.array([near[0]]), np.array([near[1]]), 0)
        x_lo = max(x_lo, math.floor(cx[0] - hx))
        x_hi = min(x_hi, math.ceil(cx[0] + hx))
        y_lo = max(y_lo, math.floor(cy[0] - hy))
        y_hi = min(y_hi, math.ceil(cy[0] + hy))
        if x_hi <= x_lo or y_hi <= y_lo:
            raise ValueError(f"--near {near[0]} {near[1]} is outside the "
                             f"group's footprint")

    # Re-anchor so the grid starts at pixel (0, 0).
    w.wcs.crpix = [w.wcs.crpix[0] - x_lo, w.wcs.crpix[1] - y_lo]
    for boxes_e in predicted.values():
        for sca, (a, b_, c, d) in boxes_e.items():
            boxes_e[sca] = (a - x_lo, b_ - x_lo, c - y_lo, d - y_lo)
    return MosaicGrid(w, x_hi - x_lo + 1, y_hi - y_lo + 1), predicted


def write_grid(path, grid: MosaicGrid, **info):
    """The grid as JSON (`--write-grid`), for `read_grid` / `--grid-from`."""
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    _write_json(path, dict(info, wcs=grid.wcs.to_header_string(),
                           nx=grid.nx, ny=grid.ny))


def read_grid(path) -> MosaicGrid:
    from astropy.wcs import WCS
    info = _read_json(path)
    return MosaicGrid(WCS(fits.Header.fromstring(info['wcs'])),
                      info['nx'], info['ny'])


def covered_px(grid: MosaicGrid, predicted, keys=None) -> int:
    """Grid pixels in the BLOCK x BLOCK blocks the predicted input boxes
    (of the members `keys`, default all) reach: what the sparse scratch
    can fill, an upper bound."""
    occ = np.zeros((-(-grid.ny // BLOCK), -(-grid.nx // BLOCK)), bool)
    for key, boxes_e in predicted.items():
        if keys is not None and tuple(key) not in keys:
            continue
        for a, b, c, d in boxes_e.values():
            x0, x1 = max(0, math.floor(a)), min(grid.nx - 1, math.ceil(b))
            y0, y1 = max(0, math.floor(c)), min(grid.ny - 1, math.ceil(d))
            if x1 >= x0 and y1 >= y0:
                occ[y0 // BLOCK:y1 // BLOCK + 1, x0 // BLOCK:x1 // BLOCK + 1] = True
    return int(occ.sum()) * BLOCK * BLOCK


# ---------------------------------------------------------------------------
# Accumulators and the per-input window roman_stack's resampler works on
# ---------------------------------------------------------------------------

_NAN_BITS = np.int32(np.array(np.nan, np.float32).view(np.int32))
BLOCK = 1024                     # occupancy / scan block (grid px)


class _RefArray:
    """The registration reference (float32, NaN = no sky yet), stored with
    its bits XOR-ed with NaN's so the zeros of a never-written part of the
    file read back as NaN: the file stays sparse, no NaN fill needed."""

    dtype = np.dtype(np.float32)

    def __init__(self, mm):
        self.mm = mm if mm.dtype == np.int32 else mm.view(np.int32)
        self.shape = mm.shape

    def __getitem__(self, k):
        return (np.asarray(self.mm[k]) ^ _NAN_BITS).view(np.float32)

    def __setitem__(self, k, v):
        v = np.ascontiguousarray(v, dtype=np.float32)
        self.mm[k] = v.view(np.int32) ^ _NAN_BITS

    def flush(self):
        self.mm.flush()


class _Accumulators:
    """Disk-backed Σ W·A, Σ W·B, Σ W²·B·C, NEXP and the registration
    reference for the whole grid.

    The memmaps are sparse files: only pages an input lands on take disk,
    so scratch grows with the covered sky, not the grid's bounding box.
    `occ` marks the BLOCK x BLOCK blocks written to; full-grid passes
    (tiles, binning, coverage, split hand-over) skip the others."""

    def __init__(self, grid: MosaicGrid, scratch: str):
        shape = (grid.ny, grid.nx)

        def mm(name, dtype):
            return np.lib.format.open_memmap(
                os.path.join(scratch, f'{name}.npy'), mode='w+',
                dtype=dtype, shape=shape)

        self.grid = grid
        self.sum_wd = mm('sum_wd', np.float32)
        self.sum_w = mm('sum_w', np.float32)
        self.sum_w2v = mm('sum_w2v', np.float32)
        self.nexp = mm('nexp', np.int16)
        self.ref = _RefArray(mm('ref', np.int32))
        self.occ = np.zeros((-(-grid.ny // BLOCK), -(-grid.nx // BLOCK)), bool)
        self.cx = _axis_samples(0, grid.nx)
        self.cy = _axis_samples(0, grid.ny)

    def mark(self, ys: slice, xs: slice):
        """Blocks touched by the grid region (ys, xs)."""
        if ys.stop > ys.start and xs.stop > xs.start:
            self.occ[ys.start // BLOCK:(ys.stop - 1) // BLOCK + 1,
                     xs.start // BLOCK:(xs.stop - 1) // BLOCK + 1] = True

    def any_in(self, y0, y1, x0=0, x1=None) -> bool:
        """Whether any block of the region was written to."""
        x1 = self.grid.nx if x1 is None else x1
        if y1 <= y0 or x1 <= x0:
            return False
        return bool(self.occ[y0 // BLOCK:(y1 - 1) // BLOCK + 1,
                             x0 // BLOCK:(x1 - 1) // BLOCK + 1].any())

    def blocks(self):
        """(ys, xs) slices of the written blocks."""
        for by, bx in zip(*np.nonzero(self.occ)):
            yield (slice(by * BLOCK, min((by + 1) * BLOCK, self.grid.ny)),
                   slice(bx * BLOCK, min((bx + 1) * BLOCK, self.grid.nx)))

    def flush(self):
        for a in (self.sum_wd, self.sum_w, self.sum_w2v, self.nexp, self.ref):
            a.flush()


class _Window:
    """The part of the grid one input SCA can touch, shaped like
    `roman_stack._Output` so `_resample` / `_register_pair` /
    `_accumulate` run on it unchanged. Coordinates stay those of the whole
    grid (the arrays are the full memmaps), so slices and registration
    shifts are global."""

    sca = 0
    pad = 0

    def __init__(self, acc: _Accumulators, ix: tuple, iy: tuple):
        self.acc = acc
        self.cx = acc.cx[ix[0]:ix[1]]
        self.cy = acc.cy[iy[0]:iy[1]]
        self.sum_wd, self.sum_w = acc.sum_wd, acc.sum_w
        self.sum_w2v, self.nexp, self.ref = acc.sum_w2v, acc.nexp, acc.ref
        self._sky_cache = {}

    def sky(self, shift=None):
        key = None if shift is None else shift.key()
        if key not in self._sky_cache:
            gx, gy = np.meshgrid(self.cx, self.cy)
            if shift is not None:
                dx, dy = shift(gx, gy)
                gx, gy = gx + dx, gy + dy
            self._sky_cache = {key: tuple(self.acc.grid.wcs.wcs_pix2world(
                gx, gy, 0))}
        return self._sky_cache[key]


def _window_for(acc: _Accumulators, inp, margin: float) -> Optional[_Window]:
    """Window around `inp`'s footprint on the grid (+ `margin` px), or None
    if it misses the grid. Evaluating the gwcs inverse only near the SCA
    also keeps its distortion polynomial away from where it diverges."""
    ra, dec = inp.gwcs(_EDGE_X, _EDGE_Y, with_bounding_box=False)
    x, y = acc.grid.to_pixel(ra, dec)
    x_lo, x_hi = x.min() - margin, x.max() + margin
    y_lo, y_hi = y.min() - margin, y.max() + margin
    if x_hi < 0 or y_hi < 0 or x_lo > acc.grid.nx - 1 or y_lo > acc.grid.ny - 1:
        return None

    def idx(c, lo, hi):
        i0 = max(int(np.searchsorted(c, lo, side='right')) - 2, 0)
        i1 = min(int(np.searchsorted(c, hi, side='left')) + 2, len(c))
        return i0, i1

    ix, iy = idx(acc.cx, x_lo, x_hi), idx(acc.cy, y_lo, y_hi)
    if ix[1] - ix[0] < 2 or iy[1] - iy[0] < 2:
        return None
    return _Window(acc, ix, iy)


# ---------------------------------------------------------------------------
# Per-input preparation
# ---------------------------------------------------------------------------

def _needs_zp(inp) -> bool:
    """False for L2s from romancal >= 1.2.0 with CRDS >= roman_0102 (header
    CALVER / CRDSCTX, from roman_stack): their flats/photom are already fixed,
    so the WFI zp table must not be applied (roman_zp_correct.needs_correction).
    Missing keys (older inputs) = corrected, as before."""
    import roman_zp_correct
    hdr = getattr(inp, 'header', None)
    if hdr is None:
        return True
    return roman_zp_correct.needs_correction((hdr.get('CALVER', ''), hdr.get('CRDSCTX', '')))


def _photcal(inp) -> Optional[float]:
    try:
        v = float(inp.header['PHOTMJSR'])
    except (KeyError, TypeError, ValueError):
        return None
    return v if np.isfinite(v) and v > 0 else None


# ---------------------------------------------------------------------------
# WFI flux-scale correction (issue #214)
# ---------------------------------------------------------------------------
#
# calib/wfi_zp_correction_*.ecsv (notes/zp_correction_roman_phot_plan_2026-11-04.md):
# one row per filter x SCA. L2 MJy/sr images read too faint or too bright by
# a per-SCA level (the CRDS flats aren't normalised to 1 per SCA while photom
# carries the level too) and a per-filter throughput (photom = end-of-life).
# Corrected image = image x k, k = 10^(-0.4 dmag); roman-phot adds the same
# dmag to its zp_ab, so a star measured on the mosaic and on the L2 SCA agree.
# The default table is the newest by name, as in roman-phot.

ZP_CALIB_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calib')
ZP_TABLE_GLOB = 'wfi_zp_correction_*.ecsv'


def default_zp_table(calib_dir=ZP_CALIB_DIR) -> Optional[str]:
    """Newest calib/wfi_zp_correction_*.ecsv (names carry the date), or None."""
    import glob
    hits = sorted(glob.glob(os.path.join(calib_dir, ZP_TABLE_GLOB)))
    return hits[-1] if hits else None


LFLAT_CALIB_DIR = os.path.join(ZP_CALIB_DIR, 'lflat')


def find_flat_correction(spec, filt, calib_dir=LFLAT_CALIB_DIR):
    """Flat-correction path for a group of filter `filt`, or None.

    spec None = automatic: calib/lflat/lflat_<FILTER>.json if it exists
    (None for filters without one, e.g. GRISM/PRISM). spec a folder of
    L-flat JSONs: its lflat_<FILTER>.json (None if missing). spec a
    `roman-lflat merge` folder (flatcorr_scaNN.fits) or a JSON file: used
    as given, for every group."""
    import glob
    folder = calib_dir if spec is None else spec
    if spec is not None and not os.path.isdir(spec):
        return spec
    if spec is not None and glob.glob(os.path.join(spec, 'flatcorr_sca*.fits')):
        return spec
    f = os.path.join(folder, f'lflat_{str(filt).upper()}.json')
    return f if os.path.isfile(f) else None


def flat_has_zp(flat) -> bool:
    """True when an L-flat was fitted on magnitudes that already had the WFI
    zp correction (roman-phot catalogs; `mag_zp_correction.applied` in the
    JSON): its SCA steps are what is left after k[filter, SCA], so the mosaic
    applies both in full. False (MAST L4 catalogs, merge folders, older JSONs
    without the field): the L-flat carries the SCA steps, only the filter
    level of k is applied, so they aren't corrected twice."""
    meta = getattr(flat, 'meta', None) or {}
    return bool((meta.get('mag_zp_correction') or {}).get('applied', False))


class ZpCorrection:
    """Flux factor per input SCA from a WFI zp correction table.

    mode 'sca': k[filter, sca] as tabulated (both the SCA-to-SCA level and
    the filter's throughput). mode 'level': one k per filter, the geometric
    mean of the filter's tabulated SCAs, for when --flat-correction already
    carries the SCA-to-SCA steps (a roman-lflat L-flat measures the same
    per-SCA levels; applying both would correct them twice). Filters not in
    the table (GRISM, PRISM, DARK) get k = 1."""

    def __init__(self, path, mode='sca'):
        import csv as _csv
        if mode not in ('sca', 'level'):
            raise ValueError(f"mode {mode!r}: 'sca' or 'level'")
        self.path = os.path.abspath(path)
        self.name = os.path.basename(path)
        self.mode = mode
        self.dmag = {}
        with open(path, newline='') as fh:
            lines = [ln for ln in fh.read().splitlines()
                     if ln.strip() and not ln.startswith('#')]
        rows = list(_csv.reader(lines, delimiter=' ', quotechar='"',
                                skipinitialspace=True))
        if rows:
            head = rows[0]
            for r in rows[1:]:
                d = dict(zip(head, r))
                try:
                    key = (str(d['filter']).upper(), int(d['sca']))
                    dm = float(d['dmag'])
                except (KeyError, ValueError) as e:
                    raise ValueError(f'{path}: bad row {r}: {e}') from None
                if math.isfinite(dm):
                    self.dmag[key] = dm
        if not self.dmag:
            raise ValueError(f'{path}: no (filter, sca, dmag) rows')
        self.level = {}
        for f in {k[0] for k in self.dmag}:
            self.level[f] = float(np.mean([v for (ff, _), v in self.dmag.items()
                                           if ff == f]))

    def lookup(self, filter_name, sca):
        """(k, dmag) for one input SCA; (1.0, 0.0) when not in the table."""
        f = str(filter_name or '').upper()
        dm = (self.level.get(f) if self.mode == 'level'
              else self.dmag.get((f, int(sca))))
        if dm is None:
            return 1.0, 0.0
        return 10.0 ** (-0.4 * dm), dm

    def describe(self):
        what = ('per filter x SCA' if self.mode == 'sca' else
                'focal-plane level per filter only (SCA steps left to '
                '--flat-correction)')
        return f'{self.name} ({what})'


class IceCorrection:
    """--ice-correction: per input SCA, the flux factor P(t_ref) / P(t_exp) of
    the car-190 public ice model (roman_ice_public, flat-F_nu factor x gray),
    on a `n` x `n` cell grid per SCA, bilinear onto the detector pixels.
    t_ref = when the zp table x L-flat were calibrated: the L-flat is fitted
    on zp-corrected magnitudes of its program (1006), so k x L is right at
    that program's epoch; at any other time the ice has changed by
    P(t_exp) / P(t_ref)."""

    def __init__(self, version, ref_time, n=32):
        import roman_ice_public as rip
        self.rip = rip
        self.version = version
        self.ref_time = np.datetime64(str(ref_time).replace('Z', ''), 's')
        self.n = int(n)
        self.m, self.core, man = rip.load_release(version)
        self.last_epoch = man.get('last_epoch_utc')
        self._cache = {}

    def _map(self, sca, filt, t):
        key = (int(sca), filt, str(t))
        if key not in self._cache:
            self._cache[key] = self.rip.sca_map(self.m, self.core, sca, filt,
                                                t, self.n)
        return self._cache[key]

    @staticmethod
    def mid_time(exp):
        t0 = np.datetime64(str(exp.exposure_start_time).replace('Z', '')[:26], 'ms')
        dt = float(exp.exposure_time or 0.0)
        return (t0 + np.timedelta64(int(dt * 500), 'ms')).astype('datetime64[s]')

    def factor(self, inp):
        """(full-resolution factor on inp.data's pixels, its median)."""
        from scipy.ndimage import map_coordinates
        filt = str(inp.exp.optical_element).upper()
        c, pr = self._map(inp.sca, filt, self.ref_time)
        _, pt = self._map(inp.sca, filt, self.mid_time(inp.exp))
        g = pr / pt
        ny, nx = inp.data.shape
        x0, y0 = inp.origin
        step = c[1] - c[0]
        iy = (np.arange(y0, y0 + ny) - c[0]) / step
        ix = (np.arange(x0, x0 + nx) - c[0]) / step
        Y, X = np.meshgrid(iy, ix, indexing='ij')
        full = map_coordinates(g, [Y, X], order=1, mode='nearest')
        return full.astype(np.float32), float(np.median(g))

    def describe(self):
        return (f'car-190 ice model {self.version} (last epoch '
                f'{self.last_epoch}), P(t_ref={self.ref_time}) / P(t_exp), '
                f'{self.n}x{self.n} cells per SCA, flat F_nu')


def zp_correction_from_args(path, disabled, flat=None):
    """The ZpCorrection for the CLI options (None = off). With a flat
    correction the per-SCA part is left to it ('level' mode)."""
    if disabled:
        return None
    path = path or default_zp_table()
    if not path:
        raise ValueError(f'no {ZP_TABLE_GLOB} in {ZP_CALIB_DIR}')
    return ZpCorrection(path, mode='level' if flat is not None else 'sca')


def _sky_level(inp) -> float:
    """Sigma-clipped median of the input's clean pixels (its own units)."""
    from astropy.stats import sigma_clipped_stats
    good = (inp.mask > 0) & (inp.jump == 0)
    vals = inp.data[good][::13]
    if vals.size < 100:
        return 0.0
    _, med, _ = sigma_clipped_stats(vals, sigma=3.0, maxiters=5)
    return float(med)


def _trim_edges(inp, n: int):
    """In place: drop the outer `n` rows and columns of the SCA (in
    detector pixels, so crops keep only the edges they still contain)."""
    if n <= 0:
        return
    ny, nx = inp.data.shape
    x0, y0 = inp.origin
    keep = np.zeros((ny, nx), dtype=bool)
    ya, yb = max(0, n - y0), min(ny, SCA_SIZE - n - y0)
    xa, xb = max(0, n - x0), min(nx, SCA_SIZE - n - x0)
    if ya < yb and xa < xb:
        keep[ya:yb, xa:xb] = True
    for a in (inp.data, inp.mask, inp.var):
        a[~keep] = 0.0
    inp.jump[~keep] = 0


def _feather(inp, n: int, edge_trim: int = 0):
    """In place: taper the input's mask (its weight per pixel) from ~0 at
    the (trimmed) SCA edge to 1 at `n` px in, smoothstep, on the detector
    grid. A/B is unchanged by the mask, so values stay unbiased; whatever
    step is left between detectors blends over `n` px instead of jumping."""
    if n <= 0:
        return
    ny, nx = inp.data.shape
    x0, y0 = inp.origin

    def ramp(det):
        d = np.minimum(det - edge_trim, SCA_SIZE - 1 - edge_trim - det)
        t = np.clip((d + 0.5) / n, 0.0, 1.0)
        return (t * t * (3.0 - 2.0 * t)).astype(np.float32)

    tx = ramp(np.arange(x0, x0 + nx, dtype=np.float32))
    ty = ramp(np.arange(y0, y0 + ny, dtype=np.float32))
    inp.mask *= np.minimum(ty[:, None], tx[None, :])


def _prepare(inp, mjy: bool, sky: str, edge_trim: int = 0, feather: int = 0,
             zp=None):
    """In place: edge trim, feather, MJy/sr units (x the WFI flux-scale
    correction k when `zp`, a `ZpCorrection`, is given) and per-SCA sky
    subtraction. Returns (photcal or None, sky level subtracted, in output
    units, k, dmag). DN/s inputs (no PHOTMJSR) are not corrected: the table
    is relative to CRDS photom."""
    _trim_edges(inp, edge_trim)
    _feather(inp, feather, edge_trim)
    cal = _photcal(inp) if mjy else None
    if mjy and cal is None:
        raise ValueError("no PHOTMJSR")
    k, dmag = 1.0, 0.0
    if cal is not None:
        if zp is not None and _needs_zp(inp):
            k, dmag = zp.lookup(inp.exp.optical_element, inp.sca)
        f = cal * k
        inp.data *= np.float32(f)
        inp.var *= np.float32(f * f)
        inp.weight /= f * f
        ice = getattr(zp, 'ice', None)
        if ice is not None:
            g, gmed = ice.factor(inp)
            inp.data *= g
            inp.var *= g * g
            inp.weight /= gmed * gmed      # scalar per input (roman_stack)
            _log(f"  SCA {inp.sca:02d}: ice factor P(ref)/P(exp) median "
                 f"{gmed:.4f} (range {g.min():.4f}-{g.max():.4f})")
    level = 0.0
    if sky == 'match':
        level = _sky_level(inp)
        inp.data -= np.float32(level) * inp.mask
    return cal, level, k, dmag


def _fill_ref(acc: _Accumulators, res):
    """Sky not yet on the registration reference takes this input's values."""
    ys, xs = res[0], res[1]
    cur = np.asarray(acc.ref[ys, xs])
    acc.ref[ys, xs] = np.where(np.isfinite(cur), cur, _value(res))


DRIZZLE_PIXFRAC = 0.7     # --pixfrac default (romancal's 1.0 blurs at 0.055")
_DRIZ_STEP = 16           # input-pixel spacing of the gwcs evaluation grid
_DRIZ_BAND = 512          # input rows per drizzle call (bounds memory)


def _drizzle(acc: _Accumulators, inp, shift=None, pixfrac=DRIZZLE_PIXFRAC):
    """Drizzle `inp` onto the grid (square kernel, `drizzle` package, the C
    code romancal uses). Returns (ys, xs, A, B, C) like `_resample`, so
    `_accumulate` takes it unchanged: B = drizzle weight (overlap area x
    input mask x jump factor, in input-pixel units so a fully covered
    output pixel has B ≈ 1; it varies across the drop pattern),
    A = B x value, C = drizzled variance.

    Pixel map: input pixel -> sky (L2 gwcs) -> grid pixel X', evaluated
    every _DRIZ_STEP px and bilinearly upsampled. `shift` (the `_Shift`
    the registration measured: the input's stars sit at X + d(X) after
    the WCS mapping) is removed: X = X' - d(X), with d(X) ≈ d(X' - d(X')).
    Done in row bands of the input so the full-SCA float64 maps never sit
    in memory at once."""
    from drizzle.resample import Drizzle
    from roman_fits import STACK_JUMP_WEIGHT
    from roman_stack import _lin_matrix

    ny, nx = inp.data.shape
    ox, oy = inp.origin
    cx = np.unique(np.r_[np.arange(0, nx, _DRIZ_STEP), nx - 1]).astype(float)
    cy = np.unique(np.r_[np.arange(0, ny, _DRIZ_STEP), ny - 1]).astype(float)
    gx, gy = np.meshgrid(cx + ox, cy + oy)
    ra, dec = inp.gwcs(gx, gy, with_bounding_box=False)
    X, Y = acc.grid.to_pixel(ra, dec)
    X, Y = np.asarray(X, float), np.asarray(Y, float)
    if shift is not None:
        dx, dy = shift(X, Y)
        dx, dy = shift(X - dx, Y - dy)
        X, Y = X - dx, Y - dy
    ok = np.isfinite(X) & np.isfinite(Y)
    if not ok.all():
        return None                   # gwcs failed somewhere on the SCA
    G = acc.grid
    x0 = max(int(np.floor(X.min())) - 2, 0)
    x1 = min(int(np.ceil(X.max())) + 3, G.nx)
    y0 = max(int(np.floor(Y.min())) - 2, 0)
    y1 = min(int(np.ceil(Y.max())) + 3, G.ny)
    if x1 <= x0 or y1 <= y0:
        return None
    mx = _lin_matrix(np.arange(nx, dtype=float), cx)
    f = np.where(inp.jump > 0, STACK_JUMP_WEIGHT, 1.0).astype(np.float32)
    wmap = (inp.mask * f).astype(np.float32)
    del f
    d = Drizzle(kernel='square', out_shape=(y1 - y0, x1 - x0), fillval=0.0,
                fillval2=0.0, disable_ctx=True)
    for a in range(0, ny, _DRIZ_BAND):
        b = min(a + _DRIZ_BAND, ny)
        my = _lin_matrix(np.arange(a, b, dtype=float), cy)
        pm = np.empty((b - a, nx, 2), np.float64)
        pm[..., 0] = my @ X @ mx.T - x0
        pm[..., 1] = my @ Y @ mx.T - y0
        if not (wmap[a:b] > 0).any():
            continue
        d.add_image(np.ascontiguousarray(inp.data[a:b], np.float32),
                    exptime=1.0, pixmap=pm,
                    data2=np.ascontiguousarray(inp.var[a:b], np.float32),
                    weight_map=np.ascontiguousarray(wmap[a:b]),
                    pixfrac=pixfrac, in_units='cps', scale=1.0)
        del pm
    # drizzle's weight is overlap area in output pixels; one input pixel
    # covers `area` of them. Scaled so B ≈ 1 under a fully covered input,
    # as for the bilinear path, which the err map (Σ w²·B·C) assumes.
    jx = np.gradient(X, cx, axis=1), np.gradient(Y, cx, axis=1)
    jy = np.gradient(X, cy, axis=0), np.gradient(Y, cy, axis=0)
    area = float(np.median(np.abs(jx[0] * jy[1] - jx[1] * jy[0])))
    B = np.asarray(d.out_wht, np.float32) * np.float32(area)
    if not (B > 0).any():
        return None
    A = np.asarray(d.out_img, np.float32) * B
    C = d.out_img2
    C = np.asarray(C[0] if isinstance(C, (list, tuple)) else C, np.float32)
    return slice(y0, y1), slice(x0, x1), A, B, C


# ---------------------------------------------------------------------------
# Driver: accumulate one group
# ---------------------------------------------------------------------------

def load_sky_offsets(path: str) -> dict:
    """{(visit_id, exposure, sca): (offset, gain)} from the mosaic_inputs.csv
    of a --sky-solve-only run (a folder: its filter_*/mosaic_inputs.csv)."""
    import csv
    import glob as _glob
    if os.path.isdir(path):
        found = sorted(_glob.glob(os.path.join(path, '**', 'mosaic_inputs.csv'),
                                  recursive=True))
        if len(found) != 1:
            raise ValueError(f"--sky-offsets {path}: expected one "
                             f"mosaic_inputs.csv, found {len(found)}")
        path = found[0]
    out = {}
    with open(path) as fh:
        for r in csv.DictReader(fh):
            o, g = r.get('sky_offset', ''), r.get('sky_gain', '')
            if o in ('', 'nan') or r.get('used') == 'False':
                continue
            out[(str(r['visit_id']), int(r['exposure']), int(r['in_sca']))] = (
                float(o), float(g) if g not in ('', 'nan') else 1.0)
    if not out:
        raise ValueError(f"--sky-offsets {path}: no sky_offset values "
                         f"(not a --sky overlap run?)")
    _log(f"--sky-offsets: {len(out)} input offsets from {path}")
    return out


def _apply_sky_offset(inp, exp, sky_offsets):
    """In place: data → g·data − o, var → g²·var. The resampling takes
    A = interp(m·d), B = interp(m), so this gives g·A − o·B exactly, the
    same as --sky overlap's own apply step (m may be fractional with
    --feather, hence a plain constant, not o·m). An input the solve did not
    have keeps its calibrated level (logged)."""
    key = (str(exp.visit_id), int(exp.exposure), int(inp.sca))
    if key not in sky_offsets:
        _log(f"  SCA {inp.sca:02d}: not in --sky-offsets; level kept")
        inp.sky_solved = dict(sky_offset=np.nan, sky_gain=np.nan)
        return
    o, g = sky_offsets[key]
    if g != 1.0:
        inp.data *= np.float32(g)
        inp.var *= np.float32(g * g)
    inp.data -= np.float32(o)
    inp.sky_solved = dict(sky_offset=round(o, 7), sky_gain=round(g, 6))


def accumulate_group(exposures, missions, grid: MosaicGrid, acc: _Accumulators,
                     *, predicted=None, scas=None, weight='ivar',
                     register=True, max_shift_reg=50.0, max_post=0.5,
                     sky='match', max_workers=3, retry_waits=(60, 180),
                     destripe=None, edge_trim=0, feather=0, start=0,
                     ref_exp=None, n_total=None, store=None, pattern=None,
                     flat=None, clean=None, zp=None, sky_offsets=None,
                     drizzle=None):
    """Resample every SCA of `exposures` onto `grid` and add it to `acc`.
    `drizzle`: None (bilinear resampling, the default), or {'pixfrac': p}:
    what is added to the mosaic is drizzled instead (`_drizzle`), with the
    registration shift measured on the bilinear resampling; registration,
    the registration reference and --sky overlap keep the bilinear one.
    `sky_offsets`: {(visit_id, exposure, sca): (offset, gain)} from a
    --sky-solve-only run (`load_sky_offsets`); each input becomes
    gain·data − offset before resampling (--sky-offsets, with --sky keep).
    SCAs that fail to stream (MAST has 401/5xx spells lasting minutes) are
    tried again after each wait in `retry_waits` (seconds). `destripe`:
    None, or `roman_destripe.row_offsets` keyword arguments. `edge_trim`:
    outer rows/columns of each input SCA left out. `feather`: weight taper
    width (px) inside that edge. `store`: an `_OverlapStore` that keeps
    every accumulated input for --sky overlap. `pattern`: {sca: detector
    pattern (DN/s)} subtracted from every input first (--selfcal).
    `flat`: callable sca -> correction array (--flat-correction), the
    data and err multiplied by it on the detector grid. `clean`: a
    `roman_clean.Cleaner` run on every input SCA as it streams (--clean).
    `zp`: a `ZpCorrection` (WFI flux-scale table), each input's MJy/sr x its k.

    A split run (`run_split_stage`) passes one chunk of the group:
    `exposures` are members `start`, `start` + 1, ... of a group of
    `n_total` whose first exposure is `ref_exp`; only member 0 is the
    unregistered reference.

    Returns (members rows, input rows, units string, skies) where skies are
    the subtracted sky levels; their median (`_sky0`) is added back at
    write time."""
    exposures = list(exposures)
    ref_exp = exposures[0] if ref_exp is None else ref_exp
    n_total = len(exposures) if n_total is None else n_total
    margin = max_shift_reg + 2 * _COARSE_STEP
    members, rows, skies = [], [], []
    mjy = None
    t0 = time.perf_counter()
    n_done = 0

    for i, exp in enumerate(exposures, start):
        off = pointing_offset(exp, ref_exp) or (np.nan,) * 4
        members.append(dict(
            index=i, visit_id=exp.visit_id, exposure=exp.exposure,
            filter=exp.optical_element, start=str(exp.exposure_start_time),
            exptime=exp.exposure_time, dx_arcsec=round(off[0], 3),
            dy_arcsec=round(off[1], 3), dpa_deg=round(off[3], 4)))
        _log(f"[{i + 1}/{n_total}] {exp.visit_id}/{exp.exposure:04d} "
             f"offset dx={off[0]:.2f}\" dy={off[1]:.2f}\" dPA={off[3]:.3f}°")
        fits_done, deferred = [], []
        expected = _wanted_scas(exp, predicted, grid, scas)
        seen = set()
        failed = []
        def _commit(inp, win, res, row, cal, level, zp_k, zp_dmag, t_in,
                    shift=None, src=None):
            # `src`: the pixels to drizzle when they are not `inp` itself
            # (a deferred pair keeps a cropped copy).
            nonlocal n_done
            add = res
            if res is not None and drizzle is not None:
                add = _drizzle(acc, inp if src is None else src, shift,
                               **drizzle)
                if add is None:
                    row.update(used=False, note=(row['note'] + '; ' if
                               row['note'] else '') + 'drizzle failed; left out')
                    res = None
            if res is not None:
                if row.get('registered') and not np.isfinite(row['dx_fit']):
                    sh = _borrowed(fits_done)
                    cx = (res[1].start + res[1].stop) / 2.0
                    cy = (res[0].start + res[0].stop) / 2.0
                    d = sh(cx, cy)
                    row.update(dx_fit=round(float(d[0]), 3),
                               dy_fit=round(float(d[1]), 3))
                _accumulate(win, add, inp.weight)
                acc.mark(add[0], add[1])
                acc.mark(res[0], res[1])
                _fill_ref(acc, res)
                skies.append(level)
                if store is not None:
                    store.add(res, inp.weight, row,
                              None if add is res else add)
            row.pop('out_sca', None)
            if clean is not None:
                row.update(clean.row_for(exp, inp.sca))
            if sky_offsets is not None:
                row.update(getattr(inp, 'sky_solved', {}))
            if drizzle is not None:
                row['kernel'] = f"drizzle {drizzle['pixfrac']:g}"
            row.update(photmjsr=cal, zp_k=round(zp_k, 6),
                       zp_dmag=round(zp_dmag, 5), sky=round(level, 6),
                       x0=res[1].start if res is not None else -1,
                       y0=res[0].start if res is not None else -1,
                       seconds=round(time.perf_counter() - t_in, 1))
            rows.append(row)
            n_done += 1
            _log(_fmt(row))

        for inp in _inputs_with_retry(exp, missions, expected, seen,
                                      weight=weight, max_workers=max_workers,
                                      waits=retry_waits, destripe=destripe,
                                      pattern=pattern, flat=flat,
                                      clean=clean):
            t_in = time.perf_counter()
            seen.add(inp.sca)
            if mjy is None:
                mjy = _photcal(inp) is not None
                _log(f"  units: {'MJy/sr (PHOTMJSR per SCA)' if mjy else 'DN/s (no PHOTMJSR)'}")
                if zp is not None:
                    _log(f"  flux-scale correction: {zp.describe()}" if mjy else
                         "  flux-scale correction: not applied (DN/s inputs)")
            try:
                cal, level, zp_k, zp_dmag = _prepare(inp, mjy, sky, edge_trim,
                                                     feather, zp=zp)
            except ValueError as e:
                _log(f"  SCA {inp.sca:02d}: {e}; skipped")
                continue
            if sky_offsets is not None:
                _apply_sky_offset(inp, exp, sky_offsets)
            win = _window_for(acc, inp, margin)
            res = None if win is None else _resample(win, inp)
            if res is None:
                continue
            shift = None
            if i == 0:
                row = _row(exp, inp, win, note='reference')
            elif not register:
                row = _row(exp, inp, win, note='WCS only')
            else:
                n_fit = len(fits_done)
                res, row = _register_pair(win, inp, res, exp, max_shift_reg,
                                          max_post, fits_done, deferred)
                if len(fits_done) > n_fit:
                    shift = fits_done[-1][1]
                if (row is not None and not row['used'] and _BORROW_ON_FAIL
                        and row['note'].endswith('; left out')):
                    # Its own fit failed (> --max-shift, or still off after
                    # correction). Held until the exposure's other SCAs are
                    # measured (they arrive in any order), then given their
                    # median correction if that leaves <= _BORROW_MAX_POST.
                    failed.append((inp, win, row, cal, level, zp_k, zp_dmag,
                                   t_in))
                    continue
                if deferred:
                    # Nothing on the grid under this SCA yet: borrow the
                    # exposure's correction (or keep the WCS) right away
                    # rather than hold a full SCA until the exposure ends.
                    _, cin, row = deferred.pop()
                    shift = _borrowed(fits_done)
                    res = _resample(win, cin, shift=shift)
                    if fits_done:
                        row.update(registered=True)
                        row['note'] += (f'; correction borrowed from '
                                        f'{len(fits_done)} measured SCA(s)')
                    else:
                        row['note'] += '; nothing measured yet, WCS only'
                    # The deferred pair is the cropped copy `cin`.
                    _commit(inp, win, res, row, cal, level, zp_k, zp_dmag,
                            t_in, shift, src=cin)
                    del cin, inp, res, win
                    continue
            _commit(inp, win, res, row, cal, level, zp_k, zp_dmag, t_in,
                    shift)
            del inp, res, win
        for (inp, win, row, cal, level, zp_k, zp_dmag, t_in) in failed:
            res = None
            why = row['note'].replace('; left out', '')
            shift = _borrowed(fits_done)
            if fits_done:
                res_b = _resample(win, inp, shift=shift)
                post = None if res_b is None else _measure_shift(
                    np.asarray(win.ref[res_b[0], res_b[1]]), _value(res_b))
                if res_b is not None:
                    left = None if post is None else math.hypot(*post[:2])
                    if post is not None:
                        row.update(dx_post=round(post[0], 3),
                                   dy_post=round(post[1], 3))
                    if left is not None and left > _BORROW_MAX_POST:
                        row['note'] = (f"own fit rejected ({why}); borrowed "
                                       f"correction leaves {left:.2f} px "
                                       f"(> {_BORROW_MAX_POST:g}); left out")
                    else:
                        res = res_b
                        row.update(used=True, registered=True, note=(
                            f"own fit rejected ({why}); correction borrowed "
                            f"from {len(fits_done)} measured SCA(s)"
                            + ('' if left is None else f"; {left:.2f} px left")))
            _commit(inp, win, res, row, cal, level, zp_k, zp_dmag, t_in,
                    shift)
            del inp, res, win
        failed.clear()
        acc.flush()
        missing = sorted(expected - seen)
        members[-1]['missing_scas'] = ' '.join(f'{m:02d}' for m in missing)
        if missing:
            _log(f"  WARNING: SCA(s) {missing} of this exposure never "
                 f"streamed; the mosaic has less coverage there")
        el = time.perf_counter() - t0
        _log(f"  exposure {i + 1}/{n_total} done; {n_done} input SCA(s) "
             f"in {el / 60:.1f} min")

    units = None if mjy is None else ('MJy/sr' if mjy else 'DN/s')
    return members, rows, units, skies


def _sky0(skies, sky) -> float:
    """Common sky level added back at write time: the median of the levels
    subtracted from the input SCAs (0 unless --sky match)."""
    return float(np.median(skies)) if (len(skies) and sky == 'match') else 0.0


# ---------------------------------------------------------------------------
# --selfcal: fixed detector pattern from the group's own inputs
# ---------------------------------------------------------------------------
#
# Repeats at one pointing share a pattern tied to the detector (flat or dark
# residuals, unflagged warm pixels) that stacking only averages over
# distinct pointings. Per SCA, on the detector grid: each input minus its
# clipped sky, averaged per pointing; a first median over pointings (sources
# move, the pattern doesn't); sources found on each pointing mean minus that
# median (so pattern pixels are not masked as sources), grown and masked;
# median again; minus its own median, so the sky level is untouched. Pixels
# with fewer than `min_pointings` measured pointings get 0.

SELFCAL_CSV = 'mosaic_selfcal.csv'
SELFCAL_MIN_POINTINGS = 5
_SELFCAL_ROWS = 64            # rows per block of the median over pointings


def pointing_index(exps, tol_arcsec=1.0) -> list:
    """Pointing number of each exposure: greedy, within `tol_arcsec` of a
    pointing's first exposure (as `_n_pointings`)."""
    firsts, idx = [], []
    for e in exps:
        for k, s in enumerate(firsts):
            if (pointing_offset(e, s) or (0, 0, np.inf, 0))[2] <= tol_arcsec:
                idx.append(k)
                break
        else:
            firsts.append(e)
            idx.append(len(firsts) - 1)
    return idx


def _wanted_scas(exp, predicted, grid, scas) -> set:
    """The exposure's SCAs that land on the grid (all when nothing was
    predicted for it)."""
    boxes = (predicted or {}).get((exp.visit_id, exp.exposure), {})

    def want(sca):
        b = boxes.get(sca)
        return b is None or not (b[1] < 0 or b[3] < 0 or b[0] > grid.nx - 1
                                 or b[2] > grid.ny - 1)
    return {s for s in exp.scas if (scas is None or s in scas) and want(s)}


def selfcal_scratch_bytes(exps) -> int:
    """Scratch for one SCA's per-pointing sums (float32) and counts (uint8)."""
    return (max(pointing_index(exps)) + 1) * SCA_SIZE * SCA_SIZE * 5


def _selfcal_input(dm):
    """(data minus clipped sky, usable mask) of one streamed SCA, DN/s."""
    from astropy.stats import sigma_clipped_stats
    from roman_fits import stack_dq_classes
    data = np.asarray(dm.data[...], dtype=np.float32)
    try:
        dq = np.asarray(dm.dq[...])
    except (AttributeError, KeyError):
        dq = None
    bad, jump = stack_dq_classes(dq, data)
    good = ~bad & ~jump
    vals = data[good][::13]
    if vals.size < 1000:
        return None, None
    _, med, _ = sigma_clipped_stats(vals, sigma=3.0, maxiters=5)
    data -= np.float32(med)
    return data, good


def _nanmedian_blocks(cube, out, nuse, min_n):
    """Median over axis 0 of a (P, ny, nx) memmap, block by block; pixels
    with fewer than `min_n` finite values get NaN."""
    import warnings
    for y0 in range(0, cube.shape[1], _SELFCAL_ROWS):
        blk = np.asarray(cube[:, y0:y0 + _SELFCAL_ROWS])
        n = np.isfinite(blk).sum(axis=0)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)
            m = np.nanmedian(blk, axis=0)
        m[n < min_n] = np.nan
        out[y0:y0 + _SELFCAL_ROWS] = m
        if nuse is not None:
            nuse[y0:y0 + _SELFCAL_ROWS] = np.minimum(n, 255)


SELFCAL_MASKS = ('basic', 'strong')
# 'strong' (opt-in, 2026-12-07, PID 1084): bright stars and galaxy wings leaked
# into 'basic' patterns (WFI08 star + spikes, WFI07/09 halo blobs), because the
# per-block threshold rises with the wings and a 2-px grow misses them.
# Pass 1 = basic. Pass 2 looks for sources in a smooth_px x smooth_px boxcar
# of (pointing mean − pass-1 pattern): smoothing brings faint wings above
# the threshold and kills single hot pixels / cosmic-ray residues, which
# per-pixel σ rules turned into boxes everywhere (tests v2/v3).
_STRONG = dict(smooth_px=9, sigma=3.0, grow=4, bright_sigma=300.0,
               bright_grow=64, passes=2)


def _strong_extra_mask(r, ok):
    """Pass-2 mask of one residual r = pointing mean − pattern (NaN = unusable):
    smoothed > sigma·σ_s grown `grow` px, plus a ±bright_grow box around
    smoothed cores > bright_sigma·σ_s. Returns (mask, (frac_faint, frac_bright))."""
    from scipy.ndimage import maximum_filter, uniform_filter, median_filter
    from astropy.stats import sigma_clipped_stats
    k = _STRONG
    n = k['smooth_px']
    # 3x3 median first: isolated hot pixels / CR residues vanish, extended
    # light and stars (FWHM ≥ 1.5 px) stay
    v = median_filter(np.where(ok, r, 0.0).astype(np.float32), size=3)
    wsum = uniform_filter(ok.astype(np.float32), n)
    with np.errstate(invalid='ignore', divide='ignore'):
        rs = uniform_filter(v, n) / wsum
    good = ok & (wsum > 0.5)
    _, med, sig = sigma_clipped_stats(rs[good][::13], sigma=3.0, maxiters=5)
    with np.errstate(invalid='ignore'):
        faint = good & (rs > med + k['sigma'] * sig)
        bright = good & (rs > med + k['bright_sigma'] * sig)
    faint = maximum_filter(faint, size=2 * k['grow'] + 1)
    b = 8
    H, W = -(-r.shape[0] // b), -(-r.shape[1] // b)
    pad = np.zeros((H * b, W * b), bool); pad[:r.shape[0], :r.shape[1]] = bright
    bb = pad.reshape(H, b, W, b).any(axis=(1, 3))
    g = max(1, k['bright_grow'] // b)
    bb = maximum_filter(bb, size=2 * g + 1)
    bmask = np.repeat(np.repeat(bb, b, 0), b, 1)[:r.shape[0], :r.shape[1]]
    return faint | bmask, (float(faint[ok].mean()), float(bmask[ok].mean()))


def _selfcal_sca(sca, tasks, n_point, missions, scratch, *, workers,
                 min_pointings, nsigma=3.0, grow=2, mask='basic'):
    """Pattern of one SCA from `tasks` = [(exp, filename, pointing)].
    Returns (pattern float32 with NaN, pointings used per pixel uint8,
    info dict)."""
    from scipy.ndimage import maximum_filter
    from roman_destripe import _local_threshold
    from concurrent.futures import FIRST_COMPLETED, wait
    from astropy.stats import sigma_clipped_stats
    from roman_fits import _stream_one_sca

    shape = (n_point, SCA_SIZE, SCA_SIZE)
    base = os.path.join(scratch, f'selfcal_sca{sca:02d}')
    sums = np.lib.format.open_memmap(base + '_sum.npy', 'w+', np.float32, shape)
    cnts = np.lib.format.open_memmap(base + '_n.npy', 'w+', np.uint8, shape)
    n_files = 0

    def work(exp, fname):
        _, dm = _stream_one_sca(sca, fname, missions)
        if dm is None:
            return None
        try:
            return _selfcal_input(dm)
        except Exception as e:
            _log(f"  selfcal SCA {sca:02d} {exp.visit_id}/{exp.exposure}: "
                 f"{type(e).__name__}: {e}; skipped")
            return None, None
        finally:
            close_streams({sca: dm})

    pending = list(tasks)
    with ThreadPoolExecutor(max_workers=max(1, workers)) as pool:
        running = {}
        while pending or running:
            while pending and len(running) < workers:
                exp, fname, p = pending.pop(0)
                running[pool.submit(work, exp, fname)] = p
            done, _ = wait(set(running), return_when=FIRST_COMPLETED)
            for fut in done:
                p = running.pop(fut)
                data, good = fut.result() or (None, None)
                if data is None:
                    continue
                s = np.asarray(sums[p])
                s[good] += data[good]
                sums[p] = s
                c = np.asarray(cnts[p])
                c[good] = np.minimum(c[good].astype(np.int16) + 1, 255)
                cnts[p] = c
                n_files += 1
                del data, good, s, c

    # Per-pointing means (NaN = nothing measured), in place.
    for p in range(n_point):
        c = np.asarray(cnts[p])
        with np.errstate(invalid='ignore', divide='ignore'):
            sums[p] = np.where(c > 0, np.asarray(sums[p]) / c, np.nan)
    del cnts
    first = np.empty((SCA_SIZE, SCA_SIZE), np.float32)
    _nanmedian_blocks(sums, first, None, min_pointings)
    ref = np.where(np.isfinite(first), first, 0.0).astype(np.float32)
    strong = mask == 'strong'
    passes = _STRONG['passes'] if strong else 1
    pattern = np.empty((SCA_SIZE, SCA_SIZE), np.float32)
    nuse = np.empty((SCA_SIZE, SCA_SIZE), np.uint8)
    for it in range(passes):
        # pass 0: residual about the first median; later passes: about the
        # pattern so far (leaked sources no longer hide in the reference).
        # Masks only grow: masked pixels are NaN in `sums` from then on.
        masked, fracs = 0.0, []
        for p in range(n_point):
            m = np.asarray(sums[p])
            r = m - ref
            ok = np.isfinite(r)
            if ok.sum() < 1000:
                continue
            _, med, rms = sigma_clipped_stats(r[ok][::13], sigma=3.0,
                                              maxiters=5)
            if it == 0:
                with np.errstate(invalid='ignore'):
                    hot = r > _local_threshold(np.where(ok, r, np.nan),
                                               nsigma, (med, rms))
                if grow:
                    hot = maximum_filter(hot, size=2 * grow + 1)
            else:
                hot, fr = _strong_extra_mask(r, ok)
                fracs.append(fr)
            masked += hot[ok].mean() / n_point
            m[hot] = np.nan
            sums[p] = m
            del m, r, hot
        _nanmedian_blocks(sums, pattern, nuse, min_pointings)
        if strong:
            fr = np.mean(fracs, axis=0) if fracs else (0.0, 0.0)
            _log(f"  selfcal SCA {sca:02d} pass {it + 1}: masked {100 * masked:.1f}% "
                 + (f"(smoothed faint {100 * fr[0]:.1f}%, bright boxes {100 * fr[1]:.2f}%) "
                    if it else '(basic) ')
                 + f"measured {100 * np.isfinite(pattern).mean():.1f}%")
        if it + 1 < passes:
            ref = np.where(np.isfinite(pattern), pattern, 0.0).astype(np.float32)
    del sums, ref
    for suffix in ('_sum.npy', '_n.npy'):
        try:
            os.remove(base + suffix)
        except OSError:
            pass
    meas = np.isfinite(pattern)
    info = dict(sca=sca, n_files=n_files, n_pointings=n_point,
                frac_measured=round(float(meas.mean()), 4),
                frac_source_masked=round(float(masked), 4), mask=mask)
    if meas.any():
        v = pattern[meas]
        pattern -= np.float32(np.median(v))
        v = pattern[meas]
        info.update(rms_dn_s=float(1.4826 * np.median(np.abs(v))),
                    std_dn_s=float(np.std(v)),
                    p001_dn_s=float(np.percentile(v, 0.1)),
                    p999_dn_s=float(np.percentile(v, 99.9)))
    return pattern, nuse, info


def build_patterns(exps, missions, scratch, *, predicted=None, grid=None,
                   scas=None, workers=3, min_pointings=SELFCAL_MIN_POINTINGS,
                   save_dir=None, mask='basic'):
    """Detector pattern of every SCA of the group (see the section comment).
    Streams every input once more. Returns ({sca: float32 array, NaN where
    not measured}, info rows); SCAs with fewer than `min_pointings`
    pointings get no pattern. `save_dir`: also write pattern_sca_NN.fits."""
    t0 = time.perf_counter()
    pidx = pointing_index(exps)
    per_sca = {}
    for exp, p in zip(exps, pidx):
        want = _wanted_scas(exp, predicted, grid, scas)
        for s, f in zip(exp.scas, exp.filenames):
            if s in want:
                per_sca.setdefault(s, []).append((exp, f, p))
    _log(f"--selfcal ({mask} mask): {len(exps)} exposure(s) at {max(pidx) + 1} pointing(s), "
         f"{sum(len(v) for v in per_sca.values())} SCA file(s) to stream")
    patterns, rows = {}, []
    for sca in sorted(per_sca):
        tasks = per_sca[sca]
        used = sorted({p for _, _, p in tasks})
        remap = {p: k for k, p in enumerate(used)}
        tasks = [(e, f, remap[p]) for e, f, p in tasks]
        if len(used) < min_pointings:
            _log(f"  selfcal SCA {sca:02d}: {len(used)} pointing(s) < "
                 f"{min_pointings}; no pattern")
            rows.append(dict(sca=sca, n_files=len(tasks),
                             n_pointings=len(used), note='too few pointings'))
            continue
        t1 = time.perf_counter()
        pat, nuse, info = _selfcal_sca(sca, tasks, len(used), missions,
                                       scratch, workers=workers,
                                       min_pointings=min_pointings, mask=mask)
        info['seconds'] = round(time.perf_counter() - t1, 1)
        rows.append(info)
        patterns[sca] = pat
        _log(f"  selfcal SCA {sca:02d}: {info['n_files']} file(s), "
             f"{len(used)} pointing(s), pattern rms "
             f"{info.get('rms_dn_s', float('nan')):.3g} DN/s on "
             f"{100 * info['frac_measured']:.1f}% of pixels "
             f"({info['seconds'] / 60:.1f} min)")
        if save_dir:
            write_pattern(save_dir, sca, pat, nuse, info)
        del nuse
    _log(f"--selfcal: {len(patterns)} SCA pattern(s) in "
         f"{(time.perf_counter() - t0) / 60:.1f} min")
    return patterns, rows


def write_pattern(out_dir, sca, pattern, nuse, info):
    os.makedirs(out_dir, exist_ok=True)
    hdr = fits.Header()
    hdr['BUNIT'] = 'DN/s'
    hdr['SCA'] = sca
    hdr['NPOINT'] = (info['n_pointings'], 'Pointings in the median')
    hdr['NFILES'] = (info['n_files'], 'Input SCA files')
    hdr['PATRMS'] = (info.get('rms_dn_s', 0.0), 'Pattern 1.4826 MAD (DN/s)')
    from roman_fits import _write_hdulist
    _write_hdulist(fits.HDUList([
        fits.PrimaryHDU(data=pattern, header=hdr),
        fits.ImageHDU(data=nuse, name='NUSE')]),
        os.path.join(out_dir, f'pattern_sca{sca:02d}.fits'))


def load_patterns(path) -> dict:
    """{sca: pattern} from a --selfcal-save folder."""
    import glob
    out = {}
    for f in sorted(glob.glob(os.path.join(path, 'pattern_sca[0-9][0-9].fits'))):
        with fits.open(f) as h:
            out[int(h[0].header['SCA'])] = np.asarray(h[0].data, np.float32)
    if not out:
        raise ValueError(f"--selfcal-from {path}: no pattern_scaNN.fits")
    _log(f"--selfcal-from {path}: pattern(s) for SCA(s) {sorted(out)}")
    return out


# ---------------------------------------------------------------------------
# --sky overlap: per-input offsets (and gains) from where inputs overlap
# ---------------------------------------------------------------------------
#
# Calibration differences between detectors show as SCA-shaped steps. A
# per-SCA median (--sky match) can't tell them from real structure, but
# where two inputs cover the same sky their difference is calibration
# alone, whatever the nebula does. The accumulation pass also keeps each
# input's resampled (A, B) window on the scratch disk (8 bytes/px) and an
# OVERLAP_BIN-binned copy in memory. Each overlapping pair gives a robust
# offset (and with overlap-gain a slope against brightness) of their
# difference on the common blocks; weighted least squares over all pairs
# turns those into a correction per input (d → g·d − o; mean o = 0 and
# mean g = 1 per connected set, so the overall level stays as calibrated),
# added to Σ W·A from the saved windows: nothing streams twice.

OVERLAP_BIN = 8                  # grid px per side of a measurement block
_OVERLAP_MIN_COVER = 0.3         # mean B over a block for it to count
_OVERLAP_MIN_BLOCKS = 50         # common blocks for a pair to count
_OVERLAP_BYTES_PER_PX = 8        # saved A + B (float32) per input pixel
OVERLAPS_CSV = 'mosaic_overlaps.csv'


class _OverlapStore:
    """The accumulated inputs of one mosaic, for `sky_overlap`."""

    def __init__(self, scratch: str, save: bool = True, keep_var=False):
        """`save` False (--sky-solve-only): keep only the block values, so
        the solve needs no scratch; the offsets are then applied by a second
        run (--sky-offsets), not here. `keep_var` (--outlier-reject): also
        save each input's variance C, for `reject_outliers`."""
        self.save = save
        self.keep_var = keep_var
        self.dir = os.path.join(scratch, 'overlap')
        if save:
            os.makedirs(self.dir, exist_ok=True)
        self.items = []

    def add(self, res, weight: float, row: dict, added=None):
        """`res`: the bilinear resampling (block values for the sky solve);
        `added`: what went into the accumulators when it differs (drizzle),
        saved instead of `res` so corrections apply to the right pixels."""
        ys, xs, A, B, _ = res
        path = None
        sv = res if added is None else added
        if self.save:
            path = os.path.join(self.dir, f'{len(self.items):05d}.npy')
            np.save(path, np.stack(sv[2:5] if self.keep_var else sv[2:4]))
        # Blocks on the grid's own OVERLAP_BIN lattice, so any two inputs'
        # blocks line up.
        b = OVERLAP_BIN
        by, bx = ys.start // b, xs.start // b
        oy, ox = ys.start - by * b, xs.start - bx * b
        h, w = A.shape
        nby, nbx = -(-(oy + h) // b), -(-(ox + w) // b)
        sums = []
        for arr in (A, B):
            pad = np.zeros((nby * b, nbx * b), np.float32)
            pad[oy:oy + h, ox:ox + w] = arr
            sums.append(pad.reshape(nby, b, nbx, b).sum(axis=(1, 3)))
        sa, sb = sums
        with np.errstate(divide='ignore', invalid='ignore'):
            val = np.where(sb >= _OVERLAP_MIN_COVER * b * b, sa / sb,
                           np.nan).astype(np.float32)
        self.items.append(dict(path=path, ys=sv[0], xs=sv[1], w=float(weight),
                               row=row, by=by, bx=bx, val=val, g=1.0, o=0.0))


def _robust_fit(a, b, slope: bool, iters: int = 5):
    """Clipped fit of a − b: a constant, or with `slope` a line in the mean
    brightness m = (a + b)/2 about its median m0. Stars, cosmic rays and
    registration residuals fall to the 3σ (MAD) clip.
    Returns dict(n, off, off_err, slope, slope_err, m0, rms) or None."""
    d = (a - b).astype(np.float64)
    m = 0.5 * (a + b).astype(np.float64)
    keep = np.ones(d.size, bool)
    m0, c, beta = float(np.median(m)), 0.0, 0.0
    for _ in range(iters):
        if keep.sum() < _OVERLAP_MIN_BLOCKS:
            return None
        if slope:
            mk = m[keep] - m0
            beta, c = np.polyfit(mk, d[keep], 1)
            model = c + beta * (m - m0)
        else:
            c = float(np.median(d[keep]))
            model = c
        r = d - model
        s = 1.4826 * float(np.median(np.abs(r[keep])))
        if not s > 0:
            break
        new = np.abs(r) < 3.0 * s
        if (new == keep).all():
            break
        keep = new
    n = int(keep.sum())
    if n < _OVERLAP_MIN_BLOCKS:
        return None
    rms = float(np.std(r[keep]))
    out = dict(n=n, off=float(c), off_err=1.25 * rms / math.sqrt(n),
               slope=float(beta), slope_err=np.nan, m0=m0, rms=rms)
    if slope:
        span = float(np.sum((m[keep] - m0) ** 2))
        out['slope_err'] = rms / math.sqrt(span) if span > 0 else np.inf
    return out


def _overlap_pairs(items):
    """(i, j, slices into i's val, slices into j's val) of every pair of
    inputs with at least _OVERLAP_MIN_BLOCKS common measured blocks."""
    y0 = np.array([it['by'] for it in items])
    x0 = np.array([it['bx'] for it in items])
    y1 = y0 + np.array([it['val'].shape[0] for it in items])
    x1 = x0 + np.array([it['val'].shape[1] for it in items])
    out = []
    for i in range(len(items)):
        js = np.nonzero((y0[i + 1:] < y1[i]) & (y1[i + 1:] > y0[i])
                        & (x0[i + 1:] < x1[i]) & (x1[i + 1:] > x0[i]))[0] + i + 1
        for j in js:
            a0, a1 = max(y0[i], y0[j]), min(y1[i], y1[j])
            c0, c1 = max(x0[i], x0[j]), min(x1[i], x1[j])
            si = (slice(a0 - y0[i], a1 - y0[i]), slice(c0 - x0[i], c1 - x0[i]))
            sj = (slice(a0 - y0[j], a1 - y0[j]), slice(c0 - x0[j], c1 - x0[j]))
            ok = (np.isfinite(items[i]['val'][si])
                  & np.isfinite(items[j]['val'][sj]))
            if ok.sum() >= _OVERLAP_MIN_BLOCKS:
                out.append((i, int(j), si, sj, ok))
    return out


def _solve_graph(n, ij, d, err, *, clip=5.0, rounds=8, prior=None):
    """x (length n) with x_i − x_j ≈ d for each pair, weighted by 1/err.
    A weak ridge pins each connected set's mean to 0 (the free constant of
    differences); `prior` (σ) makes it a real one: each x_i ~ 0 ± prior.

    `err` is statistical only; real pairs disagree by far more (PSF and
    registration differences, saturated cores; 1083: errors ~1e-4 MJy/sr,
    pair scatter ~1e-2), which would let a few bad pairs with tiny errors
    drive the solution. So each round adds a floor in quadrature: the
    robust (MAD) scatter of the used pairs' residuals, and drops pairs off
    by more than `clip` × their effective error.
    Returns (x, used mask, residuals x_i − x_j − d, effective errors)."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import lsqr
    ij = np.asarray(ij, int).reshape(-1, 2)
    d, err = np.asarray(d, float), np.asarray(err, float)
    ok = np.isfinite(d) & np.isfinite(err) & (err > 0)
    use = ok.copy()
    x, r = np.zeros(n), np.full(len(d), np.nan)
    floor = 0.0
    # Start from the scatter of the raw differences: the first solve must
    # not trust the statistical errors either.
    if use.any():
        floor = 1.4826 * float(np.median(np.abs(d[use] - np.median(d[use]))))
    eff = np.sqrt(err ** 2 + floor ** 2)
    for _ in range(rounds):
        k = np.nonzero(use)[0]
        if not len(k):
            break
        w = 1.0 / eff[k]
        lam = (1.0 / prior) if prior else 1e-3 * float(np.median(w))
        m = len(k)
        rows = np.r_[np.arange(m), np.arange(m), m + np.arange(n)]
        cols = np.r_[ij[k, 0], ij[k, 1], np.arange(n)]
        vals = np.r_[w, -w, np.full(n, lam)]
        A = coo_matrix((vals, (rows, cols)), shape=(m + n, n)).tocsr()
        x = lsqr(A, np.r_[d[k] * w, np.zeros(n)], atol=1e-12, btol=1e-12,
                 iter_lim=50 * n)[0]
        r = x[ij[:, 0]] - x[ij[:, 1]] - d
        floor = 1.4826 * float(np.median(np.abs(r[use])))
        eff = np.sqrt(err ** 2 + floor ** 2)
        new = ok & (np.abs(r) <= clip * eff)
        if (new == use).all():
            break
        use = new
    return x, use, r, eff


def _clipped_median(v, iters=5):
    v = v[np.isfinite(v)].astype(np.float64)
    if not v.size:
        return np.nan
    keep = np.ones(v.size, bool)
    for _ in range(iters):
        med = float(np.median(v[keep]))
        s = 1.4826 * float(np.median(np.abs(v[keep] - med)))
        if not s > 0:
            break
        new = np.abs(v - med) < 3.0 * s
        if (new == keep).all():
            break
        keep = new
    return float(np.median(v[keep]))


SKY_ANCHOR_TERMS = {'plane': 3, 'quad': 6}


def _anchor_trend(items, g, o, kind):
    """Mosaic-scale trend (length n, mean 0) of the corrected inputs' sky
    levels, clipped median(g·val) − o, as a `kind` polynomial in the input
    centres. Overlap differences pin steps between neighbours well but let
    a small bias per pair (structure inside each SCA that one offset can't
    model) add up along chains of inputs into a mosaic-wide ramp; the
    lowest-order modes are taken from the inputs' own sky levels instead,
    as --sky match does, while everything finer stays as the overlaps say."""
    lev = np.array([_clipped_median(it['val'] * gi) - oi
                    for it, gi, oi in zip(items, g, o)])
    yc = np.array([0.5 * (it['ys'].start + it['ys'].stop) for it in items])
    xc = np.array([0.5 * (it['xs'].start + it['xs'].stop) for it in items])
    u = (xc - xc.mean()) / max(np.ptp(xc), 1.0)
    v = (yc - yc.mean()) / max(np.ptp(yc), 1.0)
    cols = [np.ones_like(u), u, v, u * u, u * v, v * v]
    X = np.stack(cols[:SKY_ANCHOR_TERMS[kind]], axis=1)
    keep = np.isfinite(lev)
    if keep.sum() < 2 * X.shape[1]:
        return np.zeros(len(items)), None
    for _ in range(8):
        c = np.linalg.lstsq(X[keep], lev[keep], rcond=None)[0]
        r = lev - X @ c
        s = 1.4826 * float(np.median(np.abs(r[keep])))
        new = np.isfinite(lev) & (np.abs(r) < 3.0 * s) if s > 0 else keep
        if (new == keep).all():
            break
        keep = new
    t = X[:, 1:] @ c[1:]
    return t - t.mean(), dict(coef=c, n_used=int(keep.sum()),
                              resid_mad=s, trend_ptp=float(np.ptp(t)))


def sky_overlap(store: _OverlapStore, acc: _Accumulators, *, gain=False,
                out_dir=None, units='', anchor=None, gain_per='input',
                gain_prior=None, keep_files=False):
    """Measure, solve and apply the per-input corrections (see above).
    Updates each input's row (sky_offset, sky_gain, n_overlaps) and writes
    OVERLAPS_CSV to `out_dir`. Returns a summary dict.
    `anchor` ('plane'/'quad'): take the mosaic-scale trend from the inputs'
    sky levels (`_anchor_trend`). `gain_per` 'sca': one gain per detector,
    shared by all its exposures; `gain_prior`: σ of a prior on gain − 1."""
    items = store.items
    n = len(items)
    t0 = time.perf_counter()
    pairs = _overlap_pairs(items)
    _log(f"sky overlap: {n} input(s), {len(pairs)} overlapping pair(s) "
         f"(≥ {_OVERLAP_MIN_BLOCKS} common {OVERLAP_BIN}x{OVERLAP_BIN} blocks)")
    g = np.ones(n)
    ij = [(i, j) for i, j, *_ in pairs]

    def vals(p, gi=1.0, gj=1.0):
        i, j, si, sj, ok = p
        return (items[i]['val'][si][ok] * np.float32(gi),
                items[j]['val'][sj][ok] * np.float32(gj))

    rec = [dict(i=i, j=j) for i, j in ij]
    if gain and pairs:
        # a − b ≈ (o_i − o_j) − (ε_i − ε_j)·m with g = 1 + ε: the slopes
        # give the gains, then the offsets are measured on gain-corrected
        # values.
        fits_g = [_robust_fit(*vals(p), slope=True) for p in pairs]
        sl = np.array([f['slope'] if f else np.nan for f in fits_g])
        se = np.array([f['slope_err'] if f else np.nan for f in fits_g])
        if gain_per == 'sca':
            sca = np.array([int(it['row']['in_sca']) for it in items])
            ids, node = np.unique(sca, return_inverse=True)
            ijs = np.array([(node[i], node[j]) for i, j in ij], int)
            cross = ijs[:, 0] != ijs[:, 1]
            eps_s, use_s, _, _ = _solve_graph(
                len(ids), ijs[cross], -sl[cross], se[cross], prior=gain_prior)
            eps = eps_s[node]
            use_g = np.zeros(len(ij), bool)
            use_g[np.nonzero(cross)[0]] = use_s
        else:
            eps, use_g, _, _ = _solve_graph(n, ij, -sl, se, prior=gain_prior)
        g = 1.0 + eps
        for r, f, u in zip(rec, fits_g, use_g):
            r.update(slope=f['slope'] if f else np.nan,
                     slope_err=f['slope_err'] if f else np.nan,
                     m0=f['m0'] if f else np.nan, used_gain=bool(u))
    fits_o = [_robust_fit(*vals(p, g[p[0]], g[p[1]]), slope=False)
              for p in pairs]
    d = np.array([f['off'] if f else np.nan for f in fits_o])
    de = np.array([f['off_err'] if f else np.nan for f in fits_o])
    o, use, resid, eff = _solve_graph(n, ij, d, de)
    anchor_info = None
    if anchor and n:
        trend, anchor_info = _anchor_trend(items, g, o, anchor)
        o = o + trend
        if anchor_info:
            _log(f"sky overlap: --sky-anchor {anchor}: removed a mosaic-scale "
                 f"trend of {anchor_info['trend_ptp']:.3g} {units} peak to "
                 f"peak ({anchor_info['n_used']}/{n} input sky levels, "
                 f"scatter {anchor_info['resid_mad']:.3g})")
    before, after = d[use], resid[use]
    n_pairs = np.zeros(n, int)
    for (i, j), u in zip(ij, use):
        if u:
            n_pairs[i] += 1
            n_pairs[j] += 1
    for r, f, u, rr, ee in zip(rec, fits_o, use, resid, eff):
        r.update(n_blocks=f['n'] if f else 0, diff=f['off'] if f else np.nan,
                 diff_err=f['off_err'] if f else np.nan,
                 rms=f['rms'] if f else np.nan, used=bool(u),
                 resid=float(rr), err_eff=float(ee))

    # Apply: Σ W·A += W·((g − 1)·A − o·B) from the saved windows.
    for it, oi, gi in zip(items, o, g):
        it['row'].update(sky_offset=round(float(oi), 7),
                         sky_gain=round(float(gi), 6))
        it['g'], it['o'] = float(gi), float(oi)
        if it['path'] is None:
            continue
        if oi != 0.0 or gi != 1.0:
            ab = np.load(it['path'], mmap_mode='r')
            ys, xs = it['ys'], it['xs']
            acc.sum_wd[ys, xs] += np.float32(it['w']) * (
                np.float32(gi - 1.0) * ab[0] - np.float32(oi) * ab[1])
            del ab
        if not keep_files:
            os.remove(it['path'])
    for it, k in zip(items, n_pairs):
        it['row']['n_overlaps'] = int(k)
    acc.flush()

    def rms(v):
        return float(np.sqrt(np.mean(v ** 2))) if len(v) else np.nan

    def mad(v):
        return 1.4826 * float(np.median(np.abs(v))) if len(v) else np.nan

    # Robust scatter (1.4826 × median |·|): a few saturated or misregistered
    # pairs would dominate an rms.
    summ = dict(n_inputs=n, n_pairs=len(pairs), n_used=int(use.sum()),
                n_alone=int((n_pairs == 0).sum()),
                sigma_before=mad(before), sigma_after=mad(after),
                offset_rms=rms(o), gain_rms=rms(g - 1.0) if gain else 0.0,
                anchor_ptp=anchor_info['trend_ptp'] if anchor_info else 0.0)
    _log(f"sky overlap: {summ['n_used']}/{len(pairs)} pair(s) used; pair "
         f"differences σ {summ['sigma_before']:.3g} → "
         f"{summ['sigma_after']:.3g} {units} (MAD); offsets rms "
         f"{summ['offset_rms']:.3g}"
         + (f", gains rms {summ['gain_rms']:.4f}" if gain else '')
         + (f"; {summ['n_alone']} input(s) with no usable overlap kept as is"
            if summ['n_alone'] else '')
         + f" [{time.perf_counter() - t0:.0f} s]")
    if out_dir:
        for r in rec:
            for side in ('i', 'j'):
                row = items[r[side]]['row']
                r[f'{side}_visit_id'] = row['visit_id']
                r[f'{side}_exposure'] = row['exposure']
                r[f'{side}_sca'] = row['in_sca']
        _write_csv(os.path.join(out_dir, OVERLAPS_CSV), rec)
    return summ


# ---------------------------------------------------------------------------
# --outlier-reject: a last pass over the saved inputs
# ---------------------------------------------------------------------------
#
# Each saved input is compared with the mosaic made from all the OTHER
# inputs (leave-one-out: its own contribution taken out of the sums, so an
# outlier cannot pull its own reference). Pixels off by more than
# snr·σ + scale·|∇mosaic| (σ² = its variance + the reference's; the
# gradient term protects star cores and edges from sub-pixel
# misregistration, as romancal's outlier_detection does) are taken back out
# of the accumulators. Two high-only passes come first: a cosmic ray of
# 1e3 × sky in one input lifts every other input's leave-one-out reference
# at that pixel, and a two-sided test would throw those good inputs out
# instead. The last pass is two-sided. Masks of a pass are all measured
# against the same sums, then applied.

OUTLIER_SNR = (5.0, 4.0)       # core, neighbours (romancal's "5.0 4.0")
OUTLIER_SCALE = (1.2, 0.7)     # x |gradient| (romancal's "1.2 0.7")
OUTLIER_PASSES = ('high', 'high', 'both')
OUTLIER_MIN_OTHERS = 2         # inputs left on a pixel to judge it


def _abs_grad(m):
    """Largest |difference| to the 4 neighbours (NaN-safe, 0 at edges)."""
    g = np.zeros_like(m)
    for ax in (0, 1):
        d = np.abs(np.diff(m, axis=ax))
        d = np.where(np.isfinite(d), d, 0.0)
        lo = [slice(None)] * 2
        hi = [slice(None)] * 2
        lo[ax], hi[ax] = slice(0, -1), slice(1, None)
        g[tuple(lo)] = np.maximum(g[tuple(lo)], d)
        g[tuple(hi)] = np.maximum(g[tuple(hi)], d)
    return g


def _dilate3(m):
    out = m.copy()
    out[1:] |= m[:-1]
    out[:-1] |= m[1:]
    o2 = out.copy()
    o2[:, 1:] |= out[:, :-1]
    o2[:, :-1] |= out[:, 1:]
    return o2


def _outlier_mask(acc, it, done, mode, snr, scale):
    """New outlier pixels of one saved input (bool, its window)."""
    ys, xs, w, g, o = it['ys'], it['xs'], it['w'], it['g'], it['o']
    abc = np.load(it['path'], mmap_mode='r')
    A, B, C = (np.asarray(a, np.float32) for a in abc)
    del abc
    if done is not None:                      # already taken out
        B = np.where(done, 0.0, B).astype(np.float32)
        A = np.where(done, 0.0, A).astype(np.float32)
    A = np.float32(g) * A - np.float32(o) * B      # sky-corrected, x B
    S_wd = np.asarray(acc.sum_wd[ys, xs], np.float32)
    S_w = np.asarray(acc.sum_w[ys, xs], np.float32)
    S_v = np.asarray(acc.sum_w2v[ys, xs], np.float32)
    N = np.asarray(acc.nexp[ys, xs])
    w = np.float32(w)
    with np.errstate(divide='ignore', invalid='ignore'):
        mos = np.where(S_w > 0, S_wd / S_w, np.nan)
        ow = S_w - w * B
        good_ref = (ow > 0.5 * S_w / np.maximum(N, 1)) & (
            N - (B > 0) >= OUTLIER_MIN_OTHERS)
        ref = np.where(good_ref, (S_wd - w * A) / ow, np.nan)
        vref = np.where(good_ref, (S_v - w * w * B * C) / (ow * ow), np.nan)
        v = np.where(B > 0.5, A / B, np.nan)
    grad = _abs_grad(mos.astype(np.float32))
    sig = np.sqrt(np.maximum(C, 0) + np.maximum(vref, 0))
    d = v - ref
    if mode == 'high':
        dd = d
    else:
        dd = np.abs(d)
    with np.errstate(invalid='ignore'):
        core = dd > snr[0] * sig + scale[0] * grad
        near = dd > snr[1] * sig + scale[1] * grad
    core &= np.isfinite(dd)
    m = core | (_dilate3(core) & (near | ~np.isfinite(v)) & (B > 0))
    if done is not None:
        m &= ~done
    return m


def reject_outliers(store: _OverlapStore, acc: _Accumulators, *,
                    snr=OUTLIER_SNR, scale=OUTLIER_SCALE,
                    passes=OUTLIER_PASSES, workers=8, scratch=None):
    """--outlier-reject (see above). Updates each input's row
    (n_outlier_px) and returns (summary dict, rejected-count memmap or
    None)."""
    from concurrent.futures import ThreadPoolExecutor
    items = [it for it in store.items if it['path'] is not None]
    t0 = time.perf_counter()
    nrej = None
    if scratch is not None:
        nrej = np.lib.format.open_memmap(
            os.path.join(scratch, 'nrej.npy'), mode='w+', dtype=np.int16,
            shape=(acc.grid.ny, acc.grid.nx))
    done = [None] * len(items)
    per_pass = []
    for k, mode in enumerate(passes):
        with ThreadPoolExecutor(max(1, workers)) as ex:
            masks = list(ex.map(lambda ij: _outlier_mask(
                acc, ij[1], done[ij[0]], mode, snr, scale),
                enumerate(items)))
        n_new = 0
        for i, (it, m) in enumerate(zip(items, masks)):
            if not m.any():
                continue
            ys, xs, w, g, o = it['ys'], it['xs'], it['w'], it['g'], it['o']
            abc = np.load(it['path'], mmap_mode='r')
            A, B, C = (np.where(m, np.asarray(a, np.float32), 0.0)
                       .astype(np.float32) for a in abc)
            del abc
            w = np.float32(w)
            acc.sum_wd[ys, xs] -= w * (np.float32(g) * A - np.float32(o) * B)
            acc.sum_w[ys, xs] -= w * B
            acc.sum_w2v[ys, xs] -= w * w * B * C
            hit = (m & (B > 0)).astype(np.int16)
            acc.nexp[ys, xs] -= hit
            if nrej is not None:
                nrej[ys, xs] += hit
            n = int(hit.sum())
            n_new += n
            it['row']['n_outlier_px'] = it['row'].get('n_outlier_px', 0) + n
            done[i] = m if done[i] is None else (done[i] | m)
        # Rounding can leave tiny negative weights where everything left.
        for ys, xs in acc.blocks():
            sw = acc.sum_w[ys, xs]
            bad = sw < 1e-6
            if bad.any():
                acc.sum_w[ys, xs] = np.where(bad, 0.0, sw)
                acc.sum_wd[ys, xs] = np.where(bad, 0.0, acc.sum_wd[ys, xs])
                acc.sum_w2v[ys, xs] = np.where(bad, 0.0, acc.sum_w2v[ys, xs])
        acc.flush()
        per_pass.append(n_new)
        _log(f"outlier reject pass {k + 1}/{len(passes)} ({mode}): "
             f"{n_new} input pixel(s) taken out "
             f"[{time.perf_counter() - t0:.0f} s]")
    for it in store.items:
        it['row'].setdefault('n_outlier_px', 0)
    n_tot = sum(per_pass)
    n_in_px = sum(int(np.prod(it['ys'].stop - it['ys'].start) *
                      (it['xs'].stop - it['xs'].start)) for it in items)
    summ = dict(n_outlier_px=n_tot, per_pass=per_pass,
                frac=n_tot / max(n_in_px, 1), snr=list(snr),
                scale=list(scale))
    _log(f"outlier reject: {n_tot} input pixel(s) ({100 * summ['frac']:.4f} % "
         f"of saved window pixels) in {time.perf_counter() - t0:.0f} s")
    return summ, nrej


def write_nrej(nrej, grid, out_dir, label, b=8):
    """Rejected input pixels per bin x bin block (sum) -> FITS."""
    from astropy.io import fits
    ny, nx = nrej.shape
    by, bx = -(-ny // b), -(-nx // b)
    out = np.zeros((by, bx), np.int32)
    step = BLOCK - BLOCK % b if BLOCK >= b else b
    for y0 in range(0, ny, step):
        y1 = min(y0 + step, ny)
        blk = np.asarray(nrej[y0:y1], np.int32)
        pad = np.zeros((-(-(y1 - y0) // b) * b, bx * b), np.int32)
        pad[:y1 - y0, :nx] = blk
        out[y0 // b:y0 // b + pad.shape[0] // b] = pad.reshape(
            pad.shape[0] // b, b, bx, b).sum(axis=(1, 3))
    hdr = _binned_wcs(grid.wcs, b).to_header()
    hdr['BUNIT'] = 'count'
    hdr['COMMENT'] = (f'--outlier-reject: input pixels rejected per {b}x{b} '
                      'mosaic pixels')
    path = os.path.join(out_dir, f'{label}_outliers_bin{b}.fits')
    fits.writeto(path, out, hdr, overwrite=True)
    _log(f"outlier map → {path}")
    return path


def _inputs_with_retry(exp, missions, expected, seen, *, weight, max_workers,
                       waits, destripe=None, pattern=None, flat=None,
                       clean=None):
    """`_iter_inputs` over the `expected` SCAs; the ones not yet in `seen`
    (filled by the caller) get another round after each wait."""
    todo = sorted(expected)
    for k in range(len(waits) + 1):
        if k:
            todo = sorted(expected - seen)
            if not todo:
                return
            _log(f"  SCA(s) {todo} failed to stream; retrying in "
                 f"{waits[k - 1]:.0f} s")
            time.sleep(waits[k - 1])
        yield from _iter_inputs(exp, missions, scas=todo, weight_mode=weight,
                                sip_degree=4, max_workers=max_workers,
                                destripe=destripe, pattern=pattern, flat=flat,
                                clean=clean)


# Set from --strict-registration in main(); True = borrow the exposure's
# correction for an SCA whose own registration fit is rejected.
_BORROW_ON_FAIL = True
_BORROW_MAX_POST = 1.0   # px left after a borrowed correction; more = left out


def _borrowed(fits_done):
    """Median translation of the corrections measured so far in this
    exposure (None: nothing measured, keep the WCS)."""
    if not fits_done:
        return None
    c = np.array([f(f.x0, f.y0) for _, f in fits_done])
    return _Shift(0, 0, *np.median(c, axis=0))


def _fmt(row) -> str:
    msg = f"    SCA {row['in_sca']:02d}"
    if row['x0'] >= 0:
        msg += f" at ({row['x0']}, {row['y0']})"
    if np.isfinite(row['dx_fit']):
        msg += f", shift ({row['dx_fit']:+.2f}, {row['dy_fit']:+.2f}) px"
        if row['n_tiles']:
            msg += f" from {row['n_tiles']} tile(s)"
        if np.isfinite(row['dx_post']):
            msg += f", after ({row['dx_post']:+.2f}, {row['dy_post']:+.2f})"
    if not row['used']:
        msg += ', LEFT OUT'
    if row['note']:
        msg += f"; {row['note']}"
    return msg + f"  [{row['seconds']:.0f} s]"


# ---------------------------------------------------------------------------
# Products, written from the memmaps a piece at a time
# ---------------------------------------------------------------------------

def _finish(acc, ys, xs, sky0):
    """(sci, err, nexp) for one block of the grid."""
    sum_w = np.asarray(acc.sum_w[ys, xs])
    covered = sum_w > 0
    with np.errstate(divide='ignore', invalid='ignore'):
        sci = np.where(covered, np.asarray(acc.sum_wd[ys, xs]) / sum_w + sky0,
                       np.nan).astype(np.float32)
        err = np.where(covered, np.sqrt(np.asarray(acc.sum_w2v[ys, xs])) / sum_w,
                       np.nan).astype(np.float32)
    return sci, err, np.asarray(acc.nexp[ys, xs], dtype=np.int16)


def write_tiles(acc, out_dir, label, header_extra, *, tile=4096, sky0=0.0,
                compress=False, sci_only=False):
    """Full-resolution tiles (SCI + ERR + NEXP, or SCI only) of every
    non-empty block."""
    from roman_fits import _write_hdulist

    grid = acc.grid
    os.makedirs(out_dir, exist_ok=True)
    written = []
    for ty, y0 in enumerate(range(0, grid.ny, tile)):
        for tx, x0 in enumerate(range(0, grid.nx, tile)):
            ys, xs = slice(y0, min(y0 + tile, grid.ny)), slice(x0, min(x0 + tile, grid.nx))
            if not acc.any_in(ys.start, ys.stop, xs.start, xs.stop):
                continue
            sci, err, nexp = _finish(acc, ys, xs, sky0)
            if not (nexp > 0).any():
                continue
            hdr = grid.header(x0, y0)
            for k, v in header_extra.items():
                hdr[k] = v
            hdr['MOSTILE'] = (f'x{tx:02d}y{ty:02d}', 'Tile of the mosaic grid')
            hdr['MOSX0'] = (x0, 'Tile origin on the mosaic grid (0-based x)')
            hdr['MOSY0'] = (y0, 'Tile origin on the mosaic grid (0-based y)')
            if sci_only and compress:
                hdul = fits.HDUList([
                    fits.PrimaryHDU(),
                    fits.CompImageHDU(data=sci, header=hdr, name='SCI',
                                      compression_type='RICE_1',
                                      tile_shape=(256, 256))])
            elif sci_only:
                hdul = fits.HDUList([fits.PrimaryHDU(data=sci, header=hdr)])
            elif compress:
                hdul = fits.HDUList([
                    fits.PrimaryHDU(),
                    fits.CompImageHDU(data=sci, header=hdr, name='SCI',
                                      compression_type='RICE_1',
                                      tile_shape=(256, 256)),
                    fits.CompImageHDU(data=err, name='ERR',
                                      compression_type='RICE_1',
                                      tile_shape=(256, 256)),
                    fits.CompImageHDU(data=nexp, name='NEXP'),
                ])
            else:
                hdul = fits.HDUList([
                    fits.PrimaryHDU(data=sci, header=hdr),
                    fits.ImageHDU(data=err, header=grid.header(x0, y0), name='ERR'),
                    fits.ImageHDU(data=nexp, header=grid.header(x0, y0), name='NEXP'),
                ])
            ext = 'fits.fz' if compress else 'fits'
            path = os.path.join(out_dir, f'{label}_x{tx:02d}y{ty:02d}.{ext}')
            _write_hdulist(hdul, path)
            written.append(path)
            del sci, err, nexp, hdul
    _log(f"wrote {len(written)} tile(s) of {tile} px to {out_dir}")
    return written


def binned(acc, b: int, sky0=0.0):
    """Whole mosaic block-averaged by `b`: (sci, nexp_mean). SCI is the
    weighted mean over each block (Σ W·A / Σ W·B), not a mean of means."""
    grid = acc.grid
    ny_b, nx_b = grid.ny // b, grid.nx // b
    sci = np.full((ny_b, nx_b), np.nan, np.float32)
    nexp = np.zeros((ny_b, nx_b), np.float32)
    step = max(1, 512 // b)             # binned rows per strip (~512 grid rows)
    for r0 in range(0, ny_b, step):
        r1 = min(r0 + step, ny_b)
        ys, xs = slice(r0 * b, r1 * b), slice(0, nx_b * b)
        if not acc.any_in(ys.start, ys.stop):
            continue

        def blocks(a, dtype=np.float64):
            a = np.asarray(a[ys, xs], dtype=dtype)
            return a.reshape(r1 - r0, b, nx_b, b).sum(axis=(1, 3))

        sw = blocks(acc.sum_w)
        with np.errstate(divide='ignore', invalid='ignore'):
            sci[r0:r1] = np.where(sw > 0, blocks(acc.sum_wd) / sw + sky0, np.nan)
        nexp[r0:r1] = blocks(acc.nexp, np.float32) / (b * b)
    return sci, nexp


# PNG display settings (roman-mosaic's flags; render_tiles takes the same
# dict). Limits: sky + lo_sigma·σ up to the hi_pct percentile, capped at
# sky + hi_sigma·σ (roman-fits' coadd PNG); lo / hi (data units) override.
DISPLAY_DEFAULTS = dict(stretch='asinh', lo_sigma=-1.0, hi_pct=99.5,
                        hi_sigma=50.0, lo=None, hi=None)


def _display(display=None) -> dict:
    d = dict(DISPLAY_DEFAULTS)
    d.update({k: v for k, v in (display or {}).items() if k in d})
    return d


def _stretch(img, display=None):
    """(lo, hi, sky, rms) display limits of `img` for `display` (see
    DISPLAY_DEFAULTS)."""
    from astropy.stats import sigma_clipped_stats
    d = _display(display)
    finite = img[np.isfinite(img)]
    if finite.size == 0:
        raise ValueError("mosaic has no finite pixels")
    sample = finite[::max(1, finite.size // 2_000_000)]
    _, med, std = sigma_clipped_stats(sample)
    lo = float(med + d['lo_sigma'] * std) if d['lo'] is None else float(d['lo'])
    if d['hi'] is not None:
        hi = float(d['hi'])
        if hi <= lo:
            raise ValueError(f"display hi {hi:g} is not above lo {lo:g}")
        return lo, hi, float(med), float(std)
    hi = float(np.percentile(sample, d['hi_pct']))
    if d['hi_sigma'] is not None and d['hi_sigma'] > 0:
        hi = min(hi, float(med + d['hi_sigma'] * std))
    if hi <= lo:
        hi = max(float(med + 25 * std), lo + 25 * float(std))
    return lo, hi, float(med), float(std)


def _display_tag(display=None) -> str:
    """Short filename tag for the non-default display settings ('' if none)."""
    d, base = _display(display), DISPLAY_DEFAULTS
    bits = []
    if d['stretch'] != base['stretch']:
        bits.append(d['stretch'])
    if d['lo'] is not None:
        bits.append(f"lo{d['lo']:g}")
    elif d['lo_sigma'] != base['lo_sigma']:
        bits.append(f"lo{d['lo_sigma']:+g}s")
    if d['hi'] is not None:
        bits.append(f"hi{d['hi']:g}")
    else:
        if d['hi_pct'] != base['hi_pct']:
            bits.append(f"hi{d['hi_pct']:g}p")
        if d['hi_sigma'] != base['hi_sigma']:
            bits.append(f"cap{d['hi_sigma'] or 0:g}s")
    return '_'.join(bits)


def _compass(draw, cd, x, y, length, fs, fill=255):
    """N and E arrows from (x, y) in PNG pixels (y down; the image is drawn
    with grid row 0 at the bottom). `cd` = the WCS pixel scale matrix."""
    from roman_color import _pil_font
    inv = np.linalg.inv(cd)
    font = _pil_font(fs)
    lw = max(int(fs / 8), 1)
    for name, sky in (('N', (0.0, 1.0)), ('E', (1.0, 0.0))):
        d = inv @ np.array(sky)
        d = d / np.hypot(*d)
        x1, y1 = x + length * d[0], y - length * d[1]
        draw.line([(x, y), (x1, y1)], fill=fill, width=lw)
        draw.text((x + 1.25 * length * d[0], y - 1.25 * length * d[1]), name,
                  fill=fill, font=font, anchor='mm')


def unit_label(units, sky, sky0) -> str:
    """Colorbar label: `units`, plus a note when --sky replaced each input
    SCA's sky with the common level `sky0` (pixel values are still `units`,
    but the background is sky0 everywhere, not what each detector saw)."""
    from roman_color import _sky_unit_label
    return _sky_unit_label(units, sky0 if sky == 'match' else None)


def write_png(sci, grid: MosaicGrid, b: int, path: str, *, title: str,
              unit: str, tool='roman-mosaic', display=None):
    """Grayscale PNG of the binned mosaic (grid row 0 at the bottom), with
    roman-color's title band, logo, colorbar and watermark plus a compass.
    `display`: stretch and limits, see DISPLAY_DEFAULTS."""
    from roman_color import (_GRAY_BG, _asinh_scale, _draw_colorbar,
                             _draw_watermark, _with_title_band, _write_pil_png)
    stretch = _display(display)['stretch']
    lo, hi, med, std = _stretch(sci, display)
    _log(f"PNG stretch: sky={med:.4g} rms={std:.4g} → [{lo:.4g}, {hi:.4g}] "
         f"{unit} ({stretch})")
    tile = (255 * np.flipud(_asinh_scale(sci, lo, hi, stretch))
            + 0.5).astype(np.uint8)
    tile[np.flipud(~np.isfinite(sci))] = _GRAY_BG
    h, w = tile.shape
    fs = 0.022 * w
    im, draw, head_h = _with_title_band(tile, title, fs, bg=_GRAY_BG, fill=255,
                                        foot_h=int(5.2 * fs))
    del tile
    _draw_colorbar(im, draw, lo, hi, unit, fs=0.8 * fs, width=0.5 * w,
                   x0=0.25 * w, y0=head_h + h + 0.5 * fs, stretch=stretch)
    _compass(draw, grid.wcs.pixel_scale_matrix, 3.0 * fs, head_h + 3.0 * fs,
             1.8 * fs, fs)
    _draw_watermark(im, draw, fs * 5 / 12, tool=tool)
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    _write_pil_png(im, path)
    return path


def write_nexp_png(nexp, path: str, *, title: str):
    """Exposures per pixel (block mean), discrete colours, row 0 at the
    bottom like the image PNG."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import BoundaryNorm

    top = int(math.ceil(float(np.nanmax(nexp)))) if nexp.size else 1
    top = max(top, 1)
    cmap = plt.get_cmap('viridis', top + 1).copy()
    cmap.set_under('#1a1a1a')
    norm = BoundaryNorm(np.arange(-0.5, top + 1.5), cmap.N)
    h, w = nexp.shape
    fig_w = 10.0
    fig, ax = plt.subplots(figsize=(fig_w, fig_w * h / w + 1.2))
    shown = np.where(nexp > 0, nexp, -1.0)
    im = ax.imshow(shown, origin='lower', cmap=cmap, norm=norm,
                   interpolation='nearest')
    ax.set_title(title, fontsize=9)
    ax.set_xticks([])
    ax.set_yticks([])
    cb = fig.colorbar(im, ax=ax, orientation='horizontal', fraction=0.04,
                      pad=0.03, ticks=range(0, top + 1, max(1, top // 12)))
    cb.set_label('exposures per pixel (block mean)')
    fig.savefig(path, dpi=150, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    _log(f"wrote {path}")
    return path


def coverage_stats(acc) -> dict:
    """Fraction of the covered hull (pixels with NEXP ≥ 1) by NEXP, from a
    pass over the written blocks of the NEXP memmap."""
    counts = np.zeros(1, np.int64)
    for ys, xs in acc.blocks():
        c = np.bincount(np.asarray(acc.nexp[ys, xs]).ravel())
        if len(c) > len(counts):
            counts = np.pad(counts, (0, len(c) - len(counts)))
        counts[:len(c)] += c
    counts[0] += acc.grid.npix - counts.sum()       # blocks never written
    covered = counts[1:].sum()
    out = {'covered_px': int(covered), 'grid_px': int(counts.sum())}
    if covered:
        n = np.arange(len(counts))
        out['median_nexp'] = int(np.searchsorted(
            np.cumsum(counts[1:]), covered / 2.0) + 1)
        out['max_nexp'] = int(n[counts > 0].max())
        for k in (1, 2, 3):
            out[f'frac_ge{k}'] = round(float(counts[k:].sum() / covered), 4)
    return out


def _write_csv(path, rows):
    if not rows:
        return
    keys = list(rows[0])
    for r in rows[1:]:
        keys += [k for k in r if k not in keys]
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


def _n_pointings(exps, tol_arcsec=1.0) -> int:
    seen = []
    for e in exps:
        if not any((pointing_offset(e, s) or (0, 0, 0, 0))[2] <= tol_arcsec
                   for s in seen):
            seen.append(e)
    return len(seen)


def _title(label, *, prog, filt, n_exp, n_point, ra, dec, start, end,
           nx, ny, scale, b, region=None) -> str:
    where = (f"{nx}x{ny} px" if region is None else
             f"{region[1] - region[0]}x{region[3] - region[2]} px at "
             f"({region[0]}, {region[2]}) of the {nx}x{ny} grid")
    return '\n'.join([
        f"Program {prog}  {filt}  mosaic of {n_exp} exposures "
        f"({n_point} pointings)",
        f"RA: {ra:.3f}°  |  DEC: {dec:.3f}°"
        + (f"  |  {start} → {end}" if start else ''),
        f"{where} at {scale:.3f}\"/px, shown binned x{b}  |  {label}",
    ])


def mosaic_title(label, exps, grid, units, b) -> str:
    first, last = exps[0], exps[-1]
    ra, dec = grid.wcs.wcs.crval
    return _title(
        label, prog=first.program if first.program is not None
        else first.visit_id[:5],
        filt=','.join(sorted({e.optical_element or '?' for e in exps})),
        n_exp=len(exps), n_point=_n_pointings(exps), ra=ra, dec=dec,
        start=str(first.exposure_start_time).split('.')[0],
        end=str(last.exposure_start_time).split('.')[0],
        nx=grid.nx, ny=grid.ny,
        scale=abs(np.linalg.det(grid.wcs.pixel_scale_matrix)) ** 0.5 * 3600.0,
        b=b)


# ---------------------------------------------------------------------------
# One group, end to end
# ---------------------------------------------------------------------------

def plan_mosaic(exps, missions, out_dir, label, *, scas=None,
                pixel_scale=DEFAULT_PIXEL_SCALE, north_up=False, near=None,
                near_radius_arcmin=0.0, workers=3, max_mpix=1500.0,
                grid_from=None):
    """The group's grid: (MosaicGrid, predicted input boxes). Writes
    mosaic_footprint.csv to `out_dir`. `grid_from`: a `write_grid` JSON
    to use instead of planning a grid."""
    os.makedirs(out_dir, exist_ok=True)
    _log(f"{label}: {len(exps)} exposure(s) → {out_dir}")
    foot = reference_footprint(exps[0], missions, scas=scas,
                               workers=max(workers, 6))
    shared = read_grid(grid_from) if grid_from else None
    grid, predicted = plan_grid(foot, exps, exps[0], pixel_scale=pixel_scale,
                                north_up=north_up, near=near,
                                near_radius_arcmin=near_radius_arcmin,
                                grid=shared)
    cov = covered_px(grid, predicted) / 1e6
    _log(f"grid: {grid.nx}x{grid.ny} px ({grid.npix / 1e6:.0f} Mpx"
         + (f", shared from {grid_from}" if grid_from else '')
         + f"), inputs reach {cov:.0f} Mpx ({cov * _BYTES_PER_PX / 1e3:.1f} GB "
         f"of scratch at most), centre RA {grid.wcs.wcs.crval[0]:.4f} "
         f"Dec {grid.wcs.wcs.crval[1]:.4f}")
    # The first exposure's SCA outlines, for re-rendering one SCA or the
    # native SCA layout from the tiles later (render_tiles, roman-color).
    _write_csv(os.path.join(out_dir, FOOTPRINT_CSV), footprint_rows(foot, grid))
    if cov > max_mpix:
        raise ValueError(
            f"{label}: the inputs reach {cov:.0f} Mpx of the grid, above "
            f"--max-mpix {max_mpix:g}. Raise it if the scratch has room "
            f"({cov * _BYTES_PER_PX / 1e3:.0f} GB), split the group "
            f"(--group-by), crop with --near, or use a coarser --pixel-scale.")
    return grid, predicted


def _scratch_for(grid, label, scratch_dir=None, need_px=None,
                 extra_bytes=0) -> str:
    """A fresh scratch folder with room for the grid's accumulators (sparse
    files: `need_px` pixels of them get written, default the whole grid)
    plus `extra_bytes` (--sky overlap's saved inputs)."""
    need = ((grid.npix if need_px is None else need_px) * _BYTES_PER_PX
            + extra_bytes)
    scratch = tempfile.mkdtemp(prefix='roman_mosaic_', dir=scratch_dir)
    free = shutil.disk_usage(scratch).free
    if need > 0.9 * free:
        shutil.rmtree(scratch, ignore_errors=True)
        raise ValueError(f"{label}: scratch needs up to {need / 1e9:.1f} GB, "
                         f"only {free / 1e9:.1f} GB free in {os.path.dirname(scratch)} "
                         f"(set --scratch-dir or TMPDIR)")
    return scratch


def _zp_key(zp) -> str:
    """What split parts record so merge can check they match."""
    return 'off' if zp is None else f'{zp.name} {zp.mode}'


def _zp_tag(zp, units) -> str:
    """MOSZPCOR header value: the table's file name, or 'off'."""
    if zp is None or units != 'MJy/sr':
        return 'off'
    return zp.name[-68:]


def write_products(acc, exps, out_dir, label, members, rows, units, sky0, *,
                   weight='ivar', register=True, sky='match', destripe=None,
                   edge_trim=0, tile=4096, bin_='auto', max_side=8192, png=True,
                   compress=False, display=None, tiles_mode='full',
                   zoom=None, selfcal=None, hips=None, flat=None,
                   clean=None, zp=None) -> dict:
    """Tiles, binned FITS, PNGs and CSVs of a filled grid, and with `zoom`
    (roman_zoom.export keyword arguments) the deep-zoom pyramid and with
    `hips` (roman_hips.export_mosaic keyword arguments) the HiPS, both
    straight from the accumulators. `tiles_mode`: 'full' (SCI + ERR +
    NEXP), 'sci' or 'none'. Returns a summary dict (no timing)."""
    grid = acc.grid
    if not rows:
        raise RuntimeError(f"{label}: no input SCA landed on the grid")
    used = [r for r in rows if r['used']]
    extra = {
        'BUNIT': units,
        'MOSNX': (grid.nx, 'Mosaic grid width (px)'),
        'MOSNY': (grid.ny, 'Mosaic grid height (px)'),
        'NCOMBINE': (len(exps), 'Exposures in the mosaic'),
        'NINPUTS': (len(used), 'Input SCAs used'),
        'FILTER': ','.join(sorted({e.optical_element or '?' for e in exps})),
        'PROGRAM': str(exps[0].program),
        'MOSLABEL': label,
        'MOSWGHT': (weight, 'Input weighting'),
        'MOSKERN': (next((r['kernel'] for r in used if r.get('kernel')),
                         'bilinear'), 'Resampling kernel (drizzle pixfrac)'),
        'MOSREG': (bool(register), 'Inputs registered to the mosaic'),
        'MOSSKY': (sky, "'match': per-SCA sky set to SKYLEVEL"),
        'MOSDSTRP': ((destripe or {}).get('window', 0),
                     'Row destripe window (rows); 0 = off'),
        'MOSEDGE': (int(edge_trim), 'Input SCA edge rows/cols dropped'),
        'MOSSELF': (str(selfcal or 'off')[-68:],
                    'Detector pattern subtracted (--selfcal)'),
        'MOSFLAT': (str(getattr(flat, 'path', None) or 'off')[-68:],
                    'Flat correction applied (--flat-correction)'),
        'MOSCLEAN': (clean.describe()[-68:] if clean is not None else 'off',
                     'Cosmetic clean-up: model pixels (--clean)'),
        'MOSZPCOR': (_zp_tag(zp, units),
                     'WFI flux-scale table applied (x k per SCA)'),
        'MOSZPMOD': (zp.mode if zp is not None and units == 'MJy/sr' else 'off',
                     "'sca': k per filter x SCA; 'level': per filter"),
        'SKYLEVEL': (round(sky0, 6), f'Common sky level [{units}]'),
        'MOSREF': (f'{exps[0].visit_id}_{exps[0].exposure:04d}',
                   'First exposure (registration reference)'),
    }
    cov = coverage_stats(acc)
    _log(f"coverage: {cov}")
    tiles = []
    if tile and tiles_mode != 'none':
        tiles = write_tiles(acc, os.path.join(out_dir, 'tiles'), label,
                            extra, tile=tile, sky0=sky0, compress=compress,
                            sci_only=tiles_mode == 'sci')
    b = (max(1, math.ceil(max(grid.nx, grid.ny) / max_side))
         if str(bin_).lower() == 'auto' else int(bin_))
    sci_b, nexp_b = binned(acc, b, sky0=sky0)

    bw = _binned_wcs(grid.wcs, b)
    hdr = bw.to_header()
    for k, v in extra.items():
        hdr[k] = v
    hdr['MOSBIN'] = (b, 'Block-average factor from the mosaic grid')
    stem = os.path.join(out_dir, f'{label}_bin{b}')
    from roman_fits import _write_hdulist
    _write_hdulist(fits.HDUList([
        fits.PrimaryHDU(data=sci_b, header=hdr),
        fits.ImageHDU(data=nexp_b, header=bw.to_header(), name='NEXP')]),
        stem + '.fits')
    _log(f"wrote {stem}.fits ({sci_b.shape[1]}x{sci_b.shape[0]})")
    pngs = []
    if png:
        bgrid = MosaicGrid(bw, sci_b.shape[1], sci_b.shape[0])
        title = mosaic_title(label, exps, grid, units, b)
        pngs.append(write_png(sci_b, bgrid, b, stem + '.png', title=title,
                              unit=unit_label(units, sky, sky0),
                              display=display))
        pngs.append(write_nexp_png(
            nexp_b, os.path.join(out_dir, f'{label}_nexp_bin{b}.png'),
            title=title.replace('\n', '   ', 1).split('\n')[0]))
    _write_csv(os.path.join(out_dir, 'mosaic_members.csv'), members)
    _write_csv(os.path.join(out_dir, 'mosaic_inputs.csv'), rows)
    del sci_b, nexp_b
    zoomed, hips_dir = {}, None
    if zoom or hips is not None:
        hdr_z = fits.Header()
        for k, v in extra.items():
            hdr_z[k] = v
        prods = _AccProducts(acc, out_dir, label, hdr_z, members, sky0,
                             binned={b: stem + '.fits'})
    if zoom:
        from roman_zoom import MosaicSource, export
        zoomed = export(MosaicSource(prods, display=zoom.get('display')),
                        out_dir=out_dir, **zoom)
    if hips is not None:
        hips_dir = _export_hips(prods, out_dir, hips)
    n_out = sum(1 for r in rows if not r['used'])
    return dict(label=label, grid=(grid.nx, grid.ny), bin=b, tiles=tiles,
                pngs=pngs, coverage=cov, units=units, sky0=sky0,
                n_inputs=len(rows), n_left_out=n_out, zoom=zoomed,
                hips=hips_dir)


def _export_hips(prods, out_dir, hips) -> str | None:
    """HiPS of a finished grid (roman_hips.export_mosaic, same folder and
    files as `roman-hips <out_dir>`). A failure is logged, not raised: the
    mosaic is already on disk and roman-hips can make the HiPS later.
    Returns the HiPS folder or None."""
    try:
        import astropy_healpix  # noqa: F401 - before any HiPS file is made
        from roman_hips import export_mosaic
        return export_mosaic(prods, **hips)
    except ImportError as e:
        _log(f"{prods.label}: no HiPS ({e}; install astropy-healpix, or "
             f"--no-hips)")
    except Exception as e:     # noqa: BLE001 - the mosaic itself is done
        _log(f"{prods.label}: HiPS export failed ({type(e).__name__}: {e}); "
             f"the mosaic is complete, run `roman-hips {out_dir}` to retry")
    return None


def make_mosaic(exps, missions, out_dir, label, *, scas=None,
                pixel_scale=DEFAULT_PIXEL_SCALE, north_up=False, near=None,
                near_radius_arcmin=0.0, weight='ivar', register=True,
                max_shift_reg=50.0, sky='match', tile=4096, bin_='auto',
                max_side=8192, png=True, compress=False, workers=3,
                max_mpix=1500.0, scratch_dir=None, display=None,
                destripe=None, edge_trim=0, feather=0, grid_from=None,
                tiles_mode='full', zoom=None, selfcal=False,
                selfcal_from=None, selfcal_save=None,
                selfcal_min_pointings=SELFCAL_MIN_POINTINGS, hips=None,
                overlap_opts=None, flat=None, clean=None, zp=None,
                selfcal_mask='basic', selfcal_only=False,
                sky_solve_only=False, sky_offsets=None, drizzle=None,
                outlier=None):
    """Plan, accumulate and write one mosaic. `outlier`: None, or
    `reject_outliers` keyword arguments (--outlier-reject; keeps every input
    on the scratch disk, like --sky overlap). `drizzle`: see
    `accumulate_group`. Returns a summary dict.
    `sky_solve_only` (--sky overlap*): pass 1 of the two-pass sky, keep
    only block values, solve, write mosaic_inputs.csv + mosaic_overlaps.csv
    with each input's offset, no mosaic. `sky_offsets`: pass 2, the dict
    from `load_sky_offsets` (with sky 'keep').
    `selfcal`: measure the detector pattern from the group's inputs first
    (`build_patterns`; `selfcal_save` = folder for it); `selfcal_from`: a
    saved pattern folder instead. `hips`: roman_hips.export_mosaic keyword
    arguments for the HiPS folder, None = no HiPS. `flat`: a
    `roman_lflat.FlatCorrection` (or any callable sca -> array) applied to
    every input SCA. `clean`: a `roman_clean.Cleaner`; its CSVs land in
    `out_dir`. `zp`: a `ZpCorrection` (WFI flux-scale table)."""
    t0 = time.perf_counter()
    exps = list(exps)
    grid, predicted = plan_mosaic(
        exps, missions, out_dir, label, scas=scas, pixel_scale=pixel_scale,
        north_up=north_up, near=near, near_radius_arcmin=near_radius_arcmin,
        workers=workers, max_mpix=max_mpix, grid_from=grid_from)
    overlap = sky.startswith('overlap')
    extra = 0
    if sky_solve_only and not overlap:
        raise ValueError("--sky-solve-only needs --sky overlap or overlap-gain")
    if sky_offsets is not None and sky != 'keep':
        raise ValueError("--sky-offsets goes with --sky keep")
    if outlier is not None and (sky_solve_only or clean is not None):
        raise ValueError("--outlier-reject does not go with --sky-solve-only"
                         " or --clean")
    if (overlap and not sky_solve_only) or outlier is not None:
        # Upper bound: every predicted input on the grid as a full SCA.
        n_in = sum(1 for boxes in predicted.values() for a, b, c, d in
                   boxes.values() if b >= 0 and d >= 0 and a <= grid.nx - 1
                   and c <= grid.ny - 1) or 18 * len(exps)
        extra = n_in * SCA_SIZE * SCA_SIZE * (
            _OVERLAP_BYTES_PER_PX + (4 if outlier is not None else 0))
        _log(f"--sky {sky}{' + --outlier-reject' if outlier else ''}: up to {extra / 1e9:.0f} GB more scratch for "
             f"{n_in} saved input(s)")
    if selfcal:
        extra = max(extra, selfcal_scratch_bytes(exps))
        if selfcal_only:
            extra = selfcal_scratch_bytes(exps)
    scratch = _scratch_for(grid, label, scratch_dir,
                           covered_px(grid, predicted), extra)
    try:
        pattern, tag = None, None
        if selfcal:
            pattern, srows = build_patterns(
                exps, missions, scratch, predicted=predicted, grid=grid,
                scas=scas, workers=workers,
                min_pointings=selfcal_min_pointings, save_dir=selfcal_save,
                mask=selfcal_mask)
            _write_csv(os.path.join(out_dir, SELFCAL_CSV), srows)
            tag = (f'self, >= {selfcal_min_pointings} pointings, '
                   f'{selfcal_mask} mask')
            if selfcal_only:
                el = time.perf_counter() - t0
                _log(f"{label}: --selfcal-only, {len(pattern)} pattern(s) "
                     f"in {el / 60:.1f} min; no mosaic")
                return dict(label=label, stage='selfcal-only',
                            n_inputs=sum(r.get('n_files', 0) for r in srows),
                            minutes=el / 60)
        elif selfcal_from:
            pattern, tag = load_patterns(selfcal_from), selfcal_from
        acc = _Accumulators(grid, scratch)
        store = (_OverlapStore(scratch, save=not sky_solve_only,
                               keep_var=outlier is not None)
                 if overlap or outlier is not None else None)
        members, rows, units, skies = accumulate_group(
            exps, missions, grid, acc, predicted=predicted, scas=scas,
            weight=weight, register=register, max_shift_reg=max_shift_reg,
            sky=sky, max_workers=workers, destripe=destripe,
            edge_trim=edge_trim, feather=feather, store=store,
            pattern=pattern, flat=flat, clean=clean, zp=zp,
            sky_offsets=sky_offsets, drizzle=drizzle)
        del pattern
        if overlap:
            summ = sky_overlap(store, acc, gain=sky == 'overlap-gain',
                               out_dir=out_dir, units=units or '',
                               keep_files=outlier is not None,
                               **(overlap_opts or {}))
        nrej = None
        if outlier is not None:
            osumm, nrej = reject_outliers(store, acc, scratch=scratch,
                                          **outlier)
        if sky_solve_only:
            os.makedirs(out_dir, exist_ok=True)
            _write_csv(os.path.join(out_dir, 'mosaic_inputs.csv'), rows)
            el = time.perf_counter() - t0
            _log(f"{label}: --sky-solve-only, {len(rows)} input offsets in "
                 f"{el / 60:.1f} min → {out_dir}/mosaic_inputs.csv; no mosaic")
            return dict(label=label, stage='sky-solve-only',
                        n_inputs=len(rows), minutes=el / 60, **summ)
        summary = write_products(
            acc, exps, out_dir, label, members, rows, units or 'DN/s',
            _sky0(skies, sky), weight=weight, register=register, sky=sky,
            destripe=destripe, edge_trim=edge_trim, tile=tile, bin_=bin_,
            max_side=max_side, png=png, compress=compress, display=display,
            tiles_mode=tiles_mode, zoom=zoom, selfcal=tag, hips=hips,
            flat=flat, clean=clean, zp=zp)
        if nrej is not None:
            summary['outliers'] = osumm
            summary['outlier_map'] = write_nrej(nrej, grid, out_dir, label)
            _write_json(os.path.join(out_dir, f'{label}_outliers.json'),
                        osumm)
        if clean is not None:
            clean.write_csv(out_dir)
    finally:
        shutil.rmtree(scratch, ignore_errors=True)
    el = time.perf_counter() - t0
    n_out = summary['n_left_out']
    _log(f"{label}: done in {el / 60:.1f} min, {len(rows)} input SCA(s)"
         + (f", {n_out} left out (mosaic_inputs.csv)" if n_out else ''))
    return dict(summary, minutes=el / 60)


# ---------------------------------------------------------------------------
# Split runs: one group over several jobs (roman-group-batch --split)
# ---------------------------------------------------------------------------
#
# Stage 'ref' plans the grid and puts the group's first exposure on it (the
# registration reference); stages 1, 2, ... each put one chunk of the other
# exposures on their own copy of the grid, registered against that
# reference; 'merge' adds the parts up and writes the usual products. Parts
# keep only the bounding box they touched (14 bytes per pixel) in
# <out>/<label>/_split/ (or --split-dir/<label>/), which the merge removes.

SPLIT_DIR = '_split'
_SUMS = ('sum_wd', 'sum_w', 'sum_w2v', 'nexp')


def split_parts(n_exp: int, chunk: int) -> list:
    """Member ranges [a, b) of a split run: part 0 = the reference exposure,
    then the others `chunk` at a time."""
    if chunk < 1:
        raise ValueError(f"--split-chunk must be >= 1, got {chunk}")
    return [(0, 1)] + [(a, min(a + chunk, n_exp))
                       for a in range(1, n_exp, chunk)]


def _member_keys(exps) -> list:
    return [[e.visit_id, int(e.exposure)] for e in exps]


def _touched_box(acc):
    """(y0, y1, x0, x1) bounding box of NEXP > 0, or None."""
    rows, cols = [], []
    for ys, xs in acc.blocks():
        blk = np.asarray(acc.nexp[ys, xs]) > 0
        yy = np.flatnonzero(blk.any(axis=1))
        if yy.size:
            xx = np.flatnonzero(blk.any(axis=0))
            rows += [ys.start + yy[0], ys.start + yy[-1] + 1]
            cols += [xs.start + xx[0], xs.start + xx[-1] + 1]
    if not rows:
        return None
    return int(min(rows)), int(max(rows)), int(min(cols)), int(max(cols))


def _box_blocks(acc, box):
    """(ys, xs) written blocks of `acc`, clipped to box (y0, y1, x0, x1)."""
    y0, y1, x0, x1 = box
    for ys, xs in acc.blocks():
        a, b = max(ys.start, y0), min(ys.stop, y1)
        c, d = max(xs.start, x0), min(xs.stop, x1)
        if a < b and c < d:
            yield slice(a, b), slice(c, d)


def _copy_out(acc, src, box, path):
    """src[box] to a .npy file, only the blocks `acc` wrote to (the file
    stays sparse; the rest reads back as zero, i.e. NaN for the ref)."""
    y0, y1, x0, x1 = box
    is_ref = isinstance(src, _RefArray)
    out = np.lib.format.open_memmap(path, mode='w+',
                                    dtype=np.int32 if is_ref else src.dtype,
                                    shape=(y1 - y0, x1 - x0))
    if is_ref:
        out = _RefArray(out)
    for ys, xs in _box_blocks(acc, box):
        out[ys.start - y0:ys.stop - y0, xs.start - x0:xs.stop - x0] = src[ys, xs]
    out.flush()
    del out


def _blocks_of(shape, step=BLOCK):
    for r in range(0, shape[0], step):
        for c in range(0, shape[1], step):
            yield slice(r, min(r + step, shape[0])), slice(c, min(c + step, shape[1]))


def _json_default(o):
    return o.item() if hasattr(o, 'item') else str(o)


def _write_json(path, obj):
    import json
    tmp = path + '.tmp'
    with open(tmp, 'w') as f:
        json.dump(obj, f, default=_json_default)
    os.replace(tmp, path)


def _read_json(path):
    import json
    with open(path) as f:
        return json.load(f)


def _part_path(split_dir, k, what='json'):
    return os.path.join(split_dir, f'part_{k:03d}' + (
        '.json' if what == 'json' else f'_{what}.npy'))


def _save_part(acc, split_dir, k, a, b, members, rows, units, skies,
               ref=False, zp=None):
    """One part's touched box of the sums (and, for part 0, of the
    registration reference); the JSON is written last and marks it done."""
    box = _touched_box(acc)
    if box is not None:
        for name in _SUMS + (('ref',) if ref else ()):
            _copy_out(acc, getattr(acc, name), box, _part_path(split_dir, k, name))
    _write_json(_part_path(split_dir, k), dict(
        part=k, members_range=[a, b], box=box, units=units,
        zp_correction=_zp_key(zp),
        skies=[float(v) for v in skies], members=members, rows=rows))
    mb = 0 if box is None else (box[1] - box[0]) * (box[3] - box[2]) / 1e6
    _log(f"part {k} (members {a}-{b - 1}): {mb:.0f} Mpx box → {split_dir}")


def _load_grid(split_dir, exps, label):
    """(MosaicGrid, predicted, info) the ref stage saved; refuses if the
    group's members differ from the ones it planned."""
    from astropy.wcs import WCS
    path = os.path.join(split_dir, 'grid.json')
    if not os.path.exists(path):
        raise RuntimeError(f"{label}: no {path}; run --split-stage ref first")
    info = _read_json(path)
    if info['members'] != _member_keys(exps):
        raise RuntimeError(f"{label}: the group's exposures differ from the "
                           f"ones the ref stage planned; run it again")
    if not os.path.exists(_part_path(split_dir, 0)):
        raise RuntimeError(f"{label}: the ref stage did not finish "
                           f"(no {_part_path(split_dir, 0)}); run it again")
    grid = MosaicGrid(WCS(fits.Header.fromstring(info['wcs'])),
                      info['nx'], info['ny'])
    predicted = {(v, int(e)): {int(s): tuple(bx) for s, bx in boxes.items()}
                 for v, e, boxes in info['predicted']}
    return grid, predicted, info


def run_split_stage(stage, exps, missions, out_dir, label, *, chunk,
                    split_dir=None, scas=None,
                    pixel_scale=DEFAULT_PIXEL_SCALE, north_up=False,
                    near=None, near_radius_arcmin=0.0, weight='ivar',
                    register=True, max_shift_reg=50.0, sky='match',
                    tile=4096, bin_='auto', max_side=8192, png=True,
                    compress=False, workers=3, max_mpix=1500.0,
                    scratch_dir=None, display=None, destripe=None,
                    edge_trim=0, feather=0, grid_from=None, tiles_mode='full',
                    zoom=None, selfcal=False, selfcal_from=None,
                    selfcal_save=None, selfcal_min_pointings=None, hips=None,
                    overlap_opts=None, flat=None, clean=None, zp=None,
                    sky_offsets=None, drizzle=None, **_ignored):
    """One stage of a split mosaic: 'ref', a part number (1, 2, ...) or
    'merge'. Every stage must get the same group and options. Only a saved
    pattern (`selfcal_from`), no `selfcal`."""
    if selfcal:
        raise ValueError("--selfcal needs every input in one job; build the "
                         "pattern first (--selfcal --selfcal-save DIR) and "
                         "give the stages --selfcal-from DIR")
    if sky.startswith('overlap'):
        raise ValueError(f"--sky {sky} needs every input in one job; "
                         f"not available with --split-stage")
    t0 = time.perf_counter()
    exps = list(exps)
    # Always a folder of our own: the ref stage empties it, merge removes it.
    split_dir = (os.path.join(split_dir, label) if split_dir
                 else os.path.join(out_dir, SPLIT_DIR))
    parts = split_parts(len(exps), chunk)
    acc_kw = dict(scas=scas, weight=weight, register=register,
                  max_shift_reg=max_shift_reg, sky=sky, max_workers=workers,
                  destripe=destripe, edge_trim=edge_trim, feather=feather,
                  n_total=len(exps),
                  ref_exp=exps[0], flat=flat, clean=clean, zp=zp,
                  sky_offsets=sky_offsets, drizzle=drizzle)
    if selfcal_from and stage != 'merge':
        acc_kw['pattern'] = load_patterns(selfcal_from)

    if stage == 'ref':
        shutil.rmtree(split_dir, ignore_errors=True)
        os.makedirs(split_dir)
        grid, predicted = plan_mosaic(
            exps, missions, out_dir, label, scas=scas,
            pixel_scale=pixel_scale, north_up=north_up, near=near,
            near_radius_arcmin=near_radius_arcmin, workers=workers,
            max_mpix=max_mpix, grid_from=grid_from)
        _write_json(os.path.join(split_dir, 'grid.json'), dict(
            label=label, wcs=grid.wcs.to_header_string(), nx=grid.nx,
            ny=grid.ny, chunk=chunk, n_parts=len(parts),
            members=_member_keys(exps),
            predicted=[[v, e, {str(s): list(bx) for s, bx in boxes.items()}]
                       for (v, e), boxes in predicted.items()]))
        k = 0
    elif stage == 'merge':
        grid, predicted, info = _load_grid(split_dir, exps, label)
        if info['chunk'] != chunk:
            raise RuntimeError(f"{label}: planned with --split-chunk "
                               f"{info['chunk']}, merge got {chunk}")
    else:
        k = int(stage)
        if not 1 <= k < len(parts):
            raise ValueError(f"{label}: part {k} out of range; "
                             f"{len(exps)} exposures in chunks of {chunk} "
                             f"make parts 1-{len(parts) - 1}")
        grid, predicted, info = _load_grid(split_dir, exps, label)
        if info['chunk'] != chunk:
            raise RuntimeError(f"{label}: planned with --split-chunk "
                               f"{info['chunk']}, part got {chunk}")

    keys = None
    if stage != 'merge':
        a, b = parts[k]
        keys = {(e.visit_id, e.exposure) for e in [exps[0]] + exps[a:b]}
    scratch = _scratch_for(grid, label, scratch_dir,
                           covered_px(grid, predicted, keys))
    try:
        acc = _Accumulators(grid, scratch)
        if stage == 'merge':
            summary = _merge_parts(acc, split_dir, parts, exps, out_dir,
                                   label, sky=sky, weight=weight,
                                   register=register, destripe=destripe,
                                   edge_trim=edge_trim,
                                   tile=tile, bin_=bin_, max_side=max_side,
                                   png=png, compress=compress,
                                   display=display, tiles_mode=tiles_mode,
                                   zoom=zoom, selfcal=selfcal_from, hips=hips,
                                   flat=flat, clean=clean, zp=zp)
        else:
            a, b = parts[k]
            if k:
                ref = _read_json(_part_path(split_dir, 0))
                if ref['box'] is not None:
                    y0, y1, x0, x1 = ref['box']
                    src = _RefArray(np.load(_part_path(split_dir, 0, 'ref'),
                                            mmap_mode='r'))
                    nexp = np.load(_part_path(split_dir, 0, 'nexp'),
                                   mmap_mode='r')
                    for ys, xs in _blocks_of(nexp.shape):
                        if (np.asarray(nexp[ys, xs]) > 0).any():
                            acc.ref[y0 + ys.start:y0 + ys.stop,
                                    x0 + xs.start:x0 + xs.stop] = src[ys, xs]
                    del src, nexp
            members, rows, units, skies = accumulate_group(
                exps[a:b], missions, grid, acc, predicted=predicted,
                start=a, **acc_kw)
            acc.flush()
            _save_part(acc, split_dir, k, a, b, members, rows, units, skies,
                       ref=(k == 0), zp=zp)
            if clean is not None:
                # Per-star tables stay per stage; mosaic_inputs.csv has the sums.
                clean.write_csv(os.path.join(out_dir, f'clean_part{k:03d}'))
            summary = dict(label=label, part=k, n_inputs=len(rows))
    finally:
        shutil.rmtree(scratch, ignore_errors=True)
    el = time.perf_counter() - t0
    _log(f"{label}: split stage {stage} done in {el / 60:.1f} min")
    if stage == 'merge':
        shutil.rmtree(split_dir, ignore_errors=True)
    return dict(summary, stage=str(stage), minutes=el / 60)


def _merge_parts(acc, split_dir, parts, exps, out_dir, label, *, sky,
                 **write_kw):
    """Add every part's sums onto `acc`, then write the products."""
    infos, missing = [], []
    for k, (a, b) in enumerate(parts):
        path = _part_path(split_dir, k)
        if not os.path.exists(path):
            missing.append(k)
            continue
        info = _read_json(path)
        if info['members_range'] != [a, b]:
            raise RuntimeError(f"{label}: part {k} covers members "
                               f"{info['members_range']}, expected {[a, b]}")
        infos.append(info)
    if missing:
        raise RuntimeError(f"{label}: part(s) {missing} of 0-{len(parts) - 1} "
                           f"not finished; rerun them, then merge")
    for info in infos:
        if info['box'] is None:
            continue
        y0, y1, x0, x1 = info['box']
        srcs = {name: np.load(_part_path(split_dir, info['part'], name),
                              mmap_mode='r') for name in _SUMS}
        # Only the blocks the part wrote to: adding its zeros elsewhere
        # would allocate the whole box on the (sparse) scratch.
        for ys, xs in _blocks_of(srcs['nexp'].shape):
            if not (np.asarray(srcs['nexp'][ys, xs]) > 0).any():
                continue
            gy = slice(y0 + ys.start, y0 + ys.stop)
            gx = slice(x0 + xs.start, x0 + xs.stop)
            for name, src in srcs.items():
                getattr(acc, name)[gy, gx] += src[ys, xs]
            acc.mark(gy, gx)
        del srcs
    acc.flush()
    units = {i['units'] for i in infos} - {None}
    if len(units) > 1:
        raise RuntimeError(f"{label}: parts disagree on units {units}")
    want = _zp_key(write_kw.get('zp'))
    got = {i.get('zp_correction', 'off') for i in infos}
    if got != {want}:
        raise RuntimeError(f"{label}: parts were made with flux-scale "
                           f"correction {sorted(got)}, merge has {want!r}; "
                           f"run every stage with the same "
                           f"--zp-correction / --no-zp-correction")
    members = [m for i in infos for m in i['members']]
    rows = [r for i in infos for r in i['rows']]
    skies = [v for i in infos for v in i['skies']]
    _log(f"{label}: merged {len(infos)} part(s), {len(rows)} input SCA(s)")
    return write_products(acc, exps, out_dir, label, members, rows,
                          units.pop() if units else 'DN/s',
                          _sky0(skies, sky), sky=sky, **write_kw)


# ---------------------------------------------------------------------------
# Reading a mosaic back: re-render PNGs from the tiles (also roman-color)
# ---------------------------------------------------------------------------

FOOTPRINT_CSV = 'mosaic_footprint.csv'


def footprint_rows(foot: dict, grid: MosaicGrid) -> list:
    """Rows of mosaic_footprint.csv: the 8 edge points (corners and edge
    middles, in order around the SCA) of each SCA of the first exposure, on
    the sky and on the grid (0-based px)."""
    rows = []
    for sca in sorted(foot):
        x, y = grid.to_pixel(foot[sca]['ra'], foot[sca]['dec'])
        for k in range(len(x)):
            rows.append(dict(sca=sca, point=k,
                             ra=round(float(foot[sca]['ra'][k]), 8),
                             dec=round(float(foot[sca]['dec'][k]), 8),
                             x=round(float(x[k]), 2), y=round(float(y[k]), 2)))
    return rows


def _binned_wcs(w, b: int, x0: int = 0, y0: int = 0):
    """TAN WCS of the grid `w` cropped at (x0, y0) and block-averaged by
    `b`: binned pixel j covers grid pixels x0 + j·b … x0 + j·b + b − 1."""
    from astropy.wcs import WCS
    out = WCS(naxis=2)
    out.wcs.ctype = list(w.wcs.ctype)
    out.wcs.crval = list(w.wcs.crval)
    out.wcs.cunit = ['deg', 'deg']
    out.wcs.cd = w.pixel_scale_matrix * b
    out.wcs.crpix = (np.asarray(w.wcs.crpix) - [x0, y0] - 0.5) / b + 0.5
    return out


def _read_csv(path) -> list:
    if not os.path.exists(path):
        return []
    with open(path, newline='') as f:
        return list(csv.DictReader(f))


def _sci_hdu(hdul):
    """SCI image of a tile: the primary HDU, or 'SCI' when RICE-compressed
    by this tool. Externally fpack'd tiles (e.g. .fits.fz recompressed for
    S3 storage) carry no 'SCI' extname and an empty primary HDU, so fall
    back to the first HDU that actually has pixel data."""
    try:
        return hdul['SCI']
    except KeyError:
        pass
    if hdul[0].data is not None or 'MOSX0' in hdul[0].header:
        return hdul[0]
    for h in hdul[1:]:
        if h.data is not None or 'MOSX0' in h.header:
            return h
    return hdul[0]


def _pixels(hdu):
    """Sliceable pixels of an image HDU: `.section` reads (and for
    RICE tiles decompresses) only the rows asked for."""
    return hdu.section if hasattr(hdu, 'section') else hdu.data


class MosaicProducts:
    """A roman-mosaic output folder read back from disk: the full-resolution
    tiles (or, without them, the binned FITS), the grid WCS and size, and
    the CSVs. `path` = the mosaic folder, its tiles/ folder or one tile."""

    def __init__(self, path):
        import glob
        from astropy.wcs import WCS
        path = os.path.abspath(os.path.expanduser(path))
        if os.path.isfile(path):
            path = os.path.dirname(path)
        if os.path.basename(path) == 'tiles':
            path = os.path.dirname(path)
        self.root = path
        self.tiles = []             # (path, x0, y0, nx, ny)
        hdr = None
        for f in sorted(glob.glob(os.path.join(path, 'tiles', '*.fits'))
                        + glob.glob(os.path.join(path, 'tiles', '*.fits.fz'))):
            with fits.open(f) as hdul:
                h = _sci_hdu(hdul).header
                if 'MOSX0' not in h:
                    continue
                self.tiles.append((f, int(h['MOSX0']), int(h['MOSY0']),
                                   int(h['NAXIS1']), int(h['NAXIS2'])))
                if hdr is None:
                    hdr = h.copy()
        self.binned = {}            # bin factor -> path
        for f in glob.glob(os.path.join(path, '*_bin*.fits')):
            h = fits.getheader(f)
            if 'MOSBIN' in h:
                self.binned[int(h['MOSBIN'])] = f
        if hdr is not None:
            t0 = self.tiles[0]
            w = WCS(hdr, naxis=2)
            w.wcs.crpix = np.asarray(w.wcs.crpix) + [t0[1], t0[2]]
            nx = max(t[1] + t[3] for t in self.tiles)
            ny = max(t[2] + t[4] for t in self.tiles)
        elif self.binned:
            b = min(self.binned)
            hdr = fits.getheader(self.binned[b])
            wb = WCS(hdr, naxis=2)
            w = _binned_wcs(wb, 1)
            w.wcs.cd = wb.pixel_scale_matrix / b
            w.wcs.crpix = (np.asarray(wb.wcs.crpix) - 0.5) * b + 0.5
            nx, ny = int(hdr['NAXIS1']) * b, int(hdr['NAXIS2']) * b
        else:
            raise FileNotFoundError(
                f"{path}: no roman-mosaic tiles (tiles/*.fits) or binned "
                f"FITS (*_binN.fits) found")
        self.header = hdr
        self.grid = MosaicGrid(w, hdr.get('MOSNX', nx), hdr.get('MOSNY', ny))
        self.label = hdr.get('MOSLABEL') or os.path.basename(path)
        self.units = hdr.get('BUNIT', '')
        self.sky = str(hdr.get('MOSSKY', 'keep'))
        self.sky0 = float(hdr.get('SKYLEVEL', 0.0))
        self.filter = str(hdr.get('FILTER', '?'))
        self.members = _read_csv(os.path.join(path, 'mosaic_members.csv'))
        self.footprint = _read_footprint(path)

    @property
    def has_pixels(self) -> bool:
        """Full-resolution pixels available (`load(1, ...)`, `sample`)."""
        return bool(self.tiles)

    def sample(self, box, step):
        """Finite full-resolution SCI pixels on every `step`-th row and
        column of `box` (grid-aligned, no block averaging)."""
        x0, x1, y0, y1 = box
        out = []
        for f, tx, ty, tw, th in self.tiles:
            ix0, ix1 = max(tx, x0), min(tx + tw, x1)
            iy0, iy1 = max(ty, y0), min(ty + th, y1)
            if ix1 <= ix0 or iy1 <= iy0:
                continue
            ix0 += -(ix0 - x0) % step
            iy0 += -(iy0 - y0) % step
            with fits.open(f, memmap=True) as hdul:
                d = np.asarray(_pixels(_sci_hdu(hdul))[iy0 - ty:iy1 - ty:step,
                                                   ix0 - tx:ix1 - tx:step],
                               dtype=np.float32)
            out.append(d[np.isfinite(d)])
        return np.concatenate(out) if out else np.zeros(0, np.float32)

    @property
    def pixel_scale(self) -> float:
        """arcsec / px of the full-resolution grid."""
        return abs(np.linalg.det(self.grid.wcs.pixel_scale_matrix)) ** 0.5 * 3600

    # -- regions (x0, x1, y0, y1), grid px, end-exclusive -------------------

    def whole(self) -> tuple:
        return 0, self.grid.nx, 0, self.grid.ny

    def box_near(self, ra, dec, radius_arcmin=0.0) -> tuple:
        """Box of half-width `radius_arcmin` (0: half an SCA) around
        (ra, dec), clipped to the grid (as roman-mosaic --near)."""
        half = ((radius_arcmin * 60.0) if radius_arcmin > 0
                else SCA_SIZE * DEFAULT_PIXEL_SCALE / 2.0) / self.pixel_scale
        cx, cy = self.grid.to_pixel([ra], [dec])
        return self._clip((cx[0] - half, cx[0] + half,
                           cy[0] - half, cy[0] + half), f"--near {ra} {dec}")

    def box_sca(self, sca: int) -> tuple:
        """Bounding box of the first exposure's SCA `sca` on the grid."""
        x, y = self.outline(sca)
        return self._clip((min(x), max(x), min(y), max(y)), f"SCA {sca}")

    def _clip(self, box, what):
        x0, x1 = max(0, math.floor(box[0])), min(self.grid.nx, math.ceil(box[1]) + 1)
        y0, y1 = max(0, math.floor(box[2])), min(self.grid.ny, math.ceil(box[3]) + 1)
        if x1 <= x0 or y1 <= y0:
            raise ValueError(f"{what} is outside the mosaic {self.label}")
        return x0, x1, y0, y1

    def outline(self, sca: int):
        if not self.footprint:
            raise ValueError(
                f"{self.root} has no {FOOTPRINT_CSV} (mosaics made before "
                f"it was added); SCA outlines need a new roman-mosaic run")
        if sca not in self.footprint:
            raise ValueError(f"SCA {sca} is not in the footprint of "
                             f"{self.label} (have {sorted(self.footprint)})")
        return self.footprint[sca]

    def outline_mask(self, shape, b: int, box, scas=None):
        """Boolean (ny, nx) mask of the binned region `box`: True inside the
        outlines of `scas` (default all) of the first exposure."""
        from PIL import Image, ImageDraw
        im = Image.new('1', (shape[1], shape[0]), 0)
        draw = ImageDraw.Draw(im)
        for sca in (scas or sorted(self.footprint)):
            x, y = self.outline(sca)
            # Binned pixel j is centred on grid pixel x0 + j·b + (b − 1)/2.
            pts = [((xi - box[0] - (b - 1) / 2.0) / b,
                    (yi - box[2] - (b - 1) / 2.0) / b) for xi, yi in zip(x, y)]
            draw.polygon(pts, fill=1, outline=1)
        return np.array(im, dtype=bool)

    # -- pixels ------------------------------------------------------------

    def load(self, b: int = 1, box=None, quiet=False):
        """(sci, wcs) of the grid region `box` (default all) block-averaged
        by `b` (mean of the covered pixels in each block, NaN where none;
        partial blocks at the far edges dropped). Reads only the tiles that
        overlap, one at a time; the whole grid at a bin roman-mosaic already
        wrote comes from that binned FITS. `quiet`: no log line (many small
        reads, as roman-hips)."""
        x0, x1, y0, y1 = box or self.whole()
        nxb, nyb = (x1 - x0) // b, (y1 - y0) // b
        if nxb < 1 or nyb < 1:
            raise ValueError(f"region {x1 - x0}x{y1 - y0} px is smaller than "
                             f"one {b}x{b} block")
        wb = _binned_wcs(self.grid.wcs, b, x0, y0)
        if ((x0, y0) == (0, 0) and (nxb, nyb) == (self.grid.nx // b,
                                                   self.grid.ny // b)
                and b in self.binned):
            sci = fits.getdata(self.binned[b], 0).astype(np.float32)
            if sci.shape == (nyb, nxb):
                _log(f"{self.label}: read {os.path.basename(self.binned[b])}")
                return sci, wb
        if not self.tiles:
            raise ValueError(
                f"{self.root}: no full-resolution tiles (made with "
                f"--tile-size 0?); only the whole grid binned x"
                f"{sorted(self.binned)} can be shown")
        if b == 1:              # full resolution: tiles don't overlap, copy
            s = np.full((nyb, nxb), np.nan, np.float32)
        else:
            s = np.zeros((nyb, nxb), np.float32)
            n = np.zeros((nyb, nxb), np.float32)
        xe, ye = x0 + nxb * b, y0 + nyb * b
        n_read = 0
        for f, tx, ty, tw, th in self.tiles:
            ix0, ix1 = max(tx, x0), min(tx + tw, xe)
            iy0, iy1 = max(ty, y0), min(ty + th, ye)
            if ix1 <= ix0 or iy1 <= iy0:
                continue
            with fits.open(f, memmap=True) as hdul:
                d = np.asarray(_pixels(_sci_hdu(hdul))[iy0 - ty:iy1 - ty,
                                                   ix0 - tx:ix1 - tx],
                               dtype=np.float32)
            n_read += 1
            if b == 1:
                s[iy0 - y0:iy1 - y0, ix0 - x0:ix1 - x0] = d
                continue
            ok = np.isfinite(d)
            d[~ok] = 0.0
            jx = (np.arange(ix0, ix1) - x0) // b
            jy = (np.arange(iy0, iy1) - y0) // b
            cs = np.flatnonzero(np.r_[True, jx[1:] != jx[:-1]])
            rs = np.flatnonzero(np.r_[True, jy[1:] != jy[:-1]])
            out = (slice(jy[0], jy[-1] + 1), slice(jx[0], jx[-1] + 1))
            for acc, v in ((s, d), (n, ok.astype(np.float32))):
                acc[out] += np.add.reduceat(np.add.reduceat(
                    v, rs, axis=0, dtype=np.float64), cs, axis=1)
            del d, ok
        if b == 1:
            sci = s
        else:
            with np.errstate(divide='ignore', invalid='ignore'):
                sci = np.where(n > 0, s / n, np.nan).astype(np.float32)
        if not quiet:
            _log(f"{self.label}: {nxb}x{nyb} px (bin {b}) from {n_read} tile(s)")
        return sci, wb

    # -- labels ------------------------------------------------------------

    def n_pointings(self, tol_arcsec=1.0) -> int:
        seen = []
        for m in self.members:
            try:
                p = (float(m['dx_arcsec']), float(m['dy_arcsec']))
            except (KeyError, ValueError):
                continue
            if not any(math.hypot(p[0] - q[0], p[1] - q[1]) <= tol_arcsec
                       for q in seen):
                seen.append(p)
        return len(seen) or 1

    def times(self):
        starts = [m.get('start', '').split('.')[0] for m in self.members]
        starts = [t for t in starts if t]
        return (starts[0], starts[-1]) if starts else (None, None)

    def n_exposures(self) -> int:
        return len(self.members) or int(self.header.get('NCOMBINE', 0))

    def title(self, b: int, box=None) -> str:
        box = box or self.whole()
        cx, cy = (box[0] + box[1] - 1) / 2.0, (box[2] + box[3] - 1) / 2.0
        ra, dec = self.grid.wcs.wcs_pix2world([cx], [cy], 0)
        start, end = self.times()
        return _title(
            self.label, prog=self.header.get('PROGRAM', '?'),
            filt=self.filter, n_exp=self.n_exposures(),
            n_point=self.n_pointings(), ra=float(ra[0]) % 360.0,
            dec=float(dec[0]), start=start, end=end, nx=self.grid.nx,
            ny=self.grid.ny, scale=self.pixel_scale, b=b,
            region=None if tuple(box) == self.whole() else box)


def _read_footprint(path) -> dict:
    """{sca: (xs, ys)} of mosaic_footprint.csv in the folder `path`."""
    out = {}
    for r in _read_csv(os.path.join(path, FOOTPRINT_CSV)):
        xs, ys = out.setdefault(int(r['sca']), ([], []))
        xs.append(float(r['x']))
        ys.append(float(r['y']))
    return out


class _AccProducts(MosaicProducts):
    """A grid still in its accumulators, read like MosaicProducts at full
    resolution: `roman-mosaic --zoom` and its HiPS without writing or
    reading tiles. `binned` = {bin: path} of binned FITS already written
    (roman-hips picks its candidate tiles from them)."""

    def __init__(self, acc, out_dir, label, header, members, sky0,
                 binned=None):
        self.acc, self.root, self.label = acc, out_dir, label
        self.tiles, self.binned = [], dict(binned or {})
        self.header, self.grid = header, acc.grid
        self.units = header.get('BUNIT', '')
        self.sky = str(header.get('MOSSKY', 'keep'))
        self.sky0 = float(sky0)
        self.filter = str(header.get('FILTER', '?'))
        self.members = members
        self.footprint = _read_footprint(out_dir)

    has_pixels = True

    def load(self, b: int = 1, box=None, quiet=True):
        if b != 1:
            raise ValueError('accumulators are read at full resolution only')
        x0, x1, y0, y1 = box or self.whole()
        sci = np.full((y1 - y0, x1 - x0), np.nan, np.float32)
        for ys, xs in _box_blocks(self.acc, (y0, y1, x0, x1)):
            sci[ys.start - y0:ys.stop - y0, xs.start - x0:xs.stop - x0] = \
                _finish(self.acc, ys, xs, self.sky0)[0]
        return sci, _binned_wcs(self.grid.wcs, 1, x0, y0)

    def sample(self, box, step):
        x0, x1, y0, y1 = box
        out = []
        for ys, xs in _box_blocks(self.acc, (y0, y1, x0, x1)):
            ys = slice(ys.start + (-(ys.start - y0) % step), ys.stop, step)
            xs = slice(xs.start + (-(xs.start - x0) % step), xs.stop, step)
            if ys.start >= ys.stop or xs.start >= xs.stop:
                continue
            d = _finish(self.acc, ys, xs, self.sky0)[0]
            out.append(d[np.isfinite(d)])
        return np.concatenate(out) if out else np.zeros(0, np.float32)


def _auto_bin(box, max_side=8192) -> int:
    return max(1, math.ceil(max(box[1] - box[0], box[3] - box[2]) / max_side))


def render_tiles(path, *, bin_='auto', near=None, radius_arcmin=0.0, sca=None,
                 clip_to_scas=False, display=None, png=None, out_dir=None,
                 max_side=8192, tool='roman-mosaic', name=None, fits_out=None):
    """Grayscale PNG of a mosaic already on disk (no MAST; `path` may also
    be a MosaicProducts): the whole grid,
    a box around `near` = (ra, dec), or the first exposure's SCA `sca`
    (pixels outside its outline blanked). `clip_to_scas` blanks everything
    outside the first exposure's SCA outlines (the native SCA layout).
    `display` as DISPLAY_DEFAULTS. The PNG goes to `png`, else
    `out_dir`/`name` (default: the mosaic folder, a name from the label,
    region and display tags). Returns the PNG path."""
    mp = path if isinstance(path, MosaicProducts) else MosaicProducts(path)
    if sca is not None:
        box = mp.box_sca(sca)
    elif near is not None:
        box = mp.box_near(near[0], near[1], radius_arcmin)
    else:
        box = mp.whole()
    b = _auto_bin(box, max_side) if str(bin_).lower() == 'auto' else int(bin_)
    sci, wb = mp.load(b, box)
    if sca is not None or clip_to_scas:
        sci[~mp.outline_mask(sci.shape, b, box,
                             scas=None if sca is None else [sca])] = np.nan
    base_bits = [mp.label, f'bin{b}']
    if sca is not None:
        base_bits.append(f'sca{sca:02d}')
    elif near is not None:
        base_bits.append(f'near{near[0]:.4f}{near[1]:+.4f}')
    if clip_to_scas and sca is None:
        base_bits.append('scas')
    if fits_out:
        fits_path = (fits_out if isinstance(fits_out, str)
                     else os.path.join(out_dir or mp.root, '_'.join(base_bits) + '.fits'))
        hdr = wb.to_header()
        for k in ('BUNIT', 'FILTER', 'MOSLABEL', 'MOSWGHT', 'MOSREG', 'MOSSKY',
                  'MOSDSTRP', 'SKYLEVEL', 'MOSREF', 'MOSNX', 'MOSNY'):
            if mp.header is not None and k in mp.header:
                hdr[k] = (mp.header[k], mp.header.comments[k])
        hdr['MOSBIN'] = (b, 'Block-average factor from the mosaic grid')
        from roman_fits import _write_hdulist
        _write_hdulist(fits.HDUList([fits.PrimaryHDU(data=sci, header=hdr)]),
                       fits_path)
        _log(f"wrote {fits_path} ({sci.shape[1]}x{sci.shape[0]})")
    if png is None:
        if name is None:
            tag = _display_tag(display)
            name = '_'.join(base_bits + ([tag] if tag else [])) + '.png'
        png = os.path.join(out_dir or mp.root, name)
    title = mp.title(b, box)
    if sca is not None:
        title = title.replace('\n', f'  |  WFI{sca:02d} of the first exposure\n', 1)
    write_png(sci, MosaicGrid(wb, sci.shape[1], sci.shape[0]), b, png,
              title=title, unit=unit_label(mp.units, mp.sky, mp.sky0),
              tool=tool, display=display)
    return png


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def add_display_args(p, title):
    """--stretch/--lo-sigma/--hi-pct/--hi-sigma/--lo/--hi (DISPLAY_DEFAULTS),
    shared with roman-zoom."""
    disp = p.add_argument_group(
        title,
        'Limits: sky + LO_SIGMA·rms up to the HI_PCT percentile, capped at '
        'sky + HI_SIGMA·rms; --lo / --hi (in the mosaic units) override.')
    disp.add_argument('--stretch', default='asinh',
                      choices=('asinh', 'sqrt', 'log', 'midtone', 'linear'),
                      help='Intensity stretch (default asinh). midtone = '
                           'midtones transfer function, 10%% of the range '
                           'maps to mid-gray.')
    disp.add_argument('--lo-sigma', type=float, default=-1.0, metavar='K',
                      help='Black level, sky + K·rms (default -1).')
    disp.add_argument('--hi-pct', type=float, default=99.5, metavar='P',
                      help='White level, P-th percentile (default 99.5).')
    disp.add_argument('--hi-sigma', type=float, default=50.0, metavar='K',
                      help='Cap the white level at sky + K·rms (default 50; '
                           '0 = no cap).')
    disp.add_argument('--lo', type=float, default=None, metavar='V',
                      help='Black level in the mosaic units (MJy/sr).')
    disp.add_argument('--hi', type=float, default=None, metavar='V',
                      help='White level in the mosaic units (MJy/sr).')


def display_from_args(args) -> dict:
    return dict(stretch=args.stretch, lo_sigma=args.lo_sigma,
                hi_pct=args.hi_pct, hi_sigma=args.hi_sigma or None,
                lo=args.lo, hi=args.hi)


@roman_cmdlog.logged('roman-mosaic')
def _cli():
    import argparse
    import warnings
    warnings.filterwarnings('ignore')

    from roman_fits import (_check_group_homogeneity, _dither_kwargs,
                            _group_exposures, _phot_output_root,
                            _resolve_exposure_keys, _select_groups,
                            write_groups_json)
    from roman_mast import (add_list_data_args, list_data_from_args,
                            parse_int_spec, print_summary)

    p = argparse.ArgumentParser(
        description="Stream Roman WFI exposures from MAST into gap-filled "
                    "sky mosaics (FITS tiles + binned FITS + PNG), one per "
                    "group.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""\
Each group (--group-by, default 'dither') becomes one mosaic on a single
tangent-plane grid at the native 0.11"/px, aligned with the detectors of
the group's first exposure. Dithers fill the chip gaps.

    <out-dir>/<label>/
        tiles/<label>_xNNyNN.fits    full resolution (SCI, ERR, NEXP)
        <label>_binN.fits            whole mosaic, block-averaged
        <label>_binN.png             quick look, N/E compass
        <label>_nexp_binN.png        exposures per pixel
        mosaic_members.csv, mosaic_inputs.csv, mosaic_footprint.csv
        <label>_hips/                HiPS for Aladin / Pixel Clarity
                                     (roman-hips; --no-hips skips it)
        <label>_zoom/index.html      --zoom: full resolution in a browser

Default <out-dir>: roman-phot's output root + <program>/mosaics/.
Peak RAM is ~1.5-2.5 GB whatever the number of exposures; scratch disk is
18 bytes per covered grid pixel (sparse files in TMPDIR or --scratch-dir).

Examples:
  # What would be mosaicked (groups, members, offsets), nothing streamed
  roman-mosaic --program 1084 --filter F158 --list

  # One mosaic per dither group of program 1084 F158
  roman-mosaic --program 1084 --filter F158

  # Only around one position (5' half-width box), north up
  roman-mosaic --program 1084 --filter F158 --near 264.3 73.05 --radius 5 --north-up

  # View the full-resolution tiles in DS9
  ds9 -mosaic wcs <label>/tiles/*.fits

  # Re-render the PNG from the tiles already on disk (no MAST): sqrt
  # stretch, brighter top end, binned x8
  roman-mosaic --from-tiles <out-dir>/<label> --stretch sqrt --hi-pct 99.9 --bin 8

  # Full resolution around one position, or only the first exposure's
  # SCA outlines (chip gaps left blank)
  roman-mosaic --from-tiles <out-dir>/<label> --near 264.3 73.05 --radius 2
  roman-mosaic --from-tiles <out-dir>/<label> --clip-to-scas

  # Full resolution in a web browser: <label>/<label>_zoom/index.html
  # (tile pyramid; also --zoom html,mbtiles,tiff). See roman-zoom.
  roman-mosaic --from-tiles <out-dir>/<label> --zoom

  # Colour: three filters on one grid, SCI-only compressed tiles, then one
  # RGB zoom pyramid (no resampling)
  roman-mosaic --program 1054 --execution-plan 3 --group-by filter --write-grid grid.json
  roman-mosaic --program 1054 --execution-plan 3 --group-by filter \
      --grid-from grid.json --tiles sci --compress --zoom
  roman-zoom --rgb <F062 dir> <F184 dir> <F213 dir>
""")
    add_list_data_args(p)
    p.add_argument('--exposures', default=None,
                   help="Filename exposure numbers to keep ('1', '1-4', "
                        "'1,3'); default all.")
    p.add_argument('--scas', default=None,
                   help="Use only these input SCAs (e.g. '1-6'); default all. "
                        "Handy for a quick test.")
    p.add_argument('--group-by', default='dither', metavar='FIELDS',
                   help="Comma-separated fields, as roman-fits: program, "
                        "execution_plan, pass, segment, observation, visit, "
                        "visit_id, exposure, filter, detector, dither. "
                        "Default 'dither' (program + filter, boresights "
                        "within --dither-radius). 'none' = one mosaic of "
                        "everything selected.")
    p.add_argument('--dither-radius', type=float, default=600.0,
                   metavar='ARCSEC',
                   help="--group-by dither: largest boresight offset from a "
                        "group's first exposure (default 600\").")
    p.add_argument('--dither-max-roll', type=float, default=1.0, metavar='DEG',
                   help="--group-by dither: largest PA_V3 difference (default "
                        "1°; negative = no limit).")
    p.add_argument('--groups', default=None,
                   help="Make only these groups, by the number --list shows "
                        "('1', '2-3').")
    p.add_argument('--allow-mixed-filter', action='store_true',
                   help='Allow a group that spans several filters.')
    p.add_argument('--pixel-scale', type=float, default=DEFAULT_PIXEL_SCALE,
                   metavar='ARCSEC',
                   help='Output pixel scale (default 0.11, native). Coarser '
                        'scales point-sample the inputs (bilinear), fine for '
                        'a look, not for photometry.')
    p.add_argument('--kernel', choices=['interp', 'drizzle'],
                   default='interp',
                   help="How inputs land on the grid. 'interp' (default): "
                        "bilinear resampling. 'drizzle': square-kernel "
                        "drizzle (the C code romancal uses), for a grid finer "
                        "than the native 0.11\" (e.g. --pixel-scale 0.055) "
                        "from sub-pixel dithers. Registration, sky offsets "
                        "and patterns are the same either way.")
    p.add_argument('--pixfrac', type=float, default=DRIZZLE_PIXFRAC,
                   metavar='F',
                   help='--kernel drizzle: input pixel shrink factor '
                        f'(default {DRIZZLE_PIXFRAC:g}). Smaller = sharper '
                        'but noisier and needs more dithers to fill.')
    p.add_argument('--north-up', action='store_true',
                   help='North-up, east-left grid. Default: aligned with the '
                        "first exposure's detectors (smaller grid, half the "
                        'resampling memory); the PNG has a compass either way.')
    p.add_argument('--near', nargs=2, type=float, metavar=('RA', 'DEC'),
                   default=None,
                   help='Crop the grid to a box around this position (deg); '
                        'only input SCAs that reach it are streamed.')
    p.add_argument('--radius', type=float, default=0.0, metavar='ARCMIN',
                   help='--near: half-width of the box (default: half an SCA).')
    p.add_argument('--box', nargs=2, type=float, default=None,
                   metavar=('WIDTH', 'HEIGHT'),
                   help='--near: crop to a WIDTH x HEIGHT arcmin rectangle '
                        'centred there, along the grid x/y axes (with '
                        '--grid-from: that grid\'s axes). Replaces --radius.')
    p.add_argument('--weight', choices=['ivar', 'uniform'], default='ivar',
                   help="'ivar' (default): one weight per input SCA, 1 / "
                        "median err²; 'uniform': plain mean.")
    p.add_argument('--sky', choices=['match', 'keep', 'overlap',
                                     'overlap-gain'], default='match',
                   help="'match' (default): subtract each input SCA's "
                        "sigma-clipped median, add back the median over all "
                        "inputs (no SCA-shaped steps on sparse fields; on "
                        "nebulae it removes real emission). 'keep': as "
                        "calibrated. 'overlap': one offset per input SCA "
                        "from its differences with the inputs it overlaps "
                        "(structured backgrounds; mean level kept; "
                        f"{OVERLAPS_CSV}). 'overlap-gain': an offset and a "
                        "gain. Both keep every input on the scratch disk "
                        f"({_OVERLAP_BYTES_PER_PX} bytes/px) and need one "
                        "job (no --split).")
    p.add_argument('--saturated-as-jump', action='store_true',
                   help="Give SATURATED (DQ 2) pixels the JUMP_DET tie-break "
                        "weight instead of full weight: cosmic rays romancal "
                        "flagged SATURATED lose to any other exposure (what "
                        "--clean did as a side effect), star cores saturated "
                        "everywhere keep a value. No extra streaming.")
    p.add_argument('--dumo', action='store_true',
                   help="Use data + dumo (uniform-weight ramp fit) for every "
                        "input instead of data; dumo = 0 on SATURATED pixels, "
                        "JUMP_DET pixels keep data when dumo disagrees "
                        "(roman_dumo.uniform_delta jumps='clip'). An SCA "
                        "without a dumo array stays data.")
    p.add_argument('--outlier-reject', action='store_true',
                   help="Last step: compare every input with the mosaic of "
                        "all the others (leave-one-out) and take out pixels "
                        "off by > SNR·σ + SCALE·|gradient| (cosmic rays, "
                        "satellite trails, saturated hits); 2 high-only "
                        "passes, then a two-sided one. Writes "
                        "<label>_outliers_bin8.fits, n_outlier_px per input. "
                        "Keeps every input on scratch (12 bytes/px), one job "
                        "(no --split, no --clean).")
    p.add_argument('--outlier-snr', nargs=2, type=float, default=OUTLIER_SNR,
                   metavar=('CORE', 'NEAR'),
                   help='--outlier-reject thresholds in σ for a pixel and its '
                        '3x3 neighbours (default %(default)s).')
    p.add_argument('--outlier-scale', nargs=2, type=float,
                   default=OUTLIER_SCALE, metavar=('CORE', 'NEAR'),
                   help='--outlier-reject slack in units of the mosaic '
                        '|gradient| (default %(default)s).')
    p.add_argument('--outlier-workers', type=int, default=8,
                   help='Threads for --outlier-reject (default 8).')
    p.add_argument('--sky-anchor', choices=['plane', 'quad'], default=None,
                   help="--sky overlap[-gain]: take the mosaic-scale trend "
                        "(a plane, or a quadratic, over the input centres) "
                        "from the inputs' clipped sky medians instead of "
                        "the chain of overlaps, which can add small biases "
                        "per pair into a mosaic-wide ramp. Steps between "
                        "neighbours and anything finer still come from the "
                        "overlaps. Default off.")
    p.add_argument('--sky-gain-per', choices=['input', 'sca'],
                   default='input',
                   help="--sky overlap-gain: one gain per input SCA "
                        "('input', default) or one per detector shared by "
                        "all its exposures ('sca').")
    p.add_argument('--sky-gain-prior', type=float, default=None,
                   metavar='SIGMA',
                   help='--sky overlap-gain: prior σ on gain − 1 (e.g. 0.01): '
                        'gains are pulled to 1 unless the overlaps need '
                        'them. Default: none.')
    p.add_argument('--sky-solve-only', action='store_true',
                   help='Two-pass sky, pass 1: with --sky overlap[-gain], '
                        'measure and solve the per-input offsets from 8x8 '
                        'block values only (no saved inputs, so almost no '
                        'scratch), write mosaic_inputs.csv (sky_offset, '
                        'sky_gain) + mosaic_overlaps.csv, and stop: no mosaic. '
                        'Use the same grid and input options as pass 2.')
    p.add_argument('--sky-offsets', default=None, metavar='CSV|DIR',
                   help='Two-pass sky, pass 2: with --sky keep, subtract each '
                        'input\'s offset (and apply its gain) from a '
                        '--sky-solve-only mosaic_inputs.csv (or its output '
                        'folder) before resampling. Same result as --sky '
                        'overlap in one job, without its scratch; works with '
                        '--split-stage.')
    p.add_argument('--feather', type=int, default=0, metavar='PX',
                   help='Taper each input SCA\'s weight from 0 at its '
                        '(trimmed) edge to full at PX px in (default 0 = '
                        'off; ~100 blends residual steps). Values are '
                        'unbiased; edges get noisier where only one SCA '
                        'covers.')
    p.add_argument('--edge-trim', type=int, default=7, metavar='PX',
                   help='Drop the outer PX rows and columns of every input '
                        'SCA (default 7): DQ misses a bright, noisy band '
                        'along some SCA edges that stitches in as lines. '
                        '0 = keep them.')
    from roman_clean import add_clean_args
    add_clean_args(p, default=True)
    p.add_argument('--destripe', action='store_true',
                   help="Subtract each input SCA's row stripes (offsets "
                        "common to a whole detector row) before resampling. "
                        "Measured per row from the clipped sky of the 32 "
                        "readout channels, high-passed along y; rows where "
                        "the channels disagree (crowded fields) are left "
                        "mostly alone. Off by default.")
    p.add_argument('--destripe-window', type=int, default=None, metavar='ROWS',
                   help='--destripe: running-median length along y (rows, '
                        'default 513). Slower structure is kept as sky.')
    p.add_argument('--selfcal', action='store_true',
                   help='Measure the fixed detector pattern of every SCA from '
                        "the group's own inputs (sky-subtracted, averaged per "
                        'pointing, median over pointings with sources masked) '
                        'and subtract it from every input before resampling. '
                        'For repeats at the same pointings: stacking averages '
                        'such a pattern only over distinct pointings. Streams '
                        'every input twice; needs one job (no --split). '
                        f'Per-SCA numbers in {SELFCAL_CSV}.')
    p.add_argument('--selfcal-save', default=None, metavar='DIR',
                   help='--selfcal: also write the patterns to '
                        'DIR/pattern_scaNN.fits (one group).')
    p.add_argument('--selfcal-from', default=None, metavar='DIR',
                   help='Subtract a saved pattern (--selfcal-save) instead '
                        'of measuring one; works with --split-stage.')
    p.add_argument('--flat-correction', default=None, metavar='PATH',
                   help='Multiply every input SCA (data and err) by a flat '
                        'correction before resampling: an L-flat JSON from '
                        '`roman-lflat fit` (1 / S) or a `roman-lflat merge` '
                        'folder (flatcorr_scaNN.fits), or a folder of '
                        'lflat_<FILTER>.json picked per group. Default: '
                        'calib/lflat/lflat_<FILTER>.json for the group\'s '
                        'filter when it exists (1006 dumo "both" fits). A '
                        'single JSON/merge folder is for one filter: groups '
                        'of another filter are refused.')
    p.add_argument('--no-flat-correction', action='store_true',
                   help='Do not apply any L-flat (not even the calib/lflat '
                        'default).')
    p.add_argument('--zp-correction', default=None, metavar='PATH',
                   help='WFI flux-scale correction table (default: the newest '
                        'calib/wfi_zp_correction_*.ecsv). On by default: every '
                        'input SCA in MJy/sr is multiplied by its k[filter, SCA] '
                        '= 10^(-0.4 dmag), the same correction roman-phot adds '
                        'to zp_ab. Kept per SCA with an L-flat fitted on '
                        'zp-corrected magnitudes (calib/lflat); with one '
                        'fitted without it (L4 catalogs) only the filter\'s '
                        'mean k is applied. Filters not in the table (GRISM, '
                        'PRISM) and DN/s inputs are left as they are.')
    p.add_argument('--ice-correction', default=None, metavar='VERSION',
                   help='Also multiply each input SCA by P(t_ref) / P(t_exp) of '
                        'the car-190 public ice model release VERSION (e.g. v3; '
                        'flat F_nu, 32x32 cells per SCA): the zp table x L-flat '
                        'are right at --ice-ref-time, the ice changes since. '
                        'Off by default.')
    p.add_argument('--ice-ref-time', default=None, metavar='UTC',
                   help='Epoch the zp table x L-flat describe (required with '
                        '--ice-correction; calib/lflat = program 1006, see '
                        'notes/mosaic_1043_deep_ice_2026-11-28.md).')
    p.add_argument('--no-zp-correction', action='store_true',
                   help='Mosaic the L2 MJy/sr as they are (no flux-scale '
                        'correction).')
    p.add_argument('--selfcal-mask', choices=SELFCAL_MASKS, default='basic',
                   help="--selfcal source mask: 'basic' (default; 3σ over the "
                        "first median, grown 2 px) or 'strong' (basic, then a "
                        "second pass on a 9x9-smoothed residual about the "
                        "first pattern: > 3σ grown 4 px, a ±64-px box around "
                        "> 300σ smoothed cores). Use 'strong' when bright "
                        "stars or galaxy wings show in pattern_scaNN.fits.")
    p.add_argument('--selfcal-only', action='store_true',
                   help='--selfcal: measure (and with --selfcal-save write) '
                        'the patterns, then stop without a mosaic. Apply them '
                        'later with --selfcal-from.')
    p.add_argument('--selfcal-min-pointings', type=int,
                   default=SELFCAL_MIN_POINTINGS, metavar='N',
                   help='--selfcal: distinct pointings needed per SCA and per '
                        f'pixel (default {SELFCAL_MIN_POINTINGS}; fewer = no '
                        'correction there).')
    p.add_argument('--strict-registration', action='store_true',
                   help="Leave out an SCA whose own registration fit is "
                        "rejected (> --max-shift, or still > 0.5 px off). "
                        "Default: use the median correction of the other "
                        "SCAs of its exposure measured so far, and say so "
                        "in mosaic_inputs.csv.")
    p.add_argument('--no-register', action='store_true',
                   help='Trust the WCS (default: cross-correlate each input '
                        'SCA against what is already on the grid, fit an '
                        'affine correction, leave out inputs still > 0.5 px off).')
    p.add_argument('--max-shift', type=float, default=50.0, metavar='PX',
                   help='Largest registration correction accepted (default 50).')
    p.add_argument('--tile-size', type=int, default=4096, metavar='PX',
                   help='Full-resolution FITS tile size (default 4096; 0 = '
                        'no tiles, binned products only).')
    p.add_argument('--tiles', choices=('full', 'sci', 'none'), default='full',
                   help="What the full-resolution FITS tiles hold: 'full' "
                        "(default: SCI, ERR, NEXP), 'sci' (SCI only, ~40%% "
                        "of the bytes; with --compress ~2-3 bytes/px; enough "
                        "for roman-zoom, roman-color and --from-tiles) or "
                        "'none' (no tiles; --zoom still works, from the "
                        "accumulators).")
    p.add_argument('--write-grid', default=None, metavar='PATH',
                   help='Plan one grid covering every selected group (the '
                        "first group's first exposure sets the tangent point "
                        'and axes; --pixel-scale, --north-up, --near apply), '
                        'write it to PATH (JSON) and stop. Only that '
                        "exposure's WCS is read.")
    p.add_argument('--grid-from', default=None, metavar='PATH',
                   help='Use the --write-grid grid instead of planning one, '
                        'so mosaics of several filters share pixels '
                        '(roman-zoom --rgb needs that). --near still crops '
                        'it; --pixel-scale / --north-up are ignored.')
    p.add_argument('--bin', default='auto',
                   help="Block-average factor for the binned FITS and PNGs; "
                        "'auto' (default) keeps them under 8192 px.")
    p.add_argument('--no-png', action='store_true', help='Skip the PNGs.')
    p.add_argument('--compress', action='store_true',
                   help='RICE-compressed tiles (.fits.fz).')
    p.add_argument('--out-dir', default=None,
                   help="Root for the per-group folders (default: roman-phot's "
                        "output root + <program>/mosaics/).")
    p.add_argument('--scratch-dir', default=None,
                   help='Where the accumulator memmaps go (default TMPDIR).')
    p.add_argument('--max-mpix', type=float, default=1500.0,
                   help='Refuse when the inputs reach more than this many Mpx '
                        'of the grid (default 1500, 27 GB of scratch; the '
                        "scratch files are sparse, so empty parts of the "
                        "grid's bounding box cost nothing).")
    p.add_argument('--workers', type=int, default=3,
                   help='SCAs downloading at once (default 3, ~0.25 GB each).')
    p.add_argument('--list', action='store_true',
                   help='Show the groups and their members, stream nothing.')
    p.add_argument('--groups-json', default=None, metavar='PATH',
                   help='With --list: also write the groups and their '
                        'members to PATH as JSON (what roman-group-batch '
                        'plans its SLURM array from).')
    p.add_argument('--from-tiles', nargs='+', default=None, metavar='DIR',
                   help='Re-render the PNG of mosaic folder(s) already made '
                        '(<label>/ with tiles/), with the display and '
                        '--bin / --near / --clip-to-scas settings given. '
                        'Nothing is streamed; MAST selection flags are '
                        'ignored. The PNG goes next to the original, named '
                        'after the settings, unless --png / --out-dir.')
    p.add_argument('--clip-to-scas', action='store_true',
                   help="--from-tiles: blank everything outside the first "
                        "exposure's SCA outlines (mosaic_footprint.csv), "
                        "i.e. the native SCA layout with the gaps empty.")
    p.add_argument('--png', default=None, metavar='PATH',
                   help='--from-tiles with one folder: PNG path.')
    p.add_argument('--fits', nargs='?', const=True, default=None, metavar='PATH',
                   help='--from-tiles: also write a FITS of the loaded region at '
                        'the requested --bin (SCI only, same header style as the '
                        'original binned FITS). Bare --fits picks a default name '
                        'next to the mosaic folder (e.g. '
                        '<label>_binN[_near.../_scaNN/_scas].fits); PATH overrides it.')
    p.add_argument('--zoom', nargs='?', const='html', default=None,
                   metavar='FMT[,FMT]',
                   help='Also export the full-resolution mosaic as a deep-zoom '
                        'tile pyramid (roman-zoom): html (default; '
                        '<label>_zoom/index.html opens in any web browser), '
                        'mbtiles, tiff (pyramidal BigTIFF). New mosaics and '
                        '--from-tiles (with its --near / --clip-to-scas).')
    from roman_zoom import add_zoom_args
    add_zoom_args(p)
    hp = p.add_argument_group(
        'HiPS (new mosaics; on by default)',
        'Each new mosaic also gets <label>/<label>_hips/, the same HiPS '
        'folder `roman-hips <label>` makes (HEALPix tiles for Aladin and '
        'Pixel Clarity; see roman-hips). Made from the accumulators, so it '
        'works with --tiles sci/none too. --from-tiles makes none; run '
        'roman-hips on the folder instead.')
    hp.add_argument('--no-hips', action='store_true',
                    help='Skip the HiPS (saves ~1-2 min and ~3.6 GB for a '
                         '500 Mpx mosaic with fits,png).')
    hp.add_argument('--hips-format', default='fits,png', metavar='FMT[,FMT]',
                    help='HiPS tile formats, as roman-hips --format: fits '
                         '(float32, mosaic units), png or jpg (8-bit preview '
                         'with the PNG display flags). Default fits,png.')
    hp.add_argument('--hips-order', type=int, default=None, metavar='K',
                    help='Deepest HiPS order (default: as roman-hips, pixels '
                         'no larger than the mosaic\'s; 0.11"/px → 12).')
    add_display_args(p, 'PNG display (new mosaics, --from-tiles, --zoom, '
                        'HiPS previews)')
    split = p.add_argument_group(
        'Split one mosaic over several jobs (roman-group-batch --split; '
        'slurm/submit_groups.sh --split N)',
        "Give every stage the same arguments, with --groups picking one "
        "group. 'ref' plans the grid and puts the first exposure on it; "
        "parts 1, 2, ... each put SPLIT_CHUNK of the other exposures on it "
        "(registered against the first) and can run side by side; 'merge' "
        "adds the parts and writes the usual products.")
    split.add_argument('--split-stage', default=None, metavar='STAGE',
                       help="'ref', a part number (1, 2, ...) or 'merge'.")
    split.add_argument('--split-chunk', type=int, default=None, metavar='N',
                       help='Exposures per part (same value for every stage).')
    split.add_argument('--split-dir', default=None, metavar='DIR',
                       help="Where the stages hand over their sums, in a "
                            "<label> sub-folder (default <out-dir>/<label>/"
                            "_split; every node must see it). The merge "
                            "removes it.")
    p.add_argument('--max-rows', type=int, default=50,
                   help='Rows in the --list summary (default 50).')
    args = p.parse_args()
    global _BORROW_ON_FAIL
    _BORROW_ON_FAIL = not args.strict_registration

    bin_arg = str(args.bin).strip().lower()
    if bin_arg != 'auto' and not (bin_arg.isdigit() and int(bin_arg) >= 1):
        p.error(f"--bin must be 'auto' or a positive integer, got {args.bin!r}")
    display = display_from_args(args)
    zoom = None
    if args.zoom:
        from roman_zoom import parse_formats, stage_kwargs
        try:
            zoom = dict(formats=parse_formats(args.zoom),
                        tile_format=args.tile_format, quality=args.quality,
                        workers=args.zoom_workers, display=display,
                        overlay_px=args.aladin_overlay,
                        tool='roman-mosaic', **stage_kwargs(args))
        except ValueError as e:
            p.error(f'--zoom: {e}')
    hips = None
    if not args.no_hips:
        from roman_hips import parse_formats as hips_formats
        try:
            hips = dict(formats=hips_formats(args.hips_format),
                        order=args.hips_order, display=display)
        except ValueError as e:
            p.error(f'--hips-format: {e}')
    if args.from_tiles:
        # --clean (default on) works on L2 files as they stream: nothing to do on tiles
        args.clean = False
    if args.from_tiles:
        if args.png and len(args.from_tiles) > 1:
            p.error('--png takes one --from-tiles folder')
        if isinstance(args.fits, str) and len(args.from_tiles) > 1:
            p.error('--fits PATH takes one --from-tiles folder (use bare --fits for many)')
        for d in args.from_tiles:
            try:
                render_tiles(d, bin_=bin_arg, near=args.near,
                             radius_arcmin=args.radius,
                             clip_to_scas=args.clip_to_scas, display=display,
                             png=args.png, out_dir=args.out_dir,
                             fits_out=args.fits)
                if zoom:
                    from roman_zoom import export
                    export(d, near=args.near, radius_arcmin=args.radius,
                           clip_to_scas=args.clip_to_scas,
                           out_dir=args.out_dir, **zoom)
            except (ValueError, FileNotFoundError, RuntimeError) as e:
                _log(f"{d}: {e}")
        return
    if args.clip_to_scas or args.png or args.fits:
        p.error('--clip-to-scas, --png and --fits apply with --from-tiles')
    if args.groups_json and not args.list:
        p.error('--groups-json goes with --list')
    if args.box is not None:
        if args.near is None:
            p.error('--box needs --near RA DEC (the box centre)')
        if args.from_tiles:
            p.error('--box is for building a mosaic, not --from-tiles')
        if min(args.box) <= 0:
            p.error('--box WIDTH HEIGHT must be > 0 arcmin')
    near_r = ((args.box[0] / 2.0, args.box[1] / 2.0) if args.box is not None
              else args.radius)
    if args.write_grid and args.grid_from:
        p.error('--write-grid and --grid-from: one or the other')
    if args.write_grid and (args.list or args.split_stage):
        p.error('--write-grid runs on its own (no --list / --split-stage)')
    if args.selfcal and args.selfcal_from:
        p.error('--selfcal and --selfcal-from: one or the other')
    if args.selfcal_save and not args.selfcal:
        p.error('--selfcal-save goes with --selfcal')
    if args.selfcal_only and not (args.selfcal and args.selfcal_save):
        p.error('--selfcal-only needs --selfcal --selfcal-save DIR')
    if args.selfcal and args.split_stage and not args.list:
        p.error('--selfcal needs every input in one job; use --selfcal '
                '--selfcal-save DIR first, then --selfcal-from DIR')
    if args.selfcal_from and not os.path.isdir(args.selfcal_from):
        p.error(f'--selfcal-from {args.selfcal_from}: no such folder')
    if args.flat_correction and args.no_flat_correction:
        p.error('--flat-correction and --no-flat-correction: one or the other')
    if args.flat_correction and not os.path.exists(args.flat_correction):
        p.error(f'--flat-correction {args.flat_correction}: no such file or folder')
    from roman_lflat import FlatCorrection
    _flat_cache = {}

    def flat_for(filt):
        """FlatCorrection for one group's filter (None = no flat); the
        L-flat is looked up per filter (find_flat_correction)."""
        if args.no_flat_correction:
            return None
        path = find_flat_correction(args.flat_correction, filt)
        if path is None:
            return None
        if path not in _flat_cache:
            try:
                _flat_cache[path] = FlatCorrection(path)
            except (OSError, ValueError, KeyError) as e:
                p.error(f'flat correction {path}: {e} '
                        f'(--no-flat-correction runs without it)')
        return _flat_cache[path]
    flat = None
    from roman_clean import cleaner_from_args
    clean = cleaner_from_args(args, p.error)
    if clean is not None:
        _log(f'--clean: {clean.describe()}')
    try:
        zp_sca = zp_correction_from_args(args.zp_correction,
                                         args.no_zp_correction)
        zp_level = zp_correction_from_args(args.zp_correction,
                                           args.no_zp_correction, flat=True)
    except (OSError, ValueError) as e:
        p.error(f'--zp-correction: {e} (--no-zp-correction runs without it)')
    if args.ice_correction:
        if zp_sca is None:
            p.error('--ice-correction needs the zp correction (drop --no-zp-correction)')
        if not args.ice_ref_time:
            p.error('--ice-correction needs --ice-ref-time (epoch of the zp table x L-flat)')
        ice = IceCorrection(args.ice_correction, args.ice_ref_time)
        _log(f'ice correction: {ice.describe()}')
        zp_sca.ice = zp_level.ice = ice
    zp = zp_sca
    if zp is not None and not args.list:
        _log(f'flux-scale correction: {zp.describe()} (filter level only '
             f'with an L-flat fitted without it)')
    if args.grid_from and not os.path.exists(args.grid_from):
        p.error(f'--grid-from {args.grid_from}: no such file')
    if args.split_stage is not None and not args.list:
        st = args.split_stage.strip().lower()
        if not (st in ('ref', 'merge') or (st.isdigit() and int(st) >= 1)):
            p.error(f"--split-stage: 'ref', 'merge' or a part number >= 1, "
                    f"got {args.split_stage!r}")
        if not args.split_chunk or args.split_chunk < 1:
            p.error('--split-stage needs --split-chunk N (N >= 1)')
        if args.sky.startswith('overlap'):
            p.error(f'--sky {args.sky} needs every input in one job '
                    f'(no --split-stage)')
        args.split_stage = st
    elif not args.list and (args.split_chunk or args.split_dir):
        p.error('--split-chunk / --split-dir go with --split-stage')
    if args.sky_solve_only and not args.sky.startswith('overlap'):
        p.error('--sky-solve-only needs --sky overlap or overlap-gain')
    if args.sky_solve_only and args.split_stage:
        p.error('--sky-solve-only needs every input in one job (no --split-stage)')
    if args.sky_offsets and args.sky != 'keep':
        p.error('--sky-offsets goes with --sky keep')
    sky_offsets = load_sky_offsets(args.sky_offsets) if args.sky_offsets else None
    args.sca_only = True
    res = list_data_from_args(args)
    if res.n_exposures == 0:
        print_summary(res, max_rows=args.max_rows)
        print("\nNo exposures match — nothing to mosaic.")
        if args.groups_json and args.list:
            write_groups_json(args.groups_json, 'roman-mosaic', [],
                              group_by=args.group_by)
        return
    try:
        indices = _resolve_exposure_keys(res, args.exposures)
    except ValueError as e:
        p.error(str(e))
    exps = [res.select(i) for i in indices]
    gb = None if args.group_by.strip().lower() in ('', 'none') else [
        s.strip() for s in args.group_by.split(',') if s.strip()]
    try:
        groups = _select_groups(
            _group_exposures(exps, gb, **_dither_kwargs(args)), args.groups)
    except ValueError as e:
        p.error(str(e))
    scas = parse_int_spec(args.scas) if args.scas else None

    if args.list:
        print_summary(res, max_rows=args.max_rows)
        print(f"\nroman-mosaic: {len(exps)} exposure(s) → {len(groups)} "
              f"mosaic(s)" + (f" by {','.join(gb)}" if gb else ''))
        for k, label, members in groups:
            n_files = sum(len([s for s in m.scas if scas is None or s in scas])
                          for m in members)
            print(f"  {k}. {label}: {len(members)} exposure(s), "
                  f"{_n_pointings(members)} pointing(s), {n_files} SCA files")
            for m in members:
                off = pointing_offset(m, members[0])
                where = ('pointing unknown' if off is None else
                         f'dx={off[0]:+8.1f}" dy={off[1]:+8.1f}" '
                         f'dPA={off[3]:+.3f}°')
                print(f"     - {m.visit_id} exp {m.exposure:04d} "
                      f"{m.optical_element or '?'}  {where}")
        if args.groups_json:
            write_groups_json(args.groups_json, 'roman-mosaic', groups,
                              group_by=gb, scas=scas,
                              names={k: f'{label}_n{len(m):02d}'
                                     for k, label, m in groups})
        return

    if args.write_grid:
        ref = groups[0][2][0]
        everyone = [m for _k, _l, ms in groups for m in ms]
        foot = reference_footprint(ref, res.missions, scas=scas,
                                   workers=max(args.workers, 6))
        grid, predicted = plan_grid(foot, everyone, ref,
                                    pixel_scale=args.pixel_scale,
                                    north_up=args.north_up, near=args.near,
                                    near_radius_arcmin=near_r)
        write_grid(args.write_grid, grid, pixel_scale=args.pixel_scale,
                   north_up=bool(args.north_up),
                   reference=f'{ref.visit_id}_{ref.exposure:04d}',
                   groups=[f'{l}_n{len(ms):02d}' for _k, l, ms in groups])
        _log(f"grid: {grid.nx}x{grid.ny} px ({grid.npix / 1e6:.0f} Mpx) → "
             f"{args.write_grid}")
        for _k, label, ms in groups:
            keys = {(m.visit_id, m.exposure) for m in ms}
            cov = covered_px(grid, predicted, keys) / 1e6
            _log(f"  {label}_n{len(ms):02d}: inputs reach {cov:.0f} Mpx "
                 f"({cov * _BYTES_PER_PX / 1e3:.0f} GB of scratch at most)")
        return

    from roman_destripe import destripe_kwargs
    if args.selfcal_save and len(groups) != 1:
        p.error(f'--selfcal-save takes one group; {len(groups)} selected '
                f'(pick one with --groups)')
    if args.split_stage and len(groups) != 1:
        p.error(f'--split-stage makes one group; {len(groups)} selected '
                f'(pick one with --groups)')
    summaries, failed = [], []
    for _k, label, members in groups:
        _check_group_homogeneity(members, label,
                                 allow_mixed_filter=args.allow_mixed_filter,
                                 reproject=True)
        name = f'{label}_n{len(members):02d}'
        if args.out_dir:
            out_dir = os.path.join(args.out_dir, name)
        else:
            first = members[0]
            program = (f'{first.program:05d}' if first.program is not None
                       else first.visit_id[:5])
            out_dir = os.path.join(_phot_output_root(quiet=True), program,
                                   'mosaics', name)
        filt = str(members[0].optical_element).upper()
        flat = flat_for(filt)
        zp = zp_sca if flat is None or flat_has_zp(flat) else zp_level
        if flat is not None and zp is not None and flat_has_zp(flat):
            tabs = flat.meta['mag_zp_correction'].get('tables') or []
            if tabs and zp.name not in tabs:
                _log(f"{name}: WARNING the L-flat was fitted with zp table "
                     f"{tabs}, the mosaic uses {zp.name}")
        _log(f"{name}: flat correction: "
             f"{flat.describe() if flat is not None else 'none'}; zp "
             f"{zp.mode if zp is not None else 'off'}")
        if flat is not None and flat.filter and any(
                str(m.optical_element).upper() != str(flat.filter).upper()
                for m in members):
            _log(f"{name}: --flat-correction is for {flat.filter}; group is "
                 f"{sorted({str(m.optical_element) for m in members})}; skipped")
            failed.append(name)
            continue
        run = make_mosaic
        if args.saturated_as_jump:
            import roman_fits
            roman_fits.SATURATED_AS_JUMP = True
        if args.dumo:
            import roman_stack
            roman_stack.DEFAULT_DUMO = dict(jumps='clip')
        if args.split_stage and args.outlier_reject:
            raise SystemExit("--outlier-reject needs one job (no --split-stage)")
        if args.split_stage:
            run = functools.partial(run_split_stage, args.split_stage,
                                    chunk=args.split_chunk,
                                    split_dir=args.split_dir)
        try:
            summaries.append(run(
                members, res.missions, out_dir, name, scas=scas,
                pixel_scale=args.pixel_scale, north_up=args.north_up,
                near=args.near, near_radius_arcmin=near_r,
                weight=args.weight, register=not args.no_register,
                max_shift_reg=args.max_shift, sky=args.sky,
                tile=args.tile_size, bin_=args.bin, png=not args.no_png,
                compress=args.compress, workers=args.workers,
                max_mpix=args.max_mpix, scratch_dir=args.scratch_dir,
                display=display,
                destripe=destripe_kwargs(args.destripe, args.destripe_window),
                edge_trim=args.edge_trim, feather=args.feather,
                grid_from=args.grid_from,
                tiles_mode='none' if not args.tile_size else args.tiles,
                zoom=zoom, selfcal=args.selfcal,
                selfcal_from=args.selfcal_from,
                selfcal_save=(os.path.join(args.selfcal_save, name)
                              if args.selfcal_save and len(groups) > 1
                              else args.selfcal_save),
                selfcal_min_pointings=args.selfcal_min_pointings,
                selfcal_mask=args.selfcal_mask,
                selfcal_only=args.selfcal_only,
                sky_solve_only=args.sky_solve_only,
                sky_offsets=sky_offsets,
                drizzle=(dict(pixfrac=args.pixfrac)
                         if args.kernel == 'drizzle' else None),
                outlier=(dict(snr=tuple(args.outlier_snr),
                              scale=tuple(args.outlier_scale),
                              workers=args.outlier_workers)
                         if args.outlier_reject else None),
                hips=hips, flat=flat, clean=clean, zp=zp, overlap_opts=dict(
                    anchor=args.sky_anchor, gain_per=args.sky_gain_per,
                    gain_prior=args.sky_gain_prior)))
        except (ValueError, RuntimeError) as e:
            _log(f"{name}: {e}")
            failed.append(name)
    for s in summaries:
        if 'coverage' not in s:
            print(f"{s['label']}: split stage {s['stage']}, "
                  f"{s['n_inputs']} input SCAs, {s['minutes']:.1f} min")
            continue
        cov = s['coverage']
        print(f"{s['label']}: {s['grid'][0]}x{s['grid'][1]} px, "
              f"{s['n_inputs']} input SCAs ({s['n_left_out']} left out), "
              f"covered {cov.get('covered_px', 0) / 1e6:.0f} Mpx, "
              f"≥2 exposures on {100 * cov.get('frac_ge2', 0):.1f}%, "
              f"{s['minutes']:.1f} min")
    if failed:
        # Non-zero exit, so a batch job or script sees the failure.
        _log(f"{len(failed)} of {len(groups)} mosaic(s) failed: "
             f"{', '.join(failed)}")
        sys.exit(1)


main = _cli

if __name__ == '__main__':
    _cli()
