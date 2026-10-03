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
        mosaic_sky_pairs.csv        --sky match: overlapping input pairs,
                                    sky difference before / after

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
3' dithers; ``--sky match`` adds ~18 MB per input SCA). Tiles and binned products are then written from the memmaps
one tile or one strip at a time.

Per input SCA
-------------
The same steps as `roman_stack` (and its functions): DQ bad-pixel bits
dropped, JUMP_DET as a tie-break, gwcs-exact pixel maps, normalized bilinear
resampling, one scalar inverse-variance weight. In addition:

* data and err are converted to MJy/sr with each SCA's PHOTMJSR, because
  detectors with different gains now land on the same pixel;
* ``--sky match`` (default) subtracts each input SCA's sigma-clipped median,
  then equalizes the inputs where they overlap: the median of two inputs'
  difference over their common sky (32-px block medians, so the sources
  cancel) is their sky offset, and a least-squares fit over all
  overlapping pairs gives one offset per input SCA (`_SkyMatch`). The
  median over all inputs is added back. This way neither detector-to-
  detector nor exposure-to-exposure offsets, nor a median pulled up by a
  bright star's halo, draw SCA outlines into the mosaic. Overlaps only
  constrain differences: a gradient that every detector shares turns into
  a seamless tilt of the whole mosaic that dithers can't tell from a sky
  gradient, so a smooth surface (``--sky-poly``, degree 2) fitted to the
  matched mosaic is taken out at the end; it has no edges, so the SCAs stay
  matched. ``--sky median`` stops after the per-SCA medians, ``--sky keep``
  leaves the data as is.
* registration: each input SCA is cross-correlated (1024-px tiles, affine
  fit) against what is already on the grid, which starts as the first
  exposure and grows as registered inputs fill new sky. An SCA landing on
  empty sky borrows its exposure's median correction from the SCAs already
  measured, or stays on its WCS.
"""

from __future__ import annotations

import csv
import math
import os
import shutil
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from typing import Optional

import numpy as np
from astropy.io import fits

from roman_mast import _log, close_streams
from roman_stack import (
    FIELD_RADIUS_ARCSEC, SCA_SIZE, _COARSE_STEP, _Shift, _accumulate,
    _axis_samples, _iter_inputs, _register_pair, _resample, _row, _value,
    pointing_offset,
)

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


def plan_grid(foot: dict, members, ref, *, pixel_scale=DEFAULT_PIXEL_SCALE,
              north_up=False, margin_px=64, near=None,
              near_radius_arcmin=0.0):
    """TAN grid covering the reference footprint `foot` shifted to every
    member's MAST pointing. Returns (MosaicGrid, predicted) where
    predicted[(visit_id, exposure)][sca] = (x0, x1, y0, y1), the expected
    bounding box of that input SCA on the grid (before roll margin).

    The tangent point is the centre of the reference footprint. Unless
    `north_up`, the pixel axes follow the detector axes of the reference SCA
    nearest that centre (same parity). `near` = (ra, dec) crops the grid to
    a box of half-width `near_radius_arcmin` (0: one SCA width) around it.
    """
    from astropy.wcs import WCS

    if not foot:
        raise RuntimeError("no reference SCA could be opened for its WCS")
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
    cd_inv = np.linalg.inv(cd)

    ref_px = {sca: np.array(w.wcs_world2pix(f['ra'], f['dec'], 0))
              for sca, f in foot.items()}
    predicted, boxes = {}, []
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
            boxes.append(boxes_e[sca])
        predicted[(e.visit_id, e.exposure)] = boxes_e
    b = np.array(boxes)
    x_lo, x_hi = math.floor(b[:, 0].min()), math.ceil(b[:, 1].max())
    y_lo, y_hi = math.floor(b[:, 2].min()), math.ceil(b[:, 3].max())

    if near is not None:
        half = ((near_radius_arcmin * 60.0) if near_radius_arcmin > 0
                else SCA_SIZE * pixel_scale / 2.0) / pixel_scale
        cx, cy = w.wcs_world2pix(np.array([near[0]]), np.array([near[1]]), 0)
        x_lo = max(x_lo, math.floor(cx[0] - half))
        x_hi = min(x_hi, math.ceil(cx[0] + half))
        y_lo = max(y_lo, math.floor(cy[0] - half))
        y_hi = min(y_hi, math.ceil(cy[0] + half))
        if x_hi <= x_lo or y_hi <= y_lo:
            raise ValueError(f"--near {near[0]} {near[1]} is outside the "
                             f"group's footprint")

    # Re-anchor so the grid starts at pixel (0, 0).
    w.wcs.crpix = [1.0 - x_lo, 1.0 - y_lo]
    for boxes_e in predicted.values():
        for sca, (a, b_, c, d) in boxes_e.items():
            boxes_e[sca] = (a - x_lo, b_ - x_lo, c - y_lo, d - y_lo)
    return MosaicGrid(w, x_hi - x_lo + 1, y_hi - y_lo + 1), predicted


# ---------------------------------------------------------------------------
# Accumulators and the per-input window roman_stack's resampler works on
# ---------------------------------------------------------------------------

class _Accumulators:
    """Disk-backed Σ W·A, Σ W·B, Σ W²·B·C, NEXP and the registration
    reference for the whole grid."""

    def __init__(self, grid: MosaicGrid, scratch: str):
        shape = (grid.ny, grid.nx)

        def mm(name, dtype):
            return np.lib.format.open_memmap(
                os.path.join(scratch, f'{name}.npy'), mode='w+',
                dtype=dtype, shape=shape)

        self.grid = grid
        self.scratch = scratch
        self.sum_wd = mm('sum_wd', np.float32)
        self.sum_w = mm('sum_w', np.float32)
        self.sum_w2v = mm('sum_w2v', np.float32)
        self.nexp = mm('nexp', np.int16)
        self.ref = mm('ref', np.float32)
        # Fill in strips: one full-grid NaN temporary would be as big as
        # the memmap.
        for y0 in range(0, grid.ny, 1024):
            self.ref[y0:y0 + 1024] = np.nan
        self.cx = _axis_samples(0, grid.nx)
        self.cy = _axis_samples(0, grid.ny)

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

def _photcal(inp) -> Optional[float]:
    try:
        v = float(inp.header['PHOTMJSR'])
    except (KeyError, TypeError, ValueError):
        return None
    return v if np.isfinite(v) and v > 0 else None


def _sky_level(inp) -> float:
    """Sigma-clipped median of the input's clean pixels (its own units)."""
    from astropy.stats import sigma_clipped_stats
    good = (inp.mask > 0) & (inp.jump == 0)
    vals = inp.data[good][::13]
    if vals.size < 100:
        return 0.0
    _, med, _ = sigma_clipped_stats(vals, sigma=3.0, maxiters=5)
    return float(med)


def _prepare(inp, mjy: bool, sky: str):
    """In place: MJy/sr units and per-SCA sky subtraction. Returns
    (photcal or None, sky level subtracted, in output units)."""
    cal = _photcal(inp) if mjy else None
    if mjy and cal is None:
        raise ValueError("no PHOTMJSR")
    if cal is not None:
        inp.data *= np.float32(cal)
        inp.var *= np.float32(cal * cal)
        inp.weight /= cal * cal
    level = 0.0
    if sky in ('match', 'median'):
        level = _sky_level(inp)
        inp.data -= np.float32(level) * inp.mask
    return cal, level


def _fill_ref(acc: _Accumulators, res):
    """Sky not yet on the registration reference takes this input's values."""
    ys, xs = res[0], res[1]
    cur = np.asarray(acc.ref[ys, xs])
    acc.ref[ys, xs] = np.where(np.isfinite(cur), cur, _value(res))


# ---------------------------------------------------------------------------
# Sky matching: one offset per input SCA from where the inputs overlap
# ---------------------------------------------------------------------------

def _pack_b(B) -> np.ndarray:
    """uint8 code of a resampled weight map B (mask weight × jump factor):
    bits 0-6 = mask weight in 1/127 steps, bit 7 = jump-flagged (B already
    carries STACK_JUMP_WEIGHT there)."""
    from roman_fits import STACK_JUMP_WEIGHT
    jump = (B > 0) & (B <= 1.5 * STACK_JUMP_WEIGHT)
    m = np.where(jump, B / STACK_JUMP_WEIGHT, B)
    q = np.rint(np.clip(m, 0.0, 1.0) * 127.0).astype(np.uint8)
    q[jump & (q == 0)] = 1
    return q | (jump.astype(np.uint8) << 7)


def _unpack_b(q) -> np.ndarray:
    from roman_fits import STACK_JUMP_WEIGHT
    b = (q & 127).astype(np.float32) / np.float32(127.0)
    return np.where(q & 128, b * np.float32(STACK_JUMP_WEIGHT), b)


class _SkyMatch:
    """Overlap sky matching across all input SCAs of a group.

    The per-SCA median that `_prepare` subtracts is biased by whatever is on
    that SCA (star halos, crowding, a galaxy), so neighbouring inputs end up
    at different levels and their outlines show in the mosaic. Two inputs
    that overlap see the same sky there, so the difference of their
    resampled values is the sky offset between them, with the sources
    cancelling. This collects, per input, medians of its resampled values in
    `block`-px blocks of the grid, finds every pair's median block
    difference, and solves (least squares, outlier pairs clipped) for one
    additive offset per input, zero mean within each set of connected
    inputs; an input that overlaps nothing keeps its median level. The
    offsets are taken out of Σ W·A after the fact, which needs each input's
    resampled weight map: those are kept in scratch as uint8 (1 byte per
    input pixel).
    """

    def __init__(self, scratch: str, block: int = 32, min_blocks: int = 16):
        self.dir = os.path.join(scratch, 'skymatch')
        os.makedirs(self.dir, exist_ok=True)
        self.block, self.min_blocks = int(block), int(min_blocks)
        self.inputs = []        # dict(key, ys, xs, weight, by0, bx0, med, path)

    def add(self, key, res, weight: float):
        ys, xs, _, B, _ = res
        k = self.block
        val = _value(res)
        by0, bx0 = -(-ys.start // k), -(-xs.start // k)
        by1, bx1 = ys.stop // k, xs.stop // k
        med = np.full((max(by1 - by0, 0), max(bx1 - bx0, 0)), np.nan, np.float32)
        if med.size:
            sub = val[by0 * k - ys.start:by1 * k - ys.start,
                      bx0 * k - xs.start:bx1 * k - xs.start]
            cells = (sub.reshape(by1 - by0, k, bx1 - bx0, k)
                     .transpose(0, 2, 1, 3).reshape(by1 - by0, bx1 - bx0, k * k))
            enough = np.isfinite(cells).sum(axis=2) >= k * k // 2
            if enough.any():
                med[enough] = np.nanmedian(cells[enough], axis=1)
            del sub, cells
        path = os.path.join(self.dir, f'b{len(self.inputs):04d}.npy')
        np.save(path, _pack_b(B))
        self.inputs.append(dict(key=key, ys=ys, xs=xs, weight=float(weight),
                                by0=by0, bx0=bx0, med=med, path=path))

    def pairs(self):
        """[(i, j, median(med_i − med_j), n common blocks, robust rms)]."""
        out = []
        n = len(self.inputs)
        for i in range(n):
            a = self.inputs[i]
            ay1, ax1 = a['by0'] + a['med'].shape[0], a['bx0'] + a['med'].shape[1]
            for j in range(i + 1, n):
                b = self.inputs[j]
                y0, x0 = max(a['by0'], b['by0']), max(a['bx0'], b['bx0'])
                y1 = min(ay1, b['by0'] + b['med'].shape[0])
                x1 = min(ax1, b['bx0'] + b['med'].shape[1])
                if y1 - y0 <= 0 or x1 - x0 <= 0:
                    continue
                da = a['med'][y0 - a['by0']:y1 - a['by0'], x0 - a['bx0']:x1 - a['bx0']]
                db = b['med'][y0 - b['by0']:y1 - b['by0'], x0 - b['bx0']:x1 - b['bx0']]
                d = (da - db)[np.isfinite(da) & np.isfinite(db)]
                if d.size < self.min_blocks:
                    continue
                m = float(np.median(d))
                rms = 1.4826 * float(np.median(np.abs(d - m)))
                out.append((i, j, m, int(d.size), rms))
        return out

    def solve(self, clip: float = 5.0, iters: int = 3):
        """Offsets c (one per input, subtract from its data) and the pair
        table (with residuals after the fit and whether each pair was used)."""
        n = len(self.inputs)
        pairs = self.pairs()
        c = np.zeros(n)
        use = np.ones(len(pairs), bool)
        for _ in range(iters + 1):
            idx = np.where(use)[0]
            if not len(idx):
                break
            A = np.zeros((len(idx), n))
            rhs = np.zeros(len(idx))
            for r, p in enumerate(idx):
                i, j, d, nb, _ = pairs[p]
                w = math.sqrt(nb)
                A[r, i], A[r, j], rhs[r] = w, -w, w * d
            # Minimum-norm solution: zero mean within each connected set of
            # inputs, nothing for inputs without a pair.
            c = np.linalg.lstsq(A, rhs, rcond=None)[0]
            resid = np.array([d - (c[i] - c[j]) for i, j, d, _, _ in pairs])
            sig = 1.4826 * np.median(np.abs(resid[use]))
            floor = np.median([p[4] for p in pairs]) / math.sqrt(
                np.median([p[3] for p in pairs]))
            new = np.abs(resid) <= clip * max(sig, floor)
            if (new == use).all():
                break
            use = new
        table = [dict(a=i, b=j, diff=d, n_blocks=nb, block_rms=rms,
                      resid=d - (c[i] - c[j]), used=bool(u))
                 for (i, j, d, nb, rms), u in zip(pairs, use)]
        return c, table

    def groups(self, table):
        """Connected sets of inputs (by used pairs), as a label per input."""
        lab = list(range(len(self.inputs)))

        def root(k):
            while lab[k] != k:
                lab[k] = lab[lab[k]]
                k = lab[k]
            return k
        for t in table:
            if t['used']:
                lab[root(t['a'])] = root(t['b'])
        return [root(k) for k in range(len(self.inputs))]

    def block_map(self, c, shape):
        """The mosaic at block resolution after offsets c: weighted mean of
        the inputs' block medians (NaN where nothing landed)."""
        s, w = np.zeros(shape), np.zeros(shape)
        for inp, ck in zip(self.inputs, c):
            med = inp['med']
            ok = np.isfinite(med)
            sl = (slice(inp['by0'], inp['by0'] + med.shape[0]),
                  slice(inp['bx0'], inp['bx0'] + med.shape[1]))
            s[sl] += np.where(ok, (med - ck) * inp['weight'], 0.0)
            w[sl] += ok * inp['weight']
        with np.errstate(invalid='ignore', divide='ignore'):
            return np.where(w > 0, s / w, np.nan)

    def surface(self, c, grid, order: int, clip: float = 3.0):
        """Coefficients of a 2-D polynomial (total degree `order`, in grid
        coordinates scaled to ±1, see `_poly_terms`) fitted to the block
        mosaic, sources and halos clipped; None if too little sky."""
        k = self.block
        bmap = self.block_map(c, (grid.ny // k + 1, grid.nx // k + 1))
        by, bx = np.mgrid[0:bmap.shape[0], 0:bmap.shape[1]]
        terms = _poly_terms((bx + 0.5) * k - 0.5, (by + 0.5) * k - 0.5,
                            grid, order)
        ok = np.isfinite(bmap)
        if ok.sum() < 10 * len(terms):
            return None
        r = bmap - np.median(bmap[ok])
        use = ok & (np.abs(r) < clip * 1.4826 * np.median(np.abs(r[ok])))
        coef = None
        for _ in range(5):
            A = np.array([t[use] for t in terms]).T
            coef = np.linalg.lstsq(A, bmap[use], rcond=None)[0]
            r = bmap - sum(cf * t for cf, t in zip(coef, terms))
            new = ok & (np.abs(r) < clip * 1.4826 * np.median(np.abs(r[use])))
            if (new == use).all():
                break
            use = new
        # Keep the overall level: only the shape is taken out.
        coef[0] -= float(np.median(bmap[use]))
        return coef

    def apply(self, acc: _Accumulators, c):
        """Σ W·A −= W·c·B for every input: as if c had been subtracted from
        its data before resampling."""
        for inp, ck in zip(self.inputs, c):
            if ck == 0.0:
                continue
            B = _unpack_b(np.load(inp['path']))
            ys, xs = inp['ys'], inp['xs']
            acc.sum_wd[ys, xs] -= np.float32(inp['weight'] * ck) * B
            del B
        acc.flush()


# ---------------------------------------------------------------------------
# Driver: accumulate one group
# ---------------------------------------------------------------------------

def accumulate_group(exposures, missions, grid: MosaicGrid, acc: _Accumulators,
                     *, predicted=None, scas=None, weight='ivar',
                     register=True, max_shift_reg=50.0, max_post=0.5,
                     sky='match', sky_poly=2, max_workers=3,
                     retry_waits=(60, 180)):
    """Resample every SCA of `exposures` onto `grid` and add it to `acc`.
    SCAs that fail to stream (MAST has 401/5xx spells lasting minutes) are
    tried again after each wait in `retry_waits` (seconds).
    `sky`: 'match' (per-SCA median, then overlap offsets, `_SkyMatch`),
    'median' (per-SCA median only) or 'keep'. `sky_poly`: with 'match',
    degree of the smooth surface taken out of the matched mosaic (0: none).
    Returns (members rows, input rows, units string, sky0, sky-match pair
    rows) where sky0 is the level to add back at write time (median of the
    subtracted per-SCA medians)."""
    exposures = list(exposures)
    ref_exp = exposures[0]
    margin = max_shift_reg + 2 * _COARSE_STEP
    members, rows, skies = [], [], []
    matcher = _SkyMatch(acc.scratch) if sky == 'match' else None
    matched_rows = []
    mjy = None
    t0 = time.perf_counter()
    n_done = 0

    for i, exp in enumerate(exposures):
        off = pointing_offset(exp, ref_exp) or (np.nan,) * 4
        members.append(dict(
            index=i, visit_id=exp.visit_id, exposure=exp.exposure,
            filter=exp.optical_element, start=str(exp.exposure_start_time),
            exptime=exp.exposure_time, dx_arcsec=round(off[0], 3),
            dy_arcsec=round(off[1], 3), dpa_deg=round(off[3], 4)))
        _log(f"[{i + 1}/{len(exposures)}] {exp.visit_id}/{exp.exposure:04d} "
             f"offset dx={off[0]:.2f}\" dy={off[1]:.2f}\" dPA={off[3]:.3f}°")
        boxes = (predicted or {}).get((exp.visit_id, exp.exposure), {})

        def want(sca, boxes=boxes):
            b = boxes.get(sca)
            return b is None or not (b[1] < 0 or b[3] < 0 or b[0] > grid.nx - 1
                                     or b[2] > grid.ny - 1)

        fits_done, deferred = [], []
        expected = {s for s in exp.scas if (scas is None or s in scas) and want(s)}
        seen = set()
        for inp in _inputs_with_retry(exp, missions, expected, seen,
                                      weight=weight, max_workers=max_workers,
                                      waits=retry_waits):
            t_in = time.perf_counter()
            seen.add(inp.sca)
            if mjy is None:
                mjy = _photcal(inp) is not None
                _log(f"  units: {'MJy/sr (PHOTMJSR per SCA)' if mjy else 'DN/s (no PHOTMJSR)'}")
            try:
                cal, level = _prepare(inp, mjy, sky)
            except ValueError as e:
                _log(f"  SCA {inp.sca:02d}: {e}; skipped")
                continue
            win = _window_for(acc, inp, margin)
            res = None if win is None else _resample(win, inp)
            if res is None:
                continue
            if i == 0:
                row = _row(exp, inp, win, note='reference')
            elif not register:
                row = _row(exp, inp, win, note='WCS only')
            else:
                res, row = _register_pair(win, inp, res, exp, max_shift_reg,
                                          max_post, fits_done, deferred)
                if deferred:
                    # Nothing on the grid under this SCA yet: borrow the
                    # exposure's correction (or keep the WCS) right away
                    # rather than hold a full SCA until the exposure ends.
                    _, cin, row = deferred.pop()
                    res = _resample(win, cin, shift=_borrowed(fits_done))
                    if fits_done:
                        row.update(registered=True)
                        row['note'] += (f'; correction borrowed from '
                                        f'{len(fits_done)} measured SCA(s)')
                    else:
                        row['note'] += '; nothing measured yet, WCS only'
                    del cin
            if res is not None:
                if row.get('registered') and not np.isfinite(row['dx_fit']):
                    sh = _borrowed(fits_done)
                    cx = (res[1].start + res[1].stop) / 2.0
                    cy = (res[0].start + res[0].stop) / 2.0
                    d = sh(cx, cy)
                    row.update(dx_fit=round(float(d[0]), 3),
                               dy_fit=round(float(d[1]), 3))
                _accumulate(win, res, inp.weight)
                _fill_ref(acc, res)
                skies.append(level)
                if matcher is not None:
                    matcher.add(len(rows), res, inp.weight)
                    matched_rows.append(row)
            row.pop('out_sca', None)
            row.update(photmjsr=cal, sky=round(level, 6),
                       x0=res[1].start if res is not None else -1,
                       y0=res[0].start if res is not None else -1,
                       seconds=round(time.perf_counter() - t_in, 1))
            rows.append(row)
            n_done += 1
            _log(_fmt(row))
            del inp, res, win
        acc.flush()
        missing = sorted(expected - seen)
        members[-1]['missing_scas'] = ' '.join(f'{m:02d}' for m in missing)
        if missing:
            _log(f"  WARNING: SCA(s) {missing} of this exposure never "
                 f"streamed; the mosaic has less coverage there")
        el = time.perf_counter() - t0
        _log(f"  exposure {i + 1}/{len(exposures)} done; {n_done} input SCA(s) "
             f"in {el / 60:.1f} min")

    sky0 = float(np.median(skies)) if (skies and sky != 'keep') else 0.0
    units = 'MJy/sr' if mjy else 'DN/s'
    pair_rows = []
    if matcher is not None and matcher.inputs:
        pair_rows = _match_skies(matcher, acc, matched_rows, units,
                                 poly=sky_poly)
    return members, rows, units, sky0, pair_rows


def _poly_terms(x, y, grid, order):
    u = (np.asarray(x, float) - grid.nx / 2.0) / (grid.nx / 2.0)
    v = (np.asarray(y, float) - grid.ny / 2.0) / (grid.ny / 2.0)
    return [u ** a * v ** b for a in range(order + 1)
            for b in range(order + 1 - a)]


def _subtract_surface(acc: _Accumulators, coef, order, step=512):
    """SCI −= surface everywhere: Σ W·A −= Σ W·B · surface, in strips."""
    grid = acc.grid
    x = np.arange(grid.nx, dtype=float)
    for y0 in range(0, grid.ny, step):
        y1 = min(y0 + step, grid.ny)
        yy, xx = np.meshgrid(np.arange(y0, y1, dtype=float), x, indexing='ij')
        surf = sum(cf * t for cf, t in zip(coef, _poly_terms(xx, yy, grid, order)))
        acc.sum_wd[y0:y1] -= (np.asarray(acc.sum_w[y0:y1]) * surf).astype(np.float32)
        del yy, xx, surf
    acc.flush()


def _match_skies(matcher: _SkyMatch, acc, matched_rows, units, poly=2):
    """Solve the overlap offsets, take them out of the accumulators, note
    them in the input rows; returns the pair table as CSV rows."""
    t0 = time.perf_counter()
    c, table = matcher.solve()
    labels = matcher.groups(table)
    n_pairs = np.zeros(len(c), int)
    for t in table:
        if t['used']:
            n_pairs[t['a']] += 1
            n_pairs[t['b']] += 1
    for row, ck, npair in zip(matched_rows, c, n_pairs):
        row.update(sky_match=round(float(ck), 6), sky_pairs=int(npair))
    matcher.apply(acc, c)
    if poly > 0 and table:
        # A gradient shared by the detectors and a sky gradient look the
        # same in the overlaps (dithers only translate), so the offsets can
        # tilt the whole mosaic: take a smooth surface out, which keeps the
        # SCA edges matched.
        coef = matcher.surface(c, acc.grid, poly)
        if coef is not None:
            k = matcher.block
            bmap = matcher.block_map(c, (acc.grid.ny // k + 1, acc.grid.nx // k + 1))
            by, bx = np.where(np.isfinite(bmap))
            surf = sum(cf * t for cf, t in zip(coef, _poly_terms(
                (bx + 0.5) * k - 0.5, (by + 0.5) * k - 0.5, acc.grid, poly)))
            _log(f"sky match: removing a degree-{poly} surface, "
                 f"{np.percentile(surf, 1):+.4g} … {np.percentile(surf, 99):+.4g} "
                 f"{units} over the mosaic (1st-99th percentile)")
            _subtract_surface(acc, coef, poly)
    used = [t for t in table if t['used']]
    before = np.array([t['diff'] for t in used])
    after = np.array([t['resid'] for t in used])
    n_sets = len({lab for lab, npair in zip(labels, n_pairs) if npair})
    alone = int((n_pairs == 0).sum())
    if used:
        _log(f"sky match: {len(used)} overlapping pair(s) "
             f"({len(table) - len(used)} clipped), {n_sets} connected set(s), "
             f"{alone} input(s) overlapping nothing; offsets "
             f"{c.min():+.4g} … {c.max():+.4g} {units}; pair differences "
             f"rms {np.sqrt(np.mean(before ** 2)):.3g} → "
             f"{np.sqrt(np.mean(after ** 2)):.3g} {units} "
             f"[{time.perf_counter() - t0:.0f} s]")
    else:
        _log("sky match: no input SCAs overlap; per-SCA medians only")

    def ident(k):
        r = matched_rows[k]
        return r['visit_id'], r['exposure'], r['in_sca']
    out = []
    for t in table:
        va, ea, sa = ident(t['a'])
        vb, eb, sb = ident(t['b'])
        out.append(dict(visit_id_a=va, exposure_a=ea, sca_a=sa,
                        visit_id_b=vb, exposure_b=eb, sca_b=sb,
                        n_blocks=t['n_blocks'], diff=round(float(t['diff']), 6),
                        block_rms=round(float(t['block_rms']), 6),
                        resid=round(float(t['resid']), 6), used=t['used']))
    return out


def _inputs_with_retry(exp, missions, expected, seen, *, weight, max_workers,
                       waits):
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
                                sip_degree=4, max_workers=max_workers)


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
                compress=False):
    """Full-resolution tiles (SCI + ERR + NEXP) of every non-empty block."""
    from roman_fits import _write_hdulist

    grid = acc.grid
    os.makedirs(out_dir, exist_ok=True)
    written = []
    for ty, y0 in enumerate(range(0, grid.ny, tile)):
        for tx, x0 in enumerate(range(0, grid.nx, tile)):
            ys, xs = slice(y0, min(y0 + tile, grid.ny)), slice(x0, min(x0 + tile, grid.nx))
            sci, err, nexp = _finish(acc, ys, xs, sky0)
            if not (nexp > 0).any():
                continue
            hdr = grid.header(x0, y0)
            for k, v in header_extra.items():
                hdr[k] = v
            hdr['MOSTILE'] = (f'x{tx:02d}y{ty:02d}', 'Tile of the mosaic grid')
            hdr['MOSX0'] = (x0, 'Tile origin on the mosaic grid (0-based x)')
            hdr['MOSY0'] = (y0, 'Tile origin on the mosaic grid (0-based y)')
            if compress:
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

        def blocks(a, dtype=np.float64):
            a = np.asarray(a[ys, xs], dtype=dtype)
            return a.reshape(r1 - r0, b, nx_b, b).sum(axis=(1, 3))

        sw = blocks(acc.sum_w)
        with np.errstate(divide='ignore', invalid='ignore'):
            sci[r0:r1] = np.where(sw > 0, blocks(acc.sum_wd) / sw + sky0, np.nan)
        nexp[r0:r1] = blocks(acc.nexp, np.float32) / (b * b)
    return sci, nexp


def _stretch(img):
    """asinh limits as roman-fits' coadd PNG: sky − 1σ to the 99.5th
    percentile, at most sky + 50σ."""
    from astropy.stats import sigma_clipped_stats
    finite = img[np.isfinite(img)]
    if finite.size == 0:
        raise ValueError("mosaic has no finite pixels")
    sample = finite[::max(1, finite.size // 2_000_000)]
    _, med, std = sigma_clipped_stats(sample)
    lo = float(med - std)
    hi = float(min(np.percentile(sample, 99.5), med + 50 * std))
    if hi <= lo:
        hi = float(med + 25 * std)
    return lo, hi, float(med), float(std)


def _compass(draw, cd, x, y, length, fs):
    """N and E arrows from (x, y) in PNG pixels (y down; the image is drawn
    with grid row 0 at the bottom)."""
    from roman_color import _pil_font
    inv = np.linalg.inv(cd)
    font = _pil_font(fs)
    lw = max(int(fs / 8), 1)
    for name, sky in (('N', (0.0, 1.0)), ('E', (1.0, 0.0))):
        d = inv @ np.array(sky)
        d = d / np.hypot(*d)
        x1, y1 = x + length * d[0], y - length * d[1]
        draw.line([(x, y), (x1, y1)], fill=255, width=lw)
        draw.text((x + 1.25 * length * d[0], y - 1.25 * length * d[1]), name,
                  fill=255, font=font, anchor='mm')


def write_png(sci, grid: MosaicGrid, b: int, path: str, *, title: str,
              unit: str, tool='roman-mosaic'):
    """Grayscale PNG of the binned mosaic (grid row 0 at the bottom), with
    roman-color's title band, logo, colorbar and watermark plus a compass."""
    from roman_color import (_GRAY_BG, _asinh_scale, _draw_colorbar,
                             _draw_watermark, _with_title_band, _write_pil_png)
    lo, hi, med, std = _stretch(sci)
    _log(f"PNG stretch: sky={med:.4g} rms={std:.4g} → [{lo:.4g}, {hi:.4g}] "
         f"{unit} (asinh)")
    tile = (255 * np.flipud(_asinh_scale(sci, lo, hi)) + 0.5).astype(np.uint8)
    tile[np.flipud(~np.isfinite(sci))] = _GRAY_BG
    h, w = tile.shape
    fs = 0.022 * w
    im, draw, head_h = _with_title_band(tile, title, fs, bg=_GRAY_BG, fill=255,
                                        foot_h=int(5.2 * fs))
    del tile
    _draw_colorbar(im, draw, lo, hi, unit, fs=0.8 * fs, width=0.5 * w,
                   x0=0.25 * w, y0=head_h + h + 0.5 * fs)
    _compass(draw, grid.wcs.wcs.cd, 3.0 * fs, head_h + 3.0 * fs, 1.8 * fs, fs)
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


def coverage_stats(acc, step=1024) -> dict:
    """Fraction of the covered hull (pixels with NEXP ≥ 1) by NEXP, from a
    pass over the NEXP memmap."""
    counts = np.zeros(1, np.int64)
    for y0 in range(0, acc.grid.ny, step):
        c = np.bincount(np.asarray(acc.nexp[y0:y0 + step]).ravel())
        if len(c) > len(counts):
            counts = np.pad(counts, (0, len(c) - len(counts)))
        counts[:len(c)] += c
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


def mosaic_title(label, exps, grid, units, b) -> str:
    first, last = exps[0], exps[-1]
    filt = ','.join(sorted({e.optical_element or '?' for e in exps}))
    prog = first.program if first.program is not None else first.visit_id[:5]
    ra, dec = grid.wcs.wcs.crval
    start = str(first.exposure_start_time).split('.')[0]
    end = str(last.exposure_start_time).split('.')[0]
    scale = abs(np.linalg.det(grid.wcs.wcs.cd)) ** 0.5 * 3600.0
    return '\n'.join([
        f"Program {prog}  {filt}  mosaic of {len(exps)} exposures "
        f"({_n_pointings(exps)} pointings)",
        f"RA: {ra:.3f}°  |  DEC: {dec:.3f}°  |  {start} → {end}",
        f"{grid.nx}x{grid.ny} px at {scale:.3f}\"/px, shown binned x{b}  |  "
        f"{label}",
    ])


# ---------------------------------------------------------------------------
# One group, end to end
# ---------------------------------------------------------------------------

def make_mosaic(exps, missions, out_dir, label, *, scas=None,
                pixel_scale=DEFAULT_PIXEL_SCALE, north_up=False, near=None,
                near_radius_arcmin=0.0, weight='ivar', register=True,
                max_shift_reg=50.0, sky='match', sky_poly=2, tile=4096,
                bin_='auto',
                max_side=8192, png=True, compress=False, workers=3,
                max_mpix=1500.0, scratch_dir=None):
    """Plan, accumulate and write one mosaic. Returns a summary dict."""
    t0 = time.perf_counter()
    exps = list(exps)
    os.makedirs(out_dir, exist_ok=True)
    _log(f"{label}: {len(exps)} exposure(s) → {out_dir}")
    foot = reference_footprint(exps[0], missions, scas=scas,
                               workers=max(workers, 6))
    grid, predicted = plan_grid(foot, exps, exps[0], pixel_scale=pixel_scale,
                                north_up=north_up, near=near,
                                near_radius_arcmin=near_radius_arcmin)
    mpix = grid.npix / 1e6
    _log(f"grid: {grid.nx}x{grid.ny} px ({mpix:.0f} Mpx, "
         f"{grid.npix * _BYTES_PER_PX / 1e9:.1f} GB of scratch), centre "
         f"RA {grid.wcs.wcs.crval[0]:.4f} Dec {grid.wcs.wcs.crval[1]:.4f}")
    if mpix > max_mpix:
        raise ValueError(
            f"{label}: grid of {mpix:.0f} Mpx is above --max-mpix "
            f"{max_mpix:g}. Split the group (--group-by), crop with --near, "
            f"or use a coarser --pixel-scale.")
    scratch = tempfile.mkdtemp(prefix='roman_mosaic_', dir=scratch_dir)
    free = shutil.disk_usage(scratch).free
    need = grid.npix * _BYTES_PER_PX
    if sky == 'match':
        # One uint8 weight map per input SCA (its window on the grid).
        n_in = sum(len([s for s in e.scas if scas is None or s in scas])
                   for e in exps)
        need += n_in * (SCA_SIZE * (1.45 if north_up else 1.05)) ** 2
    if need > 0.9 * free:
        shutil.rmtree(scratch, ignore_errors=True)
        raise ValueError(f"{label}: scratch needs {need / 1e9:.1f} GB, "
                         f"only {free / 1e9:.1f} GB free in {os.path.dirname(scratch)} "
                         f"(set --scratch-dir or TMPDIR)")
    try:
        acc = _Accumulators(grid, scratch)
        members, rows, units, sky0, sky_pairs = accumulate_group(
            exps, missions, grid, acc, predicted=predicted, scas=scas,
            weight=weight, register=register, max_shift_reg=max_shift_reg,
            sky=sky, sky_poly=sky_poly, max_workers=workers)
        if not rows:
            raise RuntimeError(f"{label}: no input SCA landed on the grid")
        used = [r for r in rows if r['used']]
        extra = {
            'BUNIT': units,
            'NCOMBINE': (len(exps), 'Exposures in the mosaic'),
            'NINPUTS': (len(used), 'Input SCAs used'),
            'FILTER': ','.join(sorted({e.optical_element or '?' for e in exps})),
            'PROGRAM': str(exps[0].program),
            'MOSLABEL': label,
            'MOSWGHT': (weight, 'Input weighting'),
            'MOSREG': (bool(register), 'Inputs registered to the mosaic'),
            'MOSSKY': (sky, 'match: SCA skies matched in overlaps'
                       if sky == 'match' else 'median: SCA medians to SKYLEVEL'
                       if sky == 'median' else 'keep: sky as calibrated'),
            'SKYLEVEL': (round(sky0, 6), f'Common sky level [{units}]'),
            'SKYPOLY': (sky_poly if sky == 'match' else 0,
                        'Degree of surface removed after sky match'),
            'MOSREF': (f'{exps[0].visit_id}_{exps[0].exposure:04d}',
                       'First exposure (registration reference)'),
        }
        cov = coverage_stats(acc)
        _log(f"coverage: {cov}")
        tiles = []
        if tile:
            tiles = write_tiles(acc, os.path.join(out_dir, 'tiles'), label,
                                extra, tile=tile, sky0=sky0, compress=compress)
        b = (max(1, math.ceil(max(grid.nx, grid.ny) / max_side))
             if str(bin_).lower() == 'auto' else int(bin_))
        sci_b, nexp_b = binned(acc, b, sky0=sky0)
    finally:
        shutil.rmtree(scratch, ignore_errors=True)

    bw = grid.wcs.deepcopy()
    bw.wcs.cd = grid.wcs.wcs.cd * b
    # Binned pixel j covers grid pixels j·b … j·b + b − 1 (0-based).
    bw.wcs.crpix = (np.asarray(grid.wcs.wcs.crpix) - 0.5) / b + 0.5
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
    # Tables before the PNGs: rendering a large PNG is what runs out of
    # memory first on a small machine.
    _write_csv(os.path.join(out_dir, 'mosaic_members.csv'), members)
    _write_csv(os.path.join(out_dir, 'mosaic_inputs.csv'), rows)
    _write_csv(os.path.join(out_dir, 'mosaic_sky_pairs.csv'), sky_pairs)
    pngs = []
    if png:
        bgrid = MosaicGrid(bw, sci_b.shape[1], sci_b.shape[0])
        title = mosaic_title(label, exps, grid, units, b)
        pngs.append(write_png(sci_b, bgrid, b, stem + '.png', title=title,
                              unit=units))
        pngs.append(write_nexp_png(
            nexp_b, os.path.join(out_dir, f'{label}_nexp_bin{b}.png'),
            title=title.replace('\n', '   ', 1).split('\n')[0]))
    n_out = sum(1 for r in rows if not r['used'])
    el = time.perf_counter() - t0
    _log(f"{label}: done in {el / 60:.1f} min, {len(rows)} input SCA(s)"
         + (f", {n_out} left out (mosaic_inputs.csv)" if n_out else ''))
    return dict(label=label, grid=(grid.nx, grid.ny), bin=b, tiles=tiles,
                pngs=pngs, coverage=cov, units=units, sky0=sky0,
                n_inputs=len(rows), n_left_out=n_out, minutes=el / 60)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def _cli():
    import argparse
    import warnings
    warnings.filterwarnings('ignore')

    from roman_fits import (_check_group_homogeneity, _dither_kwargs,
                            _group_exposures, _phot_output_root,
                            _resolve_exposure_keys)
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
        mosaic_members.csv, mosaic_inputs.csv

Default <out-dir>: roman-phot's output root + <program>/mosaics/.
Peak RAM is ~1.5-2.5 GB whatever the number of exposures; scratch disk is
18 bytes per grid pixel (TMPDIR or --scratch-dir).

Examples:
  # What would be mosaicked (groups, members, offsets), nothing streamed
  roman-mosaic --program 1084 --filter F158 --list

  # One mosaic per dither group of program 1084 F158
  roman-mosaic --program 1084 --filter F158

  # Only around one position (5' half-width box), north up
  roman-mosaic --program 1084 --filter F158 --near 264.3 73.05 --radius 5 --north-up

  # View the full-resolution tiles in DS9
  ds9 -mosaic wcs <label>/tiles/*.fits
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
    p.add_argument('--weight', choices=['ivar', 'uniform'], default='ivar',
                   help="'ivar' (default): one weight per input SCA, 1 / "
                        "median err²; 'uniform': plain mean.")
    p.add_argument('--sky', choices=['match', 'median', 'keep'],
                   default='match',
                   help="'match' (default): subtract each input SCA's "
                        "sigma-clipped median, then solve for one offset per "
                        "input SCA so that overlapping SCAs agree (no "
                        "SCA-shaped steps); add back the median over all "
                        "inputs. 'median': per-SCA medians only (biased by "
                        "stars, so steps remain in crowded fields). 'keep': "
                        "as calibrated.")
    p.add_argument('--sky-poly', type=int, default=2, metavar='DEG',
                   help="--sky match: degree of the smooth 2-D polynomial "
                        "taken out of the matched mosaic (default 2; 0 = "
                        "none). Overlaps cannot tell a sky gradient from a "
                        "gradient shared by the detectors, so without it the "
                        "matched mosaic can carry a large-scale tilt.")
    p.add_argument('--no-register', action='store_true',
                   help='Trust the WCS (default: cross-correlate each input '
                        'SCA against what is already on the grid, fit an '
                        'affine correction, leave out inputs still > 0.5 px off).')
    p.add_argument('--max-shift', type=float, default=50.0, metavar='PX',
                   help='Largest registration correction accepted (default 50).')
    p.add_argument('--tile-size', type=int, default=4096, metavar='PX',
                   help='Full-resolution FITS tile size (default 4096; 0 = '
                        'no tiles, binned products only).')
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
                   help='Refuse grids larger than this many Mpx (default 1500, '
                        '27 GB of scratch).')
    p.add_argument('--workers', type=int, default=3,
                   help='SCAs downloading at once (default 3, ~0.25 GB each).')
    p.add_argument('--list', action='store_true',
                   help='Show the groups and their members, stream nothing.')
    p.add_argument('--max-rows', type=int, default=50,
                   help='Rows in the --list summary (default 50).')
    args = p.parse_args()

    bin_arg = str(args.bin).strip().lower()
    if bin_arg != 'auto' and not (bin_arg.isdigit() and int(bin_arg) >= 1):
        p.error(f"--bin must be 'auto' or a positive integer, got {args.bin!r}")
    args.sca_only = True
    res = list_data_from_args(args)
    if res.n_exposures == 0:
        print_summary(res, max_rows=args.max_rows)
        print("\nNo exposures match — nothing to mosaic.")
        return
    try:
        indices = _resolve_exposure_keys(res, args.exposures)
    except ValueError as e:
        p.error(str(e))
    exps = [res.select(i) for i in indices]
    gb = None if args.group_by.strip().lower() in ('', 'none') else [
        s.strip() for s in args.group_by.split(',') if s.strip()]
    try:
        groups = _group_exposures(exps, gb, **_dither_kwargs(args))
    except ValueError as e:
        p.error(str(e))
    if args.groups:
        keep = set(parse_int_spec(args.groups))
        groups = [g for k, g in enumerate(groups, start=1) if k in keep]
    scas = parse_int_spec(args.scas) if args.scas else None

    if args.list:
        print_summary(res, max_rows=args.max_rows)
        print(f"\nroman-mosaic: {len(exps)} exposure(s) → {len(groups)} "
              f"mosaic(s)" + (f" by {','.join(gb)}" if gb else ''))
        for k, (label, members) in enumerate(groups, start=1):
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
        return

    summaries = []
    for label, members in groups:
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
        try:
            summaries.append(make_mosaic(
                members, res.missions, out_dir, name, scas=scas,
                pixel_scale=args.pixel_scale, north_up=args.north_up,
                near=args.near, near_radius_arcmin=args.radius,
                weight=args.weight, register=not args.no_register,
                max_shift_reg=args.max_shift, sky=args.sky,
                sky_poly=args.sky_poly,
                tile=args.tile_size, bin_=args.bin, png=not args.no_png,
                compress=args.compress, workers=args.workers,
                max_mpix=args.max_mpix, scratch_dir=args.scratch_dir))
        except (ValueError, RuntimeError) as e:
            _log(f"{name}: {e}")
    for s in summaries:
        cov = s['coverage']
        print(f"{s['label']}: {s['grid'][0]}x{s['grid'][1]} px, "
              f"{s['n_inputs']} input SCAs ({s['n_left_out']} left out), "
              f"covered {cov.get('covered_px', 0) / 1e6:.0f} Mpx, "
              f"≥2 exposures on {100 * cov.get('frac_ge2', 0):.1f}%, "
              f"{s['minutes']:.1f} min")


main = _cli

if __name__ == '__main__':
    _cli()
