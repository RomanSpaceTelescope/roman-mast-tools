"""Time-series movies of one SCA (or a box on it) through many exposures,
for `roman-movie`.

Every selected exposure of one detector becomes one frame, in time order.
Two kinds of frame:

* ``--frame sky`` (default): each exposure's SCA is resampled onto the
  reference exposure's own pixel grid (gwcs-exact maps and normalized
  bilinear resampling from `roman_stack`), then registered to the reference
  frame by phase correlation, so the stars stay put and only what changes
  on the sky (variables, movers, transients) or in the detector moves.
  Bad-pixel DQ bits (`roman_fits.STACK_BAD_BITS`) are blanked.
* ``--frame detector``: the same pixel box of each exposure's own SCA, as
  calibrated, nothing masked. The sky shifts with the dithers but hot
  pixels, persistence and other detector features stay put.

The box is ``--box X0 X1 Y0 Y1`` (pixels of the reference exposure's SCA)
or ``--near RA DEC --radius ARCMIN``; default the whole SCA, block-averaged
(``--bin``) to at most ``--max-side`` pixels. Values are MJy/sr (PHOTMJSR);
``--sky match`` (default) subtracts each frame's sigma-clipped median and
adds back the reference frame's, so slow background changes don't flicker.

Products in <out>/<label>/:

    <label>_cube.fits     frames (time, y, x) + MEDIAN frame + FRAMES table;
                          `ds9 -cube` plays it (NaN where no data)
    <label>_frames.csv    one row per frame: time, visit, sky, registration
    <label>.gif           the movie (frames resized to --gif-width)
    <label>_diff.gif      each frame minus the median frame (variables,
                          movers, cosmic rays, persistence), unless --no-diff
    <label>.mp4           when ffmpeg is on PATH (or imageio-ffmpeg installed)
    <label>.html          player: play/pause, slider, arrow keys, speed,
                          direct/difference toggle; reads frames/*.png
    frames/, frames_diff/ one annotated PNG per frame (time, Δt, visit,
                          exposure, compass, scale bar, timeline); small
                          NaN holes such as saturated star cores are filled
                          from their neighbours for display only

``--combine visit`` (or ``observation``) turns each visit into one frame,
the median of its registered exposures: fewer, cleaner frames.

Memory: frames are written to a disk-backed cube as they arrive; each
download thread holds one streamed SCA (~0.25 GB) plus the box. Whole-SCA
sky frames are resampled in 1024-row bands.
"""

from __future__ import annotations

import csv
import json
import math
import os
import shutil
import subprocess
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from typing import Optional

import numpy as np
from astropy.io import fits

from roman_mast import _log, close_streams
from roman_stack import (
    PIXEL_SCALE_ARCSEC, SCA_SIZE, _axis_samples, _fit_shift, _lin_matrix,
    _measure_shift, _measure_tiles, _upsample, pointing_offset,
)

DEFAULT_MAX_SIDE = 1024          # binned frame size cap (px)
DEFAULT_HALF_WIDTH_PX = 256      # --near without --radius: 512-px box
_BAND_ROWS = 512                 # sky frames are resampled in row bands
_MIN_COVERAGE = 0.05             # frames covering less of the box are dropped
_BG = 26                         # '#1a1a1a', as roman-color / roman-mosaic


# ---------------------------------------------------------------------------
# The box on the reference grid
# ---------------------------------------------------------------------------

class _Region:
    """A box of the reference exposure's SCA pixels, with a 32-px grid of
    sample points (`cx`, `cy`, box coordinates) and their sky positions.
    Registration shifts (`roman_stack._Shift`) are in reference-SCA pixels,
    so a band of the box (`band`) applies the same shift."""

    def __init__(self, gwcs, x0: int, y0: int, nx: int, ny: int):
        self.gwcs = gwcs
        self.x0, self.y0, self.nx, self.ny = int(x0), int(y0), int(nx), int(ny)
        self.cx = _axis_samples(0, self.nx)
        self.cy = _axis_samples(0, self.ny)
        self._sky_cache = {}

    def band(self, r0: int, r1: int) -> '_Region':
        return _Region(self.gwcs, self.x0, self.y0 + r0, self.nx, r1 - r0)

    def sky(self, shift=None):
        # Download threads share the whole-box region (shift None); each
        # keeps its own value, so a thread replacing the cache can't race.
        key = None if shift is None else shift.key()
        val = self._sky_cache.get(key)
        if val is None:
            gx, gy = np.meshgrid(self.cx + self.x0, self.cy + self.y0)
            if shift is not None:
                dx, dy = shift(gx, gy)
                gx, gy = gx + dx, gy + dy
            val = self.gwcs(gx, gy, with_bounding_box=False)
            self._sky_cache = {key: val}
        return val


def resolve_box(gwcs, *, box=None, near=None, radius_arcmin=None):
    """(x0, y0, nx, ny) on the reference SCA from --box or --near/--radius,
    clipped to the detector. Default: the whole SCA."""
    if box is not None:
        x0, x1, y0, y1 = (int(round(v)) for v in box)
    elif near is not None:
        xc, yc = gwcs.invert(float(near[0]), float(near[1]),
                             with_bounding_box=False)
        xc, yc = float(xc), float(yc)
        if not (np.isfinite(xc) and np.isfinite(yc)):
            raise ValueError(f"--near {near[0]} {near[1]} is not on the SCA")
        hw = (DEFAULT_HALF_WIDTH_PX if not radius_arcmin
              else radius_arcmin * 60.0 / PIXEL_SCALE_ARCSEC)
        x0, x1 = int(round(xc - hw)), int(round(xc + hw))
        y0, y1 = int(round(yc - hw)), int(round(yc + hw))
    else:
        x0, x1, y0, y1 = 0, SCA_SIZE, 0, SCA_SIZE
    x0, y0 = max(x0, 0), max(y0, 0)
    x1, y1 = min(x1, SCA_SIZE), min(y1, SCA_SIZE)
    if x1 - x0 < 16 or y1 - y0 < 16:
        raise ValueError(f"box x {x0}-{x1}, y {y0}-{y1} is smaller than "
                         f"16 px on the SCA (is the position on it?)")
    return x0, y0, x1 - x0, y1 - y0


def auto_bin(nx: int, ny: int, max_side: int = DEFAULT_MAX_SIDE) -> int:
    return max(1, int(math.ceil(max(nx, ny) / float(max_side))))


def block_mean(img: np.ndarray, b: int) -> np.ndarray:
    """NaN-aware b×b block mean (trailing rows/columns that don't fill a
    block are dropped); NaN where fewer than half the block is finite."""
    if b == 1:
        return img.astype(np.float32, copy=False)
    ny, nx = (img.shape[0] // b) * b, (img.shape[1] // b) * b
    a = img[:ny, :nx].reshape(ny // b, b, nx // b, b)
    ok = np.isfinite(a)
    n = ok.sum(axis=(1, 3))
    s = np.where(ok, a, 0.0).sum(axis=(1, 3), dtype=np.float64)
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.where(n >= b * b / 2.0, s / n, np.nan).astype(np.float32)


# ---------------------------------------------------------------------------
# One frame
# ---------------------------------------------------------------------------

def _photcal(dm) -> float:
    try:
        v = float(dm.meta.photometry.conversion_megajanskys)
    except (AttributeError, KeyError, TypeError, ValueError):
        return float('nan')
    return v if np.isfinite(v) and v > 0 else float('nan')


def _start_time(dm, exp) -> str:
    t = None
    try:
        t = dm.meta.exposure.start_time
    except AttributeError:
        pass
    if t is None:
        t = exp.exposure_start_time
    return t.isot if hasattr(t, 'isot') else str(t)


def _sky(values: np.ndarray) -> float:
    from astropy.stats import sigma_clipped_stats
    v = values[np.isfinite(values)]
    if v.size < 100:
        return float('nan')
    _, med, _ = sigma_clipped_stats(v[::max(1, v.size // 500_000)], sigma=3.0,
                                    maxiters=5)
    return float(med)


def _input_box(dm, region: _Region, mode: str, margin: int):
    """(x0, y0, x1, y1) of the input pixels the box needs, or None."""
    if mode == 'detector':
        return region.x0, region.y0, region.x0 + region.nx, region.y0 + region.ny
    ra, dec = region.sky()
    xi, yi = dm.meta.wcs.invert(ra, dec, with_bounding_box=False)
    ok = np.isfinite(xi) & np.isfinite(yi)
    if not ok.any():
        return None
    x0 = max(int(np.floor(xi[ok].min())) - margin, 0)
    x1 = min(int(np.ceil(xi[ok].max())) + margin + 1, SCA_SIZE)
    y0 = max(int(np.floor(yi[ok].min())) - margin, 0)
    y1 = min(int(np.ceil(yi[ok].max())) + margin + 1, SCA_SIZE)
    if x1 - x0 < 2 or y1 - y0 < 2:
        return None
    return x0, y0, x1, y1


class _Pixels:
    """The input pixels a frame needs, copied off the streamed SCA so it can
    be closed before resampling: data in MJy/sr (0 where unusable), mask
    (1 usable, 0 not), the input gwcs, and the crop origin on the SCA."""

    def __init__(self, data, mask, gwcs, origin):
        self.data, self.mask, self.gwcs, self.origin = data, mask, gwcs, origin


def frame_input(dm, exp, sca, region: _Region, *, mode='sky', margin=24):
    """(`_Pixels` or None, row) for one streamed SCA. Sky frames drop the
    bad-pixel DQ bits (`roman_fits.STACK_BAD_BITS`, as stacks do); detector
    frames keep every finite pixel as calibrated. JUMP_DET pixels are kept
    in both: in one exposure the ramp fit already worked around the jump."""
    from roman_fits import STACK_BAD_BITS
    row = dict(visit_id=exp.visit_id, exposure=int(exp.exposure),
               filter=exp.optical_element or '', start_utc=_start_time(dm, exp),
               status='ok', coverage=0.0, sky=np.nan, photmjsr=_photcal(dm),
               registered=False, n_tiles=0, dx_fit=np.nan, dy_fit=np.nan,
               dx_post=np.nan, dy_post=np.nan, note='')
    box = _input_box(dm, region, mode, margin)
    if box is None:
        row.update(status='off', note='box not on this SCA')
        return None, row
    x0, y0, x1, y1 = box
    data = np.array(dm.data[y0:y1, x0:x1], dtype=np.float32)
    bad = ~np.isfinite(data)
    if mode == 'sky':
        try:
            dq = np.asarray(dm.dq[y0:y1, x0:x1]).astype(np.uint32, copy=False)
            bad |= (dq & np.uint32(STACK_BAD_BITS)) != 0
            del dq
        except (AttributeError, KeyError):
            pass
    cal = row['photmjsr']
    data *= np.float32(cal if np.isfinite(cal) else 1.0)
    data[bad] = 0.0
    mask = (~bad).astype(np.float32)
    return _Pixels(data, mask, dm.meta.wcs, (x0, y0)), row


def _resample_box(region: _Region, pix: _Pixels, shift=None) -> np.ndarray:
    """`pix` on the box (NaN where it has no data): gwcs-exact maps on a
    32-px grid, bilinearly upsampled, normalized bilinear interpolation
    (A / B with B the interpolated mask), as `roman_stack._resample`.
    Done in row bands to bound the coordinate arrays."""
    from scipy.ndimage import map_coordinates
    out = np.full((region.ny, region.nx), np.nan, np.float32)
    ny_in, nx_in = pix.data.shape
    for r0 in range(0, region.ny, _BAND_ROWS):
        band = region.band(r0, min(r0 + _BAND_ROWS, region.ny))
        ra, dec = band.sky(shift)
        xi, yi = pix.gwcs.invert(ra, dec, with_bounding_box=False)
        xi = np.where(np.isfinite(xi), xi - pix.origin[0], -1e4)
        yi = np.where(np.isfinite(yi), yi - pix.origin[1], -1e4)
        inside = (xi > -1.5) & (xi < nx_in + 0.5) & (yi > -1.5) & (yi < ny_in + 0.5)
        if not inside.any():
            continue
        my = _lin_matrix(np.arange(band.ny, dtype=float), band.cy)
        mx = _lin_matrix(np.arange(band.nx, dtype=float), band.cx)
        coords = np.array([_upsample(yi, my, mx), _upsample(xi, my, mx)])
        B = map_coordinates(pix.mask, coords, output=np.float32, order=1,
                            mode='constant', cval=0.0, prefilter=False)
        A = map_coordinates(pix.data, coords, output=np.float32, order=1,
                            mode='constant', cval=0.0, prefilter=False)
        del coords
        with np.errstate(divide='ignore', invalid='ignore'):
            out[r0:r0 + band.ny] = np.where(B > 0.5, A / B, np.nan)
    return out


def _register(ref: np.ndarray, img: np.ndarray, region: _Region,
              pix: _Pixels, max_shift: float):
    """Phase-correlation shift of `img` against `ref` (both on the box):
    1024-px tiles, affine fit when they span the box (`roman_stack`), then
    `pix` resampled again with it. Returns (image, info dict)."""
    side = min(region.nx, region.ny)
    pts = _measure_tiles(ref, img, tile=min(1024, side),
                         min_side=min(256, side))
    info = dict(registered=False, n_tiles=len(pts), dx_fit=np.nan,
                dy_fit=np.nan, dx_post=np.nan, dy_post=np.nan, note='')
    if not pts:
        # Box only partly covered (a large dither): one shift from the
        # largest square of common coverage instead of half-empty tiles.
        one = _measure_shift(ref, img, min_size=min(128, side))
        if one is None:
            info['note'] = 'nothing to register on; WCS only'
            return img, info
        pts = [(region.nx / 2.0, region.ny / 2.0, one[0], one[1])]
    pts = [(x + region.x0, y + region.y0, dx, dy) for x, y, dx, dy in pts]
    sh, n, _ = _fit_shift(pts)
    d = sh(region.x0 + region.nx / 2.0, region.y0 + region.ny / 2.0)
    info.update(n_tiles=n, dx_fit=round(float(d[0]), 3),
                dy_fit=round(float(d[1]), 3))
    if math.hypot(*d) > max_shift:
        info['note'] = f'shift above {max_shift:g} px; WCS only'
        return img, info
    img2 = _resample_box(region, pix, shift=sh)
    post = _measure_shift(ref, img2, min_size=min(256, side))
    if post is not None:
        info.update(dx_post=round(post[0], 3), dy_post=round(post[1], 3))
    info['registered'] = True
    return img2, info


def frame_image(pix: _Pixels, row: dict, region: _Region, *, mode='sky',
                ref=None, register=True, max_shift=20.0):
    """One frame on the box at native pixels. Returns (image or None, row)."""
    if mode == 'detector':
        img = np.where(pix.mask > 0, pix.data, np.nan).astype(np.float32)
    else:
        img = _resample_box(region, pix)
        if register and ref is not None:
            img, info = _register(ref, img, region, pix, max_shift)
            row.update(info)
    cov = float(np.isfinite(img).mean())
    row['coverage'] = round(cov, 4)
    if cov < _MIN_COVERAGE:
        row.update(status='off', note=f'covers {100 * cov:.1f}% of the box')
        return None, row
    row['sky'] = _sky(img)
    return img, row


# ---------------------------------------------------------------------------
# Driver: stream, build the cube
# ---------------------------------------------------------------------------

def sort_by_time(exps):
    return sorted(exps, key=lambda e: (str(e.exposure_start_time), e.visit_id,
                                       int(e.exposure)))


def _filename(exp, sca):
    for s, f in zip(exp.scas, exp.filenames):
        if int(s) == int(sca):
            return f
    return None


def _stream(exp, sca, missions):
    from roman_fits import _stream_one_sca
    fname = _filename(exp, sca)
    if fname is None:
        return None
    return _stream_one_sca(sca, fname, missions)[1]


def build_cube(exps, missions, sca, *, scratch, mode='sky', box=None,
               near=None, radius_arcmin=None, bin_='auto',
               max_side=DEFAULT_MAX_SIDE, ref_index=0, register=True,
               max_shift=20.0, sky='match', workers=2,
               retry_waits=(60, 180)):
    """Stream every exposure's `sca`, one frame each, into a memmap cube.

    Returns dict(cube (memmap, NaN frames for exposures that failed), rows,
    region, bin, header (2-D WCS of the binned box), sky0)."""
    exps = list(exps)
    ref_exp = exps[ref_index]
    margin = int(math.ceil(max_shift)) + 4
    t0 = time.perf_counter()
    dm = _stream(ref_exp, sca, missions)
    if dm is None:
        raise RuntimeError(f"could not stream the reference exposure "
                           f"{ref_exp.visit_id} exp {ref_exp.exposure}")
    try:
        x0, y0, nx, ny = resolve_box(dm.meta.wcs, box=box, near=near,
                                     radius_arcmin=radius_arcmin)
        region = _Region(dm.meta.wcs, x0, y0, nx, ny)
        b = auto_bin(nx, ny, max_side) if str(bin_) == 'auto' else int(bin_)
        header = _box_header(dm, ref_exp, sca, region, b)
        pix, ref_row = frame_input(dm, ref_exp, sca, region, mode=mode,
                                   margin=margin)
    finally:
        close_streams({sca: dm})
        del dm
    ref_img = None
    if pix is not None:
        ref_img, ref_row = frame_image(pix, ref_row, region, mode=mode)
    del pix
    if ref_img is None:
        raise RuntimeError("reference frame has no data in the box")
    _log(f"box x {x0}-{x0 + nx}, y {y0}-{y0 + ny} of WFI{sca:02d} "
         f"({nx}x{ny} px, bin {b} → {nx // b}x{ny // b}), "
         f"{len(exps)} frames, {mode} frame, reference "
         f"{ref_exp.visit_id} exp {ref_exp.exposure}")
    shape = (len(exps), ny // b, nx // b)
    cube = np.lib.format.open_memmap(os.path.join(scratch, 'cube.npy'),
                                     mode='w+', dtype=np.float32, shape=shape)
    cube[...] = np.nan
    rows = [None] * len(exps)
    sky0 = ref_row['sky'] if sky == 'match' else 0.0
    reg_ref = ref_img if mode == 'sky' else None

    def store(i, img, row):
        if img is not None and sky == 'match' and np.isfinite(row['sky']):
            img -= np.float32(row['sky'] - sky0)
        if img is not None:
            cube[i] = block_mean(img, b)
        rows[i] = row

    store(ref_index, ref_img, dict(ref_row, note='reference'))
    del ref_img

    def work(i):
        exp = exps[i]
        dm = _stream(exp, sca, missions)
        if dm is None:
            return i, False
        try:
            # Copy the box's pixels and close the stream before resampling,
            # so a thread holds one SCA only while it downloads.
            try:
                pix, row = frame_input(dm, exp, sca, region, mode=mode,
                                       margin=margin)
            finally:
                close_streams({sca: dm})
                del dm
            img = None
            if pix is not None:
                img, row = frame_image(pix, row, region, mode=mode,
                                       ref=reg_ref, register=register,
                                       max_shift=max_shift)
            del pix
        except Exception as e:
            _log(f"  {exp.visit_id} exp {exp.exposure}: "
                 f"{type(e).__name__}: {e}; frame left out")
            img, row = None, dict(visit_id=exp.visit_id,
                                  exposure=int(exp.exposure),
                                  filter=exp.optical_element or '',
                                  start_utc=str(exp.exposure_start_time),
                                  status='error', note=str(e)[:120])
        store(i, img, row)
        return i, True

    todo = [i for i in range(len(exps)) if i != ref_index]
    done = 1
    for attempt, wait in enumerate((0,) + tuple(retry_waits)):
        if not todo:
            break
        if wait:
            _log(f"{len(todo)} frame(s) failed to stream; trying again in "
                 f"{wait} s")
            time.sleep(wait)
        failed = []
        with ThreadPoolExecutor(max_workers=max(1, workers)) as pool:
            futs = [pool.submit(work, i) for i in todo]
            for fut in as_completed(futs):
                i, ok = fut.result()
                if not ok:
                    failed.append(i)
                    continue
                done += 1
                if done % 10 == 0 or done == len(exps):
                    el = time.perf_counter() - t0
                    eta = el / done * (len(exps) - done)
                    _log(f"  {done}/{len(exps)} frames, {el / 60:.1f} min, "
                         f"~{eta / 60:.0f} min left")
        todo = sorted(failed)
    for i in todo:
        e = exps[i]
        rows[i] = dict(visit_id=e.visit_id, exposure=int(e.exposure),
                       filter=e.optical_element or '',
                       start_utc=str(e.exposure_start_time),
                       status='stream_failed')
    cube.flush()
    return dict(cube=cube, rows=rows, region=region, bin=b, header=header,
                sky0=sky0, minutes=(time.perf_counter() - t0) / 60.0)


def _box_header(dm, exp, sca, region: _Region, b: int) -> fits.Header:
    """2-D celestial WCS of the binned box: the reference SCA's SIP header
    moved to the box (exact at bin 1), or its linear part scaled by `b`."""
    from astropy.wcs import WCS

    from roman_fits import _sca_header_from_sip, get_sip_wcs
    full = _sca_header_from_sip(dm, exp, sca, get_sip_wcs(dm), 4)
    if b == 1:
        hdr = full.copy()
        hdr['CRPIX1'] = full['CRPIX1'] - region.x0
        hdr['CRPIX2'] = full['CRPIX2'] - region.y0
    else:
        from roman_mosaic import _binned_wcs
        w = WCS(full, relax=True)
        w.sip = None
        w.wcs.ctype = [c.replace('-SIP', '') for c in w.wcs.ctype]
        hdr = _binned_wcs(w, b, region.x0, region.y0).to_header()
        for k in ('VISITID', 'EXPNUM', 'SCANUM', 'FILTER', 'DETECTOR',
                  'PHOTMJSR', 'PIXAR_SR'):
            if k in full:
                hdr[k] = (full[k], full.comments[k])
    hdr['BOXX0'] = (region.x0, 'box origin on the reference SCA (0-based x)')
    hdr['BOXY0'] = (region.y0, 'box origin on the reference SCA (0-based y)')
    hdr['BOXNX'] = (region.nx, 'box width, reference SCA pixels')
    hdr['BOXNY'] = (region.ny, 'box height, reference SCA pixels')
    hdr['BIN'] = (b, 'block-average factor')
    return hdr


# ---------------------------------------------------------------------------
# Combining and the median frame
# ---------------------------------------------------------------------------

def _mjd(t) -> float:
    from astropy.time import Time
    try:
        return float(Time(str(t).replace(' ', 'T'), scale='utc').mjd)
    except Exception:
        return float('nan')


def _strip_rows(n_frames: int, nx: int, budget=200e6) -> int:
    return max(1, int(budget // max(1, n_frames * nx * 4)))


def median_frame(cube, use) -> np.ndarray:
    """NaN-median over the frames `use`, in row strips (memmap-friendly)."""
    idx = np.flatnonzero(use)
    _, ny, nx = cube.shape
    out = np.full((ny, nx), np.nan, np.float32)
    step = _strip_rows(len(idx), nx)
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        for r0 in range(0, ny, step):
            out[r0:r0 + step] = np.nanmedian(cube[idx, r0:r0 + step], axis=0)
    return out


def combine(cube, rows, exps, how: str, scratch: str):
    """One frame per visit (or observation): NaN-median of its members.
    Returns (new cube, new rows)."""
    def key(e):
        if how == 'visit':
            return e.visit_id
        return (e.program, e.execution_plan, e.pass_, e.segment, e.observation)

    groups = {}
    for i, e in enumerate(exps):
        if rows[i].get('status') == 'ok':
            groups.setdefault(key(e), []).append(i)
    order = sorted(groups.values(), key=lambda g: g[0])
    _, ny, nx = cube.shape
    out = np.lib.format.open_memmap(os.path.join(scratch, f'cube_{how}.npy'),
                                    mode='w+', dtype=np.float32,
                                    shape=(len(order), ny, nx))
    new_rows = []
    import warnings
    for k, g in enumerate(order):
        step = _strip_rows(len(g), nx)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)
            for r0 in range(0, ny, step):
                out[k, r0:r0 + step] = np.nanmedian(cube[g, r0:r0 + step],
                                                    axis=0)
        first = rows[g[0]]
        mjds = [_mjd(rows[i]['start_utc']) for i in g]
        r = dict(first, n_combined=len(g),
                 exposure=','.join(str(rows[i]['exposure']) for i in g),
                 mjd=float(np.nanmean(mjds)),
                 sky=float(np.nanmedian([rows[i]['sky'] for i in g])),
                 note=f'median of {len(g)} exposure(s)')
        new_rows.append(r)
    out.flush()
    return out, new_rows


# ---------------------------------------------------------------------------
# Rendering
# ---------------------------------------------------------------------------

def _upscale(n: int, target: int = 480, cap: int = 8) -> int:
    return int(min(cap, max(1, math.ceil(target / max(n, 1)))))


def _scale_bar(arcsec_per_px: float, width_px: int):
    """(length px, label) of a round scale bar ~15 % of the frame width."""
    want = 0.15 * width_px * arcsec_per_px
    for v in (1, 2, 5, 10, 20, 30, 60, 120, 300, 600):
        if v >= want:
            break
    label = f'{v}"' if v < 60 else f"{v // 60}'"
    return v / arcsec_per_px, label


class FrameRenderer:
    """Annotated grayscale PNG frames, all the same size: title band (two
    lines), the image (row 0 at the bottom), and a timeline with one tick
    per frame and the current one marked."""

    def __init__(self, shape, *, title: str, times_h, cd, arcsec_per_px,
                 upscale: int, lo: float, hi: float, stretch: str):
        from roman_color import _pil_font
        self.ny, self.nx = shape
        self.u = upscale
        self.w, self.h = self.nx * upscale, self.ny * upscale
        self.fs = max(11, int(round(0.028 * max(self.w, 480))))
        self.font = _pil_font(self.fs)
        self.small = _pil_font(int(0.8 * self.fs))
        self.head = int(2.9 * self.fs)
        self.foot = int(2.6 * self.fs)
        self.title = title
        self.t = np.asarray(times_h, float)
        self.span = float(np.nanmax(self.t)) if len(self.t) else 0.0
        self.cd = cd
        self.lo, self.hi, self.stretch = lo, hi, stretch
        self.bar = _scale_bar(arcsec_per_px / upscale, self.w)

    def _fit(self, draw, text, font, max_w):
        """`font`, shrunk so `text` fits in `max_w` px."""
        from roman_color import _pil_font
        w = draw.textlength(text, font=font)
        return font if w <= max_w else _pil_font(font.size * max_w / w)

    def _gray(self, img):
        from roman_color import _asinh_scale
        img = fill_holes(img)
        g = (255 * _asinh_scale(img, self.lo, self.hi, self.stretch)
             + 0.5).astype(np.uint8)
        g[~np.isfinite(img)] = _BG
        g = np.flipud(g)
        if self.u > 1:
            g = np.repeat(np.repeat(g, self.u, axis=0), self.u, axis=1)
        return g

    def render(self, img, k: int, line2: str):
        from PIL import Image, ImageDraw

        from roman_mosaic import _compass
        W, H = self.w, self.head + self.h + self.foot
        im = Image.new('L', (W, H), _BG)
        im.paste(Image.fromarray(np.ascontiguousarray(self._gray(img)),
                                 mode='L'), (0, self.head))
        d = ImageDraw.Draw(im)
        fs = self.fs
        for text, font, y, fill in ((self.title, self.font, 0.3, 255),
                                    (line2, self.small, 1.5, 200)):
            d.text((0.4 * fs, y * fs), text, fill=fill,
                   font=self._fit(d, text, font, W - 0.8 * fs))
        # Compass (bottom left) and scale bar (bottom right) on the image.
        y_img1 = self.head + self.h
        if self.cd is not None:
            _compass(d, self.cd, 2.2 * fs, y_img1 - 2.2 * fs, 1.3 * fs,
                     int(0.8 * fs), fill=255)
        L, lab = self.bar
        x1 = W - 0.8 * fs
        y = y_img1 - 0.8 * fs
        d.line([(x1 - L, y), (x1, y)], fill=255, width=max(2, fs // 6))
        d.text((x1 - L / 2, y - 0.3 * fs), lab, fill=255, font=self.small,
               anchor='md')
        # Timeline: a tick per frame, the current one long and white.
        xa, xb = 0.8 * fs, W - 0.8 * fs
        ty = y_img1 + 1.0 * fs
        d.line([(xa, ty), (xb, ty)], fill=90, width=1)
        span = self.span if self.span > 0 else 1.0
        for t in self.t:
            if np.isfinite(t):
                x = xa + (xb - xa) * t / span
                d.line([(x, ty - 0.25 * fs), (x, ty)], fill=110, width=1)
        if np.isfinite(self.t[k]):
            x = xa + (xb - xa) * self.t[k] / span
            d.line([(x, ty - 0.7 * fs), (x, ty + 0.35 * fs)], fill=255,
                   width=max(2, fs // 6))
        d.text((xa, ty + 0.5 * fs), '0 h', fill=170, font=self.small)
        d.text((xb, ty + 0.5 * fs), f'{self.span:.1f} h', fill=170,
               font=self.small, anchor='ra')
        return im


def fill_holes(img, size=5, min_frac=0.2):
    """Display only: NaN pixels with enough finite neighbours take the
    mean of the finite pixels in a `size` box. Saturated star cores
    (DO_NOT_USE) and single bad pixels would otherwise show as black dots;
    big gaps (off the SCA, the guide-window box) stay empty but for a
    2-px rim."""
    from scipy.ndimage import uniform_filter
    bad = ~np.isfinite(img)
    if not bad.any():
        return img
    ok = (~bad).astype(np.float32)
    s = uniform_filter(np.where(bad, 0.0, img).astype(np.float32), size)
    n = uniform_filter(ok, size)
    with np.errstate(divide='ignore', invalid='ignore'):
        return np.where(bad & (n >= min_frac), s / n, img).astype(np.float32)


def _frame_lines(row, k, n, t_h, prefix=''):
    when = str(row.get('start_utc', ''))[:19].replace('T', ' ')
    exp = row.get('exposure', '')
    what = (f"visit {row['visit_id']} exp {exp}" if not row.get('n_combined')
            else f"visit {row['visit_id']} ({row['n_combined']} exp)")
    return f"{prefix}{when} UTC  (+{t_h:.2f} h)   {what}   frame {k + 1}/{n}"


def _ffmpeg():
    exe = shutil.which('ffmpeg')
    if exe:
        return exe
    try:
        import imageio_ffmpeg
        return imageio_ffmpeg.get_ffmpeg_exe()
    except Exception:
        return None


class _Writers:
    """GIF (and MP4 when ffmpeg exists) built from the PNG frames as they
    are rendered."""

    def __init__(self, base: str, fps: float, gif_width: int, mp4: bool):
        self.base, self.fps, self.gif_width = base, fps, gif_width
        self.gif = []
        self.proc = None
        self.mp4 = mp4 and _ffmpeg() is not None
        if mp4 and not self.mp4:
            _log("no ffmpeg on PATH (or imageio-ffmpeg); skipping the MP4")

    def add(self, im):
        from PIL import Image
        if self.gif_width and im.width > self.gif_width:
            h = int(round(im.height * self.gif_width / im.width))
            self.gif.append(im.resize((self.gif_width, h), Image.LANCZOS))
        else:
            self.gif.append(im.copy())
        if self.mp4:
            if self.proc is None:
                w, h = im.width + im.width % 2, im.height + im.height % 2
                self.size = (w, h)
                self.proc = subprocess.Popen(
                    [_ffmpeg(), '-y', '-loglevel', 'error', '-f', 'rawvideo',
                     '-pix_fmt', 'gray', '-s', f'{w}x{h}', '-r', f'{self.fps:g}',
                     '-i', '-', '-c:v', 'libx264', '-pix_fmt', 'yuv420p',
                     '-crf', '18', self.base + '.mp4'], stdin=subprocess.PIPE)
            frame = Image.new('L', self.size, _BG)
            frame.paste(im, (0, 0))
            self.proc.stdin.write(frame.tobytes())

    def close(self):
        out = []
        if self.gif:
            self.gif[0].save(self.base + '.gif', save_all=True,
                             append_images=self.gif[1:], loop=0,
                             duration=int(round(1000.0 / self.fps)),
                             optimize=False)
            out.append(self.base + '.gif')
            self.gif = []
        if self.proc is not None:
            self.proc.stdin.close()
            if self.proc.wait() == 0:
                out.append(self.base + '.mp4')
            else:
                _log("ffmpeg failed; no MP4")
        return out


def _diff_limits(cube, use, median, sigma: float, n_sample: int = 25):
    """± sigma × the typical robust rms of (frame − median)."""
    from astropy.stats import sigma_clipped_stats
    idx = np.flatnonzero(use)
    idx = idx[np.linspace(0, len(idx) - 1, min(n_sample, len(idx))).astype(int)]
    rms = []
    for i in idx:
        d = (cube[i] - median).ravel()
        d = d[np.isfinite(d)]
        if d.size > 100:
            rms.append(sigma_clipped_stats(d[::max(1, d.size // 200_000)])[2])
    r = float(np.median(rms)) if rms else 1.0
    return -sigma * r, sigma * r, r


def render_movie(cube, rows, header, out_dir, label, *, title, display=None,
                 fps=10.0, gif_width=512, diff=True, diff_sigma=5.0,
                 mp4=True, png_frames=True):
    """PNG frames, GIF(s), MP4(s) and the HTML player. Returns paths."""
    from astropy.wcs import WCS
    n = cube.shape[0]
    use = np.array([r.get('status') == 'ok' for r in rows])
    if not use.any():
        raise RuntimeError("no frames with data")
    median = median_frame(cube, use)
    from roman_mosaic import _stretch
    lo, hi, med, rms = _stretch(median, display)
    stretch = (display or {}).get('stretch') or 'asinh'
    _log(f"stretch from the median frame: sky={med:.4g} rms={rms:.4g} → "
         f"[{lo:.4g}, {hi:.4g}] MJy/sr ({stretch})")
    mjd = np.array([r.get('mjd', _mjd(r.get('start_utc'))) for r in rows])
    t0 = np.nanmin(mjd[use])
    t_h = (mjd - t0) * 24.0
    for r, t in zip(rows, t_h):
        r['hours'] = round(float(t), 4) if np.isfinite(t) else np.nan
    w = WCS(header, relax=True, naxis=2)
    cd = w.pixel_scale_matrix
    arcsec_per_px = 3600.0 * math.sqrt(abs(np.linalg.det(cd)))
    keep = np.flatnonzero(use)
    up = _upscale(max(cube.shape[1], cube.shape[2]))
    paths = []
    kinds = [('', None)]
    if diff:
        dlo, dhi, drms = _diff_limits(cube, use, median, diff_sigma)
        _log(f"difference frames: rms {drms:.4g} MJy/sr, shown ±{diff_sigma:g}σ")
        kinds.append(('_diff', (dlo, dhi)))
    for suffix, dlim in kinds:
        if dlim is None:
            rnd = FrameRenderer(cube.shape[1:], title=title, times_h=t_h[keep],
                                cd=cd, arcsec_per_px=arcsec_per_px, upscale=up,
                                lo=lo, hi=hi, stretch=stretch)
        else:
            rnd = FrameRenderer(cube.shape[1:],
                                title=title + ' − median',
                                times_h=t_h[keep], cd=cd,
                                arcsec_per_px=arcsec_per_px, upscale=up,
                                lo=dlim[0], hi=dlim[1], stretch='linear')
        fdir = os.path.join(out_dir, 'frames' + suffix)
        if png_frames:
            os.makedirs(fdir, exist_ok=True)
        wr = _Writers(os.path.join(out_dir, label + suffix), fps, gif_width,
                      mp4)
        for k, i in enumerate(keep):
            img = cube[i] if dlim is None else cube[i] - median
            im = rnd.render(np.asarray(img), k,
                            _frame_lines(rows[i], k, len(keep), t_h[i]))
            if png_frames:
                name = f'frame_{k + 1:04d}.png'
                im.save(os.path.join(fdir, name))
                rows[i]['png' + suffix] = os.path.join('frames' + suffix, name)
            wr.add(im)
        paths += wr.close()
    return dict(paths=paths, median=median, lo=lo, hi=hi, t_h=t_h,
                diff=diff)


_HTML = """<!doctype html>
<html><head><meta charset="utf-8"><title>{title}</title>
<style>
body {{ background:#1a1a1a; color:#c3c2b7; font:14px sans-serif; margin:16px; }}
button, select {{ background:#333; color:#ddd; border:1px solid #555;
  padding:3px 9px; font-size:14px; }}
#s {{ width:min(70vw, 900px); vertical-align:middle; }}
img {{ display:block; margin-top:10px; max-width:100%; image-rendering:pixelated; }}
#info {{ font-family:monospace; margin-top:6px; white-space:pre; }}
</style></head><body>
<div><b>{title}</b></div>
<div style="margin-top:8px">
<button id="play">&#9654;</button>
<button id="prev">&#8592;</button><button id="next">&#8594;</button>
<input type="range" id="s" min="0" max="{last}" value="0">
<select id="fps">{fps_opts}</select>
{diff_toggle}
</div>
<div id="info"></div>
<img id="im" alt="frame">
<script>
const F = {frames};
let k = 0, timer = null;
const s = document.getElementById('s'), im = document.getElementById('im'),
      info = document.getElementById('info'), fps = document.getElementById('fps'),
      dt = document.getElementById('diff');
const cache = new Map();
function src(i) {{ return (dt && dt.checked) ? F[i].diff : F[i].png; }}
function pre(i) {{ const u = src(i); if (!cache.has(u)) {{ const x = new Image(); x.src = u; cache.set(u, x); }} }}
function show(i) {{
  k = (i + F.length) % F.length; s.value = k; im.src = src(k);
  const f = F[k];
  info.textContent = `frame ${{k + 1}}/${{F.length}}  ${{f.t}}  +${{f.h.toFixed(3)}} h  ` +
    `visit ${{f.v}} exp ${{f.e}}  sky ${{f.sky}}  shift (${{f.dx}}, ${{f.dy}}) px`;
  for (let j = 1; j <= 5; j++) pre((k + j) % F.length);
}}
function play() {{
  if (timer) {{ clearInterval(timer); timer = null; playBtn.innerHTML = '&#9654;'; return; }}
  timer = setInterval(() => show(k + 1), 1000 / fps.value); playBtn.innerHTML = '&#10074;&#10074;';
}}
const playBtn = document.getElementById('play');
playBtn.onclick = play;
document.getElementById('prev').onclick = () => show(k - 1);
document.getElementById('next').onclick = () => show(k + 1);
s.oninput = () => show(+s.value);
fps.onchange = () => {{ if (timer) {{ play(); play(); }} }};
if (dt) dt.onchange = () => show(k);
document.onkeydown = e => {{
  if (e.key === 'ArrowLeft') show(k - 1);
  else if (e.key === 'ArrowRight') show(k + 1);
  else if (e.key === ' ') {{ e.preventDefault(); play(); }}
}};
show(0);
</script></body></html>
"""


def write_html(path, rows, title, fps, diff):
    def num(v, fmt):
        try:
            v = float(v)
        except (TypeError, ValueError):
            return '-'
        return format(v, fmt) if np.isfinite(v) else '-'

    frames = []
    for r in rows:
        if 'png' not in r:
            continue
        frames.append(dict(png=r['png'], diff=r.get('png_diff', ''),
                           t=str(r.get('start_utc', ''))[:19],
                           h=float(r.get('hours', 0.0)), v=r['visit_id'],
                           e=str(r.get('exposure', '')),
                           sky=num(r.get('sky'), '.4g'),
                           dx=num(r.get('dx_fit'), '+.2f'),
                           dy=num(r.get('dy_fit'), '+.2f')))
    opts = ''.join(f'<option value="{v}"{" selected" if v == fps else ""}>'
                   f'{v:g} fps</option>' for v in sorted({2, 5, 10, 20, 40, fps}))
    toggle = ('<label><input type="checkbox" id="diff"> minus median frame'
              '</label>' if diff else '')
    with open(path, 'w') as f:
        f.write(_HTML.format(title=title, last=len(frames) - 1, fps_opts=opts,
                             diff_toggle=toggle, frames=json.dumps(frames)))
    return path


# ---------------------------------------------------------------------------
# Writing
# ---------------------------------------------------------------------------

_CSV_COLS = ('frame', 'visit_id', 'exposure', 'filter', 'start_utc', 'mjd',
             'hours', 'status', 'coverage', 'sky', 'photmjsr', 'registered',
             'n_tiles', 'dx_fit', 'dy_fit', 'dx_post', 'dy_post',
             'n_combined', 'note', 'png', 'png_diff')


def write_csv(path, rows):
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=_CSV_COLS, extrasaction='ignore')
        w.writeheader()
        for r in rows:
            w.writerow({k: ('' if v is None or (isinstance(v, float)
                                                and not np.isfinite(v)) else v)
                        for k, v in r.items()})
    return path


def write_cube(path, cube, rows, header, median, *, extra=()):
    """Frames with data (time order) + MEDIAN + FRAMES table, written one
    frame at a time."""
    from astropy.table import Table
    keep = [i for i, r in enumerate(rows) if r.get('status') == 'ok']
    _, ny, nx = cube.shape
    hdr = fits.Header()
    hdr['SIMPLE'] = True
    hdr['BITPIX'] = -32
    hdr['NAXIS'] = 3
    hdr['NAXIS1'] = nx
    hdr['NAXIS2'] = ny
    hdr['NAXIS3'] = len(keep)
    hdr['EXTEND'] = True
    hdr['WCSAXES'] = 2
    skip = ('', 'WCSAXES', 'EXTNAME', 'SIMPLE', 'BITPIX', 'EXTEND')
    for card in header.cards:
        if card.keyword not in hdr and card.keyword not in skip:
            hdr.append(card)
    hdr['BUNIT'] = 'MJy/sr'
    for k, v, c in extra:
        hdr[k] = (v, c)
    hdr['COMMENT'] = 'Plane k = row k of the FRAMES table (time order).'
    shdu = fits.StreamingHDU(path, hdr)
    for i in keep:
        shdu.write(np.ascontiguousarray(cube[i], dtype='>f4'))
    shdu.close()
    tab = Table(rows=[[r.get(k) if r.get(k) is not None else '' for k in
                       ('visit_id', 'exposure', 'filter', 'start_utc')]
                      + [float(r.get(k, np.nan)) for k in
                         ('mjd', 'hours', 'sky', 'dx_fit', 'dy_fit')]
                      for r in (rows[i] for i in keep)],
                names=('visit_id', 'exposure', 'filter', 'start_utc', 'mjd',
                       'hours', 'sky', 'dx_fit', 'dy_fit'),
                dtype=(str, str, str, str, float, float, float, float, float))
    mh = fits.ImageHDU(median, name='MEDIAN')
    for card in header.cards:
        if card.keyword not in mh.header and card.keyword not in skip:
            mh.header.append(card)
    with fits.open(path, mode='append') as hdul:
        hdul.append(mh)
        hdul.append(fits.BinTableHDU(tab, name='FRAMES'))
    return path


def make_movie(exps, missions, sca, out_dir, label, *, mode='sky', box=None,
               near=None, radius_arcmin=None, bin_='auto',
               max_side=DEFAULT_MAX_SIDE, ref_index=0, register=True,
               max_shift=20.0, sky='match', combine_by='exposure',
               workers=2, fps=10.0, gif_width=512, diff=True,
               diff_sigma=5.0, mp4=True, display=None, scratch_dir=None,
               title_prefix=''):
    os.makedirs(out_dir, exist_ok=True)
    exps = sort_by_time(exps)
    scratch = tempfile.mkdtemp(prefix='roman_movie_', dir=scratch_dir)
    try:
        b = build_cube(exps, missions, sca, scratch=scratch, mode=mode,
                       box=box, near=near, radius_arcmin=radius_arcmin,
                       bin_=bin_, max_side=max_side, ref_index=ref_index,
                       register=register, max_shift=max_shift, sky=sky,
                       workers=workers)
        cube, rows = b['cube'], b['rows']
        for r in rows:
            r['mjd'] = _mjd(r.get('start_utc'))
        if combine_by != 'exposure':
            cube, rows = combine(cube, rows, exps, combine_by, scratch)
        for k, r in enumerate(rows, start=1):
            r['frame'] = k
        n_ok = sum(r.get('status') == 'ok' for r in rows)
        filt = sorted({r.get('filter') or '?' for r in rows
                       if r.get('status') == 'ok'})
        reg = b['region']
        title = (f"{title_prefix}WFI{sca:02d} {'+'.join(filt)}  "
                 f"{mode} frame, box x {reg.x0}-{reg.x0 + reg.nx} "
                 f"y {reg.y0}-{reg.y0 + reg.ny}"
                 + (f", bin {b['bin']}" if b['bin'] > 1 else '')
                 + (f", per {combine_by}" if combine_by != 'exposure' else ''))
        out = render_movie(cube, rows, b['header'], out_dir, label,
                           title=title, display=display, fps=fps,
                           gif_width=gif_width, diff=diff,
                           diff_sigma=diff_sigma, mp4=mp4)
        extra = [('SCA', sca, 'detector'), ('FRAMEMOD', mode, 'sky or detector'),
                 ('SKYMODE', sky, 'match: per-frame sky set to the reference'),
                 ('COMBINE', combine_by, 'frames are exposures/visits/obs')]
        cube_path = write_cube(os.path.join(out_dir, f'{label}_cube.fits'),
                               cube, rows, b['header'], out['median'],
                               extra=extra)
        csv_path = write_csv(os.path.join(out_dir, f'{label}_frames.csv'), rows)
        html = write_html(os.path.join(out_dir, f'{label}.html'), rows,
                          title, fps, diff)
        for p in [cube_path, csv_path, html] + out['paths']:
            _log(f"wrote {p}")
        return dict(label=label, n_frames=n_ok, n_selected=len(exps),
                    minutes=b['minutes'], out_dir=out_dir,
                    n_registered=sum(bool(r.get('registered')) for r in rows))
    finally:
        shutil.rmtree(scratch, ignore_errors=True)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def _cli():
    import argparse
    import warnings
    warnings.filterwarnings('ignore')

    from roman_fits import _phot_output_root, _resolve_exposure_keys
    from roman_mast import add_list_data_args, list_data_from_args, print_summary

    p = argparse.ArgumentParser(
        description="Time-series movie of one SCA (or a box on it) through "
                    "every selected exposure, straight from MAST.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""\
One frame per exposure (or per visit with --combine visit), in time order.
--frame sky (default) resamples every exposure onto the reference exposure's
SCA pixels and registers it, so the sky stays still; --frame detector shows
the same detector pixels as calibrated (hot pixels, persistence stay still).

    <out-dir>/<label>/
        <label>.gif, <label>_diff.gif  movie, and minus the median frame
        <label>.html                   player (slider, play, speed, diff)
        <label>_cube.fits              frames + MEDIAN + FRAMES table
        <label>_frames.csv             time, visit, sky, registration
        frames/, frames_diff/          annotated PNG per frame

Default <out-dir>: roman-phot's output root + <program>/movies/.

Examples:
  # What would go in (time order), nothing streamed
  roman-movie --program 1055 --sca 2 --filter F146 --list

  # Whole SCA 2, binned to <= 1024 px, every F146 exposure
  roman-movie --program 1055 --sca 2 --filter F146

  # A 1' box at full resolution, one frame per visit
  roman-movie --program 1055 --sca 2 --filter F146 \\
      --near 250.40 36.50 --radius 0.5 --combine visit

  # Detector pixels as they are (hot pixels, persistence), pixel box
  roman-movie --program 1055 --sca 2 --filter F146 --frame detector \\
      --box 1000 1512 2000 2512
""")
    add_list_data_args(p)
    p.add_argument('--sca', type=int, required=True,
                   help='The detector (1-18).')
    p.add_argument('--exposures', default=None,
                   help="Filename exposure numbers to keep ('1', '1-4'); "
                        "default all.")
    p.add_argument('--every', type=int, default=1, metavar='K',
                   help='Keep every K-th exposure (time order). Default 1.')
    p.add_argument('--max-frames', type=int, default=None, metavar='N',
                   help='Keep only the first N exposures (after --every).')
    p.add_argument('--frame', choices=('sky', 'detector'), default='sky',
                   help="'sky' (default): resample + register onto the "
                        "reference exposure's pixels; 'detector': the same "
                        "detector pixels, nothing resampled or masked.")
    p.add_argument('--ref', type=int, default=1, metavar='K',
                   help='Reference frame (1-based, time order): its SCA '
                        'pixels are the grid and the registration target. '
                        'Default 1.')
    p.add_argument('--box', nargs=4, type=float, default=None,
                   metavar=('X0', 'X1', 'Y0', 'Y1'),
                   help='Box in reference-SCA pixels (0-based, end '
                        'exclusive). Default: the whole SCA.')
    p.add_argument('--near', nargs=2, type=float, default=None,
                   metavar=('RA', 'DEC'),
                   help='Box centred on this position (deg).')
    p.add_argument('--radius', type=float, default=None, metavar='ARCMIN',
                   help=f'--near: half-width of the box (default '
                        f'{DEFAULT_HALF_WIDTH_PX} px = '
                        f'{DEFAULT_HALF_WIDTH_PX * PIXEL_SCALE_ARCSEC / 60:.2f}\').')
    p.add_argument('--bin', default='auto',
                   help="Block-average factor; 'auto' (default) keeps frames "
                        f"under --max-side.")
    p.add_argument('--max-side', type=int, default=DEFAULT_MAX_SIDE,
                   help=f'--bin auto: largest frame side (default '
                        f'{DEFAULT_MAX_SIDE}).')
    p.add_argument('--combine', choices=('exposure', 'visit', 'observation'),
                   default='exposure',
                   help='One frame per exposure (default), or the median of '
                        'each visit / observation.')
    p.add_argument('--sky', choices=('match', 'keep'), default='match',
                   help="'match' (default): each frame's sigma-clipped median "
                        "set to the reference frame's; 'keep': as calibrated.")
    p.add_argument('--no-register', action='store_true',
                   help='--frame sky: trust the WCS (default: phase-correlate '
                        'each frame against the reference).')
    p.add_argument('--max-shift', type=float, default=20.0, metavar='PX',
                   help='Largest registration correction accepted '
                        '(default 20 px).')
    p.add_argument('--fps', type=float, default=10.0,
                   help='Frames per second (GIF/MP4/player; default 10).')
    p.add_argument('--gif-width', type=int, default=512,
                   help='Resize GIF frames to this width (default 512; 0 = '
                        'as rendered).')
    p.add_argument('--no-diff', action='store_true',
                   help='Skip the minus-median-frame movie.')
    p.add_argument('--diff-sigma', type=float, default=5.0,
                   help='Difference frames shown at ±K × their rms '
                        '(default 5).')
    p.add_argument('--no-mp4', action='store_true',
                   help='Skip the MP4 even if ffmpeg is available.')
    disp = p.add_argument_group(
        'display (as roman-mosaic; limits from the median frame, the same '
        'for every frame)')
    disp.add_argument('--stretch', default='asinh',
                      choices=('asinh', 'sqrt', 'log', 'linear'))
    disp.add_argument('--lo-sigma', type=float, default=-1.0, metavar='K')
    disp.add_argument('--hi-pct', type=float, default=99.5, metavar='P')
    disp.add_argument('--hi-sigma', type=float, default=50.0, metavar='K')
    disp.add_argument('--lo', type=float, default=None, metavar='V')
    disp.add_argument('--hi', type=float, default=None, metavar='V')
    p.add_argument('--workers', type=int, default=2,
                   help='Exposures downloading at once (default 2, '
                        '~0.3 GB each).')
    p.add_argument('--out-dir', default=None,
                   help="Root for the movie folder (default: roman-phot's "
                        "output root + <program>/movies/).")
    p.add_argument('--scratch-dir', default=None,
                   help='Where the frame cube memmap goes (default TMPDIR).')
    p.add_argument('--list', action='store_true',
                   help='Show the frames (time order), stream nothing.')
    p.add_argument('--max-rows', type=int, default=50)
    args = p.parse_args()

    if args.detector is not None:
        p.error('use --sca for the detector')
    if not 1 <= args.sca <= 18:
        p.error('--sca must be 1-18')
    if args.box is not None and args.near is not None:
        p.error('--box and --near are exclusive')
    bin_arg = str(args.bin).strip().lower()
    if bin_arg != 'auto' and not (bin_arg.isdigit() and int(bin_arg) >= 1):
        p.error(f"--bin must be 'auto' or a positive integer, got {args.bin!r}")
    args.detector = str(args.sca)
    args.sca_only = True
    res = list_data_from_args(args)
    if res.n_exposures == 0:
        print_summary(res, max_rows=args.max_rows)
        print("\nNo exposures match — nothing to film.")
        return
    try:
        indices = _resolve_exposure_keys(res, args.exposures)
    except ValueError as e:
        p.error(str(e))
    exps = [e for e in sort_by_time(res.select(i) for i in indices)
            if args.sca in [int(s) for s in e.scas]]
    exps = exps[::max(1, args.every)]
    if args.max_frames:
        exps = exps[:args.max_frames]
    if not exps:
        print(f"No selected exposure has SCA {args.sca}.")
        return
    if not 1 <= args.ref <= len(exps):
        p.error(f'--ref must be 1-{len(exps)}')
    filters = sorted({e.optical_element or '?' for e in exps})
    if len(filters) > 1:
        _log(f"WARNING: {len(exps)} exposures span {filters}; one stretch "
             f"for all (pick one with --filter)")

    if args.list:
        print_summary(res, max_rows=args.max_rows)
        ref = exps[args.ref - 1]
        print(f"\nroman-movie: {len(exps)} frame(s) of WFI{args.sca:02d}, "
              f"time order (offsets from frame {args.ref}):")
        for k, e in enumerate(exps, start=1):
            off = pointing_offset(e, ref)
            where = ('pointing unknown' if off is None else
                     f'dx={off[0]:+8.1f}" dy={off[1]:+8.1f}" dPA={off[3]:+.3f}°')
            print(f"  {k:4d}. {str(e.exposure_start_time)[:19]}  {e.visit_id} "
                  f"exp {int(e.exposure):04d} {e.optical_element or '?'}  {where}")
        return

    first = exps[0]
    program = (f'{first.program:05d}' if first.program is not None
               else first.visit_id[:5])
    tag = ('sca' if args.box is None and args.near is None else
           'box{:g}-{:g}x{:g}-{:g}'.format(*args.box) if args.box is not None
           else f'near{args.near[0]:.4f}{args.near[1]:+.4f}')
    label = (f"{program}_wfi{args.sca:02d}_{'+'.join(filters)}_{args.frame}_"
             f"{tag}" + (f'_{args.combine}' if args.combine != 'exposure'
                         else '') + f"_n{len(exps):03d}")
    root = args.out_dir or os.path.join(_phot_output_root(quiet=True),
                                        program, 'movies')
    out_dir = os.path.join(root, label)
    display = dict(stretch=args.stretch, lo_sigma=args.lo_sigma,
                   hi_pct=args.hi_pct, hi_sigma=args.hi_sigma or None,
                   lo=args.lo, hi=args.hi)
    s = make_movie(
        exps, res.missions, args.sca, out_dir, label, mode=args.frame,
        box=args.box, near=args.near, radius_arcmin=args.radius, bin_=bin_arg,
        max_side=args.max_side, ref_index=args.ref - 1,
        register=not args.no_register, max_shift=args.max_shift, sky=args.sky,
        combine_by=args.combine, workers=args.workers, fps=args.fps,
        gif_width=args.gif_width, diff=not args.no_diff,
        diff_sigma=args.diff_sigma, mp4=not args.no_mp4, display=display,
        scratch_dir=args.scratch_dir, title_prefix=f'{program} ')
    print(f"{s['label']}: {s['n_frames']}/{s['n_selected']} frames "
          f"({s['n_registered']} registered), {s['minutes']:.1f} min "
          f"streaming → {s['out_dir']}")


main = _cli

if __name__ == '__main__':
    _cli()
