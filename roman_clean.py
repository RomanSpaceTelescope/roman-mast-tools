#!/usr/bin/env python
"""Cosmetic clean-up of L2 SCAs for images people look at (issue #218).

Two steps, run on each L2 SCA as it is streamed, before anything is
resampled, so every image tool gets them through one switch (`--clean`):

Bad pixels (step `badpix`). Pixels the DQ array misses become NaN +
DO_NOT_USE, which the stack and mosaic code already drops, so a dither fills
them:

* negative or absurdly bright pixels. A pixel below zero counts only when it
  is also `neg_nsigma` x err below the sky: on a faint sky (1055 F158, sky
  0.37 DN/s, err 0.09) most negative pixels are noise, and cutting them
  would lift the sky.
* the guide window, from `meta.guide_star`. The L2 DQ box is 15 x 15 and
  1 px off the 16 x 16 block of near-zero pixels; the header offsets below
  reproduce that block (and WFI12's ghost of it).
* `DEFECT_CIRCLES`: round detector defects DQ does not flag.
* optional per-SCA masks (`--clean-mask DIR`, `badpixels_NN.fits[.gz]`, 1 =
  bad), from `roman-clean badmap`.

Saturated stars (step `desaturate`). Stars' saturated cores are a NaN centre
inside a ring of finite but wrong values (SATURATED pixels that kept one or
two resultants). Per group of SATURATED pixels, brightest first:

1. Defects are not stars: pixels that also carry DEAD/LOW_QE/HOT never start
   a group (defect clusters carry SATURATED too).
2. Fit flux, position and sky to the good pixels of a ring just outside the
   core plus a sky ring beyond it, using a PSF model. Weights include a
   fractional model error, so the bright inner ring does not take over.
3. If the fit is believable (positive, significant, small ring residual),
   every unusable pixel inside the ring takes the model, blending into the
   real data over `blend` px. Real pixels are kept everywhere else.
4. If not, or the core is too large for the model: a bright ring still means
   a star, and its core is filled flat at the ring's top level ('plateau';
   it displays as a white core rather than a hole). A faint ring means a
   defect, and nothing is touched ('skip').

Filled pixels lose their bad bits and get JUMP_DET, so in a stack they are
tie-breakers: a real measurement in any other exposure wins (`roman_stack`).
The star in the guide window is rebuilt the same way, inside the box only,
when the ring around the box shows one.

**These pixels are a model, not a measurement.** The step is off by default
and is meant for display. Do not measure photometry on a cleaned image.

PSF models (`--clean-psf`): 'crds' (default) = the CRDS EPSF reference for
the file's filter, SCA and date, downloaded once; a folder holding a
roman-epsf-lib library; or a folder of flo-format `epsf_F158.h5` files.

Method after `desaturate.py` and `badpixels.py` of Dario Fadda's flo
(https://github.com/darioflute/flo). flo is GPL and this repo is MIT, so no
flo code or data file is included here; this is a separate implementation
of the same ideas, and its fit, fill and star finding differ on purpose.

    # Before/after check of one SCA, no mosaic
    roman-clean apply --l2-dir l2/ --program 1055 --scas 9 --out-dir clean_1055

    # Per-SCA defect masks from many exposures of a field, then use them
    roman-clean badmap --l2-dir l2/ --program 1084 --scas 1 --out-dir masks
    roman-mosaic --program 1084 ... --clean --clean-mask masks

    # In the image tools
    roman-mosaic --program 1084 --filter F158 --clean
    roman-fits --program 1084 --stack --group-by dither --clean
    roman-color --blue F062 --green F106 --red F158 --sca 1 --clean ...
"""

import argparse
import csv
import os
import sys
import threading
import warnings
from dataclasses import dataclass

import numpy as np

import roman_cmdlog

SCA_SIZE = 4088

# Bits from roman_datamodels.dqflags.pixel.
DO_NOT_USE = 1
SATURATED = 2
JUMP_DET = 4
DEAD = 1024
HOT = 2048
LOW_QE = 8192
DEFECT_BITS = DEAD | HOT | LOW_QE

# Guide window: first pixel = header (xstart, ystart) + these (dx, dy); every
# third SCA has its own. The block is 16 px wide whether the header's stop
# says 15 or 16 more than its start (1084 exposures 3 and 4, same pixels).
# Checked on 1055 and 1084 L2 against the block of near-zero pixels (WFI02,
# 03, 06, 09 exact; WFI05 within 1 px).
GW_OFFSET = (-3, -5)
GW_OFFSET_3RD = (-5, -3)
GW_MIN_SIZE = 16
# Two more 16 x 16 GW_AFFECTED_DATA boxes sit near the corners of every L2
# SCA, at detector (x, y) = (4060, 12) and (12, 4060), never DO_NOT_USE. One
# of the two holds junk (+-300 to 6000 DN/s; (12, 4060) on SCAs 3, 6, ..., 18,
# (4060, 12) on the others) about 4 px off the flagged box, so both are
# masked, padded: [8:36] across, [4052:4088] along the far edge (1084 F129, all 18 SCAs;
# notes/gw_corner_blocks_1084_f129_2026-12-01.md).
GW_CORNER_BOXES = ((4052, 4088, 8, 36), (8, 36, 4052, 4088))   # x0, x1, y0, y1
GW_GHOST_SCA = 12
GW_GHOST_COLS = (2646, 2668)   # same columns in every exposure, the box's rows

# Round defects DQ does not flag: {sca: [(x, y, radius px), ...]}, 0-based L2
# pixels. Positions as measured by Dario Fadda for flo. Radii checked against
# the minimum of 12 dithered 1084 F158 exposures: flo gives two radii for two
# of these. SCA 5's third is 66 px (not 25: clean just outside 66); SCA 8's
# second is neither 16 nor 145: solid to ~32 px, then a sideways tail to ~80 px
# that is no circle, for `roman-clean badmap` to catch.
DEFECT_CIRCLES = {
    3: [(1663, 270, 23), (2047, 864, 35), (2369, 3404, 19)],
    5: [(2896, 2678, 23), (4033, 2771, 35), (3771, 2051, 66)],
    8: [(1766, 353, 16), (4027, 2134, 32)],
    13: [(2255, 3420, 46)],
    14: [(1526, 963, 36)],
    18: [(3231, 1291, 21)],
}

# The CRDS EPSF as it fits real stars. Hiding the cores of bright unsaturated
# stars and predicting them from the ring (F087, F146, F158; SCAs 3, 5, 6, 9):
# rot180 is best or tied on all four, and the bare model is too sharp (peak
# 1.35 x the real one; 0.9 x with this blur, in native px).
CRDS_ORIENT = 'rot180'
CRDS_BLUR = 0.45

STEPS = ('badpix', 'desaturate')
NO_PSF_ELEMENTS = ('GRISM', 'PRISM', 'DARK')   # no point-source PSF to fit


@dataclass
class CleanConfig:
    neg_nsigma: float = 5.0     # negative pixel: also this x err below the sky
    max_rate: float = 5e4       # DN/s, brighter is not real
    circles: bool = True        # use DEFECT_CIRCLES
    guide_window: bool = True   # mask the guide window
    gw_corners: bool = True     # mask the two GW corner blocks
    min_sat: int = 2            # SATURATED pixels in a group (1 = hot pixels)
    ring_gap: float = 1.5       # px from the core's edge to the fit ring
    ring_min: float = 5.0       # fit ring width, px, at least ...
    ring_frac: float = 0.4      # ... or this x its inner radius
    sky_width: float = 8.0      # px, sky ring beyond the fit ring
    model_frac: float = 0.1     # fractional model error in the weights
    fit_iter: int = 6           # Gauss-Newton steps
    clip: float = 4.0           # residual clip (neighbours, spikes)
    min_snr: float = 20.0       # flux / its error
    max_resid: float = 0.5      # ring median |data - model| / median model
    blend: float = 2.0          # px of model -> data taper outside the fill
    plateau_snr: float = 20.0   # ring level above sky, in sky sigma: a star
    gw_contrast: float = 1.5    # guide star: ring / sky level


def _log(msg):
    print(f'[roman_clean] {msg}', file=sys.stderr, flush=True)


# ---------------------------------------------------------------------------
# Bad pixels
# ---------------------------------------------------------------------------

def guide_window(guide_star, sca):
    """(x0, x1, y0, y1) of the guide window, slice ends exclusive, or None
    when `guide_star` (a mapping) has no window."""
    try:
        w = [int(guide_star[k]) for k in ('window_xstart', 'window_xstop',
                                          'window_ystart', 'window_ystop')]
    except (KeyError, TypeError, ValueError):
        return None
    off = GW_OFFSET_3RD if int(sca) % 3 == 0 else GW_OFFSET
    x0, y0 = w[0] + off[0], w[2] + off[1]
    x1 = x0 + max(w[1] - w[0], GW_MIN_SIZE)
    y1 = y0 + max(w[3] - w[2], GW_MIN_SIZE)
    if w[1] <= w[0] or w[3] <= w[2] or x1 <= 0 or y1 <= 0:
        return None
    return max(x0, 0), x1, max(y0, 0), y1


def gw_corner_mask(shape=(SCA_SIZE, SCA_SIZE)):
    """Boolean mask of GW_CORNER_BOXES (detector pixels; a smaller shape
    is taken as the array starting at detector (0, 0))."""
    mask = np.zeros(shape, bool)
    for x0, x1, y0, y1 in GW_CORNER_BOXES:
        mask[y0:y1, x0:x1] = True
    return mask


def circle_mask(sca, shape=(SCA_SIZE, SCA_SIZE)):
    """Boolean mask of the SCA's DEFECT_CIRCLES."""
    mask = np.zeros(shape, bool)
    for x, y, r in DEFECT_CIRCLES.get(int(sca), ()):
        ya, yb = max(y - r, 0), min(y + r + 1, shape[0])
        xa, xb = max(x - r, 0), min(x + r + 1, shape[1])
        if ya >= yb or xa >= xb:
            continue
        yy, xx = np.ogrid[ya:yb, xa:xb]
        mask[ya:yb, xa:xb] |= (xx - x) ** 2 + (yy - y) ** 2 <= r * r
    return mask


def bad_pixel_masks(data, dq, err, sca, guide_star=None, extra=None, cfg=None):
    """{name: boolean mask} of each bad-pixel class (not yet applied)."""
    cfg = cfg or CleanConfig()
    out = {}
    usable = (dq & DO_NOT_USE) == 0
    with np.errstate(invalid='ignore'):
        neg = data < 0
        if err is not None and cfg.neg_nsigma > 0:
            sky = float(np.nanmedian(data[::7, ::7]))
            e = np.asarray(err, np.float32)
            neg &= ~np.isfinite(e) | (sky - data > cfg.neg_nsigma * e)
        out['negative'] = neg & usable
        out['too_bright'] = (data > cfg.max_rate) & usable
    if cfg.guide_window:
        box = guide_window(guide_star, sca)
        if box is not None:
            x0, x1, y0, y1 = box
            m = np.zeros(data.shape, bool)
            m[y0:y1, x0:x1] = True
            if int(sca) == GW_GHOST_SCA:
                m[y0:y1, GW_GHOST_COLS[0]:GW_GHOST_COLS[1]] = True
            out['guide_window'] = m
    if cfg.gw_corners:
        m = gw_corner_mask(data.shape)
        if m.any():
            out['gw_corners'] = m
    if cfg.circles and int(sca) in DEFECT_CIRCLES:
        out['circles'] = circle_mask(sca, data.shape)
    if extra is not None:
        if extra.shape == data.shape:
            out['mask_file'] = extra
        else:
            _log(f'SCA {int(sca):02d}: mask {extra.shape} vs data {data.shape}; '
                 f'not used')
    return out


def read_mask(folder, sca):
    """Boolean mask from `folder`/badpixels_NN.fits[.gz], or None."""
    from astropy.io import fits
    for ext in ('.fits', '.fits.gz'):
        path = os.path.join(folder, f'badpixels_{int(sca):02d}{ext}')
        if os.path.exists(path):
            with fits.open(path) as hdul:
                return np.asarray(hdul[0].data) > 0
    return None


def remove_stripes(data):
    """In place: row medians, then column medians, out of `data`."""
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        data -= np.nanmedian(data, axis=1, keepdims=True)
        data -= np.nanmedian(data, axis=0, keepdims=True)
    return data


def defect_map(min_image, levels=((-0.05, 0.05, 100), (-0.035, 0.04, 1000)),
               nsigma=5.0):
    """Mask of the defects in a minimum image. `levels`: (lo, hi, n) keeps
    8-connected groups of more than n pixels outside lo..hi (DN/s). The
    minimum over dithered exposures removes the sky's sources, so what stays
    off the median sits on the detector; the size cut leaves single pixels
    to the DQ array. The limits are never tighter than `nsigma` x the image's
    own scatter: fixed limits suit a quiet minimum of many exposures, and on
    4 exposures of 1055 F146 the noise alone crossed them on 84 % of the
    SCA."""
    from scipy import ndimage
    v = min_image - np.nanmedian(min_image)
    sigma = 1.4826 * float(np.nanmedian(np.abs(v[::5, ::5])))
    floor = nsigma * sigma
    mask = np.zeros(v.shape, bool)
    with np.errstate(invalid='ignore'):
        for lo, hi, n in levels:
            off = (v < min(lo, -floor)) | (v > max(hi, floor))
            lab, _ = ndimage.label(off, structure=np.ones((3, 3), bool))
            sizes = np.bincount(lab.ravel())
            sizes[0] = 0
            mask |= (sizes > n)[lab]
    return mask


# ---------------------------------------------------------------------------
# PSF models
# ---------------------------------------------------------------------------

class PsfModel:
    """A grid of zone PSFs (`roman_epsf_lib.EPSFGrid`) ready for many small
    evaluations: spline coefficients are computed once, not per call."""

    def __init__(self, grid, name=''):
        from scipy.ndimage import spline_filter
        self.name = name
        self.grid = grid
        self.half = int(grid.half)
        self.os = int(grid.oversampling)
        self.coef = [spline_filter(np.asarray(a, np.float64), order=3)
                     for a in grid.cube]
        self.c = (grid.cube.shape[-1] - 1) / 2.0

    def __call__(self, x, y, dx, dy):
        """PSF for a star at detector (x, y), at offsets dx, dy from it.
        Unit total flux; 0 beyond the model."""
        from scipy.ndimage import map_coordinates
        w = self.grid.weights([x], [y])[0]
        pts = [self.c + dy * self.os, self.c + dx * self.os]
        out = np.zeros(np.shape(dx))
        for k in np.flatnonzero(w):
            out += w[k] * map_coordinates(self.coef[k], pts, order=3,
                                          prefilter=False, mode='constant')
        return out


def flo_grid(path, sca):
    """EPSFGrid from a flo `epsf_F*.h5` file: 9 sampled PSFs per detector at
    x10, not pixel-integrated, on a 3 x 3 grid of the 4096 px frame."""
    import h5py
    from scipy.ndimage import convolve1d
    from roman_epsf_lib import EPSFGrid
    with h5py.File(path, 'r') as f:
        cube = np.asarray(f[f'WFI{int(sca):02d}'][:], float)
    oversampling = 10
    ker = np.r_[0.5, np.ones(oversampling - 1), 0.5] / oversampling
    cube = convolve1d(convolve1d(cube, ker, axis=1), ker, axis=2)
    cube *= oversampling ** 2 / cube.sum(axis=(1, 2), keepdims=True)
    grid = EPSFGrid(cube, oversampling, SCA_SIZE, SCA_SIZE, path=path)
    grid.xn = grid.yn = np.array([0.0, 2043.5, 4087.0])
    return grid


class PsfBank:
    """PSF models by (filter, SCA), loaded once and shared between threads.

    `source`: 'crds', a roman-epsf-lib folder, or a folder of flo-format
    `epsf_{filter}.h5` files. Returns None when it has no model; the caller
    then falls back to plateau fills."""

    def __init__(self, source='crds', *, orient=CRDS_ORIENT, blur=CRDS_BLUR, cache=None):
        self.source = source
        self.orient = orient
        self.blur = blur
        self.cache = cache or os.environ.get('ROMAN_CLEAN_CACHE') or os.path.expanduser(
            '~/.cache/roman-clean')
        self._models = {}
        self._locks = {}
        self._lock = threading.Lock()

    def _load(self, filter_name, sca, start_time):
        from roman_epsf_lib import epsf_path, load_grid
        if self.source != 'crds':
            flo = os.path.join(self.source, f'epsf_{filter_name}.h5')
            if os.path.exists(flo):
                return flo_grid(flo, sca)
            return load_grid(self.source, filter_name, sca)
        from roman_epsf_compare import crds_library
        lib = os.path.join(self.cache, f'crds_{self.orient}_{self.blur:g}')
        if not os.path.exists(epsf_path(lib, filter_name, sca)):
            _log(f'{filter_name} SCA {sca:02d}: fetching the CRDS EPSF reference '
                 f'(~180 MB per filter and SCA, first time only)')
            crds_library(lib, filter_name=filter_name, scas=[sca],
                         start_time=start_time, orient=self.orient, blur=self.blur,
                         size=85, quiet=True)
        return load_grid(lib, filter_name, sca)

    def get(self, filter_name, sca, start_time=None):
        key = (str(filter_name).upper(), int(sca))
        with self._lock:
            if key in self._models:
                return self._models[key]
            lock = self._locks.setdefault(key, threading.Lock())
        with lock:
            if key in self._models:
                return self._models[key]
            model = None
            try:
                grid = self._load(key[0], key[1], start_time)
                if grid is not None:
                    model = PsfModel(grid, f'{self.source} {key[0]} SCA {key[1]:02d}')
            except Exception as e:
                _log(f'no PSF for {key[0]} SCA {key[1]:02d} from {self.source}: '
                     f'{type(e).__name__}: {e}')
            if model is None:
                _log(f'{key[0]} SCA {key[1]:02d}: no PSF model; saturated stars '
                     f'get plateau fills')
            self._models[key] = model
            return model


# ---------------------------------------------------------------------------
# Saturated stars
# ---------------------------------------------------------------------------

def find_cores(dq, min_sat=2):
    """Saturated groups as [(y, x, n, r_core)], largest first. Pixels with a
    defect bit do not count. Groups next to one 20 x bigger are pieces of its
    inner PSF, not stars, and are left out (the big star's disc covers them)."""
    from scipy import ndimage
    sat = ((dq & SATURATED) > 0) & ((dq & DEFECT_BITS) == 0)
    lab, n = ndimage.label(sat, structure=np.ones((3, 3), bool))
    if n == 0:
        return []
    sizes = np.bincount(lab.ravel())[1:]
    found = []
    for i, sl in enumerate(ndimage.find_objects(lab)):
        if sizes[i] < min_sat:
            continue
        ys, xs = np.nonzero(lab[sl] == i + 1)
        ys, xs = ys + sl[0].start, xs + sl[1].start
        y, x = float(ys.mean()), float(xs.mean())
        r = float(np.percentile(np.hypot(ys - y, xs - x), 98)) + 0.5
        found.append((y, x, int(sizes[i]), r))
    found.sort(key=lambda t: -t[2])
    kept = []
    for y, x, m, r in found:
        if not any(mb >= 20 * m and np.hypot(y - yb, x - xb) < 3 * rb + 10
                   for yb, xb, mb, rb in kept):
            kept.append((y, x, m, r))
    return kept


def _window(shape, y, x, half):
    ya, yb = max(int(y - half), 0), min(int(y + half) + 2, shape[0])
    xa, xb = max(int(x - half), 0), min(int(x + half) + 2, shape[1])
    return slice(ya, yb), slice(xa, xb)


def fit_ring(sub, ok, err, X, Y, x0, y0, psf, ring, sky, cfg, max_shift):
    """Flux, position and sky of a star from pixels outside its core.
    `sub`: image window, `X`, `Y`: its pixel coordinates, `ok`: usable,
    `ring`, `sky`: pixels of the fit and sky rings. Returns a dict, or None
    when too few pixels are left."""
    use = ok & (ring | sky)
    if ring[use].sum() < 12 or sky[use].sum() < 12:
        return None
    x, y = x0, y0
    d = sub[use].astype(float)
    px, py = X[use].astype(float), Y[use].astype(float)
    e = err[use].astype(float) if err is not None else np.full(d.size, np.nan)
    sky_sigma = 1.4826 * np.median(np.abs(sub[ok & sky] - np.median(sub[ok & sky])))
    bad_e = ~np.isfinite(e) | (e <= 0)
    e = np.where(bad_e, max(sky_sigma, 1e-6), e)
    keep = np.ones(d.size, bool)
    flux, b = 0.0, float(np.median(sub[ok & sky]))
    step = 0.1
    for it in range(cfg.fit_iter):
        p = psf(x, y, px - x, py - y)
        if it == 0:
            a = np.c_[p, np.ones_like(p)]
            sol = np.linalg.lstsq(a / e[:, None], d / e, rcond=None)[0]
            flux, b = float(sol[0]), float(sol[1])
            if flux <= 0:
                return None
        m = flux * p + b
        w = 1.0 / np.sqrt(e ** 2 + (cfg.model_frac * flux * p) ** 2)
        r = (d - m) * w
        s = max(1.4826 * np.median(np.abs(r[keep])), 1e-6)
        keep = np.abs(r) < cfg.clip * max(s, 1.0)
        if keep.sum() < 12:
            return None
        gx = (psf(x + step, y, px - x - step, py - y) - p) / step
        gy = (psf(x, y + step, px - x, py - y - step) - p) / step
        J = np.c_[p, np.ones_like(p), flux * gx, flux * gy] * w[:, None]
        delta = np.linalg.lstsq(J[keep], r[keep], rcond=None)[0]
        flux += delta[0]
        b += delta[1]
        x += float(np.clip(delta[2], -1, 1))
        y += float(np.clip(delta[3], -1, 1))
        if flux <= 0 or np.hypot(x - x0, y - y0) > max_shift:
            return None
    p = psf(x, y, px - x, py - y)
    m = flux * p + b
    w = 1.0 / np.sqrt(e ** 2 + (cfg.model_frac * flux * p) ** 2)
    inner = ring[use] & keep
    if inner.sum() < 8:
        return None
    resid = float(np.median(np.abs(d[inner] - m[inner]))
                  / max(np.median(flux * p[inner]), 1e-12))
    snr = float(flux * np.sqrt(np.sum((w[keep] * p[keep]) ** 2)))
    return dict(x=x, y=y, flux=flux, sky=b, snr=snr, resid=resid,
                sky_sigma=float(sky_sigma), n_fit=int(keep.sum()))


def _taper(fill, blend):
    """Weight 1 on `fill`, falling to 0 over `blend` px outside it."""
    from scipy.ndimage import distance_transform_edt
    if blend <= 0:
        return fill.astype(np.float32)
    t = np.clip(1.0 - (distance_transform_edt(~fill) - 1.0) / blend, 0.0, 1.0)
    return (t * t * (3.0 - 2.0 * t)).astype(np.float32)


def _rings(X, Y, x, y, r_in, r_out, r_sky):
    r = np.hypot(X - x, Y - y)
    return r, (r >= r_in) & (r < r_out), (r >= r_out) & (r < r_sky)


def _ring_radii(r_core, cfg):
    r_in = r_core + cfg.ring_gap
    r_out = r_in + max(cfg.ring_min, cfg.ring_frac * r_in)
    return r_in, r_out, r_out + cfg.sky_width


def _plateau(sub, ok, ring, background, cfg):
    """Fill level for a star the fit could not use, or None if the ring does
    not look like a star (defects carry SATURATED too). `background`: (sky,
    sigma) of the whole SCA: around a very bright star any local sky ring is
    still in its wings."""
    a = sub[ok & ring]
    if a.size < 8:
        return None
    sky, sigma = background
    if (float(np.median(a)) - sky) / max(sigma, 1e-6) < cfg.plateau_snr:
        return None
    return float(np.percentile(a, 99))


def _write_fill(data, dq, err, sl, fill, values, frac, sigma):
    """Put `values` on `fill` in window `sl`. Filled pixels stop being bad and
    become JUMP_DET, the tie-break class: real data wins in a stack."""
    sub = data[sl]
    sub[fill] = values[fill]
    dq[sl][fill] = (dq[sl][fill] & ~np.uint32(SATURATED | DO_NOT_USE | DEFECT_BITS)
                    ) | np.uint32(JUMP_DET)
    if err is not None:
        err[sl][fill] = np.hypot(frac * values[fill], sigma)


def desaturate_star(data, dq, err, usable, star, psf, cfg, filled, background):
    """Fill one saturated core. Returns the star's table row."""
    y0, x0, n, r_core = star
    r_in, r_out, r_sky = _ring_radii(r_core, cfg)
    row = dict(kind='star', x=round(x0, 2), y=round(y0, 2), n_sat=n,
               r_core=round(r_core, 2), method='skip', flux=np.nan, snr=np.nan,
               resid=np.nan, n_filled=0)
    sl = _window(data.shape, y0, x0, r_sky + 1)
    sub, ok = data[sl], usable[sl]
    Y, X = np.mgrid[sl]
    r, ring, sky = _rings(X, Y, x0, y0, r_in, r_out, r_sky)
    fit = None
    if psf is not None and r_out < psf.half - 1:
        e = None if err is None else err[sl]
        fit = fit_ring(sub, ok, e, X, Y, x0, y0, psf, ring, sky, cfg,
                       max_shift=r_core + 3.0)
    good = (fit is not None and fit['snr'] >= cfg.min_snr
            and fit['resid'] <= cfg.max_resid)
    fill = (r < r_in) & ~ok
    if not fill.any():
        return row
    if good:
        model = (fit['flux'] * psf(fit['x'], fit['y'], X - fit['x'], Y - fit['y'])
                 + fit['sky']).astype(np.float32)
        w = _taper(fill, cfg.blend)
        edge = ok & (w > 0) & ~fill
        sub[edge] = w[edge] * model[edge] + (1 - w[edge]) * sub[edge]
        _write_fill(data, dq, err, sl, fill, model, fit['resid'], fit['sky_sigma'])
        row.update(method='psf', x=round(fit['x'], 2), y=round(fit['y'], 2),
                   flux=fit['flux'], snr=round(fit['snr'], 1),
                   resid=round(fit['resid'], 3), n_filled=int(fill.sum()))
    else:
        level = _plateau(sub, ok, ring, background, cfg)
        if level is None:
            return row
        values = np.full(sub.shape, level, np.float32)
        _write_fill(data, dq, err, sl, fill, values, cfg.model_frac, 0.0)
        row.update(method='plateau', n_filled=int(fill.sum()))
    filled[sl] |= fill
    return row


def desaturate_guide_star(data, dq, err, usable, box, psf, cfg, filled):
    """Rebuild the guide star inside its window when the ring shows one.
    Returns a table row, or None if the box is left masked."""
    if psf is None:
        return None
    x0b, x1b, y0b, y1b = box
    x0, y0 = (x0b + x1b - 1) / 2.0, (y0b + y1b - 1) / 2.0
    r_core = np.hypot(x1b - x0b, y1b - y0b) / 2.0
    r_in, r_out, r_sky = _ring_radii(r_core, cfg)
    if r_out >= psf.half - 1:
        return None
    sl = _window(data.shape, y0, x0, r_sky + 1)
    sub, ok = data[sl], usable[sl]
    Y, X = np.mgrid[sl]
    r, ring, sky = _rings(X, Y, x0, y0, r_in, r_out, r_sky)
    a, b = sub[ok & ring], sub[ok & sky]
    if a.size < 12 or b.size < 12 or np.median(b) <= 0:
        return None
    if np.median(a) / np.median(b) < cfg.gw_contrast:
        return None
    e = None if err is None else err[sl]
    fit = fit_ring(sub, ok, e, X, Y, x0, y0, psf, ring, sky, cfg, max_shift=6.0)
    if fit is None or fit['snr'] < cfg.min_snr or fit['resid'] > cfg.max_resid:
        return None
    model = (fit['flux'] * psf(fit['x'], fit['y'], X - fit['x'], Y - fit['y'])
             + fit['sky']).astype(np.float32)
    fill = (X >= x0b) & (X < x1b) & (Y >= y0b) & (Y < y1b)
    _write_fill(data, dq, err, sl, fill, model, fit['resid'], fit['sky_sigma'])
    filled[sl] |= fill
    return dict(kind='guide', x=round(fit['x'], 2), y=round(fit['y'], 2), n_sat=0,
                r_core=round(float(r_core), 2), method='psf', flux=fit['flux'],
                snr=round(fit['snr'], 1), resid=round(fit['resid'], 3),
                n_filled=int(fill.sum()))


def clean_sca(data, dq, err=None, *, sca, guide_star=None, psf=None,
              steps=STEPS, mask=None, cfg=None):
    """Clean one L2 SCA in place. `data` float32 (DN/s), `dq` uint32, `err`
    or None, all writable. Returns (summary dict, star rows, filled mask)."""
    cfg = cfg or CleanConfig()
    info = {}
    masks = {}
    if 'badpix' in steps:
        masks = bad_pixel_masks(data, dq, err, sca, guide_star, mask, cfg)
        for name, m in masks.items():
            info[f'n_{name}'] = int(m.sum())
            data[m] = np.nan
            dq[m] |= np.uint32(DO_NOT_USE)
    filled = np.zeros(data.shape, bool)
    rows = []
    if 'desaturate' in steps:
        bad = (dq & np.uint32(SATURATED | DO_NOT_USE | DEFECT_BITS)) > 0
        usable = np.isfinite(data) & ~bad
        v = data[::7, ::7][usable[::7, ::7]]
        sky = float(np.median(v)) if v.size else 0.0
        background = (sky, 1.4826 * float(np.median(np.abs(v - sky))) if v.size else 0.0)
        for star in find_cores(dq, cfg.min_sat):
            rows.append(desaturate_star(data, dq, err, usable, star, psf, cfg, filled,
                                        background))
        box = guide_window(guide_star, sca) if cfg.guide_window else None
        if box is not None and 'guide_window' in masks:
            row = desaturate_guide_star(data, dq, err, usable, box, psf, cfg, filled)
            if row is not None:
                rows.append(row)
    for method in ('psf', 'plateau', 'skip'):
        info[f'n_star_{method}'] = sum(r['method'] == method for r in rows)
    info['n_filled'] = int(filled.sum())
    return info, rows, filled


def fill_holes(img, sigmas=(1.5, 6.0, 24.0)):
    """Copy of `img` with NaNs filled from their surroundings: normalized
    Gaussian smoothing, wider each round, for images with no other exposure
    to fill them (one exposure in roman-color)."""
    from scipy import ndimage
    out = np.array(img, dtype=np.float32)
    bad = ~np.isfinite(out)
    for i, s in enumerate(sigmas):
        if not bad.any():
            break
        pad = int(4 * s) + 2
        if i == 0:
            boxes = [(slice(0, out.shape[0]), slice(0, out.shape[1]))]
        else:
            boxes = ndimage.find_objects(ndimage.label(bad)[0])
        for sl in boxes:
            win = (slice(max(sl[0].start - pad, 0), sl[0].stop + pad),
                   slice(max(sl[1].start - pad, 0), sl[1].stop + pad))
            b = bad[win]
            good = (~b).astype(np.float32)
            num = ndimage.gaussian_filter(np.where(b, 0, out[win]), s, truncate=4.0)
            den = ndimage.gaussian_filter(good, s, truncate=4.0)
            ok = b & (den > 1e-3)
            out[win][ok] = num[ok] / den[ok]
            bad[win][ok] = False
    return out


# ---------------------------------------------------------------------------
# Hook for the streaming tools
# ---------------------------------------------------------------------------

def _meta(dm, *path):
    v = dm.meta
    for p in path:
        v = v[p] if isinstance(v, dict) else getattr(v, p)
    return v


def _put(dm, name, arr):
    """Write `arr` back, keeping the model's dtype (err can be float16)."""
    cur = getattr(dm, name)
    try:
        cur[...] = arr
    except (ValueError, TypeError):
        setattr(dm, name, arr.astype(cur.dtype))


class Cleaner:
    """`clean(dm, sca, filename)` cleans a streamed datamodel in place; pass
    it as `clean=` to `roman_fits._stream_one_sca` and friends. Thread-safe.
    Keeps per-file `stats` and per-star `stars` for the CSVs."""

    def __init__(self, steps=STEPS, psf='crds', mask_dir=None, cfg=None):
        self.steps = tuple(steps)
        self.cfg = cfg or CleanConfig()
        self.bank = PsfBank(psf) if 'desaturate' in self.steps else None
        self.psf = psf
        self.mask_dir = mask_dir
        self.stats = {}
        self.stars = []
        self._lock = threading.Lock()

    def describe(self) -> str:
        s = '+'.join(self.steps)
        if 'desaturate' in self.steps:
            s += f', PSF {self.psf}'
        if self.mask_dir:
            s += f', masks {self.mask_dir}'
        return s

    def __call__(self, dm, sca, filename=None, dumo=False):
        name = os.path.basename(str(filename or ''))
        try:
            info, rows = self._clean(dm, sca, dumo)
        except Exception as e:
            # Display step: an SCA that can't be cleaned stays as it is.
            _log(f'WARNING: SCA {int(sca):02d} {name}: not cleaned '
                 f'({type(e).__name__}: {e})')
            info, rows = dict(error=f'{type(e).__name__}: {e}'), []
        info = dict(file=name, sca=int(sca), **info)
        with self._lock:
            self.stats[name] = info
            self.stars.extend(dict(file=name, sca=int(sca), **r) for r in rows)
        return info

    def _clean(self, dm, sca, dumo):
        data = np.array(dm.data[...], dtype=np.float32)
        dq = np.array(dm.dq[...], dtype=np.uint32)
        try:
            err = np.array(dm.err[...], dtype=np.float32)
        except (AttributeError, KeyError):
            err = None
        try:
            gs = _meta(dm, 'guide_star')
        except (AttributeError, KeyError):
            gs = None
        steps = self.steps
        element = str(_meta(dm, 'instrument', 'optical_element')).upper()
        psf = None
        if 'desaturate' in steps:
            if element in NO_PSF_ELEMENTS:
                steps = tuple(s for s in steps if s != 'desaturate')
            else:
                psf = self.bank.get(element, sca, _meta(dm, 'exposure', 'start_time'))
        mask = read_mask(self.mask_dir, sca) if self.mask_dir else None
        if self.mask_dir and mask is None:
            _log(f'SCA {int(sca):02d}: no badpixels_{int(sca):02d}.fits[.gz] in '
                 f'{self.mask_dir}')
        info, rows, filled = clean_sca(data, dq, err, sca=sca, guide_star=gs, psf=psf,
                                       steps=steps, mask=mask, cfg=self.cfg)
        _put(dm, 'data', data)
        _put(dm, 'dq', dq)
        if err is not None:
            _put(dm, 'err', err)
        if dumo and getattr(dm, 'dumo', None) is not None and filled.any():
            # roman_dumo keeps dumo on JUMP_DET pixels: not on a model.
            d = np.array(dm.dumo[...])
            d[filled] = 0
            _put(dm, 'dumo', d)
        return info, rows

    def row_for(self, exp, sca) -> dict:
        """Columns for mosaic_inputs.csv."""
        try:
            name = os.path.basename(str(exp.filenames[list(exp.scas).index(sca)]))
        except (ValueError, AttributeError):
            return {}
        info = self.stats.get(name) or {}
        n_bad = sum(v for k, v in info.items() if k in (
            'n_negative', 'n_too_bright', 'n_guide_window', 'n_gw_corners', 'n_circles', 'n_mask_file'))
        return dict(clean_bad=n_bad, clean_psf=info.get('n_star_psf', 0),
                    clean_plateau=info.get('n_star_plateau', 0),
                    clean_filled=info.get('n_filled', 0))

    def write_csv(self, out_dir):
        """clean_scas.csv and clean_stars.csv in `out_dir`, then start over:
        one Cleaner serves every group of a run, each with its own folder."""
        os.makedirs(out_dir, exist_ok=True)
        with self._lock:
            stats, stars = list(self.stats.values()), self.stars
            self.stats, self.stars = {}, []
        _write_rows(os.path.join(out_dir, 'clean_scas.csv'), stats)
        _write_rows(os.path.join(out_dir, 'clean_stars.csv'), stars)


def _write_rows(path, rows):
    keys = []
    for r in rows:
        keys += [k for k in r if k not in keys]
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys or ['file'])
        w.writeheader()
        w.writerows(rows)


def add_clean_args(p, default=False):
    """--clean and its options, shared by the image tools. `default=True`
    (roman-mosaic) turns it on unless --no-clean."""
    g = p.add_argument_group('cosmetic clean-up (roman_clean; display only)')
    g.add_argument('--clean', action=argparse.BooleanOptionalAction, default=default,
                   help='Clean each L2 SCA first: mask bad pixels the DQ array misses '
                        '(guide window, defects, negative pixels) and fill saturated '
                        'star cores from a PSF. Filled pixels are a model: for images '
                        'to look at, not to measure.'
                        + (' On by default here; --no-clean turns it off.' if default else ''))
    g.add_argument('--clean-steps', default=','.join(STEPS), metavar='STEPS',
                   help=f"--clean: comma-separated, of {', '.join(STEPS)} (default both)")
    g.add_argument('--clean-psf', default='crds', metavar='SOURCE',
                   help="--clean: PSF for saturated stars: 'crds' (default), a "
                        'roman-epsf-lib folder, or a folder of flo epsf_F*.h5 files')
    g.add_argument('--clean-mask', default=None, metavar='DIR',
                   help='--clean: also mask badpixels_NN.fits[.gz] from this folder '
                        '(roman-clean badmap)')


def cleaner_from_args(args, error=None):
    """A Cleaner from `add_clean_args` flags, or None without --clean."""
    if not args.clean:
        return None
    steps = tuple(s.strip() for s in args.clean_steps.split(',') if s.strip())
    wrong = [s for s in steps if s not in STEPS]
    if wrong or not steps:
        msg = f"--clean-steps: {', '.join(wrong) or 'empty'}; use {', '.join(STEPS)}"
        if error:
            error(msg)
        raise SystemExit(msg)
    if args.clean_psf != 'crds' and not os.path.isdir(args.clean_psf):
        msg = f'--clean-psf {args.clean_psf}: no such folder'
        if error:
            error(msg)
        raise SystemExit(msg)
    if args.clean_mask and not os.path.isdir(args.clean_mask):
        msg = f'--clean-mask {args.clean_mask}: no such folder'
        if error:
            error(msg)
        raise SystemExit(msg)
    return Cleaner(steps, psf=args.clean_psf, mask_dir=args.clean_mask)


# ---------------------------------------------------------------------------
# roman-clean
# ---------------------------------------------------------------------------

def _stretch(a, lo, hi):
    return np.arcsinh(np.clip((a - lo) / max(hi - lo, 1e-9), 0, None) * 30) / np.arcsinh(30)


def plot_stars(path, title, before, after, rows, n_max=12, half=30):
    """Before / after stamps of the brightest cleaned stars."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    pick = sorted((r for r in rows if r['method'] != 'skip'),
                  key=lambda r: -r['n_filled'])[:n_max]
    if not pick:
        return
    sky = float(np.nanmedian(after[::9, ::9]))
    fig, axes = plt.subplots(2, len(pick), figsize=(1.7 * len(pick), 4), squeeze=False)
    for i, r in enumerate(pick):
        h = int(max(half, 2.5 * r['r_core']))
        sl = _window(after.shape, r['y'], r['x'], h)
        peak = float(np.nanpercentile(after[sl], 99.5))
        for ax, img in zip(axes[:, i], (before, after)):
            v = _stretch(img[sl], sky, peak)
            ax.imshow(np.ma.masked_invalid(v), origin='lower', cmap='gray', vmin=0, vmax=1)
            ax.set_xticks([])
            ax.set_yticks([])
            ax.set_facecolor('#c02020')     # holes show red
        axes[0, i].set_title(f"{r['kind']} {r['method']}\n{r['n_filled']} px", fontsize=7)
    axes[0, 0].set_ylabel('before')
    axes[1, 0].set_ylabel('after')
    fig.suptitle(title, fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def _selection_args(ap):
    import roman_mast
    roman_mast.add_list_data_args(ap)
    ap.add_argument('--scas', default=None, help='SCAs, e.g. 9 or 1-6 (default all)')
    ap.add_argument('--filters', default=None,
                    help='Comma-separated filters to keep (client-side), e.g. F062,F158')
    ap.add_argument('--out-dir', required=True, help='Output folder')


def run_apply(args, clean):
    """Clean the selected files one at a time; FITS, stamps and the CSVs."""
    from astropy.io import fits
    from roman_fits import _stream_one_sca, close_streams, get_sip_wcs
    from roman_psf_grating import list_files
    res, files = list_files(args)
    missions = res.missions
    os.makedirs(args.out_dir, exist_ok=True)
    for filename, filt, sca, label in files:
        tag = f'{label}_{filt}_sca{sca:02d}'
        _, dm = _stream_one_sca(sca, filename, missions)
        if dm is None:
            _log(f'{tag}: could not read')
            continue
        try:
            before = np.array(dm.data[...], dtype=np.float32)
            info = clean(dm, sca, filename)
            after = np.array(dm.data[...], dtype=np.float32)
            dq = np.array(dm.dq[...], dtype=np.uint32)
            sip = get_sip_wcs(dm)
        finally:
            close_streams({sca: dm})
        name = os.path.basename(str(filename))
        rows = [r for r in clean.stars if r['file'] == name]
        plot_stars(os.path.join(args.out_dir, f'{tag}_clean.png'), tag, before, after, rows)
        hdr = fits.Header(sip) if sip is not None else fits.Header()
        fits.HDUList([fits.PrimaryHDU(after, header=hdr),
                      fits.ImageHDU(dq.astype(np.int32), name='DQ')]).writeto(
            os.path.join(args.out_dir, f'{tag}_clean.fits'), overwrite=True)
        _log(f'{tag}: {info}')
    clean.write_csv(args.out_dir)


def run_badmap(args):
    """Per SCA: running minimum of the selected exposures, stripes out and
    guide window blanked, then `defect_map`. Memory: 2 SCAs, any N."""
    from astropy.io import fits
    from roman_fits import _stream_one_sca, close_streams
    from roman_psf_grating import list_files
    res, files = list_files(args)
    missions = res.missions
    os.makedirs(args.out_dir, exist_ok=True)
    by_sca = {}
    for f in files:
        by_sca.setdefault(f[2], []).append(f)
    for sca, items in sorted(by_sca.items()):
        if args.max_files and len(items) > args.max_files:
            keep = np.linspace(0, len(items) - 1, args.max_files).round().astype(int)
            items = [items[i] for i in keep]
        low, n = None, 0
        for filename, _filt, _s, label in items:
            _, dm = _stream_one_sca(sca, filename, missions)
            if dm is None:
                continue
            _log(f'SCA {sca:02d}: {label} ({n + 1}/{len(items)})')
            try:
                d = np.array(dm.data[...], dtype=np.float32)
                bits = np.array(dm.dq[...], dtype=np.uint32)
                box = guide_window(_meta(dm, 'guide_star'), sca)
            finally:
                close_streams({sca: dm})
            d[(bits & DO_NOT_USE) > 0] = np.nan
            remove_stripes(d)
            if box is not None:
                d[box[2]:box[3], box[0]:box[1]] = np.nan
            low = d if low is None else np.fmin(low, d)
            n += 1
        if n < args.min_files:
            _log(f'SCA {sca:02d}: {n} file(s), need {args.min_files}; no mask')
            continue
        mask = defect_map(low)
        if mask.mean() > args.max_frac:
            _log(f'SCA {sca:02d}: {100 * mask.mean():.1f} % of the SCA would be '
                 f'masked (over --max-frac {args.max_frac:g}): not defects. No mask '
                 f'written; use more dithered exposures')
            continue
        if not args.no_circles:
            mask |= circle_mask(sca, mask.shape)
        hdr = fits.Header()
        hdr['SCA'] = sca
        hdr['NFILES'] = n
        fits.PrimaryHDU(mask.astype(np.uint8), header=hdr).writeto(
            os.path.join(args.out_dir, f'badpixels_{sca:02d}.fits'), overwrite=True)
        if args.save_min:
            fits.PrimaryHDU(low).writeto(
                os.path.join(args.out_dir, f'minimage_{sca:02d}.fits'), overwrite=True)
        _log(f'SCA {sca:02d}: {n} file(s), {int(mask.sum())} px masked '
             f'({100 * mask.mean():.3f} %)')


@roman_cmdlog.logged('roman-clean')
def main(argv=None):
    ap = argparse.ArgumentParser(
        description=__doc__.split('\n\n')[0],
        formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    sub = ap.add_subparsers(dest='cmd', required=True)
    a = sub.add_parser('apply', help='Clean L2 SCAs: FITS, before/after stamps, CSVs')
    _selection_args(a)
    a.add_argument('--clean-steps', default=','.join(STEPS), metavar='STEPS',
                   help=f"Comma-separated, of {', '.join(STEPS)} (default both)")
    a.add_argument('--clean-psf', default='crds', metavar='SOURCE',
                   help="'crds' (default), a roman-epsf-lib folder, or a folder of "
                        'flo epsf_F*.h5 files')
    a.add_argument('--clean-mask', default=None, metavar='DIR',
                   help='Also mask badpixels_NN.fits[.gz] from this folder')
    b = sub.add_parser('badmap', help='Defect masks from many exposures of each SCA')
    _selection_args(b)
    b.add_argument('--min-files', type=int, default=3,
                   help='Fewest exposures for a mask (default 3)')
    b.add_argument('--max-files', type=int, default=None,
                   help='Use at most this many exposures per SCA, evenly spaced')
    b.add_argument('--max-frac', type=float, default=0.05,
                   help='Write no mask above this fraction of the SCA (default 0.05)')
    b.add_argument('--no-circles', action='store_true',
                   help='Leave the built-in defect circles out of the masks')
    b.add_argument('--save-min', action='store_true',
                   help='Also write the minimum image, minimage_NN.fits')
    args = ap.parse_args(argv)
    if getattr(args, 'list', False):
        from roman_psf_grating import list_files
        for filename, filt, sca, label in list_files(args)[1]:
            print(f'{label} {filt} SCA {sca:02d} {os.path.basename(str(filename))}')
        return
    if args.cmd == 'badmap':
        run_badmap(args)
        return
    args.clean = True
    run_apply(args, cleaner_from_args(args, ap.error))


if __name__ == '__main__':
    main()
