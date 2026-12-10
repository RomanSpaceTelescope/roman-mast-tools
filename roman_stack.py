"""Reprojected stacks of dithered exposures, for `roman-fits --stack`.

The same-SCA stack in `roman_fits.stack_exposures_same_sca` adds pixel
(x, y) of SCA N across exposures. That is only right when every exposure
points the same way. Dithered exposures (sub-pixel steps, gap-filling
offsets of a few arcmin, small roll changes) need every input resampled onto
one grid first.

The grid here is the first exposure's own per-SCA pixel grid, optionally
padded by `pad` pixels on each side. So the output is still one
``sca_NN.fits`` per detector, at the native pixel scale and PSF sampling
roman-phot assumes, and `roman-phot --stack-dir` reads it unchanged.

How one output SCA is built
---------------------------
For every input SCA whose footprint overlaps it:

0. Optional (``--stack-destripe``): subtract the SCA's row stripes on its
   own detector grid first (`roman_destripe`).
1. Map output pixels to input pixels with the two gwcs objects (exact to
   ~0.003 px, unlike the degree-4 SIP header, which is off by up to 0.05 px
   inside the SCA and more outside it). The map is evaluated on a 32-px grid
   and bilinearly upsampled, which is exact for a rotation + shift and good
   to ~1e-3 px for Roman's distortion.
2. Resample with normalized bilinear interpolation: A = interp(m·d),
   B = interp(m), where m is 0 for a bad-pixel DQ bit
   (`roman_fits.STACK_BAD_BITS`: DO_NOT_USE, DEAD, HOT, WARM, missing
   calibration) or a non-finite value, and 1 otherwise. A / B is the
   input's value there. Output pixels with a JUMP_DET pixel among their
   taps get A, B and C scaled by `roman_fits.STACK_JUMP_WEIGHT` (1e-10):
   any exposure without the flag there wins, and where every exposure has
   it (bright star cores are jump-flagged in nearly every exposure) the
   flagged values are averaged instead of cut out. Static flags such as
   GW_AFFECTED_DATA or PERSISTENCE, which a small dither can't move off
   the same sky, are not masked.
3. Optional registration: the resampled input is cross-correlated against
   the reference exposure on the same output SCA, and resampled again with
   the measured shift when the measurement is reliable. This absorbs WCS
   errors between exposures (pointing knowledge), not distortion errors.
4. Accumulate with one scalar weight W per input SCA ('ivar': 1 / median
   err² over clean pixels, i.e. sky + read noise; 'uniform': 1). A
   per-pixel 1/err² would include the source's own Poisson noise and pull
   interpolated star peaks down.

Output per SCA: SCI (primary) = Σ W·A / Σ W·B, ERR = sqrt(Σ W²·B·C) / Σ W·B
with C = interp(m·err²), DQ = DO_NOT_USE where nothing contributed (SCI is
NaN there), NEXP = number of exposures covering the pixel. ERR ignores the
correlated noise bilinear resampling introduces.
"""

from __future__ import annotations

import csv
import math
import os
import shutil
import tempfile
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from dataclasses import dataclass
from typing import Any, Optional

import numpy as np
from astropy.io import fits

from roman_mast import _log, close_streams

PIXEL_SCALE_ARCSEC = 0.11
SCA_SIZE = 4088
# Radius of the WFI field around the boresight, used to turn a roll change
# into a worst-case image shift.
FIELD_RADIUS_ARCSEC = 1800.0
_DO_NOT_USE = 1
_COARSE_STEP = 32          # pixel spacing of the gwcs evaluation grid
_BAND_ROWS = 512           # output rows resampled at a time
# WFI chip gaps are ≥ 340 px (roman_phot._WFI_SCA_LAYOUT: 44.3 mm pitch,
# 40.9 mm detectors). An unpadded output SCA can only be reached by the
# same-numbered input SCA when the exposure moves less than this.
_SAME_SCA_SHIFT_PX = 100.0


# ---------------------------------------------------------------------------
# Pointing geometry from MAST metadata (no streaming)
# ---------------------------------------------------------------------------

def _pointing(exp):
    """(ra, dec, pa_v3) of an exposure's boresight, or None if unknown."""
    ra = exp.ra if exp.ra is not None else exp.ra_v1
    dec = exp.dec if exp.dec is not None else exp.dec_v1
    if ra is None or dec is None:
        return None
    return float(ra), float(dec), (float(exp.pa_v3) if exp.pa_v3 is not None else None)


def pointing_offset(exp, ref):
    """Offset of `exp` from `ref`: (dx", dy", separation", dPA deg).

    dx is along +RA (east), dy along +Dec, on the tangent plane at `ref`.
    dPA is the roll change: the PA_V3 difference minus the part that is
    only meridian convergence (ΔRA·sin Dec; 0.17° for a 3' dither at
    Dec +73°). Returns None if either pointing is missing. dPA is 0 when PA
    is unknown.
    """
    p, p0 = _pointing(exp), _pointing(ref)
    if p is None or p0 is None:
        return None
    dra = (p[0] - p0[0] + 180.0) % 360.0 - 180.0
    dx = dra * math.cos(math.radians(p0[1])) * 3600.0
    dy = (p[1] - p0[1]) * 3600.0
    dpa = 0.0
    if p[2] is not None and p0[2] is not None:
        dpa = (p[2] - p0[2] + 180.0) % 360.0 - 180.0
        dpa -= dra * math.sin(math.radians((p[1] + p0[1]) / 2.0))
    return dx, dy, math.hypot(dx, dy), dpa


def max_shift_px(exp, ref):
    """Worst-case image shift (pixels) between two exposures anywhere in the
    field: boresight offset plus the roll change swung out to the field edge.
    None if either pointing is unknown."""
    off = pointing_offset(exp, ref)
    if off is None:
        return None
    _, _, sep, dpa = off
    return (sep + FIELD_RADIUS_ARCSEC * abs(math.radians(dpa))) / PIXEL_SCALE_ARCSEC


def needs_reprojection(exps, tol_px: float = 0.5) -> bool:
    """True if any member may land more than `tol_px` pixels away from where
    the first exposure puts the same sky. Unknown pointings count as moved."""
    exps = list(exps)
    for e in exps[1:]:
        s = max_shift_px(e, exps[0])
        if s is None or s > tol_px:
            return True
    return False


def group_dithers(exps, radius_arcsec: float = 600.0,
                  max_roll_deg: Optional[float] = 1.0):
    """Split exposures (already one program + filter) into dither groups.

    An exposure joins the first group whose first member is within
    `radius_arcsec` of its boresight and within `max_roll_deg` in PA_V3
    (None: any roll). Anchoring on the first member, not chaining
    neighbours, keeps a mosaic's adjacent tiles (≈0.4–0.8° apart) from
    merging through intermediate pointings. Input order is preserved.
    Exposures with no pointing get a group of their own.
    """
    groups: list = []
    for e in exps:
        for g in groups:
            off = pointing_offset(e, g[0])
            if off is None:
                continue
            if off[2] <= radius_arcsec and (
                    max_roll_deg is None or abs(off[3]) <= max_roll_deg):
                g.append(e)
                break
        else:
            groups.append([e])
    return groups


# ---------------------------------------------------------------------------
# Coarse-grid coordinate maps
# ---------------------------------------------------------------------------

def _axis_samples(lo: int, hi: int, step: int = _COARSE_STEP) -> np.ndarray:
    """Coarse sample positions covering [lo, hi - 1] with both ends included."""
    pts = np.arange(lo, hi - 1, step, dtype=float)
    return np.append(pts, float(hi - 1))


def _lin_matrix(full: np.ndarray, coarse: np.ndarray) -> np.ndarray:
    """Dense (len(full), len(coarse)) linear-interpolation matrix."""
    idx = np.clip(np.searchsorted(coarse, full, side='right') - 1,
                  0, len(coarse) - 2)
    t = (full - coarse[idx]) / (coarse[idx + 1] - coarse[idx])
    m = np.zeros((len(full), len(coarse)))
    rows = np.arange(len(full))
    m[rows, idx] = 1.0 - t
    m[rows, idx + 1] = t
    return m


def _upsample(grid: np.ndarray, my: np.ndarray, mx: np.ndarray) -> np.ndarray:
    """Bilinear upsampling of a coarse (ny_c, nx_c) grid: my @ grid @ mx.T."""
    return my @ grid @ mx.T


# ---------------------------------------------------------------------------
# Inputs: one streamed SCA, reduced to what the resampler needs
# ---------------------------------------------------------------------------

@dataclass
class _Input:
    exp: Any
    sca: int
    data: np.ndarray        # float32, 0 where mask is 0
    mask: np.ndarray        # float32 mask m: 1 usable, 0 bad / non-finite
    jump: np.ndarray        # uint8, 1 where JUMP_DET (and not bad)
    var: np.ndarray         # float32 err², 0 where unknown
    weight: float           # scalar W
    gwcs: Any
    header: Optional[fits.Header]
    center: tuple           # (ra, dec) of the SCA centre
    origin: tuple = (0, 0)  # (x0, y0) of data[0, 0] in SCA pixels (crops)
    stripes: Optional[dict] = None  # roman_destripe info when destriped


def _reduce_dm(dm, exp, sca, weight_mode, sip_degree, destripe=None,
               pattern=None, flat=None, dumo=None):
    """Pull data / mask / variance / gwcs / header out of a streamed SCA.
    `destripe`: None, or keyword arguments for `roman_destripe.row_offsets`
    (row stripes are measured and subtracted on the detector grid, before
    any resampling). `pattern`: None, or a detector-grid array (DN/s, NaN =
    unknown) subtracted first (roman-mosaic --selfcal). `flat`: None, or a
    detector-grid array the data and err are multiplied by after that
    (roman-mosaic --flat-correction: `roman_lflat`). `dumo`: None, or
    keyword arguments for `roman_dumo.uniform_delta` (jumps, nsigma, frac):
    the input becomes data + dumo, the uniform-weight ramp fit, before
    anything else (--stack-dumo); an SCA without a dumo array stays data."""
    from roman_fits import _sca_header_from_sip, get_sip_wcs, stack_dq_classes

    data = np.asarray(dm.data[...], dtype=np.float32)
    try:
        dq = np.asarray(dm.dq[...])
    except (AttributeError, KeyError):
        dq = np.zeros(data.shape, dtype=np.uint32)
    try:
        err = np.asarray(dm.err[...], dtype=np.float32)
    except (AttributeError, KeyError):
        err = None
    # Bad-pixel bits drop the pixel; a dither puts a detector defect on
    # different sky in each exposure, so the others fill it. HOT/WARM must
    # stay in that set: quarter-weighting them left thousands of sharp
    # spikes in a 5-exposure stack. JUMP_DET pixels stay in the data and
    # down-weight the output pixels they touch (`_resample`).
    bad, jump = stack_dq_classes(dq, data)
    dumo_used = None
    if dumo is not None:
        raw = getattr(dm, 'dumo', None)
        if raw is None:
            _log(f"  {exp.visit_id}/{exp.exposure} SCA {sca:02d}: no dumo array; "
                 f"stacking data")
            dumo_used = False
        else:
            import roman_dumo
            delta, _, _ = roman_dumo.uniform_delta(data, np.asarray(raw[...]), dq, err, **dumo)
            # dumo is ~ -1e4 DN/s on SATURATED (DQ 2) pixels: keep data there
            # (notes/m13_sca14_ep2_v2_2026-11-21.md).
            delta[(np.asarray(dq) & 2) != 0] = 0.0
            data = data + delta
            del delta
            dumo_used = True
    if pattern is not None:
        if pattern.shape == data.shape:
            data -= np.where(np.isfinite(pattern), pattern, 0.0).astype(np.float32)
        else:
            _log(f"  {exp.visit_id}/{exp.exposure} SCA {sca:02d}: pattern "
                 f"{pattern.shape} vs data {data.shape}; not subtracted")
    if flat is not None:
        import roman_zp_correct
        from roman_view_sca import l2_cal_info
        if not roman_zp_correct.needs_lflat(l2_cal_info(dm)):
            _log(f"  {exp.visit_id}/{exp.exposure} SCA {sca:02d}: romancal >= 1.2.0 + "
                 f"CRDS >= roman_0104: L-flat not applied")
            flat = None
    if flat is not None:
        if flat.shape == data.shape:
            f = np.where(np.isfinite(flat) & (flat > 0), flat, 1.0).astype(np.float32)
            data *= f
            if err is not None:
                err = err * f
        else:
            _log(f"  {exp.visit_id}/{exp.exposure} SCA {sca:02d}: flat correction "
                 f"{flat.shape} vs data {data.shape}; not applied")
    stripes = None
    if destripe is not None:
        from roman_destripe import log_stripes, row_offsets
        off, stripes = row_offsets(data, ~bad & ~jump, **destripe)
        data -= off[:, None]
        log_stripes(f"{exp.visit_id}/{exp.exposure} SCA {sca:02d}", stripes)
    mask = np.where(bad, 0.0, 1.0).astype(np.float32)
    data = np.where(bad, 0.0, data).astype(np.float32)
    if err is not None:
        var = np.where(bad | ~np.isfinite(err), 0.0, err * err).astype(np.float32)
    else:
        var = np.zeros_like(data)

    weight = 1.0
    if weight_mode == 'ivar' and err is not None:
        clean = ~bad & ~jump & np.isfinite(err) & (err > 0)
        if clean.any():
            med = float(np.median(var[clean][::7]))
            if med > 0:
                weight = 1.0 / med

    gw = dm.meta.wcs
    # The SIP fitted at stream time is degree 4; refit for any other degree.
    sip = get_sip_wcs(dm) if sip_degree == 4 else None
    header = _sca_header_from_sip(dm, exp, sca, sip, sip_degree)
    if dumo_used is not None and header is not None:
        header['STKDUMO'] = (bool(dumo_used), 'Input = data + dumo (uniform ramp fit)')
    if header is not None:
        from roman_view_sca import l2_cal_info
        calver, ctx = l2_cal_info(dm)
        header['CALVER'] = (calver[:60], 'L2 meta.calibration_software_version')
        header['CRDSCTX'] = (ctx.replace('crds://', '')[:60], 'L2 meta.ref_file.crds.context')
    return _Input(exp=exp, sca=sca, data=data, mask=mask,
                  jump=jump.astype(np.uint8), var=var, weight=weight, gwcs=gw, header=header, center=_dm_center(dm),
                  stripes=stripes)


# Set by roman-mosaic --dumo: used when a caller passes dumo=None.
DEFAULT_DUMO = None


def _iter_inputs(exp, missions, *, scas, weight_mode, sip_degree,
                 max_workers, want=None, keep=None, destripe=None,
                 pattern=None, flat=None, dumo=None, clean=None):
    """Stream an exposure's SCAs and yield `_Input`s as they arrive.

    At most `max_workers` SCAs are downloading or waiting to be consumed, so
    peak RAM stays at a few SCAs no matter how slow the resampling is.
    `want(sca)` → False skips an SCA before streaming it; `keep(dm)` →
    False drops it after opening, before its arrays are downloaded.
    `destripe`: see `_reduce_dm`. `pattern`: None or {sca: array}, see
    `_reduce_dm`. `flat`: None or a callable sca -> array or None (called
    in the worker, so only the SCAs in flight hold one). `dumo`: see
    `_reduce_dm` (also fetches the dumo array). `clean`: a
    `roman_clean.Cleaner` run on each SCA as it streams (--clean).
    """
    from roman_fits import _stream_one_sca

    pairs = [(s, f) for s, f in zip(exp.scas, exp.filenames)
             if (scas is None or s in scas) and (want is None or want(s))]
    if dumo is None:
        dumo = DEFAULT_DUMO

    def work(sca, fname):
        _, dm = _stream_one_sca(sca, fname, missions, keep=keep,
                                extra_attrs=('dumo',) if dumo is not None else (),
                                clean=clean)
        if dm is None:
            return None
        try:
            return _reduce_dm(dm, exp, sca, weight_mode, sip_degree,
                              destripe=destripe,
                              pattern=(pattern or {}).get(sca),
                              flat=flat(sca) if flat is not None else None,
                              dumo=dumo)
        except Exception as e:
            _log(f"  SCA {sca:02d} of {exp.visit_id}/{exp.exposure}: "
                 f"could not read ({type(e).__name__}: {e}); skipped")
            return None
        finally:
            close_streams({sca: dm})

    workers = max(1, min(max_workers, len(pairs)))
    pending = list(pairs)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        running = set()
        while pending or running:
            while pending and len(running) < workers:
                running.add(pool.submit(work, *pending.pop(0)))
            done, running = wait(running, return_when=FIRST_COMPLETED)
            for fut in done:
                inp = fut.result()
                if inp is not None:
                    yield inp


# ---------------------------------------------------------------------------
# Outputs: one padded reference SCA grid with disk-backed accumulators
# ---------------------------------------------------------------------------

class _Output:
    """Accumulators for one output SCA, memory-mapped in a scratch dir so 18
    of them (≈5 GB) don't have to fit in RAM."""

    def __init__(self, ref: _Input, pad: int, scratch: str):
        self.sca = ref.sca
        self.pad = int(pad)
        self.n = SCA_SIZE + 2 * self.pad
        self.gwcs = ref.gwcs
        self.center = ref.center
        hdr = ref.header.copy()
        if self.pad:
            hdr['CRPIX1'] = hdr['CRPIX1'] + self.pad
            hdr['CRPIX2'] = hdr['CRPIX2'] + self.pad
        self.header = hdr
        shape = (self.n, self.n)

        def mm(name, dtype):
            return np.lib.format.open_memmap(
                os.path.join(scratch, f'sca{self.sca:02d}_{name}.npy'),
                mode='w+', dtype=dtype, shape=shape)

        self.sum_wd = mm('sum_wd', np.float32)
        self.sum_w = mm('sum_w', np.float32)
        self.sum_w2v = mm('sum_w2v', np.float32)
        self.nexp = mm('nexp', np.int16)
        # The reference exposure on this grid: what members register to.
        self.ref = mm('ref', np.float32)
        self.ref[...] = np.nan
        # Coarse sample grid (output pixel coords) and its sky positions.
        self.cx = _axis_samples(0, self.n)
        self.cy = _axis_samples(0, self.n)
        self._sky_cache = {}

    def sky(self, shift=None):
        """Sky coords of the coarse grid, sampled at (x, y) + shift(x, y)
        when a `_Shift` registration correction is given."""
        key = None if shift is None else shift.key()
        if key not in self._sky_cache:
            gx, gy = np.meshgrid(self.cx, self.cy)
            if shift is not None:
                dx, dy = shift(gx, gy)
                gx, gy = gx + dx, gy + dy
            self._sky_cache = {key: self.gwcs(gx - self.pad, gy - self.pad,
                                              with_bounding_box=False)}
        return self._sky_cache[key]


class _Shift:
    """Affine registration correction in output pixels:
    d(x, y) = c + J · (x - x0, y - y0), for dx and dy separately."""

    def __init__(self, x0, y0, cx, cy, jx=(0.0, 0.0), jy=(0.0, 0.0)):
        self.x0, self.y0 = float(x0), float(y0)
        self.cx, self.cy = float(cx), float(cy)
        self.jx, self.jy = tuple(map(float, jx)), tuple(map(float, jy))

    def __call__(self, x, y):
        u, v = x - self.x0, y - self.y0
        return (self.cx + self.jx[0] * u + self.jx[1] * v,
                self.cy + self.jy[0] * u + self.jy[1] * v)

    def key(self):
        return tuple(round(v, 6) for v in (self.x0, self.y0, self.cx, self.cy,
                                           *self.jx, *self.jy))

    def max_gradient(self):
        """Largest change across 4088 px implied by the affine terms (px)."""
        return SCA_SIZE * max(map(abs, self.jx + self.jy))


def _dm_center(dm):
    ra, dec = dm.meta.wcs((SCA_SIZE - 1) / 2.0, (SCA_SIZE - 1) / 2.0,
                          with_bounding_box=False)
    return float(ra), float(dec)


def _angsep_deg(a, b):
    ra1, dec1 = map(math.radians, a)
    ra2, dec2 = map(math.radians, b)
    c = (math.sin(dec1) * math.sin(dec2)
         + math.cos(dec1) * math.cos(dec2) * math.cos(ra1 - ra2))
    return math.degrees(math.acos(max(-1.0, min(1.0, c))))


def _may_overlap(out: _Output, center) -> bool:
    """Cheap pre-test on SCA centres; the exact test is in `_resample`."""
    # SCA half-diagonal ≈ 0.088°; generous so the exact test decides.
    reach = 2 * 0.09 + out.pad * PIXEL_SCALE_ARCSEC / 3600.0 * 1.5
    return _angsep_deg(out.center, center) < reach


def _coarse_map(out: _Output, inp: _Input, shift=None):
    """Input pixel coords (relative to inp.origin) of the output coarse grid."""
    ra, dec = out.sky(shift)
    xi, yi = inp.gwcs.invert(ra, dec, with_bounding_box=False)
    return xi - inp.origin[0], yi - inp.origin[1]


def _crop_input(out: _Output, inp: _Input, margin: int) -> _Input:
    """Copy of the part of `inp` that lands on `out` (plus `margin` px), so
    a pair can be resampled again later without keeping the whole SCA."""
    xi, yi = _coarse_map(out, inp)
    ny, nx = inp.data.shape
    inside = (xi > -1.5) & (xi < nx + 0.5) & (yi > -1.5) & (yi < ny + 0.5)
    pad = margin + _COARSE_STEP
    x0 = int(max(np.floor(xi[inside].min()) - pad, 0))
    x1 = int(min(np.ceil(xi[inside].max()) + pad + 1, nx))
    y0 = int(max(np.floor(yi[inside].min()) - pad, 0))
    y1 = int(min(np.ceil(yi[inside].max()) + pad + 1, ny))
    sl = (slice(y0, y1), slice(x0, x1))
    return _Input(exp=inp.exp, sca=inp.sca, data=inp.data[sl].copy(),
                  mask=inp.mask[sl].copy(), jump=inp.jump[sl].copy(),
                  var=inp.var[sl].copy(),
                  weight=inp.weight, gwcs=inp.gwcs, header=None,
                  center=inp.center,
                  origin=(inp.origin[0] + x0, inp.origin[1] + y0),
                  stripes=inp.stripes)


def _resample(out: _Output, inp: _Input, shift=None, identity=False):
    """Resample `inp` onto `out`. Returns (ys, xs, A, B, C) or None.

    ys/xs are the slices of the output covered; A, B, C as in the module
    docstring, already scaled by STACK_JUMP_WEIGHT where a tap is
    jump-flagged (A / B is unchanged by that). `shift` (a `_Shift`) samples
    the input at output (x, y) + shift(x, y). `identity` marks the reference
    exposure's own SCA (no resampling).
    """
    from scipy.ndimage import map_coordinates

    from roman_fits import STACK_JUMP_WEIGHT

    if identity:
        sl = slice(out.pad, out.pad + SCA_SIZE)
        f = np.where(inp.jump > 0, STACK_JUMP_WEIGHT, 1.0).astype(np.float32)
        m = inp.mask * f
        return sl, sl, inp.data * m, m, inp.var * m

    xi, yi = _coarse_map(out, inp, shift)
    ny, nx = inp.data.shape
    inside = ((xi > -1.5) & (xi < nx + 0.5)
              & (yi > -1.5) & (yi < ny + 0.5))
    if not inside.any():
        return None
    rows = np.where(inside.any(axis=1))[0]
    cols = np.where(inside.any(axis=0))[0]
    # One coarse cell of margin on each side; the bilinear taps outside the
    # input read as 0 weight, so the edge is handled by B.
    r0, r1 = max(rows[0] - 1, 0), min(rows[-1] + 1, len(out.cy) - 1)
    c0, c1 = max(cols[0] - 1, 0), min(cols[-1] + 1, len(out.cx) - 1)
    y0, y1 = int(out.cy[r0]), int(out.cy[r1]) + 1
    x0, x1 = int(out.cx[c0]), int(out.cx[c1]) + 1
    mx = _lin_matrix(np.arange(x0, x1, dtype=float), out.cx[c0:c1 + 1])
    gx = xi[r0:r1 + 1, c0:c1 + 1] @ mx.T
    gy = yi[r0:r1 + 1, c0:c1 + 1] @ mx.T
    shape = (y1 - y0, x1 - x0)
    A, B, C, J = (np.empty(shape, np.float32) for _ in range(4))
    dm, vm = inp.data * inp.mask, inp.var * inp.mask
    # In row bands: full-SCA float64 coordinates alone would be 0.5 GB.
    for a in range(0, shape[0], _BAND_ROWS):
        rows = np.arange(y0 + a, min(y0 + a + _BAND_ROWS, y1), dtype=float)
        my = _lin_matrix(rows, out.cy[r0:r1 + 1])
        coords = np.array([my @ gy, my @ gx])
        sl = slice(a, a + len(rows))
        for dst, arr in ((B, inp.mask), (A, dm), (C, vm), (J, inp.jump)):
            map_coordinates(arr, coords, output=dst[sl], order=1,
                            mode='constant', cval=0.0, prefilter=False)
    del dm, vm
    if not (B > 0).any():
        return None
    f = np.where(J > 0, STACK_JUMP_WEIGHT, 1.0).astype(np.float32)
    del J
    A *= f
    B *= f
    C *= f
    return slice(y0, y1), slice(x0, x1), A, B, C


def _phase_shift(ref, img, m, upsample=20):
    """Phase-correlation shift of `img` vs `ref` over the common mask `m`:
    `img` features sit at ref + (dx, dy). Images are clipped to [-5, 50] σ so
    saturated cores and cosmic rays don't dominate. `upsample` sets the
    resolution (1 / upsample px). None if featureless."""
    from astropy.stats import sigma_clipped_stats
    from skimage.registration import phase_cross_correlation

    def norm(a):
        _, med, std = sigma_clipped_stats(a[m][::5], sigma=3)
        if not std > 0:
            return None
        return np.where(m, np.clip((a - med) / std, -5, 50), 0.0)

    r, i = norm(ref), norm(img)
    if r is None or i is None:
        return None
    shift, _, _ = phase_cross_correlation(r, i, upsample_factor=upsample,
                                          normalization=None)
    # phase_cross_correlation returns the shift that moves `img` onto `ref`.
    return -float(shift[1]), -float(shift[0])


def _measure_tiles(ref, img, *, tile=1024, min_side=256, upsample=20):
    """Phase-correlation shifts in tiles of the common area of two images on
    the same grid. Returns [(x, y, dx, dy)] with (x, y) the tile centres in
    array pixels; tiles under `min_side` px or < 50 % covered are skipped."""
    both = np.isfinite(ref) & np.isfinite(img)
    ny, nx = both.shape
    pts = []
    for y0 in range(0, ny, tile):
        for x0 in range(0, nx, tile):
            # Fold a short last strip into its neighbour rather than drop it.
            y1 = ny if ny - (y0 + tile) < min_side else y0 + tile
            x1 = nx if nx - (x0 + tile) < min_side else x0 + tile
            if y1 - y0 < min_side or x1 - x0 < min_side:
                continue
            m = both[y0:y1, x0:x1]
            if m.mean() < 0.5:
                continue
            d = _phase_shift(ref[y0:y1, x0:x1], img[y0:y1, x0:x1], m,
                             upsample)
            if d is not None:
                pts.append(((x0 + x1 - 1) / 2.0, (y0 + y1 - 1) / 2.0) + d)
            if x1 == nx:
                break
        if y1 == ny:
            break
    return pts


def _fit_shift(pts, *, min_span=1500.0, clip=0.3):
    """Fit a `_Shift` to tile shifts [(x, y, dx, dy)] (output pixels).

    Affine when ≥ 4 tiles span ≥ `min_span` px in both axes, else a plain
    translation (median). Tiles off the model by more than max(`clip`,
    3 × MAD) px are dropped and the fit redone (sparse tiles can lock onto
    noise). Returns (shift, n_used, rms) or None.
    """
    a = np.asarray(pts, dtype=float)
    if not len(a):
        return None
    keep = np.ones(len(a), bool)
    x0, y0 = float(np.median(a[:, 0])), float(np.median(a[:, 1]))
    for _ in range(3):
        b = a[keep]
        affine = (len(b) >= 4 and np.ptp(b[:, 0]) >= min_span
                  and np.ptp(b[:, 1]) >= min_span)
        if affine:
            A = np.column_stack([np.ones(len(b)), b[:, 0] - x0, b[:, 1] - y0])
            px = np.linalg.lstsq(A, b[:, 2], rcond=None)[0]
            py = np.linalg.lstsq(A, b[:, 3], rcond=None)[0]
            sh = _Shift(x0, y0, px[0], py[0], px[1:], py[1:])
        else:
            sh = _Shift(x0, y0, np.median(b[:, 2]), np.median(b[:, 3]))
        mdx, mdy = sh(a[:, 0], a[:, 1])
        resid = np.hypot(a[:, 2] - mdx, a[:, 3] - mdy)
        mad = float(np.median(resid[keep]))
        new = resid <= max(clip, 3.0 * 1.4826 * mad)
        if not new.any() or (new == keep).all():
            break
        keep = new
    rms = float(np.sqrt(np.mean(resid[keep] ** 2))) if keep.any() else np.nan
    return sh, int(keep.sum()), rms


def _measure_shift(ref: np.ndarray, img: np.ndarray, *, min_size=256,
                   max_size=2048, upsample=20):
    """Residual shift of `img` against `ref` (same grid, NaN = no data).

    Returns (dx, dy, n_side) — `img` features sit at ref + (dx, dy) — or
    None if the common area is too small. Uses phase correlation on the
    largest centred square of common coverage (one number, for checks).
    """
    both = np.isfinite(ref) & np.isfinite(img)
    rows = np.where(both.any(axis=1))[0]
    cols = np.where(both.any(axis=0))[0]
    if len(rows) < min_size or len(cols) < min_size:
        return None
    side = min(len(rows), len(cols), max_size)
    yc = (rows[0] + rows[-1]) // 2
    xc = (cols[0] + cols[-1]) // 2
    ys = slice(max(yc - side // 2, 0), max(yc - side // 2, 0) + side)
    xs = slice(max(xc - side // 2, 0), max(xc - side // 2, 0) + side)
    m = both[ys, xs]
    if m.mean() < 0.5:
        return None
    d = _phase_shift(ref[ys, xs], img[ys, xs], m, upsample)
    return None if d is None else d + (side,)


def _accumulate(out: _Output, res, weight: float):
    ys, xs, A, B, C = res
    out.sum_wd[ys, xs] += weight * A
    out.sum_w[ys, xs] += weight * B
    out.sum_w2v[ys, xs] += (weight * weight) * B * C
    out.nexp[ys, xs] += (B > 0).astype(np.int16)


def _value(res) -> np.ndarray:
    _, _, A, B, _ = res
    with np.errstate(divide='ignore', invalid='ignore'):
        return np.where(B > 0.5, A / B, np.nan).astype(np.float32)


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

def _register_pair(out, inp, res, exp, max_shift, max_post, fits_done,
                   deferred, upsample=20):
    """Measure and correct one (input, output) pair against the reference.

    Returns (res to accumulate or None, alignment row or None). Pairs too
    small to measure are appended to `deferred` (cropped) and return
    (None, None); they are finished once the exposure's other pairs are in.
    """
    ys, xs = res[0], res[1]
    ref = np.asarray(out.ref[ys, xs])
    pts = _measure_tiles(ref, _value(res), upsample=upsample)
    if not pts:
        row = _row(exp, inp, out, note='overlap too small to measure')
        deferred.append((out, _crop_input(out, inp, 64), row))
        return None, None
    pts = [(x + xs.start, y + ys.start, dx, dy) for x, y, dx, dy in pts]
    sh, n, rms = _fit_shift(pts)
    cx, cy = (xs.start + xs.stop) / 2.0, (ys.start + ys.stop) / 2.0
    d = sh(cx, cy)
    row = _row(exp, inp, out, n_tiles=n, dx_fit=round(float(d[0]), 3),
               dy_fit=round(float(d[1]), 3),
               gradient_px=round(sh.max_gradient(), 3),
               tile_rms=round(rms, 3))
    if math.hypot(*d) > max_shift:
        row.update(used=False, note=f'shift above {max_shift:g} px; left out')
        return None, row
    res2 = _resample(out, inp, shift=sh)
    if res2 is None:
        row.update(used=False, note='no overlap after correction; left out')
        return None, row
    post = _measure_shift(np.asarray(out.ref[res2[0], res2[1]]), _value(res2),
                          upsample=upsample)
    if post is not None:
        row.update(dx_post=round(post[0], 3), dy_post=round(post[1], 3))
        if math.hypot(post[0], post[1]) > max_post:
            row.update(used=False, note='still misaligned after correction; '
                                        'left out')
            return None, row
    row['registered'] = True
    fits_done.append((out.sca, sh))
    return res2, row


def _destripe_card(destripe) -> int:
    """Header value for a destripe setting: the window in rows, 0 = off."""
    if destripe is None:
        return 0
    from roman_destripe import DEFAULT_WINDOW
    return int(destripe.get('window', DEFAULT_WINDOW))


def _row(exp, inp, out, **kw):
    row = dict(visit_id=exp.visit_id, exposure=exp.exposure, in_sca=inp.sca,
               out_sca=out.sca, weight=inp.weight, used=True, registered=False,
               n_tiles=0, dx_fit=np.nan, dy_fit=np.nan, gradient_px=np.nan,
               tile_rms=np.nan, dx_post=np.nan, dy_post=np.nan,
               stripe_rms=np.nan, note='')
    if inp.stripes is not None:
        row['stripe_rms'] = round(inp.stripes['rms'], 6)
    row.update(kw)
    return row


def _fmt_row(row, shape):
    msg = f"    in SCA {row['in_sca']:02d} → out SCA {row['out_sca']:02d}: {shape[0]}x{shape[1]} px"
    if np.isfinite(row['dx_fit']):
        msg += (f", shift ({row['dx_fit']:+.2f}, {row['dy_fit']:+.2f}) px "
                f"from {row['n_tiles']} tile(s)")
        if np.isfinite(row['dx_post']):
            msg += f", after ({row['dx_post']:+.2f}, {row['dy_post']:+.2f})"
    if row['note']:
        msg += f"; {row['note']}"
    return msg


def stack_exposures_reproject(
    exposures,
    missions,
    *,
    out_dir: str,
    scas=None,
    pad: int = 0,
    weight: str = 'ivar',
    register: bool = True,
    max_shift_reg: float = 50.0,
    max_post: float = 0.5,
    max_workers: int = 3,
    compress: bool = False,
    sip_degree: int = 4,
    overwrite: bool = True,
    destripe: Optional[dict] = None,
    oversample: int = 1,
    pixfrac: float = 0.7,
    box=None,
    dumo: Optional[dict] = None,
    clean=None,
) -> dict:
    """Reproject + co-add `exposures` onto the first one's SCA grids.

    Streams one exposure at a time, a few SCAs at a time. Writes
    ``sca_NN.fits`` (SCI + ERR + DQ + NEXP), ``stack_members.csv`` and
    ``stack_alignment.csv`` into `out_dir`. `scas` limits the *output*
    SCAs; every input SCA that overlaps them is used.

    `register`: after resampling with the WCS, measure the input's shift
    against the reference exposure in 1024-px tiles, fit an affine
    correction, resample again with it and re-measure. A pair whose
    correction exceeds `max_shift_reg` px, or whose re-measured shift is
    still above `max_post` px, is left out of the stack (a misregistered
    input would double every star). Pairs too small to measure (slivers at
    SCA edges) take the correction of their exposure's other pairs on the
    same output SCA, else the exposure's median. Everything is logged in
    stack_alignment.csv.

    `destripe`: None, or keyword arguments for
    `roman_destripe.row_offsets`; each input SCA's row stripes are then
    subtracted before it is resampled (`stripe_rms` in
    stack_alignment.csv, DN/s).

    `oversample` N > 1 also drizzles every input onto the output grid with
    each native pixel split into N × N (`roman_drizzle`), shrinking input
    pixels by `pixfrac`, and writes those to ``drizzle_xN/sca_NN.fits``
    (+ drizzle_inputs.csv, phase plot) next to the native stack. `box` =
    (x0, x1, y0, y1) in reference SCA pixels limits the drizzled grid.
    Registration is then measured to 0.01 px instead of 0.05 px.

    `dumo`: None, or keyword arguments for `roman_dumo.uniform_delta`: every
    input SCA is stacked as data + dumo (header STKDUMO).

    Returns {'written': [paths], 'alignment': [rows], 'members': [rows],
    'drizzled': [paths]}.
    """
    import time
    from roman_fits import _write_hdulist

    t_start = time.perf_counter()
    exposures = list(exposures)
    if not exposures:
        raise ValueError("stack_exposures_reproject: no exposures given")
    if weight not in ('ivar', 'uniform'):
        raise ValueError(f"weight must be 'ivar' or 'uniform', got {weight!r}")
    wanted = None if scas is None else {int(s) for s in scas}
    oversample = int(oversample)
    if oversample < 1:
        raise ValueError(f"oversample must be >= 1, got {oversample}")
    if not 0 < pixfrac <= 1:
        raise ValueError(f"pixfrac must be in (0, 1], got {pixfrac}")
    reg_up = 100 if oversample > 1 else 20
    os.makedirs(out_dir, exist_ok=True)
    ref_exp = exposures[0]
    _log(f"Reprojected stack: {len(exposures)} exposure(s) onto the SCA grids "
         f"of {ref_exp.visit_id}/{ref_exp.exposure} (pad={pad}px, "
         f"weight={weight}, register={register}"
         + (f", destripe window={destripe.get('window', 'default')}"
            if destripe is not None else '')
         + (", data + dumo" if dumo is not None else '') + ")")

    scratch = tempfile.mkdtemp(prefix='roman_stack_')
    outputs: dict = {}
    drizzles: dict = {}
    members, alignment = [], []

    def drizzle(out, inp, shift=None, identity=False):
        if out.sca in drizzles:
            drizzles[out.sca].add(inp, shift=shift, identity=identity)
    try:
        for i, exp in enumerate(exposures):
            is_ref = i == 0
            off = pointing_offset(exp, ref_exp) or (np.nan,) * 4
            members.append(dict(
                index=i, visit_id=exp.visit_id, exposure=exp.exposure,
                filter=exp.optical_element, start=str(exp.exposure_start_time),
                exptime=exp.exposure_time, dx_arcsec=round(off[0], 3),
                dy_arcsec=round(off[1], 3), dpa_deg=round(off[3], 4)))
            _log(f"  [{i + 1}/{len(exposures)}] {exp.visit_id}/{exp.exposure} "
                 f"offset dx={off[0]:.2f}\" dy={off[1]:.2f}\" dPA={off[3]:.3f}°")

            if is_ref:
                # Output grids first: the reference's own output SCAs. Its
                # other SCAs only matter when padding reaches across a gap,
                # so they're streamed in the second loop below.
                for inp in _iter_inputs(exp, missions, scas=wanted,
                                        weight_mode=weight,
                                        sip_degree=sip_degree,
                                        max_workers=max_workers,
                                        destripe=destripe, dumo=dumo,
                                        clean=clean):
                    out = outputs[inp.sca] = _Output(inp, pad, scratch)
                    res = _resample(out, inp, identity=True)
                    _accumulate(out, res, inp.weight)
                    if oversample > 1:
                        from roman_drizzle import Drizzle
                        b = None if box is None else (
                            box[0] + pad, box[1] + pad,
                            box[2] + pad, box[3] + pad)
                        drizzles[inp.sca] = Drizzle(out, oversample, pixfrac,
                                                    scratch, box=b)
                        drizzle(out, inp, identity=True)
                    out.ref[res[0], res[1]] = _value(res)
                    alignment.append(_row(exp, inp, out, note='reference'))
                if not outputs:
                    raise RuntimeError("reference exposure streamed no SCAs")
                if not pad:
                    continue

            fits_done = []     # (out_sca, _Shift) measured in this exposure
            deferred = []      # (out, cropped input, row) too small to measure

            want = None
            if is_ref:
                want = lambda s: s not in outputs  # noqa: E731
            elif not pad:
                ms = max_shift_px(exp, ref_exp)
                if ms is not None and ms < _SAME_SCA_SHIFT_PX:
                    # Small dither: skip opening the other SCAs' files.
                    want = lambda s: s in outputs  # noqa: E731
            for inp in _iter_inputs(
                    exp, missions, scas=None, weight_mode=weight,
                    sip_degree=sip_degree, max_workers=max_workers,
                    destripe=destripe, dumo=dumo, clean=clean,
                    want=want,
                    keep=lambda dm: any(_may_overlap(o, _dm_center(dm))
                                        for o in outputs.values())):
                for out in outputs.values():
                    if not _may_overlap(out, inp.center):
                        continue
                    res = _resample(out, inp)
                    if res is None:
                        continue
                    sh = None
                    if is_ref:
                        # Reference's neighbour SCAs filling the padding.
                        cur = np.asarray(out.ref[res[0], res[1]])
                        out.ref[res[0], res[1]] = np.where(
                            np.isfinite(cur), cur, _value(res))
                        row = _row(exp, inp, out, note='reference (padding)')
                    elif not register:
                        row = _row(exp, inp, out, note='WCS only')
                    else:
                        res, row = _register_pair(
                            out, inp, res, exp, max_shift_reg, max_post,
                            fits_done, deferred, upsample=reg_up)
                        if row is not None and row['registered']:
                            sh = fits_done[-1][1]
                    if res is not None:
                        _accumulate(out, res, inp.weight)
                        drizzle(out, inp, shift=sh)
                    if row is not None:
                        alignment.append(row)
                        _log(_fmt_row(row, (res[0].stop - res[0].start,
                                            res[1].stop - res[1].start)
                                      if res is not None else (0, 0)))
                del inp

            for out, cin, row in deferred:
                same = [f for s, f in fits_done if s == out.sca]
                if same:
                    sh, how = same[0], 'same output SCA'
                elif fits_done:
                    c = np.array([f(f.x0, f.y0) for _, f in fits_done])
                    sh = _Shift(0, 0, *np.median(c, axis=0))
                    how = 'exposure median'
                else:
                    sh, how = None, None
                res = _resample(out, cin, shift=sh)
                if res is None:
                    continue
                if sh is None:
                    row['note'] += '; no measured pair in this exposure, WCS only'
                else:
                    cx = (res[1].start + res[1].stop) / 2.0
                    cy = (res[0].start + res[0].stop) / 2.0
                    d = sh(cx, cy)
                    row.update(registered=True, dx_fit=round(float(d[0]), 3),
                               dy_fit=round(float(d[1]), 3))
                    row['note'] += f'; correction borrowed ({how})'
                _accumulate(out, res, cin.weight)
                drizzle(out, cin, shift=sh)
                alignment.append(row)
                _log(_fmt_row(row, res[2].shape))
            deferred.clear()

        written = []
        ext = 'fits.fz' if compress else 'fits'
        for sca in sorted(outputs):
            out = outputs[sca]
            sum_w = np.asarray(out.sum_w)
            covered = sum_w > 0
            with np.errstate(divide='ignore', invalid='ignore'):
                sci = np.where(covered, np.asarray(out.sum_wd) / sum_w,
                               np.nan).astype(np.float32)
                err = np.where(covered, np.sqrt(np.asarray(out.sum_w2v)) / sum_w,
                               np.nan).astype(np.float32)
            dq = np.where(covered, 0, _DO_NOT_USE).astype(np.uint32)
            nexp = np.asarray(out.nexp, dtype=np.int16)
            hdr = out.header.copy()
            hdr['NCOMBINE'] = (len(exposures), 'Exposures in the stack')
            hdr['STKMETH'] = ('reproject', 'roman-fits --stack method')
            hdr['STKPAD'] = (out.pad, 'Padding (px) around the reference SCA')
            hdr['STKWGHT'] = (weight, 'Stack weighting')
            hdr['STKREG'] = (bool(register), 'Inputs registered to reference')
            hdr['STKDSTRP'] = (_destripe_card(destripe),
                               'Row destripe window (rows); 0 = off')
            hdr['STKREF'] = (f'{ref_exp.visit_id}_{ref_exp.exposure:04d}',
                             'Reference exposure (grid + WCS)')
            hdr['BUNIT'] = 'DN/s'
            for j, e in enumerate(exposures[:999], start=1):
                hdr[f'STK{j:03d}'] = f'{e.visit_id}_{e.exposure:04d}'
            hdr['NEXPMAX'] = (int(nexp.max()) if nexp.size else 0,
                              'Most exposures on any pixel')
            if compress:
                hdul = fits.HDUList([
                    fits.PrimaryHDU(),
                    fits.CompImageHDU(data=sci, header=hdr,
                                      compression_type='RICE_1',
                                      tile_shape=(256, 256)),
                    fits.CompImageHDU(data=err, name='ERR',
                                      compression_type='RICE_1',
                                      tile_shape=(256, 256)),
                    fits.CompImageHDU(data=dq.astype(np.int32), name='DQ'),
                    fits.CompImageHDU(data=nexp, name='NEXP'),
                ])
            else:
                hdul = fits.HDUList([
                    fits.PrimaryHDU(data=sci, header=hdr),
                    fits.ImageHDU(data=err, name='ERR'),
                    fits.ImageHDU(data=dq, name='DQ'),
                    fits.ImageHDU(data=nexp, name='NEXP'),
                ])
            path = os.path.join(out_dir, f'sca_{sca:02d}.{ext}')
            _write_hdulist(hdul, path, overwrite=overwrite)
            frac = float(covered.mean())
            _log(f"  SCA {sca:02d}: wrote {path}  ({out.n}x{out.n}, "
                 f"{frac * 100:.1f}% covered, NEXP max {int(nexp.max())})")
            written.append(path)
            del sum_w, covered, sci, err, dq, nexp, hdul

        drizzled = _write_drizzles(drizzles, outputs, out_dir, exposures,
                                   ref_exp, weight, register, compress,
                                   overwrite, ext)
    finally:
        drizzles.clear()
        outputs.clear()
        shutil.rmtree(scratch, ignore_errors=True)

    for name, rows in (('stack_members.csv', members),
                       ('stack_alignment.csv', alignment)):
        if rows:
            with open(os.path.join(out_dir, name), 'w', newline='') as f:
                w = csv.DictWriter(f, fieldnames=list(rows[0]))
                w.writeheader()
                w.writerows(rows)
    n_out = sum(1 for r in alignment if not r['used'])
    _log(f"Reprojected stack done in {time.perf_counter() - t_start:.0f} s: "
         f"{len(written)} SCA(s), {len(alignment)} input pair(s)"
         + (f", {n_out} left out (see stack_alignment.csv)" if n_out else ''))
    return {'written': written, 'alignment': alignment, 'members': members,
            'drizzled': drizzled}


def _write_drizzles(drizzles, outputs, out_dir, exposures, ref_exp, weight,
                    register, compress, overwrite, ext):
    """Write the oversampled products into ``drizzle_xN/``."""
    if not drizzles:
        return []
    from roman_drizzle import plot_phases, write_inputs_csv

    scale = next(iter(drizzles.values())).s
    ddir = os.path.join(out_dir, f'drizzle_x{scale}')
    os.makedirs(ddir, exist_ok=True)
    extra = [('NCOMBINE', len(exposures), 'Exposures in the stack'),
             ('STKWGHT', weight, 'Stack weighting'),
             ('STKREG', bool(register), 'Inputs registered to reference'),
             ('STKREF', f'{ref_exp.visit_id}_{ref_exp.exposure:04d}',
              'Reference exposure (grid + WCS)')]
    extra += [(f'STK{j:03d}', f'{e.visit_id}_{e.exposure:04d}', '')
              for j, e in enumerate(exposures[:999], start=1)]
    written, rows = [], []
    for sca in sorted(drizzles):
        drz = drizzles[sca]
        path = os.path.join(ddir, f'sca_{sca:02d}.{ext}')
        info = drz.write(path, outputs[sca].header, compress=compress,
                         overwrite=overwrite, extra=extra)
        written.append(path)
        rows += drz.rows
        plot_phases(os.path.join(ddir, f'sca_{sca:02d}_phases.png'), drz.rows,
                    scale, title=f'SCA {sca:02d}: {info["n_inputs"]} inputs, '
                    f'{info["phase_cells"]}/{scale * scale} sub-pixel cells hit')
    write_inputs_csv(os.path.join(ddir, 'drizzle_inputs.csv'), rows)
    return written
