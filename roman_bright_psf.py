"""Bright-star PSF model with diffraction spikes, per filter and SCA.

Saturated stars on WFI show 12 diffraction spikes ("spiders") and a broad
halo that run for hundreds of pixels. roman-phot's ePSF (roman_epsf, 25 px)
and its bright-star zones (Fix B / G in roman_pointext_demo) know nothing
about their shape. This module builds a large model of them so they can be
predicted and masked (or subtracted).

The model starts from STPSF (the seed: telescope + WFI pupil for the filter
and SCA, field-dependent aberrations, distortion; one or a 3x3 grid of
positions per SCA) and is augmented with the saturated stars in real
exposures:

1. `seed`  : STPSF PSFs (2*half+1 px, detector sampled, sum = 1 over an
             infinite field) at the zone centres of each SCA.
2. `add`   : every saturated star in an exposure is fitted with the seed on
             its unsaturated wings (flux, local sky, sub-pixel centre); a
             flux-normalized, sky-subtracted stamp is saved per star.
3. `build` : per SCA, the stamps minus the seed at each star's position are
             combined (clipped, weighted mean). What STPSF misses is split
             into a smooth halo term (azimuthal median away from the
             spikes) and the significant per-pixel rest; the model is
             seed + correction for each zone. Past the stamp edge the model
             is extended analytically: a power-law halo plus one straight
             spike per direction with a power-law amplitude and a Gaussian
             cross-section, all measured from the model itself.
4. `mask`  : find and fit the saturated stars of an exposure with the
             model, render flux * model over the SCA and mask pixels where
             it exceeds `nsigma` x the sky rms. Writes the mask, a star
             table and a PNG (data, mask, data - model).

Library layout (LIB/F158/...): `seed_scaNN.fits`, `stars/scaNN/{exp}.fits`,
`model_scaNN.fits` + `model_scaNN.png`.

roman-phot uses a library with `--bright-psf LIB`: the predicted spikes and
halos are added to the detection mask (first pass, before detection).

STPSF is only needed for `seed` (and for `add`/`mask` when a seed is
missing); `pip install stpsf` and set STPSF_PATH to its data files.
"""
import argparse
import glob
import os
import sys
import warnings
from pathlib import Path

import numpy as np

STAMP_HALF = 256          # model is (2*half+1)^2 native px; STPSF beyond ~600 px aliases
SEED_OVERSAMPLE = 2       # STPSF oversampling, binned back to detector pixels (DET_DIST)
GRID_INSET_PIX = 32       # zone centres stay inside STPSF's tabulated field (see roman_photometry)
SAT_MIN_PIX = 9           # saturated cluster at least this many px -> star candidate
FIT_GAP_PIX = 3.0         # fit annulus starts this far outside the saturated core
FIT_WIDTH_PIX = 40.0      # ... and is this wide
FIT_CLIP = 5.0            # reject fit pixels (other sources) this many sigma off
FIT_MODEL_ERR = 0.15      # fractional model error added to the noise in the fit
STAR_MIN_SNR = 50.0       # fitted flux / its error, below -> not a saturated star
MIN_STARS = 3             # fewer stars on an SCA -> no empirical correction, seed only
MIN_COVER = 2             # fewer stars covering a pixel -> no correction there
STACK_CLIP = 4.0          # stamp pixels this many sigma off the median are dropped
CORR_NSIG = 3.0           # per-pixel correction kept where |delta| > this x its error
SPIKE_MIN_SEP_DEG = 4.0   # spikes closer than this are one spike
SPIKE_PEAK_RATIO = 4.0    # spike = azimuthal peak this many times the median level
EXT_R_FRAC = (0.5, 0.95)  # radii (x half) the extension is fitted over
EXT_R_MAX = 6000.0        # never render further than this (px)
SPIKE_SEARCH_DEG = 1.5    # look for each seed spike within this angle in a star stamp
AFFINE_R_FRAC = (0.4, 0.95)  # radii (x half) spike angles are measured over
MASK_NSIGMA = 2.0         # mask where flux * model > this x sky rms
MASK_CORE_GROW = 3        # px grown around each saturated core in the mask


# --------------------------------------------------------------------------
# Seed (STPSF)
# --------------------------------------------------------------------------

def zone_centres(grid, shape=(4088, 4088)):
    """(x, y) zone centres on an SCA: the centre for grid=1, else grid x grid."""
    ny, nx = shape
    if grid <= 1:
        return np.array([[(nx - 1) / 2.0, (ny - 1) / 2.0]])
    xs = np.linspace(GRID_INSET_PIX, nx - 1 - GRID_INSET_PIX, 2 * grid + 1)[1::2]
    ys = np.linspace(GRID_INSET_PIX, ny - 1 - GRID_INSET_PIX, 2 * grid + 1)[1::2]
    return np.array([(x, y) for y in ys for x in xs])


def stpsf_psf(filter_name, detector, x, y, half=STAMP_HALF):
    """STPSF PSF at detector position (x, y), detector sampled with
    distortion, (2*half+1)^2 px, star on the centre pixel. Same orientation
    as the L2 cal images (checked by eye on 1062 F158 WFI01)."""
    import stpsf
    import logging
    for name in ('stpsf', 'poppy'):
        logging.getLogger(name).setLevel(logging.ERROR)
    w = stpsf.WFI()
    w.filter = filter_name.upper()
    w.detector = detector
    w.detector_position = (float(x), float(y))
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        psf = w.calc_psf(fov_pixels=2 * half + 1, oversample=SEED_OVERSAMPLE)
    return np.asarray(psf['DET_DIST'].data, np.float32)


def lib_dir(lib, filter_name):
    return Path(lib) / filter_name.upper()


def seed_path(lib, filter_name, sca):
    return lib_dir(lib, filter_name) / f'seed_sca{int(sca):02d}.fits'


def model_path(lib, filter_name, sca):
    return lib_dir(lib, filter_name) / f'model_sca{int(sca):02d}.fits'


def make_seed(lib, filter_name, sca, *, grid=1, half=STAMP_HALF, quiet=False):
    """Compute and write the STPSF seed for one SCA. Returns its path."""
    from astropy.io import fits
    from astropy.table import Table
    zones = zone_centres(grid)
    cube = np.empty((len(zones), 2 * half + 1, 2 * half + 1), np.float32)
    for k, (x, y) in enumerate(zones):
        if not quiet:
            print(f'[bright-psf] STPSF {filter_name} WFI{int(sca):02d} zone {k + 1}/{len(zones)} '
                  f'at ({x:.0f}, {y:.0f})', file=sys.stderr)
        cube[k] = stpsf_psf(filter_name, f'WFI{int(sca):02d}', x, y, half)
    path = seed_path(lib, filter_name, sca)
    path.parent.mkdir(parents=True, exist_ok=True)
    hdr = fits.Header()
    hdr['FILTER'], hdr['SCA'], hdr['HALF'], hdr['GRID'] = filter_name.upper(), int(sca), half, grid
    hdr['ORIGIN'] = 'STPSF DET_DIST'
    zt = Table({'x': zones[:, 0], 'y': zones[:, 1]})
    fits.HDUList([fits.PrimaryHDU(cube, hdr), fits.BinTableHDU(zt, name='ZONES')]).writeto(
        path, overwrite=True)
    return path


def read_cube(path):
    """(cube, zones (n, 2), header, extras dict) from a seed or model file."""
    from astropy.io import fits
    from astropy.table import Table
    with fits.open(path) as h:
        cube = np.asarray(h[0].data, np.float32)
        hdr = h[0].header.copy()
        zt = Table.read(h['ZONES'])
        extras = {}
        for name in ('SPIKES', 'SEED', 'DELTA', 'NCOVER'):
            if name in h:
                extras[name] = (Table.read(h[name]) if name == 'SPIKES'
                                else np.asarray(h[name].data))
    zones = np.column_stack([zt['x'], zt['y']]).astype(float)
    halo = {c: np.asarray(zt[c], float) for c in ('halo_amp', 'halo_slope') if c in zt.colnames}
    return cube, zones, hdr, dict(extras, **halo)


# --------------------------------------------------------------------------
# Model object: stamp + analytic extension
# --------------------------------------------------------------------------

class BrightPSF:
    """A seed or model file: one stamp per zone plus the analytic extension
    past the stamp edge. `zone(x, y)` is the nearest zone."""

    def __init__(self, cube, zones, ext=None):
        self.cube = cube
        self.zones = zones
        self.half = cube.shape[-1] // 2
        self.ext = ext if ext is not None else [extension_params(c) for c in cube]

    @classmethod
    def load(cls, path):
        cube, zones, hdr, x = read_cube(path)
        ext = None
        if 'SPIKES' in x and 'halo_amp' in x:
            sp = x['SPIKES']
            ext = []
            for k in range(len(zones)):
                s = sp[sp['zone'] == k]
                ext.append(dict(halo_amp=float(x['halo_amp'][k]), halo_slope=float(x['halo_slope'][k]),
                                theta=np.asarray(s['theta_deg'], float), amp=np.asarray(s['amp'], float),
                                slope=np.asarray(s['slope'], float), sigma=np.asarray(s['sigma'], float)))
        return cls(cube, zones, ext)

    def zone(self, x, y):
        return int(np.argmin(np.hypot(self.zones[:, 0] - x, self.zones[:, 1] - y)))

    def stamp(self, x, y, frac=(0.0, 0.0)):
        """Zone stamp for (x, y), shifted by the sub-pixel `frac` (dx, dy)."""
        from scipy import ndimage as ndi
        s = self.cube[self.zone(x, y)]
        if abs(frac[0]) < 1e-3 and abs(frac[1]) < 1e-3:
            return s
        return ndi.shift(s, (frac[1], frac[0]), order=1, mode='constant', cval=0.0)

    def reach(self, flux, level, x=0.0, y=0.0):
        """Radius (px) beyond which flux * model stays below `level`."""
        e = self.ext[self.zone(x, y)]
        r = [self.half]
        if e['halo_amp'] > 0:
            r.append((flux * e['halo_amp'] / level) ** (1.0 / e['halo_slope']))
        for a, p in zip(e['amp'], e['slope']):
            if a > 0:
                r.append((flux * a / level) ** (1.0 / p))
        return float(np.clip(max(r), self.half, EXT_R_MAX))

    def render_into(self, img, flux, x, y, *, r_max=None):
        """Add flux * model of a star at (x, y) into `img` (in place), out to
        `r_max` px (stamp only if r_max <= half)."""
        ny, nx = img.shape
        h = self.half
        xi, yi = int(np.floor(x + 0.5)), int(np.floor(y + 0.5))
        st = self.stamp(x, y, (x - xi, y - yi)) * np.float32(flux)
        y0, y1, x0, x1 = yi - h, yi + h + 1, xi - h, xi + h + 1
        cy0, cy1, cx0, cx1 = max(y0, 0), min(y1, ny), max(x0, 0), min(x1, nx)
        if cy0 < cy1 and cx0 < cx1:
            img[cy0:cy1, cx0:cx1] += st[cy0 - y0:cy1 - y0, cx0 - x0:cx1 - x0]
        if r_max is None or r_max <= h:
            return
        R = int(np.ceil(r_max))
        by0, by1, bx0, bx1 = max(yi - R, 0), min(yi + R + 1, ny), max(xi - R, 0), min(xi + R + 1, nx)
        if by0 >= by1 or bx0 >= bx1:
            return
        e = self.ext[self.zone(x, y)]
        xs = np.arange(bx0, bx1, dtype=np.float32)
        for c0 in range(by0, by1, 256):   # row chunks: a full-SCA box is 16 Mpx
            c1 = min(c0 + 256, by1)
            yy, xx = np.meshgrid(np.arange(c0, c1, dtype=np.float32), xs, indexing='ij')
            outside = (np.abs(xx - xi) > h) | (np.abs(yy - yi) > h)
            if not outside.any():
                continue
            img[c0:c1, bx0:bx1] += np.where(
                outside, np.float32(flux) * extension_eval(e, xx - np.float32(x), yy - np.float32(y)), 0.0)


def _polar(img, r, theta_deg):
    """Bilinear samples of a centred stamp at radii r (n_r) x angles (n_t)."""
    from scipy import ndimage as ndi
    h = img.shape[0] // 2
    t = np.deg2rad(theta_deg)
    xx = h + r[:, None] * np.cos(t)[None, :]
    yy = h + r[:, None] * np.sin(t)[None, :]
    return ndi.map_coordinates(img, [yy.ravel(), xx.ravel()], order=1,
                               mode='nearest').reshape(len(r), len(t))


def extension_params(stamp, spike_theta=None):
    """Halo power law + spikes (angle, power law along, Gaussian across),
    measured on a model stamp over radii EXT_R_FRAC x half.

    Diffraction spikes from straight struts keep a constant width in pixels
    and fall as a power of r, so past the stamp each spike is a straight
    line with a Gaussian cross-section. Angles are degrees counter-clockwise
    from +x in the image (x right, y up with origin='lower')."""
    h = stamp.shape[0] // 2
    r = np.arange(EXT_R_FRAC[0] * h, EXT_R_FRAC[1] * h, 1.0)
    th = np.arange(0.0, 360.0, 0.05)
    P = _polar(stamp, r, th)
    halo = np.median(P, axis=1)
    ok = halo > 0
    if ok.sum() > 5:
        q, la = np.polyfit(np.log(r[ok]), np.log(halo[ok]), 1)
        halo_slope, halo_amp = float(-q), float(np.exp(la))
    else:
        halo_slope, halo_amp = 3.0, 0.0
    halo_fit = halo_amp * r ** -halo_slope
    prof = np.median((P - halo_fit[:, None]) * (r ** 2)[:, None], axis=0)
    base = np.median(np.abs(prof)) + 1e-30
    # Peaks: local maxima on a circular profile, strongest first.
    n = len(th)
    sep = int(round(SPIKE_MIN_SEP_DEG / 0.05))
    order = np.argsort(prof)[::-1]
    taken = np.zeros(n, bool)
    peaks = []
    for i in order:
        if prof[i] < SPIKE_PEAK_RATIO * base:
            break
        if taken[i]:
            continue
        peaks.append(i)
        taken[(np.arange(i - sep, i + sep + 1)) % n] = True
    theta, amp, slope, sigma = [], [], [], []
    if spike_theta is None:
        angles = []
        for i in sorted(peaks):
            # Parabolic refinement of the angle.
            y0, y1, y2 = prof[(i - 1) % n], prof[i], prof[(i + 1) % n]
            den = y0 - 2 * y1 + y2
            angles.append(th[i] + (0.5 * (y0 - y2) / den * 0.05 if den < 0 else 0.0))
    else:
        angles = list(spike_theta)   # from the (noise-free) seed: noise makes fake peaks
    for t0 in angles:
        # Along the spike: excess over the halo vs r.
        a = _polar(stamp, r, np.array([t0]))[:, 0] - halo_fit
        good = a > 0
        if good.sum() < 10:
            continue
        p, la = np.polyfit(np.log(r[good]), np.log(a[good]), 1)
        p = float(np.clip(-p, 1.0, 4.0))
        # Amplitude refitted at the clipped slope, weighted to the outer radii.
        A = float(np.exp(np.median(np.log(a[good]) + p * np.log(r[good]))))
        # Across: perpendicular offsets at the outer radii.
        d = np.arange(-8.0, 8.25, 0.25)
        tr = np.deg2rad(t0)
        rr = r[r > 0.75 * h][::8]
        xs = h + rr[:, None] * np.cos(tr) - d[None, :] * np.sin(tr)
        ys = h + rr[:, None] * np.sin(tr) + d[None, :] * np.cos(tr)
        from scipy import ndimage as ndi
        cut = ndi.map_coordinates(stamp, [ys.ravel(), xs.ravel()], order=1).reshape(xs.shape)
        cut = (cut - np.median(cut[:, np.abs(d) > 6], axis=1, keepdims=True)).mean(axis=0)
        cut = np.clip(cut, 0, None)
        s = float(np.sqrt(np.sum(cut * d ** 2) / cut.sum())) if cut.sum() > 0 else 1.0
        theta.append(float(t0 % 360.0))
        amp.append(A)
        slope.append(p)
        sigma.append(float(np.clip(s, 0.5, 4.0)))
    return dict(halo_amp=halo_amp, halo_slope=halo_slope, theta=np.array(theta),
                amp=np.array(amp), slope=np.array(slope), sigma=np.array(sigma))


def extension_eval(e, dx, dy):
    """Analytic model (per unit flux) at offsets dx, dy from the star."""
    r = np.hypot(dx, dy).astype(np.float32)
    r = np.maximum(r, 1.0)
    out = (e['halo_amp'] * r ** -e['halo_slope']).astype(np.float32)
    for t, a, p, s in zip(e['theta'], e['amp'], e['slope'], e['sigma']):
        c, sn = np.float32(np.cos(np.deg2rad(t))), np.float32(np.sin(np.deg2rad(t)))
        along = dx * c + dy * sn
        perp = -dx * sn + dy * c
        out += np.where(along > 0, np.float32(a) * r ** np.float32(-p)
                        * np.exp(np.float32(-0.5 / s ** 2) * perp * perp), 0.0).astype(np.float32)
    return out


# --------------------------------------------------------------------------
# Finding and fitting saturated stars
# --------------------------------------------------------------------------

def sky_stats(data, dq):
    """Global sky level and rms of good pixels (sigma-clipped)."""
    from astropy.stats import sigma_clipped_stats
    import roman_photometry as rp
    good = np.isfinite(data)
    if dq is not None:
        good &= (dq & rp.DEFAULT_BAD_BITS) == 0
    v = data[good][::17]
    _, med, std = sigma_clipped_stats(v, sigma=3.0, maxiters=5)
    return float(med), float(std)


def bad_pixels(data, dq):
    import roman_photometry as rp
    bad = ~np.isfinite(data)
    if dq is not None:
        bad |= (dq & (rp.DEFAULT_BAD_BITS | rp.DQ_HOT | rp.DQ_WARM)) > 0
    return bad


def saturated_clusters(dq, min_pix=SAT_MIN_PIX):
    """(x, y, n_sat, r_core) of saturated clusters that are not reference
    defects (DEAD / HOT / WARM / LOW_QE carry SATURATED too)."""
    from scipy import ndimage as ndi
    import roman_photometry as rp
    if dq is None:
        return np.zeros((0, 4))
    dq = np.asarray(dq).astype(np.uint32)
    sat = (dq & rp.DQ_SATURATED) > 0
    defect = (dq & (rp.DQ_DEAD | rp.DQ_HOT | rp.DQ_WARM | rp.DQ_LOW_QE)) > 0
    lab, n = ndi.label(ndi.binary_dilation(sat & ~defect))
    if n == 0:
        return np.zeros((0, 4))
    idx = np.arange(1, n + 1)
    nsat = ndi.sum(sat & ~defect, lab, idx)
    keep = nsat >= min_pix
    if not keep.any():
        return np.zeros((0, 4))
    cy, cx = np.array(ndi.center_of_mass(sat & ~defect, lab, idx[keep])).T
    ns = nsat[keep]
    return np.column_stack([cx, cy, ns, np.sqrt(ns / np.pi)])


def fit_star(data, err, bad, x0, y0, r_core, model, *, sky=0.0, rms=None, others=()):
    """Fit flux and sub-pixel centre of a saturated star on its unsaturated
    wings (annulus r_core+FIT_GAP .. +FIT_WIDTH px), sky fixed at `sky`.
    A free sky in that annulus soaked up the halo (real halos differ from
    STPSF's) and over-subtracted every stamp; see `ring_sky`.

    `others` = [(x, y, r)] discs to leave out (other saturated stars).
    Returns a dict (flux, flux_err, sky, x, y, chi2r, n_pix) or None."""
    from scipy import ndimage as ndi
    from scipy.optimize import minimize
    ny, nx = data.shape
    r_in = r_core + FIT_GAP_PIX
    r_out = r_in + FIT_WIDTH_PIX
    R = int(np.ceil(r_out)) + 2
    xi, yi = int(np.floor(x0 + 0.5)), int(np.floor(y0 + 0.5))
    y_lo, y_hi, x_lo, x_hi = max(yi - R, 0), min(yi + R + 1, ny), max(xi - R, 0), min(xi + R + 1, nx)
    d = data[y_lo:y_hi, x_lo:x_hi].astype(np.float64)
    e = (err[y_lo:y_hi, x_lo:x_hi].astype(np.float64) if err is not None
         else np.full(d.shape, rms if rms else np.nanstd(d)))
    use = ~bad[y_lo:y_hi, x_lo:x_hi] & np.isfinite(d) & np.isfinite(e) & (e > 0)
    yy, xx = np.mgrid[y_lo:y_hi, x_lo:x_hi]
    rr = np.hypot(xx - x0, yy - y0)
    use &= (rr >= r_in) & (rr <= r_out)
    for ox, oy, orad in others:
        use &= np.hypot(xx - ox, yy - oy) > orad + FIT_GAP_PIX + 2
    if use.sum() < 50:
        return None
    h = model.half
    base = model.cube[model.zone(x0, y0)]
    # Model box covering the data box, before the sub-pixel shift.
    sub = base[h - R - 2:h + R + 3, h - R - 2:h + R + 3]
    oy, ox = y_lo - (yi - R - 2), x_lo - (xi - R - 2)

    def model_box(fx, fy):
        m = ndi.shift(sub, (fy, fx), order=3, mode='constant', cval=0.0)
        return m[oy:oy + d.shape[0], ox:ox + d.shape[1]]

    keep = use.copy()

    def solve(fx, fy, w_extra=None):
        m = model_box(fx, fy)
        k = keep
        mk, dk = m[k], d[k] - sky
        var = e[k] ** 2 if w_extra is None else e[k] ** 2 + w_extra[k]
        w = 1.0 / var
        AtA = float(np.sum(mk * mk * w))
        if AtA <= 0:
            return None
        cov = np.array([[1.0 / AtA]])
        f = float(np.sum(mk * dk * w)) / AtA
        res = dk - f * mk
        return f, sky, float(np.sum(res ** 2 * w)), cov, m

    fx, fy = x0 - xi, y0 - yi
    for _ in range(2):
        out = solve(fx, fy)
        if out is None:
            return None
        f = out[0]
        extra = (FIT_MODEL_ERR * f * out[4]) ** 2
        def cost(p):
            o = solve(p[0], p[1], extra)
            return np.inf if o is None else o[2]
        opt = minimize(cost, [fx, fy], method='Nelder-Mead',
                       options=dict(xatol=0.02, fatol=1e-3, maxiter=80))
        fx, fy = float(np.clip(opt.x[0], fx - 1.5, fx + 1.5)), float(np.clip(opt.x[1], fy - 1.5, fy + 1.5))
        f, s, chi2, cov, m = solve(fx, fy, extra)
        resid = (d - sky - f * m) / np.sqrt(e ** 2 + extra)
        keep = use & (np.abs(resid) < FIT_CLIP)
    f, s, chi2, cov, m = solve(fx, fy, (FIT_MODEL_ERR * f * m) ** 2)
    n = int(keep.sum())
    return dict(flux=float(f), flux_err=float(np.sqrt(cov[0, 0])), sky=float(s),
                x=xi + fx, y=yi + fy, chi2r=chi2 / max(n - 3, 1), n_pix=n,
                r_in=float(r_in), r_out=float(r_out))


SKY_RING = (1.1, 1.4)      # local sky ring (x half), after subtracting the model there


def ring_sky(data, bad, x, y, flux, model, sky0):
    """Local sky around a star: sigma-clipped median of data - flux*model in
    a ring at SKY_RING x half (spikes and halo there come from the model's
    extension). Falls back to `sky0`."""
    from astropy.stats import sigma_clipped_stats
    ny, nx = data.shape
    r0, r1 = SKY_RING[0] * model.half, SKY_RING[1] * model.half
    R = int(np.ceil(r1))
    xi, yi = int(round(x)), int(round(y))
    y_lo, y_hi, x_lo, x_hi = max(yi - R, 0), min(yi + R + 1, ny), max(xi - R, 0), min(xi + R + 1, nx)
    yy, xx = np.mgrid[y_lo:y_hi:2, x_lo:x_hi:2]
    rr = np.hypot(xx - x, yy - y)
    d = data[y_lo:y_hi:2, x_lo:x_hi:2]
    ok = (rr >= r0) & (rr <= r1) & ~bad[y_lo:y_hi:2, x_lo:x_hi:2] & np.isfinite(d)
    if ok.sum() < 200:
        return sky0
    pred = flux * extension_eval(model.ext[model.zone(x, y)], (xx - x)[ok].astype(np.float32),
                                 (yy - y)[ok].astype(np.float32))
    _, med, _ = sigma_clipped_stats(d[ok] - pred, sigma=3.0, maxiters=5)
    return float(med) if np.isfinite(med) else sky0


def find_and_fit(data, err, dq, model, *, rms=None, sky=None, min_pix=SAT_MIN_PIX,
                 min_snr=STAR_MIN_SNR):
    """Saturated stars of one SCA fitted with `model`. Returns an astropy
    Table (x, y, flux, flux_err, sky, chi2r, n_pix, n_sat, r_core)."""
    from astropy.table import Table
    cols = ('x', 'y', 'flux', 'flux_err', 'sky', 'chi2r', 'n_pix', 'n_sat', 'r_core')
    cl = saturated_clusters(dq, min_pix)
    if rms is None or sky is None:
        sky0, rms0 = sky_stats(data, dq)
        rms = rms0 if rms is None else rms
        sky = sky0 if sky is None else sky
    bad = bad_pixels(data, dq)
    rows = []
    for i, (x, y, ns, rc) in enumerate(cl):
        others = [(cl[j, 0], cl[j, 1], cl[j, 3]) for j in range(len(cl))
                  if j != i and np.hypot(cl[j, 0] - x, cl[j, 1] - y) < rc + FIT_GAP_PIX + FIT_WIDTH_PIX + cl[j, 3] + 10]
        try:
            f = fit_star(data, err, bad, x, y, rc, model, sky=sky, rms=rms, others=others)
            if f is not None and f['flux'] > 0:
                s_loc = ring_sky(data, bad, f['x'], f['y'], f['flux'], model, sky)
                f = fit_star(data, err, bad, f['x'], f['y'], rc, model, sky=s_loc, rms=rms,
                             others=others)
        except Exception:
            f = None
        if f is None or not np.isfinite(f['flux']) or f['flux'] <= 0:
            continue
        if f['flux'] / max(f['flux_err'], 1e-30) < min_snr:
            continue
        rows.append((f['x'], f['y'], f['flux'], f['flux_err'], f['sky'], f['chi2r'],
                     f['n_pix'], int(ns), float(rc)))
    if not rows:
        return Table(names=cols, dtype=[float] * 6 + [int, int, float])
    return Table(rows=rows, names=cols)


# --------------------------------------------------------------------------
# Stamps (add) and the empirical model (build)
# --------------------------------------------------------------------------

def cut_stamps(data, dq, stars, half, *, sky_rms):
    """Flux-normalized, sky-subtracted stamps centred on each star (bilinear
    sub-pixel shift), NaN where bad, off the SCA, or on another saturated
    star. Returns (n, 2h+1, 2h+1) float32."""
    from scipy import ndimage as ndi
    ny, nx = data.shape
    bad = bad_pixels(data, dq)
    S = 2 * half + 1
    out = np.full((len(stars), S, S), np.nan, np.float32)
    for k, s in enumerate(stars):
        xi, yi = int(np.floor(s['x'] + 0.5)), int(np.floor(s['y'] + 0.5))
        y0, x0 = yi - half - 1, xi - half - 1
        box = np.full((S + 2, S + 2), np.nan, np.float32)
        cy0, cy1, cx0, cx1 = max(y0, 0), min(y0 + S + 2, ny), max(x0, 0), min(x0 + S + 2, nx)
        v = data[cy0:cy1, cx0:cx1].astype(np.float32).copy()
        v[bad[cy0:cy1, cx0:cx1]] = np.nan
        box[cy0 - y0:cy1 - y0, cx0 - x0:cx1 - x0] = v
        yy, xx = np.mgrid[y0:y0 + S + 2, x0:x0 + S + 2]
        for j, o in enumerate(stars):
            if j != k and abs(o['x'] - s['x']) < half + 40 and abs(o['y'] - s['y']) < half + 40:
                box[np.hypot(xx - o['x'], yy - o['y']) < o['r_core'] + 3 * FIT_GAP_PIX] = np.nan
        box[np.hypot(xx - s['x'], yy - s['y']) < s['r_core'] + 1] = np.nan
        ok = np.isfinite(box)
        fx, fy = s['x'] - xi, s['y'] - yi
        num = ndi.shift(np.where(ok, box - s['sky'], 0.0), (-fy, -fx), order=1)
        den = ndi.shift(ok.astype(np.float32), (-fy, -fx), order=1)
        st = np.where(den > 0.99, num / np.maximum(den, 1e-6), np.nan)[1:-1, 1:-1]
        out[k] = st / s['flux']
    return out


def stars_path(lib, filter_name, sca, exp_label):
    return lib_dir(lib, filter_name) / 'stars' / f'sca{int(sca):02d}' / f'{exp_label}.fits'


def write_stars(path, stamps, stars, sky_rms, meta):
    from astropy.io import fits
    path.parent.mkdir(parents=True, exist_ok=True)
    hdr = fits.Header()
    for k, v in meta.items():
        hdr[k[:8].upper()] = v
    hdr['SKYRMS'] = sky_rms
    t = stars.copy()
    t['noise'] = sky_rms / np.asarray(t['flux'], float)   # stamp noise in normalized units
    fits.HDUList([fits.PrimaryHDU(stamps.astype(np.float32), hdr),
                  fits.BinTableHDU(t, name='STARS')]).writeto(path, overwrite=True)


def _azimuthal_median(img, mask, half):
    """Median of img over each 1-px annulus, ignoring mask/NaN; (half+1,)."""
    S = 2 * half + 1
    yy, xx = np.mgrid[:S, :S]
    rb = np.rint(np.hypot(xx - half, yy - half)).astype(int)
    ok = np.isfinite(img) & ~mask & (rb <= half)
    prof = np.full(half + 1, np.nan)
    rv, vv = rb[ok], img[ok]
    o = np.argsort(rv, kind='stable')
    rv, vv = rv[o], vv[o]
    cuts = np.searchsorted(rv, np.arange(half + 2))
    for i in range(half + 1):
        seg = vv[cuts[i]:cuts[i + 1]]
        if len(seg) >= 8:
            prof[i] = np.median(seg)
    return prof, rb


def spike_offsets(stamp, theta, half):
    """Angle (deg) of each seed spike `theta` in a star stamp, minus theta:
    peak of the median over AFFINE_R_FRAC radii within SPIKE_SEARCH_DEG.
    NaN where no clear peak."""
    r = np.arange(AFFINE_R_FRAC[0] * half, AFFINE_R_FRAC[1] * half, 1.0)
    step = 0.02
    out = np.full(len(theta), np.nan)
    img = np.nan_to_num(stamp, nan=0.0)
    for k, t in enumerate(theta):
        th = np.arange(t - SPIKE_SEARCH_DEG, t + SPIKE_SEARCH_DEG + step / 2, step)
        prof = np.median(_polar(img, r, th), axis=0)
        i = int(np.argmax(prof))
        if 2 <= i <= len(th) - 3 and prof[i] > np.median(prof) + 3 * 1.4826 * np.median(
                np.abs(prof - np.median(prof))):
            y0, y1, y2 = prof[i - 1], prof[i], prof[i + 1]
            den = y0 - 2 * y1 + y2
            out[k] = th[i] - t + (0.5 * (y0 - y2) / den * step if den < 0 else 0.0)
    return out


def _affine(p):
    """2x2 map (x, y order) with unit trace-normalized scale: rotation,
    aspect and shear from p = (a, b, c)."""
    a, b, c = p
    return np.array([[1.0 + a, b], [c, 1.0 - a]])


def fit_spike_affine(theta, offsets):
    """Linear map A (2x2, x/y order) taking the seed's spike directions to
    the measured ones (angles only, so overall scale is not constrained).
    `offsets` (n_stars, n_spikes) deg; uses the per-spike median over the
    stars where the spike is seen (faint stars show none past ~100 px)."""
    from scipy.optimize import least_squares
    med = np.nanmedian(offsets, axis=0)
    ok = np.isfinite(med) & (np.sum(np.isfinite(offsets), axis=0) >= 2)
    if ok.sum() < 4:
        return np.eye(2), dict(n_spikes=int(ok.sum()), rms_before=np.nan, rms_after=np.nan)
    t = np.deg2rad(np.asarray(theta)[ok])
    target = np.deg2rad(np.asarray(theta)[ok] + med[ok])
    u = np.vstack([np.cos(t), np.sin(t)])

    def resid(p):
        v = _affine(p) @ u
        return np.angle(np.exp(1j * (np.arctan2(v[1], v[0]) - target)))

    sol = least_squares(resid, [0.0, 0.0, 0.0])
    A = _affine(sol.x)
    return A, dict(n_spikes=int(ok.sum()), rms_before=float(np.degrees(np.sqrt(np.mean(resid([0, 0, 0]) ** 2)))),
                   rms_after=float(np.degrees(np.sqrt(np.mean(sol.fun ** 2)))))


def warp_cube(cube, A):
    """Seed stamps mapped through A about the centre pixel (flux kept)."""
    from scipy import ndimage as ndi
    h = cube.shape[-1] // 2
    Ainv = np.linalg.inv(A)
    M = Ainv[::-1, ::-1]                     # (y, x) order for ndimage
    off = np.array([h, h]) - M @ np.array([h, h])
    out = np.empty_like(cube)
    for k, c in enumerate(cube):
        out[k] = ndi.affine_transform(c, M, offset=off, order=3, mode='constant', cval=0.0)
        out[k] *= c.sum() / max(out[k].sum(), 1e-30)
    return np.maximum(out, 0.0).astype(np.float32)


def build_model(seed, stamps, stars, *, quiet=False):
    """Empirical correction to the seed from saturated-star stamps.

    Returns (model cube, delta, ncover, info). delta = clipped weighted mean
    of (stamp - seed at the star's zone); split into a smooth halo term (its
    azimuthal median away from the spikes, smoothed) and the per-pixel rest,
    kept where significant at CORR_NSIG."""
    from scipy import ndimage as ndi
    half = seed.half
    n = len(stamps)
    info = dict(n_stars=n)
    if n < MIN_STARS:
        info['reason'] = f'only {n} stars (< {MIN_STARS}): seed only'
        return seed.cube.copy(), np.zeros(seed.cube.shape[1:], np.float32), \
            np.zeros(seed.cube.shape[1:], np.int16), info
    # Geometry: the real spikes sit up to ~0.6 deg off STPSF's (1062 F158
    # WFI01: opposite spikes move together, so a linear map, not centring).
    theta = seed.ext[len(seed.zones) // 2]['theta']
    offs = np.array([spike_offsets(st, theta, half) for st in stamps])
    A, ainfo = fit_spike_affine(theta, offs)
    info.update(affine=A, **{f'spike_{k}': v for k, v in ainfo.items()})
    seed = BrightPSF(warp_cube(seed.cube, A), seed.zones)
    noise = np.asarray(stars['noise'], np.float32)
    zi = np.array([seed.zone(x, y) for x, y in zip(stars['x'], stars['y'])])
    D = (stamps - seed.cube[zi]).astype(np.float32)
    med = np.nanmedian(D, axis=0)
    mad = 1.4826 * np.nanmedian(np.abs(D - med), axis=0)
    keep = np.isfinite(D) & (np.abs(D - med) <= STACK_CLIP
                             * np.sqrt(mad[None] ** 2 + noise[:, None, None] ** 2))
    # Weights 1/noise^2 rescaled to the best star (float32-safe).
    wn = (noise.min() / noise) ** 2
    W = np.einsum('i,ijk->jk', wn, keep.astype(np.float32))
    ncover = keep.sum(axis=0).astype(np.int16)
    num = np.einsum('i,ijk->jk', wn, np.where(keep, D, np.float32(0.0)))
    delta = np.where(W > 0, num / np.maximum(W, 1e-12), 0.0)
    derr = np.where(W > 0, noise.min() / np.sqrt(np.maximum(W, 1e-12)), np.inf)
    covered = ncover >= MIN_COVER
    delta = np.where(covered, delta, 0.0)
    # Spikes and rings of the seed: brighter than 2x the seed's own annulus median.
    s0 = seed.cube[len(seed.zones) // 2]
    sprof, rb = _azimuthal_median(s0, np.zeros(s0.shape, bool), half)
    spiky = s0 > 2.0 * sprof[np.minimum(rb, half)]
    hprof, _ = _azimuthal_median(np.where(covered, delta, np.nan), spiky, half)
    # Smooth the halo profile; no correction inside the innermost covered radius.
    good = np.isfinite(hprof)
    halo = np.zeros(half + 1)
    if good.sum() > 10:
        rr = np.arange(half + 1)
        h_i = np.interp(rr, rr[good], hprof[good])
        h_s = ndi.median_filter(h_i, size=9, mode='nearest')
        h_s = ndi.uniform_filter1d(h_s, 9, mode='nearest')
        r_first = rr[good][0]
        halo = np.where(rr >= r_first, h_s, 0.0)
    halo_img = halo[np.minimum(rb, half)] * (rb <= half)
    # Outside the stamp's inscribed circle the halo term continues at the
    # edge value (the corners have no annulus of their own).
    halo_img = np.where(rb > half, halo[half], halo_img)
    # The per-pixel term uses the median over stars, not the weighted mean:
    # weights go as flux^2, so the brightest star's neighbours (galaxies,
    # stars) leaked into the model. Significance from the scatter between
    # stars (MAD / sqrt(n)), 3x3 smoothed.
    n_ok = np.sum(np.isfinite(D), axis=0)
    rest = np.where(covered & (n_ok >= MIN_STARS), np.nan_to_num(med) - halo_img, 0.0)
    rest_s = ndi.uniform_filter(rest, 3)
    err_s = np.nan_to_num(1.2533 * mad / np.sqrt(np.maximum(n_ok, 1)), nan=np.inf) / 3.0
    sig_rest = np.where(np.abs(rest_s) > CORR_NSIG * np.maximum(err_s, derr / 3.0), rest, 0.0)
    corr = (halo_img + sig_rest).astype(np.float32)
    cube = seed.cube + corr[None]
    # Never negative: the wings of a PSF.
    floor = 0.0
    cube = np.maximum(cube, floor).astype(np.float32)
    info['seed_warped'] = seed.cube
    info.update(n_covered_px=int(covered.sum()), halo_r=np.arange(half + 1), halo_corr=halo,
                frac_rest_px=float((sig_rest != 0).sum() / max(covered.sum(), 1)),
                median_noise=float(np.median(noise)))
    return cube, delta.astype(np.float32), ncover, info


def write_model(path, cube, zones, *, seed_cube, delta, ncover, info, hdr_extra=None):
    from astropy.io import fits
    from astropy.table import Table
    sw = info.get('seed_warped', seed_cube)
    ext = [extension_params(c, spike_theta=extension_params(w)['theta']) for c, w in zip(cube, sw)]
    zt = Table({'x': zones[:, 0], 'y': zones[:, 1],
                'halo_amp': [e['halo_amp'] for e in ext],
                'halo_slope': [e['halo_slope'] for e in ext]})
    rows = [(k, t, a, p, s) for k, e in enumerate(ext)
            for t, a, p, s in zip(e['theta'], e['amp'], e['slope'], e['sigma'])]
    st = Table(rows=rows, names=('zone', 'theta_deg', 'amp', 'slope', 'sigma'),
               dtype=(int, float, float, float, float))
    hdr = fits.Header()
    hdr['NSTARS'] = info.get('n_stars', 0)
    hdr['HALF'] = cube.shape[-1] // 2
    if info.get('reason'):
        hdr['NOTE'] = info['reason'][:68]
    if 'affine' in info:
        A = info['affine']
        hdr['AFF_XX'], hdr['AFF_XY'], hdr['AFF_YX'], hdr['AFF_YY'] = (float(v) for v in A.ravel())
        if np.isfinite(info['spike_rms_before']):
            hdr['SPK_RMS0'] = (info['spike_rms_before'], 'deg, seed vs stars spike angles')
            hdr['SPK_RMS1'] = (info['spike_rms_after'], 'deg, after the linear map')
        hdr['SPK_N'] = (info['spike_n_spikes'], 'spikes used for the linear map')
    for k, v in (hdr_extra or {}).items():
        hdr[k] = v
    path.parent.mkdir(parents=True, exist_ok=True)
    fits.HDUList([fits.PrimaryHDU(cube, hdr), fits.BinTableHDU(zt, name='ZONES'),
                  fits.BinTableHDU(st, name='SPIKES'),
                  fits.ImageHDU(seed_cube, name='SEED'), fits.ImageHDU(delta, name='DELTA'),
                  fits.ImageHDU(ncover, name='NCOVER')]).writeto(path, overwrite=True)
    return BrightPSF(cube, zones, ext)


def plot_model(path_png, model, seed, stamps, stars, info, title):
    """Seed, model, stacked data (log) and profiles: azimuthal median and
    along the strongest spike, seed vs model vs stack."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    half = model.half
    zc = len(model.zones) // 2
    m, s = model.cube[zc], seed.cube[zc]
    stack = np.nanmedian(stamps, axis=0) if len(stamps) else np.full(m.shape, np.nan)
    fig, ax = plt.subplots(1, 4, figsize=(20, 5))
    vmax = np.log10(max(np.nanmax(s), 1e-12))
    for a, img, t in zip(ax[:3], (s, m, stack), ('STPSF seed', 'model', f'median of {len(stamps)} stars')):
        a.imshow(np.log10(np.clip(img, 1e-12, None)), origin='lower', vmin=vmax - 7.5, vmax=vmax - 1,
                 cmap='magma')
        a.set_title(t)
        a.set_xticks([]); a.set_yticks([])
    r = np.arange(4.0, half * 0.97)
    for img, lab, c in ((s, 'seed', 'C0'), (m, 'model', 'C1'), (stack, 'stars (median)', 'k')):
        if not np.isfinite(img).any():
            continue
        P = _polar(np.nan_to_num(img, nan=0.0), r, np.arange(0, 360, 0.5))
        ax[3].loglog(r, np.median(P, axis=1), color=c, label=f'{lab}: azimuthal median')
    e = model.ext[zc]
    if len(e['theta']):
        k = int(np.argmax(e['amp']))
        for img, lab, c in ((s, 'seed', 'C0'), (m, 'model', 'C1'), (stack, 'stars', 'k')):
            if np.isfinite(img).any():
                ax[3].loglog(r, _polar(np.nan_to_num(img, nan=0.0), r, np.array([e['theta'][k]]))[:, 0],
                             color=c, ls=':', label=f'{lab}: spike {e["theta"][k]:.1f}°')
        rx = np.arange(half, 4 * half, 4.0)
        ax[3].loglog(rx, e['amp'][k] * rx ** -e['slope'][k], color='C1', ls='--',
                     label=f'extension: spike r^-{e["slope"][k]:.2f}')
        ax[3].loglog(rx, e['halo_amp'] * rx ** -e['halo_slope'], color='C1', ls='-.',
                     label=f'extension: halo r^-{e["halo_slope"]:.2f}')
    ax[3].set_xlabel('r (px)')
    ax[3].set_ylabel('per unit flux')
    ax[3].legend(fontsize=7)
    ax[3].grid(alpha=0.3)
    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(path_png, dpi=80)
    plt.close(fig)


# --------------------------------------------------------------------------
# Mask
# --------------------------------------------------------------------------

def predict(shape, stars, model, *, level):
    """flux * model of every star on an SCA, out to where it drops below
    `level` (float32 image)."""
    img = np.zeros(shape, np.float32)
    for s in stars:
        r = model.reach(s['flux'], level, s['x'], s['y'])
        model.render_into(img, s['flux'], s['x'], s['y'], r_max=r)
    return img


def bright_star_mask(data, err, dq, model, *, nsigma=MASK_NSIGMA, rms=None, stars=None,
                     return_model=False):
    """Mask of the pixels where saturated stars' predicted light exceeds
    nsigma x sky rms, plus their saturated cores grown by MASK_CORE_GROW px.

    Returns (mask, stars, info[, prediction])."""
    from scipy import ndimage as ndi
    import roman_photometry as rp
    if rms is None:
        rms = sky_stats(data, dq)[1]
    if stars is None:
        stars = find_and_fit(data, err, dq, model, rms=rms)
    level = nsigma * rms
    pred = predict(data.shape, stars, model, level=level)
    mask = pred > level
    if dq is not None and len(stars):
        sat = (np.asarray(dq).astype(np.uint32) & rp.DQ_SATURATED) > 0
        lab, _ = ndi.label(ndi.binary_dilation(sat))
        ids = set()
        for s in stars:
            yi, xi = int(round(s['y'])), int(round(s['x']))
            if 0 <= yi < lab.shape[0] and 0 <= xi < lab.shape[1] and lab[yi, xi]:
                ids.add(int(lab[yi, xi]))
        if ids:
            core = np.isin(lab, list(ids))
            mask |= ndi.binary_dilation(core, iterations=MASK_CORE_GROW)
    info = dict(n_stars=len(stars), masked_frac=float(mask.mean()), level=float(level),
                rms=float(rms))
    return (mask, stars, info, pred) if return_model else (mask, stars, info)


def plot_mask(path_png, data, mask, pred, stars, title, *, sky=0.0, rms=1.0, bin_=4, zoom=None):
    """Data, mask overlay and data - model, binned; optional zoom on one star."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    def b(a, f=np.nanmean):
        ny, nx = (a.shape[0] // bin_) * bin_, (a.shape[1] // bin_) * bin_
        return f(a[:ny, :nx].reshape(ny // bin_, bin_, nx // bin_, bin_), axis=(1, 3))

    d = np.where(np.isfinite(data), data - sky, np.nan)
    panels = [(d, 'data'), (d - pred, 'data - flux x model')]
    if zoom is not None:
        x, y, h = zoom
        sl = (slice(max(int(y) - h, 0), int(y) + h), slice(max(int(x) - h, 0), int(x) + h))
        imgs = [(p[sl], t + ' (zoom)') for p, t in panels]
        msk = mask[sl]
    else:
        imgs = [(b(p), t) for p, t in panels]
        msk = b(mask.astype(np.float32)) > 0.5
    fig, ax = plt.subplots(1, 3, figsize=(18, 6.4))
    lo, hi = -2 * rms, 30 * rms
    norm = matplotlib.colors.AsinhNorm(linear_width=3 * rms, vmin=lo, vmax=hi) \
        if hasattr(matplotlib.colors, 'AsinhNorm') else None
    kw = dict(origin='lower', cmap='gray', interpolation='nearest')
    ax[0].imshow(imgs[0][0], norm=norm, **kw) if norm else ax[0].imshow(imgs[0][0], vmin=lo, vmax=hi, **kw)
    ax[0].set_title(imgs[0][1])
    ax[1].imshow(imgs[0][0], norm=norm, **kw) if norm else ax[1].imshow(imgs[0][0], vmin=lo, vmax=hi, **kw)
    ax[1].imshow(np.ma.masked_where(~msk, msk), origin='lower', cmap='autumn', alpha=0.45,
                 interpolation='nearest')
    ax[1].set_title(f'mask ({100 * mask.mean():.2f} % of SCA)')
    ax[2].imshow(imgs[1][0], norm=norm, **kw) if norm else ax[2].imshow(imgs[1][0], vmin=lo, vmax=hi, **kw)
    ax[2].set_title(imgs[1][1])
    for a in ax:
        a.set_xticks([]); a.set_yticks([])
    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(path_png, dpi=70)
    plt.close(fig)


# --------------------------------------------------------------------------
# Inputs: MAST or nb_common npz caches
# --------------------------------------------------------------------------

def _parse_scas(s):
    if s in (None, '', 'all'):
        return list(range(1, 19))
    out = []
    for part in str(s).split(','):
        if '-' in part:
            a, b = part.split('-')
            out += list(range(int(a), int(b) + 1))
        else:
            out.append(int(part))
    return out


def iter_scas(args):
    """Yield (exp_label, sca, arrays dict) one SCA at a time (low memory)."""
    if args.npz:
        for p in args.npz:
            z = np.load(p, allow_pickle=False)
            vid = str(z['visit_id']) if 'visit_id' in z.files else Path(p).stem
            exp = int(z['exposure']) if 'exposure' in z.files else 1
            filt = str(z['filter']).upper()
            sca = int(z['sca']) if 'sca' in z.files else int(str(z['detector'])[-2:])
            yield (f'{vid}_{exp:04d}_{filt.lower()}', sca,
                   dict(data=z['data'], err=z['err'], dq=z['dq'], filter=filt))
        return
    import roman_fits
    import roman_phot
    from roman_mast import close_streams
    filt = args.filter.upper()
    label = f'{args.visit_id}_{int(args.exposure):04d}_{filt.lower()}'
    missions = roman_phot._worker_missions(getattr(args, 'server', None))
    for sca in _parse_scas(args.scas):
        fn = f'r{args.visit_id}_{int(args.exposure):04d}_wfi{sca:02d}_{filt.lower()}_cal.asdf'
        dm = None
        for attempt in range(3):
            try:
                _, dm = roman_fits._stream_one_sca(sca, fn, missions, {})
            except Exception as exc:
                print(f'[bright-psf] {fn}: {type(exc).__name__}: {exc}', file=sys.stderr)
            if dm is not None:
                break
            missions = roman_phot._worker_missions(getattr(args, 'server', None), fresh=True)
        if dm is None:
            print(f'[bright-psf] skip SCA {sca}: not streamed', file=sys.stderr)
            continue
        try:
            a = roman_phot._arrays_from_dm(dm, sca)
        finally:
            close_streams({sca: dm})
            del dm
        yield label, sca, dict(data=a['data'], err=a['err'], dq=a['dq'], filter=a['filter_name'])


def load_model(lib, filter_name, sca, *, prefer_model=True, grid=1):
    """BrightPSF for an SCA: the built model if there is one, else the seed
    (computed with STPSF if missing)."""
    mp = model_path(lib, filter_name, sca)
    if prefer_model and mp.exists():
        return BrightPSF.load(mp)
    sp = seed_path(lib, filter_name, sca)
    if not sp.exists():
        make_seed(lib, filter_name, sca, grid=grid)
    return BrightPSF.load(sp)


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------

def _add_input_args(p):
    g = p.add_argument_group('input (MAST exposure or cached npz files)')
    g.add_argument('--visit-id', help='19-digit visit id')
    g.add_argument('--exposure', type=int, help='exposure number')
    g.add_argument('--filter', help='filter (e.g. F158); needed for --visit-id')
    g.add_argument('--scas', default='all', help='e.g. 1-6,9 (default all 18)')
    g.add_argument('--npz', nargs='+', help='SCA caches from notebooks/nb_common.load_scas instead of MAST')
    g.add_argument('--server', default=None, help='MAST server (default production)')


def cmd_seed(args):
    for sca in _parse_scas(args.scas):
        p = make_seed(args.lib, args.filter, sca, grid=args.grid, half=args.half)
        print(p)


def cmd_add(args):
    for label, sca, a in iter_scas(args):
        filt = a['filter'].upper()
        model = load_model(args.lib, filt, sca, prefer_model=False, grid=args.grid)
        sky, rms = sky_stats(a['data'], a['dq'])
        stars = find_and_fit(a['data'], a['err'], a['dq'], model, rms=rms)
        if len(stars) == 0:
            print(f'[bright-psf] {label} SCA {sca}: no saturated stars')
            continue
        stamps = cut_stamps(a['data'], a['dq'], stars, model.half, sky_rms=rms)
        p = stars_path(args.lib, filt, sca, label)
        write_stars(p, stamps, stars, rms, dict(EXPLABEL=label, SCA=sca, FILTER=filt))
        print(f'[bright-psf] {label} SCA {sca}: {len(stars)} stars, '
              f'flux {np.min(stars["flux"]):.3g}-{np.max(stars["flux"]):.3g}, '
              f'median chi2r {np.median(stars["chi2r"]):.2f} -> {p}')


def load_stars(lib, filter_name, sca, max_stars=None):
    from astropy.io import fits
    from astropy.table import Table, vstack
    stamps, tabs = [], []
    for p in sorted(glob.glob(str(lib_dir(lib, filter_name) / 'stars' / f'sca{int(sca):02d}' / '*.fits'))):
        with fits.open(p) as h:
            stamps.append(np.asarray(h[0].data, np.float32))
            t = Table.read(h['STARS'])
            t['exp_label'] = h[0].header.get('EXPLABEL', Path(p).stem)
            tabs.append(t)
    if not tabs:
        return np.zeros((0, 1, 1), np.float32), None
    t = vstack(tabs)
    st = np.concatenate(stamps)
    if max_stars and len(t) > max_stars:
        o = np.argsort(np.asarray(t['noise']))[:max_stars]   # brightest first
        t, st = t[o], st[o]
    return st, t


def cmd_build(args):
    filt = args.filter.upper()
    for sca in _parse_scas(args.scas):
        sp = seed_path(args.lib, filt, sca)
        if not sp.exists():
            make_seed(args.lib, filt, sca, grid=args.grid)
        seed = BrightPSF.load(sp)
        stamps, stars = load_stars(args.lib, filt, sca, args.max_stars)
        if stars is None:
            stamps, stars = np.zeros((0,) + seed.cube.shape[1:], np.float32), None
        if stars is not None and len(stars):
            cube, delta, ncover, info = build_model(seed, stamps, stars)
        else:
            cube, delta = seed.cube.copy(), np.zeros(seed.cube.shape[1:], np.float32)
            ncover, info = np.zeros(seed.cube.shape[1:], np.int16), dict(n_stars=0, reason='no stars')
        mp = model_path(args.lib, filt, sca)
        model = write_model(mp, cube, seed.zones, seed_cube=seed.cube, delta=delta, ncover=ncover,
                            info=info, hdr_extra=dict(FILTER=filt, SCA=sca))
        plot_model(mp.with_suffix('.png'), model, seed, stamps if stars is not None else [],
                   stars, info, f'{filt} WFI{sca:02d}: {info["n_stars"]} saturated stars'
                   + (f' ({info["reason"]})' if info.get('reason') else ''))
        e = model.ext[len(model.zones) // 2]
        print(f'[bright-psf] {filt} SCA {sca}: {info["n_stars"]} stars, {len(e["theta"])} spikes, '
              f'halo r^-{e["halo_slope"]:.2f}, spike angles vs seed '
              f'{info.get("spike_rms_before", np.nan):.2f} -> {info.get("spike_rms_after", np.nan):.2f} deg rms '
              f'-> {mp}')


def cmd_mask(args):
    from astropy.io import fits
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    for label, sca, a in iter_scas(args):
        filt = a['filter'].upper()
        model = load_model(args.lib, filt, sca, prefer_model=not args.seed_only, grid=args.grid)
        sky, rms = sky_stats(a['data'], a['dq'])
        mask, stars, info, pred = bright_star_mask(a['data'], a['err'], a['dq'], model,
                                                   nsigma=args.nsigma, rms=rms, return_model=True)
        stem = out / f'{label}_sca{sca:02d}_bright_psf'
        fits.writeto(f'{stem}_mask.fits', mask.astype(np.uint8), overwrite=True)
        if args.save_model:
            fits.writeto(f'{stem}_model.fits', pred, overwrite=True)
        stars.write(f'{stem}_stars.csv', overwrite=True)
        # How much of the stars' light the model removes: masked pixels more
        # than 30 px from any core, fraction > 3 sigma off the sky before and
        # after subtracting flux * model.
        far = np.ones(mask.shape, bool)
        for st in stars:
            yi, xi = int(round(st['y'])), int(round(st['x']))
            far[max(yi - 30, 0):yi + 31, max(xi - 30, 0):xi + 31] = False
        ring = mask & far & np.isfinite(a['data'])
        d = (a['data'][ring] - sky) / rms
        info['frac_3sig_before'] = float(np.mean(np.abs(d) > 3)) if ring.any() else np.nan
        info['frac_3sig_after'] = float(np.mean(np.abs(d - pred[ring] / rms) > 3)) if ring.any() else np.nan
        title = (f'{label} WFI{sca:02d}: {info["n_stars"]} saturated stars, '
                 f'{"seed" if args.seed_only else "model"}, mask > {args.nsigma:g} sigma')
        plot_mask(f'{stem}.png', a['data'], mask, pred, stars, title, sky=sky, rms=rms)
        if len(stars):
            k = int(np.argmax(stars['flux']))
            plot_mask(f'{stem}_zoom.png', a['data'], mask, pred, stars, title + ' (brightest)',
                      sky=sky, rms=rms, zoom=(stars['x'][k], stars['y'][k], 400))
        print(f'[bright-psf] {label} SCA {sca}: {info["n_stars"]} stars, '
              f'{100 * info["masked_frac"]:.2f} % masked; masked px > 3 sigma (r > 30 px): '
              f'{100 * info["frac_3sig_before"]:.1f} % -> {100 * info["frac_3sig_after"]:.1f} % '
              f'after subtracting the model -> {stem}*')


def main(argv=None):
    ap = argparse.ArgumentParser(
        prog='roman-bright-psf',
        description='Model saturated-star PSFs (spikes + halo) from STPSF and real stars, '
                    'and mask them.')
    sub = ap.add_subparsers(dest='cmd', required=True)
    p = sub.add_parser('seed', help='STPSF seed PSFs per SCA')
    p.add_argument('lib')
    p.add_argument('--filter', required=True)
    p.add_argument('--scas', default='all')
    p.add_argument('--grid', type=int, default=1, help='zones per SCA side (1 = centre only, 3 = 3x3)')
    p.add_argument('--half', type=int, default=STAMP_HALF, help='stamp half size (px)')
    p.set_defaults(func=cmd_seed)
    p = sub.add_parser('add', help='fit and save the saturated stars of an exposure')
    p.add_argument('lib')
    _add_input_args(p)
    p.add_argument('--grid', type=int, default=1, help='zones for a missing seed')
    p.set_defaults(func=cmd_add)
    p = sub.add_parser('build', help='combine the saved stars into a model per SCA')
    p.add_argument('lib')
    p.add_argument('--filter', required=True)
    p.add_argument('--scas', default='all')
    p.add_argument('--grid', type=int, default=1, help='zones for a missing seed')
    p.add_argument('--max-stars', type=int, default=100, help='brightest stars used per SCA')
    p.set_defaults(func=cmd_build)
    p = sub.add_parser('mask', help='fit, predict and mask the saturated stars of an exposure')
    p.add_argument('lib')
    _add_input_args(p)
    p.add_argument('--out', required=True, help='output directory')
    p.add_argument('--nsigma', type=float, default=MASK_NSIGMA)
    p.add_argument('--seed-only', action='store_true', help='use the STPSF seed, not the built model')
    p.add_argument('--save-model', action='store_true', help='also write the predicted light (float32)')
    p.add_argument('--grid', type=int, default=1, help='zones for a missing seed')
    p.set_defaults(func=cmd_mask)
    args = ap.parse_args(argv)
    if getattr(args, 'npz', None) is None and args.cmd in ('add', 'mask'):
        if not (args.visit_id and args.exposure and args.filter):
            ap.error('give --visit-id, --exposure and --filter, or --npz')
    # Anchor relative output paths at output_root from config.ini (see roman_phot.load_config)
    from roman_phot import load_config
    root = Path(load_config(quiet=True))
    if not Path(args.lib).is_absolute():
        args.lib = str(root / args.lib)
    if args.cmd == 'mask' and not Path(args.out).is_absolute():
        args.out = str(root / args.out)
    args.func(args)


if __name__ == '__main__':
    main()
