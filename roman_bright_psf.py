"""Bright-star PSF model with diffraction spikes, per filter and SCA.

Saturated stars on WFI show 12 diffraction spikes ("spiders") and a broad
halo that run for thousands of pixels. roman-phot's ePSF (roman_epsf, 25 px)
and its bright-star zones (Fix B / G in roman_pointext_demo) know nothing
about their shape. This module models them so they can be predicted, masked
or subtracted, and so saturated stars get a flux from their unsaturated
wings.

The model has three parts, all per unit total flux:

* core   : a 2D stamp out to CORE_HALF px. The STPSF seed (telescope + WFI
           pupil for the filter and SCA, field-dependent aberrations,
           distortion) with its spikes taken out past SPIKE_R0, scaled to
           the measured halo, plus the significant per-pixel median residual
           of the library's stars.
* halo   : a radial profile on R_GRID, measured on the stars away from the
           spikes, extended past the last measured radius as a power law.
* spikes : one per spike half (6 strut lines -> 12 spikes): an angle, the
           light per pixel along the spike vs radius (R_GRID) and a cross
           profile. The real spikes are doubled (two parallel lines 4-8 px
           apart; STPSF has single, narrow ones) and sit up to ~3 deg off
           STPSF's angles, line by line, so all three are measured.

Spike geometry also locates a saturated star: each strut's line passes
through the true centre, so tracing the spikes out to large radius gives
the centre (better than the wing fit when the core is tens of px wide) and
each line's angle (`trace_spikes`, `fit_spike_geometry`). The library keeps
per-SCA line angles; each star brighter than a few 1e5 gets its own.

Steps:

1. `seed`  : STPSF PSFs (2*half+1 px, detector sampled, sum = 1 over an
             infinite field) at the zone centres of each SCA.
2. `add`   : every saturated star in an exposure is fitted on its
             unsaturated wings (flux, sub-pixel centre, sky fixed), its
             spikes traced (centre + line angles), then with the other stars
             subtracted its halo profile, spike profiles and a core stamp
             are measured and saved (LIB/F/stars/scaNN/EXP.fits).
3. `build` : per SCA, the measurements are combined into the model above.
4. `mask`  : find and fit the saturated stars of an exposure with the
             model, render flux * model over the SCA and mask pixels where
             it exceeds `nsigma` x the sky rms. Writes the mask, a star
             table, PNGs (data, mask, data - model) and optionally the
             model image.

Library layout (LIB/F158/...): `seed_scaNN.fits`, `stars/scaNN/{exp}.fits`,
`model_scaNN.fits` + `model_scaNN.png`.

roman-phot uses a library with `--bright-psf LIB`: the predicted spikes and
halos are added to the detection mask, and the saturated stars' wing-fit
fluxes replace their ePSF fluxes when the ePSF fit has too few unmasked
pixels (calibrated per SCA on unsaturated stars, see `wing_flux_scale`).

STPSF is only needed for `seed` (and for `add`/`mask` when a seed is
missing); `pip install stpsf` and set STPSF_PATH to its data files.
"""
import argparse
import glob
import sys
import warnings
from pathlib import Path

import numpy as np

import roman_cmdlog

MODEL_VERSION = 2

STAMP_HALF = 256          # STPSF seed stamp (2*half+1)^2 native px
SEED_OVERSAMPLE = 2       # STPSF oversampling, binned back to detector pixels (DET_DIST)
GRID_INSET_PIX = 32       # zone centres stay inside STPSF's tabulated field (see roman_photometry)
SAT_MIN_PIX = 9           # saturated cluster at least this many px -> star candidate
FIT_GAP_PIX = 3.0         # fit annulus starts this far outside the saturated core
FIT_WIDTH_PIX = 40.0      # ... and is this wide
FIT_CLIP = 5.0            # reject fit pixels (other sources) this many sigma off
FIT_MODEL_ERR = 0.15      # fractional model error added to the noise in the fit
STAR_MIN_SNR = 50.0       # fitted flux / its error, below -> not a saturated star
MIN_STARS = 3             # fewer stars on an SCA -> no per-pixel core correction
MIN_COVER = 2             # fewer stars covering a pixel -> no correction there
STACK_CLIP = 4.0          # stamp pixels this many sigma off the median are dropped
CORR_NSIG = 3.0           # per-pixel correction kept where |delta| > this x its error
CORE_SYS = 0.05           # fractional model error in the core stack weights
SPIKE_MIN_SEP_DEG = 4.0   # spikes closer than this are one spike
SPIKE_PEAK_RATIO = 4.0    # spike = azimuthal peak this many times the median level
EXT_R_MAX = 6000.0        # never render further than this (px)
MASK_NSIGMA = 2.0         # mask where flux * model > this x sky rms
MASK_CORE_GROW = 3        # px grown around each saturated core in the mask

# Model layout (see the module docstring).
CORE_HALF = 64            # 2D core stamp (2*CORE_HALF+1)^2 px
CORE_BLEND = (48.0, 64.0) # core stamp -> radial halo, linear blend over these radii
SPIKE_R0 = (32.0, 48.0)   # analytic spikes fade in (and the seed's own fade out) over these radii; inside, neighbouring spikes overlap
SPIKE_SEED_HALF = 3.0     # px either side of a seed spike taken out of the core
XPROF_HALF = 12.0         # cross profile of a spike: +-this many px
XPROF_STEP = 0.25
XPROF_BASE = (13.0, 16.0) # cross-spike baseline (the halo) from this far off the line
R_GRID = np.geomspace(SPIKE_R0[0], EXT_R_MAX, 181)   # radii of the halo / spike tables
D_GRID = np.arange(-XPROF_HALF, XPROF_HALF + XPROF_STEP / 2, XPROF_STEP)
PROFILE_MIN_SNR = 5.0     # halo / spike profile point kept above this SNR
XPROF_MIN_SNR = 20.0      # radial bins at least this good go into a star's cross profile
SKY_SYS_FRAC = 0.1        # sky systematics ~ this x pixel rms: fainter profile points (x3) dropped
HALO_CORRIDOR_PIX = 15.0  # halo annuli leave out this far either side of every spike
HALO_SANITY = 10.0        # halo points more than this x off the model in use are someone else's light
SPIKE_LINE_TOL = 0.5      # deg: spikes measured along a line further than this off the SCA's are dropped
EXT_FIT_DEX = 0.5         # power-law tails fitted over the outer 0.5 dex of measured radii
HALO_SLOPE_CLIP = (1.5, 4.5)
SPIKE_SLOPE_CLIP = (1.0, 4.0)

# Spike tracing and the geometry fit.
TRACE_BIN_PIX = 40.0      # radial bin (px) of a spike trace
TRACE_HALF_WIDTH = 14.0   # cross-spike window (px) around the predicted ridge
TRACE_CENTROID_PIX = 6.0  # ridge = centroid within this of the peak (both lines of a doubled spike)
TRACE_MIN_SNR = 5.0       # a trace point needs this SNR across the spike
LINE_PAIR_DEG = 2.0       # spikes 180 +- this apart are the two halves of one strut line
GEOM_MIN_LINES = 4        # a star's own geometry needs this many traced lines ...
GEOM_MAX_RMS = 2.5        # ... ridge residuals below this (px; doubled, crossing spikes: ~2) ...
GEOM_MAX_CENTRE_ERR = 0.3 # ... a centre known to this (px) ...
GEOM_MAX_SHIFT = 5.0      # ... within this of the wing fit (px) ...
GEOM_MAX_PHI = 2.0        # ... and line angles within this of the model's (deg)
GEOM_MIN_POINTS = 5       # a line's own angle needs this many trace points
GEOM_CENTRE_MIN_RCORE = 12.0  # spike-traced centre replaces the wing fit's from this core radius
                              # (smaller cores: the wing fit pins the centre to < 0.1 px, the
                              # spikes to ~0.3 px; 1084 F158 WFI01)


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


# --------------------------------------------------------------------------
# Spike angles and profiles of a stamp
# --------------------------------------------------------------------------

def _polar(img, r, theta_deg):
    """Bilinear samples of a centred stamp at radii r (n_r) x angles (n_t)."""
    from scipy import ndimage as ndi
    h = img.shape[0] // 2
    t = np.deg2rad(theta_deg)
    xx = h + r[:, None] * np.cos(t)[None, :]
    yy = h + r[:, None] * np.sin(t)[None, :]
    return ndi.map_coordinates(img, [yy.ravel(), xx.ravel()], order=1,
                               mode='nearest').reshape(len(r), len(t))


def spike_lines(theta):
    """Line index per spike: spikes ~180 deg apart (two halves of one strut's
    diffraction line) share an index."""
    theta = np.asarray(theta, float) % 360.0
    line = -np.ones(len(theta), int)
    n = 0
    for i in np.argsort(theta):
        if line[i] >= 0:
            continue
        line[i] = n
        opp = np.abs(((theta - theta[i] - 180.0) + 180.0) % 360.0 - 180.0)
        j = [k for k in np.argsort(opp) if line[k] < 0 and opp[k] < LINE_PAIR_DEG]
        if j:
            line[j[0]] = n
        n += 1
    return line


def find_spike_angles(stamp):
    """Spike angles (deg, counter-clockwise from +x, ascending) of a
    noise-free stamp: peaks of the azimuthal profile at 0.5-0.95 x half,
    keeping only spikes with an opposite partner (one strut line each; a
    lone peak is a blend of two spikes)."""
    h = stamp.shape[0] // 2
    r = np.arange(0.5 * h, 0.95 * h, 1.0)
    th = np.arange(0.0, 360.0, 0.05)
    P = _polar(stamp, r, th)
    halo = np.median(P, axis=1)
    prof = np.median((P - halo[:, None]) * (r ** 2)[:, None], axis=0)
    base = np.median(np.abs(prof)) + 1e-30
    n = len(th)
    sep = int(round(SPIKE_MIN_SEP_DEG / 0.05))
    taken = np.zeros(n, bool)
    angles = []
    for i in np.argsort(prof)[::-1]:
        if prof[i] < SPIKE_PEAK_RATIO * base:
            break
        if taken[i]:
            continue
        taken[(np.arange(i - sep, i + sep + 1)) % n] = True
        y0, y1, y2 = prof[(i - 1) % n], prof[i], prof[(i + 1) % n]
        den = y0 - 2 * y1 + y2
        angles.append((th[i] + (0.5 * (y0 - y2) / den * 0.05 if den < 0 else 0.0)) % 360.0)
    angles = np.sort(np.array(angles))
    line = spike_lines(angles)
    paired = np.array([np.sum(line == l) == 2 for l in line])
    return angles[paired]


def _ray_frame(dx, dy, t_deg):
    """(along, perp) of offsets in the frame of a spike at t_deg."""
    c, s = np.cos(np.deg2rad(t_deg)), np.sin(np.deg2rad(t_deg))
    return dx * c + dy * s, -dx * s + dy * c


def spike_zone(dx, dy, theta, half_width):
    """Offsets within half_width px of any spike ray (along > 0)."""
    z = np.zeros(np.shape(dx), bool)
    for t in theta:
        a, p = _ray_frame(dx, dy, t)
        z |= (a > 0) & (np.abs(p) < half_width)
    return z


def _azimuthal_median(img, mask, half):
    """Median of img over each 1-px annulus, ignoring mask/NaN; (half+1,)."""
    S = img.shape[0]
    c = S // 2
    yy, xx = np.mgrid[:S, :S]
    rb = np.rint(np.hypot(xx - c, yy - c)).astype(int)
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


def _taper(r, r0, r1):
    """0 below r0, 1 above r1, linear between."""
    return np.clip((np.asarray(r, np.float32) - r0) / (r1 - r0), 0.0, 1.0)


def _power_tail(r, v, ok, slope_clip, r_out):
    """Values at r_out from a power law fitted to v over the outer EXT_FIT_DEX
    of the radii where `ok`, anchored at the last good point."""
    rg, vg = r[ok], v[ok]
    sel = rg >= rg[-1] / 10 ** EXT_FIT_DEX
    if sel.sum() >= 3 and np.all(vg[sel] > 0):
        q = -np.polyfit(np.log(rg[sel]), np.log(vg[sel]), 1)[0]
    else:
        q = 3.0
    q = float(np.clip(q, *slope_clip))
    return vg[-1] * (r_out / rg[-1]) ** -q, q


def seed_tables(stamp, theta):
    """Halo profile (R_GRID), spike profiles (n_spk x R_GRID) and cross
    profiles (n_spk x D_GRID) of a noise-free seed stamp; power-law tails
    past 0.95 x half. Also returns the despiked stamp."""
    from scipy import ndimage as ndi
    h = stamp.shape[0] // 2
    yy, xx = np.mgrid[-h:h + 1, -h:h + 1].astype(np.float32)
    zone = spike_zone(xx, yy, theta, SPIKE_SEED_HALF)
    prof, rb = _azimuthal_median(stamp, zone, h)
    prof = np.where(np.isfinite(prof), prof, 0.0)
    r_in = np.arange(h + 1, dtype=float)
    # Despiked stamp: past SPIKE_R0 the spike pixels take the annulus median.
    w = _taper(np.hypot(xx, yy), *SPIKE_R0) * zone
    despiked = ((1 - w) * stamp + w * prof[np.minimum(rb, h)]).astype(np.float32)
    rmax = 0.95 * h
    inside = R_GRID <= rmax
    halo = np.zeros(len(R_GRID))
    halo[inside] = np.interp(R_GRID[inside], r_in, prof)
    ok = inside & (halo > 0)
    halo[~inside] = _power_tail(R_GRID, halo, ok, HALO_SLOPE_CLIP, R_GRID[~inside])[0]
    dd = np.arange(-XPROF_BASE[1], XPROF_BASE[1] + 0.01, 0.5)
    inner = np.abs(dd) <= XPROF_HALF
    amp = np.zeros((len(theta), len(R_GRID)))
    xprof = np.zeros((len(theta), len(D_GRID)))
    r_amp = R_GRID[R_GRID <= h - XPROF_BASE[1] - 2]
    base = np.interp(r_amp, r_in, prof)
    for k, t in enumerate(theta):
        c, s = np.cos(np.deg2rad(t)), np.sin(np.deg2rad(t))
        X = h + r_amp[:, None] * c - dd[None] * s
        Y = h + r_amp[:, None] * s + dd[None] * c
        P = ndi.map_coordinates(stamp, [Y, X], order=1) - base[:, None]
        a = 0.5 * np.sum(np.where(inner, P, 0.0), axis=1)
        amp[k, :len(r_amp)] = np.clip(a, 0, None)
        ok = np.zeros(len(R_GRID), bool)
        ok[:len(r_amp)] = (amp[k, :len(r_amp)] > 0) & (r_amp >= 0.3 * h)
        far = R_GRID > r_amp[-1]
        if ok.any():
            amp[k, far] = _power_tail(R_GRID, amp[k], ok, SPIKE_SLOPE_CLIP, R_GRID[far])[0]
        sel = (r_amp >= 0.3 * h) & (a > 0)
        if sel.any():
            g = np.median(np.clip(P[sel][:, inner], 0, None) / a[sel, None] * 0.5 / XPROF_STEP, axis=0)
            xprof[k] = _norm_xprof(np.interp(D_GRID, dd[inner], g))
    return dict(halo=halo, amp=amp, xprof=xprof, despiked=despiked)


def _norm_xprof(g):
    g = np.clip(np.nan_to_num(np.asarray(g, float)), 0, None)
    s = g.sum() * XPROF_STEP
    return g / s if s > 0 else g


# --------------------------------------------------------------------------
# Model object
# --------------------------------------------------------------------------

class BrightPSF:
    """Core stamp per zone + radial halo + analytic spikes (module docstring).
    All quantities per unit total flux. `theta` (deg) is the model's spike
    angles; most methods take a per-star override."""

    def __init__(self, core, zones, theta, halo, amp, xprof, info=None):
        from scipy import ndimage as ndi
        self.core = np.asarray(core, np.float32)
        self.zones = np.asarray(zones, float)
        self.theta = np.asarray(theta, float)
        self.halo = np.asarray(halo, float)
        self.amp = np.asarray(amp, float)
        self.xprof = np.asarray(xprof, float)
        self.info = info or {}
        self.half = self.core.shape[-1] // 2
        self._spl = [ndi.spline_filter(c.astype(np.float64), order=3) for c in self.core]
        self._lr = np.log(R_GRID)
        self._lhalo = np.log(np.maximum(self.halo, 1e-30))
        self._lamp = np.log(np.maximum(self.amp, 1e-30))
        self._gmax = self.xprof.max(axis=1) if self.xprof.size else np.zeros(0)

    # ---- construction
    @classmethod
    def from_seed(cls, cube, zones):
        """Model from the STPSF seed alone (no stars)."""
        h = cube.shape[-1] // 2
        theta = find_spike_angles(cube[len(cube) // 2])
        t = [seed_tables(c, theta) for c in cube]
        core = np.array([x['despiked'][h - CORE_HALF:h + CORE_HALF + 1, h - CORE_HALF:h + CORE_HALF + 1]
                         for x in t])
        mid = t[len(t) // 2]
        return cls(core, zones, theta, mid['halo'], mid['amp'], mid['xprof'], dict(source='seed'))

    @classmethod
    def load(cls, path):
        """A built model (MODELVER 2) or an STPSF seed file."""
        from astropy.io import fits
        from astropy.table import Table
        with fits.open(path) as h:
            hdr = h[0].header
            cube = np.asarray(h[0].data, np.float32)
            zt = Table.read(h['ZONES'])
            zones = np.column_stack([zt['x'], zt['y']]).astype(float)
            if hdr.get('MODELVER', 1) < 2:
                if 'NSTARS' in hdr:
                    raise ValueError(f'{path}: built with an older roman-bright-psf; rerun add + build')
                return cls.from_seed(cube, zones)
            sp = Table.read(h['SPIKES'])
            prof = Table.read(h['PROFILE'])
            amp = np.asarray(h['SPK_AMP'].data, float)
            xprof = np.asarray(h['SPK_XPROF'].data, float)
        if not np.allclose(np.asarray(prof['r']), R_GRID, rtol=1e-6):
            raise ValueError(f'{path}: radius grid differs from this version; rebuild')
        return cls(cube, zones, np.asarray(sp['theta_deg'], float), np.asarray(prof['halo'], float),
                   amp, xprof, dict(source=str(path), header=hdr))

    def save(self, path, hdr_extra=None, extra_hdus=()):
        from astropy.io import fits
        from astropy.table import Table
        hdr = fits.Header()
        hdr['MODELVER'] = MODEL_VERSION
        hdr['CORE'] = (self.half, 'core stamp half size (px)')
        for k, v in (hdr_extra or {}).items():
            hdr[k] = v
        zt = Table({'x': self.zones[:, 0], 'y': self.zones[:, 1]})
        st = Table({'spike': np.arange(len(self.theta)), 'theta_deg': self.theta,
                    'line': spike_lines(self.theta)})
        pt = Table({'r': R_GRID, 'halo': self.halo})
        hdus = [fits.PrimaryHDU(self.core, hdr), fits.BinTableHDU(zt, name='ZONES'),
                fits.BinTableHDU(st, name='SPIKES'), fits.BinTableHDU(pt, name='PROFILE'),
                fits.ImageHDU(self.amp.astype(np.float32), name='SPK_AMP'),
                fits.ImageHDU(self.xprof.astype(np.float32), name='SPK_XPROF')]
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        fits.HDUList(hdus + list(extra_hdus)).writeto(path, overwrite=True)

    # ---- evaluation
    def zone(self, x, y):
        return int(np.argmin(np.hypot(self.zones[:, 0] - x, self.zones[:, 1] - y)))

    def star_theta(self, phi=None):
        """Spike angles for a star: the model's plus its own offsets (deg)."""
        if phi is None:
            return self.theta
        return self.theta + np.nan_to_num(np.asarray(phi, float))

    def eval_offsets(self, dx, dy, zone=0, theta=None, *, parts=('core', 'halo', 'spikes'), spk=None):
        """Model per unit flux at offsets (dx, dy) px from the star. `spk`
        (from `star_kw`) overrides the spikes' cross profiles and scales."""
        from scipy import ndimage as ndi
        dx = np.asarray(dx, np.float32)
        dy = np.asarray(dy, np.float32)
        theta = self.theta if theta is None else theta
        r = np.hypot(dx, dy)
        out = np.zeros(dx.shape, np.float32)
        if 'core' in parts:
            inn = r < CORE_BLEND[1]
            if inn.any():
                h = self.half
                c = ndi.map_coordinates(self._spl[zone], [dy[inn] + h, dx[inn] + h], order=3,
                                        prefilter=False, mode='constant', cval=0.0)
                out[inn] = (1.0 - _taper(r[inn], *CORE_BLEND)) * c
        if 'halo' in parts:
            far = r > CORE_BLEND[0]
            if far.any():
                rf = r[far]
                v = np.exp(np.interp(np.log(rf), self._lr, self._lhalo, right=-70.0))
                out[far] += (_taper(rf, *CORE_BLEND) * v).astype(np.float32)
        if 'spikes' in parts:
            out += self._spikes(dx, dy, enumerate(theta), spk)
        return out

    def render_box(self, x, y, x_lo, x_hi, y_lo, y_hi, theta=None, **kw):
        """Model per unit flux of a star at (x, y) on pixels [y_lo:y_hi, x_lo:x_hi]."""
        yy, xx = np.mgrid[y_lo:y_hi, x_lo:x_hi].astype(np.float32)
        return self.eval_offsets(xx - np.float32(x), yy - np.float32(y), self.zone(x, y), theta, **kw)

    def profile_max(self):
        """Brightest model value at each R_GRID radius (halo or spike ridge)."""
        m = self.halo.copy()
        for k in range(len(self.theta)):
            m = np.maximum(m, self.amp[k] * self._gmax[k])
        return m

    def reach(self, flux, level, x=0.0, y=0.0):
        """Radius (px) beyond which flux * model stays below `level`."""
        m = flux * self.profile_max()
        above = np.flatnonzero(m > level)
        if not len(above):
            return float(self.half)
        i = above[-1]
        return float(np.clip(R_GRID[min(i + 1, len(R_GRID) - 1)], self.half, EXT_R_MAX))

    def render_into(self, img, flux, x, y, *, r_max=None, theta=None, zone=None, spk=None):
        """Add flux * model of a star at (x, y) into `img` (in place), out to
        `r_max` px (core stamp only if r_max is None). `zone` overrides the
        zone (when img is a cut-out and x, y are relative to it)."""
        ny, nx = img.shape
        theta = self.theta if theta is None else theta
        R = int(np.ceil(r_max if r_max is not None else self.half))
        xi, yi = int(np.floor(x + 0.5)), int(np.floor(y + 0.5))
        by0, by1, bx0, bx1 = max(yi - R, 0), min(yi + R + 1, ny), max(xi - R, 0), min(xi + R + 1, nx)
        if by0 >= by1 or bx0 >= bx1:
            return
        z = self.zone(x, y) if zone is None else zone
        xs = np.arange(bx0, bx1, dtype=np.float32) - np.float32(x)
        for c0 in range(by0, by1, 256):   # row chunks: a full-SCA box is 16 Mpx
            c1 = min(c0 + 256, by1)
            ys = np.arange(c0, c1, dtype=np.float32) - np.float32(y)
            # Spikes whose ray misses these rows are skipped.
            ks = [(k, t) for k, t in enumerate(theta) if _ray_hits_rows(t, ys[0], ys[-1], R)]
            yy, xx = np.meshgrid(ys, xs, indexing='ij')
            m = self.eval_offsets(xx, yy, z, parts=('core', 'halo'))
            if ks:
                m += self._spikes(xx, yy, ks, spk)
            if R < np.hypot(*img.shape):
                m[np.hypot(xx, yy) > R] = 0.0
            img[c0:c1, bx0:bx1] += np.float32(flux) * m

    def _spikes(self, dx, dy, spikes, spk=None):
        """Sum of the spikes [(index, angle), ...] at offsets (dx, dy)."""
        out = np.zeros(dx.shape, np.float32)
        xprof = self.xprof if spk is None else spk['xprof']
        scale = np.ones(len(self.theta)) if spk is None else spk['scale']
        for k, t in spikes:
            a, p = _ray_frame(dx, dy, t)
            sel = (a > SPIKE_R0[0]) & (np.abs(p) < XPROF_HALF)
            if not sel.any():
                continue
            av = a[sel]
            v = np.exp(np.interp(np.log(av), self._lr, self._lamp[k], right=-70.0))
            g = np.interp(p[sel], D_GRID, xprof[k], left=0.0, right=0.0)
            out[sel] += (_taper(av, *SPIKE_R0) * scale[k] * v * g).astype(np.float32)
        return out


def _ray_hits_rows(t_deg, y0, y1, r_max):
    """Could a spike ray at t_deg from the origin reach rows y0..y1 (offsets)?"""
    s = np.sin(np.deg2rad(t_deg))
    lo, hi = sorted((SPIKE_R0[0] * s, r_max * s))
    return hi + XPROF_HALF >= y0 and lo - XPROF_HALF <= y1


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


def fit_star(data, err, bad, x0, y0, r_core, model, *, sky=0.0, rms=None, others=(),
             theta=None, fix_centre=False, r_in=None, r_out=None, background=None, spk=None):
    """Fit flux and sub-pixel centre of a star on an annulus (default
    r_core+FIT_GAP .. +FIT_WIDTH px: a saturated star's unsaturated wings),
    sky fixed at `sky`. A free sky in that annulus soaked up the halo (real
    halos differ from STPSF's) and over-subtracted every stamp; see
    `ring_sky`. `fix_centre` keeps (x0, y0) (from the spikes).

    `others` = [(x, y, r)] discs to leave out (other saturated stars).
    `background(y_lo, y_hi, x_lo, x_hi)` returns light to subtract first
    (the other stars' models).
    Returns a dict (flux, flux_err, sky, x, y, chi2r, n_pix) or None."""
    from scipy import ndimage as ndi
    from scipy.optimize import minimize
    ny, nx = data.shape
    r_in = r_core + FIT_GAP_PIX if r_in is None else r_in
    r_out = r_in + FIT_WIDTH_PIX if r_out is None else r_out
    R = int(np.ceil(r_out)) + 2
    xi, yi = int(np.floor(x0 + 0.5)), int(np.floor(y0 + 0.5))
    y_lo, y_hi, x_lo, x_hi = max(yi - R, 0), min(yi + R + 1, ny), max(xi - R, 0), min(xi + R + 1, nx)
    d = data[y_lo:y_hi, x_lo:x_hi].astype(np.float64)
    if background is not None:
        d = d - background(y_lo, y_hi, x_lo, x_hi)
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
    # Model on a padded box with the star on pixel (xi, yi), shifted below.
    P = R + 2
    sub = model.render_box(xi, yi, xi - P, xi + P + 1, yi - P, yi + P + 1, theta, spk=spk).astype(np.float64)
    oy, ox = y_lo - (yi - P), x_lo - (xi - P)

    def model_box(fx, fy):
        if abs(fx) < 1e-4 and abs(fy) < 1e-4:
            m = sub
        else:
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
        f = float(np.sum(mk * dk * w)) / AtA
        res = dk - f * mk
        return f, sky, float(np.sum(res ** 2 * w)), 1.0 / AtA, m

    fx, fy = x0 - xi, y0 - yi
    for _ in range(2):
        out = solve(fx, fy)
        if out is None:
            return None
        f = out[0]
        extra = (FIT_MODEL_ERR * f * out[4]) ** 2
        if not fix_centre:
            def cost(p):
                o = solve(p[0], p[1], extra)
                return np.inf if o is None else o[2]
            opt = minimize(cost, [fx, fy], method='Nelder-Mead',
                           options=dict(xatol=0.02, fatol=1e-3, maxiter=80))
            fx = float(np.clip(opt.x[0], fx - 1.5, fx + 1.5))
            fy = float(np.clip(opt.x[1], fy - 1.5, fy + 1.5))
        f, s, chi2, var_f, m = solve(fx, fy, extra)
        resid = (d - sky - f * m) / np.sqrt(e ** 2 + extra)
        keep = use & (np.abs(resid) < FIT_CLIP)
    f, s, chi2, var_f, m = solve(fx, fy, (FIT_MODEL_ERR * f * m) ** 2)
    n = int(keep.sum())
    return dict(flux=float(f), flux_err=float(np.sqrt(var_f)), sky=float(s),
                x=xi + fx, y=yi + fy, chi2r=chi2 / max(n - 3, 1), n_pix=n,
                r_in=float(r_in), r_out=float(r_out))


SKY_RING = (1.1, 1.4)      # local sky ring (x STAMP_HALF), after subtracting the model there


def ring_sky(data, bad, x, y, flux, model, sky0, theta=None, background=None, spk=None):
    """Local sky around a star: sigma-clipped median of data - flux*model in
    a ring at SKY_RING x STAMP_HALF. Falls back to `sky0`."""
    from astropy.stats import sigma_clipped_stats
    ny, nx = data.shape
    r0, r1 = SKY_RING[0] * STAMP_HALF, SKY_RING[1] * STAMP_HALF
    R = int(np.ceil(r1))
    xi, yi = int(round(x)), int(round(y))
    y_lo, y_hi, x_lo, x_hi = max(yi - R, 0), min(yi + R + 1, ny), max(xi - R, 0), min(xi + R + 1, nx)
    yy, xx = np.mgrid[y_lo:y_hi:2, x_lo:x_hi:2]
    rr = np.hypot(xx - x, yy - y)
    d = data[y_lo:y_hi:2, x_lo:x_hi:2]
    if background is not None:
        d = d - background(y_lo, y_hi, x_lo, x_hi)[::2, ::2]
    ok = (rr >= r0) & (rr <= r1) & ~bad[y_lo:y_hi:2, x_lo:x_hi:2] & np.isfinite(d)
    if ok.sum() < 200:
        return sky0
    pred = flux * model.eval_offsets((xx - x)[ok], (yy - y)[ok], model.zone(x, y), theta, spk=spk)
    _, med, _ = sigma_clipped_stats(d[ok] - pred, sigma=3.0, maxiters=5)
    return float(med) if np.isfinite(med) else sky0


def trace_spikes(img, bad, x, y, theta, rms, *, r_min, r_max=EXT_R_MAX):
    """Follow each spike outwards from (x, y) on a sky-subtracted image.

    In bins of TRACE_BIN_PIX along the spike, the median cross-profile over
    +-TRACE_HALF_WIDTH px around the predicted ridge gives the ridge position
    (centroid of the light within TRACE_CENTROID_PIX of the peak, so the two
    parallel lines of a doubled spike count as one) as a perpendicular offset
    from the nominal line through (x, y) at angle theta (+ = counter-
    clockwise side). The prediction follows a straight-line fit to the points
    so far. Stops at the SCA edge or after 3 bins below TRACE_MIN_SNR.

    Returns a list (one per spike) of (n, 3) arrays: r, offset, offset_err."""
    from scipy import ndimage as ndi
    ny, nx = img.shape
    badf = bad | ~np.isfinite(img)
    z = np.where(badf, np.float32(0.0), img).astype(np.float32)
    w = (~badf).astype(np.float32)
    dgrid = np.arange(-TRACE_HALF_WIDTH, TRACE_HALF_WIDTH + 0.01, 0.5)
    edge = np.abs(dgrid) > TRACE_HALF_WIDTH - 4
    out = []
    for t in np.asarray(theta, float):
        c, s = np.cos(np.deg2rad(t)), np.sin(np.deg2rad(t))
        pts = []
        misses = 0
        r0 = float(r_min)
        while r0 < r_max and misses < 3:
            rr = np.arange(r0, r0 + TRACE_BIN_PIX, 1.0)
            r0 += TRACE_BIN_PIX
            if len(pts) >= 3:
                P = np.array(pts)
                k, b = np.polyfit(P[:, 0], P[:, 1], 1, w=1.0 / P[:, 2])
                pred = k * rr.mean() + b
            else:
                pred = pts[-1][1] if pts else 0.0
            dd = pred + dgrid
            xs = x + rr[None] * c - dd[:, None] * s
            ys = y + rr[None] * s + dd[:, None] * c
            if xs.min() < 0 or ys.min() < 0 or xs.max() > nx - 1 or ys.max() > ny - 1:
                break
            S = ndi.map_coordinates(z, [ys, xs], order=1)
            W = ndi.map_coordinates(w, [ys, xs], order=1)
            S = np.where(W > 0.99, S, np.nan)
            n_ok = np.sum(np.isfinite(S), axis=1)
            with warnings.catch_warnings():
                warnings.simplefilter('ignore', RuntimeWarning)
                prof = np.nanmedian(np.where(n_ok[:, None] >= 0.5 * len(rr), S, np.nan), axis=1)
            if np.sum(np.isfinite(prof[edge])) < 4 or np.sum(np.isfinite(prof)) < 0.7 * len(prof):
                misses += 1
                continue
            prof = prof - np.nanmedian(prof[edge])
            sig = 1.2533 * rms / np.sqrt(len(rr))   # noise of a median over len(rr) px
            i = int(np.nanargmax(np.where(edge, np.nan, prof)))
            sel = (np.abs(dgrid - dgrid[i]) <= TRACE_CENTROID_PIX) & np.isfinite(prof) & ~edge
            pp = np.clip(np.where(sel, prof, 0.0), 0.0, None)
            tot = pp.sum()
            snr = tot / (sig * np.sqrt(max(sel.sum(), 1)))
            if snr < TRACE_MIN_SNR:
                misses += 1
                continue
            misses = 0
            cen = float(np.sum(pp * dgrid) / tot)
            spread = float(np.sqrt(np.sum(pp * (dgrid - cen) ** 2) / tot))
            pts.append((rr.mean(), pred + cen, max(spread / snr, 0.05)))
        out.append(np.array(pts).reshape(-1, 3))
    return out


def fit_spike_geometry(theta, traces, *, min_lines=3, clip=3.0):
    """Star centre and per-line rotation from spike traces.

    A strut's line through the true centre (x + dx, y + dy), rotated by phi
    from the nominal angle, sits at perpendicular offset
        d = -dx sin(theta) + dy cos(theta) + r sin(phi_line)
    from each half's nominal ray; both halves share phi. Weighted linear
    least squares with sigma clipping. Returns dict(dx, dy, dx_err, dy_err,
    phi_deg (per spike, NaN where its line is unconstrained), n_lines,
    rms_px, n_pts, n_pts_spike) or None with fewer than `min_lines` traced
    lines."""
    theta = np.asarray(theta, float)
    line = spike_lines(theta)
    nl = line.max() + 1
    rows, rhs, wts, which = [], [], [], []
    for k, tr in enumerate(traces):
        if len(tr) < 3:
            continue
        t = np.deg2rad(theta[k])
        for r, d, e in tr[:, :3]:
            a = np.zeros(2 + nl)
            a[0], a[1], a[2 + line[k]] = -np.sin(t), np.cos(t), r
            rows.append(a); rhs.append(d); wts.append(1.0 / e); which.append(k)
    if not rows:
        return None
    A, b, w, which = np.array(rows), np.array(rhs), np.array(wts), np.array(which)
    keep = np.ones(len(b), bool)
    for _ in range(5):
        used = np.unique(line[which[keep]])
        if len(used) < min_lines:
            return None
        cols = np.r_[0, 1, 2 + used]
        Aw = A[keep][:, cols] * w[keep, None]
        sol, *_ = np.linalg.lstsq(Aw, b[keep] * w[keep], rcond=None)
        res = (b - A[:, cols] @ sol) * w
        s = 1.4826 * np.median(np.abs(res[keep]))
        new = np.abs(res) < clip * max(s, 1.0)
        if np.array_equal(new, keep):
            break
        keep = new
    cov = np.linalg.pinv(Aw.T @ Aw) * max(s, 1.0) ** 2
    phi_line = np.full(nl, np.nan)
    phi_line[used] = np.degrees(np.arcsin(np.clip(sol[2:], -1, 1)))
    resid_px = (b - A[:, cols] @ sol)[keep]
    n_spk = np.bincount(which[keep], minlength=len(theta))
    return dict(dx=float(sol[0]), dy=float(sol[1]), dx_err=float(np.sqrt(cov[0, 0])),
                dy_err=float(np.sqrt(cov[1, 1])), phi_deg=phi_line[line], n_lines=int(len(used)),
                rms_px=float(np.sqrt(np.mean(resid_px ** 2))), n_pts=int(keep.sum()),
                n_pts_spike=n_spk)


def star_geometry(img, bad, x, y, r_core, model, rms, *, max_phi=GEOM_MAX_PHI):
    """Spike-traced centre and line angles of one star, or None when they
    fail the GEOM_* checks. phi (deg, per spike) is relative to the model's
    angles, NaN for lines with fewer than GEOM_MIN_POINTS trace points."""
    tr = trace_spikes(img, bad, x, y, model.theta, rms, r_min=max(2 * r_core + 20, 40))
    g = fit_spike_geometry(model.theta, tr)
    if g is None:
        return None
    line = spike_lines(model.theta)
    n_line = np.array([g['n_pts_spike'][line == line[k]].sum() for k in range(len(line))])
    phi = np.where(n_line >= GEOM_MIN_POINTS, g['phi_deg'], np.nan)
    g['phi_deg'] = phi
    g['ok'] = bool(g['n_lines'] >= GEOM_MIN_LINES and g['rms_px'] < GEOM_MAX_RMS
                   and max(g['dx_err'], g['dy_err']) < GEOM_MAX_CENTRE_ERR
                   and np.hypot(g['dx'], g['dy']) < GEOM_MAX_SHIFT
                   and np.all(np.abs(phi[np.isfinite(phi)]) < max_phi))
    return g


def find_and_fit(data, err, dq, model, *, rms=None, sky=None, min_pix=SAT_MIN_PIX,
                 min_snr=STAR_MIN_SNR, max_phi=GEOM_MAX_PHI, geometry=True):
    """Saturated stars of one SCA fitted with `model`: wing fit, local sky,
    then (geometry=True) the spike-traced centre and line angles where they
    pass the checks, and the flux refitted there.

    Returns an astropy Table: x, y (best centre), flux, flux_err, sky,
    chi2r, n_pix, n_sat, r_core, x_wing, y_wing, geom (bool: x, y and phi_*
    from the spikes), geom_lines, geom_rms, phi_00.. (deg vs the model's
    spike angles, NaN when not measured: the model's angle is used)."""
    from astropy.table import Table
    nspk = len(model.theta)
    cols = (['x', 'y', 'flux', 'flux_err', 'sky', 'chi2r', 'n_pix', 'n_sat', 'r_core',
             'x_wing', 'y_wing', 'geom', 'geom_lines', 'geom_rms']
            + [f'phi_{k:02d}' for k in range(nspk)])
    dtypes = [float] * 6 + [int, int, float, float, float, bool, int, float] + [float] * nspk
    cl = saturated_clusters(dq, min_pix)
    if rms is None or sky is None:
        sky0, rms0 = sky_stats(data, dq)
        rms = rms0 if rms is None else rms
        sky = sky0 if sky is None else sky
    bad = bad_pixels(data, dq)
    img = None
    rows = []
    for i, (x, y, ns, rc) in enumerate(cl):
        others = [(cl[j, 0], cl[j, 1], cl[j, 3]) for j in range(len(cl))
                  if j != i and np.hypot(cl[j, 0] - x, cl[j, 1] - y) < rc + FIT_GAP_PIX + FIT_WIDTH_PIX + cl[j, 3] + 10]
        g = None
        try:
            f = fit_star(data, err, bad, x, y, rc, model, sky=sky, rms=rms, others=others)
            if f is not None and f['flux'] > 0:
                s_loc = ring_sky(data, bad, f['x'], f['y'], f['flux'], model, sky)
                f = fit_star(data, err, bad, f['x'], f['y'], rc, model, sky=s_loc, rms=rms,
                             others=others)
            if geometry and f is not None and f['flux'] > 0:
                if img is None:
                    img = (data - sky).astype(np.float32)
                g = star_geometry(img, bad, f['x'], f['y'], rc, model, rms, max_phi=max_phi)
                if g is not None and g['ok']:
                    th = model.star_theta(g['phi_deg'])
                    if rc < GEOM_CENTRE_MIN_RCORE:
                        g['dx'] = g['dy'] = 0.0
                    f2 = fit_star(data, err, bad, f['x'] + g['dx'], f['y'] + g['dy'], rc, model,
                                  sky=f['sky'], rms=rms, others=others, theta=th, fix_centre=True)
                    if f2 is not None and f2['flux'] > 0:
                        f2['x_wing'], f2['y_wing'] = f['x'], f['y']
                        f = f2
                    else:
                        g['ok'] = False
        except Exception:
            f = None
        if f is None or not np.isfinite(f['flux']) or f['flux'] <= 0:
            continue
        if f['flux'] / max(f['flux_err'], 1e-30) < min_snr:
            continue
        ok = g is not None and g['ok']
        phi = g['phi_deg'] if ok else np.full(nspk, np.nan)
        rows.append([f['x'], f['y'], f['flux'], f['flux_err'], f['sky'], f['chi2r'],
                     f['n_pix'], int(ns), float(rc), f.get('x_wing', f['x']), f.get('y_wing', f['y']),
                     ok, g['n_lines'] if g else 0, g['rms_px'] if g else np.nan] + list(phi))
    if not rows:
        return Table(names=cols, dtype=dtypes)
    t = Table(rows=rows, names=cols, dtype=dtypes)
    if len(t) > 1:
        _refit_with_neighbours(t, data, err, bad, model, rms, sky)
    if geometry:
        refine_spikes(t, data, bad, model, rms, sky)
    return t


def others_light(stars, i, model, level):
    """background() for fit_star / ring_sky: flux * model of every star but
    row i, on the requested box, out to where each drops below `level`."""
    nspk = len(model.theta)

    def bg(y_lo, y_hi, x_lo, x_hi):
        img = np.zeros((y_hi - y_lo, x_hi - x_lo), np.float32)
        for j, s in enumerate(stars):
            if j == i:
                continue
            r = model.reach(s['flux'], level)
            if (s['x'] + r < x_lo or s['x'] - r > x_hi or s['y'] + r < y_lo or s['y'] - r > y_hi):
                continue
            model.render_into(img, s['flux'], s['x'] - x_lo, s['y'] - y_lo, r_max=r,
                              zone=model.zone(s['x'], s['y']), **star_kw(model, s))
        return img
    return bg


def _refit_with_neighbours(t, data, err, bad, model, rms, sky):
    """Second pass, in place: refit each star's flux (centre kept) and local
    sky with the other stars' light subtracted. A saturated star inside a
    brighter one's halo had taken that halo as its own flux (1084 F158 WFI04:
    over-subtracted by the model)."""
    nspk = len(model.theta)
    level = SKY_SYS_FRAC * rms
    # Stars whose spikes traced but failed the checks: trace again with the
    # others subtracted (crossing spikes of a neighbour, 1084 F158 WFI07).
    retry = [i for i, s in enumerate(t) if not s['geom'] and s['geom_lines'] >= GEOM_MIN_LINES]
    if retry:
        pred = predict(data.shape, t, model, level=level)
        for i in retry:
            s = t[i]
            own = np.zeros(data.shape, np.float32)
            model.render_into(own, s['flux'], s['x'], s['y'], r_max=model.reach(s['flux'], level))
            img = (data - sky - pred + own).astype(np.float32)
            del own
            g = star_geometry(img, bad, s['x'], s['y'], float(s['r_core']), model, rms)
            if g is None:
                continue
            t['geom_lines'][i], t['geom_rms'][i] = g['n_lines'], g['rms_px']
            if g['ok']:
                if s['r_core'] >= GEOM_CENTRE_MIN_RCORE:
                    t['x'][i], t['y'][i] = s['x'] + g['dx'], s['y'] + g['dy']
                t['geom'][i] = True
                for k in range(nspk):
                    t[f'phi_{k:02d}'][i] = g['phi_deg'][k]
        del pred
    first = t.copy()
    for i, s in enumerate(first):
        bg = others_light(first, i, model, level)
        rc = float(s['r_core'])
        R = rc + FIT_GAP_PIX + FIT_WIDTH_PIX
        box = bg(max(int(s['y'] - R), 0), int(s['y'] + R) + 1, max(int(s['x'] - R), 0), int(s['x'] + R) + 1)
        if (box.size == 0 or float(box.max()) < level) and i not in retry:
            continue
        kw = star_kw(model, s)
        try:
            s_loc = ring_sky(data, bad, s['x'], s['y'], s['flux'], model, sky, background=bg, **kw)
            others = [(o['x'], o['y'], o['r_core']) for j, o in enumerate(first) if j != i
                      and np.hypot(o['x'] - s['x'], o['y'] - s['y']) < R + o['r_core'] + 10]
            f = fit_star(data, err, bad, s['x'], s['y'], rc, model, sky=s_loc, rms=rms, others=others,
                         fix_centre=True, background=bg, **kw)
        except Exception:
            f = None
        if f is not None and f['flux'] > 0:
            for k in ('flux', 'flux_err', 'sky', 'chi2r', 'n_pix'):
                t[k][i] = f[k]


def refine_spikes(t, data, bad, model, rms, sky):
    """Per-star spike cross profiles and brightness scales, in place, for
    the stars with a spike geometry (bright enough to trace).

    The spikes' cross-section changes across the field (doubled lines 4-8 px
    apart on some stars, one narrow line on others: 1084 F158 WFI04 vs
    WFI07), so an SCA-average profile leaves a +/- pair along every spike of
    a bright star. Measured with the others subtracted (`measure_star`).
    Adds spkscale_NN (1 = model) and spk_xprof (n_spk x D_GRID, 0 = model)."""
    nspk = len(model.theta)
    t['spk_xprof'] = np.zeros((len(t), nspk, len(D_GRID)), np.float32)
    for k in range(nspk):
        t[f'spkscale_{k:02d}'] = np.ones(len(t))
    todo = np.flatnonzero(np.asarray(t['geom'], bool)) if len(t) else []
    if not len(todo):
        return
    pred = predict(data.shape, t, model, level=SKY_SYS_FRAC * rms)
    resid = np.where(bad, np.nan, data - sky - pred).astype(np.float32)
    del pred
    for i in todo:
        m = measure_star(resid, bad, t[i], model, rms)
        for k in range(nspk):
            a = m['amp'][k]
            ok = np.isfinite(a) & (model.amp[k] > 0)
            if ok.sum() >= 3:
                t[f'spkscale_{k:02d}'][i] = float(np.clip(np.median(a[ok] / model.amp[k][ok]),
                                                          1 / SPIKE_SIBLING_MAX, SPIKE_SIBLING_MAX))
            if m['xprof_w'][k] >= XPROF_MIN_W:
                t['spk_xprof'][i, k] = m['xprof'][k]


def star_phi(star, nspk):
    return np.array([float(star[f'phi_{k:02d}']) for k in range(nspk)])


def star_kw(model, star):
    """Rendering keywords for one star: its spike angles (theta) and, when
    measured on the star itself (`refine_spikes`), its spikes' cross
    profiles and brightness scales (spk)."""
    names = star.colnames
    nspk = len(model.theta)
    kw = dict(theta=model.star_theta(star_phi(star, nspk)) if 'phi_00' in names else None)
    if 'spk_xprof' in names and 'spkscale_00' in names:
        sc = np.array([float(star[f'spkscale_{k:02d}']) for k in range(nspk)])
        if np.any(sc != 1.0) or np.any(np.asarray(star['spk_xprof']) != 0):
            xp = np.asarray(star['spk_xprof'], float)
            have = xp.sum(axis=1) > 0
            kw['spk'] = dict(xprof=np.where(have[:, None], xp, model.xprof), scale=sc)
    return kw


# --------------------------------------------------------------------------
# Measurements per star (add) and the model (build)
# --------------------------------------------------------------------------

def measure_star(resid, bad, star, model, rms):
    """Halo profile, spike profiles and cross profiles of one star, per unit
    flux, on R_GRID / D_GRID (NaN where not measured).

    `resid` = data - sky - flux * model of every star (with their own
    geometry); the star's own model is added back at the sampled points, so
    neighbours' light is removed but this star's is not.

    Halo: median over annuli (sampled along circles), leaving out
    HALO_CORRIDOR_PIX either side of every spike and the saturated core,
    out to where the model predicts less than PROFILE_MIN_SNR or 3 x
    SKY_SYS_FRAC x rms. Spikes: median cross profile over a radial window
    (6 % of r, at least 6 px) minus its edges (XPROF_BASE), summed across,
    out to where the prediction drops below PROFILE_MIN_SNR; profiles of
    the bins predicted above XPROF_MIN_SNR are normalized and their median
    kept. Points off the prediction by more than HALO_SANITY are dropped."""
    from scipy import ndimage as ndi
    ny, nx = resid.shape
    x, y, F = float(star['x']), float(star['y']), float(star['flux'])
    nspk = len(model.theta)
    kw = star_kw(model, star)
    theta = kw['theta'] if kw['theta'] is not None else model.theta
    z = model.zone(x, y)
    badf = bad | ~np.isfinite(resid)
    img = np.where(badf, np.float32(0.0), resid).astype(np.float32)
    wmap = (~badf).astype(np.float32)
    floor = 3 * SKY_SYS_FRAC * rms

    def sample(xs, ys):
        v = ndi.map_coordinates(img, [ys, xs], order=1, mode='constant', cval=0.0)
        w = ndi.map_coordinates(wmap, [ys, xs], order=1, mode='constant', cval=0.0)
        own = F * model.eval_offsets(xs - x, ys - y, z, theta, spk=kw.get('spk'))
        inside = (xs >= 0) & (ys >= 0) & (xs <= nx - 1) & (ys <= ny - 1)
        return np.where((w > 0.99) & inside, v + own, np.nan)

    r_start = float(star['r_core']) + FIT_GAP_PIX
    # Where to measure is decided from the model's prediction for this star,
    # never from the measured value: keeping only points above a noise floor
    # biased faint stars' halos high (1084 F158 WFI01). Points more than
    # HALO_SANITY off the prediction are someone else's light (faint stars
    # near a 9e7 star) and dropped.
    expect_h = F * model.halo
    halo = np.full(len(R_GRID), np.nan)
    halo_err = np.full(len(R_GRID), np.nan)
    misses = 0
    for i, r in enumerate(R_GRID):
        if r < max(r_start, CORE_BLEND[0] * 0.5):
            continue
        if expect_h[i] < floor:
            break
        dr = max(0.03 * r, 1.0)
        n_t = int(np.clip(2 * np.pi * r, 64, 6000))
        t = np.linspace(0, 2 * np.pi, n_t, endpoint=False)
        half_w = np.arcsin(min(HALO_CORRIDOR_PIX / r, 1.0))
        keep = np.ones(n_t, bool)
        for tk in np.deg2rad(theta):
            keep &= np.abs(np.angle(np.exp(1j * (t - tk)))) > half_w
        t = t[keep]
        rr = np.array([r - dr / 2, r, r + dr / 2])
        xs = (x + rr[:, None] * np.cos(t)[None]).ravel()
        ys = (y + rr[:, None] * np.sin(t)[None]).ravel()
        v = sample(xs, ys)
        v = v[np.isfinite(v)]
        if len(v) < 30:
            misses += 1
            if misses > 3 and r > 2 * CORE_HALF:
                break
            continue
        med = float(np.median(v))
        n_eff = min(len(v), 2 * np.pi * r * max(dr, 1.0))
        e = 1.2533 * rms / np.sqrt(n_eff)
        if expect_h[i] / e < PROFILE_MIN_SNR:
            break
        if not 1 / HALO_SANITY < med / expect_h[i] < HALO_SANITY:
            misses += 1
            if misses > 3 and r > 2 * CORE_HALF:
                break
            continue
        misses = 0
        halo[i], halo_err[i] = med / F, e / F
    dd = np.arange(-XPROF_BASE[1], XPROF_BASE[1] + 0.01, 0.5)
    inner = np.abs(dd) <= XPROF_HALF
    edge = np.abs(dd) >= XPROF_BASE[0]
    amp = np.full((nspk, len(R_GRID)), np.nan)
    amp_err = np.full((nspk, len(R_GRID)), np.nan)
    xprof = np.full((nspk, len(D_GRID)), np.nan)
    xprof_w = np.zeros(nspk)
    s_start = max(2 * float(star['r_core']) + 10, SPIKE_R0[1])
    for k, t in enumerate(theta):
        c, s = np.cos(np.deg2rad(t)), np.sin(np.deg2rad(t))
        profs, wts = [], []
        misses = 0
        for i, r in enumerate(R_GRID):
            if r < s_start:
                continue
            wr = max(0.06 * r, 6.0)
            ra = np.arange(r - wr / 2, r + wr / 2, 1.0)
            X = x + ra[None] * c - dd[:, None] * s
            Y = y + ra[None] * s + dd[:, None] * c
            if X.max() < 0 or Y.max() < 0 or X.min() > nx - 1 or Y.min() > ny - 1:
                break
            S = sample(X.ravel(), Y.ravel()).reshape(X.shape)
            n_ok = np.sum(np.isfinite(S), axis=1)
            if np.any(n_ok < 0.5 * len(ra)):
                misses += 1
                if misses > 3:
                    break
                continue
            p = np.nanmedian(S, axis=1)
            p = p - np.median(p[edge])
            sig = 1.2533 * rms / np.sqrt(len(ra))
            a = 0.5 * np.sum(p[inner])
            ea = 0.5 * sig * np.sqrt(inner.sum())
            # Same sanity as the halo: another star's spike crossing this
            # line (1084 F158 WFI01, from a star off the SCA) is far
            # brighter than this star's own could be.
            expect = F * model.amp[k, i] * (kw['spk']['scale'][k] if kw.get('spk') else 1.0)
            if expect < PROFILE_MIN_SNR * ea:
                break
            if not 1 / HALO_SANITY < a / expect < HALO_SANITY:
                misses += 1
                if misses > 3:
                    break
                continue
            misses = 0
            amp[k, i], amp_err[k, i] = a / F, ea / F
            if expect / ea >= XPROF_MIN_SNR:
                profs.append(np.interp(D_GRID, dd[inner], p[inner]) / a)
                wts.append((a / ea) ** 2)
        if profs:
            xprof[k] = _norm_xprof(np.median(np.array(profs), axis=0))
            xprof_w[k] = float(np.sum(wts))
    return dict(halo=halo, halo_err=halo_err, amp=amp, amp_err=amp_err,
                xprof=xprof, xprof_w=xprof_w)


def cut_stamps(resid, bad, stars, model, half=CORE_HALF):
    """Flux-normalized stamps (2*half+1 px) of data - sky - the other
    stars' models, centred on each star (bilinear sub-pixel shift), NaN on
    bad pixels, off the SCA, or in another star's saturated core."""
    from scipy import ndimage as ndi
    ny, nx = resid.shape
    S = 2 * half + 1
    out = np.full((len(stars), S, S), np.nan, np.float32)
    nspk = len(model.theta)
    for k, s in enumerate(stars):
        xi, yi = int(np.floor(s['x'] + 0.5)), int(np.floor(s['y'] + 0.5))
        y0, x0 = yi - half - 1, xi - half - 1
        box = np.full((S + 2, S + 2), np.nan, np.float32)
        cy0, cy1, cx0, cx1 = max(y0, 0), min(y0 + S + 2, ny), max(x0, 0), min(x0 + S + 2, nx)
        if cy0 >= cy1 or cx0 >= cx1:
            continue
        v = resid[cy0:cy1, cx0:cx1].astype(np.float32).copy()
        v += s['flux'] * model.render_box(s['x'], s['y'], cx0, cx1, cy0, cy1, **star_kw(model, s))
        v[bad[cy0:cy1, cx0:cx1]] = np.nan
        box[cy0 - y0:cy1 - y0, cx0 - x0:cx1 - x0] = v
        yy, xx = np.mgrid[y0:y0 + S + 2, x0:x0 + S + 2]
        for j, o in enumerate(stars):
            if j != k and abs(o['x'] - s['x']) < half + 40 and abs(o['y'] - s['y']) < half + 40:
                box[np.hypot(xx - o['x'], yy - o['y']) < o['r_core'] + 3 * FIT_GAP_PIX] = np.nan
        box[np.hypot(xx - s['x'], yy - s['y']) < s['r_core'] + 1] = np.nan
        ok = np.isfinite(box)
        fx, fy = s['x'] - xi, s['y'] - yi
        num = ndi.shift(np.where(ok, box, 0.0), (-fy, -fx), order=1)
        den = ndi.shift(ok.astype(np.float32), (-fy, -fx), order=1)
        st = np.where(den > 0.99, num / np.maximum(den, 1e-6), np.nan)[1:-1, 1:-1]
        out[k] = st / s['flux']
    return out


def stars_path(lib, filter_name, sca, exp_label):
    return lib_dir(lib, filter_name) / 'stars' / f'sca{int(sca):02d}' / f'{exp_label}.fits'


def write_stars(path, stamps, stars, meas, theta, sky_rms, meta):
    """Stars file: stamps (primary), STARS table, model angles the phi_*
    columns refer to (THETA), and the profile measurements."""
    from astropy.io import fits
    from astropy.table import Table
    path.parent.mkdir(parents=True, exist_ok=True)
    hdr = fits.Header()
    for k, v in meta.items():
        hdr[k[:8].upper()] = v
    hdr['SKYRMS'] = sky_rms
    hdr['MODELVER'] = MODEL_VERSION
    t = stars.copy()
    t['noise'] = sky_rms / np.asarray(t['flux'], float)   # stamp noise in normalized units
    stack = lambda key: np.array([m[key] for m in meas], np.float32)
    fits.HDUList([fits.PrimaryHDU(stamps.astype(np.float32), hdr),
                  fits.BinTableHDU(t, name='STARS'),
                  fits.BinTableHDU(Table({'theta_deg': np.asarray(theta, float)}), name='THETA'),
                  fits.ImageHDU(stack('halo'), name='HALO'),
                  fits.ImageHDU(stack('halo_err'), name='HALO_ERR'),
                  fits.ImageHDU(stack('amp'), name='SPK_AMP'),
                  fits.ImageHDU(stack('amp_err'), name='SPK_AMP_ERR'),
                  fits.ImageHDU(stack('xprof'), name='SPK_XPROF'),
                  fits.ImageHDU(stack('xprof_w'), name='SPK_XPROF_W')]).writeto(path, overwrite=True)


_MEAS_HDUS = dict(halo='HALO', halo_err='HALO_ERR', amp='SPK_AMP', amp_err='SPK_AMP_ERR',
                  xprof='SPK_XPROF', xprof_w='SPK_XPROF_W')


def load_stars(lib, filter_name, sca, seed_theta, max_stars=None):
    """All stars files of an SCA. Spike measurements are matched to the
    seed's spikes by angle, and phiseed_* columns (deg) give each star's
    spike angles relative to the seed (NaN when not traced).
    Returns (stamps, stars, meas dict of stacked arrays) or (None, None, None)."""
    from astropy.io import fits
    from astropy.table import Table, vstack
    seed_theta = np.asarray(seed_theta, float)
    nspk = len(seed_theta)
    stamps, tabs, meas = [], [], {k: [] for k in _MEAS_HDUS}
    for p in sorted(glob.glob(str(lib_dir(lib, filter_name) / 'stars' / f'sca{int(sca):02d}' / '*.fits'))):
        with fits.open(p) as h:
            if h[0].header.get('MODELVER', 1) < 2:
                print(f'[bright-psf] skip {p}: written by an older version (rerun add)', file=sys.stderr)
                continue
            t = Table.read(h['STARS'])
            th = np.asarray(Table.read(h['THETA'])['theta_deg'], float)
            m = {k: np.asarray(h[v].data, float) for k, v in _MEAS_HDUS.items()}
            stamps.append(np.asarray(h[0].data, np.float32))
            label = h[0].header.get('EXPLABEL', Path(p).stem)
        n = len(t)
        phi = np.full((n, nspk), np.nan)
        used = np.full((n, nspk), np.nan)   # angle each spike was measured along
        spk = {k: np.full((n, nspk) + m[k].shape[2:], 0.0 if k == 'xprof_w' else np.nan)
               for k in ('amp', 'amp_err', 'xprof', 'xprof_w')}
        for j, a in enumerate(th):          # file spike j -> seed spike i
            off = ((a - seed_theta) + 180) % 360 - 180
            i = int(np.argmin(np.abs(off)))
            if abs(off[i]) > 5:
                continue
            pj = np.asarray(t[f'phi_{j:02d}'], float)
            phi[:, i] = np.where(t['geom'], off[i] + pj, np.nan)
            used[:, i] = a + np.where(t['geom'] & np.isfinite(pj), pj, 0.0)
            for k in spk:
                spk[k][:, i] = m[k][:, j]
        t.remove_columns([c for c in t.colnames if c.startswith(('phi_', 'spk'))])
        for i in range(nspk):
            t[f'phiseed_{i:02d}'] = phi[:, i]
            t[f'theta_used_{i:02d}'] = used[:, i]
        t['exp_label'] = label
        tabs.append(t)
        meas['halo'].append(m['halo'])
        meas['halo_err'].append(m['halo_err'])
        for k in spk:
            meas[k].append(spk[k])
    if not tabs:
        return None, None, None
    t = vstack(tabs)
    st = np.concatenate(stamps)
    meas = {k: np.concatenate(v) for k, v in meas.items()}
    if max_stars and len(t) > max_stars:
        o = np.argsort(np.asarray(t['noise']))[:max_stars]   # brightest first
        t, st = t[o], st[o]
        meas = {k: v[o] for k, v in meas.items()}
    return st, t, meas


def _combine_profiles(v, e, min_n=2):
    """Per radius: inverse-variance mean over stars (rows) after clipping
    points > 4 sigma (errors + scatter) off the median. NaN where fewer than
    `min_n` stars."""
    v = np.asarray(v, float)
    e = np.asarray(e, float)
    ok = np.isfinite(v) & np.isfinite(e) & (e > 0)
    n = ok.sum(axis=0)
    out = np.full(v.shape[1], np.nan)
    for i in np.flatnonzero(n >= min_n):
        vi, ei = v[ok[:, i], i], e[ok[:, i], i]
        med = np.median(vi)
        scat = 1.4826 * np.median(np.abs(vi - med))
        k = np.abs(vi - med) <= 4 * np.sqrt(ei ** 2 + scat ** 2)
        if k.sum() >= min_n:
            w = 1.0 / ei[k] ** 2
            out[i] = np.sum(w * vi[k]) / np.sum(w)
    return out


def _smooth_log(v, ok, size=5):
    """Running median then mean of log(v) over `size` grid points where ok."""
    from scipy import ndimage as ndi
    out = v.copy()
    idx = np.flatnonzero(ok & (v > 0))
    if len(idx) < size:
        return out
    lv = np.log(v[idx])
    lv = ndi.median_filter(lv, size=size, mode='nearest')
    lv = ndi.uniform_filter1d(lv, size, mode='nearest')
    out[idx] = np.exp(lv)
    return out


PROFILE_MIN_PTS = 8        # a measured profile needs this many radii ...
PROFILE_MIN_DEX = 0.5      # ... spanning this much (else pooled / seed, see _fill_table)
PROFILE_RATIO_CLIP = (0.5, 2.0)
SPIKE_SIBLING_MAX = 3.0    # a spike profile more than this x off the SCA's median spike is replaced
XPROF_MIN_W = 100 * XPROF_MIN_SNR ** 2  # cross profile: total (SNR^2) weight needed (~SNR 200) ...
XPROF_MIN_STARS = 2                     # ... from at least this many stars


def _span_ok(v):
    ok = np.isfinite(v) & (v > 0)
    if ok.sum() < PROFILE_MIN_PTS:
        return False
    r = R_GRID[ok]
    return np.log10(r[-1] / r[0]) >= PROFILE_MIN_DEX


def _ratio(a, b):
    """Median a / b where both are measured, clipped to PROFILE_RATIO_CLIP (1 if none)."""
    ok = np.isfinite(a) & np.isfinite(b) & (a > 0) & (b > 0)
    if ok.sum() < 3:
        return 1.0
    return float(np.clip(np.median(a[ok] / b[ok]), *PROFILE_RATIO_CLIP))


def _fill_table(meas, seed, slope_clip, pooled=None):
    """Measured profile (NaN gaps) -> full table on R_GRID.

    Own measurements spanning PROFILE_MIN_DEX: smoothed where measured, seed
    x the first measured ratio inside, power law outside. A shorter own
    range is kept and joined to the pooled profile (other SCAs of the
    library, filled the same way), else to the seed; no own points: pooled,
    else seed.
    Returns (table, source): 'own', 'own+pool' / 'own+seed' (short own
    range joined to the pooled / seed shape), 'pool' or 'seed'."""
    ok = np.isfinite(meas) & (meas > 0)
    if _span_ok(meas):
        v = _smooth_log(np.where(ok, meas, 0.0), ok)
        i0, i1 = np.flatnonzero(ok)[[0, -1]]
        out = np.where(ok, v, np.nan)
        # Gaps inside the measured range: log-linear interpolation.
        lr = np.log(R_GRID)
        span = np.arange(i0, i1 + 1)
        out[span] = np.exp(np.interp(lr[span], lr[ok], np.log(v[ok])))
        ratio0 = out[i0] / seed[i0] if seed[i0] > 0 else 1.0
        out[:i0] = seed[:i0] * ratio0
        out[i1 + 1:] = _power_tail(R_GRID, out, ok & (np.arange(len(R_GRID)) <= i1), slope_clip,
                                   R_GRID[i1 + 1:])[0]
        return out, 'own'
    pool_ok = pooled is not None and _span_ok(pooled)
    ref = _fill_table(pooled, seed, slope_clip)[0] if pool_ok else seed
    if ok.sum() >= 3:
        # Short own range: kept where measured, the pooled (else seed)
        # shape attached at each end (1084 F158 WFI01, faint stars only).
        v = _smooth_log(np.where(ok, meas, 0.0), ok, size=min(5, int(ok.sum())))
        i0, i1 = np.flatnonzero(ok)[[0, -1]]
        lr = np.log(R_GRID)
        out = ref.copy()
        span = np.arange(i0, i1 + 1)
        out[span] = np.exp(np.interp(lr[span], lr[ok], np.log(v[ok])))
        clip = lambda q: float(np.clip(q, *PROFILE_RATIO_CLIP))
        out[:i0] = ref[:i0] * (clip(out[i0] / ref[i0]) if ref[i0] > 0 else 1.0)
        out[i1 + 1:] = ref[i1 + 1:] * (clip(out[i1] / ref[i1]) if ref[i1] > 0 else 1.0)
        return out, 'own+pool' if pool_ok else 'own+seed'
    if pool_ok:
        return ref, 'pool'
    return seed.copy(), 'seed'


def _weighted_median(v, w):
    """Weighted median along axis 0 (NaN in v must carry w = 0)."""
    v = np.where(w > 0, v, np.inf)
    o = np.argsort(v, axis=0)
    vs = np.take_along_axis(v, o, axis=0)
    cw = np.cumsum(np.take_along_axis(w, o, axis=0), axis=0)
    tot = cw[-1]
    k = np.argmax(cw >= 0.5 * tot[None], axis=0)
    out = np.take_along_axis(vs, k[None], axis=0)[0]
    return np.where((tot > 0) & np.isfinite(out), out, np.nan)


def measured_tables(meas):
    """Combined measurements of one SCA's stars: halo (R_GRID), amp (n_spk x
    R_GRID), xprof (n_spk x D_GRID, weighted mean), its total weight and
    number of stars per spike."""
    nspk = meas['amp'].shape[1]
    halo = _combine_profiles(meas['halo'], meas['halo_err'])
    amp = np.array([_combine_profiles(meas['amp'][:, k], meas['amp_err'][:, k]) for k in range(nspk)])
    xprof = np.full((nspk, len(D_GRID)), np.nan)
    xw = np.zeros(nspk)
    nx = np.zeros(nspk, int)
    for k in range(nspk):
        w = meas['xprof_w'][:, k]
        g = meas['xprof'][:, k]
        use = (w > 0) & np.all(np.isfinite(g), axis=1)
        nx[k] = int(use.sum())
        if use.any():
            xprof[k] = _norm_xprof(np.sum(g[use] * w[use, None], axis=0) / w[use].sum())
            xw[k] = float(w[use].sum())
    return dict(halo=halo, amp=amp, xprof=xprof, xprof_w=xw, n_xprof=nx)


def make_pool(entries):
    """Pool of other SCAs' measured tables, entries = [(theta, tables)]:
    halo = per-radius median of the well-measured halos; spikes are kept
    per SCA with their angles and matched by angle (`_pool_spike`)."""
    halos = [t['halo'] for _, t in entries if _span_ok(t['halo'])]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        halo = np.nanmedian(np.array(halos), axis=0) if halos else None
    return dict(halo=halo, spikes=entries)


def _pool_spike(pool, t_deg, tol=5.0):
    """Pooled amp profile (median of well-measured matches) and cross profile
    (weighted mean of good ones) for spikes within `tol` deg of t_deg."""
    amps, xps, xws = [], [], []
    for theta, tab in (pool or {}).get('spikes', []):
        off = np.abs(((np.asarray(theta) - t_deg) + 180) % 360 - 180)
        k = int(np.argmin(off))
        if off[k] > tol:
            continue
        if _span_ok(tab['amp'][k]):
            amps.append(tab['amp'][k])
        if tab['xprof_w'][k] >= XPROF_MIN_W and tab['n_xprof'][k] >= XPROF_MIN_STARS:
            xps.append(tab['xprof'][k])
            xws.append(tab['xprof_w'][k])
    out = {}
    if amps:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)
            out['amp'] = np.nanmedian(np.array(amps), axis=0)
    if xps:
        out['xprof'] = _norm_xprof(np.average(np.array(xps), axis=0, weights=np.array(xws)))
    return out


def line_angles(seed, stars, meas):
    """SCA spike angles = seed + median per-spike offset of the stars with a
    good spike geometry (>= 2 stars, else the seed's). Spike profiles were
    measured along each star's line (its own angles, else the model's of the
    day); off by more than SPIKE_LINE_TOL from these angles (stars measured
    against the seed, up to 3 deg off) they cut across the spike and are
    dropped. A second add + build pass measures them along the right lines.
    Returns (theta, filtered meas, info)."""
    nspk = len(seed.theta)
    phi = np.array([np.asarray(stars[f'phiseed_{k:02d}'], float) for k in range(nspk)]).T
    n_phi = np.sum(np.isfinite(phi), axis=0)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        phi_sca = np.where(n_phi >= 2, np.nanmedian(phi, axis=0), 0.0)
    theta = seed.theta + phi_sca
    used = np.array([np.asarray(stars[f'theta_used_{k:02d}'], float) for k in range(nspk)]).T
    off = np.abs(((used - theta[None]) + 180) % 360 - 180)
    good_line = np.isfinite(off) & (off < SPIKE_LINE_TOL)
    meas = dict(meas)
    meas['amp'] = np.where(good_line[:, :, None], meas['amp'], np.nan)
    meas['xprof_w'] = np.where(good_line, meas['xprof_w'], 0.0)
    return theta, meas, dict(phi_sca=phi_sca, n_phi=n_phi, n_geom=int(np.sum(stars['geom'])),
                             n_good_line=good_line.sum(axis=0))


def build_model(seed, stamps, stars, meas, *, pool=None, quiet=False):
    """Model from the seed and the library's stars (see the module docstring).
    `pool` (make_pool) supplies profiles this SCA measures too poorly.

    Returns (BrightPSF, info). info carries the per-SCA line angles, the
    measured / filled tables and the core correction for plots."""
    from scipy import ndimage as ndi
    nspk = len(seed.theta)
    n = len(stars) if stars is not None else 0
    info = dict(n_stars=n)
    if n == 0:
        info['reason'] = 'no stars: seed only'
        return seed, info
    # 1. Line angles, and spike measurements along the right lines only.
    theta, meas, ainfo = line_angles(seed, stars, meas)
    info.update(ainfo)
    # 2. Halo and spike profiles: own, else pooled over the library's other
    # SCAs (SCAs with only faint saturated stars: 1084 F158 WFI01), else seed.
    m = measured_tables(meas)
    pool = pool or {}
    halo, halo_src = _fill_table(m['halo'], seed.halo, HALO_SLOPE_CLIP, pool.get('halo'))
    amp = np.zeros_like(seed.amp)
    xprof = seed.xprof.copy()
    amp_src, xprof_src = [], []
    for k in range(nspk):
        pk = _pool_spike(pool, theta[k])
        a, src = _fill_table(m['amp'][k], seed.amp[k], SPIKE_SLOPE_CLIP, pk.get('amp'))
        amp[k] = a
        amp_src.append(src)
        if m['xprof_w'][k] >= XPROF_MIN_W and m['n_xprof'][k] >= XPROF_MIN_STARS:
            xprof[k], src = m['xprof'][k], 'own'
        elif pk.get('xprof') is not None:
            xprof[k], src = pk['xprof'], 'pool'
        else:
            src = 'seed'
        xprof_src.append(src)
    # A spike far off its siblings was measured on someone else's spike
    # (undithered repeats see the same crossing, so clipping over stars
    # does not catch it: 1084 F158 WFI01): pooled, else the seed scaled
    # like the other spikes.
    sib = np.median(amp, axis=0)
    for k in range(nspk):
        q = np.median(amp[k] / np.maximum(sib, 1e-30))
        if not 1 / SPIKE_SIBLING_MAX < q < SPIKE_SIBLING_MAX:
            pk = _pool_spike(pool, theta[k])
            if pk.get('amp') is not None and _span_ok(pk['amp']):
                amp[k] = _fill_table(pk['amp'], seed.amp[k], SPIKE_SLOPE_CLIP)[0]
                amp_src[k] = 'pool'
            else:
                amp[k] = seed.amp[k] * _ratio(sib, np.median(seed.amp, axis=0))
                amp_src[k] = 'seed'
    info.update(halo_meas=m['halo'], amp_meas=m['amp'], n_xprof=m['n_xprof'],
                halo_src=halo_src, amp_src=amp_src, xprof_src=xprof_src)
    # 3. Core: despiked seed scaled to the halo, + significant per-pixel residual.
    h = seed.half
    yy, xx = np.mgrid[-h:h + 1, -h:h + 1].astype(np.float32)
    rr = np.hypot(xx, yy)
    ratio = np.where(seed.halo > 0, halo / np.maximum(seed.halo, 1e-30), 1.0)
    rat_img = np.interp(np.log(np.maximum(rr, 1.0)), np.log(R_GRID), ratio)
    rat_img = 1.0 + (rat_img - 1.0) * _taper(rr, 0.5 * SPIKE_R0[0], SPIKE_R0[0])
    base = BrightPSF(seed.core * rat_img[None], seed.zones, theta, halo, amp, xprof)
    info['seed_core'] = seed.core
    if n < MIN_STARS:
        info['reason'] = f'only {n} stars (< {MIN_STARS}): no per-pixel core correction'
        return base, info
    noise = np.asarray(stars['noise'], np.float32)
    zi = np.array([base.zone(x, y) for x, y in zip(stars['x'], stars['y'])])
    D = np.empty(stamps.shape, np.float32)
    M = np.empty(stamps.shape, np.float32)
    ring = (rr >= CORE_BLEND[0]) & (rr <= CORE_BLEND[1])
    for i, s in enumerate(stars):
        ph = np.array([s[f'phiseed_{k:02d}'] for k in range(nspk)], float) - info['phi_sca']
        th = base.star_theta(np.where(np.isfinite(ph), ph, 0.0))
        M[i] = base.eval_offsets(xx, yy, zi[i], th)
        D[i] = stamps[i] - M[i]
        # Local sky error of each star (global sky ~0.1 rms off in crowded
        # fields; divided by a faint star's flux that is larger than the
        # halo): offset taken out in the ring where the core meets the halo.
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)
            off = np.nanmedian(D[i][ring])
        if np.isfinite(off):
            D[i] -= off
    # Weighted median over stars: weights 1/(noise^2 + (CORE_SYS x model)^2),
    # so faint stars' noise does not drive it and the brightest star (and
    # its neighbours) does not own it either.
    w = 1.0 / (noise[:, None, None] ** 2 + (CORE_SYS * M) ** 2)
    w = np.where(np.isfinite(D), w, 0.0)
    med = _weighted_median(D, w)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        mad = 1.4826 * _weighted_median(np.abs(D - med), w)
    n_ok = np.sum(np.isfinite(D), axis=0)
    covered = n_ok >= max(MIN_COVER, MIN_STARS)
    neff = np.where(w.sum(0) > 0, w.sum(0) ** 2 / np.maximum((w ** 2).sum(0), 1e-30), 0.0)
    rest = np.where(covered, np.nan_to_num(med), 0.0)
    rest_s = ndi.uniform_filter(rest, 3)
    err_s = np.nan_to_num(1.2533 * mad / np.sqrt(np.maximum(neff, 1)), nan=np.inf) / 3.0
    sig_rest = np.where(np.abs(rest_s) > CORR_NSIG * err_s, rest, 0.0)
    ncover = n_ok.astype(np.int16)
    sig_rest *= (1.0 - _taper(rr, *CORE_BLEND))
    core = np.maximum(base.core + sig_rest[None].astype(np.float32), 0.0)
    model = BrightPSF(core, seed.zones, theta, halo, amp, xprof)
    info.update(delta=med.astype(np.float32), ncover=ncover,
                frac_rest_px=float((sig_rest != 0).sum() / max(covered.sum(), 1)),
                median_noise=float(np.median(noise)))
    return model, info


def plot_model(path_png, model, seed, stamps, stars, meas, info, title):
    """Core (log), the full model rendered over +-1000 px (log), halo and
    spike profiles (seed, measured per star, model) and cross profiles."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 5, figsize=(26, 5.2))
    zc = len(model.zones) // 2
    vmax = np.log10(max(float(model.core[zc].max()), 1e-12))
    ax[0].imshow(np.log10(np.clip(model.core[zc], 1e-12, None)), origin='lower', vmin=vmax - 6,
                 vmax=vmax, cmap='magma')
    ax[0].set_title(f'core ({2 * model.half + 1} px)')
    big = np.zeros((1001, 1001), np.float32)
    model.render_into(big, 1.0, 500.0, 500.0, r_max=710)
    ax[1].imshow(np.log10(np.clip(big, 1e-12, None)), origin='lower', vmin=vmax - 9.5,
                 vmax=vmax - 3, cmap='magma', extent=(-500.5, 500.5, -500.5, 500.5))
    ax[1].set_title('model, +-500 px')
    a = ax[2]
    a.loglog(R_GRID, seed.halo, 'C0', label='seed halo')
    if meas is not None:
        for v in meas['halo']:
            a.loglog(R_GRID, v, '.', color='0.6', ms=2)
    a.loglog(R_GRID, model.halo, 'C1', label='model halo')
    a.set_ylim(1e-13, 1e-3)
    a.set_xlabel('r (px)')
    a.set_title('halo per px, per unit flux')
    a.legend(fontsize=7)
    a.grid(alpha=0.3)
    a = ax[3]
    for k in range(len(model.theta)):
        col = f'C{k % 10}'
        a.loglog(R_GRID, model.amp[k], color=col, lw=1)
        a.loglog(R_GRID, seed.amp[k], color=col, lw=0.6, ls=':')
        if 'amp_meas' in info:
            a.loglog(R_GRID, info['amp_meas'][k], '.', color=col, ms=2)
    a.set_ylim(1e-13, 1e-3)
    a.set_xlabel('r (px)')
    a.set_title('spikes: light per px along (dots measured, dotted seed)')
    a.grid(alpha=0.3)
    a = ax[4]
    for k in range(len(model.theta)):
        col = f'C{k % 10}'
        a.plot(D_GRID, model.xprof[k] + 0.25 * k, color=col, lw=1)
        a.plot(D_GRID, seed.xprof[k] + 0.25 * k, color=col, lw=0.6, ls=':')
        a.text(XPROF_HALF, 0.25 * k, f'{model.theta[k]:.1f}°', fontsize=6, va='bottom', ha='right')
    a.set_xlabel('px across the spike')
    a.set_title('cross profiles (offset; dotted seed)')
    for a in ax[:2]:
        a.set_xticks([]); a.set_yticks([])
    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(path_png, dpi=70)
    plt.close(fig)


# --------------------------------------------------------------------------
# Mask
# --------------------------------------------------------------------------

def predict(shape, stars, model, *, level):
    """flux * model of every star on an SCA (with each star's own spike
    geometry and profiles), out to where it drops below `level` (float32)."""
    img = np.zeros(shape, np.float32)
    for s in stars:
        r = model.reach(s['flux'], level, s['x'], s['y'])
        model.render_into(img, s['flux'], s['x'], s['y'], r_max=r, **star_kw(model, s))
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
# Wing photometry on roman-phot's flux scale
# --------------------------------------------------------------------------

WING_CAL_R = (4.0, 40.0)    # annulus (px) fitted on unsaturated calibration stars
WING_CAL_SNR = 200.0        # calibration stars need this ePSF SNR ...
WING_CAL_MAX = 40           # ... the brightest this many are fitted
WING_CAL_MIN_STARS = 8
WING_CAL_AVOID_PIX = 150.0  # ... and sit this far from every saturated star


def wing_flux_scale(data_sub, err, bad, x, y, ref_flux, model, *, rms=None):
    """Scale from this model's total flux to roman-phot's flux scale.

    Each (unsaturated) star at (x, y) with flux `ref_flux` on that scale is
    fitted with the model on the WING_CAL_R annulus (background-subtracted
    image, sky 0, centre free); the scale is the median ref_flux / fitted
    flux. Returns (scale, n_stars, robust scatter of the ratios); scale is
    NaN with fewer than WING_CAL_MIN_STARS fits."""
    ratios = []
    for xi, yi, fr in zip(np.asarray(x, float), np.asarray(y, float), np.asarray(ref_flux, float)):
        try:
            f = fit_star(data_sub, err, bad, xi, yi, 0.0, model, sky=0.0, rms=rms,
                         r_in=WING_CAL_R[0], r_out=WING_CAL_R[1])
        except Exception:
            f = None
        if f is not None and f['flux'] > 0 and np.isfinite(fr) and fr > 0:
            ratios.append(fr / f['flux'])
    ratios = np.array(ratios)
    if len(ratios) < WING_CAL_MIN_STARS:
        return float('nan'), len(ratios), float('nan')
    med = float(np.median(ratios))
    return med, len(ratios), float(1.4826 * np.median(np.abs(ratios / med - 1.0)))


def match_stars(x, y, stars, radius=8.0):
    """Index into `stars` of the saturated star each (x, y) belongs to (within
    max(radius, its r_core) px), -1 if none."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    out = -np.ones(len(x), int)
    if len(stars) == 0:
        return out
    sx, sy = np.asarray(stars['x'], float), np.asarray(stars['y'], float)
    rc = np.maximum(np.asarray(stars['r_core'], float), radius)
    for i in range(len(x)):
        d = np.hypot(sx - x[i], sy - y[i])
        j = int(np.argmin(d))
        if d[j] <= rc[j]:
            out[i] = j
    return out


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


def load_seed(lib, filter_name, sca, *, grid=1):
    """BrightPSF from the SCA's STPSF seed (computed with STPSF if missing)."""
    sp = seed_path(lib, filter_name, sca)
    if not sp.exists():
        make_seed(lib, filter_name, sca, grid=grid)
    return BrightPSF.load(sp)


def load_model(lib, filter_name, sca, *, prefer_model=True, grid=1):
    """BrightPSF for an SCA: the built model if there is one, else the seed
    (computed with STPSF if missing)."""
    mp = model_path(lib, filter_name, sca)
    if prefer_model and mp.exists():
        return BrightPSF.load(mp)
    return load_seed(lib, filter_name, sca, grid=grid)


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
        model = load_model(args.lib, filt, sca, prefer_model=not args.from_seed, grid=args.grid)
        sky, rms = sky_stats(a['data'], a['dq'])
        # Against the seed, line angles can be ~3 deg off (1084 F158 WFI17).
        stars = find_and_fit(a['data'], a['err'], a['dq'], model, rms=rms, sky=sky,
                             max_phi=GEOM_MAX_PHI if model.info.get('source') != 'seed' else 5.0)
        if len(stars) == 0:
            print(f'[bright-psf] {label} SCA {sca}: no saturated stars')
            continue
        bad = bad_pixels(a['data'], a['dq'])
        pred = predict(a['data'].shape, stars, model, level=SKY_SYS_FRAC * rms)
        resid = np.where(bad, np.nan, a['data'] - sky - pred).astype(np.float32)
        del pred
        meas = [measure_star(resid, bad, s, model, rms) for s in stars]
        stamps = cut_stamps(resid, bad, stars, model)
        p = stars_path(args.lib, filt, sca, label)
        write_stars(p, stamps, stars, meas, model.theta, rms, dict(EXPLABEL=label, SCA=sca, FILTER=filt))
        print(f'[bright-psf] {label} SCA {sca}: {len(stars)} stars ({int(np.sum(stars["geom"]))} with '
              f'spike geometry), flux {np.min(stars["flux"]):.3g}-{np.max(stars["flux"]):.3g}, '
              f'median chi2r {np.median(stars["chi2r"]):.2f} -> {p}')


def cmd_build(args):
    filt = args.filter.upper()
    scas = _parse_scas(args.scas)
    # Every SCA with stars in the library feeds the pool, built or not.
    have = sorted(int(Path(d).name[3:]) for d in glob.glob(str(lib_dir(args.lib, filt) / 'stars' / 'sca*')))
    loaded, pool_entries = {}, []
    for sca in sorted(set(scas) | set(have)):
        seed = load_seed(args.lib, filt, sca, grid=args.grid)
        stamps, stars, meas = load_stars(args.lib, filt, sca, seed.theta, args.max_stars)
        if stars is not None and len(stars):
            theta, m, _ = line_angles(seed, stars, meas)
            pool_entries.append((sca, theta, measured_tables(m)))
        if sca in scas:
            loaded[sca] = (seed, stamps, stars, meas)
    for sca in scas:
        seed, stamps, stars, meas = loaded[sca]
        pool = make_pool([(t, m) for s_, t, m in pool_entries if s_ != sca])
        model, info = build_model(seed, stamps, stars, meas, pool=pool)
        mp = model_path(args.lib, filt, sca)
        hdr = dict(FILTER=filt, SCA=sca, NSTARS=info['n_stars'])
        if 'n_geom' in info:
            hdr['NGEOM'] = (info['n_geom'], 'stars with spike-traced geometry')
            hdr['HALOSRC'] = (info['halo_src'], 'halo: own, own+pool, own+seed, pool or seed')
            hdr['NSPKOWN'] = (sum(x == 'own' for x in info['amp_src']), 'spike profiles measured on this SCA')
            hdr['NXPOWN'] = (sum(x == 'own' for x in info['xprof_src']), 'cross profiles measured on this SCA')
        if info.get('reason'):
            hdr['NOTE'] = info['reason'][:68]
        model.save(mp, hdr_extra=hdr)
        plot_model(mp.with_suffix('.png'), model, seed, stamps, stars, meas, info,
                   f'{filt} WFI{sca:02d}: {info["n_stars"]} saturated stars'
                   + (f' ({info["reason"]})' if info.get('reason') else ''))
        phi = info.get('phi_sca')
        src = ''
        if 'halo_src' in info:
            src = (f'; halo {info["halo_src"]}, spikes '
                   + ', '.join(f'{x} {info["amp_src"].count(x)}' for x in sorted(set(info['amp_src'])))
                   + ', cross profiles '
                   + ', '.join(f'{x} {info["xprof_src"].count(x)}' for x in sorted(set(info['xprof_src']))))
        print(f'[bright-psf] {filt} SCA {sca}: {info["n_stars"]} stars, {info.get("n_geom", 0)} with '
              f'geometry, line angles vs STPSF '
              + ('-' if phi is None else ' '.join(f'{v:+.2f}' for v in phi[np.argsort(seed.theta)]))
              + f' deg{src} -> {mp}')


def cmd_mask(args):
    from astropy.io import fits
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    for label, sca, a in iter_scas(args):
        filt = a['filter'].upper()
        model = load_model(args.lib, filt, sca, prefer_model=not args.seed_only, grid=args.grid)
        sky, rms = sky_stats(a['data'], a['dq'])
        stars = find_and_fit(a['data'], a['err'], a['dq'], model, rms=rms, sky=sky,
                             max_phi=GEOM_MAX_PHI if not args.seed_only else 5.0)
        mask, stars, info, pred = bright_star_mask(a['data'], a['err'], a['dq'], model,
                                                   nsigma=args.nsigma, rms=rms, stars=stars,
                                                   return_model=True)
        stem = out / f'{label}_sca{sca:02d}_bright_psf'
        fits.writeto(f'{stem}_mask.fits', mask.astype(np.uint8), overwrite=True)
        if args.save_model:
            fits.writeto(f'{stem}_model.fits', pred, overwrite=True)
        stars[[c for c in stars.colnames if c != 'spk_xprof']].write(f'{stem}_stars.csv', overwrite=True)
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
        print(f'[bright-psf] {label} SCA {sca}: {info["n_stars"]} stars '
              f'({int(np.sum(stars["geom"])) if len(stars) else 0} with spike geometry), '
              f'{100 * info["masked_frac"]:.2f} % masked; masked px > 3 sigma (r > 30 px): '
              f'{100 * info["frac_3sig_before"]:.1f} % -> {100 * info["frac_3sig_after"]:.1f} % '
              f'after subtracting the model -> {stem}*')


@roman_cmdlog.logged('roman-bright-psf')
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
    p = sub.add_parser('add', help='fit and measure the saturated stars of an exposure')
    p.add_argument('lib')
    _add_input_args(p)
    p.add_argument('--grid', type=int, default=1, help='zones for a missing seed')
    p.add_argument('--from-seed', action='store_true',
                   help='fit with the STPSF seed even when a built model exists')
    p.set_defaults(func=cmd_add)
    p = sub.add_parser('build', help='combine the saved stars into a model per SCA')
    p.add_argument('lib')
    p.add_argument('--filter', required=True)
    p.add_argument('--scas', default='all')
    p.add_argument('--grid', type=int, default=1, help='zones for a missing seed')
    p.add_argument('--max-stars', type=int, default=200, help='brightest stars used per SCA')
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
