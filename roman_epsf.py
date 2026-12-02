"""Effective PSF (ePSF) reconstruction from the stars roman-phot finds.

The stars come from the Fix-E stellar locus in roman_pointext_demo (the most
concentrated population, bright-star rows included), so the sample does not
depend on Gaia or on a PSF model. photutils' EPSFBuilder (Anderson & King
2000) then stacks them on an oversampled grid, iterating centroids and the
ePSF. Walkthrough: notebooks/epsf_reconstruction.ipynb.

Used by roman_phot (on by default, `--no-epsf` skips it): one ePSF per SCA,
written as `{exp}_sca{NN}_epsf.fits`, plus `{exp}_epsf_mosaic.png` and
epsf_* columns in the summary CSV.
"""
import warnings

import numpy as np

EPSF_SIZE = 25          # native px; odd so the star sits on the centre pixel
EPSF_OVERSAMPLING = None  # None: auto, ~7 stars per sub-pixel phase, 2..4
EPSF_MAXITERS = 5       # held-out residuals: no gain from 10 (epsf_reconstruction.ipynb §5)
EPSF_MAX_STARS = 100    # brightest usable stars; 200 took 2-3x longer for the same held-out residual
EPSF_MIN_STARS = 10
EPSF_SNR_MIN = 50.0
EPSF_CORE_CLEAN_PIX = 3  # no masked pixel within this radius of the star
EPSF_LOCUS_NSIG = 2.0    # |concentration - locus| <= this x locus sigma


def select_epsf_stars(merged, bad, *, size=EPSF_SIZE, snr_min=EPSF_SNR_MIN,
                      max_stars=EPSF_MAX_STARS, locus_nsig=EPSF_LOCUS_NSIG,
                      return_stats=False):
    """Rows of the classified `merged` table usable as ePSF stars.

    Point sources (and unsaturated bright-star rows) on the stellar
    concentration locus stored in merged.meta by Fix E, SNR >= snr_min, a
    clean core, the whole stamp on the detector, and no other real
    detection inside the stamp. Returns row indices, brightest first.
    """
    from scipy.spatial import cKDTree
    n = len(merged)
    if n == 0:
        empty = np.array([], dtype=int)
        return (empty, dict(n_input=0)) if return_stats else empty
    x = np.asarray(merged['x_centroid'], float)
    y = np.asarray(merged['y_centroid'], float)
    cls = np.asarray(merged['class']).astype(str)
    bs = (np.asarray(merged['bs_flag']).astype(str) if 'bs_flag' in merged.colnames
          else np.full(n, ''))
    snr = np.asarray(merged['snr_est'], float)
    conc = np.asarray(merged['concentration'], float)
    stats = dict(n_input=int(n))
    ok = (cls == 'point') & np.isin(bs, ('', 'bright_star', 'bs_neighbour'))
    ok &= np.isfinite(x) & np.isfinite(y)
    stats['n_point'] = int(ok.sum())
    ok &= (snr >= snr_min)
    stats['n_after_snr'] = int(ok.sum())
    c0, sig = merged.meta.get('locus_conc'), merged.meta.get('locus_conc_sigma')
    if c0 is not None and sig is not None and np.isfinite(c0) and np.isfinite(sig):
        ok &= np.abs(conc - c0) <= locus_nsig * sig
    stats['n_after_locus'] = int(ok.sum())
    half = size // 2
    ny, nx = bad.shape
    ok &= (x >= half + 1) & (y >= half + 1) & (x < nx - half - 2) & (y < ny - half - 2)
    stats['n_after_edge'] = int(ok.sum())
    # Isolation from every detection, artifacts included: in crowded fields
    # (LMC) 'artifact' rows are often real neighbours inside a bright star's
    # zone, and a neighbour in the stamp widens the ePSF (EE50 9 px vs 1.7).
    real = np.isfinite(x) & np.isfinite(y)
    k = np.flatnonzero(ok)
    if len(k) and real.sum() >= 2:
        d, _ = cKDTree(np.column_stack([x[real], y[real]])).query(np.column_stack([x[k], y[k]]), k=2)
        dn = np.where(d[:, 0] < 1e-6, d[:, 1], d[:, 0])
        k = k[dn > half * np.sqrt(2)]
    stats['n_after_isolation'] = int(len(k))
    # Clean core: saturated / hot-pixel-masked centres bias the stack.
    r = EPSF_CORE_CLEAN_PIX
    yy, xx = np.mgrid[-r:r + 1, -r:r + 1]
    disk = (xx ** 2 + yy ** 2) <= r * r
    clean = [not bad[int(round(y[i])) - r:int(round(y[i])) + r + 1,
                     int(round(x[i])) - r:int(round(x[i])) + r + 1][disk].any() for i in k]
    k = k[np.asarray(clean, bool)] if len(k) else k
    stats['n_after_clean_core'] = int(len(k))
    k = k[np.argsort(-snr[k])][:max_stars]
    stats['n_selected'] = int(len(k))
    return (k, stats) if return_stats else k


def auto_oversampling(n_stars):
    """Oversampling the star count can support: each of the os^2 sub-pixel
    phases needs a handful of stars. On 1020 WFI04 F062 (66 stars) os=4 left
    negative speckles in the core and os=3 did not."""
    return int(np.clip(np.floor(np.sqrt(n_stars / 7.0)), 2, 4))


def build_epsf(data_sub, x, y, *, err=None, bad=None, size=EPSF_SIZE,
               oversampling=EPSF_OVERSAMPLING, maxiters=EPSF_MAXITERS):
    """Build an ePSF from stars at (x, y) on a background-subtracted image.

    Masked pixels get zero weight. Returns (epsf_array, info); the array is
    the oversampled ePSF normalised so its native-pixel sum is 1, and info
    has n_stars, oversampling, fwhm_pix, ellipticity, ee50_pix, ee80_pix.
    For undersampled filters the half-max FWHM depends on the oversampling
    (F062: 1.6 px at os=2, 1.0 at os=4); EE50 does not, so compare EE50.
    """
    oversampling = oversampling or auto_oversampling(len(np.atleast_1d(x)))
    from astropy.nddata import NDData, StdDevUncertainty
    from astropy.table import Table
    from photutils.psf import extract_stars
    d = np.where(np.isfinite(data_sub), data_sub, 0.0).astype(float)
    mask = ~np.isfinite(data_sub) if bad is None else (bad | ~np.isfinite(data_sub))
    unc = None
    if err is not None:
        e = np.where(np.isfinite(err) & (err > 0), err, np.nanmax(err[np.isfinite(err)]))
        unc = StdDevUncertainty(e)
    nd = NDData(d, mask=mask, uncertainty=unc)
    stars = extract_stars(nd, Table(dict(x=np.asarray(x, float), y=np.asarray(y, float))),
                          size=(size, size))
    return build_epsf_from_stars(stars, oversampling=oversampling, maxiters=maxiters, size=size)


def build_epsf_from_stars(stars, *, oversampling, maxiters=EPSF_MAXITERS, size=EPSF_SIZE,
                          smoothing_kernel='quartic'):
    """EPSFBuilder on photutils EPSFStars (from extract_stars, or from saved
    stamps in an ePSF library); same normalisation and info as build_epsf.
    `smoothing_kernel`: EPSFBuilder's per-iteration smoothing ('quartic',
    'quadratic' or None)."""
    from photutils.psf import EPSFBuilder
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        epsf, fitted = EPSFBuilder(oversampling=oversampling, maxiters=maxiters,
                                   smoothing_kernel=smoothing_kernel,
                                   progress_bar=False)(stars)
    arr = np.asarray(epsf.data, float)
    arr = arr / arr.sum() * oversampling ** 2
    info = dict(n_stars=int(len(stars)), oversampling=int(oversampling), size=int(size))
    info.update(epsf_metrics(arr, oversampling))
    return arr, info


def epsf_metrics(arr, oversampling):
    """FWHM (from the half-maximum area, native px), moment ellipticity and
    the 50% / 80% encircled-energy radii of an oversampled ePSF."""
    a = np.clip(arr, 0, None)
    ny, nx = a.shape
    yy, xx = np.mgrid[:ny, :nx]
    tot = a.sum()
    cx, cy = (a * xx).sum() / tot, (a * yy).sum() / tot
    # FWHM of the circle with the same area as the >= half-max region:
    # robust for undersampled, non-Gaussian cores where a fit is not.
    fwhm = 2 * np.sqrt((a >= 0.5 * a.max()).sum() / np.pi) / oversampling
    core = (xx - cx) ** 2 + (yy - cy) ** 2 <= (1.5 * fwhm * oversampling) ** 2
    w = a * core
    sw = w.sum()
    qxx = (w * (xx - cx) ** 2).sum() / sw
    qyy = (w * (yy - cy) ** 2).sum() / sw
    qxy = (w * (xx - cx) * (yy - cy)).sum() / sw
    det = np.sqrt(((qxx - qyy) / 2) ** 2 + qxy ** 2)
    lam1, lam2 = (qxx + qyy) / 2 + det, (qxx + qyy) / 2 - det
    ellip = float(1 - np.sqrt(max(lam2, 0) / lam1)) if lam1 > 0 else np.nan
    rr = np.hypot(xx - cx, yy - cy).ravel()
    o = np.argsort(rr)
    cum = np.cumsum(a.ravel()[o]) / tot
    ee = {f'ee{int(f * 100)}_pix': float(rr[o][np.searchsorted(cum, f)] / oversampling)
          for f in (0.5, 0.8)}
    return dict(fwhm_pix=float(fwhm), fwhm_contour_pix=fwhm_contour(a, oversampling),
                ellipticity=ellip,
                theta_deg=float(0.5 * np.degrees(np.arctan2(2 * qxy, qxx - qyy))), **ee)


def fwhm_contour(arr, oversampling):
    """FWHM from the area inside the interpolated half-maximum contour
    (marching squares), 2*sqrt(A/pi) in native px. Same definition as
    fwhm_pix but continuous: fwhm_pix counts whole oversampled pixels, so for
    undersampled cores (~20 px above half-max) it moves in ~0.03 px steps.
    NaN if no closed contour encloses the peak."""
    from skimage.measure import find_contours, points_in_poly
    a = np.asarray(arr, float)
    if not np.isfinite(a).all() or a.max() <= 0:
        return float('nan')
    pk = np.array(np.unravel_index(np.argmax(a), a.shape), float)
    best = np.nan
    for c in find_contours(a / a.max(), 0.5):
        if not np.allclose(c[0], c[-1]) or not points_in_poly(pk[None], c)[0]:
            continue
        y, x = c[:, 0], c[:, 1]
        area = 0.5 * abs(np.dot(x, np.roll(y, 1)) - np.dot(y, np.roll(x, 1)))
        best = np.nanmax([best, area])
    return float(2 * np.sqrt(best / np.pi) / oversampling) if np.isfinite(best) else float('nan')


def epsf_for_sca(merged, data_sub, err, bad, **kw):
    """select_epsf_stars + build_epsf; (None, info) when too few stars."""
    idx, stats = select_epsf_stars(merged, bad, return_stats=True,
                                   **{k: v for k, v in kw.items()
                                      if k in ('size', 'snr_min', 'max_stars')})
    if len(idx) < EPSF_MIN_STARS:
        # Which filter cut the sample below EPSF_MIN_STARS? Pick the last
        # stage whose count was >= EPSF_MIN_STARS: that stage is the culprit.
        stages = ('n_input', 'n_point', 'n_after_snr', 'n_after_locus',
                  'n_after_edge', 'n_after_isolation', 'n_after_clean_core')
        culprit = 'n_input'
        for i, s in enumerate(stages[:-1]):
            if stats.get(s, 0) >= EPSF_MIN_STARS and stats.get(stages[i + 1], 0) < EPSF_MIN_STARS:
                culprit = stages[i + 1]
        reason = (f'fewer than {EPSF_MIN_STARS} stars ({len(idx)}); '
                  f'cut by {culprit}; ' +
                  ', '.join(f'{k}={v}' for k, v in stats.items()))
        return None, dict(n_stars=int(len(idx)), reason=reason, **stats)
    x = np.asarray(merged['x_centroid'], float)[idx]
    y = np.asarray(merged['y_centroid'], float)[idx]
    arr, info = build_epsf(data_sub, x, y, err=err, bad=bad,
                           **{k: v for k, v in kw.items()
                              if k in ('size', 'oversampling', 'maxiters')})
    info.update(stats)
    return arr, info


# ---------------------------------------------------------------------------
# ePSF photometry: one flux measurement for every star, saturated or not
# ---------------------------------------------------------------------------
# Aperture photometry fails on bright stars: the saturation mask (DQ SATURATED
# grown by SAT_DILATE_PIX = 8 px) covers the whole 3.75 px aperture, and the
# 15-22 px sky annulus sits in the star's own halo. Fitting the ePSF to the
# pixels that are left (only DQ-saturated pixels + 1 px are dropped, not the
# 8-px zone) measures every star the same way, so the bright-star and
# faint-star magnitudes join up. Validation (1043 F158 SCA 10): masking the
# core of unsaturated stars to r = 1.5 / 2.5 / 3.5 / 5 px recovers
# 100.6 / 99.9 / 98.6 / 97.0 % of their flux; saturated stars sit on the
# unsaturated stars' Gaia G / BP-RP relation to 0.02-0.04 mag while up to
# 90 % of their PSF flux is masked, ~0.15 mag faint beyond that.

PSF_FIT_HALF = 3            # 7x7 box for stars with a clean core
PSF_FIT_HALF_SAT = 12       # 25x25 (the ePSF stamp) when the core is masked
PSF_BIG_BOX_MASKED = 0.2    # switch to the big box above this masked model-flux fraction
PSF_SAT_GROW = 1            # px grown around DQ SATURATED pixels for the fit
PSF_EXTRAP_MASKED = 0.9     # psf_fit_flag 'extrapolated' above this masked fraction
PSF_CAL_SNR_MIN = 50.0      # stars used for the PSF -> aperture-corrected flux scale
PSF_CAL_MIN_STARS = 10
PSF_N_ITER = 3              # position refinements before the final flux fit
PSF_MAX_SHIFT = 1.5         # px from the catalogue centroid
PSF_CHUNK = 20000           # stars per vectorised batch (memory)
PSF_RECENTER_PIX = 8.0      # bright-star rows: start at a saturated cluster within this
# With an ePSF that has bright-star wings (roman_epsf_lib, issue #191) the big
# box grows with the saturated core: half = r_sat + PSF_SAT_RING px (r_sat =
# sqrt(saturated px / pi)), up to the model's half-width - 2, so every star
# keeps a ring of unsaturated wing as wide as the 25x25 box gives a small one.
PSF_SAT_RING = PSF_FIT_HALF_SAT
_DQ_SATURATED = 1 << 1


def epsf_sampler(arr, oversampling):
    """f(dx, dy): the oversampled ePSF at native-pixel offsets from the star.

    The ePSF is pixel-integrated, so point samples at native-pixel steps sum
    to ~1 (0.996-0.998 at any sub-pixel phase for the 25 px stamp).
    """
    from scipy.ndimage import map_coordinates
    a = np.asarray(arr, float)
    c = (a.shape[0] - 1) / 2.0

    def f(dx, dy):
        dx = np.asarray(dx, float)
        v = map_coordinates(a, [(c + np.asarray(dy) * oversampling).ravel(),
                                (c + dx * oversampling).ravel()],
                            order=3, mode='constant', cval=0.0)
        return v.reshape(dx.shape)
    return f


def psf_fit_mask(dq, bad, *, grow=PSF_SAT_GROW):
    """(mask, saturated) for the ePSF fit. `mask`: pixels the fit ignores, DQ
    SATURATED grown by `grow` px plus `bad` (DQ-bad / hot pixels; not the
    8-px saturation zone used for detection). `saturated`: the grown DQ
    SATURATED pixels alone, which pick the big fit box."""
    from scipy.ndimage import binary_dilation
    sat = np.zeros(bad.shape, bool) if dq is None else (
        (np.asarray(dq).astype(np.uint32) & _DQ_SATURATED) > 0)
    if grow > 0 and sat.any():
        sat = binary_dilation(sat, iterations=grow)
    return sat | bad, sat


def _any_in_box(flag, x, y, half):
    """True where `flag` is set anywhere in the (2*half+1)^2 box around (x, y)."""
    ny, nx = flag.shape
    k = np.arange(-half, half + 1)
    oy, ox = (a.ravel() for a in np.meshgrid(k, k, indexing='ij'))
    px = np.clip(np.round(x).astype(int)[:, None] + ox[None, :], 0, nx - 1)
    py = np.clip(np.round(y).astype(int)[:, None] + oy[None, :], 0, ny - 1)
    return flag[py, px].any(axis=1)


def _solve(A, w, d):
    """Weighted least squares per star: A (n, m, k), w/d (n, m) -> (sol, cov, ok)."""
    AtA = np.einsum('nmi,nm,nmj->nij', A, w, A)
    Atd = np.einsum('nmi,nm,nm->ni', A, w, d)
    k = A.shape[-1]
    sol = np.full((len(A), k), np.nan)
    cov = np.full((len(A), k, k), np.nan)
    with np.errstate(invalid='ignore', over='ignore'):
        ok = np.isfinite(AtA).all(axis=(1, 2)) & (np.linalg.cond(AtA) < 1e12)
    if ok.any():
        cov[ok] = np.linalg.inv(AtA[ok])
        sol[ok] = np.einsum('nij,nj->ni', cov[ok], Atd[ok])
    return sol, cov, ok


def _fit_box(data_sub, err, mask, x, y, labels, segm, psf, half, fit_bkg,
             n_iter=PSF_N_ITER):
    """Fit F (and dx, dy; optional constant sky) for stars at (x, y) in a
    (2*half+1)^2 box. Pixels that are masked, non-finite or in another
    source's segment get zero weight. `n_iter=0` keeps (x, y) fixed."""
    ny, nx = data_sub.shape
    k = np.arange(-half, half + 1)
    oy, ox = (a.ravel() for a in np.meshgrid(k, k, indexing='ij'))
    px = np.round(x).astype(int)[:, None] + ox[None, :]
    py = np.round(y).astype(int)[:, None] + oy[None, :]
    inside = (px >= 0) & (px < nx) & (py >= 0) & (py < ny)
    pxc, pyc = np.clip(px, 0, nx - 1), np.clip(py, 0, ny - 1)
    d = data_sub[pyc, pxc].astype(float)
    e = err[pyc, pxc].astype(float)
    use = inside & ~mask[pyc, pxc] & np.isfinite(d) & np.isfinite(e) & (e > 0)
    if segm is not None and labels is not None:
        lab = segm[pyc, pxc]
        use &= (lab == 0) | (lab == labels[:, None])
    w = np.where(use, 1.0 / np.where(use, e, 1.0) ** 2, 0.0)
    d = np.where(use, d, 0.0)
    x0, y0 = x.copy(), y.copy()
    extra = [np.ones(px.shape)] if fit_bkg else []
    h = 0.05
    for _ in range(n_iter):
        dx, dy = px - x0[:, None], py - y0[:, None]
        p = psf(dx, dy)
        gx = (psf(dx - h, dy) - psf(dx + h, dy)) / (2 * h)   # d model / d x0 (unit flux)
        gy = (psf(dx, dy - h) - psf(dx, dy + h)) / (2 * h)
        sol, _, ok = _solve(np.stack([p, gx, gy] + extra, axis=-1), w, d)
        with np.errstate(invalid='ignore', divide='ignore'):
            sx = np.clip(np.nan_to_num(sol[:, 1] / sol[:, 0]), -0.5, 0.5)
            sy = np.clip(np.nan_to_num(sol[:, 2] / sol[:, 0]), -0.5, 0.5)
        x0 = np.clip(x0 + np.where(ok, sx, 0.0), x - PSF_MAX_SHIFT, x + PSF_MAX_SHIFT)
        y0 = np.clip(y0 + np.where(ok, sy, 0.0), y - PSF_MAX_SHIFT, y + PSF_MAX_SHIFT)
    p = psf(px - x0[:, None], py - y0[:, None])
    A = np.stack([p] + extra, axis=-1)
    sol, cov, ok = _solve(A, w, d)
    npix = use.sum(1)
    model = np.einsum('nmi,ni->nm', A, np.nan_to_num(sol))
    with np.errstate(invalid='ignore', divide='ignore'):
        chi2r = (w * (d - model) ** 2).sum(1) / np.maximum(npix - A.shape[-1], 1)
        masked = 1.0 - (p * use).sum(1) / p.sum(1)
    ok &= (npix >= 5) & np.isfinite(sol[:, 0])
    bkg = sol[:, 1] if fit_bkg else np.zeros(len(x0))
    return dict(flux=sol[:, 0], flux_err=np.sqrt(cov[:, 0, 0]), x=x0, y=y0,
                chi2r=chi2r, npix=npix, masked=masked, ok=ok, bkg=bkg)


def _recenter_on_saturation(x, y, saturated, radius=PSF_RECENTER_PIX):
    """Start positions for bright-star rows: the centroid of the nearest
    saturated-pixel cluster within `radius` px. Catalogue centroids of
    saturated stars are measured with the core masked and sit up to ~8 px
    off (1043 F158 SCA 10: 40 of 122 saturated rows more than 1 px), outside
    the fit's reach. A cluster goes only to its nearest row, so a neighbour
    is never pulled onto it. Returns (x0, y0, moved)."""
    from scipy import ndimage
    from scipy.spatial import cKDTree
    x0, y0 = x.copy(), y.copy()
    moved = np.zeros(len(x), bool)
    lab, n = ndimage.label(saturated, structure=np.ones((3, 3)))
    if n == 0 or len(x) == 0:
        return x0, y0, moved
    com = np.array(ndimage.center_of_mass(saturated, lab, np.arange(1, n + 1)))
    d, i = cKDTree(np.column_stack([com[:, 1], com[:, 0]])).query(np.column_stack([x, y]))
    near = np.flatnonzero(d < radius)
    best = {}
    for r in near[np.argsort(d[near])]:
        best.setdefault(i[r], r)
    for c, r in best.items():
        x0[r], y0[r] = com[c, 1], com[c, 0]
        moved[r] = True
    return x0, y0, moved


def _saturated_radius(x, y, saturated, radius=PSF_RECENTER_PIX):
    """sqrt(n / pi) of the saturated cluster (8-connected) nearest each
    (x, y) within `radius` px, 0 where there is none."""
    from scipy import ndimage
    from scipy.spatial import cKDTree
    r = np.zeros(len(x))
    lab, n = ndimage.label(saturated, structure=np.ones((3, 3)))
    if n == 0 or len(x) == 0:
        return r
    idx = np.arange(1, n + 1)
    com = np.array(ndimage.center_of_mass(saturated, lab, idx))
    npx = ndimage.sum(saturated, lab, idx)
    d, i = cKDTree(np.column_stack([com[:, 1], com[:, 0]])).query(np.column_stack([x, y]))
    near = d < radius
    r[near] = np.sqrt(npx[i[near]] / np.pi)
    return r


def psf_photometry(x, y, data_sub, err, mask, epsf_arr, oversampling, *,
                   labels=None, segm=None, saturated=None, recenter=False, psf_for=None,
                   fixed=False, sat_half_max=None):
    """ePSF flux of every star at (x, y), same model for bright and faint.

    A 7x7 box by default; when the core is saturated (a `saturated` pixel in
    the box) and more than PSF_BIG_BOX_MASKED of the model flux in it is
    masked, refit in the 25x25 ePSF stamp with a free constant sky so the
    unsaturated wings carry the fit. Faint stars with a bad pixel nearby stay
    in the 7x7 box: a free sky in the big box is unstable at low SNR. Flux is
    in ePSF units (sum over the 25 px stamp); `psf_flux_scale` puts it on the
    aperture-corrected scale. `recenter` (bright-star rows) starts each
    star at its saturated cluster (`_recenter_on_saturation`) and fits it
    in the big box. `psf_for(x, y)`, when given, returns the model for the
    stars at (x, y) (a position-dependent library ePSF,
    roman_epsf_lib.EPSFGrid.at) and replaces epsf_arr. `fixed` fits the
    flux only, at the given positions (forced photometry). `sat_half_max`
    (a model with bright-star wings, bigger than 25 px): the big box's half
    width grows with the saturated core (r_sat + PSF_SAT_RING), up to this.

    Returns a dict of arrays: flux, flux_err, x, y, chi2r, npix, masked
    (fraction of the star's model flux on masked pixels), box, ok.
    """
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    n = len(x)
    keys = ('flux', 'flux_err', 'x', 'y', 'chi2r', 'npix', 'masked', 'ok', 'box')
    out = {k: np.full(n, np.nan) for k in keys}
    out['ok'] = np.zeros(n, bool)
    out['box'] = np.zeros(n, int)
    out['npix'] = np.zeros(n, int)
    if n == 0 or (epsf_arr is None and psf_for is None):
        return out
    if psf_for is None:
        _psf = epsf_sampler(epsf_arr, oversampling)
        psf_for = lambda xs, ys: _psf  # noqa: E731
    lab = None if labels is None else np.asarray(labels).astype(int)
    seg = None if segm is None else np.asarray(getattr(segm, 'data', segm))
    moved = np.zeros(n, bool)
    if recenter and saturated is not None:
        x, y, moved = _recenter_on_saturation(x, y, saturated)
    n_iter = 0 if fixed else PSF_N_ITER
    for s in range(0, n, PSF_CHUNK):
        sl = slice(s, s + PSF_CHUNK)
        sub_lab = None if lab is None else lab[sl]
        r = _fit_box(data_sub, err, mask, x[sl], y[sl], sub_lab, seg,
                     psf_for(x[sl], y[sl]), PSF_FIT_HALF, False, n_iter)
        r['box'] = np.full(len(r['flux']), 2 * PSF_FIT_HALF + 1)
        big = ~(r['masked'] <= PSF_BIG_BOX_MASKED)
        if saturated is not None:
            big &= _any_in_box(saturated, x[sl], y[sl], PSF_FIT_HALF)
        big = np.flatnonzero(big | moved[sl])
        halves = np.full(len(big), PSF_FIT_HALF_SAT)
        if len(big) and sat_half_max and saturated is not None:
            rs = _saturated_radius(x[sl][big], y[sl][big], saturated)
            halves = np.clip(np.ceil(rs).astype(int) + PSF_SAT_RING, PSF_FIT_HALF_SAT,
                             max(int(sat_half_max), PSF_FIT_HALF_SAT))
        for hv in np.unique(halves):
            g = big[halves == hv]
            rb = _fit_box(data_sub, err, mask, x[sl][g], y[sl][g],
                          None if sub_lab is None else sub_lab[g], seg,
                          psf_for(x[sl][g], y[sl][g]), int(hv), True, n_iter)
            for k in rb:
                r[k][g] = rb[k]
            r['box'][g] = 2 * int(hv) + 1
        for k in keys:
            out[k][sl] = r[k]
    return out


def psf_flux_scale(aper_flux, snr, psf_flux, masked, ok):
    """Median aperture-corrected / ePSF flux over clean, high-SNR stars.

    Both methods agree to ~0.5 % star to star (flat from SNR 50 to 1000 on
    1043 F158), so one factor per SCA keeps the existing flux scale and
    zeropoint. Returns (scale, n_stars); scale is NaN below PSF_CAL_MIN_STARS.
    """
    aper_flux, psf_flux = np.asarray(aper_flux, float), np.asarray(psf_flux, float)
    use = (ok & (np.asarray(snr, float) >= PSF_CAL_SNR_MIN) & (masked < 0.01)
           & np.isfinite(aper_flux) & (aper_flux > 0) & (psf_flux > 0))
    if use.sum() < PSF_CAL_MIN_STARS:
        return float('nan'), int(use.sum())
    return float(np.median(aper_flux[use] / psf_flux[use])), int(use.sum())


def write_epsf_fits(path, arr, info, *, sca=None, detector=None, filter_name=None, exp_label=None):
    from astropy.io import fits
    h = fits.Header()
    for k, v in (('EXPOSURE', exp_label), ('SCA', sca), ('DETECTOR', detector),
                 ('FILTER', filter_name), ('OVERSAMP', info.get('oversampling')),
                 ('NSTARS', info.get('n_stars')), ('FWHM', info.get('fwhm_pix')),
                 ('FWHMC', info.get('fwhm_contour_pix')), ('ELLIP', info.get('ellipticity')), ('EE50', info.get('ee50_pix')),
                 ('EE80', info.get('ee80_pix')), ('EPSFSRC', info.get('source', 'exposure'))):
        if v is not None and not (isinstance(v, float) and not np.isfinite(v)):
            h[k] = v
    if info.get('library'):
        h['COMMENT'] = f"Middle zone of ePSF library file {info['library']}."
    h['COMMENT'] = 'Effective PSF from roman-phot stellar-locus stars (photutils EPSFBuilder).'
    h['COMMENT'] = 'Oversampled grid; sum over the array / OVERSAMP**2 = 1.'
    fits.PrimaryHDU(arr.astype(np.float32), header=h).writeto(path, overwrite=True)


def make_epsf_mosaic_png(epsfs, out_path, *, title=None, quiet=False,
                         fig_w=14.0, dpi=None):
    """Per-SCA ePSFs placed on the WFI focal-plane layout (same geometry as
    the image mosaic), log stretch, with FWHM / ellipticity / N annotated
    on each tile and a radial-profile inset."""
    import sys
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    from matplotlib.patches import Rectangle
    # Import here to avoid a circular import at module load.
    from roman_phot import _WFI_SCA_LAYOUT, _ROMAN_SCA_FULL_SIZE, _ROMAN_PIXEL_SCALE_MM, _add_watermark

    plt.rcParams['font.family'] = 'serif'
    plt.rcParams['font.serif'] = ['Times New Roman', 'Times', 'DejaVu Serif']

    epsfs = {s: v for s, v in sorted(epsfs.items()) if v is not None and v[0] is not None}
    if not epsfs:
        return

    half = _ROMAN_SCA_FULL_SIZE * _ROMAN_PIXEL_SCALE_MM / 2  # 20.48 mm
    all_cx = [cx for cx, _, _ in _WFI_SCA_LAYOUT.values()]
    all_cy = [cy for _, cy, _ in _WFI_SCA_LAYOUT.values()]
    pad = 5.0
    x_lo, x_hi = min(all_cx) - half - pad, max(all_cx) + half + pad
    y_lo, y_hi = min(all_cy) - half - pad, max(all_cy) + half + pad

    aspect = (x_hi - x_lo) / (y_hi - y_lo)
    mosaic_h = fig_w / aspect
    # Reserve ~30% extra width on the right for the radial-profile panel so it
    # sits alongside the focal plane rather than on top of it.
    side_frac = 0.30
    fig_h = mosaic_h
    fig_w_total = fig_w * (1.0 + side_frac)
    fig = plt.figure(figsize=(fig_w_total, fig_h), facecolor='#1a1a1a')
    ax = fig.add_axes([0.0, 0.0, fig_w / fig_w_total, 1.0], facecolor='#1a1a1a')
    ax.set_xlim(x_hi, x_lo)  # East on sky = left
    ax.set_ylim(y_lo, y_hi)
    ax.set_aspect('equal')
    ax.set_xticks([]); ax.set_yticks([])

    peak = max(v[0].max() for v in epsfs.values())
    norm = LogNorm(vmin=peak * 1e-4, vmax=peak)

    for sca_num, (cx_mm, cy_mm, rot) in _WFI_SCA_LAYOUT.items():
        x0, x1 = cx_mm - half, cx_mm + half
        y0, y1 = cy_mm - half, cy_mm + half
        has_data = sca_num in epsfs
        if has_data:
            arr, info = epsfs[sca_num]
            tile = np.clip(arr, peak * 1e-4, None)
            tile = np.fliplr(np.flipud(tile))
            if rot == 180.0:
                tile = np.rot90(tile, 2)
            ax.imshow(tile, extent=[x0, x1, y0, y1], origin='upper',
                      cmap='inferno', norm=norm, interpolation='nearest', aspect='auto')
            ax.text(cx_mm, y0 + 0.6,
                    f"FWHM {info['fwhm_pix']:.2f}  e={info['ellipticity']:.2f}\n"
                    f"EE50 {info['ee50_pix']:.2f}px  N={info['n_stars']}",
                    ha='center', va='bottom', fontsize=6.5,
                    color='white', family='serif')
        ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, linewidth=0.6,
                               edgecolor='#555555' if has_data else '#333333',
                               facecolor='none'))
        ax.text(cx_mm, y1 + 0.5, f'WFI{sca_num:02d}',
                ha='center', va='bottom', fontsize=7,
                color='#888888' if has_data else '#555555',
                fontweight='bold')

    # Radial-profile panel in the reserved right-hand strip (no overlap with SCAs).
    strip_x0 = fig_w / fig_w_total
    ax_r = fig.add_axes([strip_x0 + 0.04, 0.20, (1 - strip_x0) - 0.08, 0.60],
                        facecolor='#1a1a1a')
    for sca, (arr, info) in epsfs.items():
        o = info['oversampling']
        ny, nx = arr.shape
        yy, xx = np.mgrid[:ny, :nx]
        c = (ny - 1) / 2
        r = np.hypot(xx - c, yy - c).ravel() / o
        rb = np.arange(0, r.max(), 0.25)
        idx = np.digitize(r, rb)
        prof = np.array([arr.ravel()[idx == i].mean() if (idx == i).any() else np.nan
                         for i in range(1, len(rb))])
        ax_r.semilogy(rb[:-1] + 0.125, prof / np.nanmax(prof), lw=0.7, label=f'{sca:02d}')
    ax_r.set_xlabel('radius (native px)', color='white', fontsize=9)
    ax_r.set_ylabel('azimuthal mean / peak', color='white', fontsize=9)
    ax_r.set_xlim(0, next(iter(epsfs.values()))[1]['size'] / 2)
    ax_r.set_ylim(1e-4, 1.5)
    ax_r.tick_params(colors='white', labelsize=8)
    for spine in ax_r.spines.values():
        spine.set_color('#555555')
    ax_r.grid(alpha=0.2, color='#555555')
    ax_r.legend(fontsize=7, ncol=3, title='SCA', title_fontsize=8,
                labelcolor='white', facecolor='#1a1a1a', edgecolor='#555555')

    ax.text(0.5 * (x_hi + x_lo), y_hi - 1.5,
            title or 'Effective PSF per SCA',
            color='white', fontsize=12, ha='center', va='top',
            transform=ax.transData, family='serif')
    ax.axis('off')
    _add_watermark(fig)
    fig_dpi = dpi if dpi is not None else round(300 * fig_w / 14.0)
    fig.savefig(out_path, dpi=fig_dpi, facecolor=fig.get_facecolor())
    plt.close(fig)
    if not quiet:
        print(f'[roman_phot] ePSF mosaic -> {out_path}', file=sys.stderr)
