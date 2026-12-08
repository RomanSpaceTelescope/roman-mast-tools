import sys

import numpy as np
from astropy.io import fits
from photutils.detection import DAOStarFinder
from photutils.aperture import CircularAperture, CircularAnnulus, aperture_photometry, ApertureStats
from photutils.background import Background2D, MedianBackground
from astropy.stats import SigmaClip
import matplotlib.pyplot as plt
from dataclasses import dataclass
import os


class SourcePhotometry:
    """
    Detect sources and measure fluxes in background-subtracted images.
    Supports both aperture photometry and PSF fitting.
    Inspired heavily from the online photutils tutorials.
    """

    def __init__(self, fwhm_pix=2.5, detection_sigma=5.0,
                 aperture_radius_fwhm=2.5, annulus_inner_fwhm=6.0,
                 annulus_outer_fwhm=8.0):
        """
        Parameters
        ----------
        fwhm_pix : float
            Expected source FWHM in pixels.
        detection_sigma : float
            Detection threshold in sigma above background.
        aperture_radius_fwhm : float
            Aperture radius as multiple of FWHM.
        annulus_inner_fwhm : float
            Inner annulus radius as multiple of FWHM.
        annulus_outer_fwhm : float
            Outer annulus radius as multiple of FWHM.
        """
        self.fwhm_pix = fwhm_pix
        self.detection_sigma = detection_sigma
        self.aperture_radius = aperture_radius_fwhm * fwhm_pix
        self.annulus_inner = annulus_inner_fwhm * fwhm_pix
        self.annulus_outer = annulus_outer_fwhm * fwhm_pix

    def detect_sources(self, image, background_rms, background_map=None, mask=None):
        """
        Detect point sources using DAOStarFinder.

        Parameters
        ----------
        image : np.ndarray
            Background-subtracted image.
        background_rms : np.ndarray or float
            Background RMS map or scalar.
        background_map : np.ndarray, optional
            Background map (for computing threshold if needed).

        Returns
        -------
        sources : astropy.table.Table
            Detected source catalog.
        """
        if np.isscalar(background_rms):
            threshold = self.detection_sigma * background_rms
        else:
            threshold = self.detection_sigma * np.median(background_rms)

        finder = DAOStarFinder(
            fwhm=self.fwhm_pix,
            threshold=threshold,
            sharpness_range=(0.2, 1.5),
            roundness_range=(-1.0, 1.0)
        )

        sources = finder(image, mask=mask)

        if sources is not None:
            # Sort by flux (brightest first)
            sources.sort('flux', reverse=True)
            print(f"  Detected {len(sources)} sources above "
                  f"{self.detection_sigma}σ threshold")
        else:
            print("  No sources detected!")
            from astropy.table import Table
            sources = Table()

        return sources

    def aperture_photometry_on_frame(self, image, sources, bkg_rms,
                                     local_bkg_subtraction=True, mask=None):
        """
        Perform aperture photometry on detected sources.

        Parameters
        ----------
        image : np.ndarray
            Science image (background already subtracted globally).
        sources : astropy.table.Table
            Source catalog with 'x_centroid', 'y_centroid' columns.
        bkg_rms : np.ndarray
            Background RMS map for error estimation.
        local_bkg_subtraction : bool
            If True, also subtract local annulus background.

        Returns
        -------
        phot_table : astropy.table.Table
            Photometry results.
        """
        if len(sources) == 0:
            return None

        positions = np.column_stack([sources['x_centroid'],
                                     sources['y_centroid']])

        # Source aperture
        apertures = CircularAperture(positions, r=self.aperture_radius)

        # Background annulus
        annuli = CircularAnnulus(positions,
                                r_in=self.annulus_inner,
                                r_out=self.annulus_outer)

        # Perform photometry
        phot = aperture_photometry(image, [apertures, annuli], mask=mask)

        # Local background from annulus
        annulus_area = annuli.area
        aperture_area = apertures.area

        # Sigma-clipped median in annulus for each source. Same numbers as
        # ApertureStats(sigma_clip=SigmaClip(3, maxiters=10)).median, but
        # vectorized and chunked: one ApertureStats call over 50k+ sources
        # needs several GB and gets workers OOM-killed.
        from roman_photometry import annulus_sigclip_stats
        ann_median, _, _ = annulus_sigclip_stats(
            image, positions, self.annulus_inner, self.annulus_outer,
            mask=mask, sigma=3.0, maxiters=10)
        local_bkg_per_pix = np.where(np.isfinite(ann_median), ann_median, 0.0)

        phot['local_bkg_per_pix'] = local_bkg_per_pix
        phot['local_bkg_total'] = local_bkg_per_pix * aperture_area

        if local_bkg_subtraction:
            phot['flux_bkgsub'] = (phot['aperture_sum_0'] -
                                   phot['local_bkg_total'])
        else:
            phot['flux_bkgsub'] = phot['aperture_sum_0']

        # Error estimation (photon noise + background noise)
        if np.isscalar(bkg_rms):
            bkg_noise_per_pix = bkg_rms
        else:
            # Sample RMS at source positions
            bkg_noise_per_pix = np.array([
                bkg_rms[int(np.clip(pos[1], 0, bkg_rms.shape[0]-1)),
                         int(np.clip(pos[0], 0, bkg_rms.shape[1]-1))]
                for pos in positions
            ])

        # Total noise: sqrt(source_counts + npix * bkg_variance)
        source_counts = np.maximum(phot['flux_bkgsub'], 0)
        phot['flux_err'] = np.sqrt(
            source_counts + aperture_area * bkg_noise_per_pix**2
        )

        # Signal-to-noise ratio
        phot['snr'] = phot['flux_bkgsub'] / phot['flux_err']

        return phot

    def psf_photometry_on_frame(self, image, sources, bkg_rms):
        """
        Perform PSF-fitting photometry using an integrated Gaussian PRF.

        Parameters
        ----------
        image : np.ndarray
            Background-subtracted image.
        sources : astropy.table.Table
            Initial source positions.
        bkg_rms : np.ndarray or float
            Background RMS for weighting.

        Returns
        -------
        psf_phot : astropy.table.Table
            PSF photometry results.
        """
        if len(sources) == 0:
            return None

        from photutils.psf import PSFPhotometry, SourceGrouper
        try:
            from photutils.psf import IntegratedGaussianPRF
        except ImportError:
            from photutils.psf import GaussianPRF as IntegratedGaussianPRF

        # Define the PSF model
        sigma_pix = self.fwhm_pix / 2.355
        psf_model = IntegratedGaussianPRF(sigma=sigma_pix)

        # Set up initial guesses from detection
        init_params = {
            'x_0': sources['x_centroid'],
            'y_0': sources['y_centroid'],
            'flux_0': sources['flux']
        }

        # Grouper for blended sources
        grouper = SourceGrouper(min_separation=2.0 * self.fwhm_pix)

        # Fit size
        fit_shape = (int(5 * self.fwhm_pix) | 1,  # ensure odd
                     int(5 * self.fwhm_pix) | 1)

        # Create the fitter
        from astropy.table import Table

        init_table = Table()
        init_table['x_init'] = sources['x_centroid']
        init_table['y_init'] = sources['y_centroid']
        init_table['flux_init'] = sources['flux']

        psfphot = PSFPhotometry(
            psf_model=psf_model,
            fit_shape=fit_shape,
            grouper=grouper,
            aperture_radius=self.aperture_radius
        )

        psf_result = psfphot(image, init_params=init_table)

        return psf_result

# ---------------------------------------------------------------------------
# Background fitting
# ---------------------------------------------------------------------------

def fit_background(data, dq=None, box_size=64, filter_size=3,
                   sigma=3.0, exclude_percentile=50.0,
                   bkg_estimator='median'):
    """Estimate a smooth 2D background using coarse-mesh statistics
    with spline interpolation (photutils.Background2D).

    This replaces the previous 2D polynomial fit. It is typically faster
    and tracks localized background structure (amp glow, scattered light,
    thermal patterns) that a low-order polynomial cannot follow.

    Parameters
    ----------
    data : ndarray (ny, nx)
        Input image. Will be used in its native dtype (float32 recommended).
    dq : ndarray of int, optional
        Bad-pixel mask; pixels where dq != 0 are excluded.
    box_size : int or tuple of int
        Mesh cell size in pixels. Should be several times the PSF FWHM
        but small compared to the scale of background variations.
        64 or 128 is a good starting point for WFI-like data.
    filter_size : int or tuple of int
        Size of the median filter applied to the low-resolution mesh
        to smooth cell-to-cell noise. 3 is typical.
    sigma : float
        Sigma-clipping threshold used inside each mesh cell to reject
        sources and outliers.
    exclude_percentile : float
        Mesh cells with more than this percent of masked pixels are
        excluded from the interpolation and filled from neighbors.
    bkg_estimator : {'median', 'mean', 'sextractor'}
        Statistic used in each mesh cell.

    Returns
    -------
    bkg_fit : ndarray, same shape as data
        Smooth background model.
    data_sub : ndarray, same shape as data
        Background-subtracted image.
    mask : ndarray of bool, same shape as data
        Bad-pixel mask (True = bad). Same as (dq != 0) if dq was given,
        else all False.
    bkg_level : float
        Median of the background model over good pixels.
    residual_rms : ndarray, same shape as data
        Per-pixel background RMS map from Background2D.
    """
    from photutils.background import (
        Background2D, MedianBackground, MeanBackground, SExtractorBackground,
    )

    # -------- input handling --------
    data = np.asarray(data)
    if data.dtype != np.float32:
        data = data.astype(np.float32, copy=False)

    if dq is not None:
        mask = (dq != 0)
    else:
        mask = np.zeros(data.shape, dtype=bool)

    # Also mask non-finite pixels so they don't poison mesh statistics
    bad_finite = ~np.isfinite(data)
    if bad_finite.any():
        mask = mask | bad_finite

    # -------- estimator selection --------
    est = {
        'median': MedianBackground(),
        'mean': MeanBackground(),
        'sextractor': SExtractorBackground(),
    }[bkg_estimator]

    sigma_clip = SigmaClip(sigma=sigma)

    # -------- coerce box/filter sizes to tuples --------
    if np.isscalar(box_size):
        box_size = (int(box_size), int(box_size))
    if np.isscalar(filter_size):
        filter_size = (int(filter_size), int(filter_size))

    # -------- run Background2D --------
    bkg = Background2D(
        data,
        box_size=box_size,
        filter_size=filter_size,
        mask=mask,
        sigma_clip=sigma_clip,
        bkg_estimator=est,
        exclude_percentile=exclude_percentile,
    )

    bkg_fit = bkg.background.astype(np.float32, copy=False)
    residual_rms = bkg.background_rms.astype(np.float32, copy=False)
    data_sub = data - bkg_fit

    # Scalar summary of the background level over good pixels
    if mask.all():
        bkg_level = float(np.nan)
    else:
        bkg_level = float(np.median(bkg_fit[~mask]))

    return bkg_fit, data_sub, mask, bkg_level, residual_rms

# def fit_background(data, dq=None, poly_degree=3):
#     """Fit a 2D polynomial background to *data*, ignoring bad pixels.

#     Parameters
#     ----------
#     data : ndarray (ny, nx), float32
#     dq : ndarray of int, optional
#         Bad-pixel mask; pixels where dq != 0 are excluded from the fit.
#     poly_degree : int
#         Degree of the 2D polynomial (default 3).

#     Returns
#     -------
#     bkg_fit : ndarray, same shape as data
#     data_sub : ndarray, same shape as data
#     mask : ndarray of bool
#     bkg_level : float
#     residual_rms : float
#     """
#     from astropy.modeling import models, fitting

#     ny, nx = data.shape
#     mask = (dq != 0) if dq is not None else np.zeros(data.shape, dtype=bool)

#     poly_init = models.Polynomial2D(degree=poly_degree)
#     fitter = fitting.LinearLSQFitter()

#     ds = 4
#     y_ds, x_ds = np.mgrid[0:ny:ds, 0:nx:ds]
#     data_ds = data[::ds, ::ds]
#     mask_ds = mask[::ds, ::ds]
#     valid = ~mask_ds

#     print(f'[view_sca] fitting degree-{poly_degree} 2D polynomial background '
#           f'({int(np.sum(valid))} points at 1/{ds} resolution) ...', file=sys.stderr)
#     if np.any(valid):
#         # Normalize coordinates to [-1, 1] for better numerical stability
#         x_norm = 2.0 * x_ds[valid] / nx - 1.0
#         y_norm = 2.0 * y_ds[valid] / ny - 1.0
#         poly = fitter(poly_init, x_norm, y_norm, data_ds[valid])
#         # Evaluate on normalized full grid
#         y_full, x_full = np.mgrid[:ny, :nx]
#         x_full_norm = 2.0 * x_full / nx - 1.0
#         y_full_norm = 2.0 * y_full / ny - 1.0
#         bkg_fit = poly(x_full_norm, y_full_norm).astype(np.float32)
#     else:
#         bkg_fit = np.zeros(data.shape, dtype=np.float32)

#     data_sub = data - bkg_fit

#     sky_mask = np.isfinite(data_sub) & ~mask
#     flat = data_sub[sky_mask] if sky_mask.any() else data_sub[np.isfinite(data_sub)]
#     if len(flat) > 0:
#         _, _, residual_rms = sigma_clipped_stats(flat, sigma=5.0)
#     else:
#         residual_rms = 0
#     bkg_level = float(np.mean(bkg_fit[~mask]) if np.any(~mask) else np.mean(bkg_fit))

#     print(f'[view_sca] background level={bkg_level:.4g}  RMS={residual_rms:.4g}', file=sys.stderr)
#     return bkg_fit, data_sub, mask, bkg_level, residual_rms


# ---------------------------------------------------------------------------
# Combined background + aperture photometry pipeline
# ---------------------------------------------------------------------------

def run_aperture_photometry(data, *, dq=None, fwhm_pix=1.5, detection_sigma=20.0,
                             aperture_radius_fwhm=2.5, annulus_inner_fwhm=6.0,
                             annulus_outer_fwhm=8.0,
                             box_size=64, filter_size=3,
                             snr_threshold=5.0):
    """Fit background, detect sources, and run aperture photometry.

    Returns
    -------
    sources : astropy.table.Table or None
    phot_table : astropy.table.Table or None
    sp : SourcePhotometry
    stats : dict
        Keys: bkg_level, bkg_rms, threshold, n_sources, bkg_fit, data_sub, poly_degree
    """
    ny, nx = data.shape
    bkg_fit, data_sub, mask, bkg_level, residual_rms = fit_background(
        data, dq=dq, box_size=box_size, filter_size=filter_size,
    )
    n_masked = int(np.sum(mask))
    print(f'[phot] image {ny}x{nx}  masked pixels: {n_masked} ({100*n_masked/mask.size:.1f}%)',
          file=sys.stderr)
    rms_median = float(np.median(residual_rms))
    print(f'[phot] background level={bkg_level:.4g}  RMS(median)={rms_median:.4g}  '
        f'threshold ({detection_sigma}σ)={detection_sigma * rms_median:.4g}',
        file=sys.stderr)
    sp = SourcePhotometry(
        fwhm_pix=fwhm_pix,
        detection_sigma=detection_sigma,
        aperture_radius_fwhm=aperture_radius_fwhm,
        annulus_inner_fwhm=annulus_inner_fwhm,
        annulus_outer_fwhm=annulus_outer_fwhm,
    )

    print(f'[phot] detecting sources (FWHM={fwhm_pix}px  aper={aperture_radius_fwhm}×FWHM  '
          f'annulus={annulus_inner_fwhm}–{annulus_outer_fwhm}×FWHM) ...', file=sys.stderr)
    sources = sp.detect_sources(data_sub, residual_rms, mask=mask)
    n_sources = len(sources) if sources is not None else 0

    def _make_stats(n_sources):
        rms_median = (float(np.median(residual_rms))
                    if np.ndim(residual_rms) else float(residual_rms))
        return {
            'bkg_level': bkg_level,
            'bkg_rms': residual_rms,
            'bkg_rms_median': rms_median,
            'threshold': detection_sigma * rms_median,
            'n_sources': n_sources,
            'bkg_fit': bkg_fit,
            'data_sub': data_sub,
            'bkg_method': 'Background2D',
            'box_size': box_size,
            'filter_size': filter_size,
        }

    if sources is None or len(sources) == 0: 
        return None, None, sp, _make_stats(0)

    print(f'[phot] {n_sources} sources detected — running aperture photometry ...', file=sys.stderr)
    phot_table = sp.aperture_photometry_on_frame(data_sub, sources, residual_rms, mask=mask)
    if phot_table is not None and 'snr' in phot_table.colnames:
        snr = phot_table['snr']
        print(f'[phot] SNR  min={float(snr.min()):.1f}  median={float(np.median(snr)):.1f}  '
              f'max={float(snr.max()):.1f}', file=sys.stderr)
        keep = snr >= snr_threshold
        n_kept = int(np.sum(keep))
        if n_kept < n_sources:
            print(f'[phot] SNR >= {snr_threshold}: {n_kept}/{n_sources} sources kept', file=sys.stderr)
            sources = sources[keep]
            phot_table = phot_table[keep]
            n_sources = n_kept

    # residual_rms is now a 2D map from Background2D; keep a scalar summary
    rms_median = float(np.median(residual_rms)) if np.ndim(residual_rms) else float(residual_rms)

    return sources, phot_table, sp, _make_stats(n_sources)

