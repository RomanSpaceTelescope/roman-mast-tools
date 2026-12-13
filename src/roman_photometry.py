"""
Robust photometry pipeline for Roman/WFI L2 images.

Implements:
- DQ-aware masking (selective bits, not blanket dq != 0)
- Iterative source-aware Background2D
- Segmentation + deblending detection
- Source-aware annulus for local background
- Position-dependent STPSF aperture correction
- Corrected error propagation
- CRDS PAM and zeropoint integration
"""

import os
import sys
import json
import warnings
import numpy as np

import roman_env
roman_env.apply_defaults()

from astropy.io import fits
from astropy.stats import SigmaClip, sigma_clipped_stats
from astropy.table import Table, vstack
from astropy.coordinates import SkyCoord
from astropy import units as u

import photutils as _photutils
_photutils.future_column_names = True

from photutils.aperture import (
    CircularAperture, CircularAnnulus,
    aperture_photometry, ApertureStats,
)
from photutils.background import (
    Background2D, MedianBackground, MMMBackground, SExtractorBackground,
)
from photutils.segmentation import (
    detect_sources, deblend_sources, SourceCatalog, detect_threshold,
)
from photutils.centroids import centroid_com, centroid_sources

from scipy.ndimage import binary_dilation
from scipy.interpolate import RegularGridInterpolator

try:
    import stpsf
    HAS_STPSF = True
    # stpsf emits "outside the range of the reference data" via the logging
    # module (not warnings), so warnings.filterwarnings can't silence it.
    # Raise its logger to ERROR to suppress those chatty WARN messages at
    # every off-grid field point.
    import logging as _logging
    for _name in ('stpsf', 'poppy'):
        _logging.getLogger(_name).setLevel(_logging.ERROR)
except ImportError:
    HAS_STPSF = False
    warnings.warn("stpsf not available; aperture correction will fall back to 1.0")

# Roman WFI DQ bits (from roman_datamodels.dqflags.pixel)
# We define locally so this module works without roman_datamodels installed.
DQ_DO_NOT_USE      = 1 << 0
DQ_SATURATED       = 1 << 1
DQ_JUMP_DET        = 1 << 2
DQ_DROPOUT         = 1 << 3
DQ_OUTLIER         = 1 << 4
DQ_PERSISTENCE     = 1 << 5
DQ_AD_FLOOR        = 1 << 6
DQ_RESERVED        = 1 << 7
DQ_UNRELIABLE_ERR  = 1 << 8
DQ_NON_SCIENCE     = 1 << 9
DQ_DEAD            = 1 << 10
DQ_HOT             = 1 << 11
DQ_WARM            = 1 << 12
DQ_LOW_QE          = 1 << 13
DQ_RC              = 1 << 14
DQ_TELEGRAPH       = 1 << 15
DQ_NONLINEAR       = 1 << 16
DQ_BAD_REF_PIXEL   = 1 << 17
DQ_NO_FLAT_FIELD   = 1 << 18
DQ_NO_GAIN_VALUE   = 1 << 19
DQ_NO_LIN_CORR     = 1 << 20
DQ_NO_SAT_CHECK    = 1 << 21
DQ_UNRELIABLE_BIAS = 1 << 22
DQ_UNRELIABLE_DARK = 1 << 23
DQ_UNRELIABLE_SLOPE = 1 << 24
DQ_UNRELIABLE_FLAT = 1 << 25
DQ_OPEN            = 1 << 26
DQ_ADJ_OPEN        = 1 << 27
DQ_UNRELIABLE_RESET = 1 << 28
DQ_MSA_FAILED_OPEN = 1 << 29
DQ_OTHER_BAD_PIXEL = 1 << 30

# Default "bad" bits that should always be masked for photometry
DEFAULT_BAD_BITS = (
    DQ_DO_NOT_USE | DQ_SATURATED | DQ_NO_LIN_CORR |
    DQ_NO_GAIN_VALUE | DQ_DEAD | DQ_NON_SCIENCE |
    DQ_BAD_REF_PIXEL | DQ_NO_FLAT_FIELD
)
# Note: JUMP_DET, HOT, WARM, PERSISTENCE are intentionally NOT in defaults;
# these are usually already corrected in the L2 rate image.

ROMAN_PIXEL_SCALE_ARCSEC = 0.11

# ---------------------------------------------------------------------------
# photutils API compatibility (3.0 renamed several keyword args and attrs).
# We detect at import time and dispatch through wrappers so we do not have to
# pin a specific photutils version.
# ---------------------------------------------------------------------------
import inspect as _inspect

_DET_SIG = _inspect.signature(detect_sources).parameters
_DEB_SIG = _inspect.signature(deblend_sources).parameters
_NPIX_KW = 'n_pixels' if 'n_pixels' in _DET_SIG else 'npixels'
_NLEV_KW = 'n_levels' if 'n_levels' in _DEB_SIG else 'nlevels'

def _detect_sources(data, threshold, npixels, mask=None, **kw):
    return detect_sources(data, threshold, mask=mask, **{_NPIX_KW: npixels, **kw})

def _deblend_sources(data, segm, npixels, nlevels=32, contrast=0.001, **kw):
    return deblend_sources(
        data, segm,
        **{_NPIX_KW: npixels, _NLEV_KW: nlevels},
        contrast=contrast, **kw,
    )

def _seg_nlabels(segm):
    return getattr(segm, 'n_labels', getattr(segm, 'nlabels', 0))


# photutils' deblender builds watershed markers level by level; for every
# label at the lower level, make_marker_segment re-scans the whole source
# cutout (`segment_lower == label`), i.e. O(n_labels x n_pixels) per level.
# A single huge segment (crowded field, bright-star halo) with thousands of
# sub-labels turns that quadratic and pins one worker for tens of minutes
# while the other SCAs sit idle. This replacement finds the lower labels
# that split into >=2 upper labels in one pass over the (lower, upper) label
# pairs; the returned markers are identical to photutils' (tested).
def _fast_make_marker_segment(self, segment_lower, segment_upper):
    if segment_lower is None:
        return segment_upper

    lower = segment_lower.ravel()
    upper = segment_upper.ravel()
    both = (lower > 0) & (upper > 0)
    if not both.any():
        return segment_lower
    lo = lower[both].astype(np.int64)
    up = upper[both].astype(np.int64)
    pairs = np.unique(lo * (int(up.max()) + 1) + up) // (int(up.max()) + 1)
    parents, n_children = np.unique(pairs, return_counts=True)
    split = parents[n_children >= 2]
    if split.size == 0:
        return segment_lower

    from scipy.ndimage import label as ndi_label
    markers = segment_lower.astype(bool)
    in_split = np.isin(segment_lower, split)
    markers[in_split] = segment_upper[in_split].astype(bool)
    return ndi_label(markers, structure=self.footprint)[0]


def convolve_separable(data, kernel, mask=None):
    """astropy ``convolve(data, kernel, mask=mask, nan_treatment='fill')``
    for a separable (e.g. Gaussian) kernel, as two 1-D passes.

    Same semantics as the astropy defaults used here (masked and non-finite
    pixels -> 0, kernel normalised to unit sum, zero padding outside the
    image); agrees with astropy to ~3e-8 relative on a full SCA. A KxK kernel
    costs 2K instead of K^2 multiply-adds per pixel (7x faster at 17x17).
    Non-separable kernels fall back to astropy.
    """
    from scipy.ndimage import convolve1d
    k = np.asarray(getattr(kernel, 'array', kernel), dtype=float)
    k = k / k.sum()
    u, s, vt = np.linalg.svd(k)
    if s.size > 1 and s[1] > 1e-10 * s[0]:
        from astropy.convolution import convolve
        return convolve(data, kernel, mask=mask, nan_treatment='fill',
                        normalize_kernel=True)
    col = u[:, 0] * np.sqrt(s[0])
    row = vt[0] * np.sqrt(s[0])
    x = np.array(data, dtype=float)
    bad = ~np.isfinite(x)
    if mask is not None:
        bad |= mask
    x[bad] = 0.0
    x = convolve1d(x, row, axis=1, mode='constant', cval=0.0)
    return convolve1d(x, col, axis=0, mode='constant', cval=0.0)


def _multi_peak_labels(data, segm_data):
    """Labels of segments holding >=2 local maxima (8-connected).

    Every connected component of {pixel in segment : data > t} contains a
    pixel that is >= all of its in-segment neighbours (its own maximum), so
    a segment that splits at any deblending threshold has >=2 such pixels.
    Plateaus and the float32 cast can only over-count, never under-count,
    so skipping the rest never changes what deblend_sources returns.
    """
    from scipy.ndimage import maximum_filter
    inside = segm_data > 0
    work = np.full(segm_data.shape, -np.inf, dtype=np.float32)
    work[inside] = data[inside]
    peak = inside & (work >= maximum_filter(work, size=3, mode='constant',
                                            cval=-np.inf))
    n = int(segm_data.max()) + 1
    counts = np.bincount(segm_data[peak], minlength=n)
    # NaNs poison the max filter for their neighbours, which could hide a
    # peak: always deblend any segment that touches a non-finite value.
    bad = inside & ~np.isfinite(work)
    if bad.any():
        counts[np.unique(segm_data[bad])] = 2
    return np.flatnonzero(counts >= 2)


def _install_fast_deblend_markers():
    try:
        from photutils.segmentation import deblend as _deblend_mod
        cls = _deblend_mod._SingleSourceDeblender
    except (ImportError, AttributeError):
        return False  # older/newer photutils layout: keep the stock method
    if not hasattr(cls, 'make_marker_segment'):
        return False
    cls.make_marker_segment = _fast_make_marker_segment
    return True


_FAST_DEBLEND_MARKERS = _install_fast_deblend_markers()


# ApertureStats materializes every cutout (plus sigma-clip copies) for all
# apertures at once — ~80 KB per 15–22 px annulus. Crowded Roman SCAs carry
# 40k+ sources, so a single call needs several GB and gets workers OOM-killed.
# Chunking over sources gives identical per-source results in bounded memory.
APERTURE_STATS_CHUNK = int(os.environ.get('ROMAN_APSTATS_CHUNK', '2000'))

# Escape hatch back to photutils' per-source ApertureStats clipping.
VECTORIZED_ANNULUS = os.environ.get('ROMAN_VECTORIZED_ANNULUS', '1') != '0'


def aperture_stats_chunked(data, make_aperture, positions, attrs,
                           chunk=None, **kwargs):
    """Run ApertureStats over `positions` in chunks; return {attr: ndarray}.

    `make_aperture(pos_chunk)` builds the aperture for one chunk. `attrs` are
    ApertureStats attribute names; Quantity results are stripped to values.
    """
    positions = np.atleast_2d(positions)
    chunk = chunk or APERTURE_STATS_CHUNK
    parts = {a: [] for a in attrs}
    for i in range(0, len(positions), chunk):
        st = ApertureStats(data, make_aperture(positions[i:i + chunk]), **kwargs)
        for a in attrs:
            v = getattr(st, a)
            parts[a].append(np.atleast_1d(np.asarray(getattr(v, 'value', v), dtype=float)))
    return {a: (np.concatenate(p) if p else np.array([], dtype=float))
            for a, p in parts.items()}


def annulus_sigclip_stats(data, positions, r_in, r_out, mask=None,
                          sigma=3.0, maxiters=5, chunk=None):
    """Sigma-clipped median/std/npix per annulus, vectorized across sources.

    Reproduces ApertureStats(data, CircularAnnulus, sigma_clip=SigmaClip(
    sigma, maxiters)).median / .std / .center_aper_area: same 'center'-method
    pixel selection (photutils' own to_mask), same clip loop (median ± sigma*std
    on the survivors, stop when nothing changes or at maxiters). ApertureStats
    clips each source in a Python loop — ~75% of point-photometry time on a
    crowded SCA; here each clip iteration is one nanmedian/nanstd over a
    (sources × annulus-pixels) block. Results agree to float round-off.
    """
    positions = np.atleast_2d(positions)
    chunk = chunk or APERTURE_STATS_CHUNK
    ny, nx = data.shape
    med_out, std_out, npix_out = [], [], []
    for i0 in range(0, len(positions), chunk):
        apmasks = CircularAnnulus(positions[i0:i0 + chunk], r_in=r_in,
                                  r_out=r_out).to_mask(method='center')
        rows = []
        for am in apmasks:
            slc_large, slc_small = am.get_overlap_slices((ny, nx))
            if slc_large is None:
                rows.append(np.empty(0))
                continue
            sel = am.data[slc_small] > 0
            vals = data[slc_large][sel]
            ok = np.isfinite(vals)
            if mask is not None:
                ok &= ~mask[slc_large][sel]
            rows.append(vals[ok])
        width = max((len(r) for r in rows), default=0)
        v = np.full((len(rows), max(width, 1)), np.nan)
        for j, r in enumerate(rows):
            v[j, :len(r)] = r
        with warnings.catch_warnings(), np.errstate(invalid='ignore'):
            warnings.simplefilter('ignore', RuntimeWarning)
            active = np.ones(len(rows), dtype=bool)
            for _ in range(maxiters):
                if not active.any():
                    break
                va = v[active]
                cen = np.nanmedian(va, axis=1)
                std = np.nanstd(va, axis=1)
                lo = (cen - sigma * std)[:, None]
                hi = (cen + sigma * std)[:, None]
                clip = (va < lo) | (va > hi)
                nchanged = clip.sum(axis=1)
                va[clip] = np.nan
                v[active] = va
                idx = np.flatnonzero(active)
                active[idx[nchanged == 0]] = False
            med_out.append(np.nanmedian(v, axis=1))
            std_out.append(np.nanstd(v, axis=1))
        npix_out.append(np.isfinite(v).sum(axis=1))
    if not med_out:
        return np.array([]), np.array([]), np.array([], dtype=int)
    return (np.concatenate(med_out), np.concatenate(std_out),
            np.concatenate(npix_out))

def _make_source_catalog(data, segm, error=None, mask=None,
                          kron_factor=2.5, kron_min_radius=1.5):
    """
    Build a photutils SourceCatalog, trying a few kron_params shapes so
    we work across photutils versions.

    - Older (pre-3.0): 5-tuple ('mask', factor, min_radius, 'exact', subpixels).
    - 3.x default:     2-tuple (factor, min_radius).
    - Fallback:        omit kron_params entirely (photutils uses its default).
    """
    attempts = [
        {'kron_params': (kron_factor, kron_min_radius)},
        {'kron_params': ('mask', kron_factor, kron_min_radius,
                          'exact', 2)},
        {},  # let photutils use its default
    ]
    last_err = None
    for kw in attempts:
        try:
            return SourceCatalog(data, segm, error=error, mask=mask, **kw)
        except (TypeError, ValueError) as e:
            last_err = e
            continue
    raise last_err

# ---------------------------------------------------------------------------
# PIECE 1: DQ mask builder
# ---------------------------------------------------------------------------

def build_bad_pixel_mask(dq, bad_bits=DEFAULT_BAD_BITS, extra_bits=0, data=None):
    """
    Build a boolean bad-pixel mask from a Roman DQ array.

    Parameters
    ----------
    dq : np.ndarray or None
        2D integer DQ array. If None, an all-False mask is returned
        (or based on data finiteness if data is provided).
    bad_bits : int
        Bitwise-OR of DQ bits considered bad. Default = DEFAULT_BAD_BITS.
    extra_bits : int
        Additional bits to mask (bitwise-OR into bad_bits).
    data : np.ndarray, optional
        If provided, non-finite pixels also masked.

    Returns
    -------
    mask : np.ndarray of bool
        True where pixel is bad. Shape = dq.shape (or data.shape).
    """
    all_bad = bad_bits | extra_bits

    if dq is None:
        if data is None:
            raise ValueError("Must provide dq or data")
        mask = np.zeros(data.shape, dtype=bool)
    else:
        mask = (np.asarray(dq).astype(np.uint32) & all_bad).astype(bool)

    if data is not None:
        mask |= ~np.isfinite(data)

    return mask


# ---------------------------------------------------------------------------
# PIECE 2: Iterative source-aware Background2D
# ---------------------------------------------------------------------------

def fit_background_iterative(data, bad_mask=None, box_size=128, filter_size=5,
                              sigma=3.0, exclude_percentile=50.0,
                              n_iterations=2, detect_nsigma=2.0,
                              dilate_sources=3, bkg_estimator='sextractor',
                              min_box_coverage=0.5,
                              relaxed_exclude_percentiles=(80.0, 90.0)):
    """
    Fit a smooth 2D background, iteratively masking sources.

    Parameters
    ----------
    data : np.ndarray
        2D image (raw, not background-subtracted).
    bad_mask : np.ndarray of bool, optional
        Pre-existing bad-pixel mask.
    box_size : int
        Background mesh cell size (pixels). 64-128 typical for Roman SCA.
    filter_size : int
        Median filter over mesh in cells.
    sigma : float
        Sigma-clipping threshold for mesh statistics.
    exclude_percentile : float
        Percentile of masked pixels above which a mesh cell is excluded.
    n_iterations : int
        Number of source-mask refinement iterations. 2 is usually enough.
    detect_nsigma : float
        Detection threshold for the source-mask pass (low, to catch faint wings).
    dilate_sources : int
        Binary-dilation iterations to grow the source mask (catches PSF wings).
    bkg_estimator : str
        'median', 'mmm', or 'sextractor'.
    min_box_coverage : float
        Minimum fraction of mesh boxes a refinement pass must be able to use.
        Below it, `relaxed_exclude_percentiles` are tried in turn, then the
        previous pass is kept.
    relaxed_exclude_percentiles : sequence of float
        Fallback exclude_percentile values for crowded fields.

    Returns
    -------
    bkg : photutils.background.Background2D
        Final background model (bkg.background is the 2D map).
    bkg_rms : np.ndarray
        Final 2D RMS map (bkg.background_rms).
    source_mask : np.ndarray of bool
        Union mask of detected sources from the last iteration.
    """
    data = np.asarray(data, dtype=np.float32)

    if bad_mask is None:
        bad_mask = ~np.isfinite(data)
    else:
        bad_mask = bad_mask | ~np.isfinite(data)

    estimator = {
        'median': MedianBackground(),
        'mmm': MMMBackground(),
        'sextractor': SExtractorBackground(),
    }[bkg_estimator]

    sigma_clip = SigmaClip(sigma=sigma, maxiters=5)

    source_mask = np.zeros(data.shape, dtype=bool)
    box_npix = float(np.prod(np.broadcast_to(box_size, 2)))

    def _fit(mask, excl):
        """Background2D plus the fraction of mesh boxes it could use."""
        b = Background2D(
            data,
            box_size=box_size,
            filter_size=filter_size,
            sigma_clip=sigma_clip,
            bkg_estimator=estimator,
            mask=mask,
            exclude_percentile=excl,
        )
        used = np.asarray(b.n_pixels_mesh) > box_npix * (1.0 - excl / 100.0)
        return b, float(np.mean(used))

    bkg = None
    for it in range(n_iterations + 1):
        combined_mask = bad_mask | source_mask

        # Crowded fields (e.g. the LMC): each refinement pass lowers the RMS,
        # so the 2-sigma dilated source mask grows until most boxes are more
        # than exclude_percentile masked. photutils then drops those boxes
        # and interpolates over them (1 box left = a flat map), or raises if
        # none are left. If fewer than min_box_coverage of the boxes survive,
        # let a box count with fewer unmasked pixels (at 90 %, a 128 px box
        # still has >= 1638 px); if even that doesn't cover the SCA, keep the
        # previous pass. Sparse fields keep ~100 % coverage at the default and
        # are unchanged.
        fitted = None
        for excl in (exclude_percentile, *relaxed_exclude_percentiles):
            if excl < exclude_percentile:
                continue
            try:
                b, coverage = _fit(combined_mask, excl)
            except ValueError:
                continue
            if coverage >= min_box_coverage or (bkg is None and excl == exclude_percentile):
                fitted = b
                if excl != exclude_percentile:
                    warnings.warn(f"Background pass {it}: {combined_mask.mean():.0%} of "
                                  f"pixels masked; exclude_percentile raised "
                                  f"{exclude_percentile:g} -> {excl:g} "
                                  f"({coverage:.0%} of boxes used)")
                break
        if fitted is None:
            if bkg is None:
                # First pass (no source mask yet): nothing to fall back to.
                fitted, _ = _fit(combined_mask, exclude_percentile)
            else:
                warnings.warn(f"Background pass {it}: {combined_mask.mean():.0%} of "
                              f"pixels masked, too few usable boxes; keeping "
                              f"pass {it - 1}")
                break
        bkg = fitted

        if it == n_iterations:
            break

        # Detect sources for next iteration's mask
        data_sub = data - bkg.background
        try:
            segm = _detect_sources(
                data_sub,
                threshold=detect_nsigma * bkg.background_rms,
                npixels=5,
                mask=bad_mask,
            )
            if segm is not None:
                source_mask = segm.data > 0
                if dilate_sources > 0:
                    source_mask = binary_dilation(
                        source_mask, iterations=dilate_sources
                    )
        except Exception as e:
            warnings.warn(f"Source detection failed at iter {it}: {e}")
            break

    return bkg, bkg.background_rms, source_mask


# ---------------------------------------------------------------------------
# PIECE 3: Segmentation-based detection with deblending
# ---------------------------------------------------------------------------

def detect_sources_segmentation(data_sub, bkg_rms, bad_mask=None,
                                  detection_nsigma=5.0, npixels=5,
                                  deblend=True, deblend_nlevels=32,
                                  deblend_contrast=0.001,
                                  kernel_fwhm=1.5,
                                  error=None,
                                  deblend_max_area=None,
                                  kernel=None):
    """
    Detect and deblend sources using photutils.segmentation.

    Parameters
    ----------
    data_sub : np.ndarray
        Background-subtracted image.
    bkg_rms : np.ndarray or float
        Per-pixel or scalar background RMS.
    bad_mask : np.ndarray of bool, optional
        Bad-pixel mask.
    detection_nsigma : float
        Threshold in units of bkg_rms.
    npixels : int
        Minimum connected pixels above threshold to count as a source.
    deblend : bool
        Run deblend_sources on the segmentation map.
    deblend_nlevels : int
        Number of multi-thresholding levels for deblending.
    deblend_contrast : float
        Fraction of total flux for a peak to be a separate source.
    kernel_fwhm : float
        FWHM (pixels) of the Gaussian kernel used to smooth before detection.
    error : np.ndarray, optional
        Per-pixel error array for SourceCatalog SNR estimation.
    deblend_max_area : int, optional
        Segments larger than this many pixels are left un-deblended (the
        deblender's cost grows quadratically with segment size). None or 0
        deblends everything.
    kernel : 2-D array, optional
        Smoothing kernel to use instead of the kernel_fwhm Gaussian (e.g. a
        library ePSF at native sampling: a matched filter). Normalised here.

    Returns
    -------
    sources : astropy.table.Table
        Table with columns: id, x_centroid, y_centroid, flux, area,
        semimajor_sigma, semiminor_sigma, orientation, elongation,
        ellipticity, max_value. Empty table if no sources found.
    segm : photutils.segmentation.SegmentationImage or None
        Final (possibly deblended) segmentation map.
    """
    from astropy.convolution import Gaussian2DKernel
    from astropy.stats import gaussian_fwhm_to_sigma

    if bad_mask is None:
        bad_mask = np.zeros(data_sub.shape, dtype=bool)

    if kernel is None:
        sigma = kernel_fwhm * gaussian_fwhm_to_sigma
        kernel = Gaussian2DKernel(sigma)
        kernel.normalize()
    else:
        kernel = np.asarray(kernel, float) / np.sum(kernel)

    # Replace NaNs in data BEFORE convolution so that convolve doesn't try to
    # interpolate across large contiguous masked regions (which triggers a
    # noisy warning on Roman images with reference-pixel or amp-glow corners).
    data_for_conv = np.where(np.isfinite(data_sub), data_sub, 0.0)

    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore",
            message="nan_treatment='interpolate'.*",
            category=Warning,
        )
        # Same result as astropy convolve(..., mask=bad_mask,
        # normalize_kernel=True, nan_treatment='fill', fill_value=0.0).
        data_conv = convolve_separable(data_for_conv, kernel, mask=bad_mask)

    threshold = detection_nsigma * np.asarray(bkg_rms)

    segm = _detect_sources(
        data_conv,
        threshold=threshold,
        npixels=npixels,
        mask=bad_mask,
    )

    if segm is None or _seg_nlabels(segm) == 0:
        return Table(), None

    deblend_labels = None
    if deblend:
        # Only segments with >=2 local maxima can split; photutils would
        # still run all nlevels thresholds on every single-peak star to find
        # that out. Skipping them leaves the segmentation byte-identical.
        labels = np.asarray(segm.labels)
        keep = np.isin(labels, _multi_peak_labels(data_conv, segm.data))
        if deblend_max_area:
            # photutils' watershed step drops sub-sources below `contrast`
            # one at a time, re-running the watershed over the whole segment
            # each time: O(n_markers x area). A crowded-field or bright-halo
            # segment of a few 1e5 px takes minutes-to-hours and stalls the
            # whole exposure. Leave such segments un-deblended (the extended
            # pass covers them).
            areas = np.bincount(segm.data.ravel())
            too_big = keep & (areas[labels] > deblend_max_area)
            if too_big.any():
                warnings.warn(
                    f"Not deblending {int(too_big.sum())} segment(s) larger than "
                    f"{int(deblend_max_area)} px "
                    f"(largest {int(areas[labels[too_big]].max())} px)")
                keep &= ~too_big
        deblend_labels = labels[keep]
        if deblend_labels.size == 0:
            deblend = False

    if deblend:
        try:
            segm = _deblend_sources(
                data_conv, segm,
                npixels=npixels,
                nlevels=deblend_nlevels,
                contrast=deblend_contrast,
                labels=deblend_labels,
                progress_bar=False,
            )
        except Exception as e:
            warnings.warn(f"Deblending failed: {e}. Using un-deblended segmentation.")

    # Use helper to handle version differences in kron_params API
    cat = _make_source_catalog(
        data_sub, segm,
        error=error,
        mask=bad_mask,
        kron_factor=2.5,
        kron_min_radius=1.5,
    )
    # Note: convolved_data is optional and some photutils versions don't support it.
    # We pass it if the SourceCatalog API accepts it.
    try:
        if hasattr(cat, '_convolved_data'):
            cat._convolved_data = data_conv
    except Exception:
        pass

    # Skip the Kron columns: nothing downstream of detection reads them
    # (_snr_column resolves on segment_flux/_err first), and Kron apertures
    # were ~half the detection-stage time on a crowded SCA.
    columns = [c for c in getattr(cat, 'default_columns', [])
               if not c.startswith('kron_')] or None
    tbl = cat.to_table(columns=columns)

    if 'xcentroid' in tbl.colnames:
        tbl.rename_column('xcentroid', 'x_centroid')
    if 'ycentroid' in tbl.colnames:
        tbl.rename_column('ycentroid', 'y_centroid')
    if 'segment_flux' in tbl.colnames:
        tbl.rename_column('segment_flux', 'flux')

    if 'semimajor_axis' in tbl.colnames and 'semiminor_axis' in tbl.colnames:
        a = np.asarray(tbl['semimajor_axis']).astype(float)
        b = np.asarray(tbl['semiminor_axis']).astype(float)
        tbl['elongation']  = a / np.maximum(b, 1e-6)
        tbl['ellipticity'] = 1.0 - b / np.maximum(a, 1e-6)

    if 'flux' in tbl.colnames:
        tbl.sort('flux', reverse=True)

    return tbl, segm


# ---------------------------------------------------------------------------
# PIECE 4: Source-aware annulus mask builder
# ---------------------------------------------------------------------------

def build_global_source_mask(segm, dilate=2):
    """
    Build a boolean mask covering ALL detected sources.

    Parameters
    ----------
    segm : photutils.segmentation.SegmentationImage or None
    dilate : int
        Binary-dilation iterations to catch PSF wings just outside the footprint.

    Returns
    -------
    mask : np.ndarray of bool or None
        True where any source is detected.
    """
    if segm is None:
        return None
    mask = segm.data > 0
    if dilate > 0:
        mask = binary_dilation(mask, iterations=dilate)
    return mask


def build_annulus_mask(bad_mask, source_mask, segm, source_id):
    """
    Build the mask to pass to ApertureStats on the background annulus.

    Excludes bad pixels + all OTHER sources (keeps current source's own pixels).

    Parameters
    ----------
    bad_mask : np.ndarray of bool
    source_mask : np.ndarray of bool
        Global union of all sources (from build_global_source_mask).
    segm : SegmentationImage or None
    source_id : int
        Segment label of the source being measured.

    Returns
    -------
    mask : np.ndarray of bool
    """
    if source_mask is None:
        return bad_mask

    own_segment = (segm.data == source_id) if segm is not None else np.zeros_like(source_mask)
    others_mask = source_mask & ~own_segment
    return bad_mask | others_mask


# ---------------------------------------------------------------------------
# PIECE 5: Robust aperture photometry with corrected error propagation
# ---------------------------------------------------------------------------

def aperture_photometry_robust(data_sub, err, positions, source_ids,
                                r_aperture, r_annulus_in, r_annulus_out,
                                bad_mask=None, global_source_mask=None,
                                segm=None, sigma_clip_sigma=3.0,
                                sigma_clip_maxiters=5):
    """
    Robust aperture photometry with source-aware local background.

    Parameters
    ----------
    data_sub : np.ndarray
        Background-subtracted image (global bkg already removed).
    err : np.ndarray
        Per-pixel 1-sigma error array.
    positions : (N, 2) array
        (x, y) source positions.
    source_ids : (N,) array of int
        Segment ID for each source (0 if no segmentation).
    r_aperture : float
        Aperture radius in pixels.
    r_annulus_in, r_annulus_out : float
        Annulus inner/outer radii in pixels.
    bad_mask : np.ndarray of bool, optional
    global_source_mask : np.ndarray of bool, optional
        Union of all sources (for annulus masking).
    segm : SegmentationImage, optional
    sigma_clip_sigma, sigma_clip_maxiters : SigmaClip parameters.

    Returns
    -------
    tbl : astropy.table.Table
        Columns: x, y, source_id, aperture_sum, aperture_sum_err,
                 local_bkg_per_pix, local_bkg_rms, npix_annulus,
                 flux_bkgsub, flux_err, snr.
    """
    positions = np.atleast_2d(positions)
    n = len(positions)
    if n == 0:
        return Table()

    ap_area = CircularAperture(positions[:1], r=r_aperture).area

    # photutils 3.x warns on NaN*weight in variance computation; NaN pixels are
    # already excluded by bad_mask, so replacing them with 0 is safe.
    err_safe = np.where(np.isfinite(err), err, 0.0) if err is not None else err

    ap_stats = aperture_stats_chunked(
        data_sub, lambda p: CircularAperture(p, r=r_aperture), positions,
        ('sum', 'sum_err'), error=err_safe, mask=bad_mask,
    )
    ap_sum = ap_stats['sum']
    ap_sum_err = ap_stats['sum_err']

    sigclip = SigmaClip(sigma=sigma_clip_sigma, maxiters=sigma_clip_maxiters)

    # Vectorized annulus stats: build one shared mask covering bad pixels and
    # all detected sources (including this source's own footprint). At the
    # default annulus radii (10-15 × FWHM), the annulus is well outside any
    # source's segment, so masking "own segment" too changes essentially no
    # annulus pixels vs. the per-source mask — but lets ApertureStats process
    # all N annuli in a single call instead of an N-iteration Python loop.
    if global_source_mask is not None:
        shared_ann_mask = (bad_mask | global_source_mask) if bad_mask is not None else global_source_mask
    else:
        shared_ann_mask = bad_mask

    # Don't swallow exceptions here: on photutils 3.x (which removed
    # ApertureStats.npixels) the old `except Exception` silently zeroed every
    # source's local background.
    if VECTORIZED_ANNULUS:
        local_bkg, local_bkg_rms, npix_ann = annulus_sigclip_stats(
            data_sub, positions, r_annulus_in, r_annulus_out,
            mask=shared_ann_mask, sigma=sigma_clip_sigma,
            maxiters=sigma_clip_maxiters,
        )
    else:
        # `center_aper_area` is the post-clip unmasked-pixel count (the old
        # `npixels`).
        ann_stats = aperture_stats_chunked(
            data_sub,
            lambda p: CircularAnnulus(p, r_in=r_annulus_in, r_out=r_annulus_out),
            positions, ('median', 'std', 'center_aper_area'),
            sigma_clip=sigclip, mask=shared_ann_mask,
        )
        local_bkg = ann_stats['median']
        local_bkg_rms = ann_stats['std']
        npix_ann = np.nan_to_num(ann_stats['center_aper_area']).astype(int)

    # Replace any NaN backgrounds (empty annuli) with zero
    bad_bkg = ~np.isfinite(local_bkg)
    local_bkg[bad_bkg] = 0.0
    local_bkg_rms[bad_bkg] = 0.0

    flux_bkgsub = ap_sum - local_bkg * ap_area

    # Error terms:
    # A: aperture Poisson + read noise (from err array)
    # B: uncertainty in mean background propagated over aperture area
    # C: pixel-to-pixel background scatter integrated over aperture
    with np.errstate(divide='ignore', invalid='ignore'):
        sigma_bkg_mean = local_bkg_rms / np.sqrt(np.maximum(npix_ann, 1))
    term_A_sq = ap_sum_err ** 2
    term_B_sq = (sigma_bkg_mean * ap_area) ** 2
    term_C_sq = (local_bkg_rms ** 2) * ap_area
    flux_err = np.sqrt(term_A_sq + term_B_sq + term_C_sq)

    snr = np.where(flux_err > 0, flux_bkgsub / flux_err, 0.0)

    tbl = Table({
        'x': positions[:, 0],
        'y': positions[:, 1],
        'source_id': np.asarray(source_ids, dtype=int),
        'aperture_sum': ap_sum,
        'aperture_sum_err': ap_sum_err,
        'local_bkg_per_pix': local_bkg,
        'local_bkg_rms': local_bkg_rms,
        'npix_annulus': npix_ann,
        'flux_bkgsub': flux_bkgsub,
        'flux_err': flux_err,
        'snr': snr,
    })
    return tbl


# ---------------------------------------------------------------------------
# PIECE 6: Position-dependent aperture correction from STPSF
# ---------------------------------------------------------------------------

_AP_CORR_CACHE = {}


def _apcorr_disk_cache_path(key):
    """Path to the on-disk EE grid file for a given cache key.

    Location:
      $ROMAN_APCORR_CACHE_DIR (if set), else ~/.cache/roman-mast-tools/apcorr/
    Filename encodes the key so grids computed once can be reused across
    exposures and processes.
    """
    filt, det, r_pix, grid_size, image_shape, oversample, fov_pixels = key
    ny, nx = image_shape
    base = os.environ.get('ROMAN_APCORR_CACHE_DIR')
    if not base:
        base = os.path.join(os.path.expanduser('~'), '.cache',
                            'roman-mast-tools', 'apcorr')
    fname = (f'{filt}_{det}_r{r_pix:.3f}_g{grid_size}_'
             f's{ny}x{nx}_o{oversample}_f{fov_pixels}.npz')
    return os.path.join(base, fname)


def make_aperture_correction(filter_name, detector_name, aperture_radius_pix,
                              grid_size=3, image_shape=(4088, 4088),
                              oversample=4, fov_pixels=101,
                              pixel_scale_arcsec=ROMAN_PIXEL_SCALE_ARCSEC,
                              use_cache=True, use_disk_cache=True):
    """
    Build a position-dependent aperture correction function for a WFI SCA.

    Parameters
    ----------
    filter_name : str
        e.g. 'F129'.
    detector_name : str
        e.g. 'WFI09' or 'SCA09'. Normalized internally.
    aperture_radius_pix : float
        Photometric aperture radius in detector pixels.
    grid_size : int
        Number of PSF calculation points per axis.
    image_shape : (ny, nx) tuple
    oversample : int
        STPSF oversampling factor.
    fov_pixels : int
        Size of PSF postage stamp at native scale.
    pixel_scale_arcsec : float
    use_cache : bool

    Returns
    -------
    ap_corr_func : callable
        f(x, y) -> multiplicative aperture correction (= 1 / EE).
        Accepts scalars or arrays.
    """
    det = detector_name.upper()
    if det.startswith('WFI'):
        det = 'SCA' + det[3:]
    if not det.startswith('SCA'):
        det = 'SCA' + det.zfill(2)

    key = (filter_name.upper(), det, float(aperture_radius_pix),
           grid_size, image_shape, oversample, fov_pixels)

    if use_cache and key in _AP_CORR_CACHE:
        return _AP_CORR_CACHE[key]

    ny, nx = image_shape

    # STPSF's field-dependent aberration table is defined on an interior
    # region of the SCA; sampling exactly at (0,0) or (nx-1, ny-1) triggers
    # a "nearest interpolated point" warning from stpsf. Inset the grid by
    # a small margin so all sample points fall inside the tabulated field.
    GRID_INSET_PIX = 32   # roughly the width of the reference-pixel border
    xs = np.linspace(GRID_INSET_PIX, nx - 1 - GRID_INSET_PIX, grid_size)
    ys = np.linspace(GRID_INSET_PIX, ny - 1 - GRID_INSET_PIX, grid_size)
    ee_grid = np.zeros((grid_size, grid_size), dtype=float)

    disk_path = _apcorr_disk_cache_path(key) if use_disk_cache else None
    if disk_path and os.path.exists(disk_path):
        try:
            with np.load(disk_path) as z:
                loaded_xs = z['xs']; loaded_ys = z['ys']; loaded_ee = z['ee']
            if (loaded_xs.shape == xs.shape and loaded_ys.shape == ys.shape
                    and loaded_ee.shape == (grid_size, grid_size)
                    and np.allclose(loaded_xs, xs) and np.allclose(loaded_ys, ys)
                    and np.all(np.isfinite(loaded_ee)) and np.all(loaded_ee > 0)):
                ee_grid = loaded_ee
                print(f"[apcorr] loaded cached EE grid for {det}/{filter_name.upper()} "
                      f"from {disk_path}", file=sys.stderr)
                interp = RegularGridInterpolator(
                    (ys, xs), ee_grid,
                    bounds_error=False, fill_value=None, method='linear',
                )
                def ap_corr_func(x, y):
                    x = np.atleast_1d(x).astype(float)
                    y = np.atleast_1d(y).astype(float)
                    pts = np.column_stack([np.clip(y, ys[0], ys[-1]),
                                           np.clip(x, xs[0], xs[-1])])
                    ee = interp(pts)
                    return 1.0 / np.clip(ee, 1e-6, None)
                if use_cache:
                    _AP_CORR_CACHE[key] = ap_corr_func
                return ap_corr_func
        except Exception as exc:
            warnings.warn(f"apcorr disk cache read failed ({disk_path}): {exc}")

    if not stpsf_ready():
        def _flat(x, y):
            return np.ones_like(np.atleast_1d(x), dtype=float)
        return _flat

    aperture_radius_arcsec = aperture_radius_pix * pixel_scale_arcsec

    print(f"[apcorr] Computing {grid_size}x{grid_size} PSF grid "
          f"for {det}/{filter_name} ...", file=sys.stderr)

    def _one_point(iy_ix):
        j, i = iy_ix
        x, y = float(xs[i]), float(ys[j])
        # WFI is not thread-safe (single mutable detector_position), so build
        # a fresh instance per task.
        w = stpsf.WFI()
        w.filter = filter_name.upper()
        w.detector = det
        w.detector_position = (x, y)
        psf = w.calc_psf(oversample=oversample, fov_pixels=fov_pixels)
        ee_func = stpsf.measure_ee(psf)
        ee_val = float(ee_func(aperture_radius_arcsec))
        if not np.isfinite(ee_val) or ee_val <= 0:
            ee_val = 1.0
        return j, i, x, y, ee_val

    from concurrent.futures import ThreadPoolExecutor, as_completed
    tasks = [(j, i) for j in range(grid_size) for i in range(grid_size)]
    # This function is typically called from inside a per-SCA subprocess of
    # roman-phot, so nesting os.cpu_count() threads here would oversubscribe
    # CPU + RAM (each thread holds a full stpsf.WFI + FFT buffer). Default to
    # a small number; allow override via env var.
    n_workers = int(os.environ.get('ROMAN_APCORR_THREADS', '2'))
    n_workers = max(1, min(n_workers, len(tasks)))
    with ThreadPoolExecutor(max_workers=n_workers) as pool:
        for fut in as_completed([pool.submit(_one_point, t) for t in tasks]):
            j, i, x, y, ee_val = fut.result()
            ee_grid[j, i] = ee_val
            print(f"  ({int(x)},{int(y)}) EE({aperture_radius_arcsec:.3f}\") "
                  f"= {ee_val:.4f}", file=sys.stderr)

    if disk_path is not None:
        try:
            os.makedirs(os.path.dirname(disk_path), exist_ok=True)
            tmp = f'{disk_path}.{os.getpid()}.tmp.npz'  # unique: array tasks share the cache dir
            np.savez_compressed(tmp, xs=xs, ys=ys, ee=ee_grid)
            os.replace(tmp, disk_path)
            print(f"[apcorr] cached EE grid -> {disk_path}", file=sys.stderr)
        except Exception as exc:
            warnings.warn(f"apcorr disk cache write failed ({disk_path}): {exc}")

    interp = RegularGridInterpolator(
        (ys, xs), ee_grid,
        bounds_error=False, fill_value=None, method='linear',
    )

    def ap_corr_func(x, y):
        x = np.atleast_1d(x).astype(float)
        y = np.atleast_1d(y).astype(float)
        pts = np.column_stack([np.clip(y, ys[0], ys[-1]),
                               np.clip(x, xs[0], xs[-1])])
        ee = interp(pts)
        return 1.0 / np.clip(ee, 1e-6, None)

    if use_cache:
        _AP_CORR_CACHE[key] = ap_corr_func

    return ap_corr_func


# ---------------------------------------------------------------------------
# PIECE 7: CRDS integration (PAM + zeropoint)
# ---------------------------------------------------------------------------

_STPSF_STATE = {}


def stpsf_ready():
    """True when stpsf is installed and finds data files of the version it
    needs. Checked once per process; when it fails, one clear message says
    how to fix it and aperture corrections are 1.0 (fluxes then miss the
    light outside the aperture, ~0.2 mag at 3.75 px)."""
    if 'ok' in _STPSF_STATE:
        return _STPSF_STATE['ok']
    ok, why = HAS_STPSF, 'stpsf is not installed'
    if ok:
        try:
            stpsf.utils.get_stpsf_data_path(
                data_version_min=getattr(stpsf, 'DATA_VERSION_MIN', None))
        except BaseException as e:          # stpsf raises OSError, sometimes SystemExit
            ok, why = False, str(e).strip().splitlines()[0]
    _STPSF_STATE['ok'] = ok
    _STPSF_STATE['why'] = '' if ok else why
    if not ok:
        print("[roman-phot] WARNING: STPSF can't be used, so the aperture correction "
              f"is 1.0 (fluxes too faint by the light outside the aperture): {why}\n"
              "  Fix: download the STPSF data files of the version stpsf asks for "
              "(https://stpsf.readthedocs.io/en/stable/installation.html#data-install) "
              "and set STPSF_PATH to their folder.", file=sys.stderr)
    return ok


def wcs_pixel_area_sr(wcs_hdr, x, y):
    """Sky area (sr) of the pixel at each 0-based (x, y), from the exposure's
    own WCS (the SIP header of the L2 gwcs): the cross product of the sky
    directions of the pixel's x and y edges, both as unit vectors. This is the
    pixel-area map romancal's source catalog uses for point sources (issue
    #243). NaN where the WCS can't be evaluated."""
    from astropy.wcs import WCS
    x = np.atleast_1d(np.asarray(x, float))
    y = np.atleast_1d(np.asarray(y, float))
    w = WCS(wcs_hdr)

    def _vec(px, py):
        ra, dec = w.all_pix2world(px, py, 0)
        ra, dec = np.radians(ra), np.radians(dec)
        return np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra),
                         np.sin(dec)], axis=-1)

    dx = _vec(x + 0.5, y) - _vec(x - 0.5, y)
    dy = _vec(x, y + 0.5) - _vec(x, y - 0.5)
    return np.linalg.norm(np.cross(dx, dy), axis=-1)


def point_source_pam(wcs_hdr, x, y, pixel_area_sr):
    """Pixel-area factor for point sources: Ω(x, y) / Ω_nominal.

    L2 images are surface brightness (MJy/sr, or DN/s on a flat field), so a
    star's summed pixels times the *nominal* pixel area (meta.photometry.
    pixel_area, what the zeropoint uses) is off by the local pixel area over
    the nominal one. Multiply fluxes by this factor (add -2.5 log10 of it to
    magnitudes). 1.0 where there is no WCS or no nominal area."""
    n = len(np.atleast_1d(x))
    if wcs_hdr is None or not pixel_area_sr or not np.isfinite(pixel_area_sr):
        return np.ones(n)
    try:
        r = wcs_pixel_area_sr(wcs_hdr, x, y) / float(pixel_area_sr)
    except Exception as e:
        warnings.warn(f'pixel-area map from the WCS failed: {e}')
        return np.ones(n)
    # A WCS that's broken far from the stars it was fit to: leave those alone.
    return np.where(np.isfinite(r) & (r > 0.8) & (r < 1.25), r, 1.0)


def apply_pam_and_get_zeropoint(data, err, detector_name, filter_name,
                                 start_time, pixel_area=None,
                                 apply_pam=True, need_arrays=True):
    """
    Apply CRDS pixel-area-map correction and compute AB zeropoint.

    Parameters
    ----------
    data, err : np.ndarray
        Science and error arrays. Copies are returned; inputs not modified.
    detector_name : str, e.g. 'WFI09'
    filter_name : str, e.g. 'F129'
    start_time : str
        ISO time string for CRDS parameter lookup.
    pixel_area : float, optional
        Pixel area in steradians. If None, computed from ROMAN_PIXEL_SCALE_ARCSEC.
    apply_pam : bool
        If False, PAM is skipped but zeropoint still computed.
    need_arrays : bool
        If False, only the zeropoint is wanted: skip the data/err copies and
        the ~67 MB area-reference read, and return None for both arrays.

    Returns
    -------
    data_corr, err_corr : np.ndarray
    zp_ab : float
        AB magnitude zeropoint.
    info : dict
        Diagnostic info: photmjsr, pixel_area, pam_applied, zp_ab.
    """
    try:
        import crds
        import roman_datamodels as rdm
    except ImportError as e:
        warnings.warn(f"CRDS/roman_datamodels unavailable: {e}")
        if not need_arrays:
            return None, None, np.nan, {'error': str(e)}
        return data.copy(), err.copy(), np.nan, {'error': str(e)}

    reftypes = ['area', 'photom'] if (apply_pam and need_arrays) else ['photom']
    crds_dict = {
        'ROMAN.META.INSTRUMENT.DETECTOR': detector_name,
        'ROMAN.META.INSTRUMENT.NAME': 'WFI',
        'ROMAN.META.EXPOSURE.START_TIME': start_time,
    }

    try:
        ref = crds.getreferences(
            crds_dict, observatory='roman',
            reftypes=reftypes, ignore_cache=False,
        )
    except Exception as e:
        warnings.warn(f"CRDS getreferences failed: {e}")
        if not need_arrays:
            return None, None, np.nan, {'error': str(e)}
        return data.copy(), err.copy(), np.nan, {'error': str(e)}

    data_corr = data.copy() if need_arrays else None
    err_corr = err.copy() if need_arrays else None
    pam_applied = False

    if apply_pam and need_arrays and 'area' in ref:
        try:
            with rdm.open(ref['area']) as pam:
                pam_data = np.asarray(pam.data)
                data_corr *= pam_data
                err_corr *= pam_data
                pam_applied = True
        except Exception as e:
            warnings.warn(f"PAM correction failed: {e}")

    photmjsr = np.nan
    try:
        with rdm.open(ref['photom']) as photom_model:
            phot_table = photom_model.phot_table
            # Enable the spectral equivalency for the duration of the lookup:
            # some rad schemas carry a wavelength column in Å, and column
            # access can trigger an Å↔Hz conversion that fails without it.
            with u.set_enabled_equivalencies(u.spectral()):
                entry = phot_table[filter_name.upper()]
                raw = entry['photmjsr']
            # Strip units defensively — photmjsr is MJy/sr by definition; if
            # the schema wraps it in a Quantity, .value is enough. If unit
            # coercion still fails, fall through to the outer except.
            photmjsr = float(getattr(raw, 'value', raw))
    except Exception as e:
        warnings.warn(f"Failed to read photmjsr from photom ref: {e}")

    if pixel_area is None or not np.isfinite(pixel_area) or pixel_area <= 0:
        pixel_area = (ROMAN_PIXEL_SCALE_ARCSEC / 206265.0) ** 2

    if np.isfinite(photmjsr) and photmjsr > 0:
        photfnu = photmjsr * 1e6 * pixel_area
        zp_ab = -2.5 * np.log10(photfnu) + 8.90
    else:
        zp_ab = np.nan

    info = {
        'photmjsr': photmjsr,
        'pixel_area_sr': pixel_area,
        'pam_applied': pam_applied,
        'zp_ab': zp_ab,
    }
    return data_corr, err_corr, zp_ab, info


# ---------------------------------------------------------------------------
# PIECE 8: Saturation/bright-star mask (softened)
# ---------------------------------------------------------------------------

def build_saturation_mask(dq, data, bkg_rms_scalar,
                           sat_dilate=8, flux_ceil_sigma=1000.0):
    """
    Build a mask for saturated pixels and their immediate halos.

    Parameters
    ----------
    dq : np.ndarray or None
    data : np.ndarray
    bkg_rms_scalar : float
        Scalar median RMS for the flux ceiling.
    sat_dilate : int
        Dilation iterations around SATURATED pixels.
    flux_ceil_sigma : float
        Pixels above flux_ceil_sigma * bkg_rms are also masked.

    Returns
    -------
    mask : np.ndarray of bool
    info : dict
    """
    ny, nx = data.shape
    mask = np.zeros((ny, nx), dtype=bool)

    n_sat_raw = 0
    if dq is not None:
        sat_pix = (np.asarray(dq).astype(np.uint32) & DQ_SATURATED).astype(bool)
        n_sat_raw = int(sat_pix.sum())
        if sat_dilate > 0 and n_sat_raw > 0:
            sat_pix = binary_dilation(sat_pix, iterations=sat_dilate)
        mask |= sat_pix

    flux_ceiling = flux_ceil_sigma * bkg_rms_scalar
    ceil_mask = np.isfinite(data) & (data > flux_ceiling)
    mask |= ceil_mask

    info = {
        'sat_dilate': sat_dilate,
        'flux_ceil_sigma': flux_ceil_sigma,
        'sky_rms': float(bkg_rms_scalar),
        'flux_ceiling_DN_s': float(flux_ceiling),
        'sat_pixels_raw': n_sat_raw,
        'sat_pixels_dilated': int(mask.sum()) - int(ceil_mask.sum()),
        'flux_ceil_pixels': int(ceil_mask.sum()),
        'combined_pixels': int(mask.sum()),
        'combined_pct': 100.0 * mask.sum() / mask.size,
    }
    return mask, info


# ---------------------------------------------------------------------------
# PIECE 9: Curve-of-growth diagnostic
# ---------------------------------------------------------------------------

def curve_of_growth(data_sub, err, positions, bad_mask=None,
                     global_source_mask=None,
                     radii=None, ref_radius=None,
                     annulus_in=25.0, annulus_out=35.0,
                     min_nn_distance=None, nn_distances=None,
                     n_bright=50):
    """
    Empirical curve of growth from bright isolated stars.

    Parameters
    ----------
    data_sub : np.ndarray
    err : np.ndarray
    positions : (N, 2) array
    bad_mask, global_source_mask : optional masks
    radii : array-like, optional
        Aperture radii in pixels. Default: np.arange(1.0, 12.5, 0.5).
    ref_radius : float, optional
        Reference radius for normalization (default: max(radii)).
    annulus_in, annulus_out : float
        Large annulus for local bkg; must be > max(radii).
    min_nn_distance : float, optional
        Reject stars closer than this to a neighbor (pixels).
    nn_distances : (N,) array, optional
        Precomputed nearest-neighbor distances for filtering.
    n_bright : int
        Use this many brightest stars.

    Returns
    -------
    tbl : Table
        Columns: radius_pix, radius_arcsec, median_flux_norm,
        mad_flux_norm, n_stars_used.
    """
    if radii is None:
        radii = np.arange(1.0, 12.5, 0.5)
    radii = np.asarray(radii, dtype=float)
    if ref_radius is None:
        ref_radius = float(radii[-1])

    positions = np.atleast_2d(positions).copy()

    if min_nn_distance is not None and nn_distances is not None:
        good = np.asarray(nn_distances) >= min_nn_distance
        positions = positions[good]

    if len(positions) == 0:
        return Table()

    r_rank = float(np.clip(np.median(radii), 2.0, radii[-1]))
    quick_ap = CircularAperture(positions, r=r_rank)
    quick = ApertureStats(data_sub, quick_ap, mask=bad_mask)
    order = np.argsort(-np.asarray(quick.sum))
    positions = positions[order[:n_bright]]

    if len(positions) == 0:
        return Table()

    ann = CircularAnnulus(positions, r_in=annulus_in, r_out=annulus_out)
    if global_source_mask is not None:
        ann_mask = ((bad_mask if bad_mask is not None else False) | global_source_mask)
    else:
        ann_mask = bad_mask
    sigclip = SigmaClip(sigma=3.0, maxiters=5)
    bkg_stats = ApertureStats(data_sub, ann, sigma_clip=sigclip, mask=ann_mask)
    bkg_per_pix = np.asarray(bkg_stats.median)

    n_stars = len(positions)
    flux_matrix = np.zeros((n_stars, len(radii)))

    for j, r in enumerate(radii):
        ap = CircularAperture(positions, r=float(r))
        st = ApertureStats(data_sub, ap, mask=bad_mask)
        flux_matrix[:, j] = np.asarray(st.sum) - bkg_per_pix * ap.area

    j_ref = int(np.argmin(np.abs(radii - ref_radius)))
    ref_flux = flux_matrix[:, j_ref]
    valid = np.isfinite(ref_flux) & (ref_flux > 0)
    if not valid.any():
        return Table()

    flux_norm = flux_matrix[valid] / ref_flux[valid, None]
    med = np.median(flux_norm, axis=0)
    mad = 1.4826 * np.median(np.abs(flux_norm - med), axis=0)

    return Table({
        'radius_pix': radii,
        'radius_arcsec': radii * ROMAN_PIXEL_SCALE_ARCSEC,
        'median_flux_norm': med,
        'mad_flux_norm': mad,
        'n_stars_used': np.full(len(radii), int(valid.sum())),
    })


# ---------------------------------------------------------------------------
# PIECE 10: Gaia forced-photometry helper
# ---------------------------------------------------------------------------

def gaia_positions_on_image(wcs, gaia_cat, image_shape, bad_mask=None,
                              image_data=None, affine_json_path=None,
                              centroid_box=5, id_column=None):
    """
    Map Gaia RA/Dec to image pixels, apply optional affine correction,
    and centroid on the image.

    Parameters
    ----------
    wcs : astropy WCS or gwcs.WCS
    gaia_cat : astropy.table.Table
        Must contain 'ra' and 'dec' columns (degrees).
    image_shape : (ny, nx)
    bad_mask : np.ndarray of bool, optional
    image_data : np.ndarray, optional
        Required for centroiding. If None, only initial positions are returned.
    affine_json_path : str, optional
        JSON with affine_offset_coefficients, affine_center_xy,
        affine_normalization (MSOS affine format).
    centroid_box : int
        Centroid box size in pixels.
    id_column : str, optional
        Column name for Gaia ID. Autodetects 'source_id'/'designation'/'id'.

    Returns
    -------
    tbl : astropy.table.Table
        Columns: gaia_id, ra, dec, x_init, y_init, x_centroid, y_centroid,
        nn_dist_arcsec, on_detector.
    """
    ny, nx = image_shape

    if id_column is None:
        for c in ('source_id', 'designation', 'id'):
            if c in gaia_cat.colnames:
                id_column = c
                break
    if id_column is None:
        raise ValueError("Could not find ID column in gaia_cat")

    def _to_ndarray(col):
        return col.value if hasattr(col, 'value') else np.asarray(col)

    ra_vals = _to_ndarray(gaia_cat['ra'])
    dec_vals = _to_ndarray(gaia_cat['dec'])

    x_cat, y_cat = None, None
    for method_name in ('world_to_pixel_values', 'backward_transform', 'invert'):
        if hasattr(wcs, method_name):
            try:
                x_cat, y_cat = getattr(wcs, method_name)(ra_vals, dec_vals)
                break
            except Exception:
                continue
    if x_cat is None:
        try:
            import galsim
            x_cat, y_cat = wcs.radecToxy(ra_vals, dec_vals, units=galsim.degrees)
        except Exception as e:
            raise RuntimeError(f"Could not project Gaia to pixels: {e}")
    x_cat = np.asarray(x_cat, dtype=float)
    y_cat = np.asarray(y_cat, dtype=float)

    if affine_json_path is not None and os.path.exists(affine_json_path):
        with open(affine_json_path, 'r') as f:
            aff = json.load(f)
        co = np.array(aff['affine_offset_coefficients'])
        center = np.array(aff['affine_center_xy'])
        norm = float(aff['affine_normalization'])
        nominal_xy = np.column_stack([x_cat, y_cat])
        design = np.column_stack([(nominal_xy - center) / norm,
                                   np.ones(len(x_cat))])
        observed = nominal_xy + (design @ co)
        x_cat, y_cat = observed[:, 0], observed[:, 1]

    on_det = (np.isfinite(x_cat) & np.isfinite(y_cat) &
              (x_cat >= 0) & (x_cat < nx) &
              (y_cat >= 0) & (y_cat < ny))

    nn_arcsec = np.full(len(gaia_cat), np.nan)
    if on_det.sum() >= 2:
        coords = SkyCoord(ra=ra_vals[on_det] * u.deg, dec=dec_vals[on_det] * u.deg)
        _, d2d, _ = coords.match_to_catalog_sky(coords, nthneighbor=2)
        nn_arcsec[on_det] = d2d.arcsec

    x_cen = x_cat.copy()
    y_cen = y_cat.copy()
    if image_data is not None:
        idxs = np.where(on_det)[0]
        if len(idxs) > 0:
            try:
                xc_all, yc_all = centroid_sources(
                    image_data,
                    x_cat[idxs].astype(float),
                    y_cat[idxs].astype(float),
                    box_size=centroid_box,
                    centroid_func=centroid_com,
                    mask=bad_mask,
                )
                xc_all = np.asarray(xc_all, dtype=float)
                yc_all = np.asarray(yc_all, dtype=float)
                good = np.isfinite(xc_all) & np.isfinite(yc_all)
                x_cen[idxs[good]] = xc_all[good]
                y_cen[idxs[good]] = yc_all[good]
            except Exception:
                # Fall back to nominal positions if the vectorized call fails.
                pass

    return Table({
        'gaia_id': _to_ndarray(gaia_cat[id_column]),
        'ra': ra_vals,
        'dec': dec_vals,
        'x_init': x_cat,
        'y_init': y_cat,
        'x_centroid': x_cen,
        'y_centroid': y_cen,
        'nn_dist_arcsec': nn_arcsec,
        'on_detector': on_det,
    })


# ---------------------------------------------------------------------------
# PIECE 11: Config dataclass
# ---------------------------------------------------------------------------

from dataclasses import dataclass, asdict, field
from typing import Tuple


@dataclass
class PhotometryConfig:
    # Detection
    fwhm_pix: float = 1.5
    detection_nsigma: float = 5.0
    detection_npixels: int = 5
    deblend: bool = True
    deblend_nlevels: int = 32
    deblend_contrast: float = 0.001

    # Background
    bkg_box_size: int = 128
    bkg_filter_size: int = 5
    bkg_sigma: float = 3.0
    bkg_estimator: str = 'sextractor'
    bkg_iterations: int = 2
    bkg_source_dilate: int = 3

    # Aperture (radii in FWHM units — converted internally)
    aperture_radius_fwhm: float = 2.5
    annulus_inner_fwhm: float = 10.0
    annulus_outer_fwhm: float = 15.0

    # Alternative: fixed radii in pixels (overrides FWHM-based if > 0)
    aperture_radius_pix: float = 0.0
    annulus_inner_pix: float = 0.0
    annulus_outer_pix: float = 0.0

    # DQ
    dq_bad_bits: int = DEFAULT_BAD_BITS

    # Saturation
    sat_dilate: int = 8
    flux_ceil_sigma: float = 1000.0

    # Post-detection filtering
    snr_threshold: float = 5.0
    max_ellipticity: float = 0.5

    # Aperture correction
    ap_corr_grid_size: int = 3
    ap_corr_oversample: int = 4
    ap_corr_fov_pixels: int = 101

    def resolved_radii(self):
        """Return (r_ap, r_in, r_out) in pixels."""
        r_ap = self.aperture_radius_pix if self.aperture_radius_pix > 0 \
               else self.aperture_radius_fwhm * self.fwhm_pix
        r_in = self.annulus_inner_pix if self.annulus_inner_pix > 0 \
               else self.annulus_inner_fwhm * self.fwhm_pix
        r_out = self.annulus_outer_pix if self.annulus_outer_pix > 0 \
                else self.annulus_outer_fwhm * self.fwhm_pix
        return float(r_ap), float(r_in), float(r_out)

    def to_dict(self):
        return asdict(self)


# ---------------------------------------------------------------------------
# PIECE 12: End-to-end orchestrator
# ---------------------------------------------------------------------------

def run_photometry(data, err, dq, wcs, detector_name, filter_name,
                   start_time, pixel_area=None,
                   config=None,
                   mode='detection',
                   gaia_cat=None, affine_json_path=None,
                   apply_pam=True,
                   return_diagnostics=True):
    """
    End-to-end robust photometry on a single Roman/WFI L2 image.

    Parameters
    ----------
    data, err, dq : np.ndarray
    wcs : WCS
    detector_name : str  (e.g., 'WFI09')
    filter_name : str    (e.g., 'F129')
    start_time : str     (ISO time)
    pixel_area : float, optional (sr)
    config : PhotometryConfig
    mode : {'detection', 'forced'}
        'detection' uses segmentation (PIECE 3) to find sources.
        'forced' projects gaia_cat positions onto the image (PIECE 10).
    gaia_cat : Table, required if mode == 'forced'
    affine_json_path : str, optional (forced mode)
    apply_pam : bool
    return_diagnostics : bool

    Returns
    -------
    phot_tbl : astropy.table.Table
    diag : dict  (only if return_diagnostics=True)
    """
    if config is None:
        config = PhotometryConfig()

    diag = {
        'config': config.to_dict(),
        'detector': detector_name,
        'filter': filter_name,
    }

    # --- 1. PAM + zeropoint (PIECE 7) ---
    data, err, zp_ab, zp_info = apply_pam_and_get_zeropoint(
        data, err, detector_name, filter_name, start_time,
        pixel_area=pixel_area, apply_pam=apply_pam,
    )
    diag['zeropoint'] = zp_info

    # --- 2. DQ mask (PIECE 1) ---
    bad_mask = build_bad_pixel_mask(dq, bad_bits=config.dq_bad_bits, data=data)
    diag['n_bad_pixels'] = int(bad_mask.sum())

    # --- 3. Iterative background (PIECE 2) ---
    bkg, bkg_rms, _pre_source_mask = fit_background_iterative(
        data, bad_mask=bad_mask,
        box_size=config.bkg_box_size,
        filter_size=config.bkg_filter_size,
        sigma=config.bkg_sigma,
        bkg_estimator=config.bkg_estimator,
        n_iterations=config.bkg_iterations,
        dilate_sources=config.bkg_source_dilate,
    )
    bkg_map = bkg.background  # photutils re-interpolates on every access
    data_sub = data - bkg_map
    bkg_rms_scalar = float(np.median(bkg_rms))
    diag['bkg_level'] = float(np.median(bkg_map[~bad_mask]))
    diag['bkg_rms_median'] = bkg_rms_scalar

    # --- 4. Saturation mask (PIECE 8) ---
    sat_mask, sat_info = build_saturation_mask(
        dq, data, bkg_rms_scalar,
        sat_dilate=config.sat_dilate,
        flux_ceil_sigma=config.flux_ceil_sigma,
    )
    diag['saturation_mask'] = sat_info
    # Combine into the detection mask (not the aperture-photometry bad_mask,
    # which intentionally stays DQ-only to avoid over-masking faint sources)
    detect_mask = bad_mask | sat_mask

    # --- 5. Source detection (PIECE 3 or PIECE 10) ---
    r_ap, r_in, r_out = config.resolved_radii()

    if mode == 'forced':
        if gaia_cat is None:
            raise ValueError("mode='forced' requires gaia_cat")
        pos_tbl = gaia_positions_on_image(
            wcs, gaia_cat, data.shape,
            bad_mask=bad_mask, image_data=data_sub,
            affine_json_path=affine_json_path,
        )
        on_det = pos_tbl['on_detector']
        positions = np.column_stack([
            pos_tbl['x_centroid'][on_det],
            pos_tbl['y_centroid'][on_det],
        ])
        source_ids = np.zeros(len(positions), dtype=int)
        segm = None
        global_source_mask = None
        diag['n_gaia_on_detector'] = int(on_det.sum())
        diag['n_gaia_total'] = len(gaia_cat)
    else:
        sources_tbl, segm = detect_sources_segmentation(
            data_sub, bkg_rms,
            bad_mask=detect_mask,
            detection_nsigma=config.detection_nsigma,
            npixels=config.detection_npixels,
            deblend=config.deblend,
            deblend_nlevels=config.deblend_nlevels,
            deblend_contrast=config.deblend_contrast,
            kernel_fwhm=config.fwhm_pix,
            error=err,
        )
        diag['n_sources_detected'] = len(sources_tbl)

        if len(sources_tbl) == 0:
            empty = Table()
            return (empty, diag) if return_diagnostics else empty

        # Filter by ellipticity
        if 'ellipticity' in sources_tbl.colnames:
            keep = np.asarray(sources_tbl['ellipticity']) <= config.max_ellipticity
            sources_tbl = sources_tbl[keep]

        positions = np.column_stack([
            np.asarray(sources_tbl['x_centroid']),
            np.asarray(sources_tbl['y_centroid']),
        ])
        source_ids = np.asarray(sources_tbl['label'] if 'label' in sources_tbl.colnames
                                else np.zeros(len(sources_tbl), dtype=int))
        global_source_mask = build_global_source_mask(segm, dilate=2)
        diag['n_sources_after_shape_cut'] = len(sources_tbl)

    # --- 6. Aperture photometry (PIECE 5) ---
    phot_tbl = aperture_photometry_robust(
        data_sub, err, positions, source_ids,
        r_aperture=r_ap, r_annulus_in=r_in, r_annulus_out=r_out,
        bad_mask=bad_mask,
        global_source_mask=global_source_mask,
        segm=segm,
    )

    if len(phot_tbl) == 0:
        return (phot_tbl, diag) if return_diagnostics else phot_tbl

    # --- 7. Aperture correction (PIECE 6) ---
    ap_corr_func = make_aperture_correction(
        filter_name, detector_name, r_ap,
        grid_size=config.ap_corr_grid_size,
        image_shape=data.shape,
        oversample=config.ap_corr_oversample,
        fov_pixels=config.ap_corr_fov_pixels,
    )
    ap_corr = ap_corr_func(phot_tbl['x'], phot_tbl['y'])
    phot_tbl['ap_corr'] = ap_corr
    phot_tbl['flux_apcorr'] = phot_tbl['flux_bkgsub'] * ap_corr
    phot_tbl['flux_err_apcorr'] = phot_tbl['flux_err'] * ap_corr
    phot_tbl['snr_apcorr'] = np.where(
        phot_tbl['flux_err_apcorr'] > 0,
        phot_tbl['flux_apcorr'] / phot_tbl['flux_err_apcorr'],
        0.0,
    )

    # --- 8. AB magnitudes ---
    if np.isfinite(zp_ab):
        with np.errstate(divide='ignore', invalid='ignore'):
            flux_pos = np.where(phot_tbl['flux_apcorr'] > 0, phot_tbl['flux_apcorr'], np.nan)
            phot_tbl['mag_ab'] = -2.5 * np.log10(flux_pos) + zp_ab
            phot_tbl['mag_err'] = 2.5 / np.log(10) * (
                phot_tbl['flux_err_apcorr'] / np.where(flux_pos > 0, flux_pos, np.nan)
            )
        phot_tbl['zp_ab'] = np.full(len(phot_tbl), zp_ab)

    # --- 9. SNR cut ---
    snr_col = 'snr_apcorr' if 'snr_apcorr' in phot_tbl.colnames else 'snr'
    keep = np.asarray(phot_tbl[snr_col]) >= config.snr_threshold
    phot_tbl = phot_tbl[keep]
    diag['n_sources_final'] = len(phot_tbl)

    print(f"[roman_photometry] {detector_name}/{filter_name}  "
          f"detected={diag.get('n_sources_detected', len(phot_tbl) + (~keep).sum())}  "
          f"final={len(phot_tbl)}  bkg={diag['bkg_level']:.4f}  "
          f"rms={bkg_rms_scalar:.5f}  zp_ab={zp_ab:.2f}",
          file=sys.stderr)

    return (phot_tbl, diag) if return_diagnostics else phot_tbl
