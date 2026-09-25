# ---
# jupyter:
#   jupytext:
#     text_representation:
#       format_name: percent
# ---
# %% [markdown]
# # Roman WFI L2 → Point & Extended Source Catalog Demo
#
# End-to-end walkthrough:
# 1. Load a Roman L2 ASDF image (or generate a synthetic fallback).
# 2. Build a DQ-aware bad-pixel mask.
# 3. Fit an iterative, source-aware 2-D background.
# 4. Detect sources twice — a "point-optimized" pass and an
#    "extended-optimized" pass — then merge.
# 5. Classify each source as point-like or extended using three
#    complementary morphological criteria.
# 6. Run robust aperture photometry with position-dependent EE correction
#    on the point catalog; use Kron-like segmentation photometry on the
#    extended catalog.
# 7. Save catalogs + diagnostic plots.
#
# Requires: `roman_photometry.py` in the same directory.

# %%
import os
import sys
import json
import argparse
import warnings
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Ellipse
from matplotlib.colors import LogNorm, Normalize

from astropy.stats import sigma_clipped_stats
from astropy.table import Table, join, vstack
from astropy.visualization import (
    ZScaleInterval, ImageNormalize, SqrtStretch, LinearStretch, AsinhStretch,
)
from astropy.io import fits
from astropy.wcs import WCS

# Silence noisy but harmless deprecation warnings while photutils 3.x / 4.x
# APIs coexist in the wild. Real errors still propagate.
from astropy.utils.exceptions import AstropyDeprecationWarning
warnings.filterwarnings("ignore", category=AstropyDeprecationWarning,
                        message=".*npixels.*")
warnings.filterwarnings("ignore", category=AstropyDeprecationWarning,
                        message=".*nlevels.*")
warnings.filterwarnings("ignore", category=AstropyDeprecationWarning,
                        message=".*nlabels.*")

# Local module built earlier
import roman_photometry as rp
from roman_photometry import (
    PhotometryConfig,
    build_bad_pixel_mask,
    fit_background_iterative,
    detect_sources_segmentation,
    build_global_source_mask,
    aperture_photometry_robust,
    make_aperture_correction,
    apply_pam_and_get_zeropoint,
    build_saturation_mask,
    curve_of_growth,
    ROMAN_PIXEL_SCALE_ARCSEC,
)

def _make_source_catalog(data, segm, error=None, mask=None,
                          kron_factor=2.5, kron_min_radius=1.5):
    """
    Build a photutils SourceCatalog, trying a few kron_params shapes so
    we work across photutils versions.

    - Older (pre-3.0): 5-tuple ('mask', factor, min_radius, 'exact', subpixels).
    - 3.x default:     2-tuple (factor, min_radius).
    - Fallback:        omit kron_params entirely (photutils uses its default).
    """
    from photutils.segmentation import SourceCatalog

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
    # Should not reach here
    raise last_err

# %% [markdown]
# ## Tunable constants
# Edit these to change point/extended classification thresholds.

# %%
# Detection
FWHM_POINT_PIX      = 1.5     # Roman WFI PSF FWHM (pixels)
FWHM_EXTENDED_PIX   = 4.5     # Smoothing kernel for extended pass (3x point)
DET_NSIGMA_POINT    = 10.0
DET_NSIGMA_EXTENDED = 3.0     # Lower threshold for low-surface-brightness
NPIX_MIN_POINT      = 5
NPIX_MIN_EXTENDED   = 15      # Extended sources should cover more pixels
DEBLEND_NLEVELS     = 32      # deblend_sources multi-threshold levels (pass 1)
DEBLEND_MAX_AREA    = 100_000 # px; larger pass-1 segments are not deblended
                              # (crowded blends / bright halos: deblend cost
                              # is quadratic in area). 0 = no cap.

# Aperture photometry (point sources)
AP_RADIUS_FWHM      = 2.5
ANN_INNER_FWHM      = 10.0    # Wider than default — see diagnostics analysis
ANN_OUTER_FWHM      = 15.0

# Point-source classification thresholds.
#
# These are RELATIVE to a data-driven PSF-size scale (see classify()).
# The demo self-calibrates the stellar locus from the pass-1 detections
# (which are dominated by real point sources) and expresses compactness
# and concentration as offsets from that locus.
MAX_ELLIP_POINT     = 0.30    # b/a > 0.70
COMPACT_TOL         = 0.50    # allow source_fwhm up to (1+COMPACT_TOL)*PSF_locus
CONCENTR_TOL        = 0.35    # allow concentration down to (1-CONCENTR_TOL)*locus
MIN_SNR_FOR_CLASS   = 8.0     # classify only sources above this SNR; else 'point'
MIN_SNR_FOR_LOCUS   = 20.0    # only use these to derive the stellar locus
# Legacy absolute thresholds (kept for diagnose script; not used by classify()):
MAX_COMPACT_POINT   = 2.5     # source_fwhm/kernel_fwhm; retuned from ~1.3
MIN_CONCENTR_POINT  = 0.25    # log10(SB_core/SB_ring); retuned from 0.40

# Matching between passes (pixels)
MATCH_RADIUS_PIX    = 2.0

# Interactive display (set True via --interactive on the CLI)
_INTERACTIVE = False

# Output
OUTPUT_DIR = Path("pointext_outputs")   # created by main(), not at import:
                                        # roman_phot workers import this module

# %% [markdown]
# ## Load a Roman L2 image
#
# Three input types are supported (auto-detected by extension):
#
# 1. **`.npz` cache** — a numpy zip with at minimum a `data` key. Optional
#    keys: `err`, `dq`, `detector`, `filter`, `start_time`, `pixel_area`,
#    `wcs_hdr_json` (a JSON list of `[key, value, comment]` triples that
#    astropy can turn into a FITS-WCS header).
# 2. **`.asdf` L2 file** — opened with `roman_datamodels` if available.
# 3. **`None`** — a synthetic Roman-like image is generated for demos.
#
# Fields not found in the input are filled with placeholders so the rest of
# the pipeline runs unchanged.

# %%
def load_roman_l2(filepath=None):
    """Return dict with data, err, dq, wcs, and header-derived metadata."""
    if filepath is None:
        print("[load] no path supplied — generating synthetic image")
        return _make_synthetic_wfi_image()

    filepath = str(filepath)
    if not os.path.exists(filepath):
        warnings.warn(f"[load] {filepath} not found — using synthetic image")
        return _make_synthetic_wfi_image()

    ext = os.path.splitext(filepath)[1].lower()

    if ext == ".npz":
        return _load_npz_cache(filepath)

    if ext == ".asdf":
        return _load_asdf_l2(filepath)

    warnings.warn(f"[load] unsupported extension {ext!r}; using synthetic")
    return _make_synthetic_wfi_image()


def _load_npz_cache(filepath):
    """Load a Roman image cached as an .npz (see user snippet)."""
    print(f"[load] npz cache: {filepath}")
    z = np.load(filepath, allow_pickle=False)

    # --- required ---
    data = np.asarray(z['data']).astype(np.float32, copy=True)

    # --- optional arrays ---
    dq  = np.asarray(z['dq']).copy()  if 'dq'  in z.files else None
    err = np.asarray(z['err']).copy() if 'err' in z.files else None

    # If err is absent, synthesize a rough err array so photometry code
    # that expects an error map does not crash. sqrt(max(data,0) + rms^2)
    # is a defensible first-order model.
    if err is None:
        good = (dq == 0) if dq is not None else np.isfinite(data)
        _, _, rms = sigma_clipped_stats(data[good], sigma=5)
        err = np.sqrt(np.maximum(data, 0.0) + float(rms) ** 2).astype(np.float32)
        print(f"[load]   err absent → synthesized from sqrt(data + rms^2), rms={rms:.4f}")

    # --- metadata (with fallbacks) ---
    detector = str(z['detector']) if 'detector' in z.files else "WFI09"
    filter_  = str(z['filter'])   if 'filter'   in z.files else "F129"
    start_time = (str(z['start_time']) if 'start_time' in z.files
                  else "2027-01-01T00:00:00")
    pixel_area = (float(z['pixel_area']) if 'pixel_area' in z.files
                  else (ROMAN_PIXEL_SCALE_ARCSEC / 206265.0) ** 2)

    # Normalize detector string to the "WFI##" convention used elsewhere
    if detector.upper().startswith("SCA"):
        detector = "WFI" + detector[-2:]
    if not detector.upper().startswith("WFI"):
        detector = f"WFI{int(detector):02d}"

    # --- WCS ---
    wcs = None
    if 'wcs_hdr_json' in z.files:
        try:
            hdr = fits.Header()
            entries = json.loads(str(z['wcs_hdr_json']))
            for item in entries:
                # tolerate both [key,val,comment] and [key,val]
                if len(item) == 3:
                    key, val, comment = item
                    hdr[key] = (val, comment)
                else:
                    key, val = item[0], item[1]
                    hdr[key] = val
            wcs = WCS(hdr)
            print(f"[load]   WCS reconstructed from wcs_hdr_json "
                  f"({len(entries)} cards)")
        except Exception as e:
            warnings.warn(f"[load] failed to build WCS from wcs_hdr_json: {e}")
            wcs = None

    # --- Quick sanity print, matching the user's snippet ---
    print(f"[load]   detector={detector} filter={filter_} shape={data.shape} "
          f"dtype={data.dtype}  DQ={'present' if dq is not None else 'absent'}")
    good = (dq == 0) if dq is not None else np.isfinite(data)
    _, sky_med, sky_rms = sigma_clipped_stats(data[good], sigma=5)
    print(f"[load]   sky median={sky_med:.4f}  rms={sky_rms:.4f} DN/s")

    return {
        'data': data,
        'err':  err,
        'dq':   dq,
        'wcs':  wcs,
        'detector':   detector,
        'filter':     filter_,
        'start_time': start_time,
        'pixel_area': pixel_area,
        'source':     filepath,
        'sky_median': float(sky_med),
        'sky_rms':    float(sky_rms),
    }


def _load_asdf_l2(filepath):
    """Load a native Roman L2 ASDF via roman_datamodels."""
    print(f"[load] asdf L2: {filepath}")
    try:
        import roman_datamodels as rdm
    except ImportError as e:
        warnings.warn(f"[load] roman_datamodels missing ({e}); using synthetic")
        return _make_synthetic_wfi_image()

    try:
        with rdm.open(filepath) as im:
            return {
                'data': np.asarray(im.data).copy(),
                'err':  np.asarray(im.err).copy(),
                'dq':   np.asarray(im.dq).copy(),
                'wcs':  im.meta.wcs,
                'detector':   im.meta.instrument.detector,
                'filter':     im.meta.instrument.optical_element,
                'start_time': (im.meta.exposure.start_time.isot
                                if hasattr(im.meta.exposure.start_time, 'isot')
                                else str(im.meta.exposure.start_time)),
                'pixel_area': getattr(im.meta.photometry, 'pixel_area', None),
                'source':     filepath,
            }
    except Exception as e:
        warnings.warn(f"[load] rdm.open failed ({e}); using synthetic")
        return _make_synthetic_wfi_image()


def _make_synthetic_wfi_image(shape=(1024, 1024),
                              n_stars=200, n_galaxies=30, seed=42):
    """Fallback synthetic Roman-like image for demos."""
    rng = np.random.default_rng(seed)
    ny, nx = shape
    yy, xx = np.mgrid[:ny, :nx]

    sky, rms = 0.27, 0.09
    data = rng.normal(sky, rms, shape).astype(np.float32)

    sigma_pt = FWHM_POINT_PIX / 2.355
    for _ in range(n_stars):
        x0 = rng.uniform(10, nx - 10)
        y0 = rng.uniform(10, ny - 10)
        flux = 10 ** rng.uniform(1.5, 3.5)
        data += flux / (2 * np.pi * sigma_pt ** 2) * np.exp(
            -((xx - x0) ** 2 + (yy - y0) ** 2) / (2 * sigma_pt ** 2)
        )
    for _ in range(n_galaxies):
        x0 = rng.uniform(30, nx - 30)
        y0 = rng.uniform(30, ny - 30)
        fw = rng.uniform(6, 20)
        sig = fw / 2.355
        q = rng.uniform(0.4, 0.95)
        pa = rng.uniform(0, np.pi)
        c, s = np.cos(pa), np.sin(pa)
        xr =  (xx - x0) * c + (yy - y0) * s
        yr = -(xx - x0) * s + (yy - y0) * c
        flux = 10 ** rng.uniform(2.5, 4.0)
        data += flux / (2 * np.pi * sig ** 2 * q) * np.exp(
            -0.5 * (xr ** 2 / sig ** 2 + yr ** 2 / (sig * q) ** 2)
        )

    err = np.sqrt(np.maximum(data, 0) + rms ** 2).astype(np.float32)
    dq = np.zeros(shape, dtype=np.uint32)
    for _ in range(3):
        i = rng.integers(50, nx - 50)
        dq[i-1:i+1, :] |= rp.DQ_SATURATED

    return {
        'data': data, 'err': err, 'dq': dq, 'wcs': None,
        'detector': 'WFI09', 'filter': 'F129',
        'start_time': '2027-01-01T00:00:00',
        'pixel_area': (ROMAN_PIXEL_SCALE_ARCSEC / 206265.0) ** 2,
        'source': 'synthetic',
        'sky_median': 0.27, 'sky_rms': 0.09,
    }

# %% [markdown]
# ## Background + saturation mask
# Uses the iterative source-aware Background2D from PIECE 2 of
# `roman_photometry.py`.

# %%
def build_masks_and_background(img):
    bad_mask = build_bad_pixel_mask(img['dq'], data=img['data'])
    bkg, bkg_rms, _ = fit_background_iterative(
        img['data'], bad_mask=bad_mask,
        box_size=128, filter_size=5, n_iterations=2,
        bkg_estimator='sextractor',
    )
    bkg_map = bkg.background  # photutils re-interpolates on every access
    data_sub = img['data'] - bkg_map
    rms_med = float(np.median(bkg_rms))

    sat_mask, sat_info = build_saturation_mask(
        img['dq'], img['data'], rms_med,
        sat_dilate=8, flux_ceil_sigma=100.0,
    )
    full_bad = bad_mask | sat_mask
    return {
        'data_sub': data_sub, 'bkg_rms': bkg_rms, 'rms_med': rms_med,
        'bad_mask': bad_mask, 'sat_mask': sat_mask, 'full_bad': full_bad,
        'bkg_level_med': float(np.median(bkg_map)),
        'sat_info': sat_info,
    }

# %% [markdown]
# ## Two-pass detection
# - **Pass 1** (kernel = point-source FWHM): sensitive to compact objects,
#   high threshold, small `npixels`.
# - **Pass 2** (kernel = 3× FWHM): sensitive to low-surface-brightness
#   extended sources; larger `npixels`, deblending off (we don't want
#   to shred galaxies into pieces).

# %%
def two_pass_detection(bkgd, err):
    print("[detect] pass 1: point-optimized")
    src_p, segm_p = detect_sources_segmentation(
        bkgd['data_sub'], bkgd['bkg_rms'],
        bad_mask=bkgd['full_bad'],
        detection_nsigma=DET_NSIGMA_POINT,
        npixels=NPIX_MIN_POINT,
        deblend=True, deblend_nlevels=DEBLEND_NLEVELS, deblend_contrast=0.001,
        deblend_max_area=DEBLEND_MAX_AREA,
        kernel_fwhm=FWHM_POINT_PIX,
        error=err,
    )
    print(f"  pass 1 detected {len(src_p)} sources")

    print("[detect] pass 2: extended-optimized")
    src_e, segm_e = detect_sources_segmentation(
        bkgd['data_sub'], bkgd['bkg_rms'],
        bad_mask=bkgd['full_bad'],
        detection_nsigma=DET_NSIGMA_EXTENDED,
        npixels=NPIX_MIN_EXTENDED,
        deblend=False,                       # avoid shredding galaxies
        kernel_fwhm=FWHM_EXTENDED_PIX,
        error=err,
    )
    print(f"  pass 2 detected {len(src_e)} sources")

    return src_p, segm_p, src_e, segm_e

# %% [markdown]
# ## Merge the two passes
# Cross-match pass-1 and pass-2 catalogs by centroid position. Any
# pass-2 source without a pass-1 match within `MATCH_RADIUS_PIX` is
# added as an "extended-only" detection.

# %%
def merge_passes(src_p, src_e, match_radius=MATCH_RADIUS_PIX):
    if len(src_p) == 0:
        merged = src_e.copy()
        merged['detected_in'] = np.array(['ext'] * len(src_e))
        return merged
    if len(src_e) == 0:
        merged = src_p.copy()
        merged['detected_in'] = np.array(['pt'] * len(src_p))
        return merged

    xp = np.asarray(src_p['x_centroid'])
    yp = np.asarray(src_p['y_centroid'])
    xe = np.asarray(src_e['x_centroid'])
    ye = np.asarray(src_e['y_centroid'])

    # For each ext source, find nearest pt source. KD-tree instead of an
    # O(Np*Ne) Python loop (seconds at 40k x 20k); the nearest candidate's
    # squared distance is recomputed with the original formula, so the
    # match decisions are unchanged.
    from scipy.spatial import cKDTree
    matched_ext = np.zeros(len(src_e), dtype=bool)
    ok_p = np.isfinite(xp) & np.isfinite(yp)
    ok_e = np.isfinite(xe) & np.isfinite(ye)
    if ok_p.any() and ok_e.any():
        xpf, ypf = xp[ok_p], yp[ok_p]
        _, nn = cKDTree(np.column_stack([xpf, ypf])).query(
            np.column_stack([xe[ok_e], ye[ok_e]]), k=1)
        d2 = (xpf[nn] - xe[ok_e])**2 + (ypf[nn] - ye[ok_e])**2
        matched_ext[ok_e] = d2 <= match_radius**2

    # Start with all point-pass sources
    merged = src_p.copy()
    merged['detected_in'] = np.array(['pt'] * len(merged))

    # Add unmatched extended-pass sources
    ext_only = src_e[~matched_ext]
    if len(ext_only) > 0:
        ext_only = ext_only.copy()
        ext_only['detected_in'] = np.array(['ext'] * len(ext_only))
        # Make column sets compatible: keep intersection
        common_cols = [c for c in merged.colnames if c in ext_only.colnames]
        merged = vstack([merged[common_cols], ext_only[common_cols]],
                        metadata_conflicts='silent')

    return merged

# %% [markdown]
# ## Compute morphology criteria
# We compute three columns on the merged catalog:
# 1. `ellipticity` = 1 − b/a
# 2. `compactness` = equivalent-area radius / kernel FWHM
# 3. `concentration` = flux(r=FWHM) / flux(r=3×FWHM)
#
# The first two come from the segmentation `SourceCatalog`; the third
# is measured by aperture photometry on the bkg-subtracted image.

# %%
def compute_morphology(merged, data_sub, bad_mask, fwhm_pix=FWHM_POINT_PIX):
    """
    Attach `ellipticity`, `r_equiv_pix`, `compactness`, `concentration`
    columns to a merged detection table.

    Robust to different photutils versions and to missing columns.
    """
    from photutils.aperture import CircularAperture, ApertureStats

    n = len(merged)

    def _col(name):
        """Return column as float64 ndarray, stripping Quantity units."""
        if name not in merged.colnames:
            return None
        c = merged[name]
        try:
            return np.asarray(c.value, dtype=float)
        except AttributeError:
            return np.asarray(c, dtype=float)

    a = _col('semimajor_axis')
    b = _col('semiminor_axis')
    if a is not None and b is not None and np.any(np.isfinite(a)):
        e = 1.0 - b / np.maximum(a, 1e-6)
        e = np.where(np.isfinite(e), e, 0.0)
        merged['ellipticity'] = np.clip(e, 0.0, 1.0)
    elif 'ellipticity' in merged.colnames:
        e = _col('ellipticity')
        merged['ellipticity'] = np.where(np.isfinite(e), e, 0.0)
    else:
        merged['ellipticity'] = np.zeros(n)

    # ---- Compactness (better version: FWHM-based, not area-based) ----
    # Use the geometric mean of the second moments to get a size that
    # scales with the PSF FWHM regardless of source brightness.
    if a is not None and b is not None and np.any(np.isfinite(a)):
        # sigma_mean = sqrt(a*b);  FWHM = 2*sqrt(2*ln 2)*sigma
        sigma_mean = np.sqrt(np.maximum(a * b, 1e-6))
        source_fwhm = 2.3548 * sigma_mean
        merged['source_fwhm_pix'] = source_fwhm
        merged['compactness'] = source_fwhm / fwhm_pix
    else:
        # Legacy area-based fallback (flux-dependent — noted!)
        area = _col('area')
        if area is not None:
            r_eq = np.sqrt(np.maximum(area, 1) / np.pi)
            merged['r_equiv_pix'] = r_eq
            merged['compactness'] = r_eq / fwhm_pix
        else:
            merged['compactness'] = np.ones(n)

    # ---- Concentration ----
    # Ratio of mean surface brightness in the PSF core vs an annulus at 1-2 FWHM.
    # This is far more discriminating than an EE ratio between apertures that
    # sample the same object: for a point source the core is much brighter than
    # the wings; for an extended source the ratio approaches 1.
    #
    # We use MEAN (not SUM) so the metric is unit-flux-independent, and we
    # restrict the outer aperture to an ANNULUS just outside the core so it
    # doesn't include the (noise-dominated) outer sky.
    if n == 0:
        merged['concentration'] = np.array([])
        return merged
    from photutils.aperture import CircularAnnulus
    positions = np.column_stack([merged['x_centroid'], merged['y_centroid']])
    core_r    = max(0.5 * fwhm_pix, 1.0)      # inner aperture
    ann_in    = fwhm_pix                       # annulus inner
    ann_out   = 2.0 * fwhm_pix                 # annulus outer

    # Enforce a minimum aperture size so concentration is physically meaningful
    # even when fwhm_pix is small (e.g. the 1.5 px detection kernel).
    # Roman WFI pixels are ~0.11 arcsec; a real PSF core needs at least 2 px.
    core_r = max(core_r, 2.0)
    ann_in = max(ann_in, core_r + 0.5)
    ann_out = max(ann_out, ann_in + 2.0)

    # Chunked: one ApertureStats over 30k+ sources holds every cutout at once.
    mean_core = rp.aperture_stats_chunked(
        data_sub, lambda p: CircularAperture(p, r=core_r), positions,
        ('mean',), mask=bad_mask)['mean']
    mean_ring = rp.aperture_stats_chunked(
        data_sub, lambda p: CircularAnnulus(p, r_in=ann_in, r_out=ann_out), positions,
        ('mean',), mask=bad_mask)['mean']
    # Concentration = log10(mean_core / mean_ring). For a Roman/WFI point
    # source this is ~0.5-1.0; for a smooth extended source it is ~0-0.2.
    with np.errstate(divide='ignore', invalid='ignore'):
        ratio = np.where(mean_ring > 0, mean_core / mean_ring, np.nan)
        conc = np.log10(np.where(ratio > 0, ratio, np.nan))
    merged['conc_ratio']    = ratio
    merged['concentration'] = np.where(np.isfinite(conc), conc, 0.0)

    return merged

# %% [markdown]
# ## Classify: point vs extended

# %%
def _snr_column(tbl):
    """Return a per-row SNR estimate, computing it if not present."""
    if 'snr' in tbl.colnames:
        return np.asarray(tbl['snr']).astype(float)
    # photutils 3.0 uses 'flux' + 'segment_flux_err'; earlier versions used
    # 'segment_flux' + 'segment_fluxerr'. Handle both.
    for fcol, ecol in (('segment_flux', 'segment_fluxerr'),
                       ('flux', 'segment_flux_err'),
                       ('kron_flux', 'kron_flux_err')):
        if fcol in tbl.colnames and ecol in tbl.colnames:
            f  = np.asarray(tbl[fcol]).astype(float)
            fe = np.asarray(tbl[ecol]).astype(float)
            with np.errstate(invalid='ignore', divide='ignore'):
                return np.where(fe > 0, f / fe, 0.0)
    for fcol in ('segment_flux', 'flux'):
        if fcol in tbl.colnames and 'area' in tbl.colnames:
            f = np.asarray(tbl[fcol]).astype(float)
            a = np.asarray(tbl['area']).astype(float)
            return f / np.sqrt(np.maximum(a * 0.09 ** 2 + np.maximum(f, 0), 1e-6))
    return np.full(len(tbl), 10.0)  # unknown -> assume above cut


def classify(merged):
    """
    Point-vs-extended classification with data-driven PSF-locus calibration.

    Method
    ------
    1. Estimate a per-source SNR.
    2. From bright pass-1 sources (SNR > MIN_SNR_FOR_LOCUS), compute the
       median `compactness` (= source_fwhm / kernel_fwhm) and the median
       `concentration`. These define the empirical stellar locus.
    3. Classify a source as 'point' iff:
         - ellipticity <= MAX_ELLIP_POINT
         - compactness <= (1 + COMPACT_TOL) * locus_compactness
         - concentration >= (1 - CONCENTR_TOL) * locus_concentration
    4. Sources with SNR < MIN_SNR_FOR_CLASS are labeled 'point' (their
       shape measurements are unreliable, and unresolved by SNR).

    This replaces the previous fixed-threshold logic, which was miscalibrated
    for the actual Roman/WFI PSF sampling.
    """
    e = np.asarray(merged['ellipticity']).astype(float)
    c = np.asarray(merged['compactness']).astype(float)
    n = np.asarray(merged['concentration']).astype(float)
    snr = _snr_column(merged)

    # Sources that were detected in the point-optimized pass are the
    # candidates for the locus; fall back to all finite morphology if
    # no 'detected_in' column is present (older tables).
    if 'detected_in' in merged.colnames:
        from_p1 = np.asarray(merged['detected_in']) == 'pt'
    else:
        from_p1 = np.ones(len(merged), dtype=bool)

    finite = np.isfinite(e) & np.isfinite(c) & np.isfinite(n)
    locus_mask = from_p1 & finite & (snr >= MIN_SNR_FOR_LOCUS)
    if locus_mask.sum() < 20:
        # Not enough bright pass-1 sources to calibrate locus; loosen SNR cut.
        locus_mask = from_p1 & finite
    if locus_mask.sum() >= 20:
        locus_c = float(np.median(c[locus_mask]))
        locus_n = float(np.median(n[locus_mask]))
        locus_e = float(np.median(e[locus_mask]))
        # Also use MAD as a per-image spread estimate for the compactness/
        # concentration cuts, so we don't over-tighten when the PSF is broad.
        mad_c = float(1.4826 * np.median(np.abs(c[locus_mask] - locus_c)))
        mad_n = float(1.4826 * np.median(np.abs(n[locus_mask] - locus_n)))
    else:
        # Absolute fallback (last resort)
        locus_c = MAX_COMPACT_POINT / (1 + COMPACT_TOL)
        locus_n = MIN_CONCENTR_POINT / (1 - CONCENTR_TOL)
        locus_e = 0.0
        mad_c = mad_n = 0.0

    # Cuts are fractional-tolerance around the locus median.
    # We deliberately IGNORE MAD because in a crowded Roman field pass-1
    # is contaminated by blends and marginally-resolved galaxies, which
    # inflate MAD and would make the cuts uselessly permissive.
    c_max = (1.0 + COMPACT_TOL) * locus_c
    n_min = (1.0 - CONCENTR_TOL) * locus_n
    # Ellipticity: absolute cap (locus_e is inflated by the same contamination).
    e_max = MAX_ELLIP_POINT

    passes_shape = (
        (e <= e_max) &
        (c <= c_max) &
        (n >= n_min)
    )
    low_snr = snr < MIN_SNR_FOR_CLASS

    # Low-SNR sources are point-like by default (shape unreliable).
    is_point = (finite & passes_shape) | (low_snr & finite)
    # Sources with non-finite morphology stay as-detected (default to point).
    is_point = np.where(finite, is_point, True)

    merged['class']    = np.where(is_point, 'point', 'extended')
    merged['is_point'] = is_point
    merged['snr_est']  = snr

    # Attach the locus values to meta so downstream can audit
    merged.meta['locus_compactness']   = locus_c
    merged.meta['locus_concentration'] = locus_n
    merged.meta['locus_ellipticity']   = locus_e
    merged.meta['compact_cut_max']     = c_max
    merged.meta['concentr_cut_min']    = n_min
    merged.meta['ellip_cut_max']       = e_max
    merged.meta['n_locus_sources']     = int(locus_mask.sum())

    print(f"[classify] stellar locus (N={int(locus_mask.sum())} pass-1 SNR>"
          f"{MIN_SNR_FOR_LOCUS:.0f}): "
          f"ellip={locus_e:.3f} compact={locus_c:.3f} conc={locus_n:.3f}")
    print(f"[classify] cuts:  ellip<={e_max:.3f}  "
          f"compact<={c_max:.3f}  conc>={n_min:.3f}")

    return merged


# %% [markdown]
# ## Photometer point sources
# Uses `aperture_photometry_robust` from `roman_photometry.py`, with
# source-aware annulus masking (neighbors excluded) and
# position-dependent EE correction from STPSF (or 1.0 if unavailable).

# %%
def photometer_points(points_tbl, data_sub, err, bkgd, segm,
                       detector, filter_name, zp_ab):
    if len(points_tbl) == 0:
        return points_tbl

    positions = np.column_stack([points_tbl['x_centroid'],
                                  points_tbl['y_centroid']])
    # source_id from segmentation label if available
    if 'label' in points_tbl.colnames:
        source_ids = np.asarray(points_tbl['label']).astype(int)
    else:
        source_ids = np.zeros(len(points_tbl), dtype=int)

    r_ap  = AP_RADIUS_FWHM   * FWHM_POINT_PIX
    r_in  = ANN_INNER_FWHM   * FWHM_POINT_PIX
    r_out = ANN_OUTER_FWHM   * FWHM_POINT_PIX

    global_src = build_global_source_mask(segm, dilate=3)

    phot = aperture_photometry_robust(
        data_sub, err, positions, source_ids,
        r_aperture=r_ap, r_annulus_in=r_in, r_annulus_out=r_out,
        bad_mask=bkgd['full_bad'],
        global_source_mask=global_src,
        segm=segm,
    )

    # Position-dependent aperture correction
    ap_corr_func = make_aperture_correction(
        filter_name, detector, r_ap,
        grid_size=3, image_shape=data_sub.shape,
    )
    ap_corr = ap_corr_func(phot['x'], phot['y'])
    phot['ap_corr'] = ap_corr
    phot['flux_corrected'] = phot['flux_bkgsub'] * ap_corr
    phot['flux_corrected_err'] = phot['flux_err'] * ap_corr

    with np.errstate(invalid='ignore', divide='ignore'):
        safe = np.where(phot['flux_corrected'] > 0, phot['flux_corrected'], np.nan)
        phot['mag_ab']  = -2.5 * np.log10(safe) + zp_ab
        phot['mag_err'] = 1.0857 * phot['flux_corrected_err'] / safe

    # Copy over morphology so downstream users see all columns in one row
    for col in ('ellipticity', 'compactness', 'concentration', 'class', 'detected_in'):
        if col in points_tbl.colnames:
            phot[col] = points_tbl[col]

    phot['detector'] = detector
    phot['filter']   = filter_name
    return phot

# %% [markdown]
# ## Photometer extended sources
# For extended objects, aperture photometry with a fixed radius is
# a poor choice. Instead we report **Kron flux** from the
# segmentation `SourceCatalog`, plus segment sum and half-light radius.

# %%
def photometer_extended(ext_tbl, data_sub, err, segm, bad_mask,
                         detector, filter_name, zp_ab, segm_p=None):
    """Kron photometry of the extended rows.

    `ext_tbl` mixes rows from both detection passes, and each row's 'label'
    belongs to its own pass's segmentation: 'pt' rows index `segm_p`, 'ext'
    rows index `segm` (the pass-2 map). Pass `segm_p` so every row is
    measured on the map its label came from; without it all labels are
    looked up in `segm`, which silently photometers a different object for
    every pass-1 row whose label number happens to exist in pass 2.
    """
    if len(ext_tbl) == 0:
        return ext_tbl
    if segm_p is not None and 'detected_in' in ext_tbl.colnames:
        from_p = np.asarray(ext_tbl['detected_in']) == 'pt'
        parts = [photometer_extended(ext_tbl[sel], data_sub, err, sg, bad_mask,
                                     detector, filter_name, zp_ab)
                 for sel, sg in ((from_p, segm_p), (~from_p, segm)) if sel.any()]
        parts = [p for p in parts if len(p) > 0]
        if not parts:
            return Table()
        return vstack(parts, metadata_conflicts='silent')

    from photutils.segmentation import SourceCatalog

    # Rebuild a SourceCatalog on the full segmentation but keep only
    # the labels that appear in ext_tbl.
    labels = None
    if 'label' in ext_tbl.colnames:
        labels = np.asarray(ext_tbl['label']).astype(int)

    cat = _make_source_catalog(
        data_sub, segm, error=err, mask=bad_mask,
    )
    # Subset before to_table so Kron photometry runs only on the extended
    # labels, not every segment in the map. Same rows and columns as
    # filtering the full table afterwards.
    _select = getattr(cat, 'select_labels', None) or getattr(cat, 'get_labels', None)
    if labels is not None and _select is not None:
        present = np.intersect1d(labels, np.asarray(cat.labels))
        cat = _select(present) if len(present) else None
    tbl = cat.to_table() if cat is not None else Table()
    if len(tbl) == 0:
        return tbl
    if 'xcentroid' in tbl.colnames:
        tbl.rename_column('xcentroid', 'x_centroid')
    if 'ycentroid' in tbl.colnames:
        tbl.rename_column('ycentroid', 'y_centroid')

    if labels is not None and 'label' in tbl.colnames:
        keep = np.isin(np.asarray(tbl['label']), labels)
        tbl = tbl[keep]

    # Kron flux -> AB mag
    flux_col = 'kron_flux' if 'kron_flux' in tbl.colnames else 'segment_flux'
    err_col  = f'{flux_col}_err' if f'{flux_col}_err' in tbl.colnames else None

    flux = np.asarray(tbl[flux_col]).astype(float)
    with np.errstate(invalid='ignore', divide='ignore'):
        safe = np.where(flux > 0, flux, np.nan)
        tbl['flux_kron']    = flux
        tbl['mag_ab']       = -2.5 * np.log10(safe) + zp_ab
        if err_col is not None:
            ferr = np.asarray(tbl[err_col]).astype(float)
            tbl['flux_kron_err'] = ferr
            tbl['mag_err'] = 1.0857 * ferr / safe
        else:
            tbl['mag_err'] = np.full(len(tbl), np.nan)

    # Carry over morphology & classification
    for col in ('ellipticity', 'compactness', 'concentration', 'class', 'detected_in'):
        if col in ext_tbl.colnames and col not in tbl.colnames:
            # Match by label if possible, else by order
            if 'label' in tbl.colnames and 'label' in ext_tbl.colnames:
                lut = dict(zip(np.asarray(ext_tbl['label']),
                               np.asarray(ext_tbl[col])))
                tbl[col] = np.array([lut.get(int(l), None) for l in tbl['label']])
            elif len(tbl) == len(ext_tbl):
                tbl[col] = ext_tbl[col]

    tbl['detector'] = detector
    tbl['filter']   = filter_name
    return tbl

# %% [markdown]
# ## Plot helpers

# %%
def plot_detection_overview(data_sub, merged, points_phot, ext_phot,
                             out_path):
    fig, ax = plt.subplots(1, 1, figsize=(10, 10))
    norm = ImageNormalize(data_sub,
                          interval=ZScaleInterval(), stretch=AsinhStretch())
    im = ax.imshow(data_sub, origin='lower', cmap='gray', norm=norm)
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03, label='DN/s (asinh)')

    if len(points_phot) > 0:
        ax.scatter(points_phot['x'], points_phot['y'],
                   s=40, facecolors='none', edgecolors='cyan',
                   lw=0.8, label=f"point ({len(points_phot)})")
    if len(ext_phot) > 0:
        xs = np.asarray(ext_phot['x_centroid'])
        ys = np.asarray(ext_phot['y_centroid'])
        if 'semimajor_axis' in ext_phot.colnames:
            a = np.asarray(ext_phot['semimajor_axis']).astype(float)
            b = (np.asarray(ext_phot['semiminor_axis']).astype(float)
                 if 'semiminor_axis' in ext_phot.colnames else a)
            pa = (np.asarray(ext_phot['orientation']).astype(float)
                  if 'orientation' in ext_phot.colnames else np.zeros_like(a))
            for xi, yi, ai, bi, pai in zip(xs, ys, a, b, pa):
                e = Ellipse((xi, yi), width=6*ai, height=6*bi,
                            angle=np.degrees(pai),
                            edgecolor='orange', facecolor='none', lw=0.8)
                ax.add_patch(e)
        else:
            ax.scatter(xs, ys, s=80, facecolors='none',
                       edgecolors='orange', lw=0.8, marker='s')
        ax.plot([], [], color='orange', label=f"extended ({len(ext_phot)})")

    ax.legend(loc='upper right')
    ax.set_title("Roman WFI detections — point (cyan) vs extended (orange)")
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)

def plot_point_vs_extended(merged, out_path):
    fig, axes = plt.subplots(1, 3, figsize=(15, 5))

    e = np.asarray(merged['ellipticity'])
    c = np.asarray(merged['compactness'])
    n = np.asarray(merged['concentration'])
    is_pt = np.asarray(merged['is_point'])

    ax = axes[0]
    ax.scatter(c[is_pt], e[is_pt], s=8, c='C0', label='point')
    ax.scatter(c[~is_pt], e[~is_pt], s=8, c='C1', label='extended')
    ax.axvline(MAX_COMPACT_POINT, color='k', ls='--', lw=0.7)
    ax.axhline(MAX_ELLIP_POINT,   color='k', ls='--', lw=0.7)
    ax.set_xlabel('compactness (source_FWHM / kernel_FWHM)')
    ax.set_ylabel('ellipticity')
    ax.set_xlim(0, 4); ax.set_ylim(0, 1)
    ax.legend()

    ax = axes[1]
    ax.scatter(n[is_pt], e[is_pt], s=8, c='C0')
    ax.scatter(n[~is_pt], e[~is_pt], s=8, c='C1')
    ax.axvline(MIN_CONCENTR_POINT, color='k', ls='--', lw=0.7)
    ax.axhline(MAX_ELLIP_POINT,    color='k', ls='--', lw=0.7)
    ax.set_xlabel('concentration F(FWHM)/F(3×FWHM)')
    ax.set_ylabel('ellipticity')
    ax.set_xlim(0, 1); ax.set_ylim(0, 1)

    ax = axes[2]
    if 'flux' in merged.colnames:
        flux = np.asarray(merged['flux']).astype(float)
    elif 'segment_flux' in merged.colnames:
        flux = np.asarray(merged['segment_flux']).astype(float)
    else:
        flux = np.ones(len(merged))
    ax.scatter(flux[is_pt], c[is_pt], s=8, c='C0')
    ax.scatter(flux[~is_pt], c[~is_pt], s=8, c='C1')
    ax.axhline(MAX_COMPACT_POINT, color='k', ls='--', lw=0.7)
    ax.set_xscale('log')
    ax.set_xlabel('segment flux (DN/s)')
    ax.set_ylabel('compactness (source_FWHM / kernel_FWHM)')

    fig.suptitle('Point vs extended classification diagnostics')
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)

def build_residual_map(data_sub, segm_p, segm_e, points_phot, ext_phot,
                        r_aperture_pix=None, kron_scale=2.5):
    """
    Build a source-subtracted residual map.

    For every point source, subtract a scaled-mean-flux disk at the source
    position (approximate; a proper subtraction would require the PSF).
    For every extended source, zero out the segmentation footprint.
    Residuals reveal PSF mis-modeling, blends, and missed sources.
    """
    from photutils.aperture import CircularAperture, ApertureStats
    residual = data_sub.copy()

    # ---- extended: zero out the segmentation footprints ----
    for segm in (segm_e, segm_p):
        if segm is None or 'label' not in ext_phot.colnames:
            continue
        seg_labels = set(int(l) for l in ext_phot['label'])
        seg_data = segm.data
        # Vectorized: any pixel whose label is in ext_phot -> 0
        # (isin over an int array)
        mask = np.isin(seg_data, list(seg_labels))
        residual[mask] = 0.0

    # ---- points: subtract a flat disk of mean flux over the aperture ----
    if len(points_phot) > 0 and r_aperture_pix is not None:
        xs = np.asarray(points_phot['x']).astype(float)
        ys = np.asarray(points_phot['y']).astype(float)
        # Use flux_bkgsub / area as an average per-pixel amplitude (crude but
        # highlights over/under-subtraction as a ring/hole in the residual).
        r = float(r_aperture_pix)
        pos = np.column_stack([xs, ys])
        ap = CircularAperture(pos, r=r)
        area = ap.area
        flux = np.asarray(points_phot['flux_bkgsub']).astype(float) \
                    if 'flux_bkgsub' in points_phot.colnames else \
                    np.zeros(len(points_phot))
        amp = flux / max(area, 1.0)
        # Loop: for each source, subtract amp over a disk mask
        ny, nx = residual.shape
        r_int = int(np.ceil(r)) + 1
        for xi, yi, ai in zip(xs, ys, amp):
            if not np.isfinite(xi) or not np.isfinite(yi):
                continue
            x0 = int(round(xi)); y0 = int(round(yi))
            i0 = max(y0 - r_int, 0); i1 = min(y0 + r_int + 1, ny)
            j0 = max(x0 - r_int, 0); j1 = min(x0 + r_int + 1, nx)
            if i0 >= i1 or j0 >= j1:
                continue
            yy, xx = np.mgrid[i0:i1, j0:j1]
            m = (xx - xi) ** 2 + (yy - yi) ** 2 <= r * r
            residual[i0:i1, j0:j1][m] -= ai
    return residual


def show_interactive(data_sub, residual, merged, points_phot, ext_phot,
                      title_prefix=""):
    """
    Open an interactive 3-panel figure:

      [ data_sub ] [ data_sub + overlays ] [ residual ]

    with shared x/y so pan/zoom is linked.  Point sources are cyan dots,
    extended sources are orange ellipses sized by 6*semimajor/semiminor.
    """
    fig, axes = plt.subplots(
        1, 3, figsize=(20, 7), sharex=True, sharey=True,
    )
    norm = ImageNormalize(
        data_sub, interval=ZScaleInterval(), stretch=AsinhStretch(),
    )
    # Residual has narrower dynamic range around zero
    from astropy.visualization import PercentileInterval
    rnorm = ImageNormalize(
        residual,
        interval=PercentileInterval(99.0),
        stretch=LinearStretch(),
    )

    im0 = axes[0].imshow(data_sub, origin='lower', cmap='gray', norm=norm)
    axes[0].set_title(f"{title_prefix}image (background-subtracted)")
    fig.colorbar(im0, ax=axes[0], fraction=0.046, pad=0.03,
                  label='DN/s (asinh)')

    im1 = axes[1].imshow(data_sub, origin='lower', cmap='gray', norm=norm)
    axes[1].set_title(f"detections: point={len(points_phot)}  "
                       f"extended={len(ext_phot)}")
    fig.colorbar(im1, ax=axes[1], fraction=0.046, pad=0.03,
                  label='DN/s (asinh)')

    if len(points_phot) > 0:
        axes[1].scatter(points_phot['x'], points_phot['y'],
                        s=25, facecolors='none', edgecolors='cyan',
                        lw=0.6, label=f'point ({len(points_phot)})')

    if len(ext_phot) > 0:
        xs = np.asarray(ext_phot['x_centroid']).astype(float)
        ys = np.asarray(ext_phot['y_centroid']).astype(float)
        if 'semimajor_axis' in ext_phot.colnames:
            a = np.asarray(ext_phot['semimajor_axis']).astype(float)
        else:
            a = np.full(len(ext_phot), 3.0)
        if 'semiminor_axis' in ext_phot.colnames:
            b = np.asarray(ext_phot['semiminor_axis']).astype(float)
        else:
            b = a
        if 'orientation' in ext_phot.colnames:
            pa = np.asarray(ext_phot['orientation']).astype(float)
        else:
            pa = np.zeros_like(a)
        # Guard against non-finite shape params
        a = np.where(np.isfinite(a) & (a > 0), a, 3.0)
        b = np.where(np.isfinite(b) & (b > 0), b, a)
        pa = np.where(np.isfinite(pa), pa, 0.0)
        for xi, yi, ai, bi, pai in zip(xs, ys, a, b, pa):
            ell = Ellipse(
                (xi, yi), width=6 * ai, height=6 * bi,
                angle=np.degrees(pai),
                edgecolor='orange', facecolor='none', lw=0.6,
            )
            axes[1].add_patch(ell)
        axes[1].plot([], [], color='orange',
                     label=f'extended ({len(ext_phot)})')

    axes[1].legend(loc='upper right', fontsize=8)

    im2 = axes[2].imshow(residual, origin='lower', cmap='RdBu_r', norm=rnorm)
    axes[2].set_title("residual (point disks + extended segments removed)")
    fig.colorbar(im2, ax=axes[2], fraction=0.046, pad=0.03,
                  label='residual DN/s')

    fig.suptitle(title_prefix.rstrip() or "Roman WFI detections + residual",
                  fontsize=12)
    fig.tight_layout()
    return fig


def plot_curve_of_growth(cog_tbl, out_path):
    if cog_tbl is None or len(cog_tbl) == 0:
        return
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.errorbar(cog_tbl['radius_pix'],
                cog_tbl['median_flux_norm'],
                yerr=cog_tbl['mad_flux_norm'],
                fmt='o-', capsize=2)
    ax.axhline(1.0, color='k', lw=0.5, ls='--')
    ax.axvline(AP_RADIUS_FWHM * FWHM_POINT_PIX, color='C2', lw=0.7, ls=':')
    ax.set_xlabel('aperture radius (pix)')
    ax.set_ylabel('fraction of flux at r_ref')
    ax.set_title(f"Empirical curve of growth (N={cog_tbl['n_stars_used'][0]} stars)")
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)

# %% [markdown]
# ## Main

# %%
def main(filepath=None, img=None):
    """
    Run the point+extended catalog demo.

    Parameters
    ----------
    filepath : str, optional
        Path to Roman L2 (.asdf or .npz). Ignored if `img` is supplied.
    img : dict, optional
        Pre-loaded image dict (from load_roman_l2 or user code). Use this
        to inject overrides for detector/filter/start_time.
    """
    OUTPUT_DIR.mkdir(exist_ok=True)
    if img is None:
        img = load_roman_l2(filepath)
    print(f"[main] {img['source']}  {img['detector']}/{img['filter']}  "
          f"shape={img['data'].shape}")

    # 2. Zeropoint (needs CRDS; falls back to NaN gracefully)
    _, _, zp_ab, zp_info = apply_pam_and_get_zeropoint(
        img['data'], img['err'],
        img['detector'], img['filter'], img['start_time'],
        pixel_area=img['pixel_area'],
        apply_pam=False,      # PAM applied only if you know the L2 is not PAM-corrected already
    )
    if not np.isfinite(zp_ab):
        zp_ab = 27.5          # fallback so magnitudes are still computable
        print("[zp] CRDS zeropoint unavailable — using placeholder 27.5")

    # 3. Background + saturation
    bkgd = build_masks_and_background(img)
    print(f"[bkg] level={bkgd['bkg_level_med']:.4f}  rms={bkgd['rms_med']:.4f}  "
          f"sat_pct={bkgd['sat_info']['combined_pct']:.2f}%")

    # 4. Two-pass detection
    src_p, segm_p, src_e, segm_e = two_pass_detection(bkgd, img['err'])

    # 5. Merge
    merged = merge_passes(src_p, src_e)
    print(f"[merge] {len(merged)} unique sources (pt-only={sum(merged['detected_in']=='pt')} "
          f"ext-only={sum(merged['detected_in']=='ext')})")

    # 6. Morphology + classification
    merged = compute_morphology(merged, bkgd['data_sub'], bkgd['full_bad'])
    merged = classify(merged)
    n_pt   = int(np.sum(merged['is_point']))
    n_ext  = int(len(merged) - n_pt)
    print(f"[class] point={n_pt}  extended={n_ext}")

    # 7. Split
    pts_tbl = merged[merged['is_point']]
    ext_tbl = merged[~merged['is_point']]

    # 8. Photometry
    #    Use segm_p for point-source annulus masking (it's the deblended map).
    pts_phot = photometer_points(
        pts_tbl, bkgd['data_sub'], img['err'], bkgd,
        segm_p, img['detector'], img['filter'], zp_ab,
    )
    ext_phot = photometer_extended(
        ext_tbl, bkgd['data_sub'], img['err'],
        segm_e if segm_e is not None else segm_p,
        bkgd['full_bad'], img['detector'], img['filter'], zp_ab,
        segm_p=segm_p,
    )

    # 9. Curve of growth diagnostic (only worthwhile on point sources)
    cog_tbl = None
    if len(pts_phot) > 20:
        try:
            positions = np.column_stack([pts_phot['x'], pts_phot['y']])
            # Filter to bright, isolated ones
            if 'snr' in pts_phot.colnames:
                bright = np.asarray(pts_phot['snr']) > 20
                positions = positions[bright]
            cog_tbl = curve_of_growth(
                bkgd['data_sub'], img['err'], positions,
                bad_mask=bkgd['full_bad'],
                global_source_mask=build_global_source_mask(segm_p, dilate=3),
                radii=np.arange(1.0, 12.5, 0.5),
                annulus_in=25.0, annulus_out=35.0,
                n_bright=min(50, len(positions)),
            )
        except Exception as e:
            print(f"[cog] failed: {e}")

    # 10. Save
    pts_phot.write(OUTPUT_DIR / "point_sources.ecsv", overwrite=True)
    ext_phot.write(OUTPUT_DIR / "extended_sources.ecsv", overwrite=True)

    # Combined (columns intersection so vstack works)
    common = [c for c in pts_phot.colnames if c in ext_phot.colnames]
    if len(common) > 0:
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", category=Warning,
                                    message="Cannot merge meta key 'date'.*")
            combined = vstack(
                [pts_phot[common], ext_phot[common]],
                metadata_conflicts='silent',
            )
        # Normalize the date and add provenance
        combined.meta['date']    = pts_phot.meta.get('date', '')
        combined.meta['created'] = 'roman_pointext_demo'
        combined.meta['n_point']    = int(len(pts_phot))
        combined.meta['n_extended'] = int(len(ext_phot))
        combined.write(OUTPUT_DIR / "combined_catalog.ecsv", overwrite=True)

    diag = {
        'source_file': img['source'],
        'detector':    img['detector'],
        'filter':      img['filter'],
        'image_shape': list(img['data'].shape),
        'background':  {'level_med': bkgd['bkg_level_med'],
                        'rms_med':   bkgd['rms_med']},
        'saturation':  bkgd['sat_info'],
        'zeropoint':   zp_info,
        'zp_ab_used':  float(zp_ab),
        'n_detected_point_pass':    int(len(src_p)),
        'n_detected_extended_pass': int(len(src_e)),
        'n_merged':                 int(len(merged)),
        'n_point':                  int(n_pt),
        'n_extended':               int(n_ext),
        'thresholds': {
            'MAX_ELLIP_POINT':    MAX_ELLIP_POINT,
            'MAX_COMPACT_POINT':  MAX_COMPACT_POINT,
            'MIN_CONCENTR_POINT': MIN_CONCENTR_POINT,
            'DET_NSIGMA_POINT':   DET_NSIGMA_POINT,
            'DET_NSIGMA_EXTENDED': DET_NSIGMA_EXTENDED,
        },
    }
    with open(OUTPUT_DIR / "diagnostics.json", 'w') as f:
        json.dump(diag, f, indent=2, default=float)

    # 11. Plots
    plot_detection_overview(bkgd['data_sub'], merged, pts_phot, ext_phot,
                             OUTPUT_DIR / "detection_overview.png")
    plot_point_vs_extended(merged, OUTPUT_DIR / "point_vs_extended.png")
    plot_curve_of_growth(cog_tbl, OUTPUT_DIR / "curve_of_growth.png")

    # 12. Optional: interactive 3-panel view (image / detections / residual).
    if _INTERACTIVE:
        r_ap = AP_RADIUS_FWHM * FWHM_POINT_PIX
        residual = build_residual_map(
            bkgd['data_sub'], segm_p, segm_e,
            pts_phot, ext_phot, r_aperture_pix=r_ap,
        )
        # Persist the residual as FITS for external inspection.
        try:
            fits.PrimaryHDU(residual.astype(np.float32)).writeto(
                OUTPUT_DIR / "residual.fits", overwrite=True,
            )
        except Exception as e:
            print(f"[interactive] residual FITS save failed: {e}")

        fig_interactive = show_interactive(
            bkgd['data_sub'], residual, merged, pts_phot, ext_phot,
            title_prefix=f"{img['detector']}/{img['filter']}  ",
        )
        import matplotlib
        print(f"[interactive] backend={matplotlib.get_backend()}  "
              f"figure #{fig_interactive.number}. "
              f"Close the window to exit.")
        plt.show(block=True)

    print(f"\n[done] outputs written to {OUTPUT_DIR.resolve()}")
    print(f"  point_sources.ecsv     ({len(pts_phot)} rows)")
    print(f"  extended_sources.ecsv  ({len(ext_phot)} rows)")
    print(f"  combined_catalog.ecsv")
    print(f"  diagnostics.json")
    print(f"  detection_overview.png, point_vs_extended.png, curve_of_growth.png")
    if _INTERACTIVE:
        print(f"  residual.fits")

    return pts_phot, ext_phot, diag


# %% [markdown]
# ## Entry point
# Run either as a script or import `main()` in a notebook.

# %%
if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Roman WFI L2 point + extended source catalog demo")
    parser.add_argument("input", nargs="?", default=None,
                        help="Path to Roman L2 file: .asdf or .npz cache. "
                             "If omitted, a synthetic image is generated.")
    parser.add_argument("--detector", default=None,
                        help="Override detector (e.g. WFI09). "
                             "Only used if input does not contain it.")
    parser.add_argument("--filter", default=None,
                        help="Override filter (e.g. F129).")
    parser.add_argument("--start-time", default=None,
                        help="Override exposure start_time (ISO string).")
    parser.add_argument("--interactive", "-i", action="store_true",
                        help="Open an interactive matplotlib window "
                              "(image / detections / residual).")
    args = parser.parse_args()
    if args.interactive:
        globals()["_INTERACTIVE"] = True
        # Force a GUI-capable matplotlib backend. Without this, if the user
        # (or environment) has MPLBACKEND=Agg set, plt.show() is a no-op.
        import matplotlib
        current = matplotlib.get_backend()
        gui_backends = ("MacOSX", "QtAgg", "Qt5Agg", "TkAgg")
        if current not in gui_backends:
            for b in gui_backends:
                try:
                    matplotlib.use(b, force=True)
                    print(f"[interactive] switched matplotlib backend "
                          f"{current!r} -> {b!r}")
                    break
                except Exception:
                    continue
        else:
            print(f"[interactive] matplotlib backend: {current}")

    img = load_roman_l2(args.input)
    if args.detector:    img['detector']   = args.detector
    if args.filter:      img['filter']     = args.filter
    if args.start_time:  img['start_time'] = args.start_time

    main(img=img)
