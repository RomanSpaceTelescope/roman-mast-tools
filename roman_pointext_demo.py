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
USE_WINDOWED_COMPACTNESS = True  # Prefer windowed FWHM for compactness when available.
                                 # Segment moments grow with flux (Fix C); windowed does not.
# Legacy absolute thresholds (kept for diagnose script; not used by classify()):
MAX_COMPACT_POINT   = 2.5     # source_fwhm/kernel_fwhm; retuned from ~1.3
MIN_CONCENTR_POINT  = 0.25    # log10(SB_core/SB_ring); retuned from 0.40

# Matching between passes (pixels)
MATCH_RADIUS_PIX    = 2.0

# Masking. roman-phot passes its own values; these defaults are the
# pre-2026-09 behaviour, which the notebooks use as their baseline.
SAT_DILATE_PIX      = 8       # px grown around DQ SATURATED pixels
FLUX_CEIL_SIGMA     = 100.0   # mask every pixel above this x sky rms (unless hot_pixels)

# Bright stars, hot pixels and the PSF width: Fixes A-D, prototyped and
# tuned in notebooks/bright_stars_extended_sources.ipynb (see its §7).
# Fix A: mask single hot pixels by sharpness instead of the flux ceiling,
# which also masked the cores of bright unsaturated stars.
HOTPIX_NSIGMA       = 5.0     # local maxima above this x rms are tested
HOTPIX_MAX_RATIO    = 0.08    # masked if mean(4 neighbours) < this x peak (stars: >~0.1)
# Fix B: bright-star zones. Relabel the ring/spike fragments around each
# bright star as artifacts and the star itself as a point source.
BS_PEAK_NSIGMA      = 100.0   # a star needs unsaturated pixels above this x rms near its core
BS_HALO_NSIGMA      = 3.0     # halo radius = where the azimuthal profile drops below this x rms
BS_HALO_PCTL        = 90      # annulus percentile for that profile (90 follows the spikes)
BS_R_MIN, BS_R_MAX  = 10, 300
BS_SPIKE_FACTOR     = 3.0     # spike zone = this x halo radius
BS_SPIKE_ANGLE_TOL  = 20.0    # deg: major axis within this of the direction to the star -> spike
BS_STREAK_MIN_ELLIP = 0.6     # in the spike zone, this elongated + diffuse -> spike
BS_CORE_MATCH_PIX   = 3.0     # min radius for matching a detection to a star's core
BS_RESCUE_RADIUS    = 40      # px: for seeds the 2-px ring test rejects, walk out this far to find a bright unsaturated pixel
BS_MOSAIC_FWHM_FACTOR = 1.2  # --mosaic-dir: seed core FWHM <= this x the most compact seeds' (stars)
BS_RESCUE_MIN_SAT   = 6       # only rescue seeds with at least this many saturated pixels
# Crowded fields (LMC, program 1028 F146): the annulus 90th percentile never
# falls to 3 sigma because neighbouring stars fill it, so every halo ran to
# BS_R_MAX and the zones covered the SCA twice over (spike zones 20x),
# relabelling nearly every source. The halo threshold is raised by the
# field's crowding level: the image 90th percentile in excess of the pure-
# noise value (1.28 sigma). Below BS_CROWD_MIN_EXCESS x rms it is ignored,
# so sparse fields keep exactly the old threshold.
BS_CROWD_MIN_EXCESS = 0.5
# An unsaturated seed only counts as a bright star if its halo reaches past
# BS_R_MIN: Fix B is for stars whose halo/spikes shred into fragments. In deep
# or crowded exposures 100 x rms is an ordinary star (27 901 of them on an LMC
# SCA once halos were crowding-aware); those are photometered as points.
BS_REQUIRE_HALO     = True
# Fix C: size in a fixed Gaussian window, which does not grow with flux.
# Reported as the fwhm_win_pix column only; Fix D does the classifying.
WIN_SIGMA_PIX       = 1.0
# Fix D: measure the PSF width on clean stars, re-detect with it until it
# converges, then classify each source by its own fitted width vs the PSF.
PSF_SNR_MIN         = 15      # PSF stars: pass-1 point, outside bright-star zones, SNR >= this,
PSF_ISOLATION_PIX   = 8.0     #   no other detection within this
PSF_FIT_HALF        = 3       # fit box = (2*half+1)^2 pixels
PSF_MAX_ITER        = 5
PSF_CONVERGE_PIX    = 0.02    # stop when the measured FWHM changes by less than this
PSF_EXT_NSIGMA      = 2.0     # extended / too sharp if |FWHM_src - FWHM_psf| > this x (fit err (+) star scatter)
PSF_MAX_FIT_ERR     = 1.0     # px; a less certain width is 'unmeasured' (-> point)
PSF_MIN_STARS       = 5       # fewer usable PSF stars -> keep the locus classifier
PSF_MAX_STARS       = 500     # measure on at most this many (highest SNR): crowded fields
# Fix E (2026-09-28, notebooks/star_galaxy_separation.ipynb): find the stars
# from the data before trusting any class. In high-latitude fields (program
# 1020) Fix D's PSF sample was mostly compact galaxies, because the real stars
# were all 'bright_star' rows and so excluded; the PSF came out ~2x too wide
# and galaxies passed as points. Concentration is bimodal there: stars form
# the tight, most-concentrated peak (Gaia-confirmed), galaxies spread below.
# E1: the stellar locus = the highest-concentration KDE peak of SNR >=
#     LOCUS_SNR_MIN sources; its members (bright-star rows included) measure
#     the PSF width.
# E2: a source is extended if it is significantly less concentrated than the
#     locus OR significantly wider than the PSF (ext_score = the larger).
# E3: an unsaturated bright-star seed that E2 calls extended is a galaxy core:
#     it is not a bright star, and its zone is not relabelled.
LOCUS_SNR_MIN       = 20.0
LOCUS_KDE_BW        = 0.04    # dex; KDE bandwidth for the concentration distribution
LOCUS_PEAK_FRAC     = 0.1     # a peak counts if it reaches this fraction of the tallest
LOCUS_MIN_PROM      = 0.3     # ... and its prominence is at least this fraction of its height
                              # (1062 stars: 0.36-0.63 at 0.19-0.34 of the galaxy peak;
                              # wiggles inside the galaxy peak: <= 0.18)
LOCUS_MEMBER_NSIG   = 2.0     # locus members: |conc - peak| <= this x locus sigma
LOCUS_MIN_SIGMA     = 0.03    # dex; floor on the locus width (KDE resolution)
CONC_EXT_NSIGMA     = 3.0     # extended if (locus - conc) > this x (conc err (+) locus sigma)
CONC_MAX_CORE_BAD   = 0.05    # concentration only trusted if < this fraction of the core is masked
TOP2_MAX_FRAC       = 0.7     # 'too_sharp' if the 2 brightest pixels hold more than this of the r<=3 px flux
                              # (2-pixel cosmic rays / hot-pixel pairs: ~0.9; stars, even F062: < 0.5)
# Fix F (2026-09-29, 1031 obs 12 F158): screen the 'extended' class. Fix D/E
# call a source extended when it differs *significantly* from the PSF; at SNR
# ~1e3 any PSF-model mismatch (Gaussian vs real PSF wings, pixel phase, core
# flattening near saturation) is significant, so the brightest stars came out
# 'extended' and topped the zoo. Close star pairs, bright-star fans, streaks,
# masked-core arcs and coreless halo gradients were also 'extended', because
# 'extended' only meant 'not a star'. Fix F asks for an effect size on a
# flux-independent size, then for a galaxy-like shape:
# F1: large-window moment size vs the stellar locus of the same SCA (stars:
#     0.01 px scatter, flat in flux); closer than EXT_SIZE_MIN_FRAC -> point.
# F2: two PSFs fit a compact source much better than one smooth ellipse -> point.
# F3: star fans, streaks, arcs on masked cores, coreless patches -> artifact.
# F4: truncated at the detector edge, several objects in one segment, a star
#     on the galaxy, masked pixels around it -> kept extended with ext_flag set
#     (the zoo skips 'edge' and 'multi').
WIN_BIG_SIGMA       = 2.5     # px; Gaussian window of the size used by F1
WIN_BIG_HALF        = 10      # window box half-size (px)
EXT_SIZE_MIN_FRAC   = 0.05    # F1: extended needs size >= (1 + this) x stellar locus
PAIR_SNR_MIN        = 50.0    # F2: only fit sources with a smoothed peak SNR above this
PAIR_CHI_MIN        = 30.0    # F2: ... that one smooth ellipse fits badly (reduced chi2)
PAIR_CHI_RATIO      = 0.8     # F2: pair if chi2(2 PSFs) < this x chi2(ellipse)
PAIR_MIN_SEP        = 1.0     # F2: px
PAIR_MIN_RATIO      = 0.1     # F2: faint/bright flux ratio
PAIR_MAX_R90        = 6.0     # F2: px; only compact sources
EXT_EDGE_PIX        = 2       # F4: segment within this of the detector edge -> 'edge'
EXT_MASKED_RING_MAX = 0.15    # F3/F4: masked fraction of the 3 px ring around the segment:
EXT_MASKED_RING_ARC = 0.30    #   above ARC, or above MAX with an off-centre peak -> artifact
                              #   (arcs on masked star cores); above MAX but centred -> ext_flag 'masked'
EXT_FAN_NPEAKS      = 10      # F3: this many separate peaks in one segment AND ...
EXT_FAN_OFFSET      = 0.40    #     ... the brightest this far off-centre -> star fan
                              #     (big spirals have 10+ knots but a centred nucleus)
EXT_STREAK_ELLIP    = 0.85    # F3: streak if this elongated and coreless
EXT_NOCORE_GINI     = 0.30    # F3: no core = Gini below this and ...
EXT_NOCORE_OFFSET   = 0.40    #     ... brightest point this far off the light centroid (x size)
EXT_NOCORE_MIN_AREA = 100     #     ... on a segment this big (smaller: Gini is noise)
EXT_MULTI_OFFSET    = 0.35    # F4: 2+ peaks and the brightest this far off-centre -> 'multi'
# Fix G (2026-10-02, issue #45, program 1062 F158): test each extended row
# against what surrounds it. Fix F looks at a source's own segment, so a
# piece of something bigger passes when the piece itself looks like a galaxy:
# G1: a pass-1 row inside a pass-2 segment that already has its own
#     extended row is a piece of that galaxy (the shredded big spirals that
#     Fix E4 leaves alone when a knot or CR is among the pieces): ext_flag
#     'fragment', kept in the catalog but not in the zoo. Pass-2 segments are
#     too coarse to pass on an artifact verdict: on 1062 half the pieces of
#     'star_fan' / 'bs_spike' parents were real galaxies.
# G2: a source on a bright star's diffraction spike ('spider'), however far
#     out: light continues along the ray from the star on both sides of it,
#     and not just beside the ray -> artifact ('spike_ray'), unless the
#     source is much brighter than the spike there (an object the spike
#     crosses, or a knot on the spike: stays extended, ext_flag 'on_spike',
#     not in the zoo).
SPIKE_REACH         = 8.0     # G2: test sources within this x the star's halo radius
SPIKE_LEN           = 60      # G2: px of ray sampled on each side of the source, beyond ...
SPIKE_GAP           = (3.0, 15, 40)   # ... a gap of 3 x semimajor axis, clipped to 15-40 px:
                              # spikes run on for hundreds of px, galaxies and chains of
                              # neighbours don't (1062, star moved to a random angle: chance
                              # spike_ray 5 -> 2, on_spike 22 -> 6, real 20 / 42)
SPIKE_OFF_PIX       = (5, 6, 7)   # G2: perpendicular offsets of the off-ray samples
SPIKE_SIDE_NSIG     = 2.5     # G2: excess on each side of the source above this ...
SPIKE_NSIG          = 5.0     #     ... and on both sides together above this
SPIKE_MIN_SAMPLES   = 10      # G2: per side
SPIKE_MAX_CONTRAST  = 5.0     # G2: a source whose centre is brighter than this x the spike
                              #     there may be a real object a spike crosses: kept
                              #     extended, ext_flag 'on_spike' (1062: bare spike pieces
                              #     0.7-3.6; compact sources on a spike 10-190)
# Fix H (2026-10-03, issue #62, program 1055 = M13 on WFI02, F146): crowded
# regions such as globular clusters.
# H1: the 128 px background mesh (median-filtered over 5 boxes) can't follow
#     a cluster's unresolved light: on M13 it gave 0.9 MJy/sr where the core
#     sits at 10-17, so the whole core (2.8 Mpx) was one segment above the
#     detection threshold, too big to deblend, and came out as one artifact.
#     Inside crowded islands, a second background on a CROWD_BOX mesh is
#     subtracted as well. An island is a connected patch of boxes that are
#     both bright (local background CROWD_EXCESS_NSIG x sky rms above the
#     global fit) and dense (CROWD_MIN_PEAKS stars per box), covering at least
#     CROWD_MIN_BOXES boxes. Bright-star halos are as bright but only dense
#     near their spikes, and cover < 100 boxes each (1031, 1020: no island),
#     so sparse fields are unchanged.
# H2: the Gaussian width fitted to a star grows with its SNR (the error
#     weights shift from the core to the wings as the star gets brighter;
#     M13 F146: 1.40 px at SNR 10-30, 1.79 px at 300-1000). With more than
#     PSF_MAX_STARS candidates the PSF stars are all very bright, so ordinary
#     stars came out narrower than 'the PSF' and 45 % of them became
#     'too_sharp' artifacts (LMC: 7-9 %). Then the reference width (and its
#     scatter) is taken as a function of SNR, from all candidates in bins of
#     PSF_TREND_BIN_STARS, and each source is compared at its own SNR.
# H3: Fix B raises the halo threshold by the crowding level of the whole SCA
#     (BS_CROWD_MIN_EXCESS). In a cluster core the neighbours keep every
#     annulus above that, so halos ran to BS_R_MAX and ~28 000 core stars
#     became bs_halo / bs_spike artifacts. The seeds (pixels above
#     BS_PEAK_NSIGMA x sky rms) were worse: most of the core is above that,
#     so 2600 stars' seeds merged into blobs, one of 2e5 px whose halo
#     claimed every star within 280 px. Inside islands the crowding level is
#     local: the same 90th-percentile excess, per box, averaged over
#     CROWD_LEVEL_BOXES^2 boxes; it is added to the seed and peak thresholds
#     too. A halo also ends BS_HALO_NSIGMA x the local confusion noise (the
#     clipped rms of each box, 60-90 x the sky rms in the M13 core) above it,
#     not BS_HALO_NSIGMA x the sky rms.
CROWD_BOX           = 32      # H1: px; mesh of the local background
CROWD_FILTER        = 3       # H1: median filter over that mesh (boxes)
CROWD_EXCESS_NSIG   = 3.0     # H1: bright box: local background above this x sky rms
CROWD_PEAK_NSIG     = 10.0    # H1: stars counted: peaks above this x bkg_rms (kernel-smoothed)
CROWD_MIN_PEAKS     = 5.0     # H1: dense box: this many stars per box (mean over
CROWD_DENSITY_BOXES = 4       #     CROWD_DENSITY_BOXES^2 boxes; M13 outskirts 5-10,
                              #     core 20; 1031 bright-star cores up to ~10)
CROWD_MIN_BOXES     = 250     # H1: an island covers at least this many boxes (0.26 Mpx;
                              #     1031 bright-star patches: <= 100 each)
CROWD_FEATHER_BOXES = 2       # H1: the local background fades in over this many boxes
CROWD_LEVEL_BOXES   = 4       # H3: local crowding level averaged over this many boxes (128 px)
PSF_TREND_BIN_STARS = 200     # H2: PSF candidates per SNR bin (>= 2 bins for a trend)

# DQ bits that mark reference-file defects. These can carry SATURATED too,
# but they are not stars.
DQ_DEFECT = rp.DQ_DEAD | rp.DQ_HOT | rp.DQ_WARM | rp.DQ_LOW_QE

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
def build_masks_and_background(img, sat_dilate=None, flux_ceil_sigma=None,
                               hot_pixels=False, crowded=False):
    """Bad-pixel mask, iterative background and saturation mask.

    `hot_pixels=True` (Fix A) replaces the flux ceiling with
    `hot_pixel_mask`. `crowded=True` (Fix H1) also subtracts a local
    background inside crowded islands (`crowded_islands`); 'crowd_info'
    says what was found, 'crowd_level' is the local crowding level for
    find_bright_stars (H3). Defaults are the SAT_DILATE_PIX / FLUX_CEIL_SIGMA
    module constants.
    """
    sat_dilate = SAT_DILATE_PIX if sat_dilate is None else sat_dilate
    flux_ceil_sigma = FLUX_CEIL_SIGMA if flux_ceil_sigma is None else flux_ceil_sigma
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
        sat_dilate=sat_dilate,
        flux_ceil_sigma=np.inf if hot_pixels else flux_ceil_sigma,
    )
    full_bad = bad_mask | sat_mask
    crowd_info = crowd_level = None
    if crowded:
        local, crowd_level, crowd_info = crowded_islands(data_sub, bkg_rms, rms_med, full_bad)
        if local is not None:
            data_sub = data_sub - local
    hot_mask = None
    if hot_pixels:
        hot_mask = hot_pixel_mask(data_sub, rms_med)
        full_bad = full_bad | hot_mask
        sat_info['hot_pixels_masked'] = int(hot_mask.sum())
    return {
        'data_sub': data_sub, 'bkg_rms': bkg_rms, 'rms_med': rms_med,
        'bad_mask': bad_mask, 'sat_mask': sat_mask, 'full_bad': full_bad,
        'hot_mask': hot_mask,
        'bkg_level_med': float(np.median(bkg_map)),
        'sat_info': sat_info,
        'crowd_info': crowd_info, 'crowd_level': crowd_level,
    }


def _mesh_to_pixels(mesh, shape, box):
    """Bilinear upsampling of a (my, mx) mesh of box x box cells to `shape`
    (cell centres at (i + 0.5) * box - 0.5), as two small matrix products."""
    def weights(n_pix, n_mesh):
        u = np.clip((np.arange(n_pix) + 0.5) / box - 0.5, 0, n_mesh - 1)
        i0 = np.minimum(np.floor(u).astype(int), max(n_mesh - 2, 0))
        f = u - i0
        w = np.zeros((n_pix, n_mesh), np.float32)
        w[np.arange(n_pix), i0] = 1 - f
        if n_mesh > 1:
            w[np.arange(n_pix), i0 + 1] += f
        return w
    m = np.asarray(mesh, np.float32)
    return weights(shape[0], m.shape[0]) @ m @ weights(shape[1], m.shape[1]).T


def crowded_islands(data_sub, bkg_rms, rms, bad):
    """Fix H1: the local background inside crowded islands, or None.

    A Background2D on a CROWD_BOX mesh of the (globally) background-
    subtracted image follows the unresolved light of a cluster. A box is
    crowded if that local background is CROWD_EXCESS_NSIG x `rms` above zero
    and it holds CROWD_MIN_PEAKS stars (peaks of the kernel-smoothed,
    locally subtracted image above CROWD_PEAK_NSIG x bkg_rms; mean over
    CROWD_DENSITY_BOXES^2 boxes). Connected crowded patches of at least
    CROWD_MIN_BOXES boxes (holes filled) are islands; the local background
    is returned there, faded out over CROWD_FEATHER_BOXES boxes around each.

    Returns (local, level, info): `level` = dict(level, noise, box) for
    find_bright_stars (H3), meshes averaged over CROWD_LEVEL_BOXES^2 boxes:
    the 90th percentile of each box of the locally subtracted image in
    excess of pure noise (1.2816 x rms), times the island weight, and the
    clipped rms of each box (the confusion noise; `rms` outside islands).
    Both None without an island.
    """
    from photutils.background import Background2D, SExtractorBackground
    from astropy.stats import SigmaClip
    from astropy.convolution import Gaussian2DKernel
    from astropy.stats import gaussian_fwhm_to_sigma
    from scipy import ndimage as ndi
    info = dict(crowd_frac=0.0, n_crowd_islands=0, crowd_peak_density=float('nan'),
                crowd_excess_max=float('nan'))
    box = CROWD_BOX
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        try:
            fine = Background2D(data_sub, box_size=box, filter_size=CROWD_FILTER,
                                sigma_clip=SigmaClip(sigma=3.0, maxiters=5),
                                bkg_estimator=SExtractorBackground(), mask=bad,
                                exclude_percentile=90)
        except ValueError:
            return None, None, info
    fine_bkg = fine.background
    excess = np.asarray(fine.background_mesh) / rms
    info['crowd_excess_max'] = float(np.nanmax(excess))
    if not np.any(excess > CROWD_EXCESS_NSIG):
        return None, None, info
    # Stars per box, counted on the image with the local background removed
    # (otherwise a cluster core is one plateau with few separate peaks).
    kernel = Gaussian2DKernel(FWHM_POINT_PIX * gaussian_fwhm_to_sigma)
    kernel.normalize()
    resid = data_sub - fine_bkg
    conv = rp.convolve_separable(np.where(np.isfinite(resid), resid, 0.0), kernel, mask=bad)
    peak = ((conv == ndi.maximum_filter(conv, size=3))
            & (conv > CROWD_PEAK_NSIG * np.asarray(bkg_rms)) & ~bad)
    del conv
    yy, xx = np.nonzero(peak)
    my, mx = excess.shape
    counts = np.zeros((my, mx))
    np.add.at(counts, (np.minimum(yy // box, my - 1), np.minimum(xx // box, mx - 1)), 1)
    density = ndi.uniform_filter(counts, CROWD_DENSITY_BOXES, mode='nearest')
    crowd = (excess > CROWD_EXCESS_NSIG) & (density >= CROWD_MIN_PEAKS)
    lab, n = ndi.label(crowd)
    if n == 0:
        return None, None, info
    sizes = ndi.sum(crowd, lab, np.arange(1, n + 1))
    islands = np.isin(lab, 1 + np.flatnonzero(sizes >= CROWD_MIN_BOXES))
    if not islands.any():
        return None, None, info
    islands = ndi.binary_fill_holes(islands)
    f = CROWD_FEATHER_BOXES
    w = ndi.uniform_filter(ndi.binary_dilation(islands, iterations=f).astype(float),
                           2 * f + 1, mode='nearest')
    w = np.maximum(w, islands)
    weight = _mesh_to_pixels(w, data_sub.shape, box)
    # H3: per-box 90th percentile (bad pixels left out), padded to the mesh.
    ny, nx = data_sub.shape
    pad = np.full((my * box, mx * box), np.nan, np.float32)
    hh, ww = min(ny, my * box), min(nx, mx * box)
    pad[:hh, :ww] = np.where(bad, np.nan, resid)[:hh, :ww]
    del resid
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        p90 = np.nanpercentile(pad.reshape(my, box, mx, box).transpose(0, 2, 1, 3)
                               .reshape(my, mx, -1), 90, axis=2)
    del pad
    p90 = ndi.uniform_filter(np.nan_to_num(p90, nan=0.0), CROWD_LEVEL_BOXES, mode='nearest')
    level = np.maximum(p90 - 1.2816 * rms, 0.0) * w
    noise = ndi.uniform_filter(np.nan_to_num(np.asarray(fine.background_rms_mesh), nan=rms),
                               CROWD_LEVEL_BOXES, mode='nearest')
    noise = rms + np.maximum(noise - rms, 0.0) * w
    info.update(crowd_frac=float(np.mean(weight > 0.5)),
                n_crowd_islands=int(ndi.label(islands)[1]),
                crowd_peak_density=float(np.median(counts[islands])))
    print(f"[crowded] {info['n_crowd_islands']} island(s), {info['crowd_frac']:.1%} of the "
          f"SCA; median {info['crowd_peak_density']:.0f} stars per {box} px box; "
          f"local background up to {info['crowd_excess_max']:.0f} x rms")
    return (weight * np.nan_to_num(fine_bkg)).astype(np.float32), \
        dict(level=level, noise=noise, box=box), info

# %% [markdown]
# ## Two-pass detection
# - **Pass 1** (kernel = point-source FWHM): sensitive to compact objects,
#   high threshold, small `npixels`.
# - **Pass 2** (kernel = 3× FWHM): sensitive to low-surface-brightness
#   extended sources; larger `npixels`, deblending off (we don't want
#   to shred galaxies into pieces).

# %%
def two_pass_detection(bkgd, err):
    src_p, segm_p = detect_point_pass(bkgd, err)
    src_e, segm_e = detect_extended_pass(bkgd, err)
    return src_p, segm_p, src_e, segm_e


# Pass-1 kernel override: a 2-D array (roman-phot --epsf-lib sets the
# library ePSF at native sampling, with DET_NSIGMA_POINT rescaled by
# kernel_noise_ratio). None = the FWHM_POINT_PIX Gaussian.
POINT_KERNEL = None


def kernel_noise_ratio(kernel, fwhm_pix):
    """Noise of the image smoothed by `kernel` over the noise smoothed by
    the fwhm_pix Gaussian (both unit sum). Multiplying the detection
    threshold by this keeps the same false-detection rate on pure noise."""
    from astropy.convolution import Gaussian2DKernel
    from astropy.stats import gaussian_fwhm_to_sigma
    g = Gaussian2DKernel(fwhm_pix * gaussian_fwhm_to_sigma).array
    g = g / g.sum()
    k = np.asarray(kernel, float) / np.sum(kernel)
    return float(np.sqrt((k ** 2).sum() / (g ** 2).sum()))


def detect_point_pass(bkgd, err):
    print("[detect] pass 1: point-optimized" +
          ("" if POINT_KERNEL is None else " (library ePSF kernel)"))
    src_p, segm_p = detect_sources_segmentation(
        bkgd['data_sub'], bkgd['bkg_rms'],
        bad_mask=bkgd['full_bad'],
        detection_nsigma=DET_NSIGMA_POINT,
        npixels=NPIX_MIN_POINT,
        deblend=True, deblend_nlevels=DEBLEND_NLEVELS, deblend_contrast=0.001,
        deblend_max_area=DEBLEND_MAX_AREA,
        kernel_fwhm=FWHM_POINT_PIX,
        error=err,
        kernel=POINT_KERNEL,
    )
    print(f"  pass 1 detected {len(src_p)} sources")
    return src_p, segm_p


def detect_extended_pass(bkgd, err):
    # Kernel is FWHM_EXTENDED_PIX, independent of FWHM_POINT_PIX, so Fix D's
    # re-detection at the measured PSF width reuses this pass.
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
    return src_e, segm_e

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
def compute_morphology(merged, data_sub, bad_mask, fwhm_pix=FWHM_POINT_PIX, err=None):
    """
    Attach `ellipticity`, `r_equiv_pix`, `compactness`, `concentration`
    columns to a merged detection table. With `err`, also
    `concentration_err` (1-sigma, from the error map; used by Fix E).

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

    if err is not None:
        # sigma(mean) = sqrt(mean(err^2) / N) in each aperture; propagated
        # through log10(core/ring). Masked pixels are ignored by the means,
        # so N is slightly overestimated where the aperture is partly masked.
        var2 = np.where(np.isfinite(err), err.astype(float) ** 2, np.nan)
        v_core = rp.aperture_stats_chunked(
            var2, lambda p: CircularAperture(p, r=core_r), positions,
            ('mean',), mask=bad_mask)['mean']
        v_ring = rp.aperture_stats_chunked(
            var2, lambda p: CircularAnnulus(p, r_in=ann_in, r_out=ann_out), positions,
            ('mean',), mask=bad_mask)['mean']
        n_core = np.pi * core_r ** 2
        n_ring = np.pi * (ann_out ** 2 - ann_in ** 2)
        with np.errstate(divide='ignore', invalid='ignore'):
            rel = np.hypot(np.sqrt(v_core / n_core) / mean_core,
                           np.sqrt(v_ring / n_ring) / mean_ring)
        merged['concentration_err'] = np.where(np.isfinite(rel) & (mean_ring > 0),
                                               rel / np.log(10), np.nan)
        # A masked pixel in the core (saturated / hot-pixel masked) removes
        # the brightest light and makes a star look diffuse: Fix E only
        # trusts the concentration where the core is clean.
        if bad_mask is not None:
            merged['core_bad_frac'] = rp.aperture_stats_chunked(
                bad_mask.astype(np.float32), lambda p: CircularAperture(p, r=core_r),
                positions, ('mean',))['mean']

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
    print(f"[classify] ENTER  n={len(merged)}  FWHM_POINT_PIX={FWHM_POINT_PIX:.4f}")

    # --- D3 (diagnostic, read-only) ---
    if 'detected_in' in merged.colnames:
        _v, _n = np.unique(np.asarray(merged['detected_in']).astype(str),
                            return_counts=True)
        print("[D3] detected_in = " + ", ".join(f"{a!r}:{b}" for a, b in zip(_v, _n)))
    else:
        print("[D3] detected_in: COLUMN ABSENT")

    e = np.asarray(merged['ellipticity']).astype(float)
    c = np.asarray(merged['compactness']).astype(float)
    n = np.asarray(merged['concentration']).astype(float)

    # --- Prefer windowed FWHM for compactness (flux-independent) ---
    if USE_WINDOWED_COMPACTNESS and 'fwhm_win_pix' in merged.colnames:
        c_win = np.asarray(merged['fwhm_win_pix'], float) / FWHM_POINT_PIX
        # Use the windowed value only where it is a sane positive number;
        # fall back to the moment-based value elsewhere.
        ok_win = np.isfinite(c_win) & (c_win > 0)
        c = np.where(ok_win, c_win, c)
        merged['compactness_win'] = c_win
        merged['compactness_used'] = c
        print(f"[classify] windowed compactness used for "
              f"{int(ok_win.sum())}/{len(merged)} sources")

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
# ## Bright stars, hot pixels and the PSF width (Fixes A-D)
# Ported from notebooks/bright_stars_extended_sources.ipynb, which shows the
# failure modes and the before/after on a real SCA:
# - A: the 100-sigma flux ceiling masked bright-star cores; mask only
#   single-pixel hot pixels instead (`hot_pixel_mask`).
# - B: a masked core turns a bright star into a crown of "extended"
#   ring/spike fragments; relabel them `artifact` (`flag_bright_star_zones`).
# - C: segment-moment size grows with flux; `windowed_size` does not
#   (column only).
# - D: measure the PSF FWHM on clean stars, re-detect with it, and classify
#   by each source's fitted width relative to the PSF.
# `detect_and_classify` runs them in order.

# %%
def _xy(tbl):
    return np.column_stack([np.asarray(tbl['x_centroid'], float),
                            np.asarray(tbl['y_centroid'], float)])


def hot_pixel_mask(data_sub, rms, nsigma=None, max_ratio=None, grow=1):
    """Fix A: mask local maxima that look like a single pixel.

    A hot pixel leaks ~1% to its 4 neighbours (IPC); a star, even in
    undersampled F062, puts >~10% of its peak there. Grown by `grow` px
    to cover the IPC halo.
    """
    from scipy import ndimage as ndi
    nsigma = HOTPIX_NSIGMA if nsigma is None else nsigma
    max_ratio = HOTPIX_MAX_RATIO if max_ratio is None else max_ratio
    d = np.nan_to_num(data_sub, nan=0.0)
    nb = ndi.convolve(d, np.array([[0, .25, 0], [.25, 0, .25], [0, .25, 0]]),
                      mode='nearest')
    mx = (d == ndi.maximum_filter(d, size=3)) & (d > nsigma * rms)
    hot = mx & (nb < max_ratio * d)
    return ndi.binary_dilation(hot, iterations=grow) if grow else hot


def nan_aware_concentration(merged):
    """compute_morphology maps a NaN concentration (masked core) to 0,
    i.e. 'diffuse'. Undo that: unmeasured is not diffuse."""
    r = np.asarray(merged['conc_ratio'], float)
    with np.errstate(divide='ignore', invalid='ignore'):
        merged['concentration'] = np.log10(np.where(r > 0, r, np.nan))
    return merged


def _annulus_pctl_below(vals, rbin, R, pctl, thr, min_n=5):
    """For r = 0..R: is np.percentile(vals[rbin == r], pctl) < thr? (False
    below min_n values.) Exact, without sorting: the percentile is below thr
    iff enough values are; only when thr falls between the two order
    statistics np.percentile interpolates are those two values needed, and
    they are the largest value below thr and the smallest at or above it.
    The per-annulus np.percentile calls this replaces took >10 min per SCA
    in crowded fields (LMC, program 1028), where halos run to BS_R_MAX.
    """
    from scipy import ndimage as ndi
    lab = rbin + 1
    idx = np.arange(1, R + 2)
    n = np.bincount(rbin, minlength=R + 1)[:R + 1]
    lt = vals < thr
    k = np.bincount(rbin, weights=lt, minlength=R + 1)[:R + 1]
    q = (pctl / 100.0) * np.maximum(n - 1, 0)
    lo = np.floor(q)
    hi = np.minimum(lo + 1, np.maximum(n - 1, 0))
    below = k > hi
    edge = (k == hi) & (hi > lo)
    if edge.any():
        vmax_lt = np.asarray(ndi.maximum(np.where(lt, vals, -np.inf), lab, idx))
        vmin_ge = np.asarray(ndi.minimum(np.where(lt, np.inf, vals), lab, idx))
        with np.errstate(invalid='ignore'):
            p = vmax_lt + (vmin_ge - vmax_lt) * (q - lo)
        below |= edge & (p < thr)
    return below & (n >= min_n)


def find_bright_stars(data_sub, dq, rms, hot_mask=None, adaptive=True, crowd_level=None,
                      peak_scale=None):
    """Fix B: bright stars and the reach of their halos.

    Seeds are DQ SATURATED pixels (not reference-file defects) or pixels
    above BS_PEAK_NSIGMA x rms (not hot pixels). A seed only counts if very
    bright *unsaturated* pixels sit right next to it, which saturated
    defects and cosmic rays don't have. The halo radius is where the
    BS_HALO_PCTL percentile of each annulus drops below BS_HALO_NSIGMA x rms.
    `adaptive` (Fix E's companion; off reproduces 2026-09-26): add the
    crowding level to that threshold and require unsaturated seeds to show a
    halo (BS_CROWD_MIN_EXCESS, BS_REQUIRE_HALO). `crowd_level` (Fix H3,
    from crowded_islands): inside crowded islands the local crowding level
    is added to the seed / peak thresholds, and a star's halo threshold is
    the local level + BS_HALO_NSIGMA x the local confusion noise where that
    is higher than the SCA's.
    """
    from scipy import ndimage as ndi
    cols = ('x', 'y', 'n_seed_pix', 'n_sat_pix', 'r_core', 'r_halo')
    if dq is None:
        dq = np.zeros(data_sub.shape, dtype=np.uint32)
    dq = np.asarray(dq).astype(np.uint32)
    ny, nx = data_sub.shape
    sat = (dq & rp.DQ_SATURATED) > 0
    notstar = (dq & DQ_DEFECT) > 0
    # Single-pixel events are never star seeds, masked for detection or not.
    notstar = notstar | (hot_pixel_mask(data_sub, rms) if hot_mask is None else hot_mask)
    thr = BS_PEAK_NSIGMA * rms
    if peak_scale is not None:
        # Coadds (roman-phot --mosaic-dir): rms is the coadd's, N inputs deep,
        # so 100 x rms catches ordinary galaxies. Scale per pixel to "100 sigma
        # of one input": peak_scale = sqrt(NEXP).
        thr = thr * np.asarray(peak_scale, float)
    if crowd_level is not None:
        thr = thr + _mesh_to_pixels(crowd_level['level'], data_sub.shape, crowd_level['box'])
    seed = (sat | (data_sub > thr)) & ~notstar
    seed[:4, :] = seed[-4:, :] = seed[:, :4] = seed[:, -4:] = False
    lab, n = ndi.label(ndi.binary_dilation(seed))
    if n == 0:
        return Table(names=cols)
    idx = np.arange(1, n + 1)
    npix = ndi.sum(seed, lab, idx)
    nsat = ndi.sum(sat & seed, lab, idx)
    near = ndi.binary_dilation(lab > 0, iterations=2)
    lab2, n2 = ndi.label(near)
    ring = near & ~sat & ~notstar & np.isfinite(data_sub)
    # Peak above the threshold where it is: data_sub - thr is that excess.
    peak_near = ndi.maximum(np.where(ring, data_sub - thr, -np.inf), lab2, np.arange(1, n2 + 1))
    peak_ok = peak_near[ndi.maximum(lab2, lab, idx).astype(int) - 1] > 0
    cy, cx = np.array(ndi.center_of_mass(seed, lab, idx)).T
    if peak_scale is not None and n > 0:
        # Coadds: a deep tile puts bright compact galaxies above any peak
        # threshold. Keep a seed only if its core is about as compact as the
        # tile's most compact seeds (the stars): second-moment FWHM in a
        # 7x7 box <= BS_MOSAIC_FWHM_FACTOR x the median of the most compact
        # 30 %. Saturated seeds (DQ) always pass.
        fw = np.full(n, np.nan)
        yy0, xx0 = np.mgrid[-3:4, -3:4]
        for k in range(n):
            yi, xi = int(round(cy[k])), int(round(cx[k]))
            if yi < 3 or xi < 3 or yi > ny - 4 or xi > nx - 4:
                continue
            c = np.array(data_sub[yi - 3:yi + 4, xi - 3:xi + 4], float)
            c = np.where(np.isfinite(c), np.clip(c, 0, None), 0)
            tot = c.sum()
            if tot <= 0:
                continue
            mx, my = (c * xx0).sum() / tot, (c * yy0).sum() / tot
            var = (c * ((xx0 - mx) ** 2 + (yy0 - my) ** 2)).sum() / tot / 2
            fw[k] = 2.3548 * np.sqrt(max(var, 0))
        ok = np.isfinite(fw)
        if ok.sum() >= 5:
            ref = np.nanmedian(np.sort(fw[ok])[:max(3, int(0.3 * ok.sum()))])
            compact = np.isfinite(fw) & (fw <= BS_MOSAIC_FWHM_FACTOR * ref)
            peak_ok = peak_ok & (compact | (nsat > 0))
            nsat = np.where(compact | (nsat > 0), nsat, 0)
    finite = np.isfinite(data_sub)
    good = finite & ~notstar & ~sat
    p90 = float(np.percentile(data_sub[good][::7], 90)) if good.any() else 0.0
    excess = max(p90 - 1.2816 * rms, 0.0)
    halo_thr = BS_HALO_NSIGMA * rms + (excess if adaptive and excess >= BS_CROWD_MIN_EXCESS * rms else 0.0)
    # Rescue big saturated cores whose 2-px ring is fully saturated: check a
    # BS_RESCUE_RADIUS box around each rejected seed one at a time. Only
    # applied to seeds with enough saturated pixels to plausibly be a real
    # bright star (cosmic rays and hot pixels don't meet BS_RESCUE_MIN_SAT).
    R = int(BS_RESCUE_RADIUS)
    for k in np.flatnonzero(~peak_ok & (nsat >= BS_RESCUE_MIN_SAT)):
        yi, xi = int(cy[k]), int(cx[k])
        i0, i1 = max(yi - R, 0), min(yi + R + 1, ny)
        j0, j1 = max(xi - R, 0), min(xi + R + 1, nx)
        win_ok = (~sat[i0:i1, j0:j1] & ~notstar[i0:i1, j0:j1]
                  & np.isfinite(data_sub[i0:i1, j0:j1]))
        thr_w = thr[i0:i1, j0:j1][win_ok] if np.ndim(thr) else thr
        if win_ok.any() and np.nanmax(data_sub[i0:i1, j0:j1][win_ok] - thr_w) > 0:
            peak_ok[k] = True
    def halo_threshold(x0, y0):
        if crowd_level is None:
            return halo_thr
        box = crowd_level['box']
        i, j = (min(int(y0) // box, crowd_level['level'].shape[0] - 1),
                min(int(x0) // box, crowd_level['level'].shape[1] - 1))
        return max(halo_thr, BS_HALO_NSIGMA * float(crowd_level['noise'][i, j])
                   + float(crowd_level['level'][i, j]))

    def halo_radius(x0, y0, r_core):
        # The halo radius is the first annulus outside the core whose profile
        # drops below threshold. Annulus r only uses pixels at radius r, so
        # search growing windows and stop at the first drop: same answer as
        # profiling out to BS_R_MAX, at a fraction of the cost for small halos.
        thr_here = halo_threshold(x0, y0)
        for R in sorted({min(48, BS_R_MAX), min(128, BS_R_MAX), BS_R_MAX}):
            i0, i1 = int(max(y0 - R, 0)), int(min(y0 + R + 1, ny))
            j0, j1 = int(max(x0 - R, 0)), int(min(x0 + R + 1, nx))
            yy, xx = np.mgrid[i0:i1, j0:j1]
            rr = np.hypot(xx - x0, yy - y0).astype(int)
            ok = finite[i0:i1, j0:j1] & ~sat[i0:i1, j0:j1] & (rr <= R)
            vals, rbin = data_sub[i0:i1, j0:j1][ok], rr[ok]
            below = np.flatnonzero((np.arange(R + 1) > r_core)
                                   & _annulus_pctl_below(vals, rbin, R, BS_HALO_PCTL, thr_here))
            if len(below):
                return float(below[0])
        return float(BS_R_MAX)

    def empty():
        t = Table(names=cols)
        t.meta['halo_threshold'] = halo_thr
        t.meta['crowding_excess'] = excess
        return t

    ks = np.flatnonzero(peak_ok)
    if not len(ks):
        return empty()
    t = Table([cx[ks], cy[ks], npix[ks].astype(int), nsat[ks].astype(int),
               np.sqrt(npix[ks] / np.pi), np.zeros(len(ks))], names=cols)
    t.meta['halo_threshold'] = halo_thr
    t.meta['crowding_excess'] = excess
    # A saturated patch on a brighter star's spike belongs to that star.
    # Walk the seeds brightest-core first and only profile the ones no
    # brighter star's halo has already claimed: a claimed seed's own halo
    # never matters. In crowded fields (LMC, programs 1029/1047) profiling
    # all ~10^4 seeds before throwing all but ~10^2 away took ~25 min per SCA.
    # A seed without the required halo is dropped and claims nothing, as if
    # it had never been a seed. The sort is stable so that ties in
    # n_seed_pix resolve the same way whichever seeds end up dropped.
    t.sort('n_seed_pix', reverse=True, kind='stable')
    x, y = np.asarray(t['x']), np.asarray(t['y'])
    keep = np.ones(len(t), bool)
    for a in range(len(t)):
        if not keep[a]:
            continue
        r_halo = halo_radius(x[a], y[a], t['r_core'][a])
        if adaptive and BS_REQUIRE_HALO and t['n_sat_pix'][a] == 0 and r_halo <= BS_R_MIN:
            keep[a] = False
            continue
        r = float(np.clip(r_halo, BS_R_MIN, BS_R_MAX))
        t['r_halo'][a] = r
        d = np.hypot(x - x[a], y - y[a])
        keep[(np.arange(len(t)) > a) & (d < r)] = False
    return t[keep] if keep.any() else empty()


def flag_bright_star_zones(merged, stars, conc_min, ellip_max,
                           core_match=None, chunk=4096):
    """Fix B: relabel detections around each bright star.

    - nearest detection inside the core -> the star: class point, bs_flag 'bright_star'
    - anything else in the core, or in the halo and not compact -> artifact ('bs_halo')
    - in the spike zone, elongated and pointing at the star, or a diffuse
      streak -> artifact ('bs_spike')
    - compact sources in the halo keep their class ('bs_neighbour')
    - a star with no detection at its centre is added as a point row
      (detected_in 'bright', label 0)

    Compact = concentration >= conc_min (NaN = unmeasured, not compact)
    and ellipticity <= ellip_max.
    """
    from scipy.spatial import cKDTree
    core_match = BS_CORE_MATCH_PIX if core_match is None else core_match
    merged = merged.copy()
    n = len(merged)
    merged['bs_flag'] = np.array([''] * n, dtype='U16')
    merged['bright_star_id'] = np.full(n, -1)
    merged['class'] = np.asarray(merged['class']).astype('U16')
    if len(stars) == 0 or n == 0:
        return merged
    x, y = _xy(merged).T
    sx, sy = np.asarray(stars['x'], float), np.asarray(stars['y'], float)
    r_halo = np.asarray(stars['r_halo'], float)
    r_core = np.maximum(np.asarray(stars['r_core'], float), core_match)
    # Each source belongs to the star whose halo it sits deepest in. Chunked:
    # a crowded SCA has 1e4-1e5 sources and 1e3 stars.
    j = np.zeros(n, dtype=int)
    dj = np.full(n, np.nan)
    for i0 in range(0, n, chunk):
        d = np.hypot(x[i0:i0 + chunk, None] - sx[None, :],
                     y[i0:i0 + chunk, None] - sy[None, :])
        jj = np.argmin(d / r_halo[None, :], axis=1)
        j[i0:i0 + chunk] = jj
        dj[i0:i0 + chunk] = d[np.arange(len(jj)), jj]
    in_halo = dj <= r_halo[j]
    in_spike_zone = dj <= BS_SPIKE_FACTOR * r_halo[j]
    in_core = dj <= r_core[j]
    # The detection nearest each star, if it is inside that star's core.
    fin = np.flatnonzero(np.isfinite(x) & np.isfinite(y))
    is_star = np.zeros(n, bool)
    hit = np.zeros(len(stars), bool)
    if len(fin):
        dn, nn = cKDTree(np.column_stack([x[fin], y[fin]])).query(
            np.column_stack([sx, sy]), k=1)
        hit = dn <= r_core
        is_star[fin[nn[hit]]] = True
    conc = np.asarray(merged['concentration'], float)
    ell = np.asarray(merged['ellipticity'], float)
    compact = np.isfinite(conc) & (conc >= conc_min) & (ell <= ellip_max)
    if 'orientation' in merged.colnames:
        orient = np.asarray(getattr(merged['orientation'], 'value', merged['orientation']), float)
    else:
        orient = np.full(n, np.nan)
    pa = np.degrees(np.arctan2(y - sy[j], x - sx[j]))
    radial = ((np.abs(((orient - pa) + 90.0) % 180.0 - 90.0) <= BS_SPIKE_ANGLE_TOL)
              & (ell >= ellip_max))
    streak = (ell >= BS_STREAK_MIN_ELLIP) & ~compact
    artifact = ~is_star & (in_core | (in_halo & ~compact) | (in_spike_zone & (radial | streak)))
    merged['bright_star_id'] = np.where(in_spike_zone, j, -1)
    merged['bs_flag'][is_star] = 'bright_star'
    merged['bs_flag'][artifact & in_halo] = 'bs_halo'
    merged['bs_flag'][artifact & ~in_halo] = 'bs_spike'
    merged['bs_flag'][in_halo & ~is_star & ~artifact] = 'bs_neighbour'
    merged['class'][is_star] = 'point'
    merged['class'][artifact] = 'artifact'
    miss = np.flatnonzero(~hit)
    if len(miss):
        add = Table({'label': np.zeros(len(miss), dtype=int),
                     'x_centroid': sx[miss], 'y_centroid': sy[miss],
                     'detected_in': np.array(['bright'] * len(miss)),
                     'class': np.array(['point'] * len(miss), dtype='U16'),
                     'bs_flag': np.array(['bright_star'] * len(miss), dtype='U16'),
                     'bright_star_id': miss})
        merged = vstack([merged, add], metadata_conflicts='silent')
    merged['is_point'] = np.asarray(merged['class']) == 'point'
    return merged


def windowed_size(data_sub, bad_mask, x, y, sigma_w=None, half=5, n_iter=3):
    """Fix C: FWHM (px) from Gaussian-weighted second moments in a fixed
    window (SExtractor *WIN* style), window deconvolved analytically.
    Flat with flux, unlike segment moments. NaN if the core is masked."""
    sigma_w = WIN_SIGMA_PIX if sigma_w is None else sigma_w
    ny, nx = data_sub.shape
    fw = np.full(len(x), np.nan)
    yy0, xx0 = np.mgrid[-half:half + 1, -half:half + 1]
    for k, (xc, yc) in enumerate(zip(x, y)):
        if not (np.isfinite(xc) and np.isfinite(yc)):
            continue
        xi, yi = int(round(xc)), int(round(yc))
        if xi - half < 0 or yi - half < 0 or xi + half >= nx or yi + half >= ny:
            continue
        cut = data_sub[yi - half:yi + half + 1, xi - half:xi + half + 1]
        good = np.isfinite(cut) & ~bad_mask[yi - half:yi + half + 1, xi - half:xi + half + 1]
        if good[half - 1:half + 2, half - 1:half + 2].sum() < 5:
            continue
        img = np.where(good, cut, 0.0)
        cx, cy = xc - xi, yc - yi
        ok = True
        for _ in range(n_iter):
            w = np.exp(-((xx0 - cx) ** 2 + (yy0 - cy) ** 2) / (2 * sigma_w ** 2)) * good
            s = (w * img).sum()
            if s <= 0:
                ok = False
                break
            cx, cy = (w * img * xx0).sum() / s, (w * img * yy0).sum() / s
        if not ok:
            continue
        dx, dy = xx0 - cx, yy0 - cy
        qxx, qyy, qxy = [(w * img * v).sum() / s for v in (dx * dx, dy * dy, dx * dy)]
        tr = qxx + qyy
        det = np.sqrt(max(((qxx - qyy) / 2) ** 2 + qxy ** 2, 0.0))
        a2, b2 = tr / 2 + det, tr / 2 - det
        if b2 <= 0:
            continue
        inv = 1 / np.array([a2, b2]) - 1 / sigma_w ** 2   # 1/s_true^2 = 1/s_meas^2 - 1/s_w^2
        if np.all(inv > 0):
            fw[k] = 2.3548 * np.sqrt(np.prod(1 / np.sqrt(inv)))
    return fw


_PSF_LO = np.array([0.0, -1.5, -1.5, 0.15, 0.15, -np.inf])   # f, x0, y0, sx, sy, c
_PSF_HI = np.array([np.inf, 1.5, 1.5, 4.0, 4.0, np.inf])


def _pix_gauss_1d(edges, x0, s):
    """Fraction of a unit 1-D Gaussian (centre x0, sigma s) in each pixel
    [edge, edge+1), and its derivatives wrt x0 and s. Batched: edges (P,),
    x0 and s (N,) -> (N, P)."""
    from scipy.special import erf
    s = s[:, None]
    u_hi = (edges[None, :] + 1 - x0[:, None]) / s
    u_lo = (edges[None, :] - x0[:, None]) / s
    g = 0.5 * (erf(u_hi / np.sqrt(2)) - erf(u_lo / np.sqrt(2)))
    phi_hi = np.exp(-0.5 * u_hi ** 2) / np.sqrt(2 * np.pi)
    phi_lo = np.exp(-0.5 * u_lo ** 2) / np.sqrt(2 * np.pi)
    dg_dx0 = -(phi_hi - phi_lo) / s
    dg_ds = -(phi_hi * u_hi - phi_lo * u_lo) / s
    return g, dg_dx0, dg_ds


def fit_psf_gaussian(data_sub, err, bad, x, y, half=None, starts=(0.6,),
                     max_iter=300, chunk=20000):
    """Fix D: pixel-integrated, axis-aligned 2-D Gaussian + constant on the
    (2*half+1)^2 box around each (x, y). Pixel-integrated because the
    ~1.5 px PSF is undersampled: a Gaussian sampled at pixel centres biases
    the width.

    All sources are fitted together (bounded Levenberg-Marquardt with an
    analytic Jacobian): the notebook's per-source scipy least_squares took
    ~3 ms per source, i.e. minutes on a crowded SCA. Same model, bounds and
    error estimate. `starts` are initial Gaussian sigmas: 0.6 as in the
    notebook; each extra start avoids a few bad local minima (mostly poor
    fits, chi2 >> 1) at the cost of another full fit. Returns a dict of
    (N,) arrays; 'ok' is False where the box is off the image or mostly
    masked.
    """
    half = PSF_FIT_HALF if half is None else half
    x, y = np.atleast_1d(np.asarray(x, float)), np.atleast_1d(np.asarray(y, float))
    n = len(x)
    out = {k: np.full(n, np.nan) for k in ('x', 'y', 'flux', 'fwhm', 'fwhm_err', 'ellip', 'chi2')}
    out['ok'] = np.zeros(n, bool)
    out['at_bound'] = np.zeros(n, bool)
    ny, nx = data_sub.shape
    size = 2 * half + 1
    fin = np.isfinite(x) & np.isfinite(y)
    xi = np.where(fin, np.round(np.where(fin, x, 0)), -10 * size).astype(int)
    yi = np.where(fin, np.round(np.where(fin, y, 0)), -10 * size).astype(int)
    inside = fin & (xi - half >= 0) & (yi - half >= 0) & (xi + half < nx) & (yi + half < ny)
    edges = np.arange(-half, half + 1) - 0.5
    off = np.arange(-half, half + 1)
    for c0 in range(0, n, chunk):
        idx = np.flatnonzero(inside[c0:c0 + chunk]) + c0
        if len(idx) == 0:
            continue
        rows = yi[idx, None, None] + off[None, :, None]
        cols = xi[idx, None, None] + off[None, None, :]
        d, e, b = data_sub[rows, cols], err[rows, cols], bad[rows, cols]
        good = np.isfinite(d) & np.isfinite(e) & (e > 0) & ~b
        use = (good.sum(axis=(1, 2)) >= 0.8 * size * size) & good[:, half, half]
        idx, d, e, good = idx[use], d[use], e[use], good[use]
        if len(idx) == 0:
            continue
        w = np.where(good, 1.0 / np.where(good, e, 1.0), 0.0).reshape(len(idx), -1)
        dd = np.where(good, d, 0.0).reshape(len(idx), -1)

        def resid_jac(p, sel=slice(None)):
            f = p[:, 0:1, None]
            gx, gx_x0, gx_s = _pix_gauss_1d(edges, p[:, 1], p[:, 3])
            gy, gy_y0, gy_s = _pix_gauss_1d(edges, p[:, 2], p[:, 4])
            gyx = gy[:, :, None] * gx[:, None, :]
            model = f * gyx + p[:, 5, None, None]
            r = (model.reshape(len(p), -1) - dd[sel]) * w[sel]
            J = np.stack([gyx,
                          f * gy[:, :, None] * gx_x0[:, None, :],
                          f * gy_y0[:, :, None] * gx[:, None, :],
                          f * gy[:, :, None] * gx_s[:, None, :],
                          f * gy_s[:, :, None] * gx[:, None, :],
                          np.ones_like(gyx)], axis=-1).reshape(len(p), -1, 6) * w[sel][:, :, None]
            return r, J

        def lm(s0):
            p = np.clip(np.column_stack([np.maximum(dd.sum(axis=1), 1e-6), x[idx] - xi[idx],
                                         y[idx] - yi[idx], np.full(len(idx), s0),
                                         np.full(len(idx), s0), np.zeros(len(idx))]),
                        _PSF_LO, _PSF_HI)
            r, J = resid_jac(p)
            cost = (r ** 2).sum(axis=1)
            lam = np.full(len(p), 1e-3)
            active = np.ones(len(p), bool)
            for _ in range(max_iter):
                a = np.flatnonzero(active)
                if len(a) == 0:
                    break
                JtJ = np.einsum('npi,npj->nij', J[a], J[a])
                g = np.einsum('npi,np->ni', J[a], r[a])
                dg = np.maximum(np.einsum('nii->ni', JtJ), 1e-12 * (1 + np.abs(g)))
                A = JtJ + lam[a, None, None] * dg[:, :, None] * np.eye(6)
                try:
                    step = -np.linalg.solve(A, g[:, :, None])[:, :, 0]
                except np.linalg.LinAlgError:
                    step = -g / dg
                p_new = np.clip(p[a] + step, _PSF_LO, _PSF_HI)
                r_new, J_new = resid_jac(p_new, a)
                cost_new = (r_new ** 2).sum(axis=1)
                better = cost_new < cost[a]
                # scipy least_squares' default ftol / xtol (1e-8)
                conv = (better & ((cost[a] - cost_new) <= 1e-8 * cost[a])) \
                    | (np.abs(p_new - p[a]) <= 1e-8 * (1e-8 + np.abs(p[a]))).all(axis=1) \
                    | (lam[a] > 1e10)
                acc = a[better]
                p[acc], r[acc], J[acc], cost[acc] = p_new[better], r_new[better], J_new[better], cost_new[better]
                lam[a] = np.where(better, lam[a] * 0.3, lam[a] * 10.0)
                active[a[conv]] = False
            return p, r, J, cost

        # From one start LM can stop in a worse local minimum than scipy's
        # trust-region solver did; fit from each start width, keep the lower chi2.
        p, r, J, cost = lm(starts[0])
        for s0 in starts[1:]:
            p2, r2, J2, cost2 = lm(s0)
            b = cost2 < cost
            p[b], r[b], J[b], cost[b] = p2[b], r2[b], J2[b], cost2[b]
        ngood = good.reshape(len(idx), -1).sum(axis=1)
        chi2 = cost / np.maximum(ngood - 6, 1)
        JtJ = np.einsum('npi,npj->nij', J, J)
        with np.errstate(invalid='ignore'):
            try:
                cov = np.linalg.inv(JtJ)
            except np.linalg.LinAlgError:
                # A singular fit has no error estimate (-> 'unmeasured').
                cov = np.full_like(JtJ, np.nan)
                for i, m in enumerate(JtJ):
                    try:
                        cov[i] = np.linalg.inv(m)
                    except np.linalg.LinAlgError:
                        pass
            es = np.sqrt(np.einsum('nii->ni', cov) * np.maximum(chi2, 1.0)[:, None])
        f, x0, y0, sx, sy = p[:, 0], p[:, 1], p[:, 2], p[:, 3], p[:, 4]
        fwhm = 2.3548 * np.sqrt(sx * sy)
        out['x'][idx], out['y'][idx], out['flux'][idx] = xi[idx] + x0, yi[idx] + y0, f
        out['fwhm'][idx] = fwhm
        out['fwhm_err'][idx] = 0.5 * fwhm * np.sqrt((es[:, 3] / sx) ** 2 + (es[:, 4] / sy) ** 2)
        out['ellip'][idx] = 1 - np.minimum(sx, sy) / np.maximum(sx, sy)
        out['chi2'][idx] = chi2
        out['at_bound'][idx] = (np.minimum(sx, sy) < 0.16) | (np.maximum(sx, sy) > 3.95)
        out['ok'][idx] = True
    return out


def _fit_psf_gaussian_one(data_sub, err, bad, x, y, half=None, sigma0=0.6):
    """fit_psf_gaussian for one source with scipy's least_squares, exactly as
    the notebook fits its PSF stars. Used for the PSF-width measurement,
    where the notebook's numbers are the reference: on a sparse field a
    couple of stars landing in a different local minimum move the median.
    Returns None if the box is off the image or mostly masked."""
    from scipy.optimize import least_squares
    half = PSF_FIT_HALF if half is None else half
    ny, nx = data_sub.shape
    xi, yi = int(round(x)), int(round(y))
    if xi - half < 0 or yi - half < 0 or xi + half >= nx or yi + half >= ny:
        return None
    sl = (slice(yi - half, yi + half + 1), slice(xi - half, xi + half + 1))
    d, e, b = data_sub[sl], err[sl], bad[sl]
    good = np.isfinite(d) & np.isfinite(e) & (e > 0) & ~b
    if good.sum() < 0.8 * d.size or not good[half, half]:
        return None
    edges = np.arange(-half, half + 1) - 0.5
    w = np.where(good, 1.0 / np.where(good, e, 1.0), 0.0)
    dd = np.where(good, d, 0.0)

    def resid(p):
        f, x0, y0, sx, sy, c = p
        gx = _pix_gauss_1d(edges, np.array([x0]), np.array([sx]))[0][0]
        gy = _pix_gauss_1d(edges, np.array([y0]), np.array([sy]))[0][0]
        return ((f * np.outer(gy, gx) + c - dd) * w).ravel()
    try:
        r = least_squares(resid, [max(dd.sum(), 1e-6), x - xi, y - yi, sigma0, sigma0, 0.0],
                          bounds=(_PSF_LO, _PSF_HI))
    except Exception:
        return None
    f, x0, y0, sx, sy, c = r.x
    chi2 = float((r.fun ** 2).sum() / max(int(good.sum()) - 6, 1))
    return dict(fwhm=2.3548 * np.sqrt(sx * sy), chi2=chi2,
                at_bound=min(sx, sy) < 0.16 or max(sx, sy) > 3.95)


def _trusted_concentration(merged, rows=slice(None)):
    """Concentration (and its error) with NaN where the core is masked."""
    conc = np.asarray(merged['concentration'], float)[rows]
    cerr = (np.asarray(merged['concentration_err'], float)[rows]
            if 'concentration_err' in merged.colnames else np.zeros(len(conc)))
    if 'core_bad_frac' in merged.colnames:
        dirty = ~(np.asarray(merged['core_bad_frac'], float)[rows] < CONC_MAX_CORE_BAD)
        conc = np.where(dirty, np.nan, conc)
    return conc, cerr


def stellar_locus(merged):
    """Fix E1: the stellar concentration locus, found from the data.

    Stars are the most concentrated real population: every galaxy is the PSF
    convolved with something wider. Among SNR >= LOCUS_SNR_MIN sources with a
    measured concentration (artifacts excluded, bright-star rows included),
    take the highest-concentration peak of the KDE that reaches
    LOCUS_PEAK_FRAC of the tallest one and is a separate population: its
    prominence (height above the dip that separates it from anything
    taller) is at least LOCUS_MIN_PROM of its height. Cosmic rays and hot
    pixels are more concentrated still, but scattered, so they never form a
    peak. Prominence, not height, is what separates stars from galaxies: at
    high latitude the star peak is 0.2-0.35 of the galaxy peak (1062 F158),
    while the wiggles inside the galaxy peak are nearly as tall as it but
    have no dip. The locus sigma comes from the upper side of that peak,
    where galaxies don't contaminate. Returns dict(conc, sigma, members, n),
    or None when the distribution has a single peak (then Fix D's
    point-class sample is used).
    """
    from scipy.signal import find_peaks
    n = len(merged)
    if n == 0 or 'concentration' not in merged.colnames:
        return None
    conc, _ = _trusted_concentration(merged)
    snr = _snr_column(merged)
    cls = np.asarray(merged['class']).astype(str) if 'class' in merged.colnames else np.full(n, '')
    sel = np.isfinite(conc) & (snr >= LOCUS_SNR_MIN) & (cls != 'artifact')
    if sel.sum() < PSF_MIN_STARS:
        return None
    v = conc[sel]
    grid = np.arange(np.percentile(v, 0.5) - 0.2, np.percentile(v, 99.5) + 0.2, LOCUS_KDE_BW / 4)
    # Gaussian KDE on a grid; chunked so 1e5 sources stay cheap.
    dens = np.zeros(len(grid))
    for i in range(0, len(v), 20000):
        dens += np.exp(-0.5 * ((grid[:, None] - v[None, i:i + 20000]) / LOCUS_KDE_BW) ** 2).sum(axis=1)
    # Zero-padded so a peak at the grid edge is found and its prominence is
    # measured down to zero on that side.
    peaks, props = find_peaks(np.r_[0.0, dens, 0.0], height=LOCUS_PEAK_FRAC * dens.max(),
                              prominence=0.0)
    peaks = (peaks - 1)[props['prominences'] >= LOCUS_MIN_PROM * props['peak_heights']]
    # One peak means one population (or two that don't separate): nothing
    # says whether it is stars (LMC) or galaxies (1035's aberrated PSF, where
    # the stars are only a shoulder). Fall back to Fix D rather than guess.
    if len(peaks) < 2:
        return None
    c0 = float(grid[peaks[-1]])
    up = v[(v > c0) & (v < c0 + 0.5)] - c0
    sig = float(1.4826 * np.median(up)) if len(up) >= 3 else LOCUS_KDE_BW
    sig = max(sig, LOCUS_MIN_SIGMA)
    members = sel & (np.abs(conc - c0) <= LOCUS_MEMBER_NSIG * sig)
    if members.sum() < PSF_MIN_STARS:
        return None
    # Re-centre on the members (the KDE peak is quantised to the grid).
    c0 = float(np.median(conc[members]))
    return dict(conc=c0, sigma=sig, members=members, n=int(members.sum()))


def psf_star_sample(merged, locus=None):
    """Fix D: (x, y) of the PSF stars: `psf_star_candidates`, at most
    PSF_MAX_STARS, highest SNR first."""
    k = psf_star_candidates(merged, locus=locus)
    if len(k) > PSF_MAX_STARS:
        snr_all = np.asarray(merged['snr_est'], float)
        k = np.sort(k[np.argsort(-snr_all[k], kind='stable')[:PSF_MAX_STARS]])
    xy = _xy(merged)
    return xy[k, 0], xy[k, 1]


def psf_star_candidates(merged, locus=None):
    """Fix D: row indices of the clean PSF stars: pass-1 point, outside
    bright-star zones, SNR >= PSF_SNR_MIN, no other detection within
    PSF_ISOLATION_PIX.

    With a Fix-E `locus`, the stars are the locus members instead (any
    class; 'bright_star' rows are usually the best-measured stars there are),
    and only non-artifact detections count as neighbours: a bright star's own
    ring fragments would otherwise make it 'crowded'."""
    from scipy.spatial import cKDTree
    n = len(merged)
    bs_all = (np.asarray(merged['bs_flag']) if 'bs_flag' in merged.colnames
              else np.full(n, ''))
    cls_all = np.asarray(merged['class']).astype(str)
    snr_all = np.asarray(merged['snr_est'], float)
    xy_all = _xy(merged)
    if locus is not None:
        sel = (locus['members'] & (snr_all >= PSF_SNR_MIN)
               & np.isin(bs_all, ('', 'bright_star', 'bs_neighbour')))
        # Clean cores before taking the PSF_MAX_STARS brightest: in crowded
        # fields (LMC) the brightest are saturated, the fit rejects them all,
        # and the PSF went unmeasured.
        if 'core_bad_frac' in merged.colnames:
            sel &= np.asarray(merged['core_bad_frac'], float) < CONC_MAX_CORE_BAD
        nb = cls_all != 'artifact'
    else:
        sel = ((np.asarray(merged['detected_in']) == 'pt') & (cls_all == 'point')
               & (bs_all == '') & (snr_all >= PSF_SNR_MIN))
        nb = np.ones(n, bool)
    sel &= np.all(np.isfinite(xy_all), axis=1)
    nb &= np.all(np.isfinite(xy_all), axis=1)
    if sel.any() and nb.sum() >= 2:
        d2, _ = cKDTree(xy_all[nb]).query(xy_all[sel], k=2)
        # nearest *other* neighbour: skip the source itself when it is in nb
        dn = np.where(d2[:, 0] < 1e-6, d2[:, 1], d2[:, 0])
        sel[np.flatnonzero(sel)] = dn > PSF_ISOLATION_PIX
    return np.flatnonzero(sel)


def measure_psf_fwhm(merged, data_sub, err, bad, locus=None, relax_chi2=False):
    """Fix D: median fitted FWHM of the PSF stars (3-sigma MAD clipped).

    Returns (fwhm, star-to-star scatter, n stars used), or None with fewer
    than PSF_MIN_STARS usable stars.
    """
    fits = [_fit_psf_gaussian_one(data_sub, err, bad, x, y)
            for x, y in zip(*psf_star_sample(merged, locus=locus))]
    # chi2 < 25 as in the notebook, unless the whole sample fits worse: bright
    # crowded-field stars (LMC F146, SNR ~1000) have median chi2 ~500 for a
    # Gaussian with a well-measured width, and every star was rejected.
    chi2 = np.array([f['chi2'] for f in fits if f is not None and not f['at_bound']])
    chi2_max = max(25.0, 3.0 * float(np.median(chi2))) if relax_chi2 and len(chi2) else 25.0
    fw = np.array([f['fwhm'] for f in fits
                   if f is not None and not f['at_bound'] and f['chi2'] < chi2_max])
    if len(fw) < PSF_MIN_STARS:
        return None
    keep = np.ones(len(fw), bool)
    for _ in range(3):
        med = np.median(fw[keep])
        keep = np.abs(fw - med) <= 3 * max(1.4826 * np.median(np.abs(fw[keep] - med)), 0.02)
    med = float(np.median(fw[keep]))
    return med, float(1.4826 * np.median(np.abs(fw[keep] - med))), int(keep.sum())


def psf_width_trend(merged, data_sub, err, bad, locus=None, relax_chi2=False):
    """Fix H2: the fitted PSF width as a function of SNR, or None.

    Only when there are more PSF candidates than PSF_MAX_STARS (then the
    Fix-D sample is the brightest stars only). Every candidate is fitted
    with the batched fit classify_psf_relative applies to each source, the
    fits are split by SNR into bins of PSF_TREND_BIN_STARS, and each bin
    gives the 3-sigma clipped median width at its median log10(SNR), plus
    the star-to-star scatter left after the fit errors (floor 0.02 px). The
    chi2 cut is measure_psf_fwhm's, per bin: a Gaussian fits bright stars
    worse.

    Returns dict(log_snr, fwhm, scatter, n) with one entry per bin, or None
    with fewer than two bins.
    """
    k = psf_star_candidates(merged, locus=locus)
    if len(k) <= PSF_MAX_STARS:
        return None
    snr = np.asarray(merged['snr_est'], float)[k]
    f = fit_psf_gaussian(data_sub, err, bad, *_xy(merged[k]).T)
    with np.errstate(invalid='ignore'):
        good = (f['ok'] & ~f['at_bound'] & (f['fwhm_err'] <= PSF_MAX_FIT_ERR)
                & np.isfinite(f['chi2']) & (snr > 0))
    nbins = int(good.sum()) // PSF_TREND_BIN_STARS
    if nbins < 2:
        return None
    order = np.argsort(snr[good], kind='stable')
    log_snr = np.log10(snr[good][order])
    fw, fe, chi2 = (f[c][good][order] for c in ('fwhm', 'fwhm_err', 'chi2'))
    nodes, n = [], 0
    for b in np.array_split(np.arange(len(fw)), nbins):
        chi2_max = max(25.0, 3.0 * float(np.median(chi2[b]))) if relax_chi2 else 25.0
        b = b[chi2[b] < chi2_max]
        if len(b) < PSF_MIN_STARS:
            continue
        n += len(b)
        v = fw[b]
        keep = np.ones(len(v), bool)
        for _ in range(3):
            med = np.median(v[keep])
            keep = np.abs(v - med) <= 3 * max(1.4826 * np.median(np.abs(v[keep] - med)), 0.02)
        med = float(np.median(v[keep]))
        mad = 1.4826 * np.median(np.abs(v[keep] - med))
        scatter = np.sqrt(max(mad ** 2 - float(np.median(fe[b][keep] ** 2)), 0.02 ** 2))
        nodes.append((float(np.median(log_snr[b])), med, float(scatter)))
    if len(nodes) < 2:
        return None
    ls, fwhm, sc = map(np.array, zip(*nodes))
    return dict(log_snr=ls, fwhm=fwhm, scatter=sc, n=n)


def top2_fraction(data_sub, x, y, r=3):
    """Fraction of the positive flux within r px held by the two brightest
    pixels: a sharpness measure that needs no PSF model and survives masked
    neighbours. NaN off the image."""
    ny, nx = data_sub.shape
    yy, xx = np.mgrid[-r:r + 1, -r:r + 1]
    disk = (xx ** 2 + yy ** 2) <= r * r
    out = np.full(len(x), np.nan)
    for k, (xc, yc) in enumerate(zip(x, y)):
        if not (np.isfinite(xc) and np.isfinite(yc)):
            continue
        xi, yi = int(round(xc)), int(round(yc))
        if xi - r < 0 or yi - r < 0 or xi + r >= nx or yi + r >= ny:
            continue
        v = np.nan_to_num(data_sub[yi - r:yi + r + 1, xi - r:xi + r + 1][disk], nan=0.0)
        v = np.clip(v, 0, None)
        tot = v.sum()
        if tot > 0:
            out[k] = np.sort(v)[-2:].sum() / tot
    return out


def classify_psf_relative(merged, data_sub, err, bad, fwhm_psf, scatter, locus=None,
                          guards=False, trend=None):
    """Fix D: classify each source by its own fitted width vs the PSF.

    Wider than the PSF by more than PSF_EXT_NSIGMA x (fit error (+) star
    scatter) -> extended; narrower -> artifact, psf_flag 'too_sharp' (hot
    pixel pairs, cosmic-ray residuals); otherwise point. An unfittable or
    too-uncertain width -> point, psf_flag 'unmeasured'. Rows in
    bright-star zones keep their Fix-B class.

    With a Fix-E `locus` (E2) a source is also extended when its
    concentration is below the locus by more than CONC_EXT_NSIGMA x
    (concentration_err (+) locus sigma), and an otherwise 'unmeasured' width
    no longer decides alone. Columns ext_sig_size / ext_sig_conc give each
    test's significance and ext_score = their maximum in units of its own
    threshold (>1 = extended), for users who want their own cut.

    `guards` (on whenever Fix E is, even without a locus): the width is only
    trusted with a clean core and no other detection inside the fit box.

    `trend` (Fix H2, from psf_width_trend): compare each source with the PSF
    width and scatter at its own SNR (linear in log10 SNR between the bins,
    flat beyond them) instead of `fwhm_psf` / `scatter`.
    """
    m = merged.copy()
    n = len(m)
    m['fwhm_fit'] = np.full(n, np.nan)
    m['fwhm_fit_err'] = np.full(n, np.nan)
    m['psf_flag'] = np.array([''] * n, dtype='U12')
    bs = np.asarray(m['bs_flag']) if 'bs_flag' in m.colnames else np.full(n, '')
    todo = (np.asarray(m['detected_in']) != 'bright') & (bs == '')
    cls = np.asarray(m['class']).astype('U16')
    k = np.flatnonzero(todo)
    f = fit_psf_gaussian(data_sub, err, bad, *_xy(m[k]).T)
    with np.errstate(invalid='ignore', divide='ignore'):
        measured = f['ok'] & np.isfinite(f['fwhm_err']) & (f['fwhm_err'] <= PSF_MAX_FIT_ERR)
        if guards and 'core_bad_frac' in m.colnames:
            # Masked pixels next to the peak bias the fitted width too (1020
            # F062: stars at 3 px vs a 1.6 px PSF): same clean-core rule as
            # the concentration test.
            measured &= np.asarray(m['core_bad_frac'], float)[k] < CONC_MAX_CORE_BAD
        if guards and len(k):
            # The fit box assumes one source: a neighbour inside it widens the
            # fit (LMC: most 'extended' were faint stars next to another star).
            from scipy.spatial import cKDTree
            xy = _xy(m)
            real = np.all(np.isfinite(xy), axis=1) & (cls != 'artifact')
            if real.sum() >= 2:
                d2, _ = cKDTree(xy[real]).query(np.nan_to_num(xy[k], nan=-1e9), k=2)
                dn = np.where(d2[:, 0] < 1e-6, d2[:, 1], d2[:, 0])
                measured &= dn > PSF_FIT_HALF + 1.5
        if trend is not None:
            ls = np.log10(np.maximum(np.asarray(m['snr_est'], float)[k], 1.0))
            ref = np.interp(ls, trend['log_snr'], trend['fwhm'])
            ref_scatter = np.interp(ls, trend['log_snr'], trend['scatter'])
        else:
            ref, ref_scatter = fwhm_psf, scatter
        s_size = (f['fwhm'] - ref) / np.hypot(f['fwhm_err'], ref_scatter)
        wide = measured & (s_size > PSF_EXT_NSIGMA)
        sharp = measured & ~wide & (-s_size > PSF_EXT_NSIGMA)
    m['fwhm_fit'][k[measured]] = f['fwhm'][measured]
    m['fwhm_fit_err'][k[measured]] = f['fwhm_err'][measured]
    m['ext_sig_size'] = np.full(n, np.nan)
    m['ext_sig_size'][k[measured]] = s_size[measured]
    if locus is not None:
        conc, cerr = _trusted_concentration(m, k)
        with np.errstate(invalid='ignore', divide='ignore'):
            s_conc = (locus['conc'] - conc) / np.hypot(np.nan_to_num(cerr, nan=np.inf),
                                                       locus['sigma'])
        diffuse = np.isfinite(s_conc) & (s_conc > CONC_EXT_NSIGMA) & ~sharp
        # More concentrated than any star by the same margin: 2-pixel cosmic-ray
        # / hot-pixel pairs that the width fit can't pin down (1020 F062: c~2.8
        # vs a 1.1 locus). Only where the width doesn't say 'wide'.
        spike = np.isfinite(s_conc) & (-s_conc > 2 * CONC_EXT_NSIGMA) & ~wide
        sharp = sharp | spike
        diffuse &= ~spike
        m['ext_sig_conc'] = np.full(n, np.nan)
        m['ext_sig_conc'][k] = s_conc
        wide = wide | diffuse
        with np.errstate(invalid='ignore'):
            score = np.fmax(s_size / PSF_EXT_NSIGMA, s_conc / CONC_EXT_NSIGMA)
        m['ext_score'] = np.full(n, np.nan)
        m['ext_score'][k] = score
        # 'unmeasured' only matters when neither test could say anything.
        unmeasured = ~measured & ~np.isfinite(s_conc)
    else:
        unmeasured = ~measured
    if guards and len(k):
        # 2-pixel cosmic rays / hot-pixel pairs that neither test pinned down
        # (masked core, no locus in crowded fields): LMC and 1020 catalogs
        # carried them as points, and they were most 'transients'.
        t2 = top2_fraction(data_sub, *_xy(m[k]).T)
        m['top2_frac'] = np.full(n, np.nan)
        m['top2_frac'][k] = t2
        with np.errstate(invalid='ignore'):
            sharp = sharp | (t2 > TOP2_MAX_FRAC)
        wide = wide & ~sharp
        unmeasured = unmeasured & ~sharp
    m['psf_flag'][k[unmeasured]] = 'unmeasured'
    m['psf_flag'][k[sharp]] = 'too_sharp'
    cls[k] = np.where(wide, 'extended', np.where(sharp, 'artifact', 'point'))
    m['class'] = cls
    m['is_point'] = cls == 'point'
    m.meta['fwhm_psf'], m.meta['fwhm_psf_scatter'] = fwhm_psf, scatter
    if trend is not None:
        m.meta['fwhm_psf_trend'] = {k_: np.asarray(v).tolist() for k_, v in trend.items()}
    if locus is not None:
        m.meta['locus_conc'], m.meta['locus_conc_sigma'] = locus['conc'], locus['sigma']
        m.meta['n_locus_stars'] = locus['n']
    return m


def consolidate_shredded(merged, src_e, segm_e, data_sub, bad, err, fwhm):
    """Fix E4: a galaxy the pass-1 deblender split into several pieces.

    When every pass-1 row inside one pass-2 (not deblended) segment is
    'extended' and there are at least two, replace them with that pass-2
    source, so the galaxy is photometered once on its whole segment instead
    of as fragments (~5% of extended rows on 1020 WFI04 F158). A star on top
    of a galaxy keeps its own row: mixed parents are left alone.
    """
    if segm_e is None or len(merged) == 0 or len(src_e) == 0:
        return merged, 0
    se = segm_e.data if hasattr(segm_e, 'data') else segm_e
    ny, nx = se.shape
    x, y = _xy(merged).T
    ok = np.isfinite(x) & np.isfinite(y)
    xi = np.clip(np.round(np.where(ok, x, 0)).astype(int), 0, nx - 1)
    yi = np.clip(np.round(np.where(ok, y, 0)).astype(int), 0, ny - 1)
    parent = np.where(ok & (np.asarray(merged['detected_in']) == 'pt'), se[yi, xi], 0)
    cls = np.asarray(merged['class']).astype(str)
    labels, counts = np.unique(parent[parent > 0], return_counts=True)
    labels = labels[counts >= 2]
    shred = [p for p in labels if np.all(cls[parent == p] == 'extended')]
    if not shred:
        return merged, 0
    # A parent whose centroid was > MATCH_RADIUS_PIX from every fragment is
    # already an 'ext' row: drop its fragments, don't add it twice.
    have = np.asarray(merged['label'])[np.asarray(merged['detected_in']) == 'ext']
    par = src_e[np.isin(np.asarray(src_e['label']), np.setdiff1d(shred, have))]
    keep = ~np.isin(parent, shred)
    if len(par) == 0:
        return merged[keep], int((~keep).sum())
    common = [c for c in merged.colnames if c in par.colnames]
    par = par[common]
    par['detected_in'] = np.array(['ext'] * len(par), dtype=merged['detected_in'].dtype)
    par = compute_morphology(par, data_sub, bad, fwhm_pix=fwhm, err=err)
    par['class'] = np.array(['extended'] * len(par), dtype=merged['class'].dtype)
    par['is_point'] = np.zeros(len(par), bool)
    par['snr_est'] = _snr_column(par)
    # Scores: the strongest child's (the parent is at least as extended).
    for c in ('ext_score', 'ext_sig_conc', 'ext_sig_size'):
        if c in merged.colnames:
            v = np.asarray(merged[c], float)
            par[c] = [np.nanmax(v[parent == p]) if np.isfinite(v[parent == p]).any() else np.nan
                      for p in np.asarray(par['label'])]
    # Same columns as merged, so vstack doesn't turn anything masked.
    for c in merged.colnames:
        if c not in par.colnames:
            kind = merged[c].dtype.kind
            fill = {'f': np.nan, 'U': '', 'S': b'', 'b': False}.get(kind, -1)
            par[c] = np.full(len(par), fill, dtype=merged[c].dtype)
    out = vstack([merged[keep], par[merged.colnames]], metadata_conflicts='silent')
    out.meta = merged.meta
    return out, int((~keep).sum())


def galaxy_seeds(merged, stars, locus):
    """Fix E3: indices into `stars` of unsaturated bright-star seeds whose
    matched row is less concentrated than the stellar locus by more than
    CONC_EXT_NSIGMA x (concentration_err (+) locus sigma): galaxy cores.
    Deep exposures make BS_PEAK_NSIGMA x rms a modest surface brightness,
    so bright galaxy cores reach it (112 of them on 1020 WFI04 F158)."""
    if stars is None or len(stars) == 0 or locus is None or 'bright_star_id' not in merged.colnames:
        return np.array([], dtype=int)
    row = (np.asarray(merged['bs_flag']) == 'bright_star') & (np.asarray(merged['detected_in']) != 'bright')
    j = np.asarray(merged['bright_star_id'])[row]
    conc, cerr = _trusted_concentration(merged, row)
    with np.errstate(invalid='ignore', divide='ignore'):
        s = (locus['conc'] - conc) / np.hypot(np.nan_to_num(cerr, nan=np.inf), locus['sigma'])
    unsat = np.asarray(stars['n_sat_pix'])[j] == 0
    return np.unique(j[unsat & np.isfinite(s) & (s > CONC_EXT_NSIGMA)])


def window_moment_size(data_sub, bad, x, y, sigma_w=None, half=None, n_iter=3):
    """Fix F1: sqrt(a*b) (px) of the Gaussian-weighted second moments in a
    WIN_BIG_SIGMA window, not deconvolved. Wide enough to see a galaxy's
    envelope; for stars it is flat with flux (0.01 px scatter on 1031 F158)
    because the window, not the noise, sets the weights. NaN off the image."""
    sigma_w = WIN_BIG_SIGMA if sigma_w is None else sigma_w
    half = WIN_BIG_HALF if half is None else half
    ny, nx = data_sub.shape
    out = np.full(len(x), np.nan)
    yy0, xx0 = np.mgrid[-half:half + 1, -half:half + 1]
    for k, (xc, yc) in enumerate(zip(x, y)):
        if not (np.isfinite(xc) and np.isfinite(yc)):
            continue
        xi, yi = int(round(xc)), int(round(yc))
        if xi - half < 0 or yi - half < 0 or xi + half >= nx or yi + half >= ny:
            continue
        cut = data_sub[yi - half:yi + half + 1, xi - half:xi + half + 1]
        good = np.isfinite(cut) & ~bad[yi - half:yi + half + 1, xi - half:xi + half + 1]
        img = np.where(good, cut, 0.0)
        cx, cy, s = xc - xi, yc - yi, 0.0
        for _ in range(n_iter):
            w = np.exp(-((xx0 - cx) ** 2 + (yy0 - cy) ** 2) / (2 * sigma_w ** 2)) * good
            s = (w * img).sum()
            if s <= 0:
                break
            cx, cy = (w * img * xx0).sum() / s, (w * img * yy0).sum() / s
        if s <= 0:
            continue
        dx, dy = xx0 - cx, yy0 - cy
        qxx, qyy, qxy = [(w * img * v).sum() / s for v in (dx * dx, dy * dy, dx * dy)]
        det = qxx * qyy - qxy ** 2
        if det > 0:
            out[k] = det ** 0.25
    return out


def segment_shape(data_sub, bad, seg, sl, label, fwhm, sig_s, pad=4):
    """Fix F3/F4: shape of one source on its own segment (`seg` = label map,
    `sl` = its find_objects slices). Returns dict(area, edge, masked_ring,
    n_peaks, n_point_peaks, peak_offset, peak_snr, gini, r90), or None if the
    label is not in `seg`.

    n_peaks counts local maxima of the PSF-smoothed image that stand out from
    the saddle to the brightest one by > 5 sig_s and 20%; a peak whose raw
    pixel is > 4x the mean of its r=2-3 px ring is point-like. peak_offset is
    the brightest point's distance from the light centroid in units of the
    segment's equivalent radius."""
    from scipy import ndimage as ndi
    ny, nx = data_sub.shape
    if not (0 < label <= len(sl)) or sl[label - 1] is None:
        return None
    sy, sx = sl[label - 1]
    y0, y1 = max(sy.start - pad, 0), min(sy.stop + pad, ny)
    x0, x1 = max(sx.start - pad, 0), min(sx.stop + pad, nx)
    m = seg[y0:y1, x0:x1] == label
    b = bad[y0:y1, x0:x1]
    c = np.where(b | ~np.isfinite(data_sub[y0:y1, x0:x1]), 0.0, data_sub[y0:y1, x0:x1].astype(float))
    area = int(m.sum())
    ring = ndi.binary_dilation(m, iterations=3) & ~m
    out = dict(area=area, masked_ring=float(b[ring].mean()) if ring.any() else np.nan,
               edge=bool(sy.start < EXT_EDGE_PIX or sx.start < EXT_EDGE_PIX
                         or sy.stop > ny - EXT_EDGE_PIX or sx.stop > nx - EXT_EDGE_PIX),
               n_peaks=0, n_point_peaks=0, peak_offset=np.nan, peak_snr=np.nan,
               gini=np.nan, r90=np.nan)
    w = np.clip(np.where(m, c, 0.0), 0, None)
    if area == 0 or w.sum() <= 0:
        return out
    yy, xx = np.mgrid[0:y1 - y0, 0:x1 - x0]
    xc, yc = (w * xx).sum() / w.sum(), (w * yy).sum() / w.sum()
    sm = ndi.gaussian_filter(c, fwhm / 2.3548)
    py, px = np.unravel_index(np.argmax(np.where(m, sm, -np.inf)), sm.shape)
    out['peak_offset'] = float(np.hypot(px - xc, py - yc) / np.sqrt(area / np.pi))
    out['peak_snr'] = float(sm[py, px] / sig_s)
    size = int(2 * round(fwhm)) + 1
    npk, npt = 1, 0
    for qy, qx in np.argwhere((sm == ndi.maximum_filter(sm, size=size)) & m & (sm > 5 * sig_s)):
        d = np.hypot(qy - py, qx - px)
        if d < 2 * fwhm:
            continue
        t = np.linspace(0, 1, int(np.ceil(2 * d)) + 2)
        prom = sm[qy, qx] - ndi.map_coordinates(sm, [py + t * (qy - py), px + t * (qx - px)], order=1).min()
        if prom > 5 * sig_s and prom > 0.2 * sm[qy, qx]:
            npk += 1
            r = np.hypot(yy - qy, xx - qx)
            rng = c[(r >= 2) & (r <= 3)]
            if rng.size and rng.mean() > 0 and c[qy, qx] > 4 * rng.mean():
                npt += 1
    out['n_peaks'], out['n_point_peaks'] = npk, npt
    f = np.sort(np.abs(c[m]))
    if f.size > 2 and f.mean() > 0:
        out['gini'] = float(((2 * np.arange(1, f.size + 1) - f.size - 1) * f).sum()
                            / (f.mean() * f.size * (f.size - 1)))
    rr = np.hypot(xx - px, yy - py)[m]
    o = np.argsort(rr)
    cw = np.cumsum(w[m][o])
    out['r90'] = float(rr[o][min(np.searchsorted(cw, 0.9 * cw[-1]), len(o) - 1)])
    return out


def _pix_gauss_img(n, xs, ys, fl, s):
    """Sum of pixel-integrated circular Gaussians (sigma s) on an n x n grid."""
    e = np.arange(n) - 0.5
    gx = np.stack([_pix_gauss_1d(e, np.array([x]), np.array([s]))[0][0] for x in xs])
    gy = np.stack([_pix_gauss_1d(e, np.array([y]), np.array([s]))[0][0] for y in ys])
    return np.einsum('k,ky,kx->yx', np.asarray(fl, float), gy, gx)


def pair_test(data_sub, err, bad, x, y, fwhm, half=7):
    """Fix F2: reduced chi2 of one smooth elliptical Gaussian vs two PSFs
    (pixel-integrated Gaussians of the measured width) on a (2*half+1)^2 box.
    Returns dict(chi_ext, chi_pair, sep, ratio) or None off the image."""
    from scipy.optimize import least_squares
    from scipy import ndimage as ndi
    ny, nx = data_sub.shape
    xi, yi = int(round(x)), int(round(y))
    if not (half <= xi < nx - half and half <= yi < ny - half):
        return None
    sl = (slice(yi - half, yi + half + 1), slice(xi - half, xi + half + 1))
    st = data_sub[sl].astype(float)
    w = ~bad[sl] & np.isfinite(st)
    e = err[sl].astype(float)
    e = np.where(np.isfinite(e) & (e > 0), e, np.nanmedian(e[e > 0]) if np.any(e > 0) else 1.0)
    if w.sum() < 20:
        return None
    n, s = 2 * half + 1, fwhm / 2.3548
    st = np.where(w, st, 0.0)
    pk = np.unravel_index(np.argmax(np.where(w, ndi.gaussian_filter(st, s), -np.inf)), st.shape)
    yy, xx = np.mgrid[0:n, 0:n]

    def fit(fun, x0, lo, hi):
        lo, hi = np.asarray(lo, float), np.asarray(hi, float)
        x0 = np.clip(np.nan_to_num(np.asarray(x0, float)),
                     np.where(np.isfinite(lo), lo + 1e-6, lo), np.where(np.isfinite(hi), hi - 1e-6, hi))
        return least_squares(fun, x0, bounds=(lo, hi))

    def ell(p):
        a, x0, y0, sx, sy, th, b = p
        u = (xx - x0) * np.cos(th) + (yy - y0) * np.sin(th)
        v = -(xx - x0) * np.sin(th) + (yy - y0) * np.cos(th)
        return a * np.exp(-0.5 * ((u / sx) ** 2 + (v / sy) ** 2)) + b
    p1 = fit(lambda p: ((ell(p) - st) / e)[w], [st[pk], pk[1], pk[0], 1.5 * s, 1.2 * s, 0.0, 0.0],
             [0, 0, 0, 0.3, 0.3, -np.pi, -np.inf], [np.inf, n - 1, n - 1, n, n, np.pi, np.inf])
    one = lambda p: ((_pix_gauss_img(n, [p[1]], [p[2]], [p[0]], s) + p[3] - st) / e)[w]
    q = fit(one, [max(st[w].sum(), 1e-9), pk[1], pk[0], 0.0],
            [0, 0, 0, -np.inf], [np.inf, n - 1, n - 1, np.inf]).x
    res = st - _pix_gauss_img(n, [q[1]], [q[2]], [q[0]], s) - q[3]
    ry, rx = np.unravel_index(np.argmax(np.where(w, ndi.gaussian_filter(res, s), -np.inf)), res.shape)
    two = lambda p: ((_pix_gauss_img(n, [p[1], p[4]], [p[2], p[5]], [p[0], p[3]], s) + p[6] - st) / e)[w]
    p2 = fit(two, [0.7 * q[0], q[1], q[2], max(res[ry, rx], 0) * 2 * np.pi * s * s, rx, ry, q[3]],
             [0, 0, 0, 0, 0, 0, -np.inf], [np.inf, n - 1, n - 1, np.inf, n - 1, n - 1, np.inf])
    dof = max(int(w.sum()) - 7, 1)
    f = p2.x
    return dict(chi_ext=2 * p1.cost / dof, chi_pair=2 * p2.cost / dof,
                sep=float(np.hypot(f[1] - f[4], f[2] - f[5])),
                ratio=float(min(f[0], f[3]) / max(f[0], f[3], 1e-12)))


def screen_extended(merged, segm_p, segm_e, data_sub, err, bad, fwhm, rms):
    """Fix F: re-examine every 'extended' row (see the Fix F notes at the top).

    Adds columns win_big (px), win_big_excess (fraction above the stellar
    locus) and ext_flag, and may change class ('point' with psf_flag
    'size_locus' / 'pair', or 'artifact' with psf_flag 'star_fan', 'streak',
    'masked_border', 'no_core'). Rows kept extended but flagged carry ext_flag
    'edge', 'multi', 'star_blend' or 'masked'. Returns (merged, dict of counts).
    """
    from scipy import ndimage as ndi
    m = merged.copy()
    n = len(m)
    cls = np.asarray(m['class']).astype('U16')
    psf_flag = (np.asarray(m['psf_flag']).astype('U16') if 'psf_flag' in m.colnames
                else np.full(n, '', dtype='U16'))
    ext_flag = np.full(n, '', dtype='U16')
    x, y = _xy(m).T
    snr = np.asarray(m['snr_est'], float) if 'snr_est' in m.colnames else _snr_column(m)
    bs = np.asarray(m['bs_flag']).astype(str) if 'bs_flag' in m.colnames else np.full(n, '')
    din = np.asarray(m['detected_in']).astype(str)
    counts = {}

    # F1: stellar locus of the large-window size, from this SCA's points.
    star = (cls == 'point') & (snr >= PSF_SNR_MIN) & np.isin(bs, ('', 'bright_star', 'bs_neighbour'))
    if 'core_bad_frac' in m.colnames:
        star &= np.asarray(m['core_bad_frac'], float) < CONC_MAX_CORE_BAD
    ext = np.flatnonzero(cls == 'extended')
    win = np.full(n, np.nan)
    todo = np.flatnonzero(star | (cls == 'extended'))
    win[todo] = window_moment_size(data_sub, bad, x[todo], y[todo])
    ws = win[star & np.isfinite(win)]
    locus = float(np.median(ws)) if len(ws) >= PSF_MIN_STARS else np.nan
    excess = win / locus - 1 if np.isfinite(locus) else np.full(n, np.nan)
    m['win_big'] = win
    m['win_big_excess'] = excess
    m.meta['win_big_locus'] = locus
    m.meta['win_big_locus_scatter'] = (float(1.4826 * np.median(np.abs(ws - locus)))
                                       if np.isfinite(locus) else np.nan)
    with np.errstate(invalid='ignore'):
        small = ext[excess[ext] < EXT_SIZE_MIN_FRAC]
    cls[small] = 'point'
    psf_flag[small] = 'size_locus'
    counts['size_locus'] = len(small)

    # F2-F4 on each remaining extended row's own segment.
    maps = {}
    for key, sg in (('pt', segm_p), ('ext', segm_e)):
        if sg is not None:
            a = np.asarray(getattr(sg, 'data', sg))
            maps[key] = (a, ndi.find_objects(a))
    sig_s = rms / (2 * np.sqrt(np.pi) * fwhm / 2.3548)   # noise of the PSF-smoothed image
    lab = np.asarray(m['label']).astype(int)
    for i in np.flatnonzero(cls == 'extended'):
        key = 'pt' if din[i] == 'pt' else 'ext'
        if key not in maps:
            continue
        sh = segment_shape(data_sub, bad, *maps[key], lab[i], fwhm, sig_s)
        if sh is None:
            continue
        e_ = float(np.asarray(getattr(m['ellipticity'], 'value', m['ellipticity']))[i]) \
            if 'ellipticity' in m.colnames else np.nan
        reason = ''
        if sh['r90'] <= PAIR_MAX_R90 and sh['peak_snr'] >= PAIR_SNR_MIN:
            pt = pair_test(data_sub, err, bad, x[i], y[i], fwhm)
            if (pt and pt['chi_ext'] > PAIR_CHI_MIN and pt['chi_pair'] < PAIR_CHI_RATIO * pt['chi_ext']
                    and pt['sep'] >= PAIR_MIN_SEP and pt['ratio'] >= PAIR_MIN_RATIO):
                cls[i], psf_flag[i] = 'point', 'pair'
                counts['pair'] = counts.get('pair', 0) + 1
                continue
        if sh['n_peaks'] >= EXT_FAN_NPEAKS and sh['peak_offset'] > EXT_FAN_OFFSET:
            reason = 'star_fan'
        elif e_ >= EXT_STREAK_ELLIP and (sh['gini'] < 0.4 or sh['peak_offset'] > 0.5):
            reason = 'streak'
        elif sh['masked_ring'] > EXT_MASKED_RING_ARC or (
                sh['masked_ring'] > EXT_MASKED_RING_MAX and sh['peak_offset'] > EXT_MULTI_OFFSET):
            reason = 'masked_border'
        elif (sh['area'] >= EXT_NOCORE_MIN_AREA and sh['gini'] < EXT_NOCORE_GINI
              and sh['peak_offset'] > EXT_NOCORE_OFFSET):
            reason = 'no_core'
        if reason:
            cls[i], psf_flag[i] = 'artifact', reason
            counts[reason] = counts.get(reason, 0) + 1
            continue
        if sh['edge']:
            ext_flag[i] = 'edge'
        elif sh['n_peaks'] >= 2 and sh['peak_offset'] > EXT_MULTI_OFFSET:
            ext_flag[i] = 'multi'
        elif sh['n_point_peaks'] >= 1:
            ext_flag[i] = 'star_blend'
        elif sh['masked_ring'] > EXT_MASKED_RING_MAX:
            ext_flag[i] = 'masked'
        if ext_flag[i]:
            counts[ext_flag[i]] = counts.get(ext_flag[i], 0) + 1
    m['class'] = cls
    m['is_point'] = cls == 'point'
    m['psf_flag'] = psf_flag
    m['ext_flag'] = ext_flag
    return m, counts


def spike_ray_test(data_sub, bad, sx, sy, x, y, gap, r_core):
    """Fix G2: is (x, y) on a diffraction spike of the star at (sx, sy)?

    Samples the ray from the star through the source, SPIKE_LEN px on each
    side beyond `gap` (the source's own light) and outside the star's core,
    in 1 px strips at 0 and +-1 px across the ray, against strips
    SPIKE_OFF_PIX px to either side at the same radii (so the star's halo
    cancels). Returns dict(nsig_in, nsig_out, nsig: median excess on the ray
    in sigma, inner side / outer side / both; level: that excess (image
    units); contrast: the source's 3x3 mean above the off-ray level, over
    `level`), NaN where a side has too few clean pixels."""
    ny, nx = data_sub.shape
    out = dict(nsig_in=np.nan, nsig_out=np.nan, nsig=np.nan, level=np.nan, contrast=np.nan)
    d = np.hypot(x - sx, y - sy)
    if not d > 0:
        return out
    c, s = (x - sx) / d, (y - sy) / d
    step = np.arange(gap, gap + SPIKE_LEN, dtype=float)

    def sample(t, u):
        t, u = np.meshgrid(t, np.asarray(u, float))
        xi = np.round(sx + t * c - u * s).astype(int).ravel()
        yi = np.round(sy + t * s + u * c).astype(int).ravel()
        ok = (xi >= 0) & (xi < nx) & (yi >= 0) & (yi < ny)
        v = data_sub[yi[ok], xi[ok]]
        return v[~bad[yi[ok], xi[ok]] & np.isfinite(v)]

    off_u = np.concatenate([np.asarray(SPIKE_OFF_PIX), -np.asarray(SPIKE_OFF_PIX)])
    on_all, off_all = [], []
    for key, t in (('nsig_in', d - step), ('nsig_out', d + step)):
        t = t[t > r_core + 2]
        on, off = sample(t, (-1, 0, 1)), sample(t, off_u)
        if min(len(on), len(off)) < SPIKE_MIN_SAMPLES:
            continue
        on_all.append(on)
        off_all.append(off)
        out[key] = _median_excess_nsig(on, off)
    if len(on_all) == 2:
        on, off = np.concatenate(on_all), np.concatenate(off_all)
        out['nsig'] = _median_excess_nsig(on, off)
        out['level'] = float(np.median(on) - np.median(off))
        xi, yi = int(round(x)), int(round(y))
        core = data_sub[max(yi - 1, 0):yi + 2, max(xi - 1, 0):xi + 2]
        core = core[~bad[max(yi - 1, 0):yi + 2, max(xi - 1, 0):xi + 2] & np.isfinite(core)]
        if core.size and out['level'] > 0:
            out['contrast'] = float((core.mean() - np.median(off)) / out['level'])
    return out


def _median_excess_nsig(on, off):
    """(median(on) - median(off)) in units of its error (pixel scatter from
    the MAD of `off`, error of a median = 1.2533 sigma / sqrt(n))."""
    mo = np.median(off)
    sig = 1.4826 * np.median(np.abs(off - mo))
    if not sig > 0:
        return np.nan
    return float((np.median(on) - mo) / (1.2533 * sig * np.hypot(1 / np.sqrt(len(on)),
                                                              1 / np.sqrt(len(off)))))


def screen_context(merged, segm_e, stars, data_sub, bad):
    """Fix G: re-examine every 'extended' row against its surroundings (see
    the Fix G notes at the top). G2 (spikes) runs first.

    May change class to 'artifact' (psf_flag 'spike_ray') or set ext_flag
    'on_spike' / 'fragment'. Returns (merged, dict of counts)."""
    from scipy.spatial import cKDTree
    m = merged.copy()
    n = len(m)
    counts = {}
    if n == 0:
        return m, counts
    cls = np.asarray(m['class']).astype('U16')
    psf_flag = (np.asarray(m['psf_flag']).astype('U16') if 'psf_flag' in m.colnames
                else np.full(n, '', dtype='U16'))
    ef = (np.asarray(m['ext_flag']).astype('U16') if 'ext_flag' in m.colnames
          else np.full(n, '', dtype='U16'))
    din = np.asarray(m['detected_in']).astype(str)
    x, y = _xy(m).T
    ok = np.isfinite(x) & np.isfinite(y)

    # G2: spikes. Each extended row against every bright star that reaches it.
    ext = np.flatnonzero((cls == 'extended') & ok)
    if stars is not None and len(stars) and len(ext):
        a = (np.asarray(m['semimajor_axis'], float) if 'semimajor_axis' in m.colnames
             else np.full(n, np.nan))
        gap = np.clip(np.nan_to_num(SPIKE_GAP[0] * a, nan=0.0), *SPIKE_GAP[1:])
        tree = cKDTree(np.column_stack([x[ext], y[ext]]))
        sx, sy = np.asarray(stars['x'], float), np.asarray(stars['y'], float)
        rh, rc = np.asarray(stars['r_halo'], float), np.asarray(stars['r_core'], float)
        hit, on_spike = np.zeros(n, bool), np.zeros(n, bool)
        for k in range(len(stars)):
            for j in tree.query_ball_point([sx[k], sy[k]], SPIKE_REACH * rh[k]):
                i = ext[j]
                if hit[i] or np.hypot(x[i] - sx[k], y[i] - sy[k]) <= rc[k] + gap[i]:
                    continue
                t = spike_ray_test(data_sub, bad, sx[k], sy[k], x[i], y[i], gap[i], rc[k])
                if (t['nsig_in'] > SPIKE_SIDE_NSIG and t['nsig_out'] > SPIKE_SIDE_NSIG
                        and t['nsig'] > SPIKE_NSIG):
                    if t['contrast'] > SPIKE_MAX_CONTRAST:
                        on_spike[i] = True
                    else:
                        hit[i] = True
        on_spike &= ~hit & (ef == '')
        cls[hit], psf_flag[hit] = 'artifact', 'spike_ray'
        ef[on_spike] = 'on_spike'
        counts['spike_ray'] = int(hit.sum())
        counts['on_spike'] = int(on_spike.sum())

    # G1: pieces of a pass-2 segment that already has its own extended row
    # (merge_passes keeps a pass-2 row only when no pass-1 row sits within
    # MATCH_RADIUS_PIX of its centroid). 'edge' / 'multi' rows stay as they
    # are: the zoo already skips them, and a 'multi' parent is several objects.
    if segm_e is not None:
        se = np.asarray(getattr(segm_e, 'data', segm_e))
        ny, nx = se.shape
        xi = np.clip(np.round(np.where(ok, x, 0)).astype(int), 0, nx - 1)
        yi = np.clip(np.round(np.where(ok, y, 0)).astype(int), 0, ny - 1)
        whole = (din == 'ext') & (cls == 'extended') & (ef != 'multi')
        piece = (ok & (cls == 'extended') & (din == 'pt') & ~np.isin(ef, ('edge', 'multi'))
                 & np.isin(se[yi, xi], np.asarray(m['label'])[whole].astype(int))
                 & (se[yi, xi] > 0))
        ef[piece] = 'fragment'
        counts['fragment'] = int(piece.sum())
    m['class'] = cls
    m['is_point'] = cls == 'point'
    m['psf_flag'] = psf_flag
    m['ext_flag'] = ef
    return m, counts


def diagnose_bright(merged, stars=None, top=15):
    """STEP 0 diagnostic. Prints why the brightest sources were classified
    as they were. Read-only: does not modify `merged`."""
    snr = _snr_column(merged)
    order = np.argsort(-snr)[:top]
    cols = ['class', 'ellipticity', 'compactness', 'concentration']
    has_win = 'fwhm_win_pix' in merged.colnames
    has_bs  = 'bs_flag' in merged.colnames
    print(f"\n[diag] top {top} sources by SNR "
          f"(fwhm_win_pix {'PRESENT' if has_win else 'ABSENT'})")
    print(f"[diag] cuts from meta: ellip<={merged.meta.get('ellip_cut_max')} "
          f"compact<={merged.meta.get('compact_cut_max')} "
          f"conc>={merged.meta.get('concentr_cut_min')}")
    for i in order:
        parts = [f"snr={snr[i]:9.1f}"]
        for c in cols:
            if c in merged.colnames:
                v = merged[c][i]
                parts.append(f"{c}={v}" if isinstance(v, str) else f"{c}={float(v):7.3f}")
        if has_win:
            parts.append(f"fwhm_win={float(merged['fwhm_win_pix'][i]):6.3f}")
        if has_bs:
            parts.append(f"bs={merged['bs_flag'][i]!r}")
        print("[diag]  " + "  ".join(parts))
    if stars is not None and len(stars) > 0:
        print(f"[diag] {len(stars)} bright-star seeds; "
              f"r_halo {float(np.min(stars['r_halo'])):.0f}-"
              f"{float(np.max(stars['r_halo'])):.0f} px; "
              f"r_core {float(np.min(stars['r_core'])):.0f}-"
              f"{float(np.max(stars['r_core'])):.0f} px")
    else:
        print("[diag] NO bright-star seeds found")


def diagnose_misclassified(merged, snr_min=30.0, top=25):
    """Find sources classified 'extended' that look point-like by the
    flux-independent windowed width. These are the Step 1 target population.
    Read-only."""
    snr = _snr_column(merged)
    cl  = np.asarray(merged['class'])
    e   = np.asarray(merged['ellipticity'], float)
    c   = np.asarray(merged['compactness'], float)
    w   = (np.asarray(merged['fwhm_win_pix'], float)
           if 'fwhm_win_pix' in merged.colnames
           else np.full(len(merged), np.nan))
    bs  = (np.asarray(merged['bs_flag']).astype(str)
           if 'bs_flag' in merged.colnames else np.array([''] * len(merged)))

    print(f"\n[diag2] fwhm_win_pix: {int(np.isfinite(w).sum())}/{len(w)} finite "
          f"({100.0 * np.isfinite(w).mean():.1f}%)")
    fin_w = w[np.isfinite(w)]
    if fin_w.size:
        print(f"[diag2] fwhm_win median={np.median(fin_w):.3f} "
              f"p10={np.percentile(fin_w, 10):.3f} "
              f"p90={np.percentile(fin_w, 90):.3f}")

    # Flux-dependence of moment compactness, in SNR bins.
    print("[diag2] moment compactness vs SNR (all sources):")
    for lo, hi in [(8, 20), (20, 50), (50, 100), (100, 200),
                   (200, 500), (500, 1e9)]:
        m = (snr >= lo) & (snr < hi) & np.isfinite(c)
        if m.sum() < 5:
            continue
        mw = m & np.isfinite(w)
        print(f"[diag2]   SNR {lo:>4}-{hi:<6.0f} N={m.sum():>6} "
              f"median_moment={np.median(c[m]):6.3f}"
              + (f"  median_win={np.median(w[mw]):6.3f}" if mw.sum() >= 5 else ""))

    # The target set: extended, bright, unprotected, but narrow.
    cand = ((cl == 'extended') & (snr >= snr_min) & (bs == '')
            & np.isfinite(w))
    print(f"\n[diag2] TARGET SET: 'extended', SNR>={snr_min}, no bs_flag, "
          f"finite fwhm_win: N={int(cand.sum())}")
    idx = np.flatnonzero(cand)
    for i in idx[np.argsort(-snr[idx])][:top]:
        print(f"[diag2]  snr={snr[i]:8.1f} ellip={e[i]:6.3f} "
              f"moment_c={c[i]:7.3f} fwhm_win={w[i]:6.3f}")

    # How many of the target set would ellipticity alone still reject?
    if cand.any():
        print(f"[diag2] of target set, {int((e[cand] > 0.30).sum())} still fail "
              f"ellip<=0.30 (these stay extended regardless of Step 1)")

    # Guard against over-flagging by the bright-star halos.
    for tag in ('bright_star', 'bs_halo', 'bs_spike', 'bs_neighbour'):
        print(f"[diag2] bs_flag={tag}: {int((bs == tag).sum())}")
    if 'detected_in' in merged.colnames:
        print(f"[diag2] extended detected_in='ext': "
              f"{int(((cl == 'extended') & (np.asarray(merged['detected_in']).astype(str) == 'ext')).sum())}")



def detect_and_classify(bkgd, err, dq, *, bright_stars=True, measure_fwhm=True,
                        windowed=True, locus=True, screen=True, context=True, crowded=False,
                        stage=None):
    """Two-pass detection + classification, with Fixes B-E.

    Starts from the FWHM_POINT_PIX module value and restores it on return,
    so photometer_points keeps the configured aperture/annulus radii (and
    the batch's STPSF aperture-correction cache stays valid) whatever width
    was measured. All off = the original detect/merge/morphology/
    classify sequence. `stage(name)` returns a timing context manager.
    `locus` (Fix E) needs `measure_fwhm`; `screen` (Fix F) needs `locus`;
    `context` (Fix G) needs `screen`. `crowded`: Fix H2 (needs `measure_fwhm`)
    and H3 (bkgd['crowd_level'] from build_masks_and_background(crowded=True)).

    Returns dict(merged, segm_p, segm_e, n_p, n_e, stars, fwhm_psf,
    fwhm_psf_scatter, n_psf_stars, fwhm_iterations, fwhm_detect,
    locus_conc, locus_conc_sigma, n_locus_stars, n_galaxy_seeds).
    """
    from contextlib import nullcontext
    global FWHM_POINT_PIX
    stage = stage or (lambda name: nullcontext())
    data_sub, bad = bkgd['data_sub'], bkgd['full_bad']
    fwhm0 = FWHM_POINT_PIX

    with stage('detect'):
        src_p, segm_p = detect_point_pass(bkgd, err)
        src_e, segm_e = detect_extended_pass(bkgd, err)

    stars = None
    if bright_stars:
        with stage('bright_stars'):
            stars = find_bright_stars(data_sub, dq, bkgd['rms_med'],
                                      hot_mask=bkgd.get('hot_mask'),
                                      peak_scale=bkgd.get('bs_peak_scale'),
                                      adaptive=locus and measure_fwhm,
                                      crowd_level=bkgd.get('crowd_level') if crowded else None)

    # --- D1 (diagnostic, read-only) ---
    if stars is not None:
        print("\n[D1] seed table columns:", list(stars.colnames))
        print(f"[D1] n_seeds = {len(stars)}")
        for _c in ('n_sat_pix', 'n_seed_pix', 'r_core', 'r_halo'):
            if _c not in stars.colnames:
                print(f"[D1] {_c}: COLUMN ABSENT")
                continue
            _v = np.asarray(stars[_c], float)
            print(f"[D1] {_c}: min={_v.min():.0f} p50={np.percentile(_v,50):.0f} "
                  f"p90={np.percentile(_v,90):.0f} p99={np.percentile(_v,99):.0f} "
                  f"max={_v.max():.0f}")
        if 'n_sat_pix' in stars.colnames:
            _s = np.asarray(stars['n_sat_pix'], float)
            for _t in (0, 1, 5, 20, 50, 100, 500):
                print(f"[D1] n_sat_pix > {_t:>4}: {int((_s > _t).sum())} seeds")
        # Total halo area vs detector area (are we covering the whole SCA?)
        _rh = np.asarray(stars['r_halo'], float)
        _npix = float(data_sub.size)
        print(f"[D1] sum(pi*r_halo^2)/detector_area = "
              f"{(np.pi * (_rh ** 2)).sum() / _npix:.2f}  (overlaps counted twice)")
        print(f"[D1] same for spike zone (x{BS_SPIKE_FACTOR}): "
              f"{(np.pi * ((BS_SPIKE_FACTOR * _rh) ** 2)).sum() / _npix:.2f}")

    use_locus = locus and measure_fwhm

    def _classify(src_p, fwhm, stars, loc=None):
        with stage('merge'):
            merged = merge_passes(src_p, src_e)
        with stage('morphology'):
            merged = compute_morphology(merged, data_sub, bad, fwhm_pix=fwhm,
                                        err=err if use_locus else None)
        with stage('classify'):
            merged = classify(merged)
        if bright_stars:
            with stage('bright_stars'):
                merged = nan_aware_concentration(merged)
                # With a Fix-E locus, 'compact' in a halo means inside the
                # stellar concentration locus, not the pass-1 median (which
                # galaxies dominate at high latitude).
                conc_min = (loc['conc'] - CONC_EXT_NSIGMA * loc['sigma'] if loc
                            else merged.meta['concentr_cut_min'])
                merged = flag_bright_star_zones(
                    merged, stars, conc_min=conc_min,
                    ellip_max=merged.meta['ellip_cut_max'])
        return merged

    def _locus(merged, stars):
        """E1 + E3: the stellar locus; drop galaxy-core bright-star seeds
        and relabel the zones without them. Returns (merged, stars, loc)."""
        with stage('stellar_locus'):
            loc = stellar_locus(merged)
        if loc is None or not bright_stars:
            return merged, stars, loc
        gal = galaxy_seeds(merged, stars, loc)
        if len(gal):
            out['n_galaxy_seeds'] += len(gal)
            stars = stars[np.setdiff1d(np.arange(len(stars)), gal)]
            merged = _classify(src_p, FWHM_POINT_PIX, stars, loc)
            with stage('stellar_locus'):
                loc = stellar_locus(merged) or loc
        return merged, stars, loc

    out = dict(stars=stars, fwhm_psf=float('nan'), fwhm_psf_scatter=float('nan'),
               n_psf_stars=0, fwhm_iterations=0, fwhm_detect=fwhm0,
               locus_conc=float('nan'), locus_conc_sigma=float('nan'),
               n_locus_stars=0, n_galaxy_seeds=0, n_shredded_rows=0,
               ext_screen={}, win_big_locus=float('nan'), n_psf_trend_bins=0)
    try:
        merged = _classify(src_p, fwhm0, stars)
        if measure_fwhm:
            fwhm_used, meas, loc = fwhm0, None, None
            for it in range(1, PSF_MAX_ITER + 1):
                if use_locus:
                    merged, stars, loc = _locus(merged, stars)
                with stage('psf_fwhm'):
                    m = measure_psf_fwhm(merged, data_sub, err, bad, locus=loc,
                                         relax_chi2=use_locus)
                if m is None:
                    break
                meas = m
                out['fwhm_iterations'] = it
                if abs(m[0] - fwhm_used) < PSF_CONVERGE_PIX:
                    break
                fwhm_used = FWHM_POINT_PIX = m[0]
                with stage('psf_redetect'):
                    src_p, segm_p = detect_point_pass(bkgd, err)
                merged = _classify(src_p, fwhm_used, stars, loc)
            else:
                # Not converged: `merged` was just re-measured with apertures
                # scaled to fwhm_used, but `loc` is on the previous iteration's
                # concentration scale (1062 WFI01: locus 1.77 from 3.1 px
                # apertures vs stars at 1.33 with 1.56 px ones -> every star
                # 'extended'). Find the locus again on this `merged`.
                if use_locus:
                    merged, stars, loc = _locus(merged, stars)
            if meas is None:
                warnings.warn(f"fewer than {PSF_MIN_STARS} usable PSF stars; kept "
                              f"fwhm_pix={fwhm0:g} and the locus classifier")
            else:
                out.update(fwhm_psf=meas[0], fwhm_psf_scatter=meas[1],
                           n_psf_stars=meas[2], fwhm_detect=fwhm_used, stars=stars)
                if loc is not None:
                    out.update(locus_conc=loc['conc'], locus_conc_sigma=loc['sigma'],
                               n_locus_stars=loc['n'])
                trend = None
                if crowded:
                    with stage('psf_trend'):
                        trend = psf_width_trend(merged, data_sub, err, bad, locus=loc,
                                                relax_chi2=use_locus)
                    if trend is not None:
                        out['n_psf_trend_bins'] = len(trend['fwhm'])
                        ls, fw = trend['log_snr'], trend['fwhm']
                        print(f"[crowded] PSF width vs SNR from {trend['n']} stars in "
                              f"{len(fw)} bins: {fw[0]:.2f} px at SNR {10 ** ls[0]:.0f} to "
                              f"{fw[-1]:.2f} px at SNR {10 ** ls[-1]:.0f}")
                with stage('psf_classify'):
                    merged = classify_psf_relative(merged, data_sub, err, bad,
                                                   meas[0], meas[1], locus=loc,
                                                   guards=use_locus, trend=trend)
                if use_locus:
                    with stage('consolidate'):
                        merged, out['n_shredded_rows'] = consolidate_shredded(
                            merged, src_e, segm_e, data_sub, bad, err, fwhm_used)
                    if screen:
                        with stage('ext_screen'):
                            merged, out['ext_screen'] = screen_extended(
                                merged, segm_p, segm_e, data_sub, err, bad,
                                meas[0], bkgd['rms_med'])
                        out['win_big_locus'] = merged.meta.get('win_big_locus', float('nan'))
                        if context:
                            with stage('ext_context'):
                                merged, ctx = screen_context(merged, segm_e, stars,
                                                             data_sub, bad)
                            out['ext_screen'].update(ctx)
        if windowed:
            with stage('windowed_size'):
                merged['fwhm_win_pix'] = windowed_size(data_sub, bad, *_xy(merged).T)
    finally:
        FWHM_POINT_PIX = fwhm0
    diagnose_bright(merged, stars=stars)
    out.update(merged=merged, segm_p=segm_p, segm_e=segm_e,
               n_p=len(src_p), n_e=len(src_e))
    return out


# Columns carried from the classified table into the photometry tables.
_CARRY_COLS = ('ellipticity', 'compactness', 'concentration', 'class', 'detected_in',
               'bs_flag', 'bright_star_id', 'psf_flag', 'fwhm_fit', 'fwhm_fit_err',
               'fwhm_win_pix', 'concentration_err', 'ext_sig_size', 'ext_sig_conc',
               'ext_score', 'top2_frac', 'win_big', 'win_big_excess', 'ext_flag',
               # roman_zoo_label: the classifier's SNR (its log_snr feature) and,
               # with --zoo-labels / --class-model, what re-classed the row
               'snr_est', 'class_source', 'p_galaxy')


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
    for col in _CARRY_COLS:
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

    # Carry over morphology & classification. Within one pass (the usual
    # case: roman_phot passes segm_p, so each call sees one pass) labels are
    # unique: match on them. The positional fallback below silently
    # mismatched rows whenever a label was missing from the catalog.
    from collections import Counter
    if ('label' in tbl.colnames and 'label' in ext_tbl.colnames
            and len(np.unique(np.asarray(ext_tbl['label']))) == len(ext_tbl)):
        pos = {int(l): i for i, l in enumerate(np.asarray(ext_tbl['label']))}
        idx = np.array([pos.get(int(l), -1) for l in np.asarray(tbl['label'])], dtype=int)
        tbl = tbl[idx >= 0]
        idx = idx[idx >= 0]
        for col in _CARRY_COLS:
            if col in ext_tbl.colnames and col not in tbl.colnames:
                tbl[col] = np.asarray(ext_tbl[col])[idx]
    for col in _CARRY_COLS:
        if col in ext_tbl.colnames and col not in tbl.colnames:
            # Match by label if possible, else by order
            have_keys = all(c in t.colnames for t, c in
                            ((tbl, 'label'), (tbl, 'detected_in'),
                             (ext_tbl, 'label'), (ext_tbl, 'detected_in')))
            if have_keys:
                # Key on (detected_in, label) to avoid label collisions between passes
                src_keys = [(str(d), int(l)) for d, l in
                            zip(np.asarray(ext_tbl['detected_in']), np.asarray(ext_tbl['label']))]
                dup = {k for k, c in Counter(src_keys).items() if c > 1}
                if dup:
                    print(f"[carry] WARNING {len(dup)} duplicate (detected_in,label) keys for "
                          f"'{col}'; those rows fall back to positional match")
                lut = {k: v for k, v in zip(src_keys, np.asarray(ext_tbl[col])) if k not in dup}

                dst_keys = [(str(d), int(l)) for d, l in
                            zip(np.asarray(tbl['detected_in']), np.asarray(tbl['label']))]
                fallback = np.asarray(ext_tbl[col]) if len(tbl) == len(ext_tbl) else None
                n_miss = sum(1 for k in dst_keys if k not in lut)
                if n_miss:
                    print(f"[carry] {n_miss}/{len(tbl)} rows unmatched for '{col}' "
                          f"-> {'positional fallback' if fallback is not None else 'empty'}")
                # Preserve the dtype of the source column
                src_dtype = np.asarray(ext_tbl[col]).dtype
                vals = [lut[k] if k in lut
                        else (fallback[i] if fallback is not None else '')
                        for i, k in enumerate(dst_keys)]
                tbl[col] = np.array(vals, dtype=src_dtype)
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
                            angle=pai,   # photutils orientation is already in degrees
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
                angle=pai,   # photutils orientation is already in degrees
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

    # STEP 0 diagnostics
    diagnose_bright(merged, stars=None)
    diagnose_misclassified(merged, snr_min=30.0)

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

    # --- D2 (diagnostic, read-only) ---
    for _name, _t in (('pts_phot', pts_phot), ('ext_phot', ext_phot)):
        print(f"\n[D2] {_name}: n={len(_t)}  cols={list(_t.colnames)}")
        for _c in ('class', 'bs_flag', 'detected_in'):
            if _c in _t.colnames:
                _v, _n = np.unique(np.asarray(_t[_c]).astype(str),
                                    return_counts=True)
                print(f"[D2] {_name}['{_c}'] = "
                      + ", ".join(f"{a!r}:{b}" for a, b in zip(_v, _n)))
            else:
                print(f"[D2] {_name}['{_c}']: COLUMN ABSENT")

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
