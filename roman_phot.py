#!/usr/bin/env python
"""Run photometry across all SCAs of one or more Roman WFI exposures.

Streams each SCA from MAST (or reads S3/local files from --uri-file), finds
sources, splits them into point / extended / bright-star / artifact
catalogs, fits the per-SCA ePSF, maps the background and predicted zodiacal
light, and writes catalogs, mosaics and zoo pages.

Usage
-----
    # What would run, then one exposure (all 18 SCAs):
    roman-phot --visit-id 0106201001001005001 --list
    roman-phot --visit-id 0106201001001005001 --exposures 1

    # A quick test on a small machine: two SCAs, two workers
    roman-phot --visit-id 0106201001001005001 --exposures 1 --scas 1,10 --workers 2

    # S3 or local paths, one per line (# comments OK):
    roman-phot --uri-file my_exposure.txt

    # Outputs: <output_root>/<PPPPP>/exposures/<exp_label>/ (exp_label =
    # {visit_id}_{NNNN}_{filter}, e.g. 0106201001001005001_0001_f158), every
    # file prefixed {exp_label}_: point_sources.csv, extended_sources.csv,
    # bright_stars.csv, artifacts.csv, sources.csv, summary.csv,
    # metadata.csv, timing.json, mosaic PNGs, overlays/, zoo/,
    # zoo_stamps.fits. output_root comes from [paths] in --config,
    # ~/config.ini or ./config.ini (else the current folder).

    # Redraw the background mosaics from a previous run:
    roman-phot --remake-mosaics <output_root>/01062/exposures/<exp_label>/<exp_label>_mosaic_data.npz

    # Docs: docs/reference/roman-phot.md, docs/workflows/photometry.md

Performance / profiling
-----------------------
    # Every run writes {exp_label}_timing.json: wall/CPU/peak-RSS per stage
    # for each SCA (stream, background, detect, phot_points, bkg_map, ...)
    # and for the exposure (photometry, write_csv, renders).

    # Function-level profiles, one .prof per SCA worker + the main process:
    python roman_phot.py --uri-file my_exposure.txt --profile prof/
    snakeviz prof/<exp_label>_sca01.prof

    # Sampling flame graph across all spawn workers, no code changes:
    py-spy record --subprocesses -o flame.svg -- python roman_phot.py ...

    # Many exposures on SLURM: see roman_phot_batch.py and slurm/README.md.
"""

import argparse
import configparser
import os
import re
import sys
import time
import warnings
from contextlib import contextmanager, nullcontext
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Optional
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from concurrent.futures.process import BrokenProcessPool

# astropy emits MergeConflictWarning whenever tables with slightly different
# 'date' meta keys are stacked; happens deep in photutils/roman_datamodels.
warnings.filterwarnings(
    'ignore', message=r"Cannot merge meta key .*",
)
# numpy emits this when nanmedian/nanmean encounters a fully-masked superpixel
# (expected for heavily bad-pixel-masked edge tiles in background estimation).
warnings.filterwarnings(
    'ignore', message=r"All-NaN slice encountered",
    category=RuntimeWarning, module=r"numpy",
)

import matplotlib
if 'ipykernel' not in sys.modules:   # keep a notebook's inline backend
    matplotlib.use('Agg')

import numpy as np

import roman_cmdlog
import roman_phot_digest

# ---------------------------------------------------------------------------
# WFI focal-plane constants
# ---------------------------------------------------------------------------

# Roman WFI detector constants
_PHOT_VERSION = '0.8'

_ROMAN_PIXEL_SCALE_MM = 0.01      # mm per pixel (focal-plane scale)
_ROMAN_SCA_FULL_SIZE  = 4096      # full detector size before reference-pixel removal
_ROMAN_REF_PIX        = 4         # reference pixels removed from each edge

# Focal-plane layout: SCA number → (x_center_mm, y_center_mm, rotation_deg)
# Coordinates are focal-plane mm; rotation is all zero since no flipping is needed
# relative to the focal-plane axes.  Source: MPA_SCA_info ECSV (width=40.88 mm).
_WFI_SCA_LAYOUT = {
     1: (  -22.14,   12.15, 0.0),
     2: (  -22.29,  -37.03, 0.0),
     3: (  -22.44,  -82.06,   0.0),
     4: (  -66.42,   20.90, 0.0),
     5: (  -66.92,  -28.28, 0.0),
     6: (  -67.42,  -73.06,   0.0),
     7: ( -110.70,   42.20, 0.0),
     8: ( -111.48,   -6.98, 0.0),
     9: ( -112.64,  -51.06,   0.0),
    10: (   22.14,   12.15, 0.0),
    11: (   22.29,  -37.03, 0.0),
    12: (   22.44,  -82.06,   0.0),
    13: (   66.42,   20.90, 0.0),
    14: (   66.92,  -28.28, 0.0),
    15: (   67.42,  -73.06,   0.0),
    16: (  110.70,   42.20, 0.0),
    17: (  111.48,   -6.98, 0.0),
    18: (  112.64,  -51.06,   0.0),
}


def parse_filename(filename):
    """Extract visit ID, exposure number, SCA number, and filter from Roman filename.

    E.g. r0003201001001001004_0001_wfi11_f106_cal.asdf
    """
    base = filename.replace('.asdf', '')
    parts = base.split('_')

    visit_id = parts[0]           # r0003201001001001004
    exposure_num = parts[1]       # 0001
    sca_str = parts[2]            # wfi11
    filter_str = parts[3]         # f106

    sca_num = int(sca_str.replace('wfi', ''))

    return {
        'visit_id': visit_id,
        'exposure_num': exposure_num,
        'sca_num': sca_num,
        'filter': filter_str,
    }


def _is_writable_root(path):
    """Return True if path (or its nearest existing ancestor) is writable."""
    p = Path(path)
    while p != p.parent:
        if p.exists():
            return os.access(p, os.W_OK)
        p = p.parent
    return False


def load_config(quiet=False):
    """Load configuration from config file.

    Searches in order:
    1. Path specified by --config argument
    2. ~/config.ini
    3. ./config.ini (current directory)
    4. Falls back to current directory if no config found

    Returns
    -------
    str : Output root directory path
    """
    config = configparser.ConfigParser()

    # Default search paths
    search_paths = [
        Path.home() / 'config.ini',
        Path('./config.ini'),
    ]

    config_path = None
    for path in search_paths:
        if path.exists():
            config_path = path
            break

    if config_path:
        config.read(config_path)
        if 'paths' in config and 'output_root' in config['paths']:
            output_root = config['paths']['output_root']
            # Expand ~ and environment variables
            output_root = os.path.expanduser(output_root)
            output_root = os.path.expandvars(output_root)
            # Verify the resolved path is actually writable on this system
            if _is_writable_root(output_root):
                if not quiet:
                    print(f'[roman_phot] Using output_root from {config_path}: {output_root}',
                          file=sys.stderr)
                return output_root
            if not quiet:
                print(f'[roman_phot] output_root from {config_path} ({output_root}) is not '
                      f'writable on this system; falling back to current directory',
                      file=sys.stderr)

    # Fallback to current directory
    fallback = os.getcwd()
    if not quiet:
        print(f'[roman_phot] No config file found or config not usable; '
              f'using current directory: {fallback}',
              file=sys.stderr)
    return fallback

# ---------------------------------------------------------------------------
# Stage timing + profiling
# ---------------------------------------------------------------------------

def _peak_rss_mb():
    """Process high-water RSS so far (Linux ru_maxrss is in KB)."""
    import resource
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


class StageTimer:
    """Wall / CPU / peak-RSS per named stage for one unit of work.

    One timer per SCA (in the worker) and one per exposure (main process);
    both land in {exp_label}_timing.json so a run can be profiled from its
    outputs alone. Peak RSS is the process high-water mark, so in a reused
    worker it covers every SCA that worker has handled so far.
    """

    def __init__(self, label=None, echo=None):
        self.label = label
        self.stages = []
        self._echo = echo
        self._t0 = time.perf_counter()
        self._t1 = None

    def freeze(self):
        """Stop the total-wall clock (later waits aren't this unit's work)."""
        self._t1 = time.perf_counter()

    @contextmanager
    def stage(self, name):
        w0, c0 = time.perf_counter(), time.process_time()
        try:
            yield
        finally:
            wall = time.perf_counter() - w0
            self.stages.append({
                'stage': name,
                'wall_s': round(wall, 3),
                'cpu_s': round(time.process_time() - c0, 3),
                'peak_rss_mb': round(_peak_rss_mb(), 1),
            })
            if self._echo:
                self._echo(f'{name} {wall:.1f}s')

    def add(self, name, wall_s, **extra):
        """Record a step timed elsewhere (e.g. roman_fits stream sub-steps)."""
        self.stages.append({'stage': name, 'wall_s': round(float(wall_s), 3), **extra})

    def as_dict(self):
        return {
            'label': self.label,
            'pid': os.getpid(),
            'total_wall_s': round((self._t1 or time.perf_counter()) - self._t0, 3),
            'peak_rss_mb': round(_peak_rss_mb(), 1),
            'stages': self.stages,
        }


def _stage(timer, name):
    return timer.stage(name) if timer is not None else nullcontext()


@contextmanager
def _maybe_cprofile(path):
    """cProfile the enclosed block into `path` (.prof, for snakeviz/pstats)."""
    if not path:
        yield
        return
    import cProfile
    prof = cProfile.Profile()
    prof.enable()
    try:
        yield
    finally:
        prof.disable()
        try:
            os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
            prof.dump_stats(path)
        except OSError as exc:
            print(f'[roman_phot] WARNING: could not write profile {path}: {exc}',
                  file=sys.stderr)


@contextmanager
def _quiet_fds(quiet):
    """Silence fd-level stdout/stderr (catches C-extension and child output too)."""
    if not quiet:
        yield
        return
    stdout_fd = sys.stdout.fileno()
    stderr_fd = sys.stderr.fileno()
    old_stdout = os.dup(stdout_fd)
    old_stderr = os.dup(stderr_fd)
    devnull = os.open(os.devnull, os.O_WRONLY)
    sys.stdout.flush()
    sys.stderr.flush()
    os.dup2(devnull, stdout_fd)
    os.dup2(devnull, stderr_fd)
    os.close(devnull)
    try:
        yield
    finally:
        # Flush Python's buffers while the fds still point at devnull, or
        # text printed inside the block leaks out after the restore.
        sys.stdout.flush()
        sys.stderr.flush()
        os.dup2(old_stdout, stdout_fd)
        os.dup2(old_stderr, stderr_fd)
        os.close(old_stdout)
        os.close(old_stderr)


def _profile_path(profile_dir, exp_label, sca_num):
    if not profile_dir:
        return None
    stem = f'{exp_label}_sca{sca_num:02d}' if exp_label else f'sca{sca_num:02d}'
    return os.path.join(profile_dir, f'{stem}.prof')

# ---------------------------------------------------------------------------
# Per-SCA photometry
# ---------------------------------------------------------------------------

def _add_radec(tbl, wcs_hdr):
    """Add ra/dec columns to a source table using a FITS SIP WCS header.

    Looks for pixel coordinates in x/y (point sources) or
    x_centroid/y_centroid (extended sources).  Skips silently if the
    table is empty, the WCS is None, or the columns are absent.
    """
    if tbl is None or len(tbl) == 0 or wcs_hdr is None:
        return
    from astropy.wcs import WCS
    xcol = next((c for c in ('x', 'x_centroid', 'x_center') if c in tbl.colnames), None)
    ycol = next((c for c in ('y', 'y_centroid', 'y_center') if c in tbl.colnames), None)
    if xcol is None or ycol is None:
        return
    try:
        wcs = WCS(wcs_hdr)
        x = np.asarray(tbl[xcol], dtype=float)
        y = np.asarray(tbl[ycol], dtype=float)
        sky = wcs.pixel_to_world(x, y)
        tbl['ra']  = np.asarray(sky.ra.deg,  dtype=float)
        tbl['dec'] = np.asarray(sky.dec.deg, dtype=float)
    except Exception:
        pass

def _run_legacy_photometry(data, dq, phot_kwargs):
    """Run the old DAOStarFinder + polynomial background pipeline (photometry.py).

    Returns (point_table, None, diag_dict) matching the shape of
    `_run_pointext_photometry` so callers treat both paths uniformly.
    The returned 'point_table' uses the legacy column names (x, y, aperture_sum_0,
    flux_bkgsub, snr, …); ext_table is always None.
    """
    from photometry import run_aperture_photometry

    sources, phot_table, sp, stats = run_aperture_photometry(
        data,
        dq=dq,
        fwhm_pix=float(phot_kwargs.get('fwhm_pix', 1.5)),
        detection_sigma=float(phot_kwargs.get('detection_sigma', 20.0)),
        aperture_radius_fwhm=float(phot_kwargs.get('aperture_radius_fwhm', 2.5)),
        annulus_inner_fwhm=float(phot_kwargs.get('annulus_inner_fwhm', 6.0)),
        annulus_outer_fwhm=float(phot_kwargs.get('annulus_outer_fwhm', 8.0)),
        snr_threshold=float(phot_kwargs.get('snr_threshold', 5.0)),
    )
    diag = {
        'bkg_level':       stats.get('bkg_level', float('nan')),
        'bkg_rms_median':  stats.get('bkg_rms_median', float('nan')),
        'n_point_final':   stats.get('n_sources', 0),
        'n_extended_final': 0,
        'zp_ab_used':      float('nan'),
    }
    return phot_table, None, diag


# Default point/extended processing parameters: Maxime Rizzo's notebook
# settings (2026-09-25). The CLI defaults below are taken from this dict, so
# roman-phot, roman-phot-batch and the SLURM scripts all process with them
# unless a flag overrides one.
DEFAULT_PHOT_PARAMS = dict(
    fwhm_pix=1.5,                  # PSF FWHM in pixels
    detection_sigma=5.0,          # detection threshold for point sources (sigma)
    detection_sigma_extended=5.0,  # detection threshold for extended sources (sigma)
    max_ellipticity=0.30,          # max ellipticity to classify as point source
    aperture_radius_fwhm=2.5,      # aperture radius in units of FWHM
    annulus_inner_fwhm=10.0,       # sky annulus inner radius (x FWHM)
    annulus_outer_fwhm=15.0,       # sky annulus outer radius (x FWHM)
    snr_threshold=5.0,             # minimum SNR to keep a point source (0 = off)
    # Bright-star / classification fixes A-D from
    # notebooks/bright_stars_extended_sources.ipynb (roman_pointext_demo).
    sat_dilate=8,                  # px grown around DQ SATURATED pixels
    mosaic_apcorr='stpsf',         # --mosaic-dir: stpsf (default) or measured (stacked tile stars)
    hot_pixel_mask=True,           # A: mask single hot pixels, not everything > 100 sigma
    bright_stars=True,             # B: bright-star ring/spike fragments -> artifact table
    windowed_size=True,            # C: fwhm_win_pix column (not used to classify)
    measure_fwhm=True,             # D: measure the PSF FWHM, classify by width vs PSF
    # E (notebooks/star_galaxy_separation.ipynb): find the stars as the most
    # concentrated population, measure the PSF on them, and call a source
    # extended if it is less concentrated OR wider than they are.
    stellar_locus=True,
    # F: screen the extended class (roman_pointext_demo, Fix F notes): stars
    # within 5% of the stellar size locus and resolved star pairs -> point;
    # star fans, streaks, masked-core arcs, coreless patches -> artifact;
    # edge / multi-object / star-on-galaxy / near-mask rows keep 'extended' with ext_flag.
    ext_screen=True,
    # G: test each extended row against its surroundings (roman_pointext_demo,
    # Fix G notes): sources on a bright star's diffraction spike, however far
    # out -> artifact (galaxies a spike crosses: ext_flag 'on_spike'); pieces of
    # a galaxy that already has its own whole-segment row -> ext_flag 'fragment'.
    ext_context=True,
    epsf=True,                     # effective PSF per SCA from the locus stars (roman_epsf)
    # Point sources and bright stars measured by ePSF fit (saturated pixels
    # excluded) instead of aperture photometry, so the two catalogues' fluxes
    # join up; needs the ePSF. Aperture values stay as flux_aper / mag_aper.
    psf_phot=True,
    conc_ext_nsigma=3.0,           # E: extended if this many sigma below the stellar concentration
    psf_ext_nsigma=2.0,            # D/E: extended if this many sigma wider than the PSF
    # H (roman_pointext_demo, Fix H notes): crowded fields such as globular
    # clusters. A local background inside crowded islands, and the PSF width
    # as a function of SNR when there are more PSF stars than the sample cap.
    # Inert on sparse fields.
    crowded=True,
    # 5-sigma point-source depth per SCA from random empty-sky apertures and
    # fixed-position ePSF fits (roman_depth; depth_* summary columns).
    depth=True,
    depth_n=3000,                  # empty-sky positions per SCA
    # Aperture and ePSF photometry repeated on data + dumo, the uniform-weight
    # ramp fit in every L2 file (roman_dumo): *_dumo columns. dumo_jumps says
    # what happens on JUMP_DET pixels, where data + dumo keeps the cosmic ray.
    dumo=True,
    dumo_jumps='clip',
    dumo_cr_nsigma=5.0,
    dumo_cr_frac=0.2,
)


def _want_dumo(phot_kwargs):
    """Fetch the L2 dumo array for this run (the *_dumo columns)?"""
    pk = phot_kwargs or {}
    return (bool(pk.get('dumo', DEFAULT_PHOT_PARAMS['dumo'])) and not pk.get('bkg_only')
            and not pk.get('use_legacy') and pk.get('zp_ab_fixed') is None)


def _apply_pointext_params(phot_kwargs, point_kernel=None):
    """Set roman_pointext_demo's module-level tunables from phot_kwargs.

    `point_kernel` (a library ePSF at native sampling) replaces the pass-1
    Gaussian; the pass-1 threshold is scaled so pure noise crosses it as
    often as with the --fwhm Gaussian. Returns a callable that restores the
    previous values.
    """
    import roman_pointext_demo as _rpd
    d = DEFAULT_PHOT_PARAMS
    new = {
        'FWHM_POINT_PIX':      float(phot_kwargs.get('fwhm_pix', d['fwhm_pix'])),
        'DET_NSIGMA_POINT':    float(phot_kwargs.get('detection_sigma', d['detection_sigma'])),
        'DET_NSIGMA_EXTENDED': float(phot_kwargs.get('detection_sigma_extended',
                                                     d['detection_sigma_extended'])),
        'MAX_ELLIP_POINT':     float(phot_kwargs.get('max_ellipticity', d['max_ellipticity'])),
        'AP_RADIUS_FWHM':      float(phot_kwargs.get('aperture_radius_fwhm',
                                                     d['aperture_radius_fwhm'])),
        'ANN_INNER_FWHM':      float(phot_kwargs.get('annulus_inner_fwhm', d['annulus_inner_fwhm'])),
        'ANN_OUTER_FWHM':      float(phot_kwargs.get('annulus_outer_fwhm', d['annulus_outer_fwhm'])),
    }
    for key, const in (('conc_ext_nsigma', 'CONC_EXT_NSIGMA'), ('psf_ext_nsigma', 'PSF_EXT_NSIGMA')):
        new[const] = float(phot_kwargs.get(key, d[key]))
    if phot_kwargs.get('deblend_nlevels') is not None:
        new['DEBLEND_NLEVELS'] = int(phot_kwargs['deblend_nlevels'])
    if phot_kwargs.get('deblend_max_area') is not None:
        new['DEBLEND_MAX_AREA'] = int(phot_kwargs['deblend_max_area'])
    new['POINT_KERNEL'] = point_kernel
    if point_kernel is not None:
        new['DET_NSIGMA_POINT'] *= _rpd.kernel_noise_ratio(point_kernel, new['FWHM_POINT_PIX'])
    old = {k: getattr(_rpd, k) for k in new}
    for k, v in new.items():
        setattr(_rpd, k, v)

    def undo():
        for k, v in old.items():
            setattr(_rpd, k, v)
    return undo


def _run_pointext_photometry(data, err, dq, detector, filter_name, start_time,
                              pixel_area, phot_kwargs, timer=None, dumo=None, wcs_hdr=None):
    """Run the two-pass point+extended photometry pipeline on one SCA.

    Returns (point_table, ext_table, diag_dict) where tables are astropy Tables
    (may be empty) and diag contains background/detection diagnostics.
    diag['bkg_model'] carries the fitted background (same units as `data`)
    for --share-bkg; callers must pop it before sending diag across processes.
    `dumo` (the L2 uniform-minus-optimal array, in `data`'s units): point
    sources and bright stars are measured again on data + dumo (*_dumo
    columns; detection, background and ePSF all stay on `data`).
    """
    import warnings
    from roman_photometry import apply_pam_and_get_zeropoint
    from roman_pointext_demo import (
        build_masks_and_background,
        detect_and_classify,
        photometer_points,
        photometer_extended,
    )
    import roman_pointext_demo as _rpd
    import numpy as _np

    d = DEFAULT_PHOT_PARAMS
    snr_threshold   = float(phot_kwargs.get('snr_threshold', d['snr_threshold']))
    apply_stpsf     = bool(phot_kwargs.get('apply_stpsf', True))
    apply_pam       = bool(phot_kwargs.get('apply_pam', False))
    fixes = {k: bool(phot_kwargs.get(k, d[k]))
             for k in ('hot_pixel_mask', 'bright_stars', 'windowed_size', 'measure_fwhm',
                       'stellar_locus', 'ext_screen', 'ext_context', 'crowded')}

    diag = {'detector': detector, 'filter': filter_name}

    # ePSF library (--epsf-lib): this SCA's 9 zone ePSFs replace the ePSF
    # built from the exposure's own stars, for detection and PSF photometry.
    # No library entry for this filter/SCA: fall back to the exposure ePSF.
    epsf_grid = None
    if phot_kwargs.get('epsf_lib'):
        import roman_epsf_lib
        epsf_grid = roman_epsf_lib.load_grid(phot_kwargs['epsf_lib'], filter_name,
                                             int(str(detector)[-2:]))
        diag['epsf_source'] = 'library' if epsf_grid is not None else 'exposure'
        if epsf_grid is None:
            print(f'[roman_phot] WARNING: {detector}: no {filter_name} ePSF in library '
                  f'{phot_kwargs["epsf_lib"]}; using this exposure\'s stars', file=sys.stderr)

    # Zeropoint (CRDS; falls back to NaN gracefully). If CRDS raises for any
    # reason — unit-conversion quirks, missing refs, network — proceed with
    # the fallback zp so a broken zeropoint doesn't discard the whole SCA.
    # Only zp_ab is used below, so skip the PAM read and the array copies.
    with _stage(timer, 'zeropoint'):
        if phot_kwargs.get('zp_ab_fixed') is not None:
            # --mosaic-dir: MJy/sr on a known pixel area, nothing to look up.
            zp_ab = float(phot_kwargs['zp_ab_fixed'])
            zp_info = {'zp_ab': zp_ab, 'pixel_area_sr': pixel_area, 'source': 'mosaic'}
        elif phot_kwargs.get('zp_ab_mjysr') is not None:
            # L2 converted to MJy/sr (_phot_core): nominal pixel area, as before.
            zp_ab = float(phot_kwargs['zp_ab_mjysr'])
            zp_info = {'zp_ab': zp_ab, 'pixel_area_sr': pixel_area, 'source': 'mjysr'}
        else:
            try:
                _, _, zp_ab, zp_info = apply_pam_and_get_zeropoint(
                    data, err, detector, filter_name, start_time,
                    pixel_area=pixel_area, apply_pam=apply_pam, need_arrays=False,
                )
            except Exception as _zp_exc:
                warnings.warn(f"Zeropoint retrieval failed for {detector}/{filter_name}: {_zp_exc}")
                zp_ab = float('nan')
                zp_info = {'error': str(_zp_exc)}
    if not _np.isfinite(zp_ab):
        zp_ab = 27.5
    # WFI flux-scale correction per filter x SCA (issue #213, roman_zp_correct):
    # on the CRDS-based zeropoint (MJy/sr or --DN), not on mosaic tiles (they
    # mix SCAs) or the 27.5 fallback. Every magnitude below uses this zp_ab.
    if phot_kwargs.get('zp_ab_fixed') is None:
        import roman_zp_correct
        dmag, table = roman_zp_correct.lookup(phot_kwargs.get('zp_correction'),
                                              filter_name, detector, zp_ab,
                                              l2_cal=phot_kwargs.get('l2_cal_info'))
        zp_ab = float(zp_ab) + dmag
        diag['zp_correction_dmag'] = dmag
        diag['zp_correction_table'] = table
    diag['zeropoint'] = zp_info
    diag['zp_ab_used'] = float(zp_ab)

    # Synthesize err if absent
    if err is None:
        with _stage(timer, 'err_synth'):
            from astropy.stats import sigma_clipped_stats as _scs
            good = (dq == 0) if dq is not None else _np.isfinite(data)
            _, _, rms = _scs(data[good], sigma=5)
            err = _np.sqrt(_np.maximum(data, 0.0) + float(rms) ** 2).astype(_np.float32)

    # Build masks + background
    img = {
        'data': data, 'err': err, 'dq': dq,
        'detector': detector, 'filter': filter_name,
        'start_time': start_time, 'pixel_area': pixel_area,
    }
    with _stage(timer, 'background'):
        bkgd = build_masks_and_background(
            img, sat_dilate=int(phot_kwargs.get('sat_dilate', d['sat_dilate'])),
            hot_pixels=fixes['hot_pixel_mask'], crowded=fixes['crowded'])
    if phot_kwargs.get('mosaic_nexp') is not None:
        # --mosaic-dir: bright-star seeds at 100 sigma of one input, not of the
        # coadd (else deep tiles turn bright galaxies into bright stars).
        bkgd['bs_peak_scale'] = _np.sqrt(_np.maximum(
            _np.asarray(phot_kwargs['mosaic_nexp'], float), 1.0))
    diag['bkg_level'] = bkgd['bkg_level_med']
    for k, v in (bkgd['crowd_info'] or {}).items():
        diag[k] = v
    diag['bkg_rms_median'] = bkgd['rms_med']
    diag['n_hot_pixels_masked'] = bkgd['sat_info'].get('hot_pixels_masked', 0)

    # roman_pointext_demo reads its tunables (detection thresholds, FWHM,
    # ellipticity cut, aperture/annulus radii, deblending) from module
    # constants at call time. Hold the overrides from detection through point
    # photometry: the aperture/annulus radii used to be restored right after
    # classify, so --aper/--annulus-* never reached photometer_points.
    undo_params = _apply_pointext_params(
        phot_kwargs, point_kernel=(epsf_grid.native_kernel()
                                   if epsf_grid is not None and phot_kwargs.get('epsf_lib_detect', True)
                                   else None))
    try:
        # Detection + classification. With measure_fwhm, pass 1 is re-run at
        # the measured PSF width; apertures keep the configured --fwhm.
        res = detect_and_classify(
            bkgd, err, dq, bright_stars=fixes['bright_stars'],
            measure_fwhm=fixes['measure_fwhm'], windowed=fixes['windowed_size'],
            locus=fixes['stellar_locus'], screen=fixes['ext_screen'],
            context=fixes['ext_context'], crowded=fixes['crowded'],
            stage=lambda name: _stage(timer, name))
        merged, segm_p, segm_e = res['merged'], res['segm_p'], res['segm_e']
        # STEP 0b diagnostics
        from roman_pointext_demo import diagnose_misclassified
        diagnose_misclassified(merged, snr_min=30.0)
        diag['n_detected_point_pass']    = res['n_p']
        diag['n_detected_extended_pass'] = res['n_e']
        diag['n_bright_stars'] = len(res['stars']) if res['stars'] is not None else 0
        for k in ('fwhm_psf', 'fwhm_psf_scatter', 'n_psf_stars', 'fwhm_iterations',
                  'fwhm_detect', 'locus_conc', 'locus_conc_sigma', 'n_locus_stars',
                  'n_galaxy_seeds', 'n_shredded_rows', 'win_big_locus', 'n_psf_trend_bins'):
            diag[k] = res[k]
        for k, v in res['ext_screen'].items():
            diag[f'n_ext_screen_{k}'] = int(v)
        # Feedback from the zoo pages (roman_zoo_label): labelled objects and
        # the trained model re-class rows before the tables are split, so a
        # row moved to 'extended' gets Kron photometry and one moved to
        # 'point' the aperture/ePSF fluxes.
        if phot_kwargs.get('zoo_labels') or phot_kwargs.get('class_model'):
            import roman_zoo_label
            with _stage(timer, 'zoo_feedback'):
                fb = roman_zoo_label.apply_feedback(
                    merged, wcs_hdr, label_paths=tuple(phot_kwargs.get('zoo_labels') or ()),
                    model_path=phot_kwargs.get('class_model'),
                    model_action=phot_kwargs.get('class_model_action', 'flag'),
                    filter_name=filter_name)
            for k, v in fb.items():
                diag[f'n_feedback_{k}'] = int(v)
        # Notebooks (notebooks/nb_common.run_sca) look at the classified table
        # and the maps behind it. Large: _phot_sca_core drops it.
        if phot_kwargs.get('keep_intermediates'):
            diag['intermediates'] = dict(merged=merged, bkgd=bkgd, segm_p=segm_p,
                                         segm_e=segm_e, stars=res['stars'])

        # Effective PSF from the stellar-locus stars (roman_epsf). Failures
        # are recorded, never fatal: the catalogs don't depend on it. With a
        # library the middle zone's ePSF stands in for it (FITS, mosaic,
        # epsf_* columns); the fit uses all 9 zones.
        if epsf_grid is not None:
            zc = epsf_grid.zones[len(epsf_grid.zones) // 2]
            diag['epsf'] = (epsf_grid.centre(), dict(
                n_stars=int(epsf_grid.meta.get('NSTARS', 0)),
                oversampling=epsf_grid.oversampling, size=int(epsf_grid.cube.shape[-1]
                                                              // epsf_grid.oversampling),
                fwhm_pix=float(zc['fwhm_pix']), ee50_pix=float(zc['ee50_pix']),
                ee80_pix=float(zc['ee80_pix']), ellipticity=float(zc['ellipticity']),
                source='library', library=epsf_grid.path))
        elif phot_kwargs.get('epsf', d['epsf']) and fixes['stellar_locus']:
            with _stage(timer, 'epsf'):
                try:
                    import roman_epsf
                    arr, info = roman_epsf.epsf_for_sca(merged, bkgd['data_sub'], err,
                                                        bkgd['full_bad'])
                    diag['epsf'] = (arr, info)
                except Exception as exc:
                    diag['epsf'] = (None, {'error': f'{type(exc).__name__}: {exc}'})
        # Star stamps for an ePSF library (--epsf-lib-add), written by the
        # main process; independent of which ePSF this run fits with.
        if phot_kwargs.get('epsf_lib_add') and fixes['stellar_locus']:
            with _stage(timer, 'epsf_lib_stars'):
                try:
                    import roman_epsf, roman_epsf_lib
                    lib_stars = roman_epsf_lib.collect_stars(
                        merged, bkgd['data_sub'], err, bkgd['full_bad'])
                    # Bright-star stamps for the ePSF wings: masked like the
                    # ePSF fit (DQ bad, hot, saturated + 1 px), not the 8 px zone.
                    _bad = (bkgd['bad_mask'] if bkgd.get('hot_mask') is None
                            else (bkgd['bad_mask'] | bkgd['hot_mask']))
                    _mask, _sat = roman_epsf.psf_fit_mask(dq, _bad)
                    wing = roman_epsf_lib.collect_wing_stars(
                        merged, res['stars'] if fixes['bright_stars'] else None,
                        bkgd['data_sub'], err, _mask, _sat)
                    if wing is not None:
                        if lib_stars is None:
                            lib_stars = roman_epsf_lib.empty_stars(*bkgd['data_sub'].shape[::-1])
                        lib_stars['wing'] = wing
                    diag['epsf_lib_stars'] = lib_stars
                except Exception as exc:
                    print(f'[roman_phot] WARNING: {detector}: ePSF-library stars failed: '
                          f'{type(exc).__name__}: {exc}', file=sys.stderr)
        if 'epsf' in diag:
            _info = diag['epsf'][1]
            for k in ('fwhm_pix', 'ee50_pix', 'ee80_pix', 'ellipticity', 'n_stars', 'oversampling'):
                diag[f'epsf_{k}'] = _info.get(k, float('nan'))
            diag['epsf_reason'] = _info.get('reason') or _info.get('error') or ''

        cls = _np.asarray(merged['class'])
        # Bright-star cores go into their own table: the saturated core is
        # masked and the sky annulus at 10-15x FWHM sits inside the star's
        # own halo, so aperture flux is negative and the SNR cut below would
        # drop them from the point catalog. Photometer them separately (no
        # SNR cut) so the overlay and downstream code still see them.
        bs = (_np.asarray(merged['bs_flag']) if 'bs_flag' in merged.colnames
              else _np.array([''] * len(merged)))
        is_bright = (cls == 'point') & (bs == 'bright_star')
        pts_tbl = merged[(cls == 'point') & ~is_bright]
        bs_tbl  = merged[is_bright]
        ext_tbl = merged[cls == 'extended']
        # Bright-star fragments (Fix B) and sharper-than-PSF events (Fix D):
        # kept out of both catalogs, written to their own table.
        art_tbl = merged[cls == 'artifact']
        diag['n_point']    = int(len(pts_tbl))
        diag['n_bright_star'] = int(len(bs_tbl))
        diag['n_extended'] = int(len(ext_tbl))
        diag['n_artifact_final'] = int(len(art_tbl))

        # Aperture photometry on point sources (with position-dependent EE correction).
        # Patch the name photometer_points actually resolves: roman_pointext_demo
        # imported make_aperture_correction by value, so patching roman_photometry
        # alone left --no-stpsf silently computing the full STPSF grid.
        _patch_ap_corr = not apply_stpsf or phot_kwargs.get('zp_ab_fixed') is not None
        if _patch_ap_corr:
            _orig_ap_corr = _rpd.make_aperture_correction
        if not apply_stpsf:
            _rpd.make_aperture_correction = lambda *a, **kw: (lambda x, y: _np.ones_like(
                _np.atleast_1d(x), dtype=float))
        elif _patch_ap_corr:
            # --mosaic-dir: tile pixels aren't detector pixels (STPSF refuses
            # > 4095), and the mosaic mixes every SCA position anyway. Use
            # one correction, the stand-in detector's centre value.
            _apc_mode = phot_kwargs.get('mosaic_apcorr', 'stpsf')
            _apc_cache = {}

            def _stpsf_centre(filter_name, detector_name, r, **kw):
                kw['image_shape'] = (4088, 4088)
                return float(_orig_ap_corr(filter_name, detector_name, r, **kw)(2043.5, 2043.5)[0])

            def _mosaic_ap_corr(filter_name, detector_name, r_ap, **kw):
                key = round(float(r_ap), 4)
                if key not in _apc_cache:
                    c = _stpsf_centre(filter_name, detector_name, r_ap, **kw)
                    diag['ap_corr_stpsf'] = c
                    diag['ap_corr_source'] = 'stpsf'
                    if True:
                        # Always measure EE(r_ap)/EE(4.95") on the tile's own
                        # stars (STPSF only for the tail): used with
                        # --mosaic-apcorr measured, else recorded as the
                        # systematic ap_corr_sys_mag (multi-epoch 1084: PSF and
                        # jitter changed over months, so STPSF is uncertain).
                        xs = _np.asarray(pts_tbl['x' if 'x' in pts_tbl.colnames else 'x_centroid'], float)
                        ys = _np.asarray(pts_tbl['y' if 'y' in pts_tbl.colnames else 'y_centroid'], float)
                        if 'bs_flag' in pts_tbl.colnames:
                            keep = _np.array([not str(b) or str(b) in ('', '--', 'nan', 'None')
                                              for b in _np.asarray(pts_tbl['bs_flag'])])
                            xs, ys = xs[keep], ys[keep]
                        r_norm = 45.0
                        from roman_photometry import measure_aperture_correction as _mac
                        meas = _mac(
                            bkgd['data_sub'], xs, ys, float(r_ap), bad_mask=bkgd['full_bad'],
                            r_norm_pix=r_norm, rms=bkgd.get('rms_med'))
                        diag['ap_corr_n_stars'] = meas['n_stars']
                        diag['ap_corr_ee_rel'] = meas['ee_rel']
                        if meas['ok']:
                            tail = _stpsf_centre(filter_name, detector_name, r_norm, **kw)
                            c_meas = tail / meas['ee_rel']
                            diag['ap_corr_measured'] = c_meas
                            diag['ap_corr_sys_mag'] = float(2.5 * _np.log10(c_meas / c))
                            if _apc_mode == 'measured':
                                c = c_meas
                                diag['ap_corr_source'] = 'measured'
                        elif _apc_mode == 'measured':
                            print(f'[roman_phot] WARNING: {detector}: measured aperture '
                                  f'correction failed ({meas["reason"]}); using STPSF',
                                  file=sys.stderr)
                    diag['ap_corr_used'] = c
                    _apc_cache[key] = c
                c = _apc_cache[key]
                return lambda x, y: _np.full(_np.shape(_np.atleast_1d(x)), c)
            _rpd.make_aperture_correction = _mosaic_ap_corr
        try:
            with _stage(timer, 'phot_points'):
                pts_phot = photometer_points(
                    pts_tbl, bkgd['data_sub'], err, bkgd,
                    segm_p, detector, filter_name, zp_ab,
                )
            with _stage(timer, 'phot_bright_stars'):
                bs_phot = photometer_points(
                    bs_tbl, bkgd['data_sub'], err, bkgd,
                    segm_p, detector, filter_name, zp_ab,
                )
            # Depth (roman_depth) uses the same aperture, annulus and
            # aperture correction: read them while the overrides and the
            # ap_corr patch are in place (the correction is cached).
            depth_cfg = None
            if phot_kwargs.get('depth', d['depth']):
                r_ap = _rpd.AP_RADIUS_FWHM * _rpd.FWHM_POINT_PIX
                depth_cfg = dict(r_ap=r_ap, r_in=_rpd.ANN_INNER_FWHM * _rpd.FWHM_POINT_PIX,
                                 r_out=_rpd.ANN_OUTER_FWHM * _rpd.FWHM_POINT_PIX)
                try:
                    depth_cfg['ap_corr'] = _rpd.make_aperture_correction(
                        filter_name, detector, r_ap, grid_size=3,
                        image_shape=bkgd['data_sub'].shape)
                except Exception as exc:
                    print(f'[roman_phot] WARNING: {detector}: no aperture correction for the '
                          f'depth: {type(exc).__name__}: {exc}', file=sys.stderr)
                    depth_cfg = None
                    diag['depth_flag'] = 'failed'
            # data + dumo: the same apertures and sky annuli, on the same
            # background model (the two fits agree on sky pixels). Done here,
            # while --aper/--annulus-* are in force and before the SNR cut.
            u_sub = None
            if dumo is not None:
                with _stage(timer, 'phot_dumo_aper'):
                    u_sub = _dumo_image_and_aperture(
                        data, dumo, dq, err, bkgd, segm_p, zp_ab, (pts_phot, bs_phot),
                        phot_kwargs, diag)
                del dumo
        finally:
            if _patch_ap_corr:
                _rpd.make_aperture_correction = _orig_ap_corr
    finally:
        undo_params()

    # SNR cut on point sources (bright stars bypass it: their aperture flux
    # is untrustworthy but the row is still catalogued).
    if len(pts_phot) > 0:
        snr_col = ('snr_apcorr' if 'snr_apcorr' in pts_phot.colnames
                   else 'snr' if 'snr' in pts_phot.colnames
                   else None)
        if snr_col is not None:
            pts_phot = pts_phot[_np.asarray(pts_phot[snr_col]) >= snr_threshold]

    # ePSF photometry for point sources and bright stars alike (roman_epsf):
    # the aperture flux of a bright star is lost under the saturation mask,
    # so without this the two catalogues don't join up in magnitude.
    epsf_arr, epsf_info = diag.get('epsf', (None, {}))
    if phot_kwargs.get('psf_phot', d['psf_phot']) and epsf_arr is not None:
        with _stage(timer, 'phot_psf'):
            _apply_psf_photometry(pts_phot, bs_phot, bkgd, err, dq, segm_p,
                                  epsf_arr, epsf_info.get('oversampling'), zp_ab, diag,
                                  grid=epsf_grid, u_sub=u_sub)
    if u_sub is not None:
        _dumo_ratios(pts_phot, diag)
    del u_sub

    # 5-sigma depth on empty sky, aperture and ePSF (roman_depth).
    if depth_cfg is not None:
        with _stage(timer, 'depth'):
            diag.update(_sca_depth(bkgd, err, dq, segm_p, segm_e, zp_ab, depth_cfg, diag,
                                   epsf_arr if phot_kwargs.get('psf_phot', d['psf_phot']) else None,
                                   epsf_info.get('oversampling'), epsf_grid, detector,
                                   int(phot_kwargs.get('depth_n', d['depth_n']))))

    # Kron photometry on extended sources
    with _stage(timer, 'phot_extended'):
        ext_phot = photometer_extended(
            ext_tbl, bkgd['data_sub'], err,
            segm_e if segm_e is not None else segm_p,
            bkgd['full_bad'], detector, filter_name, zp_ab,
            segm_p=segm_p,
        )

    diag['n_point_final']    = len(pts_phot)
    diag['n_extended_final'] = len(ext_phot)
    diag['n_bright_star_final'] = len(bs_phot)

    # Store slim background info for build_summary compatibility
    diag['n_sources'] = len(pts_phot) + len(ext_phot) + len(bs_phot)
    diag['bkg_model'] = data - bkgd['data_sub']
    # Popped by _phot_sca_core, like bkg_model.
    diag['artifact_table'] = art_tbl[[c for c in _ARTIFACT_COLS if c in art_tbl.colnames]]
    diag['bright_star_table'] = bs_phot

    return pts_phot, ext_phot, diag


def _sca_depth(bkgd, err, dq, segm_p, segm_e, zp_ab, cfg, diag, epsf_arr, oversampling,
               grid, detector, n):
    """roman_depth.sca_depth with this SCA's masks, aperture setup and ePSF
    fit (the same mask and model as _apply_psf_photometry). Never fatal: a
    failure gives NaN depths with depth_flag 'failed'."""
    import roman_depth
    import roman_epsf
    try:
        psf = None
        if epsf_arr is not None or grid is not None:
            bad = bkgd['bad_mask'] if bkgd.get('hot_mask') is None else (
                bkgd['bad_mask'] | bkgd['hot_mask'])
            mask, _ = roman_epsf.psf_fit_mask(dq, bad)
            psf = dict(mask=mask, epsf=epsf_arr, oversampling=oversampling,
                       psf_for=grid.at if grid is not None else None,
                       scale=diag.get('psf_flux_scale', float('nan')))
        digits = ''.join(c for c in str(detector) if c.isdigit())
        return roman_depth.sca_depth(
            bkgd['data_sub'], err, bkgd['full_bad'], (segm_p, segm_e), zp_ab=zp_ab,
            r_ap=cfg['r_ap'], r_in=cfg['r_in'], r_out=cfg['r_out'], ap_corr=cfg['ap_corr'],
            psf=psf, crowd_frac=diag.get('crowd_frac', float('nan')), n=n,
            seed=int(digits or 0))
    except Exception as exc:
        print(f'[roman_phot] WARNING: {detector}: depth failed: {type(exc).__name__}: {exc}',
              file=sys.stderr)
        return roman_depth.empty_result('failed')


def _dumo_image_and_aperture(data, dumo, dq, err, bkgd, segm, zp_ab, tables, phot_kwargs,
                             diag):
    """Background-subtracted data + dumo, and its aperture photometry, in place.

    Each table (photometer_points output) gets flux_aper_dumo(_err) and
    mag_aper_dumo(_err), on the scale of the aperture flux_corrected (same
    ap_corr), plus dumo_n_jump / dumo_n_replaced: JUMP_DET pixels in the
    aperture, and those set back to the optimal value (roman_dumo). Returns
    the image for the ePSF fit.
    """
    import roman_dumo
    import roman_pointext_demo as _rpd
    from roman_photometry import aperture_photometry_robust
    d = DEFAULT_PHOT_PARAMS
    delta, jump, replaced = roman_dumo.uniform_delta(
        data, dumo, dq, err, jumps=phot_kwargs.get('dumo_jumps', d['dumo_jumps']),
        nsigma=float(phot_kwargs.get('dumo_cr_nsigma', d['dumo_cr_nsigma'])),
        frac=float(phot_kwargs.get('dumo_cr_frac', d['dumo_cr_frac'])), signal=bkgd['data_sub'])
    diag.update(roman_dumo.summary(data, delta, jump, replaced, good=~bkgd['full_bad']))
    u_sub = bkgd['data_sub'] + delta
    del delta
    r_ap = _rpd.AP_RADIUS_FWHM * _rpd.FWHM_POINT_PIX
    global_src = None
    for t in tables:
        if t is None or len(t) == 0 or 'x' not in t.colnames:
            continue
        if global_src is None:
            global_src = _rpd.build_global_source_mask(segm, dilate=3)
        x, y = np.asarray(t['x'], float), np.asarray(t['y'], float)
        ph = aperture_photometry_robust(
            u_sub, err, np.column_stack([x, y]), np.asarray(t['source_id'], int),
            r_aperture=r_ap, r_annulus_in=_rpd.ANN_INNER_FWHM * _rpd.FWHM_POINT_PIX,
            r_annulus_out=_rpd.ANN_OUTER_FWHM * _rpd.FWHM_POINT_PIX,
            bad_mask=bkgd['full_bad'], global_source_mask=global_src, segm=segm)
        apc = np.asarray(t['ap_corr'], float)
        flux = np.asarray(ph['flux_bkgsub'], float) * apc
        flux_err = np.asarray(ph['flux_err'], float) * apc
        with np.errstate(invalid='ignore', divide='ignore'):
            safe = np.where(flux > 0, flux, np.nan)
            t['flux_aper_dumo'] = flux
            t['flux_aper_dumo_err'] = flux_err
            t['mag_aper_dumo'] = -2.5 * np.log10(safe) + zp_ab
            t['mag_aper_dumo_err'] = 1.0857 * flux_err / safe
        t['dumo_n_jump'] = roman_dumo.count_in_apertures(jump, x, y, r_ap)
        t['dumo_n_replaced'] = roman_dumo.count_in_apertures(replaced, x, y, r_ap)
    return u_sub


def _dumo_ratios(pts, diag, snr_min=50.0):
    """Median data+dumo / data flux of the clean SNR >= snr_min point sources."""
    for name, a, b in (('aper', 'flux_aper_dumo', 'flux_aper'),
                       ('psf', 'flux_psf_dumo', 'flux_psf')):
        diag[f'dumo_{name}_ratio'] = float('nan')
        diag[f'n_dumo_{name}_ratio'] = 0
        if pts is None or len(pts) == 0 or a not in pts.colnames:
            continue
        ref = pts[b] if b in pts.colnames else pts['flux_corrected']
        snr = pts['snr_apcorr'] if 'snr_apcorr' in pts.colnames else pts['snr']
        with np.errstate(invalid='ignore', divide='ignore'):
            q = np.asarray(pts[a], float) / np.asarray(ref, float)
            ok = np.isfinite(q) & (np.asarray(snr, float) >= snr_min) & (np.asarray(ref, float) > 0)
        if name == 'psf' and 'flux_method' in pts.colnames:
            ok &= np.asarray(pts['flux_method']) == 'psf'
        if ok.any():
            diag[f'dumo_{name}_ratio'] = float(np.median(q[ok]))
            diag[f'n_dumo_{name}_ratio'] = int(ok.sum())


def _apply_psf_photometry(pts_phot, bs_phot, bkgd, err, dq, segm_p, epsf_arr,
                          oversampling, zp_ab, diag, grid=None, u_sub=None):
    """Replace the aperture fluxes of both point tables with ePSF fluxes, in place.

    flux_corrected / mag_ab / mag_err become the ePSF flux scaled to the
    aperture-corrected scale (one factor per SCA from clean stars, so the
    zeropoint is unchanged). The aperture values stay as flux_aper,
    flux_aper_err, mag_aper, mag_aper_err. Rows whose fit fails keep the
    aperture values (flux_method 'aper').

    `grid` (roman_epsf_lib.EPSFGrid, --epsf-lib) fits each star with the
    library ePSF interpolated to its position instead of epsf_arr. Either
    way, diag['psf_fit_rows'] gets the fit quality per SCA zone
    (roman_epsf_lib.fit_quality_rows; {exp}_psf_fit.csv).

    mag_psf / mag_psf_err are the ePSF-only magnitudes (NaN where the fit
    failed). With `u_sub` (background-subtracted data + dumo) the same fit
    runs there: flux_psf_dumo(_err) like flux_psf, mag_psf_dumo(_err) like
    mag_psf (NaN unless both fits worked).
    """
    import roman_epsf
    import roman_epsf_lib
    bad = bkgd['bad_mask'] if bkgd.get('hot_mask') is None else (bkgd['bad_mask'] | bkgd['hot_mask'])
    mask, saturated = roman_epsf.psf_fit_mask(dq, bad)
    # A library ePSF with bright-star wings (roman_epsf_lib, issue #191):
    # saturated stars are fitted in a box that grows with the saturated core.
    sat_half_max = grid.half - 2 if grid is not None and grid.wings else None
    if grid is not None:
        psf_for = grid.at
    else:
        _sampler = roman_epsf.epsf_sampler(epsf_arr, oversampling)
        psf_for = lambda xs, ys: _sampler  # noqa: E731
    fits_ = {}
    for name, t in (('point', pts_phot), ('bright_star', bs_phot)):
        if t is None or len(t) == 0 or 'x' not in t.colnames:
            continue
        fits_[name] = roman_epsf.psf_photometry(
            t['x'], t['y'], bkgd['data_sub'], err, mask, epsf_arr, oversampling,
            labels=t['source_id'] if 'source_id' in t.colnames else None, segm=segm_p,
            saturated=saturated, recenter=(name == 'bright_star'), psf_for=psf_for,
            sat_half_max=sat_half_max)
    if 'point' in fits_:
        r = fits_['point']
        scale, n_cal = roman_epsf.psf_flux_scale(pts_phot['flux_corrected'], pts_phot['snr'],
                                                 r['flux'], r['masked'], r['ok'])
    else:
        scale, n_cal = float('nan'), 0
    diag['psf_flux_scale'] = scale
    diag['n_psf_scale_stars'] = n_cal
    diag['n_psf_extrapolated'] = 0
    if 'point' in fits_:
        try:
            rows = roman_epsf_lib.fit_quality_rows(
                bkgd['data_sub'], err, mask, fits_['point'], pts_phot['x'], pts_phot['y'],
                pts_phot['snr'], psf=psf_for, lib_zones=None if grid is None else grid.zones)
            diag['psf_fit_rows'] = rows
            sca_row = rows[-1]
            diag['psf_fit_chi2r'] = sca_row['chi2r_med']
            diag['psf_fit_resid'] = sca_row['resid_frac']
            diag['psf_fit_n_flagged'] = sum(1 for r in rows[:-1]
                                            if r['flag'] and r['flag'] != 'few_stars')
        except Exception as exc:
            print(f"[roman_phot] WARNING: {diag.get('detector')}: PSF fit-quality report "
                  f"failed: {type(exc).__name__}: {exc}", file=sys.stderr)
    if not np.isfinite(scale):
        print(f"[roman_phot] WARNING: {diag.get('detector')}: only {n_cal} clean stars to "
              f"scale ePSF fluxes; keeping aperture fluxes", file=sys.stderr)
        return
    for name, t in (('point', pts_phot), ('bright_star', bs_phot)):
        if name not in fits_:
            continue
        r = fits_[name]
        ok = r['ok'] & (r['flux'] > 0)
        for src, dst in (('flux_corrected', 'flux_aper'), ('flux_corrected_err', 'flux_aper_err'),
                         ('mag_ab', 'mag_aper'), ('mag_err', 'mag_aper_err')):
            t[dst] = np.asarray(t[src], float)
        t['flux_psf'] = r['flux']
        t['flux_psf_err'] = r['flux_err']
        t['x_psf'] = r['x']
        t['y_psf'] = r['y']
        t['psf_chi2r'] = r['chi2r']
        t['psf_masked_frac'] = r['masked']
        t['psf_box'] = r['box']
        flux = np.where(ok, scale * r['flux'], t['flux_aper'])
        flux_err = np.where(ok, scale * r['flux_err'], t['flux_aper_err'])
        with np.errstate(invalid='ignore', divide='ignore'):
            safe = np.where(flux > 0, flux, np.nan)
            t['flux_corrected'] = flux
            t['flux_corrected_err'] = flux_err
            t['mag_ab'] = -2.5 * np.log10(safe) + zp_ab
            t['mag_err'] = 1.0857 * flux_err / safe
            t['snr_psf'] = np.where(ok, r['flux'] / r['flux_err'], np.nan)
        t['flux_method'] = np.where(ok, 'psf', 'aper')
        with np.errstate(invalid='ignore', divide='ignore'):
            safe = np.where(ok, scale * r['flux'], np.nan)
            t['mag_psf'] = -2.5 * np.log10(safe) + zp_ab
            t['mag_psf_err'] = 1.0857 * scale * r['flux_err'] / safe
        if u_sub is not None:
            # Exactly the fit above, on data + dumo (same start, box and
            # recentring), so dumo = 0 gives the data fluxes bit for bit. A
            # flux-only fit at the fitted position does not: the fit box is
            # centred on the rounded start position.
            ru = roman_epsf.psf_photometry(
                t['x'], t['y'], u_sub, err, mask, epsf_arr, oversampling,
                labels=t['source_id'] if 'source_id' in t.colnames else None, segm=segm_p,
                saturated=saturated, recenter=(name == 'bright_star'), psf_for=psf_for,
                sat_half_max=sat_half_max)
            uok = ok & ru['ok'] & (ru['flux'] > 0)
            t['flux_psf_dumo'] = np.where(uok, ru['flux'], np.nan)
            t['flux_psf_dumo_err'] = np.where(uok, ru['flux_err'], np.nan)
            t['psf_chi2r_dumo'] = np.where(uok, ru['chi2r'], np.nan)
            with np.errstate(invalid='ignore', divide='ignore'):
                safe = np.where(uok, scale * ru['flux'], np.nan)
                t['mag_psf_dumo'] = -2.5 * np.log10(safe) + zp_ab
                t['mag_psf_dumo_err'] = 1.0857 * scale * ru['flux_err'] / safe
        extrap = ok & (r['masked'] > roman_epsf.PSF_EXTRAP_MASKED)
        t['psf_fit_flag'] = np.where(~ok, 'failed', np.where(extrap, 'extrapolated', ''))
        diag['n_psf_extrapolated'] += int(extrap.sum())
        diag[f'n_psf_failed_{name}'] = int((~ok).sum())


# Fix F outcomes, one summary column each (n_ext_screen_<reason>).
# Fix G (ext_context) adds its own: spike_ray, on_spike, fragment.
_EXT_SCREEN_REASONS = ('size_locus', 'pair', 'star_fan', 'streak', 'masked_border', 'no_core',
                       'edge', 'multi', 'star_blend', 'masked',
                       'spike_ray', 'on_spike', 'fragment')

_DUMO_COUNT_KEYS = ('dumo_n_jump', 'dumo_n_replaced', 'n_dumo_aper_ratio', 'n_dumo_psf_ratio')
_DUMO_FLOAT_KEYS = ('dumo_median_clean', 'dumo_aper_ratio', 'dumo_psf_ratio')

# Columns written to the artifact table (not photometered).
def _add_watermark(fig, dark=True):
    """Stamp creation date and version in the bottom-right corner of fig."""
    import datetime
    date_str = datetime.date.today().isoformat()
    color = '#888888' if dark else '#aaaaaa'
    fig.text(0.99, 0.005, f'{date_str}  roman-phot v{_PHOT_VERSION}',
             ha='right', va='bottom', fontsize=5, color=color,
             transform=fig.transFigure, family='monospace')


def _fp_logo_spot(side='right'):
    """(x, y, height) in focal-plane mm for the Roman logo: centred in the
    empty bottom corner under SCA 9 (side='right' on the East-left
    mosaics) or SCA 18 ('left'), outside SCA 6 / 15."""
    half = _ROMAN_SCA_FULL_SIZE * _ROMAN_PIXEL_SCALE_MM / 2
    outer, inner = (9, 6) if side == 'right' else (18, 15)
    cx_out, cy_out, _ = _WFI_SCA_LAYOUT[outer]
    sign = np.sign(cx_out)
    x_out = cx_out + sign * half
    x_in = _WFI_SCA_LAYOUT[inner][0] + sign * half
    y_top = cy_out - half
    y_bot = min(cy for _, cy, _ in _WFI_SCA_LAYOUT.values()) - half
    return 0.5 * (x_out + x_in), 0.5 * (y_top + y_bot), 0.7 * (y_top - y_bot)


def _add_mosaic_logo(fig, ax, color='white'):
    """Roman logo in the bottom-right corner of a focal-plane mosaic whose
    axes `ax` are in focal-plane mm. Call after tight_layout."""
    import roman_logo
    x, y, h = _fp_logo_spot('right')
    ax.apply_aspect()
    to_fig = ax.transData + fig.transFigure.inverted()
    (fx, fy), (_, fy_top) = to_fig.transform([(x, y), (x, y + h)])
    roman_logo.add_logo(fig, fx, fy, fy_top - fy, ha='center', va='center', color=color)


_ARTIFACT_COLS = ('label', 'x_centroid', 'y_centroid', 'detected_in', 'class',
                  'bs_flag', 'bright_star_id', 'psf_flag', 'fwhm_fit', 'fwhm_fit_err',
                  'fwhm_win_pix', 'flux', 'snr_est', 'ellipticity', 'compactness',
                  'concentration', 'ext_score', 'win_big', 'win_big_excess',
                  # zoo labelling (roman_zoo_label): the rest of the classifier's
                  # numbers, and what --zoo-labels / --class-model did
                  'ext_sig_size', 'ext_sig_conc', 'top2_frac', 'class_source', 'p_galaxy')


def _maybe_crowdphot(data_dn, err_dn, dq, detector, sca_num, filter_name, start_time,
                     photmjsr, pixel_area, wcs_hdr, phot_kwargs, quiet, timer, record,
                     dumo_dn=None):
    """--crowdphot: crowding check, then CrowdPhot.jl on a crowded SCA.

    --crowdphot-image dumo: CrowdPhot fits data + dumo (the uniform-weight ramp
    fit, JUMP_DET pixels handled as for the *_dumo columns: roman_dumo); the
    crowding check stays on data. No dumo array -> data, recorded as an error.

    Returns ((point_table, ext_table, diag) or None, crowd_info). None = run
    roman-phot's own pipeline (not crowded, or CrowdPhot failed: recorded as
    a 'crowdphot' stage error). crowd_info goes into the summary either way.
    """
    import roman_crowdphot as rcp
    mode = phot_kwargs.get('crowdphot', 'off')
    opts = phot_kwargs.get('crowdphot_opts') or {}
    info = {'phot_method': 'roman-phot'}
    with _stage(timer, 'crowd_check'):
        try:
            m = rcp.crowding_metrics(data_dn, dq, wcs_hdr)
            crowded, why = rcp.is_crowded(m, opts)
        except Exception as exc:
            record('crowd_check', exc, 'crowding check')
            m, crowded, why = {}, False, f'check failed: {exc}'
    info.update(crowd_density_median=m.get('density_median', float('nan')),
                crowd_density_p90=m.get('density_p90', float('nan')),
                crowd_density_max=m.get('density_max', float('nan')),
                crowd_box_frac=m.get('crowd_box_frac', float('nan')),
                glat=m.get('glat', float('nan')))
    use = mode == 'on' or crowded
    if not quiet:
        print(f'[roman_phot] SCA {sca_num:02d}: crowding: {why} -> '
              f'{"CrowdPhot" if use else "roman-phot pipeline"}'
              f'{" (--crowdphot on)" if mode == "on" and not crowded else ""}',
              file=sys.stderr)
    if not use:
        return None, info
    image, method = data_dn, 'crowdphot'
    if phot_kwargs.get('crowdphot_image', 'data') == 'dumo':
        if dumo_dn is None:
            record('crowdphot_dumo', RuntimeError('no dumo array in the L2 file'),
                   'CrowdPhot on data + dumo (fitting data instead)')
        else:
            import roman_dumo
            d = DEFAULT_PHOT_PARAMS
            delta, _, _ = roman_dumo.uniform_delta(
                data_dn, dumo_dn, dq, err_dn,
                jumps=phot_kwargs.get('dumo_jumps', d['dumo_jumps']),
                nsigma=float(phot_kwargs.get('dumo_cr_nsigma', d['dumo_cr_nsigma'])),
                frac=float(phot_kwargs.get('dumo_cr_frac', d['dumo_cr_frac'])))
            image, method = data_dn + delta, 'crowdphot (data+dumo)'
            del delta
    slot = rcp.heavy_slot(quiet=quiet, tag=f'sca{sca_num:02d}')
    info['crowdphot_slot_wait_s'] = round(slot.__enter__(), 1)
    try:
        return _crowdphot_in_slot(rcp, image, method, err_dn, dq, detector, sca_num,
                                  filter_name, start_time, photmjsr, pixel_area, opts,
                                  quiet, timer, record, info)
    finally:
        slot.__exit__(None, None, None)


def _crowdphot_in_slot(rcp, image, method, err_dn, dq, detector, sca_num, filter_name,
                       start_time, photmjsr, pixel_area, opts, quiet, timer, record, info):
    """CrowdPhot + its ePSF rebuild on one SCA, inside a heavy_slot."""
    with _stage(timer, 'crowdphot'):
        try:
            pts, run = rcp.run_sca(
                image, err_dn, dq, detector=detector, filter_name=filter_name,
                start_time=start_time, photmjsr=photmjsr, pixel_area=pixel_area,
                opts=opts, quiet=quiet, sca_tag=f'sca{sca_num:02d}')
        except Exception as exc:
            record('crowdphot', exc, 'CrowdPhot (falling back to the roman-phot pipeline)')
            info['phot_method'] = 'roman-phot (crowdphot failed)'
            return None, info
    from astropy.table import Table
    conv = photmjsr if photmjsr else float('nan')
    diag = {
        'detector': detector, 'filter': filter_name,
        # CrowdPhot fits stars on its own background map (per-star bkg = 0);
        # the background-map median replaces this when --bkg-mosaic runs.
        'bkg_level': float('nan'),
        # Residual (data - all fitted stars - background) spread, MJy/sr.
        'bkg_rms_median': 1.4826 * float(run.get('residual_mad', float('nan'))) * conv,
        'n_sources': len(pts), 'n_point_final': len(pts), 'n_extended_final': 0,
        'zp_ab_used': float(pts.meta.get('zp_ab', float('nan'))),
        'crowdphot_passes': run.get('n_passes', 0),
        'crowdphot_failed_fits': run.get('n_failed', 0),
        'crowdphot_epsf': run.get('epsf_ref', ''),
        'crowdphot_t_fit': run.get('t_fit', float('nan')),
    }
    # Quality flags (roman_crowdphot.quality_flags): rows per cp_flag.
    fc = run.get('flag_counts') or {}
    info['crowdphot_n_good'] = fc.get('good', len(pts))
    for k in rcp.FLAG_REASONS:
        info[f'crowdphot_n_{k}'] = fc.get(k, 0)
    info['phot_method'] = method
    info['crowdphot_julia_rss_mb'] = run.get('julia_peak_rss_mb', float('nan'))
    if timer is not None:
        timer.add('crowdphot_julia', run.get('t_wall', float('nan')),
                  peak_rss_mb=run.get('julia_peak_rss_mb', float('nan')))
    if opts.get('epsf', True):
        diag['epsf'] = _crowdphot_epsf(pts, run, image, err_dn, dq, photmjsr, opts, quiet,
                                       timer, record)
        if opts.get('refit_epsf'):
            pts = _crowdphot_refit(rcp, pts, diag, info, image, err_dn, dq, detector, sca_num,
                                   filter_name, start_time, photmjsr, pixel_area, opts, quiet,
                                   timer, record, method)
    return (pts, Table(), diag), info


def _crowdphot_refit(rcp, pts, diag, info, image, err_dn, dq, detector, sca_num, filter_name,
                     start_time, photmjsr, pixel_area, opts, quiet, timer, record, method):
    """--crowdphot-refit-epsf: CrowdPhot again with the SCA's rebuilt ePSF (only when the
    rebuild succeeded, epsf_source 'crowdphot'); the first fit's rows otherwise."""
    arr, einfo = diag.get('epsf') or (None, {})
    if opts.get('refit_psf_file'):
        # a given ePSF (roman_epsf FITS layout) instead of this SCA's rebuild
        from astropy.io import fits as _fits
        with _fits.open(opts['refit_psf_file']) as h:
            arr = np.asarray(h[0].data, float)
            einfo = {'source': 'crowdphot', 'oversampling': int(h[0].header['OVERSAMP'])}
        info['crowdphot_refit_psf'] = os.path.basename(opts['refit_psf_file'])
        import roman_crowd_epsf as _rce
        # report the ePSF that was fitted (epsf_* columns, _epsf.fits), source 'file'
        file_epsf = (arr, {**_rce._metrics(arr, einfo['oversampling']),
                           'oversampling': einfo['oversampling'], 'n_stars': 0, 'source': 'file'})
    else:
        file_epsf = None
    if arr is None or (einfo or {}).get('source') != 'crowdphot':
        record('crowdphot_refit', RuntimeError(f"no rebuilt ePSF ({(einfo or {}).get('source')})"),
               'CrowdPhot refit with the own ePSF (keeping the CRDS-ePSF fit)')
        return pts
    with _stage(timer, 'crowdphot_refit'):
        try:
            new, run = rcp.refit_sca(image, err_dn, dq, arr, int(einfo['oversampling']),
                                     detector=detector, filter_name=filter_name,
                                     start_time=start_time, photmjsr=photmjsr,
                                     pixel_area=pixel_area, opts=opts, quiet=quiet,
                                     sca_tag=f'sca{sca_num:02d}')
        except Exception as exc:
            record('crowdphot_refit', exc, 'CrowdPhot refit with the own ePSF (keeping the CRDS-ePSF fit)')
            return pts
    if file_epsf is not None:
        diag['epsf'] = file_epsf   # report the ePSF that was fitted (epsf_* columns, _epsf.fits)
    conv = photmjsr if photmjsr else float('nan')
    info['crowdphot_n_first_fit'] = len(pts)
    diag.update(n_sources=len(new), n_point_final=len(new),
                zp_ab_used=float(new.meta.get('zp_ab', diag.get('zp_ab_used', float('nan')))),
                bkg_rms_median=1.4826 * float(run.get('residual_mad', float('nan'))) * conv,
                crowdphot_passes=run.get('n_passes', 0), crowdphot_failed_fits=run.get('n_failed', 0),
                crowdphot_epsf='own ePSF (refit)', crowdphot_t_fit=run.get('t_fit', float('nan')))
    fc = run.get('flag_counts') or {}
    info['crowdphot_n_good'] = fc.get('good', len(new))
    for k in rcp.FLAG_REASONS:
        info[f'crowdphot_n_{k}'] = fc.get(k, 0)
    info['phot_method'] = method.replace('crowdphot', 'crowdphot own-ePSF', 1)
    return new


def _crowdphot_epsf(pts, run, image, err_dn, dq, photmjsr, opts, quiet, timer, record):
    """(array, info) for a CrowdPhot SCA, in the layout of the standard path's
    diag['epsf'] (roman_crowd_epsf): CrowdPhot's own seed ePSF, rebuilt from
    neighbour-subtracted stars. (None, {'error': ...}) when that fails."""
    seed = run.get('epsf_seed')
    if seed is None:
        return None, {'error': run.get('epsf_seed_error') or 'no seed ePSF from CrowdPhot',
                      'source': 'crowdphot'}
    import roman_crowd_epsf as rce
    with _stage(timer, 'crowd_epsf'):
        try:
            conv = float(photmjsr) if photmjsr and np.isfinite(photmjsr) else 1.0
            good = np.ones(len(pts), bool)
            if 'cp_flag' in pts.colnames:
                good = np.asarray(pts['cp_flag']).astype(str) == ''
            flux = np.where(good, np.asarray(pts['flux_psf'], float), np.nan)
            mask, _ = roman_epsf_mask(dq, image)
            return rce.estimate(
                np.asarray(image, float) * conv, np.asarray(err_dn, float) * conv, mask,
                np.asarray(pts['x'], float), np.asarray(pts['y'], float), flux,
                np.asarray(pts['snr'], float), seed,
                cycles=int(opts.get('epsf_cycles', 2)),
                max_stars=int(opts.get('epsf_stars', 300)),
                snr_min=opts.get('epsf_min_snr'), quiet=quiet)
        except Exception as exc:
            record('crowd_epsf', exc, 'CrowdPhot ePSF rebuild (reporting the seed ePSF)')
            return seed[0], rce.seed_info(seed[0], seed[1], run)


def roman_epsf_mask(dq, image):
    """(mask, saturated) of the pixels left out of the ePSF fits: DQ bad bits,
    saturation grown, non-finite pixels."""
    import roman_epsf
    import roman_crowdphot as rcp
    bad = ~np.isfinite(image)
    if dq is not None:
        bad |= (np.asarray(dq).astype(np.int64) & rcp.BAD_DQ_BITS) != 0
    return roman_epsf.psf_fit_mask(dq, bad)


def _phot_sca_core(data, dq, err, detector, sca_num, *, phot_kwargs, bkg_kwargs,
                   image_mosaic, quiet, conversion_megajanskys, use_mjy,
                   filter_name, start_time, pixel_area, wcs_hdr, timer, dumo=None,
                   cal_info=None):
    """Photometry + background maps on one SCA's arrays (any input path).

    `cal_info`: the L2's (romancal version, CRDS context); the WFI zp
    correction is skipped for romancal >= 1.2.0 with context >= roman_0102.

    Shared by the S3/local, pre-fetched-array and in-worker MAST paths so they
    can't drift apart. Returns the per-SCA result dict.

    Photometry, the background maps and the image thumbnails are independent:
    if one fails the others are still returned, and the failure is recorded in
    the result's 'stage_errors' list (written to errors.json by the caller).
    """
    if cal_info:
        phot_kwargs = dict(phot_kwargs, l2_cal_info=tuple(cal_info))
    _cal = tuple(cal_info) if cal_info else ('', '')
    data_dn = data  # keep DN/s copy for background maps
    err_dn = err    # and of err, for --crowdphot
    dumo_dn = dumo  # and of dumo, for --crowdphot-image dumo
    if use_mjy and conversion_megajanskys is not None:
        data = data * conversion_megajanskys
        if dumo is not None:
            dumo = dumo * conversion_megajanskys
    if phot_kwargs.get('synth_err'):
        err = None
    elif err is not None and use_mjy and conversion_megajanskys is not None:
        # err is in the same units as the L2 data; keep it consistent with
        # the MJy/sr image it now describes.
        err = err * conversion_megajanskys

    _is_spectroscopic = filter_name.upper() in ('PRISM', 'GRISM')
    if _is_spectroscopic and not quiet:
        print(f'[roman_phot] SCA {sca_num:02d}: {filter_name} is spectroscopic — '
              f'skipping photometry, running background only', file=sys.stderr)
    _bkg_only = phot_kwargs.get('bkg_only', False)
    if _bkg_only and not quiet:
        print(f'[roman_phot] SCA {sca_num:02d}: --bkg-only — skipping photometry',
              file=sys.stderr)

    def _no_phot():
        from astropy.table import Table
        return Table(), Table(), {
            'bkg_level': float('nan'), 'bkg_rms_median': float('nan'),
            'n_point_final': 0, 'n_extended_final': 0, 'zp_ab_used': float('nan')}

    # Failures of the photometry / background-map stages. They no longer drop
    # the SCA: --quiet sends worker stderr to /dev/null, so the caller writes
    # these to errors.json instead.
    stage_errors = []

    def _record(stage, exc, label):
        import traceback as _tb
        stage_errors.append({'stage': stage,
                             'error': f'{type(exc).__name__}: {exc}',
                             'traceback': _tb.format_exc()})
        print(f'[roman_phot] WARNING: {label} failed for SCA {sca_num}: {exc}',
              file=sys.stderr)

    bkg_model = None
    epsf = None
    epsf_lib_stars = None
    psf_fit_rows = None
    art_phot = None
    bs_phot = None
    phot_failed = False
    # --crowdphot auto|on: crowded SCAs go to CrowdPhot.jl instead of the
    # pipeline below (roman_crowdphot). If it fails the pipeline runs.
    crowd_res, crowd_info = None, {}
    if (phot_kwargs.get('crowdphot', 'off') != 'off' and not _is_spectroscopic
            and not _bkg_only and not phot_kwargs.get('use_legacy')):
        crowd_res, crowd_info = _maybe_crowdphot(data_dn, err_dn, dq, detector, sca_num, filter_name,
                                     start_time, conversion_megajanskys, pixel_area,
                                     wcs_hdr, phot_kwargs, quiet, timer, _record,
                                     dumo_dn=dumo_dn)
    if crowd_res is not None:
        pts_phot, ext_phot, diag = crowd_res
        # The ePSF estimated from the SCA's own stars stands in for the standard
        # path's (same files, mosaic and epsf_* columns; epsf_source 'crowdphot').
        epsf = diag.pop('epsf', None)
        if epsf is not None:
            for k in ('fwhm_pix', 'ee50_pix', 'ee80_pix', 'ellipticity', 'n_stars',
                      'oversampling'):
                diag[f'epsf_{k}'] = epsf[1].get(k, float('nan'))
            diag['epsf_reason'] = epsf[1].get('reason') or epsf[1].get('error') or ''
            diag['epsf_source'] = epsf[1].get('source', 'crowdphot') if epsf[0] is not None else ''
        # CrowdPhot's own zeropoint gets the same WFI correction (issue #213).
        import roman_zp_correct
        dmag, table = roman_zp_correct.lookup(phot_kwargs.get('zp_correction'),
                                              filter_name, detector, diag.get('zp_ab_used'),
                                              l2_cal=phot_kwargs.get('l2_cal_info'))
        if dmag:
            for c in pts_phot.colnames:
                if c.startswith('mag_') and not c.endswith('_err'):
                    pts_phot[c] = np.asarray(pts_phot[c], float) + dmag
            pts_phot.meta['zp_ab'] = float(pts_phot.meta.get('zp_ab', float('nan'))) + dmag
            diag['zp_ab_used'] = float(diag['zp_ab_used']) + dmag
        diag['zp_correction_dmag'] = dmag
        diag['zp_correction_table'] = table
    elif _is_spectroscopic or _bkg_only:
        pts_phot, ext_phot, diag = _no_phot()
    else:
        try:
            if phot_kwargs.get('use_legacy'):
                with _stage(timer, 'legacy_phot'):
                    pts_phot, ext_phot, diag = _run_legacy_photometry(data, dq, phot_kwargs)
            else:
                kw = phot_kwargs
                if (use_mjy and conversion_megajanskys is not None
                        and kw.get('zp_ab_fixed') is None):
                    # data is MJy/sr now: CRDS photmjsr gives the DN/s zeropoint,
                    # which would count the conversion twice.
                    from roman_photometry import ROMAN_PIXEL_SCALE_ARCSEC
                    area = (pixel_area if pixel_area and np.isfinite(pixel_area)
                            else (ROMAN_PIXEL_SCALE_ARCSEC / 206265.0) ** 2)
                    kw = dict(kw, zp_ab_mjysr=mosaic_zp_ab(area))
                if crowd_info.get('phot_method') == 'roman-phot (crowdphot failed)':
                    # Crowded SCA back on the pipeline: its stars are blends,
                    # keep them out of the ePSF library.
                    kw = dict(kw, epsf_lib_add=False)
                pts_phot, ext_phot, diag = _run_pointext_photometry(
                    data, err, dq, detector, filter_name, start_time, pixel_area,
                    kw, timer=timer, dumo=dumo, wcs_hdr=wcs_hdr,
                )
                bkg_model = diag.pop('bkg_model', None)
                diag.pop('intermediates', None)
                epsf = diag.pop('epsf', None)
                epsf_lib_stars = diag.pop('epsf_lib_stars', None)
                psf_fit_rows = diag.pop('psf_fit_rows', None)
                art_phot = diag.pop('artifact_table', None)
                bs_phot = diag.pop('bright_star_table', None)
        except Exception as exc:
            # Keep going: the background maps and image thumbnails don't
            # depend on the photometry, so the SCA still shows in the mosaics.
            _record('photometry', exc, 'photometry')
            phot_failed = True
            pts_phot, ext_phot, diag = _no_phot()
    diag.update(crowd_info)

    for tbl in (pts_phot, ext_phot, art_phot, bs_phot):
        if tbl is not None and len(tbl) > 0:
            tbl['sca'] = sca_num
            tbl['detector'] = detector
    with _stage(timer, 'radec'):
        _add_radec(pts_phot, wcs_hdr)
        _add_radec(ext_phot, wcs_hdr)
        _add_radec(art_phot, wcs_hdr)
        _add_radec(bs_phot, wcs_hdr)

    if not quiet and not _is_spectroscopic and not _bkg_only and not phot_failed:
        _nbs = diag.get('n_bright_star_final', 0)
        print(
            f'[roman_phot] SCA {sca_num:02d} ({detector}): '
            f'bkg={diag["bkg_level"]:.3g}  rms={diag["bkg_rms_median"]:.3g}  '
            f'point={diag["n_point_final"]}  extended={diag["n_extended_final"]}  '
            f'bright_star={_nbs}'
            + (f'  depth5={diag["depth_ap"]:.2f}(ap)/{diag.get("depth_psf", float("nan")):.2f}(psf)'
               if 'depth_ap' in diag else ''),
            file=sys.stderr,
        )

    bkg_map_fit = None
    bkg_map_residual = None
    bkg_map_full_fit = None
    bkg_map_full_residual = None
    if bkg_kwargs is not None:
        superpixel_full = bkg_kwargs.get('superpixel_full')
        bkg_kwargs_filtered = {k: v for k, v in bkg_kwargs.items()
                               if k not in ('superpixel_full', 'share_bkg')}
        # --share-bkg: reuse the photometry background (fitted on the MJy/sr
        # image; the estimator is linear, so dividing by the conversion gives
        # the DN/s model) instead of a second iterative Background2D fit.
        # Masks differ slightly (DEFAULT_BAD_BITS vs dq != 0), hence opt-in.
        shared_fit = None
        if bkg_kwargs.get('share_bkg') and bkg_model is not None:
            scale = (conversion_megajanskys
                     if use_mjy and conversion_megajanskys else 1.0)
            shared_fit = np.asarray(bkg_model, dtype=float) / scale
        _bkg_fit_full = None
        _residual_full = None
        with _stage(timer, 'bkg_map'):
            try:
                _res = background_map_one_sca(
                    data_dn, dq, quiet=quiet, return_full=(superpixel_full is not None),
                    bkg_fit=shared_fit, **bkg_kwargs_filtered,
                )
                if superpixel_full is not None:
                    bkg_map_fit, bkg_map_residual, _bkg_fit_full, _, _residual_full = _res
                else:
                    bkg_map_fit, bkg_map_residual = _res
            except Exception as exc:
                _record('bkg_map', exc, 'background map')
        if superpixel_full is not None:
            with _stage(timer, 'bkg_map_fine'):
                try:
                    bkg_map_full_fit, bkg_map_full_residual = background_map_one_sca(
                        data_dn, dq,
                        superpixel=superpixel_full,
                        mask_sigma=bkg_kwargs_filtered.get('mask_sigma', 1.5),
                        dilate_radius=bkg_kwargs_filtered.get('dilate_radius', 20),
                        bkg_poly_degree=bkg_kwargs_filtered.get('bkg_poly_degree', 3),
                        bkg_method=bkg_kwargs_filtered.get('bkg_method', 'mesh'),
                        bkg_fit=_bkg_fit_full,
                        residual=_residual_full,
                        quiet=quiet,
                    )
                except Exception as exc:
                    _record('bkg_map_fine', exc, 'full background map')
        if crowd_res is not None and bkg_map_fit is not None:
            # The map is fitted on the DN/s image: convert like the data.
            finite = bkg_map_fit[np.isfinite(bkg_map_fit)]
            scale = (conversion_megajanskys
                     if use_mjy and conversion_megajanskys is not None else 1.0)
            diag['bkg_level'] = float(np.median(finite)) * scale if len(finite) else float('nan')
        if (_bkg_only or phot_failed) and bkg_map_fit is not None:
            finite = bkg_map_fit[np.isfinite(bkg_map_fit)]
            diag['bkg_level'] = float(np.median(finite)) if len(finite) > 0 else float('nan')
            if bkg_map_residual is not None:
                res_finite = bkg_map_residual[np.isfinite(bkg_map_residual)]
                diag['bkg_rms_median'] = float(np.median(np.abs(res_finite))) if len(res_finite) > 0 else float('nan')

    # WFI flux-scale correction (issue #213) on the image and background
    # products too, so the focal-plane PNGs and the sky levels (summary,
    # zodi/rbt ratios, mosaic_data.npz) agree with the corrected zp_ab. The
    # photometry itself is not scaled: its zp_ab already carries dmag.
    zp_k = _zp_image_scale(diag, phot_kwargs, filter_name, detector)
    if zp_k != 1.0:
        data = data * np.float32(zp_k) if data.dtype == np.float32 else data * zp_k
        bkg_map_fit, bkg_map_residual, bkg_map_full_fit, bkg_map_full_residual = (
            None if m is None else m * zp_k
            for m in (bkg_map_fit, bkg_map_residual, bkg_map_full_fit,
                      bkg_map_full_residual))
        for key in ('bkg_level', 'bkg_rms_median'):
            if key in diag:
                diag[key] = float(diag[key]) * zp_k
    diag['zp_correction_images_k'] = float(zp_k)

    thumb = data[::2, ::2].astype(np.float32) if image_mosaic else None
    stamp = data[::4, ::4].astype(np.float32) if image_mosaic else None
    # Full-resolution copy for the per-SCA overlay so every pixel is visible;
    # the multi-SCA mosaics stay on `thumb`.
    full_image = data.astype(np.float32) if image_mosaic else None
    diag['calibration_software_version'], diag['crds_context'] = _cal

    return {
        'sca': sca_num,
        'detector': detector,
        'point_table': pts_phot,
        'ext_table': ext_phot,
        'artifact_table': art_phot,
        'bright_star_table': bs_phot,
        'epsf': epsf,
        'epsf_lib_stars': epsf_lib_stars,
        'psf_fit_rows': psf_fit_rows,
        'diag': diag,
        'bkg_map_fit': bkg_map_fit,
        'bkg_map_residual': bkg_map_residual,
        'bkg_map_full_fit': bkg_map_full_fit,
        'bkg_map_full_residual': bkg_map_full_residual,
        'thumb': thumb,
        'stamp': stamp,
        'full_image': full_image,
        'conversion_megajanskys': conversion_megajanskys,
        'wcs_hdr': wcs_hdr,
        'start_time': start_time,
        'filter': filter_name,
        'stage_errors': stage_errors,
    }


def _zp_image_scale(diag, phot_kwargs, filter_name, detector):
    """Flux factor 10^(-0.4 dmag) of the WFI correction for this SCA's images
    and background maps (1.0 when off, GRISM/PRISM, 27.5 fallback or a fixed
    zeropoint). Uses the dmag the photometry recorded, else looks it up."""
    dmag = diag.get('zp_correction_dmag')
    if dmag is None:
        if phot_kwargs.get('zp_ab_fixed') is not None:
            return 1.0
        import roman_zp_correct
        dmag, _ = roman_zp_correct.lookup(phot_kwargs.get('zp_correction'),
                                          filter_name, detector,
                                          diag.get('zp_ab_used'),
                                          l2_cal=phot_kwargs.get('l2_cal_info'))
    return float(10.0 ** (-0.4 * float(dmag)))


def _finish_timing(res, timer, sca_num):
    if res is not None:
        t = timer.as_dict()
        t['sca'] = sca_num
        d = res.get('diag') or {}
        t['n_point'] = int(d.get('n_point_final', 0))
        t['n_extended'] = int(d.get('n_extended_final', 0))
        t['n_artifact'] = int(d.get('n_artifact_final', 0))
        fw = d.get('fwhm_psf')
        t['fwhm_psf'] = float(fw) if fw is not None and np.isfinite(fw) else None  # valid JSON
        t['n_detected_point_pass'] = int(d.get('n_detected_point_pass', 0))
        t['n_detected_extended_pass'] = int(d.get('n_detected_extended_pass', 0))
        res['timing'] = t
    return res


def _sca_logger(quiet, tag):
    pid = os.getpid()

    def log(msg):
        if not quiet:
            print(f'[pid {pid}] {tag} {msg}', file=sys.stderr, flush=True)
    return log


def phot_one_sca(uri, filename, *, phot_kwargs, bkg_kwargs=None, png_path=None,
                 image_mosaic=False, quiet=False, use_mjy=True, profile_path=None):
    """Stream one SCA (S3 or local path) and run point+extended photometry.

    Returns a dict with keys: sca, detector, point_table, ext_table, diag,
    bkg_map_fit, bkg_map_residual, bkg_map_full_fit, bkg_map_full_residual,
    thumb, stamp, conversion_megajanskys, timing.
    bkg_map_* are None when bkg_kwargs is None; thumb is None when image_mosaic is False.
    Returns None on failure (logs a warning).
    """
    from roman_view_sca import stream_sca

    sca_num = parse_filename(filename)['sca_num']
    with _quiet_fds(quiet), _maybe_cprofile(profile_path):
        timer = StageTimer(f'sca{sca_num:02d}', echo=_sca_logger(quiet, filename[-30:]))
        try:
            with timer.stage('stream'):
                data, detector, _wcs_hdr, dq, err, conversion_megajanskys, meta = stream_sca(
                    uri, filename, return_meta=True, dumo=_want_dumo(phot_kwargs))
        except Exception as exc:
            print(f'[roman_phot] WARNING: failed to stream {filename}: {exc}', file=sys.stderr)
            return None

        parsed = parse_filename(filename)
        res = _phot_sca_core(
            data, dq, err, detector, sca_num, dumo=meta.get('dumo'),
            phot_kwargs=phot_kwargs, bkg_kwargs=bkg_kwargs,
            image_mosaic=image_mosaic, quiet=quiet,
            conversion_megajanskys=conversion_megajanskys, use_mjy=use_mjy,
            filter_name=meta.get('filter_name') or parsed['filter'].upper(),
            start_time=meta.get('start_time') or '2027-01-01T00:00:00',
            pixel_area=meta.get('pixel_area'),
            wcs_hdr=_wcs_hdr, timer=timer, cal_info=meta.get('cal_info'),
        )
        return _finish_timing(res, timer, sca_num)


def phot_one_sca_from_arrays(data, dq, detector, sca_num, *,
                              phot_kwargs, bkg_kwargs=None,
                              png_path=None, image_mosaic=False, quiet=False,
                              conversion_megajanskys=None, use_mjy=True,
                              filter_name='UNKNOWN', start_time='2027-01-01T00:00:00',
                              pixel_area=None, wcs_hdr=None, err=None, dumo=None,
                              profile_path=None, cal_info=None):
    """Subprocess worker: run photometry on pre-loaded arrays (MAST --prefetch path).

    Like `phot_one_sca` but receives numpy arrays directly instead of
    streaming. Returns the same dict structure as `phot_one_sca`, or None.
    """
    with _quiet_fds(quiet), _maybe_cprofile(profile_path):
        timer = StageTimer(f'sca{sca_num:02d}', echo=_sca_logger(quiet, f'SCA{sca_num:02d}'))
        res = _phot_sca_core(
            data, dq, err, detector, sca_num, dumo=dumo,
            phot_kwargs=phot_kwargs, bkg_kwargs=bkg_kwargs,
            image_mosaic=image_mosaic, quiet=quiet,
            conversion_megajanskys=conversion_megajanskys, use_mjy=use_mjy,
            filter_name=filter_name, start_time=start_time, pixel_area=pixel_area,
            wcs_hdr=wcs_hdr, timer=timer, cal_info=cal_info,
        )
        return _finish_timing(res, timer, sca_num)


def _arrays_from_dm(dm, sca_num, dumo=False):
    """Pull the arrays + metadata photometry needs off a materialized DataModel.

    `dumo`: also the uniform-minus-optimal ramp-fit array (float32; None when
    the file has none). Stream it with extra_attrs=('dumo',) so it is
    already in memory."""
    out = {'data': np.asarray(dm.data[...]).astype(np.float32), 'dq': None, 'err': None,
           'dumo': None,
           'detector': f'WFI{sca_num:02d}', 'photcal': None, 'filter_name': 'UNKNOWN',
           'start_time': '2027-01-01T00:00:00', 'pixel_area': None, 'wcs_hdr': None,
           'cal_info': None}
    try:
        from roman_view_sca import l2_cal_info
        out['cal_info'] = l2_cal_info(dm)
    except Exception:
        pass
    try:
        out['dq'] = np.asarray(dm.dq[...])
    except (AttributeError, KeyError):
        pass
    try:
        out['err'] = np.asarray(dm.err[...]).astype(np.float32)
    except (AttributeError, KeyError, TypeError):
        pass
    if dumo:
        try:
            out['dumo'] = np.asarray(dm.dumo[...]).astype(np.float32)
        except (AttributeError, KeyError, TypeError):
            pass
    try:
        out['detector'] = str(dm.meta.instrument.detector)
    except AttributeError:
        pass
    try:
        out['photcal'] = float(dm.meta.photometry.conversion_megajanskys)
    except (AttributeError, KeyError, TypeError):
        pass
    try:
        out['filter_name'] = str(dm.meta.instrument.optical_element).upper()
    except (AttributeError, KeyError):
        pass
    try:
        t = dm.meta.exposure.start_time
        out['start_time'] = t.isot if hasattr(t, 'isot') else str(t)
    except (AttributeError, KeyError):
        pass
    try:
        out['pixel_area'] = float(dm.meta.photometry.pixel_area)
    except (AttributeError, KeyError, TypeError):
        pass
    # SIP WCS was pre-computed by _stream_one_sca while the ASDF file was
    # still open; recomputing here would race against the 60 s URL expiry.
    try:
        from roman_fits import get_sip_wcs
        out['wcs_hdr'] = get_sip_wcs(dm)
    except Exception:
        pass
    return out


# One authenticated MastMissions per worker process, reused for every SCA
# (and every exposure) the worker handles. Keyed by server URL.
_WORKER_MISSIONS = {}


def _worker_missions(server=None, fresh=False):
    if fresh or server not in _WORKER_MISSIONS:
        from roman_mast import connect
        _WORKER_MISSIONS[server] = connect(server=server)
    return _WORKER_MISSIONS[server]


def phot_one_sca_mast(sca_num, filename, *, phot_kwargs, bkg_kwargs=None,
                      image_mosaic=False, quiet=False, use_mjy=True,
                      server=None, retries=2, profile_path=None, missions=None):
    """Subprocess worker: stream one SCA from MAST *in this worker*, then photometer.

    Each worker mints and consumes its own pre-signed URL within seconds, so
    the 60 s expiry trap doesn't apply, nothing is pickled across processes,
    and network reads overlap with other workers' compute. Transient stream
    failures (fsspec surfaces them as bare FileNotFoundError(url)) are retried
    with backoff; the last retry re-authenticates. With `missions` (a
    roman_mast.LocalMissions, from --l2-dir) the SCA is read from local disk.
    """
    import roman_fits
    from roman_mast import close_streams

    with _quiet_fds(quiet), _maybe_cprofile(profile_path):
        timer = StageTimer(f'sca{sca_num:02d}', echo=_sca_logger(quiet, filename[-30:]))
        dm = None
        with timer.stage('stream'):
            local = missions
            for attempt in range(retries + 1):
                if local is not None:
                    missions = local
                else:
                    try:
                        missions = _worker_missions(
                            server, fresh=(attempt > 0 and attempt == retries))
                    except Exception as exc:
                        print(f'[roman_phot] WARNING: MAST auth failed in worker: {exc}',
                              file=sys.stderr)
                        missions = None
                if missions is not None:
                    sub = {}
                    _, dm = roman_fits._stream_one_sca(
                        sca_num, filename, missions, sub,
                        extra_attrs=('dumo',) if _want_dumo(phot_kwargs) else ())
                    for k, v in sub.items():
                        timer.add(f'stream.{k}', v)
                    if dm is not None:
                        break
                if attempt < retries:
                    time.sleep(2.0 * (attempt + 1))
        if dm is None:
            print(f'[roman_phot] WARNING: failed to stream SCA {sca_num:02d} ({filename}) '
                  f'after {retries + 1} attempt(s)', file=sys.stderr)
            return None
        try:
            a = _arrays_from_dm(dm, sca_num, dumo=_want_dumo(phot_kwargs))
        finally:
            close_streams({sca_num: dm})
            del dm
        res = _phot_sca_core(
            a['data'], a['dq'], a['err'], a['detector'], sca_num, dumo=a['dumo'],
            phot_kwargs=phot_kwargs, bkg_kwargs=bkg_kwargs,
            image_mosaic=image_mosaic, quiet=quiet,
            conversion_megajanskys=a['photcal'], use_mjy=use_mjy,
            filter_name=a['filter_name'], start_time=a['start_time'],
            pixel_area=a['pixel_area'], wcs_hdr=a['wcs_hdr'], timer=timer,
            cal_info=a.get('cal_info'),
        )
        return _finish_timing(res, timer, sca_num)


# ---------------------------------------------------------------------------
# Background mapping
# ---------------------------------------------------------------------------

def bin_to_superpixels(data, superpixel):
    """Bin a 2D array into superpixels aligned to detector channels and the 4096×4096 grid.

    Roman detectors have readout channels every 128 columns. Superpixel boundaries
    are aligned to these channels and to the original detector grid (before reference
    pixel removal). For this alignment to respect channel boundaries, `superpixel`
    should divide evenly into 128.

    Parameters
    ----------
    data : ndarray
        2D array to bin (typically with reference pixels removed, so shape ~4088×4088).
    superpixel : int
        Superpixel size in pixels. Should divide evenly into 128 for optimal
        channel alignment.

    Returns
    -------
    binned : ndarray
        2D array of shape (n_chunks, n_chunks) where n_chunks = 4096 // superpixel.
    """
    ny, nx = data.shape
    ref = _ROMAN_REF_PIX
    sp = superpixel
    n_chunks = _ROMAN_SCA_FULL_SIZE // sp

    # Bin edges in original detector coords, then in science-array coords
    bin_edges_orig = np.arange(0, _ROMAN_SCA_FULL_SIZE + 1, sp)
    bin_edges_sci = bin_edges_orig - ref
    row_edges = np.clip(bin_edges_sci, 0, ny)
    col_edges = np.clip(bin_edges_sci, 0, nx)

    binned = np.full((n_chunks, n_chunks), np.nan)

    # --- Identify the interior range of fully-covered superpixels ---------
    # A superpixel i is "full" in rows if row_edges[i+1] - row_edges[i] == sp
    # AND its start in science coords equals bin_edges_sci[i] (no clipping).
    # Equivalent: bin_edges_sci[i] >= 0 and bin_edges_sci[i+1] <= ny.
    r_first = int(np.ceil(ref / sp))                    # first fully-covered row bin
    r_last  = (ref + ny) // sp                          # one past last fully-covered
    c_first = int(np.ceil(ref / sp))
    c_last  = (ref + nx) // sp

    # --- Vectorized nanmedian over the interior block ---------------------
    if r_last > r_first and c_last > c_first:
        r0 = r_first * sp - ref
        r1 = r_last  * sp - ref
        c0 = c_first * sp - ref
        c1 = c_last  * sp - ref
        core = data[r0:r1, c0:c1]

        n_r = r_last - r_first
        n_c = c_last - c_first
        # Group each superpixel's pixels along the last axis, then one nanmedian call
        reshaped = (core
                    .reshape(n_r, sp, n_c, sp)
                    .transpose(0, 2, 1, 3)
                    .reshape(n_r, n_c, sp * sp))
        with np.errstate(all='ignore'):
            binned[r_first:r_last, c_first:c_last] = np.nanmedian(reshaped, axis=-1)

    # --- Handle partial edge bins with the original loop ------------------
    row_sizes = row_edges[1:] - row_edges[:-1]
    col_sizes = col_edges[1:] - col_edges[:-1]

    def _edge_indices(first, last, n):
        # Indices that are NOT in the fully-vectorized interior
        return [k for k in range(n) if k < first or k >= last]

    edge_rows = _edge_indices(r_first, r_last, n_chunks)
    edge_cols = _edge_indices(c_first, c_last, n_chunks)

    # Edge rows × all cols
    for i in edge_rows:
        if row_sizes[i] == 0:
            continue
        r0, r1 = row_edges[i], row_edges[i + 1]
        for j in range(n_chunks):
            if col_sizes[j] == 0:
                continue
            c0, c1 = col_edges[j], col_edges[j + 1]
            patch = data[r0:r1, c0:c1]
            if not np.all(np.isnan(patch)):
                binned[i, j] = np.nanmedian(patch)

    # Interior rows × edge cols (avoid double-counting edge rows)
    interior_rows = range(r_first, r_last)
    for i in interior_rows:
        if row_sizes[i] == 0:
            continue
        r0, r1 = row_edges[i], row_edges[i + 1]
        for j in edge_cols:
            if col_sizes[j] == 0:
                continue
            c0, c1 = col_edges[j], col_edges[j + 1]
            patch = data[r0:r1, c0:c1]
            if not np.all(np.isnan(patch)):
                binned[i, j] = np.nanmedian(patch)

    return binned


def background_map_one_sca(data, dq, *, superpixel=512, mask_sigma=1.5,
                            dilate_radius=20, bkg_poly_degree=3,
                            bkg_method='mesh', data_sub=None, quiet=False,
                            return_full=False, bkg_fit=None, residual=None):
    """Compute a superpixel background map for one SCA.

    Steps:
      1. Fit and subtract a background (skipped if data_sub provided).
         bkg_method='mesh'  — Background2D mesh fit (default); follows stray-light structure.
         bkg_method='poly'  — global 2D polynomial fit (degree bkg_poly_degree); faster/simpler.
      2. Mask all sources (point and extended) via a segmentation map with
         binary dilation so halos are fully covered.
      3. Replace masked pixels with NaN.
      4. Bin into superpixels using nanmedian.

    Returns a 2D float array of shape (ny//superpixel, nx//superpixel), or
    None if the image is too small.

    With return_full=True also returns the unbinned bkg_fit, data_sub and the
    source-masked residual; pass bkg_fit + residual back in to bin the same
    image at another superpixel size without re-fitting or re-masking.
    """
    from astropy.stats import sigma_clipped_stats
    from astropy.convolution import Gaussian2DKernel
    from photutils.segmentation import detect_sources
    from roman_photometry import convolve_separable
    from scipy.ndimage import binary_dilation, generate_binary_structure, iterate_structure

    if residual is not None:
        # Same image at another superpixel size: the fit, RMS and source mask
        # don't depend on the binning, so only re-bin.
        n_chunks = _ROMAN_SCA_FULL_SIZE // superpixel
        if not quiet:
            print(f'[roman_phot] bkg map: {n_chunks}×{n_chunks} superpixels (re-binned)',
                  file=sys.stderr)
        return (bin_to_superpixels(bkg_fit.astype(float), superpixel) if bkg_fit is not None
                else None, bin_to_superpixels(residual, superpixel))

    ny, nx = data.shape
    mask = (dq != 0) if dq is not None else np.zeros_like(data, dtype=bool)
    # bkg_fit may be supplied by the caller to skip re-fitting when binning
    # the same image at a second (finer) superpixel scale.

    if data_sub is None and bkg_fit is not None:
        data_sub = data - bkg_fit
    if data_sub is None:
        if bkg_method == 'mesh':
            from roman_photometry import fit_background_iterative
            bkg, _bkg_rms, _src_mask = fit_background_iterative(
                data, bad_mask=mask, box_size=128, filter_size=5,
            )
            bkg_fit = np.asarray(bkg.background, dtype=float)
        else:  # 'poly'
            from astropy.modeling import models, fitting
            poly_init = models.Polynomial2D(degree=bkg_poly_degree)
            fitter = fitting.LinearLSQFitter()
            ds = 4
            y_ds, x_ds = np.mgrid[0:ny:ds, 0:nx:ds]
            valid = ~mask[::ds, ::ds]
            if np.any(valid):
                data_ds = data[::ds, ::ds]
                poly = fitter(poly_init, x_ds[valid], y_ds[valid], data_ds[valid])
                y_full, x_full = np.mgrid[:ny, :nx]
                bkg_fit = poly(x_full, y_full)
            else:
                bkg_fit = np.zeros_like(data, dtype=float)
        data_sub = data - bkg_fit

    # RMS of background residual (sigma-clipped, excluding bad pixels)
    residuals = data_sub[~mask] if np.any(~mask) else data_sub.ravel()
    residuals = residuals[np.isfinite(residuals)]
    _, _, rms = sigma_clipped_stats(residuals, sigma=5.0)

    # Build source mask via segmentation
    src_mask = np.zeros_like(mask)
    try:
        kernel = Gaussian2DKernel(x_stddev=2.0)
        # == astropy convolve(data_sub, kernel, mask=mask, nan_treatment='fill',
        # preserve_nan=False), as two 1-D passes (~7x faster at 17x17).
        conv = convolve_separable(data_sub, kernel, mask=mask)
        segmap = detect_sources(conv, mask_sigma * rms, n_pixels=5)
        if segmap is not None:
            # Single-pass dilation with a pre-expanded disk avoids dilate_radius
            # serial GIL-holding iterations over the full array.
            disk = iterate_structure(generate_binary_structure(2, 1), dilate_radius)
            src_mask = binary_dilation(segmap.data > 0, structure=disk)
    except Exception as exc:
        print(f'[roman_phot] WARNING: source masking skipped: {exc}', file=sys.stderr)

    # Apply combined mask as NaN
    residual = data_sub.astype(float)
    residual[mask | src_mask] = np.nan

    # Bin into superpixels
    binned_residual = bin_to_superpixels(residual, superpixel)
    binned_fit = bin_to_superpixels(bkg_fit.astype(float), superpixel) if bkg_fit is not None else None

    n_src = int(np.sum(src_mask))
    n_tot = src_mask.size
    n_chunks = _ROMAN_SCA_FULL_SIZE // superpixel
    if not quiet:
        print(
            f'[roman_phot] bkg map: {n_chunks}×{n_chunks} superpixels  '
            f'source mask={100*n_src/n_tot:.1f}%  rms={rms:.4g}',
            file=sys.stderr,
        )
    if return_full:
        # Return unbinned bkg_fit + data_sub + masked residual so a caller can
        # bin at another superpixel size without re-fitting or re-masking.
        return binned_fit, binned_residual, bkg_fit, data_sub, residual
    return binned_fit, binned_residual


def _superpixel_sky(results, superpixel):
    """RA/Dec (deg) of every background-map superpixel centre, per SCA with a
    WCS: (ras, decs, results-with-WCS), so predictions line up cell-for-cell
    with bkg_map_fit."""
    from astropy.wcs import WCS

    # Superpixel centres in science-array pixels; bins follow the 4096 grid
    # before reference-pixel removal, as in bin_to_superpixels.
    n = _ROMAN_SCA_FULL_SIZE // superpixel
    c = (np.arange(n) + 0.5) * superpixel - _ROMAN_REF_PIX - 0.5
    xx, yy = np.meshgrid(c, c)
    ras, decs, scas = [], [], []
    for r in results:
        if r.get('wcs_hdr') is None:
            continue
        try:
            sky = WCS(r['wcs_hdr']).pixel_to_world(xx, yy)
        except Exception:
            continue
        ras.append(sky.ra.deg)
        decs.append(sky.dec.deg)
        scas.append(r)
    return ras, decs, scas


def _sky_photmjsr(r):
    """DN/s -> MJy/sr for comparing r's background with the sky models: the
    L2 conversion, or for GRISM/PRISM (none in L2) the one derived from their
    CRDS effective areas. Images and catalogs stay in their own units."""
    import roman_zodi
    return r.get('conversion_megajanskys') or roman_zodi.dispersed_photmjsr(
        r.get('filter'), r.get('sca'))


def _set_bkg_fit_mjysr(r):
    """r['bkg_fit_mjysr']: measured sky (MJy/sr), median of bkg_map_fit."""
    bkg, conv = r.get('bkg_map_fit'), _sky_photmjsr(r)
    if bkg is not None and conv and np.isfinite(bkg).any():
        r['bkg_fit_mjysr'] = float(np.nanmedian(bkg)) * conv


def predict_zodi_maps(results, superpixel, quiet=False):
    """Predicted zodiacal light (MJy/sr) on the background-map superpixel grid.

    One zodipy call covers every superpixel centre of every SCA (same filter
    and time), so the maps line up cell-for-cell with bkg_map_fit. Sets
    r['zodi_mjysr'] (SCA median) and r['bkg_fit_mjysr'] (measured, from
    bkg_map_fit) on each result. Returns ({sca: map}, info) or ({}, None) when
    zodipy is missing or nothing has a WCS.
    """
    import roman_zodi
    if not roman_zodi.available():
        if not quiet:
            print('[roman_phot] zodipy not installed; skipping zodi prediction '
                  '(pip install zodipy)', file=sys.stderr)
        return {}, None
    ras, decs, scas = _superpixel_sky(results, superpixel)
    if not scas:
        return {}, None
    ref = scas[0]
    vals, info = roman_zodi.zodi_mjysr(np.stack(ras), np.stack(decs), ref['start_time'],
                                       ref.get('filter', 'UNKNOWN'))
    if not np.isfinite(vals).any():   # dark: no band to predict
        return {}, info
    maps = {}
    for r, m in zip(scas, vals):
        maps[r['sca']] = m
        r['zodi_mjysr'] = float(np.nanmedian(m)) if np.isfinite(m).any() else float('nan')
        _set_bkg_fit_mjysr(r)
    return maps, info


def _zodi_summary(results, info):
    """Exposure-level zodi columns for the metadata CSV (medians over SCAs)."""
    if info is None:
        return None
    zodi = np.array([r.get('zodi_mjysr', np.nan) for r in results], float)
    meas = np.array([r.get('bkg_fit_mjysr', np.nan) for r in results], float)
    ratio = meas / zodi
    return {'zodi_exp_mjysr': float(np.nanmedian(zodi)) if np.isfinite(zodi).any() else None,
            'bkg_over_zodi_exp': float(np.nanmedian(ratio)) if np.isfinite(ratio).any() else None,
            'zodi_filter': info['filter'], 'zodi_model': info['model'],
            'zodi_extrap_frac': info['extrap_frac']}


_RBT_PARTS = ('zodi', 'ism', 'thermal')


def predict_rbt_maps(results, superpixel, quiet=False):
    """Predicted total sky background (MJy/sr) from the STScI Roman Background
    Tool cache (roman_rbt: zodi + in-field galactic light + telescope thermal)
    on the same superpixel grid as predict_zodi_maps. Sets r['rbt_mjysr'] and
    r['rbt_{zodi,ism,thermal}_mjysr'] (SCA medians) and r['bkg_fit_mjysr'].
    Returns ({sca: total map}, info) or ({}, None) when nothing has a WCS.
    """
    import roman_rbt
    ras, decs, scas = _superpixel_sky(results, superpixel)
    if not scas:
        return {}, None
    ref = scas[0]
    comps, info = roman_rbt.rbt_mjysr(np.stack(ras), np.stack(decs), ref['start_time'],
                                      ref.get('filter', 'UNKNOWN'))
    if not np.isfinite(comps['total']).any():   # dark, or no band to predict
        return {}, info
    maps = {}
    for i, r in enumerate(scas):
        m = comps['total'][i]
        maps[r['sca']] = m
        for key, arr in (('rbt_mjysr', m),
                         *((f'rbt_{k}_mjysr', comps[k][i]) for k in _RBT_PARTS)):
            r[key] = float(np.nanmedian(arr)) if np.isfinite(arr).any() else float('nan')
        _set_bkg_fit_mjysr(r)
    return maps, info


def _rbt_summary(results, info):
    """Exposure-level rbt columns for the metadata CSV (medians over SCAs)."""
    if info is None:
        return None

    def med(key):
        v = np.array([r.get(key, np.nan) for r in results], float)
        return float(np.nanmedian(v)) if np.isfinite(v).any() else None

    tot = np.array([r.get('rbt_mjysr', np.nan) for r in results], float)
    meas = np.array([r.get('bkg_fit_mjysr', np.nan) for r in results], float)
    ratio = meas / tot
    return {'rbt_exp_mjysr': med('rbt_mjysr'),
            **{f'rbt_{k}_exp_mjysr': med(f'rbt_{k}_mjysr') for k in _RBT_PARTS},
            'bkg_over_rbt_exp': float(np.nanmedian(ratio)) if np.isfinite(ratio).any() else None,
            'rbt_model': info['model'], 'rbt_day': info['day']}


def _write_exposure_metadata_csv(out_path, *, ra=None, dec=None, exp_start=None,
                                 pitch=None, roll=None, pa_v3=None, exp_label=None,
                                 zodi=None, rbt=None, footprint=None, exp_end=None,
                                 nea=None, yaw=None, quiet=False):
    """Write a small per-exposure metadata CSV: RA/DEC, ecliptic, galactic, time,
    pitch, roll, PA_V3, the guiding NEA (`nea`, roman_nea.nea_stats), the
    focal-plane zodi and rbt predictions (`zodi`, `rbt`,
    see _zodi_summary / _rbt_summary) and the sources' sky footprint
    (`footprint`, roman_sky.footprint_metadata: roman-sky reads it instead of
    the source tables)."""
    import csv
    row = {'exp_label': exp_label,
           'exp_start': str(exp_start).split('.')[0] if exp_start is not None else '',
           'ra_deg': ra, 'dec_deg': dec,
           'ecl_lon_deg': None, 'ecl_lat_deg': None,
           'gal_l_deg': None, 'gal_b_deg': None,
           'pitch_deg': pitch, 'roll_deg': roll, 'pa_v3_deg': pa_v3,
           'yaw_deg': yaw,
           'exp_end': str(exp_end).split('.')[0] if exp_end is not None else '',
           'nea_epsilon_mas': None, 'nea_delta_mas': None, 'nea_zeta_mas': None,
           'nea_n_samples': None,
           # Always present so the batch run index keeps one schema.
           'zodi_exp_mjysr': None, 'bkg_over_zodi_exp': None, 'zodi_filter': None,
           'zodi_model': None, 'zodi_extrap_frac': None,
           'rbt_exp_mjysr': None, 'rbt_zodi_exp_mjysr': None, 'rbt_ism_exp_mjysr': None,
           'rbt_thermal_exp_mjysr': None, 'bkg_over_rbt_exp': None, 'rbt_model': None,
           'rbt_day': None}
    row.update(nea or {})
    row.update(zodi or {})
    row.update(rbt or {})
    row.update(footprint or {})
    if ra is not None and dec is not None:
        try:
            from astropy.coordinates import SkyCoord
            import astropy.units as u
            c = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, frame='icrs')
            ecl = c.barycentrictrueecliptic
            gal = c.galactic
            row['ecl_lon_deg'] = float(ecl.lon.deg)
            row['ecl_lat_deg'] = float(ecl.lat.deg)
            row['gal_l_deg']   = float(gal.l.deg)
            row['gal_b_deg']   = float(gal.b.deg)
        except Exception:
            pass
    with open(out_path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(row.keys()))
        w.writeheader()
        w.writerow({k: ('' if v is None else v) for k, v in row.items()})
    if not quiet:
        print(f'[roman_phot] exposure metadata -> {out_path}', file=sys.stderr)


def make_image_mosaic_png(sca_thumbs, out_path, *, title=None, ra=None, dec=None,
                          exp_start=None, pitch=None, roll=None, nea=None, quiet=False,
                          unit='MJy/sr', fig_w=14.0, dpi=None):
    """Render a WFI focal-plane image mosaic from decimated SCA thumbnails.

    Parameters
    ----------
    sca_thumbs : dict
        SCA number → 2D float32 array decimated by 4 in each axis (or None).
    out_path : str
        Destination PNG path.
    title : str or None
        Figure title.
    ra : float or None
        Right Ascension in degrees.
    dec : float or None
        Declination in degrees.
    exp_start : str or None
        Exposure start time.
    pitch : float or None
        Sun-relative pitch angle in degrees.
    roll : float or None
        Off-normal roll angle in degrees.
    nea : dict or None
        Guiding noise-equivalent angles (roman_nea.nea_stats), shown on the
        pitch/roll line.
    quiet : bool
        Suppress output messages.
    """
    import matplotlib.pyplot as plt
    import matplotlib.cm as cm
    from matplotlib.patches import Rectangle
    from astropy.visualization import simple_norm

    # Set Times font globally for this plot
    plt.rcParams['font.family'] = 'serif'
    plt.rcParams['font.serif'] = ['Times New Roman', 'Times', 'DejaVu Serif']

    thumbs = {k: v for k, v in sca_thumbs.items() if v is not None}
    if not thumbs:
        if not quiet:
            print('[roman_phot] WARNING: no image thumbnails to render; skipping image mosaic',
                  file=sys.stderr)
        return

    all_data = np.concatenate([v.ravel() for v in thumbs.values()])
    # Dynamic stretch: 0.5% to 99.5% percentile (filter non-finite values)
    finite_data = all_data[np.isfinite(all_data)]
    if len(finite_data) > 0:
        vmin = np.percentile(finite_data, 0.5)
        vmax = np.percentile(finite_data, 99.5)
    else:
        vmin, vmax = 0, 1
    # Never use a minimum less than 0.05
    vmin = max(vmin, 0.05)
    norm = simple_norm(all_data, 'asinh', vmin=vmin, vmax=vmax)

    half = _ROMAN_SCA_FULL_SIZE * _ROMAN_PIXEL_SCALE_MM / 2  # 20.48 mm

    all_cx = [cx for cx, _, _ in _WFI_SCA_LAYOUT.values()]
    all_cy = [cy for _, cy, _ in _WFI_SCA_LAYOUT.values()]
    pad = 5.0
    x_lo = min(all_cx) - half - pad
    x_hi = max(all_cx) + half + pad
    y_lo = min(all_cy) - half - pad
    y_hi = max(all_cy) + half + pad

    aspect = (x_hi - x_lo) / (y_hi - y_lo)
    fig_h = fig_w / aspect
    fig, ax = plt.subplots(figsize=(fig_w, fig_h), facecolor='#1a1a1a')
    ax.set_facecolor('#1a1a1a')
    # Flip horizontal axis: positive RA goes left (East on sky)
    ax.set_xlim(x_hi, x_lo)
    ax.set_ylim(y_lo, y_hi)
    ax.set_aspect('equal')
    ax.set_xticks([])
    ax.set_yticks([])

    for sca_num, (cx_mm, cy_mm, rot) in _WFI_SCA_LAYOUT.items():
        tile = thumbs.get(sca_num)
        has_data = tile is not None

        x0 = cx_mm - half
        x1 = cx_mm + half
        y0 = cy_mm - half
        y1 = cy_mm + half

        if has_data:
            # Flip left-right and top-bottom to correct orientation
            tile = np.fliplr(np.flipud(tile))
            if rot == 180.0:
                tile = np.rot90(tile, 2)
            ax.imshow(tile, extent=[x0, x1, y0, y1],
                      origin='upper', cmap='viridis', norm=norm,
                      interpolation='nearest', aspect='auto')

        rect = Rectangle(
            (x0, y0), x1 - x0, y1 - y0,
            linewidth=0.6,
            edgecolor='#555555' if has_data else '#333333',
            facecolor='none',
        )
        ax.add_patch(rect)
        # SCA label just outside the top of the box
        ax.text(cx_mm, y1 + 0.5, f'WFI{sca_num:02d}',
                ha='center', va='bottom', fontsize=7,
                color='#888888' if has_data else '#555555',
                fontweight='bold')

    # Add colorbar inside the plot area
    sm = cm.ScalarMappable(norm=norm, cmap='viridis')
    cbar = fig.colorbar(sm, ax=ax, fraction=0.02, pad=0.02, location='right')
    cbar.set_label(unit, color='white', fontsize=10)
    cbar.ax.yaxis.set_tick_params(color='white')
    plt.setp(cbar.ax.yaxis.get_ticklabels(), color='white')

    # Title inside the plot area, lowered by ~100 pixels
    # Convert 100 pixels to data coordinates (approximate)
    fig_dpi = dpi if dpi is not None else round(300 * fig_w / 14.0)
    fig_height_inches = fig_h
    y_range = y_hi - y_lo
    offset_data = 100 / round(300 * fig_w / 14.0) * y_range / fig_height_inches

    title_text = title or 'Roman WFI'
    lines = _mosaic_title_lines(ra=ra, dec=dec, exp_start=exp_start,
                                pitch=pitch, roll=roll, nea=nea)
    if lines:
        title_text += '\n' + '\n'.join(lines)

    ax.text(0.5 * (x_hi + x_lo), y_hi - offset_data,
            title_text,
            color='white', fontsize=12, ha='center', va='top',
            transform=ax.transData, family='serif')

    ax.axis('off')
    fig.tight_layout()
    _add_mosaic_logo(fig, ax)
    _add_watermark(fig)
    fig.savefig(out_path, dpi=fig_dpi, facecolor=fig.get_facecolor())
    plt.close(fig)
    if not quiet:
        print(f'[roman_phot] image mosaic -> {out_path}', file=sys.stderr)


def _mosaic_title_lines(*, ra=None, dec=None, exp_start=None, pitch=None,
                        roll=None, nea=None):
    """Metadata lines under the image-mosaic title (also used by roman-color).

    RA/DEC/start, then ecliptic + galactic l/b, then pitch/roll and the
    guiding NEA (roman_nea); a line is left out when none of its values are
    known.
    """
    lines = []

    # First line: RA, DEC, exp_start
    if ra is not None or dec is not None or exp_start is not None:
        line1_info = []
        if ra is not None:
            line1_info.append(f'RA: {ra:.3f}°')
        if dec is not None:
            line1_info.append(f'DEC: {dec:.3f}°')
        if exp_start is not None:
            # Truncate to nearest second (remove microseconds if present)
            exp_start_str = str(exp_start).split('.')[0]
            line1_info.append(f'Start: {exp_start_str}')
        if line1_info:
            lines.append('  |  '.join(line1_info))

    # Ecliptic / Galactic coords derived from RA/DEC
    if ra is not None and dec is not None:
        try:
            from astropy.coordinates import SkyCoord
            import astropy.units as u
            c = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, frame='icrs')
            ecl = c.barycentrictrueecliptic
            gal = c.galactic
            lines.append(
                f'Ecl l/b: {ecl.lon.deg:.2f}°, {ecl.lat.deg:.2f}°  |  '
                f'Gal l/b: {gal.l.deg:.2f}°, {gal.b.deg:.2f}°'
            )
        except Exception:
            pass

    # Second line: pitch, roll, guiding NEA
    line2 = _pitch_roll_line(pitch, roll, nea)
    if line2:
        lines.append(line2)
    return lines


def _pitch_roll_line(pitch=None, roll=None, nea=None):
    """'Pitch: …°  |  Roll: …°  |  NEA ε/δ/ζ: … mas' for the mosaic titles
    (nea = roman_nea.nea_stats dict); None when nothing is known."""
    info = []
    if pitch is not None:
        info.append(f'Pitch: {pitch:.3f}°')
    if roll is not None:
        info.append(f'Roll: {roll:.3f}°')
    if nea:
        import roman_nea
        txt = roman_nea.nea_text(nea)
        if txt:
            info.append(txt)
    return '  |  '.join(info) if info else None


_GAIA_COLS = [
    'source_id', 'ra', 'dec', 'pmra', 'pmdec', 'ref_epoch',
    'phot_g_mean_mag', 'phot_rp_mean_mag',
]
_GAIA_PAGE_SIZE = 5000


def query_gaia_region(ra_deg, dec_deg, radius_deg, *, g_limit=21.0):
    """Gaia DR3 cone search via MAST, paged; returns an astropy Table of _GAIA_COLS."""
    from astropy.coordinates import SkyCoord
    from astropy.table import Table, vstack
    import astropy.units as u
    from astroquery.mast import Catalogs

    coords = SkyCoord(ra=ra_deg, dec=dec_deg, unit='deg')
    # astroquery 2026.x defaults the catalog to 'dbo.gaia_source', which
    # MAST rejects for this collection; older releases don't take the
    # keyword. Try the explicit name first.
    cat_kw = [{'catalog': 'gaiadr3.gaia_source'}, {}]

    def _query(offset):
        while True:
            try:
                return Catalogs.query_region(
                    coords, radius=radius_deg * u.deg, collection='gaiadr3',
                    select_cols=_GAIA_COLS, limit=_GAIA_PAGE_SIZE, offset=offset,
                    phot_g_mean_mag=f'<{g_limit}', **cat_kw[0])
            except Exception:
                if len(cat_kw) == 1:
                    raise
                cat_kw.pop(0)

    pages = []
    offset = 0
    while True:
        page = _query(offset)
        if len(page) == 0:
            break
        pages.append(page)
        if len(page) < _GAIA_PAGE_SIZE:
            break
        offset += _GAIA_PAGE_SIZE
    return vstack(pages) if pages else Table(names=_GAIA_COLS)


def fetch_gaia_for_sca(wcs_hdr, image_shape, *, g_limit=21.0, cache_path=None,
                       start_time=None, quiet=False):
    """Fetch Gaia DR3 sources for a single SCA footprint via MAST.

    Returns an (N, 2) float32 array of (x, y) pixel positions on the SCA,
    or None if the query fails or WCS is unavailable.

    Parameters
    ----------
    wcs_hdr : FITS header or None
        SIP WCS header from `get_sip_wcs`.
    image_shape : (ny, nx)
    g_limit : float
        Faint magnitude cut in Gaia G band.
    cache_path : str or None
        If given, load from / save to this ECSV file.
    start_time : str or None
        ISO exposure start time for proper-motion propagation.
        If None, positions are used as-is (epoch ~J2016).
    """
    from astropy.wcs import WCS
    from astropy.coordinates import SkyCoord
    from astropy.time import Time
    from astropy.table import Table

    if wcs_hdr is None:
        return None

    wcs = WCS(wcs_hdr)
    ny, nx = image_shape

    # SCA footprint: corners -> bounding circle radius around center.
    corners_xy = np.array([[0, 0], [nx - 1, 0], [nx - 1, ny - 1], [0, ny - 1]])
    corners_sky = wcs.pixel_to_world(corners_xy[:, 0], corners_xy[:, 1])
    center_sky  = wcs.pixel_to_world((nx - 1) / 2, (ny - 1) / 2)
    radius_deg  = float(max(center_sky.separation(c).deg for c in corners_sky)) + 0.02

    if cache_path and os.path.exists(cache_path):
        try:
            gcat = Table.read(cache_path)
            if not quiet:
                print(f'[roman_phot] Gaia: loaded {len(gcat)} sources from cache {cache_path}',
                      file=sys.stderr)
        except Exception as exc:
            if not quiet:
                print(f'[roman_phot] WARNING: could not read Gaia cache {cache_path}: {exc}',
                      file=sys.stderr)
            gcat = None
    else:
        gcat = None

    if gcat is None:
        try:
            gcat = query_gaia_region(center_sky.ra.deg, center_sky.dec.deg, radius_deg,
                                     g_limit=g_limit)
            # Drop rows missing proper-motion data (needed for epoch propagation).
            pm_ok = (np.isfinite(np.asarray(gcat['pmra'],  dtype=float)) &
                     np.isfinite(np.asarray(gcat['pmdec'], dtype=float)))
            gcat = gcat[pm_ok]
            if cache_path:
                # A cache that can't be written (e.g. --gaia-cache-dir not
                # created yet) must not throw away a good query.
                try:
                    os.makedirs(os.path.dirname(cache_path) or '.', exist_ok=True)
                    gcat.write(cache_path, overwrite=True)
                except OSError as exc:
                    if not quiet:
                        print(f'[roman_phot] WARNING: could not write Gaia cache '
                              f'{cache_path}: {exc}', file=sys.stderr)
            if not quiet:
                print(f'[roman_phot] Gaia: queried {len(gcat)} sources '
                      f'(r={radius_deg:.3f} deg, G<{g_limit})', file=sys.stderr)
        except Exception as exc:
            if not quiet:
                print(f'[roman_phot] WARNING: Gaia query failed ({type(exc).__name__}: {exc})',
                      file=sys.stderr)
            return None

    if gcat is None or len(gcat) == 0:
        return None

    try:
        sky_coords = SkyCoord(
            ra=gcat['ra'], dec=gcat['dec'],
            pm_ra_cosdec=gcat['pmra'], pm_dec=gcat['pmdec'],
            obstime=Time(np.asarray(gcat['ref_epoch'], dtype=float), format='jyear'),
        )
        if start_time is not None:
            sky_coords = sky_coords.apply_space_motion(new_obstime=Time(start_time))
        gx, gy = wcs.world_to_pixel_values(
            np.asarray(sky_coords.ra.deg), np.asarray(sky_coords.dec.deg)
        )
    except Exception as exc:
        if not quiet:
            print(f'[roman_phot] WARNING: Gaia projection failed ({exc})', file=sys.stderr)
        return None

    on = (np.isfinite(gx) & np.isfinite(gy) &
          (gx >= 0) & (gx < nx) & (gy >= 0) & (gy < ny))
    if not on.any():
        return None
    if not quiet:
        print(f'[roman_phot] Gaia: {int(on.sum())} sources on SCA', file=sys.stderr)
    return np.column_stack([gx[on], gy[on]]).astype(np.float32)


def _brightest(tbl, n):
    """Return up to the n brightest rows of tbl, sorted by SNR/flux descending.

    NaN-valued rows sort last so they are only included when there are fewer
    than n finite-SNR sources.
    """
    if tbl is None or len(tbl) == 0 or n is None or len(tbl) <= n:
        return tbl
    col = next((c for c in ('flux_corrected', 'kron_flux', 'flux_kron', 'segment_flux')
                if c in tbl.colnames), None)
    if col:
        vals = np.asarray(tbl[col], dtype=float)
        finite_idx = np.flatnonzero(np.isfinite(vals))
        nan_idx    = np.flatnonzero(~np.isfinite(vals))
        sorted_finite = finite_idx[np.argsort(vals[finite_idx])[::-1]]
        order = np.concatenate([sorted_finite, nan_idx])
        return tbl[order[:n]]
    return tbl[:n]


def _extract_morph(tbl):
    """Return (a_pix, b_pix, theta_deg) or None if morphology cols missing.

    photutils SourceCatalog exposes `semimajor_axis` / `semiminor_axis` as
    1-sigma Gaussian widths in pixels and `orientation` in DEGREES, CCW from
    +x (every photutils version; 3.x wraps it to [0, 360)). Tables read back
    from CSV have no units, so unitless orientation is taken as degrees too.
    """
    import numpy as _np
    a_col = next((c for c in ('semimajor_axis', 'semimajor_sigma') if c in tbl.colnames), None)
    b_col = next((c for c in ('semiminor_axis', 'semiminor_sigma') if c in tbl.colnames), None)
    o_col = 'orientation' if 'orientation' in tbl.colnames else None
    if a_col is None or b_col is None or o_col is None:
        return None
    def _v(col):
        return _np.asarray(getattr(tbl[col], 'value', tbl[col]), dtype=float)
    o = tbl[o_col]
    theta = (_np.asarray(o.to_value('deg'), dtype=float) if getattr(o, 'unit', None)
             else _v(o_col))
    return _v(a_col), _v(b_col), theta


def _draw_extended_ellipses(ax, tbl, color, label, *, decimation, ny_full,
                            nsigma=3.0, min_pix=3.0, lw=0.8):
    """Draw one ellipse per extended source; fall back to a square scatter
    when photutils morphology columns aren't in the table.
    Sizes are photutils 1-sigma Gaussian widths x ``nsigma`` (in pixels)."""
    import numpy as _np
    from matplotlib.patches import Ellipse
    if tbl is None or len(tbl) == 0:
        # Still emit a legend entry via an empty scatter so the marker shows.
        ax.scatter([], [], s=50, marker='s', facecolors='none', edgecolors=color,
                   linewidths=lw, label=label)
        return
    xcol = 'x_centroid' if 'x_centroid' in tbl.colnames else 'x'
    ycol = 'y_centroid' if 'y_centroid' in tbl.colnames else 'y'
    if xcol not in tbl.colnames or ycol not in tbl.colnames:
        return
    x = _np.asarray(tbl[xcol], dtype=float) / decimation
    y = ((ny_full - decimation) / decimation
         - _np.asarray(tbl[ycol], dtype=float) / decimation)
    morph = _extract_morph(tbl)
    if morph is None:
        ax.scatter(x, y, s=50, marker='s', facecolors='none', edgecolors=color,
                   linewidths=lw, alpha=0.9, label=label)
        return
    a_pix, b_pix, theta_deg = morph
    # Orientation is CCW from +x in native (y-up) pixels. The axes' data y is
    # the flipud row, ny-1-y: a reflection, so the angle in data coordinates
    # is -theta. matplotlib then maps the inverted (origin='upper') axis to
    # the screen itself, and the source shows its native tilt.
    # (Checked against synthetic sources at known angles.)
    for xi, yi, ai, bi, ti in zip(x, y, a_pix, b_pix, -theta_deg):
        if not (_np.isfinite(ai) and _np.isfinite(bi) and _np.isfinite(ti)):
            continue
        w = max(2.0 * nsigma * ai / decimation, min_pix)
        h = max(2.0 * nsigma * bi / decimation, min_pix)
        ax.add_patch(Ellipse((xi, yi), width=w, height=h, angle=ti,
                             facecolor='none', edgecolor=color,
                             linewidth=lw, alpha=0.9))
    # Legend proxy (matplotlib doesn't auto-label patches added in a loop).
    ax.scatter([], [], s=50, marker='s', facecolors='none', edgecolors=color,
               linewidths=lw, label=label)


_ZOO_TILE = 64      # px per zoo tile after resampling


def zoo_cut(img, x, y, a_pix, *, tile=_ZOO_TILE):
    """One zoo stamp: half-size 3 x the 1-sigma semimajor axis `a_pix` (8-48
    px; 3 px when unknown), resampled to `tile` px. Returns (tile image,
    scale tile/native, stretch peak measured on the native stamp), or None
    when the stamp misses the image."""
    from scipy.ndimage import zoom
    from roman_zoo_stamps import stretch_peak
    ny, nx = img.shape
    half = int(np.clip(np.ceil(3 * (a_pix if np.isfinite(a_pix) else 3)), 8, 48))
    xi, yi = int(round(x)), int(round(y))
    st = np.full((2 * half + 1, 2 * half + 1), np.nan, np.float32)
    y0, y1, x0, x1 = max(yi - half, 0), min(yi + half + 1, ny), max(xi - half, 0), min(xi + half + 1, nx)
    if y1 <= y0 or x1 <= x0:
        return None
    st[y0 - (yi - half):y1 - (yi - half), x0 - (xi - half):x1 - (xi - half)] = img[y0:y1, x0:x1]
    s = tile / st.shape[0]
    return (zoom(np.nan_to_num(st, nan=np.nanmedian(st)), s, order=1)[:tile, :tile],
            s, stretch_peak(st))


def zoo_stretch(im, peak=np.nan):
    """A zoo tile's display values in 0-1: asinh, sky and noise from the
    3-px border, top at the native stamp's `peak` (else the 99.7th
    percentile)."""
    im = im.astype(np.float32)
    border = np.concatenate([im[:3].ravel(), im[-3:].ravel(), im[:, :3].ravel(), im[:, -3:].ravel()])
    sky = np.nanmedian(border)
    noise = 1.4826 * np.nanmedian(np.abs(border - sky)) or 1e-6
    hi = peak - sky if np.isfinite(peak) else np.nanpercentile(im - sky, 99.7)
    v = (im - sky) / max(hi, 5 * noise)
    return np.arcsinh(10 * np.clip(v, -0.05, 1.0)) / np.arcsinh(10)


def extended_zoo_stamps(results, *, max_objects=None, tile=_ZOO_TILE, include_flagged=False):
    """Cut one stamp per extended source from each SCA's full-res image.

    Stamp half-size follows the source (3 x the photutils 1-sigma semimajor
    axis, 8-48 px), then every stamp is resampled to `tile` px so small and
    large galaxies share one grid. Returns a list of dicts sorted brightest
    first (mag_ab, then kron flux): img, sca, x, y, mag, a/b/theta in tile
    px/deg (for the ellipse), ext_score, peak (top of the tile's stretch,
    measured on the native stamp: roman_zoo_stamps.stretch_peak).
    """
    rows = []
    for r in results:
        img = r.get('full_image')
        ext = r.get('ext_table')
        if img is None or ext is None or len(ext) == 0:
            continue
        morph = _extract_morph(ext)
        a, b, th = morph if morph is not None else (np.full(len(ext), 2.0),) * 2 + (np.zeros(len(ext)),)
        mag = (np.asarray(ext['mag_ab'], float) if 'mag_ab' in ext.colnames
               else np.full(len(ext), np.nan))
        flux = (np.asarray(ext['kron_flux'], float) if 'kron_flux' in ext.colnames
                else np.full(len(ext), np.nan))
        score = (np.asarray(ext['ext_score'], float) if 'ext_score' in ext.colnames
                 else np.full(len(ext), np.nan))
        # Fix F/G ext_flag: edge-truncated, multi-object, fragment and
        # spike-crossed rows stay in the catalog but not in the zoo unless
        # asked for ('star_blend'/'masked' rows are real galaxies and are shown).
        flagged = (np.isin(np.asarray(ext['ext_flag']).astype(str),
                           ('edge', 'multi', 'fragment', 'on_spike'))
                   if 'ext_flag' in ext.colnames and not include_flagged
                   else np.zeros(len(ext), bool))
        for i, (x, y) in enumerate(zip(np.asarray(ext['x_centroid'], float),
                                       np.asarray(ext['y_centroid'], float))):
            if not (np.isfinite(x) and np.isfinite(y)) or flagged[i]:
                continue
            cut = zoo_cut(img, x, y, a[i], tile=tile)
            if cut is None:
                continue
            im, s, peak = cut
            rows.append(dict(img=im, sca=r['sca'], x=x, y=y, mag=mag[i], flux=flux[i],
                             a=a[i] * s, b=b[i] * s, theta=th[i], score=score[i],
                             peak=peak))
    key = lambda d: (d['mag'] if np.isfinite(d['mag']) else np.inf,
                     -d['flux'] if np.isfinite(d['flux']) else np.inf)
    rows.sort(key=key)
    return rows[:max_objects] if max_objects else rows


def make_extended_zoo_png(stamps, out_path, *, title=None, ncols=20, page=None,
                          n_pages=None, n_total=None, quiet=False):
    """One page of the extended-source zoo: a grid of resampled stamps,
    each with its own asinh stretch (sky from the stamp border), the Kron
    ellipse orientation (3-sigma photutils ellipse) and SCA / AB mag.
    Tiles are in native detector orientation (x right, y up)."""
    import matplotlib.pyplot as plt
    from matplotlib.patches import Ellipse
    if not stamps:
        return
    plt.rcParams['font.family'] = 'serif'
    n = len(stamps)
    nrows = int(np.ceil(n / ncols))
    t = stamps[0]['img'].shape[0]
    canvas = np.full((nrows * t, ncols * t), np.nan, np.float32)
    for k, s in enumerate(stamps):
        v = zoo_stretch(s['img'], s.get('peak', np.nan))
        r, c = divmod(k, ncols)
        canvas[(nrows - 1 - r) * t:(nrows - r) * t, c * t:(c + 1) * t] = v
    fig_w = ncols * 0.8
    fig, ax = plt.subplots(figsize=(fig_w, fig_w * nrows / ncols + 0.6), facecolor='#111111')
    ax.imshow(canvas, origin='lower', cmap='magma', vmin=0, vmax=1, interpolation='nearest')
    for k, s in enumerate(stamps):
        r, c = divmod(k, ncols)
        cx, cy = c * t + t / 2 - 0.5, (nrows - 1 - r) * t + t / 2 - 0.5
        if np.isfinite(s['a']) and np.isfinite(s['b']) and np.isfinite(s['theta']):
            ax.add_patch(Ellipse((cx, cy), width=min(6 * s['a'], t), height=min(6 * s['b'], t),
                                 angle=s['theta'], facecolor='none', edgecolor='#33ddff',
                                 lw=0.4, alpha=0.7))
        lab = s.get('label') or (f"{s['sca']:02d}"
                                 + (f"  {s['mag']:.1f}" if np.isfinite(s['mag']) else ''))
        ax.text(c * t + 2, (nrows - 1 - r) * t + 2, lab, color='white', fontsize=4.5,
                va='bottom', ha='left', family='monospace')
    for k in range(1, ncols):
        ax.axvline(k * t - 0.5, color='#111111', lw=0.6)
    for k in range(1, nrows):
        ax.axhline(k * t - 0.5, color='#111111', lw=0.6)
    ax.set_axis_off()
    head = title or 'Extended sources'
    if page is not None and n_pages:
        head += f'  —  extended-source zoo, page {page}/{n_pages}'
    if n_total is not None:
        head += f'  ({n_total} objects, brightest first; label = SCA, AB mag)'
    ax.set_title(head, color='white', fontsize=8)
    # Watermark under the grid, not at the figure corner: with bbox 'tight'
    # a corner label keeps the whole (partly empty) canvas.
    import datetime
    ax.text(1.0, -0.004, f'{datetime.date.today().isoformat()}  roman-phot v{_PHOT_VERSION}',
            transform=ax.transAxes, ha='right', va='top', fontsize=5, color='#888888',
            family='monospace')
    fig.savefig(out_path, dpi=150, facecolor=fig.get_facecolor(), bbox_inches='tight', pad_inches=0.05)
    plt.close(fig)
    if not quiet:
        print(f'[roman_phot] extended zoo -> {out_path}', file=sys.stderr)


def _scatter_dots(ax, tbl, color, label, *, decimation, ny_full, px=2.5, fig_dpi=150):
    """One filled dot per row, about `px` output pixels across (overlay PNGs
    are saved at `fig_dpi`): crowded catalogs, where circles cover the image."""
    if tbl is None or len(tbl) == 0:
        return
    x = np.asarray(tbl['x'], dtype=float) / decimation
    y = (ny_full - decimation) / decimation - np.asarray(tbl['y'], dtype=float) / decimation
    size = (px * 72.0 / fig_dpi) ** 2          # marker area in points^2
    ax.scatter(x, y, s=size, marker='o', c=color, linewidths=0, alpha=0.9,
               label=label, rasterized=True)


def make_sca_overlay_png(thumb, point_table, ext_table, out_path, *,
                         art_table=None, bs_table=None,
                         sca_num=None, detector=None, title=None, unit='MJy/sr',
                         decimation=2, quiet=False, gaia_xy=None,
                         max_point=None, max_extended=None,
                         bkg_level=None, bkg_rms=None, crowdphot_mode='good'):
    """Render a single-SCA image with detected sources overlaid and save to PNG.

    CrowdPhot rows (flux_method 'crowdphot', --crowdphot) are drawn as one
    small dot each instead of a circle (an M13 SCA has ~350k of them):
    `crowdphot_mode` 'good' = only rows without a cp_flag
    (roman_crowdphot.quality_flags), 'all' = flagged rows too, in grey.

    Parameters
    ----------
    thumb : 2D ndarray
        Decimated image array (data[::decimation, ::decimation]).
    point_table : astropy Table or None
        Point-source catalog; expected columns x, y or x_centroid, y_centroid.
    ext_table : astropy Table or None
        Extended-source catalog; same column convention.
    out_path : str
        Destination PNG.
    art_table : astropy Table or None
        Artifact catalog (bright-star halos, spikes, etc.); drawn in magenta with 'x' marker.
    decimation : int
        Factor by which thumb was downsampled relative to the full image.
    """
    import matplotlib.pyplot as plt
    from astropy.visualization import simple_norm

    if thumb is None:
        return

    plt.rcParams['font.family'] = 'serif'
    plt.rcParams['font.serif'] = ['Times New Roman', 'Times', 'DejaVu Serif']

    finite = thumb[np.isfinite(thumb)]
    if len(finite):
        # Anchor vmin at bkg_level + 1 x bkg_rms when both are available:
        # matches what the photometry stage measured as sky and lifts the
        # black point just above the noise floor so 1-sigma fluctuations
        # don't crush the display.
        if (bkg_level is not None and np.isfinite(bkg_level)
                and bkg_rms is not None and np.isfinite(bkg_rms)):
            vmin = float(bkg_level) + float(bkg_rms)
        elif bkg_level is not None and np.isfinite(bkg_level):
            vmin = float(bkg_level)
        else:
            vmin = np.percentile(finite, 0.5)
        vmax = np.percentile(finite, 99.5)
        vmin = max(vmin, 0.05)
    else:
        vmin, vmax = 0, 1

    norm = simple_norm(thumb, 'asinh', vmin=vmin, vmax=vmax)

    # Orient to match the focal-plane mosaic: flip up/down so that north is up.
    display = np.flipud(thumb)
    _ny, _nx = display.shape

    # Size the figure so each image pixel maps to at least one output pixel
    # at fig_dpi below (no forced decimation of the display). The image axes
    # fill the full width, so the legend drawn inside them sits on the image;
    # the title and colorbar get a header strip above it. Fonts scale with
    # the width (a full-res SCA is ~27 in wide, a fixed 9 pt is unreadable).
    fig_dpi = 150
    _fig_w = max(7.0, _nx / fig_dpi)
    _img_h = _fig_w * _ny / _nx
    _hdr_h = 0.10 * _fig_w
    _fig_h = _img_h + _hdr_h
    _pt = _fig_w / 7.0          # font scale: 1 at the 7 in minimum width
    fig = plt.figure(figsize=(_fig_w, _fig_h), facecolor='#1a1a1a')
    ax = fig.add_axes([0.0, 0.0, 1.0, _img_h / _fig_h])
    ax.set_facecolor('#1a1a1a')
    im = ax.imshow(display, origin='upper', cmap='cividis', norm=norm,
                   interpolation='nearest', aspect='equal')
    ax.set_xticks([])
    ax.set_yticks([])

    # Full-resolution row count (before decimation) for the y-flip below.
    _ny_full = _ny * decimation

    def _scatter(tbl, color, marker, label, size, lw=0.6):
        from matplotlib.markers import MarkerStyle
        if tbl is None or len(tbl) == 0:
            return
        xcol = 'x_centroid' if 'x_centroid' in tbl.colnames else 'x'
        ycol = 'y_centroid' if 'y_centroid' in tbl.colnames else 'y'
        if xcol not in tbl.colnames:
            return
        x = np.asarray(tbl[xcol], dtype=float) / decimation
        y = ((_ny_full - decimation) / decimation
             - np.asarray(tbl[ycol], dtype=float) / decimation)
        kw = dict(s=size, marker=marker, linewidths=lw, alpha=0.9, label=label)
        if MarkerStyle(marker).is_filled():
            # Outline-only for filled marker shapes.
            kw.update(facecolors='none', edgecolors=color)
        else:
            # 'x', '+', '|', '_' are stroke-only: facecolors='none' hides them.
            kw.update(color=color)
        ax.scatter(x, y, **kw)

    # Bright-star cores come in via ``bs_table`` (separate catalog because
    # their aperture flux is untrustworthy). Older callers may still put them
    # in point_table with bs_flag='bright_star'; peel those out too.
    pt_regular = point_table
    bs_tbl = bs_table
    if point_table is not None and 'bs_flag' in point_table.colnames:
        bs_mask = np.asarray(point_table['bs_flag']) == 'bright_star'
        if bs_mask.any():
            legacy_bs = point_table[bs_mask]
            pt_regular = point_table[~bs_mask]
            if bs_tbl is None or len(bs_tbl) == 0:
                bs_tbl = legacy_bs
            else:
                from astropy.table import vstack as _vstack
                bs_tbl = _vstack([bs_tbl, legacy_bs], metadata_conflicts='silent')

    n_pt_total  = len(pt_regular)  if pt_regular  is not None else 0
    n_ext_total = len(ext_table)   if ext_table   is not None else 0
    n_bs_total  = len(bs_tbl)      if bs_tbl      is not None else 0
    pt_plot  = _brightest(pt_regular, max_point)
    ext_plot = _brightest(ext_table,  max_extended)
    n_pt_plot  = len(pt_plot)  if pt_plot  is not None else 0
    n_ext_plot = len(ext_plot) if ext_plot is not None else 0

    def _pt_label():
        return (f'Point ({n_pt_plot}/{n_pt_total} brightest)'
                if max_point is not None and n_pt_total > n_pt_plot
                else f'Point ({n_pt_total})')

    def _ext_label():
        return (f'Extended ({n_ext_plot}/{n_ext_total} brightest)'
                if max_extended is not None and n_ext_total > n_ext_plot
                else f'Extended ({n_ext_total})')

    # CrowdPhot rows: dots, not circles; flagged rows hidden unless 'all'.
    cp_mask = None
    if (pt_regular is not None and len(pt_regular) and 'flux_method' in pt_regular.colnames):
        cp_mask = np.asarray(pt_regular['flux_method']).astype(str) == 'crowdphot'
        if not cp_mask.any():
            cp_mask = None
    if cp_mask is not None:
        import roman_crowdphot as _rcp
        cp_tbl = pt_regular[cp_mask]
        good = _rcp.good_rows(cp_tbl)
        n_cp, n_good = len(cp_tbl), int(good.sum())
        if crowdphot_mode == 'all' and n_good < n_cp:
            _scatter_dots(ax, cp_tbl[~good], '#9a9a9a', f'CrowdPhot flagged ({n_cp - n_good})',
                          decimation=decimation, ny_full=_ny_full)
        _scatter_dots(ax, cp_tbl[good], '#ff00ff',
                      (f'CrowdPhot ({n_cp})' if n_good == n_cp
                       else f'CrowdPhot, no cp_flag ({n_good} of {n_cp})'),
                      decimation=decimation, ny_full=_ny_full)
        pt_plot = _brightest(pt_regular[~cp_mask], max_point)
        n_pt_total = int((~cp_mask).sum())
        n_pt_plot = len(pt_plot) if pt_plot is not None else 0
    if n_pt_total or cp_mask is None:
        _scatter(pt_plot,  '#ff00ff', 'o', _pt_label(),  30)
    if n_ext_total or cp_mask is None:   # CrowdPhot SCAs have no extended table
        _draw_extended_ellipses(ax, ext_plot, '#ff4dd2', _ext_label(),
                                decimation=decimation, ny_full=_ny_full)
    # _scatter(art_table, '#ff00ff', 'x',
    #          f'Artifact ({0 if art_table is None else len(art_table)})', 30)
    # Bright stars last (on top) and large enough to see over a saturated core.
    _scatter(bs_tbl, '#ff2222', 'o', f'Bright star ({n_bs_total})', 30)

    if gaia_xy is not None and len(gaia_xy) > 0:
        gaia_y_flip = (_ny_full - 1 - gaia_xy[:, 1]) / decimation
        ax.scatter(gaia_xy[:, 0] / decimation, gaia_y_flip,
             s=55, marker='D', facecolors='none', edgecolors='#000000',
             linewidths=1.4, alpha=0.8, label=None)
        ax.scatter(gaia_xy[:, 0] / decimation, gaia_y_flip,
             s=45, marker='D', facecolors='none', edgecolors='#ffffff',
             linewidths=0.6, alpha=0.9, label=f'Gaia DR3 ({len(gaia_xy)})')

    if any(t is not None and len(t) > 0
           for t in (point_table, ext_table, art_table)) or \
       (gaia_xy is not None and len(gaia_xy) > 0):
        ax.legend(fontsize=8 * _pt, loc='upper right', markerscale=1.5 * _pt,
                  facecolor='#1a1a1a', edgecolor='#555555', labelcolor='white',
                  framealpha=0.75, borderaxespad=0.6)

    label_parts = []
    if sca_num is not None:
        label_parts.append(f'WFI{sca_num:02d}')
    # detector is usually the same 'WFInn' string; don't print it twice.
    if detector and detector not in label_parts:
        label_parts.append(detector)
    sca_label = '  '.join(label_parts)
    title_str = f'{title}  —  {sca_label}' if title and sca_label else (title or sca_label)

    # Header strip: title on top, a slim colorbar centred under it with its
    # tick labels below the bar, all above the image.
    _h = lambda inch: inch / _fig_h     # inches -> figure fraction
    title_txt = fig.text(0.5, 1.0 - _h(0.02 * _fig_w), title_str, color='white',
                         fontsize=11 * _pt, fontfamily='serif', ha='center', va='top')
    # Roman logo left of the title, as tall as the strip allows, never
    # over the title or the colorbar (which starts at x = 0.3; its first
    # tick label sticks out a little further left).
    import roman_logo
    title_x0 = title_txt.get_window_extent(fig.canvas.get_renderer()).transformed(
        fig.transFigure.inverted()).x0
    logo_h = 0.8 * _hdr_h
    logo_x1 = max(min(title_x0 - 0.015, 0.3 - 0.04),
                  logo_h * roman_logo.logo_aspect() / _fig_w + 0.005)
    roman_logo.add_logo(fig, logo_x1, 1.0 - _h(0.5 * _hdr_h), _h(logo_h),
                        ha='right', va='center')
    cax = fig.add_axes([0.3, 1.0 - _h(0.062 * _fig_w), 0.4, _h(0.012 * _fig_w)])
    cbar = fig.colorbar(im, cax=cax, orientation='horizontal')
    # Evenly spaced along the (asinh) bar; data-space ticks bunch up at one end.
    cbar.set_ticks(norm.inverse(np.linspace(0.0, 1.0, 5)).ravel())
    cbar.ax.xaxis.set_major_formatter('{x:.3g}')
    cbar.ax.tick_params(colors='white', labelsize=7 * _pt, length=3 * _pt, width=0.6 * _pt,
                        pad=2 * _pt)
    cbar.outline.set_edgecolor('#555555')
    cbar.outline.set_linewidth(0.6 * _pt)
    cax.text(1.02, 0.5, unit, transform=cax.transAxes, color='white', fontsize=8 * _pt,
             ha='left', va='center')

    # Scatter/ellipse autoscaling pads the limits by 5 %, which shrinks the
    # image inside its axes and pushed the legend off it: pin them.
    ax.set_xlim(-0.5, _nx - 0.5)
    ax.set_ylim(_ny - 0.5, -0.5)
    ax.axis('off')
    _add_watermark(fig)
    fig.savefig(out_path, dpi=fig_dpi, facecolor=fig.get_facecolor())
    plt.close(fig)
    if not quiet:
        print(f'[roman_phot] SCA overlay -> {out_path}', file=sys.stderr)


def make_bkg_mosaic_png(sca_maps, out_path, *, superpixel=512, title=None,
                        pct_lo=2, pct_hi=98, stretch_mode='symmetric',
                        ra=None, dec=None, exp_start=None, pitch=None, roll=None, nea=None,
                        quiet=False, unit='MJy/sr', dpi=None, cbar_label=None, note=None,
                        cmap=None, vlim=None, light=False):
    """Render a WFI focal-plane background mosaic and save to a PNG.

    cbar_label overrides the colour-bar label; note is a line of text in the
    lower-left corner (e.g. the predicted zodi level). cmap overrides viridis;
    vlim fixes the symmetric stretch at ±vlim. light=True draws it on white
    with dark text, outlines and logo (roman-trend, roman-ice).

    Parameters
    ----------
    sca_maps : dict
        Mapping of SCA number (int) to 2D binned background array (or None).
    out_path : str
        Destination PNG path.
    superpixel : int
        Superpixel size used when creating the maps (for scale conversion).
    title : str or None
        Figure title.
    pct_lo, pct_hi : float
        Percentile bounds for colour stretch.
    stretch_mode : str
        'symmetric' (default): symmetric around zero, diverging colormap.
        'percentile': stretch from pct_lo to pct_hi percentiles, sequential colormap.
    ra : float or None
        Right Ascension in degrees.
    dec : float or None
        Declination in degrees.
    exp_start : str or None
        Exposure start time.
    pitch : float or None
        Sun-relative pitch angle in degrees.
    roll : float or None
        Off-normal roll angle in degrees.
    nea : dict or None
        Guiding noise-equivalent angles (roman_nea.nea_stats), shown on the
        pitch/roll line.
    """
    import matplotlib.pyplot as plt
    import matplotlib.cm as cm
    import matplotlib.colors as mcolors
    from matplotlib.patches import Rectangle

    # Set Times font globally for this plot
    plt.rcParams['font.family'] = 'serif'
    plt.rcParams['font.serif'] = ['Times New Roman', 'Times', 'DejaVu Serif']

    # Physical size of one superpixel in focal-plane mm
    sp_mm = superpixel * _ROMAN_PIXEL_SCALE_MM   # e.g. 512 × 0.01 = 5.12 mm

    # Infer tile shape from available maps
    tile_shapes = [v.shape for v in sca_maps.values() if v is not None]
    if not tile_shapes:
        if not quiet:
            print(f'[roman_phot] WARNING: no background maps to render; skipping PNG', file=sys.stderr)
        return
    tile_h, tile_w = tile_shapes[0]

    # Physical half-size of one SCA tile in mm
    half_w_mm = tile_w * sp_mm / 2
    half_h_mm = tile_h * sp_mm / 2

    # Axes limits in focal-plane mm (y+ = up, matching sky orientation)
    all_cx = [cx for cx, _, _ in _WFI_SCA_LAYOUT.values()]
    all_cy = [cy for _, cy, _ in _WFI_SCA_LAYOUT.values()]
    pad = 5.0   # mm padding around outermost SCAs
    x_lo = min(all_cx) - half_w_mm - pad
    x_hi = max(all_cx) + half_w_mm + pad
    y_lo = min(all_cy) - half_h_mm - pad
    y_hi = max(all_cy) + half_h_mm + pad

    # Colour stretch from all available tiles
    all_vals = np.concatenate([v.ravel() for v in sca_maps.values()
                                if v is not None and np.any(np.isfinite(v))])
    all_vals = all_vals[np.isfinite(all_vals)]
    if len(all_vals) == 0:
        if not quiet:
            print(f'[roman_phot] WARNING: background mosaic is entirely NaN; skipping PNG', file=sys.stderr)
        return

    if stretch_mode == 'percentile':
        # Percentile stretch: vmin=pct_lo, vmax=pct_hi
        vmin = np.percentile(all_vals, pct_lo)
        vmax = np.percentile(all_vals, pct_hi)
        norm = mcolors.Normalize(vmin=vmin, vmax=vmax)
        cmap = cmap or 'viridis'
        cbar_label = cbar_label or f'Background level ({unit})'
    else:
        # Symmetric around zero (viridis)
        abs_lim = vlim or max(abs(np.percentile(all_vals, pct_lo)), abs(np.percentile(all_vals, pct_hi)))
        norm = mcolors.Normalize(vmin=-abs_lim, vmax=abs_lim)
        cmap = cmap or 'viridis'
        cbar_label = cbar_label or f'Background residual ({unit})'

    aspect = (x_hi - x_lo) / (y_hi - y_lo)
    fig_w = 12.0
    fig_h = fig_w / aspect
    bg, ink, no_data, no_label = (('#ffffff', '#0b0b0b', '#999999', '#888888') if light else
                                  ('#1a1a1a', 'white', '#555555', '#777777'))
    fig, ax = plt.subplots(figsize=(fig_w, fig_h), facecolor=bg)
    ax.set_facecolor(bg)
    # Flip horizontal axis: positive RA goes left (East on sky)
    ax.set_xlim(x_hi, x_lo)
    ax.set_ylim(y_lo, y_hi)
    ax.set_aspect('equal')

    # Draw each SCA tile as its own imshow in mm coordinates — no integer
    # rounding, so physical spacing between SCAs is preserved exactly.
    for sca_num, (cx_mm, cy_mm, rot) in _WFI_SCA_LAYOUT.items():
        tile = sca_maps.get(sca_num)
        has_data = tile is not None

        x0 = cx_mm - half_w_mm
        x1 = cx_mm + half_w_mm
        y0 = cy_mm - half_h_mm
        y1 = cy_mm + half_h_mm

        if has_data:
            # Flip left-right and top-bottom to correct orientation
            tile = np.fliplr(np.flipud(tile))
            if rot == 180.0:
                tile = np.rot90(tile, 2)
            # extent=[left, right, bottom, top]; origin='upper' maps row 0 to top
            ax.imshow(
                tile, extent=[x0, x1, y0, y1],
                origin='upper', cmap=cmap, norm=norm,
                interpolation='nearest', aspect='auto',
            )

        rect = Rectangle(
            (x0, y0), x1 - x0, y1 - y0,
            linewidth=0.6,
            edgecolor=ink if has_data else no_data,
            facecolor='none',
            alpha=0.8 if has_data else 0.4,
        )
        ax.add_patch(rect)
        # SCA label just outside the top of the box
        # Lower WFI09 and WFI18 labels by 5 pixels
        label_offset = 0.5
        if sca_num in (9, 18):
            # Convert 5 pixels to data coordinates (mm)
            # 5 pixels / 300 dpi = 0.01667 inches, need to convert to mm in data coords
            pixel_to_data = (y_hi - y_lo) / (fig_h * 300)
            label_offset -= 5 * pixel_to_data
        ax.text(cx_mm, y1 + label_offset, f'WFI{sca_num:02d}',
                ha='center', va='bottom', fontsize=7,
                color=ink if has_data else no_label,
                alpha=0.8 if has_data else 0.4,
                fontweight='bold')

    sm = cm.ScalarMappable(norm=norm, cmap=cmap)
    cbar = fig.colorbar(sm, ax=ax, fraction=0.02, pad=0.02, location='right')
    cbar.set_label(cbar_label, color=ink, fontsize=10, family='serif')
    cbar.ax.yaxis.set_tick_params(color=ink)
    plt.setp(cbar.ax.yaxis.get_ticklabels(), color=ink, family='serif')

    # Build title with RA, DEC, exp_start on first line, pitch/roll on second
    # Same layout as image mosaic
    title_text = title or 'Roman WFI'
    lines = []

    # First line: RA, DEC, exp_start
    if ra is not None or dec is not None or exp_start is not None:
        line1_info = []
        if ra is not None:
            line1_info.append(f'RA: {ra:.3f}°')
        if dec is not None:
            line1_info.append(f'DEC: {dec:.3f}°')
        if exp_start is not None:
            # Truncate to nearest second (remove microseconds if present)
            exp_start_str = str(exp_start).split('.')[0]
            line1_info.append(f'Start: {exp_start_str}')
        if line1_info:
            lines.append('  |  '.join(line1_info))

    # Ecliptic / Galactic coords derived from RA/DEC
    if ra is not None and dec is not None:
        try:
            from astropy.coordinates import SkyCoord
            import astropy.units as u
            c = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, frame='icrs')
            ecl = c.barycentrictrueecliptic
            gal = c.galactic
            lines.append(
                f'Ecl l/b: {ecl.lon.deg:.2f}°, {ecl.lat.deg:.2f}°  |  '
                f'Gal l/b: {gal.l.deg:.2f}°, {gal.b.deg:.2f}°'
            )
        except Exception:
            pass

    # Second line: pitch, roll, guiding NEA
    line2 = _pitch_roll_line(pitch, roll, nea)
    if line2:
        lines.append(line2)

    if lines:
        title_text += '\n' + '\n'.join(lines)

    # Title inside the plot area, lowered by ~100 pixels (same as image mosaic)
    # Convert 100 pixels to data coordinates
    fig_dpi = dpi if dpi is not None else 300
    fig_height_inches = fig_h
    y_range = y_hi - y_lo
    offset_data = 100 / 300 * y_range / fig_height_inches
    ax.text(0.5 * (x_hi + x_lo), y_hi - offset_data,
            title_text,
            color=ink, fontsize=12, ha='center', va='top',
            transform=ax.transData, family='serif')

    # Note goes in the empty lower-left corner: the title block already
    # reaches the top SCA labels once pitch/roll are known.
    if note:
        ax.text(0.01, 0.01, note, color=ink, fontsize=9, ha='left', va='bottom',
                transform=ax.transAxes, family='serif')

    ax.axis('off')
    fig.tight_layout()
    _add_mosaic_logo(fig, ax, color=ink)
    _add_watermark(fig, dark=not light)
    fig.savefig(out_path, dpi=fig_dpi, facecolor=fig.get_facecolor())
    plt.close(fig)
    if not quiet:
        print(f'[roman_phot] background mosaic -> {out_path}', file=sys.stderr)


def make_source_dot_mosaic_png(sources_csv_path, out_path, *, title=None,
                                ra=None, dec=None, exp_start=None, pitch=None, roll=None,
                                nea=None, quiet=False, table=None):
    """Render all detected sources as dots in the WFI focal-plane layout.

    Parameters
    ----------
    sources_csv_path : str
        Path to the sources CSV produced by roman_phot (must have sca,
        x_centroid, y_centroid columns). Ignored when `table` is given.
    table : astropy Table, optional
        The same catalog already in memory — skips re-reading the CSV.
    out_path : str
        Destination PNG path.
    title : str or None
        Figure title.
    ra : float or None
        Right Ascension in degrees.
    dec : float or None
        Declination in degrees.
    exp_start : str or None
        Exposure start time.
    pitch : float or None
        Sun-relative pitch angle in degrees.
    roll : float or None
        Off-normal roll angle in degrees.
    nea : dict or None
        Guiding noise-equivalent angles (roman_nea.nea_stats), shown on the
        pitch/roll line.
    """
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    from astropy.table import Table

    # Set Times font globally for this plot
    plt.rcParams['font.family'] = 'serif'
    plt.rcParams['font.serif'] = ['Times New Roman', 'Times', 'DejaVu Serif']

    if table is not None:
        sources = table.copy(copy_data=False)
    else:
        try:
            sources = Table.read(sources_csv_path, format='ascii.csv')
        except Exception as exc:
            if not quiet:
                print(f'[roman_phot] WARNING: cannot read sources for dot mosaic: {exc}', file=sys.stderr)
            return

    # Support all column naming conventions.
    if 'x_center' in sources.colnames:
        sources.rename_column('x_center', 'x_centroid')
        sources.rename_column('y_center', 'y_centroid')
    elif 'x' in sources.colnames and 'x_centroid' not in sources.colnames:
        sources.rename_column('x', 'x_centroid')
        sources.rename_column('y', 'y_centroid')
    required = {'sca', 'x_centroid', 'y_centroid'}
    if not required.issubset(sources.colnames):
        if not quiet:
            print(f'[roman_phot] WARNING: sources CSV missing columns {required - set(sources.colnames)}; '
                  f'skipping dot mosaic', file=sys.stderr)
        return

    half = _ROMAN_SCA_FULL_SIZE * _ROMAN_PIXEL_SCALE_MM / 2  # 20.48 mm

    all_cx = [cx for cx, _, _ in _WFI_SCA_LAYOUT.values()]
    all_cy = [cy for _, cy, _ in _WFI_SCA_LAYOUT.values()]
    pad = 5.0
    x_lo = min(all_cx) - half - pad
    x_hi = max(all_cx) + half + pad
    y_lo = min(all_cy) - half - pad
    y_hi = max(all_cy) + half + pad

    aspect = (x_hi - x_lo) / (y_hi - y_lo)
    fig_w = 14.0
    fig_h = fig_w / aspect
    fig, ax = plt.subplots(figsize=(fig_w, fig_h), facecolor='#1a1a1a')
    ax.set_facecolor('#1a1a1a')
    # Flip horizontal axis: positive RA goes left (East on sky)
    ax.set_xlim(x_hi, x_lo)
    ax.set_ylim(y_lo, y_hi)
    ax.set_aspect('equal')
    ax.set_xticks([])
    ax.set_yticks([])

    for sca_num, (cx_mm, cy_mm, _) in _WFI_SCA_LAYOUT.items():
        mask = np.asarray(sources['sca']) == sca_num
        has_data = np.any(mask)

        x0 = cx_mm - half
        x1 = cx_mm + half
        y0 = cy_mm - half
        y1 = cy_mm + half

        if has_data:
            x_pix = np.asarray(sources['x_centroid'][mask], dtype=float)
            y_pix = np.asarray(sources['y_centroid'][mask], dtype=float)
            # Convert science pixel coords to focal-plane mm, flipping to match corrected orientation
            offset_x = (x_pix + _ROMAN_REF_PIX + 0.5) * _ROMAN_PIXEL_SCALE_MM
            offset_y = (y_pix + _ROMAN_REF_PIX + 0.5) * _ROMAN_PIXEL_SCALE_MM
            # Flip both x and y to match the fliplr(flipud()) applied to images
            x_fp = cx_mm - (offset_x - half)
            y_fp = cy_mm + (offset_y - half)
            ax.scatter(x_fp, y_fp, s=0.5, c='#ffdd88', alpha=0.6,
                       linewidths=0, rasterized=True)

        rect = Rectangle(
            (x0, y0), x1 - x0, y1 - y0,
            linewidth=0.6,
            edgecolor='white' if has_data else '#555555',
            facecolor='none',
            alpha=0.8 if has_data else 0.4,
        )
        ax.add_patch(rect)
        # SCA label just outside the top of the box
        ax.text(cx_mm, y1 + 0.5, f'WFI{sca_num:02d}',
                ha='center', va='bottom', fontsize=7,
                color='white' if has_data else '#777777',
                alpha=0.8 if has_data else 0.4,
                fontweight='bold')

    # Build title with RA, DEC, exp_start on first line, pitch/roll on second
    title_text = title or f'Roman WFI — sources  ({len(sources):,} total)'
    lines = []

    # First line: RA, DEC, exp_start
    if ra is not None or dec is not None or exp_start is not None:
        line1_info = []
        if ra is not None:
            line1_info.append(f'RA: {ra:.6f}°')
        if dec is not None:
            line1_info.append(f'DEC: {dec:.6f}°')
        if exp_start is not None:
            line1_info.append(f'Start: {exp_start}')
        if line1_info:
            lines.append('  |  '.join(line1_info))

    # Second line: pitch, roll, guiding NEA
    line2 = _pitch_roll_line(pitch, roll, nea)
    if line2:
        lines.append(line2)

    if lines:
        title_text += '\n' + '\n'.join(lines)

    ax.set_title(title_text, color='white', fontsize=12, pad=10, family='serif')
    ax.axis('off')
    fig.tight_layout()
    _add_mosaic_logo(fig, ax)
    _add_watermark(fig)
    fig.savefig(out_path, dpi=300, facecolor=fig.get_facecolor())
    plt.close(fig)
    if not quiet:
        print(f'[roman_phot] source dot mosaic -> {out_path}', file=sys.stderr)


# ---------------------------------------------------------------------------
# Parallel fan-out
# ---------------------------------------------------------------------------

# Most SCA tasks one exposure can have in flight; also caps the pool size.
_MAX_SCAS = 18

_THREAD_ENV_VARS = ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS',
                    'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS')


def default_workers():
    """CPUs this process may use: the SLURM allocation, else CPU affinity.

    os.cpu_count() reports the whole node, which oversubscribes a SLURM task
    that was only granted a slice of it.
    """
    v = os.environ.get('SLURM_CPUS_PER_TASK')
    if v:
        try:
            return max(1, int(v))
        except ValueError:
            pass
    try:
        return max(1, len(os.sched_getaffinity(0)))
    except AttributeError:
        return os.cpu_count() or 1


def _allocated_mem_gb():
    """Memory granted to this SLURM task, in GB (None outside SLURM)."""
    per_node = os.environ.get('SLURM_MEM_PER_NODE')
    if per_node:
        return int(per_node) / 1024.0
    per_cpu = os.environ.get('SLURM_MEM_PER_CPU')
    if per_cpu:
        return int(per_cpu) * default_workers() / 1024.0
    return None


def crowd_slots(n_workers, mem_gb, mem_per_worker_gb, crowd_mem_gb):
    """Crowded SCAs that fit at once next to n_workers - k ordinary ones in 90 %
    of mem_gb: k·C + (n - k)·w <= 0.9 M. 0 = no limit (outside SLURM / unknown)."""
    if not mem_gb or not crowd_mem_gb:
        return 0
    w = float(mem_per_worker_gb or 0)
    extra = max(crowd_mem_gb - w, 0.1)
    k = int((0.9 * mem_gb - n_workers * w) // extra)
    return max(1, min(k, n_workers)) if k < n_workers else 0


def _setup_crowd_slots(args, n_workers):
    """Set ROMAN_CROWD_SLOT_DIR / _SLOTS before the spawn pool starts (workers
    inherit them; roman_crowdphot.heavy_slot reads them)."""
    if getattr(args, 'crowdphot', 'off') == 'off':
        return
    n = args.crowdphot_slots
    if n is None:
        n = crowd_slots(n_workers, _allocated_mem_gb(), args.mem_per_worker,
                        args.crowdphot_mem)
    if n <= 0:
        os.environ.pop('ROMAN_CROWD_SLOTS', None)
        return
    import tempfile
    d = tempfile.mkdtemp(prefix='roman_crowd_slots_')
    os.environ['ROMAN_CROWD_SLOT_DIR'], os.environ['ROMAN_CROWD_SLOTS'] = d, str(n)
    if not args.quiet:
        print(f'[roman_phot] CrowdPhot: at most {n} crowded SCA(s) at once '
              f'(--crowdphot-mem {args.crowdphot_mem:g} GB, {_allocated_mem_gb() or 0:.0f} GB '
              f'allocated)', file=sys.stderr)


def resolve_workers(requested=None, mem_per_worker_gb=None):
    """Worker count: explicit --workers, else CPUs capped by memory headroom."""
    n = int(requested) if requested else default_workers()
    mem = _allocated_mem_gb()
    if not requested and mem and mem_per_worker_gb:
        n = min(n, max(1, int(mem // mem_per_worker_gb)))
    return max(1, min(n, _MAX_SCAS))


def _import_photutils_fast():
    # photutils calls importlib.metadata.packages_distributions() at import,
    # which walks every installed distribution — seconds on big conda envs.
    import importlib.metadata as _im
    _orig_pd = _im.packages_distributions
    _im.packages_distributions = lambda: {'photutils': ['photutils']}
    try:
        import photutils  # noqa: F401
    finally:
        _im.packages_distributions = _orig_pd


def _enable_stack_dump():
    """`kill -USR1 <pid>` prints every thread's Python stack to stderr.

    For diagnosing a hung worker without py-spy, which needs ptrace
    (root or ptrace_scope=0) to attach to a running process.
    """
    import faulthandler
    import signal
    if hasattr(signal, 'SIGUSR1'):  # not on Windows
        faulthandler.register(signal.SIGUSR1, all_threads=True)


def _worker_init():
    """Per-worker warm-up: pay the heavy imports once, not once per exposure."""
    _enable_stack_dump()
    warnings.filterwarnings('ignore', message=r"Cannot merge meta key .*")
    warnings.filterwarnings('ignore', message=r"All-NaN slice encountered",
                            category=RuntimeWarning, module=r"numpy")
    _import_photutils_fast()
    import roman_photometry  # noqa: F401
    import roman_pointext_demo  # noqa: F401


def make_worker_pool(n_workers):
    """Long-lived spawn pool shared by every SCA *and* exposure in this process.

    'spawn' avoids fork-safety crashes from numpy/Accelerate BLAS threads.
    Workers inherit the environment at spawn, so BLAS/OpenMP threads are
    pinned to 1 here (unless the caller already set them): N single-threaded
    workers on N cores, not N×N threads.
    """
    import multiprocessing
    for var in _THREAD_ENV_VARS:
        os.environ.setdefault(var, '1')
    return ProcessPoolExecutor(max_workers=n_workers,
                               mp_context=multiprocessing.get_context('spawn'),
                               initializer=_worker_init)


def _worker_ready(_):
    time.sleep(0.5)  # hold the worker so the other tasks land on other workers
    return os.getpid()


def _pool_is_broken(pool):
    return bool(getattr(pool, '_broken', False))


def start_worker_pool(n_workers, attempts=4, quiet=False):
    """make_worker_pool + confirm every worker actually came up.

    A spawn worker reopens the pool's queue locks by name from /dev/shm as
    it starts. On some cluster nodes those names are deleted within seconds
    of creation (systemd-logind RemoveIPC / job prolog cleanup, triggered by
    another job of the same user starting on the node), and the workers die
    with SemLock FileNotFoundError before doing any work. Once every worker
    has started, deleting the names is harmless (already-open semaphores
    keep working), so: wait until all n workers have answered, and rebuild
    with backoff if the pool broke on the way.
    """
    delays = (3, 10, 30)
    for attempt in range(1, attempts + 1):
        pool = make_worker_pool(n_workers)
        try:
            pids = set()
            for _ in range(5):
                pids |= set(pool.map(_worker_ready, range(n_workers)))
                if len(pids) >= n_workers:
                    return pool
            return pool  # all alive, just not every one sampled; fine
        except BrokenProcessPool as exc:
            pool.shutdown(wait=False, cancel_futures=True)
            if attempt == attempts:
                raise RuntimeError(
                    f'worker pool failed to start {attempts} times ({exc}); on a '
                    'cluster node this usually means /dev/shm is being cleaned '
                    'under running jobs (check RemoveIPC in logind.conf)') from exc
            delay = delays[min(attempt - 1, len(delays) - 1)]
            if not quiet:
                print(f'[roman_phot] WARNING: worker pool died during startup '
                      f'(attempt {attempt}/{attempts}: {exc}); retrying in {delay}s',
                      file=sys.stderr)
            time.sleep(delay)


def _write_failures_json(failures, out_dir, exp_label=None, quiet=False):
    """Write per-SCA failure records to errors.json in the output directory.

    Each entry: {'sca': int, 'filename': str, 'stage': str, 'error': str}.
    """
    if not out_dir or not failures:
        return
    import json
    name = f'{exp_label}_errors.json' if exp_label else 'errors.json'
    path = os.path.join(out_dir, name)
    try:
        with open(path, 'w') as f:
            json.dump(failures, f, indent=2, default=str)
        if not quiet:
            print(f'[roman_phot] {len(failures)} failure record(s) -> {path}', file=sys.stderr)
    except Exception as exc:
        print(f'[roman_phot] WARNING: could not write {path}: {exc}', file=sys.stderr)


def _run_sca_tasks(pool, tasks, *, out_dir, exp_label, quiet, pre_fail=(),
                   stage_name='phot_one_sca'):
    """Submit per-SCA tasks, gather results, record failures.

    `tasks` is a list of (sca_num, filename_or_None, fn, args, kwargs).
    Returns results sorted by SCA; failures go to {exp_label}_errors.json.
    """
    results = {}
    failures = list(pre_fail)

    pbar = None
    if quiet:
        try:
            from tqdm import tqdm
            pbar = tqdm(total=len(tasks), desc='Processing SCAs', unit='SCA', file=sys.stderr)
        except ImportError:
            pass

    futures = {pool.submit(fn, *a, **kw): (sca_num, fname)
               for sca_num, fname, fn, a, kw in tasks}
    for fut in as_completed(futures):
        sca_num, fname = futures[fut]
        rec = {'sca': sca_num}
        if fname:
            rec['filename'] = fname
        try:
            res = fut.result()
        except Exception as exc:
            import traceback as _tb
            failures.append({**rec, 'stage': 'worker',
                             'error': f'{type(exc).__name__}: {exc}',
                             'traceback': _tb.format_exc()})
            print(f'[roman_phot] WARNING: SCA {sca_num:02d} worker raised: {exc}',
                  file=sys.stderr)
            res = None
        if res is not None:
            results[res['sca']] = res
            # Partial failures (photometry or a background map): the SCA
            # still goes into the mosaics, but errors.json says what's missing.
            for err_rec in res.get('stage_errors') or ():
                failures.append({**rec, **err_rec})
        elif not any(f['sca'] == sca_num for f in failures):
            # Worker returned None (logged its own warning). Record it.
            failures.append({**rec, 'stage': stage_name,
                             'error': 'worker returned None (see stderr for details)'})
        if pbar:
            pbar.update(1)
    if pbar:
        pbar.close()

    _write_failures_json(failures, out_dir, exp_label=exp_label, quiet=quiet)
    return [results[k] for k in sorted(results)]


class _TemporaryPool:
    """Use the caller's pool, or spin up (and tear down) a private one."""

    def __init__(self, pool, n_tasks, max_workers):
        self._given = pool
        self._n = max(1, min(max_workers or default_workers(), n_tasks or 1,
                             default_workers()))
        self._own = None

    def __enter__(self):
        if self._given is not None:
            return self._given
        self._own = start_worker_pool(self._n)
        return self._own

    def __exit__(self, *exc):
        if self._own is not None:
            self._own.shutdown(wait=True)
        return False


def phot_exposure(uri_filename_pairs, *, phot_kwargs=None, bkg_kwargs=None,
                  out_dir=None, max_workers=8, image_mosaic=False, quiet=False, exp_label=None,
                  use_mjy=True, pool=None, profile_dir=None):
    """Run photometry on a list of (uri, filename) pairs in parallel.

    Returns a list of result dicts (sorted by SCA number), with None entries
    removed. Per-SCA failures are collected and written to errors.json in
    out_dir so missing SCAs are always accounted for. Pass `pool` (from
    make_worker_pool) to reuse workers across exposures.
    """
    phot_kwargs = phot_kwargs or {}
    tasks = []
    for uri, fn in uri_filename_pairs:
        sca_num = parse_filename(fn)['sca_num']
        tasks.append((sca_num, fn, phot_one_sca, (uri, fn), dict(
            phot_kwargs=phot_kwargs, bkg_kwargs=bkg_kwargs,
            image_mosaic=image_mosaic, quiet=quiet, use_mjy=use_mjy,
            profile_path=_profile_path(profile_dir, exp_label, sca_num))))
    with _TemporaryPool(pool, len(tasks), max_workers) as _pool:
        return _run_sca_tasks(_pool, tasks, out_dir=out_dir, exp_label=exp_label,
                              quiet=quiet)


def phot_exposure_mast_stream(exposure, *, server=None, scas=None, phot_kwargs=None,
                              bkg_kwargs=None, out_dir=None, max_workers=8,
                              image_mosaic=False, quiet=False, exp_label=None,
                              use_mjy=True, pool=None, profile_dir=None,
                              local=None):
    """MAST path, default: each worker streams + photometers its own SCA.

    No arrays are held in (or pickled from) the main process, and SCA
    downloads overlap with other SCAs' compute. Workers authenticate once
    via roman_mast.connect() (MAST_API_TOKEN / mast_api_token.txt). With
    `local` (the roman_mast.LocalMissions of --l2-dir) they read the local
    files instead; each task carries only its own file's path.
    """
    phot_kwargs = phot_kwargs or {}
    wanted = set(int(s) for s in scas) if scas else None
    tasks = []
    for sca_num, fn in zip(exposure.scas, exposure.filenames):
        if wanted is not None and sca_num not in wanted:
            continue
        task_missions = (type(local)({fn: local.local_path(fn)})
                         if local is not None else None)
        tasks.append((sca_num, fn, phot_one_sca_mast, (sca_num, fn), dict(
            phot_kwargs=phot_kwargs, bkg_kwargs=bkg_kwargs,
            image_mosaic=image_mosaic, quiet=quiet, use_mjy=use_mjy, server=server,
            profile_path=_profile_path(profile_dir, exp_label, sca_num),
            missions=task_missions)))
    if wanted is not None:
        missing = wanted - {t[0] for t in tasks}
        if missing:
            print(f'[roman_phot] WARNING: exposure has no filenames for SCAs '
                  f'{sorted(missing)}', file=sys.stderr)
    if not tasks:
        return []
    with _TemporaryPool(pool, len(tasks), max_workers) as _pool:
        return _run_sca_tasks(_pool, tasks, out_dir=out_dir, exp_label=exp_label,
                              quiet=quiet, stage_name='phot_one_sca_mast')


def phot_exposure_mast(dm_dict, *, phot_kwargs=None, bkg_kwargs=None,
                       out_dir=None, max_workers=8, image_mosaic=False, quiet=False, exp_label=None,
                       use_mjy=True, pool=None, profile_dir=None):
    """Run photometry on a ``{sca: DataModel}`` dict from MAST streaming.

    The --prefetch path: arrays were already streamed into this process by
    `roman_fits.stream_materialized`; they are extracted here (plain numpy
    pickles cleanly, DataModels may not) and fanned out to the pool.

    Returns the same structure as `phot_exposure`.
    """
    phot_kwargs = phot_kwargs or {}
    tasks = []
    pre_fail = []
    for sca_num, dm in dm_dict.items():
        if dm is None:
            pre_fail.append({'sca': sca_num, 'stage': 'stream',
                             'error': 'DataModel is None (streaming failed upstream)'})
            print(f'[roman_phot] WARNING: SCA {sca_num:02d} has no data; skipping',
                  file=sys.stderr)
            continue
        try:
            a = _arrays_from_dm(dm, sca_num, dumo=_want_dumo(phot_kwargs))
        except Exception as exc:
            pre_fail.append({'sca': sca_num, 'stage': 'stream_read',
                             'error': f'{type(exc).__name__}: {exc}'})
            print(f'[roman_phot] WARNING: cannot read data for SCA {sca_num}: {exc}',
                  file=sys.stderr)
            continue
        tasks.append((sca_num, None, phot_one_sca_from_arrays,
                      (a['data'], a['dq'], a['detector'], sca_num), dict(
            phot_kwargs=phot_kwargs, bkg_kwargs=bkg_kwargs,
            image_mosaic=image_mosaic, quiet=quiet,
            conversion_megajanskys=a['photcal'], use_mjy=use_mjy,
            filter_name=a['filter_name'], start_time=a['start_time'],
            pixel_area=a['pixel_area'], wcs_hdr=a['wcs_hdr'], err=a['err'],
            dumo=a.get('dumo'), cal_info=a.get('cal_info'),
            profile_path=_profile_path(profile_dir, exp_label, sca_num))))

    if not tasks:
        _write_failures_json(pre_fail, out_dir, exp_label=exp_label, quiet=quiet)
        return []
    with _TemporaryPool(pool, len(tasks), max_workers) as _pool:
        return _run_sca_tasks(_pool, tasks, out_dir=out_dir, exp_label=exp_label,
                              quiet=quiet, pre_fail=pre_fail,
                              stage_name='phot_one_sca_from_arrays')


def stream_image_mosaic(uri_filename_pairs, *, max_workers=8, use_mjy=True):
    """Stream all SCAs and return a dict of {sca_num: decimated thumbnail}."""
    from roman_view_sca import stream_sca

    def _stream_one(uri, fn):
        try:
            data, _det, _wcs, _dq, _err, photcal = stream_sca(uri, fn, return_photcal=True)
            sca_num = parse_filename(fn)['sca_num']
            if use_mjy and photcal is not None:
                data = data * photcal
            return sca_num, data[::2, ::2].astype(np.float32)
        except Exception as exc:
            print(f'[roman_phot] WARNING: failed to stream {fn}: {exc}', file=sys.stderr)
            return None

    thumbs = {}
    with ThreadPoolExecutor(max_workers=max_workers) as pool:
        futures = [pool.submit(_stream_one, uri, fn) for uri, fn in uri_filename_pairs]
        for fut in as_completed(futures):
            res = fut.result()
            if res is not None:
                thumbs[res[0]] = res[1]
    return thumbs

# ---------------------------------------------------------------------------
# URI file parsing
# ---------------------------------------------------------------------------

def _stack_sca_files(stack_dir):
    """List (sca_num, path) for every sca_NN.fits[.fz] in a --stack output dir."""
    import glob
    hits = []
    for pat in ('sca_*.fits', 'sca_*.fits.fz'):
        for p in glob.glob(os.path.join(stack_dir, pat)):
            m = re.search(r'sca_(\d{2})\.fits', os.path.basename(p))
            if m:
                hits.append((int(m.group(1)), p))
    hits.sort()
    return hits


def _stack_dir_header(stack_dir):
    """Peek at the first SCA FITS to learn visit_id, filter, SCA count."""
    from astropy.io import fits as _fits
    files = _stack_sca_files(stack_dir)
    if not files:
        return {'n_sca': 0}
    with _fits.open(files[0][1], memmap=False) as hdul:
        hdr = _stack_sci_hdu(hdul).header
    return {
        'visit_id': hdr.get('VISITID'),
        'filter': hdr.get('FILTER'),
        'n_sca': len(files),
    }


def _header_float(hdr, key):
    """Header value as float, or None if missing / not a number."""
    try:
        val = float(hdr.get(key))
    except (TypeError, ValueError):
        return None
    return val if np.isfinite(val) else None


def _stack_sci_hdu(hdul):
    """The image HDU of a --stack sca_NN.fits: the primary uncompressed,
    the first extension when tile-compressed."""
    return hdul[0] if hdul[0].data is not None else hdul[1]


def load_stack_dir(stack_dir):
    """Load every sca_NN.fits in a --stack output dir into arrays+metadata.

    Returns `{sca_num: dict}` where each dict has the keys consumed by
    `phot_one_sca_from_arrays`: data, dq, err, detector, photcal,
    filter_name, start_time, pixel_area, wcs_hdr. Reprojected stacks carry
    ERR and DQ extensions, which are used; same-SCA stacks don't, so `err`
    and `dq` are None there (_phot_sca_core synthesizes `err` and tolerates
    `dq=None`).
    """
    from astropy.io import fits as _fits
    files = _stack_sca_files(stack_dir)
    if not files:
        raise FileNotFoundError(f'no sca_NN.fits files in {stack_dir}')
    out = {}
    for sca_num, path in files:
        with _fits.open(path, memmap=False) as hdul:
            # to_fits_files writes the image to hdul[0] uncompressed, or hdul[1]
            # compressed. Pick whichever HDU actually has data.
            hdu = _stack_sci_hdu(hdul)
            data = np.asarray(hdu.data, dtype=np.float32)
            hdr = hdu.header
            names = [h.name for h in hdul]
            err = (np.asarray(hdul['ERR'].data, dtype=np.float32)
                   if 'ERR' in names else None)
            dq = (np.asarray(hdul['DQ'].data, dtype=np.uint32)
                  if 'DQ' in names else None)
        # The whole header is a FITS SIP WCS — pass it through unchanged.
        wcs_hdr = hdr
        detector = hdr.get('DETECTOR') or f'WFI{sca_num:02d}'
        filter_name = (hdr.get('FILTER') or 'UNKNOWN').upper()
        start_time = hdr.get('DATE-BEG') or '2027-01-01T00:00:00'
        # roman-fits writes every meta keyword as a string (str(val)), so
        # these arrive as e.g. '0.000123'; the MJy/sr conversion needs floats.
        photcal = _header_float(hdr, 'PHOTMJSR')
        pixel_area = _header_float(hdr, 'PIXAR_SR')
        out[sca_num] = {
            'data': data, 'dq': dq, 'err': err,
            'detector': str(detector), 'photcal': photcal,
            'filter_name': str(filter_name), 'start_time': str(start_time),
            'pixel_area': pixel_area, 'wcs_hdr': wcs_hdr,
        }
    return out


# --mosaic-dir: a roman-mosaic folder. Each full-res tile is measured like an
# SCA, padded with its neighbours' pixels so sources on a tile edge are seen
# whole; a source is kept only by the tile its centre falls in.
_MOSAIC_TILE_RE = re.compile(r'_x(\d+)y(\d+)\.fits$')
# The mosaic has no detector. The aperture-correction model and the ePSF
# library are looked up per detector, so a central SCA stands in.
MOSAIC_DETECTOR = 'WFI10'


def mosaic_tiles(mosaic_dir):
    """[(tile_name, path, header)] for a roman-mosaic folder or its tiles/."""
    import glob
    from astropy.io import fits as _fits
    tdir = os.path.join(mosaic_dir, 'tiles')
    if not os.path.isdir(tdir):
        tdir = mosaic_dir
    out = []
    for path in sorted(glob.glob(os.path.join(tdir, '*.fits'))):
        m = _MOSAIC_TILE_RE.search(os.path.basename(path))
        if not m:
            continue
        hdr = _fits.getheader(path, 0)
        if 'MOSX0' not in hdr:
            continue
        out.append((f'x{m.group(1)}y{m.group(2)}', path, hdr))
    return out


def _mosaic_dir_header(mosaic_dir):
    tiles = mosaic_tiles(mosaic_dir)
    if not tiles:
        return {'n_tiles': 0}
    hdr = tiles[0][2]
    return {'label': hdr.get('MOSLABEL'), 'filter': hdr.get('FILTER'),
            'program': hdr.get('PROGRAM'), 'n_exp': hdr.get('NCOMBINE'),
            'n_tiles': len(tiles)}


def _mosaic_pixel_area(hdr):
    from astropy.wcs import WCS
    from astropy.wcs.utils import proj_plane_pixel_area
    return float(proj_plane_pixel_area(WCS(hdr))) * (np.pi / 180.0) ** 2


def mosaic_zp_ab(pixel_area_sr):
    """AB zeropoint of a sum of MJy/sr pixels: 1 MJy/sr x Ω = 1e6 Ω Jy."""
    return -2.5 * np.log10(1e6 * pixel_area_sr) + 8.90


def load_mosaic_tile(tiles, index, pad):
    """One tile + `pad` px of its neighbours: (data, err, dq, nexp, header).

    Pixels no exposure covers (NEXP = 0, or outside the mosaic) get
    DO_NOT_USE in dq, data 0 and the tile's median err.
    """
    from astropy.io import fits as _fits
    name, path, hdr = tiles[index]
    x0, y0 = int(hdr['MOSX0']), int(hdr['MOSY0'])
    ny, nx = int(hdr['NAXIS2']), int(hdr['NAXIS1'])
    bx0, by0 = x0 - pad, y0 - pad
    shape = (ny + 2 * pad, nx + 2 * pad)
    data = np.full(shape, np.nan, np.float32)
    err = np.full(shape, np.nan, np.float32)
    nexp = np.zeros(shape, np.int16)
    for _, p, h in tiles:
        tx0, ty0 = int(h['MOSX0']), int(h['MOSY0'])
        tnx, tny = int(h['NAXIS1']), int(h['NAXIS2'])
        # Overlap of this tile with the padded box, in mosaic pixels.
        ox0, ox1 = max(bx0, tx0), min(bx0 + shape[1], tx0 + tnx)
        oy0, oy1 = max(by0, ty0), min(by0 + shape[0], ty0 + tny)
        if ox0 >= ox1 or oy0 >= oy1:
            continue
        src = (slice(oy0 - ty0, oy1 - ty0), slice(ox0 - tx0, ox1 - tx0))
        dst = (slice(oy0 - by0, oy1 - by0), slice(ox0 - bx0, ox1 - bx0))
        with _fits.open(p, memmap=True) as hdul:
            data[dst] = hdul[0].section[src]
            if 'ERR' in hdul:
                err[dst] = hdul['ERR'].section[src]
            if 'NEXP' in hdul:
                nexp[dst] = hdul['NEXP'].section[src]
    bad = (nexp <= 0) | ~np.isfinite(data) | ~np.isfinite(err)
    dq = np.where(bad, 1, 0).astype(np.uint32)   # 1 = DO_NOT_USE
    good_err = err[~bad]
    data[bad] = 0.0
    err[bad] = np.median(good_err) if good_err.size else 1.0
    wcs_hdr = _fits.Header()
    for key in ('WCSAXES', 'CRPIX1', 'CRPIX2', 'PC1_1', 'PC1_2', 'PC2_1', 'PC2_2',
                'CDELT1', 'CDELT2', 'CUNIT1', 'CUNIT2', 'CTYPE1', 'CTYPE2',
                'CRVAL1', 'CRVAL2', 'LONPOLE', 'LATPOLE', 'RADESYS'):
        if key in hdr:
            wcs_hdr[key] = hdr[key]
    wcs_hdr['CRPIX1'] = hdr['CRPIX1'] + pad
    wcs_hdr['CRPIX2'] = hdr['CRPIX2'] + pad
    wcs_hdr['NAXIS1'], wcs_hdr['NAXIS2'] = shape[1], shape[0]
    return data, err, dq, nexp, wcs_hdr


def _crop_to_tile(tbl, pad, nx, ny, x0, y0, tile, nexp):
    """Keep the rows centred inside the unpadded tile; add mosaic x/y + NEXP."""
    if tbl is None or len(tbl) == 0:
        return tbl
    xcol = next((c for c in ('x', 'x_centroid', 'x_center') if c in tbl.colnames), None)
    ycol = next((c for c in ('y', 'y_centroid', 'y_center') if c in tbl.colnames), None)
    if xcol is None or ycol is None:
        return tbl
    x = np.asarray(tbl[xcol], float)
    y = np.asarray(tbl[ycol], float)
    # Pixel centres at integers: the tile owns [pad - 0.5, pad + n - 0.5).
    keep = ((x >= pad - 0.5) & (x < pad + nx - 0.5)
            & (y >= pad - 0.5) & (y < pad + ny - 0.5))
    tbl = tbl[keep]
    x, y = x[keep], y[keep]
    tbl['tile'] = tile
    tbl['x_mosaic'] = x - pad + x0
    tbl['y_mosaic'] = y - pad + y0
    ix = np.clip(np.round(x).astype(int), 0, nexp.shape[1] - 1)
    iy = np.clip(np.round(y).astype(int), 0, nexp.shape[0] - 1)
    tbl['nexp'] = nexp[iy, ix]
    return tbl


def phot_one_mosaic_tile(tiles, index, sca_num, *, pad, phot_kwargs, quiet=False,
                         profile_path=None):
    """Worker: load one padded mosaic tile, photometer it, crop to the tile."""
    name, _, hdr = tiles[index]
    with _quiet_fds(quiet), _maybe_cprofile(profile_path):
        timer = StageTimer(f'tile_{name}', echo=_sca_logger(quiet, f'tile {name}'))
        with timer.stage('load'):
            data, err, dq, nexp, wcs_hdr = load_mosaic_tile(tiles, index, pad)
        pixel_area = _mosaic_pixel_area(wcs_hdr)
        kw = dict(phot_kwargs, zp_ab_fixed=mosaic_zp_ab(pixel_area), mosaic_nexp=nexp)
        res = _phot_sca_core(
            data, dq, err, MOSAIC_DETECTOR, sca_num,
            phot_kwargs=kw, bkg_kwargs=None, image_mosaic=False, quiet=quiet,
            # Already MJy/sr: no conversion.
            conversion_megajanskys=None, use_mjy=True,
            filter_name=str(hdr.get('FILTER') or 'UNKNOWN').strip().upper(),
            start_time=str(hdr.get('DATE-BEG') or '2027-01-01T00:00:00'),
            pixel_area=pixel_area, wcs_hdr=wcs_hdr, timer=timer,
        )
        nx, ny = int(hdr['NAXIS1']), int(hdr['NAXIS2'])
        x0, y0 = int(hdr['MOSX0']), int(hdr['MOSY0'])
        for key in ('point_table', 'ext_table', 'artifact_table', 'bright_star_table'):
            res[key] = _crop_to_tile(res[key], pad, nx, ny, x0, y0, name, nexp)
        res['tile'] = name
        res['diag']['tile'] = name
        # Per-row systematic from the tile's measured-vs-STPSF aperture
        # correction (mag); NaN where too few stars to measure.
        _sys = abs(float(res['diag'].get('ap_corr_sys_mag', float('nan'))))
        for key in ('point_table', 'bright_star_table'):
            t = res.get(key)
            if t is not None and len(t):
                t['ap_corr_sys_mag'] = np.full(len(t), _sys)
        res['diag']['n_point_final'] = len(res['point_table'] or [])
        res['diag']['n_extended_final'] = len(res['ext_table'] or [])
        return _finish_timing(res, timer, sca_num)


def phot_mosaic_dir(mosaic_dir, *, phot_kwargs=None, pad=128, tiles_wanted=None,
                    out_dir=None, max_workers=8, quiet=False, exp_label=None,
                    pool=None, profile_dir=None, **_ignored):
    """Run photometry on every tile of a roman-mosaic folder (one task per tile).

    Tiles are numbered 1..N in name order; that number fills the `sca` column
    and the sca{NN} file names, the `tile` column holds the tile name.
    """
    tiles = mosaic_tiles(mosaic_dir)
    tasks = []
    for i, (name, path, _) in enumerate(tiles):
        if tiles_wanted and name not in tiles_wanted and str(i + 1) not in tiles_wanted:
            continue
        tasks.append((i + 1, os.path.basename(path), phot_one_mosaic_tile,
                      (tiles, i, i + 1), dict(
            pad=pad, phot_kwargs=phot_kwargs or {}, quiet=quiet,
            profile_path=_profile_path(profile_dir, exp_label, i + 1))))
    if not tasks:
        _write_failures_json([], out_dir, exp_label=exp_label, quiet=quiet)
        return []
    with _TemporaryPool(pool, len(tasks), max_workers) as _pool:
        return _run_sca_tasks(_pool, tasks, out_dir=out_dir, exp_label=exp_label,
                              quiet=quiet, pre_fail=[], stage_name='phot_one_mosaic_tile')


def phot_exposure_stack(stack_arrays, *, phot_kwargs=None, bkg_kwargs=None,
                        out_dir=None, max_workers=8, image_mosaic=False, quiet=False,
                        exp_label=None, use_mjy=True, pool=None, profile_dir=None):
    """Run photometry on a `{sca: arrays_dict}` loaded from a --stack dir.

    Mirrors `phot_exposure_mast` but takes pre-loaded arrays instead of
    DataModels. Same-SCA stacks have no err/dq; _phot_sca_core
    synthesizes err and tolerates missing dq.
    """
    phot_kwargs = phot_kwargs or {}
    tasks = []
    for sca_num, a in stack_arrays.items():
        tasks.append((sca_num, None, phot_one_sca_from_arrays,
                      (a['data'], a['dq'], a['detector'], sca_num), dict(
            phot_kwargs=phot_kwargs, bkg_kwargs=bkg_kwargs,
            image_mosaic=image_mosaic, quiet=quiet,
            conversion_megajanskys=a['photcal'], use_mjy=use_mjy,
            filter_name=a['filter_name'], start_time=a['start_time'],
            pixel_area=a['pixel_area'], wcs_hdr=a['wcs_hdr'], err=a['err'],
            dumo=a.get('dumo'), cal_info=a.get('cal_info'),
            profile_path=_profile_path(profile_dir, exp_label, sca_num))))
    if not tasks:
        _write_failures_json([], out_dir, exp_label=exp_label, quiet=quiet)
        return []
    with _TemporaryPool(pool, len(tasks), max_workers) as _pool:
        return _run_sca_tasks(_pool, tasks, out_dir=out_dir, exp_label=exp_label,
                              quiet=quiet, pre_fail=[],
                              stage_name='phot_one_sca_from_arrays')


def load_uri_file(path):
    """Read a text file of S3 URIs. Returns list of (base_uri, filename) tuples."""
    pairs = []
    with open(path) as fh:
        for raw in fh:
            line = raw.strip()
            if not line or line.startswith('#'):
                continue
            idx = line.rfind('/')
            if idx == -1:
                print(f'[roman_phot] WARNING: cannot parse URI (no /): {line!r}', file=sys.stderr)
                continue
            base_uri = line[:idx]
            filename = line[idx + 1:]
            pairs.append((base_uri, filename))
    return pairs


# ---------------------------------------------------------------------------
# Summary table builder
# ---------------------------------------------------------------------------

_CROWD_KEYS = ('crowd_density_median', 'crowd_density_p90', 'crowd_density_max',
               'crowd_box_frac', 'glat', 'crowdphot_t_fit',
               # rows per roman_crowdphot cp_flag (NaN on pipeline SCAs)
               'crowdphot_n_good', 'crowdphot_n_no_flux', 'crowdphot_n_low_snr',
               'crowdphot_n_bad_fit', 'crowdphot_n_near_bright', 'crowdphot_n_too_sharp',
               # memory sizing (--crowdphot-mem): Julia child peak, slot wait
               'crowdphot_julia_rss_mb', 'crowdphot_slot_wait_s')


def _depth_defaults():
    import roman_depth
    return roman_depth.empty_result()


def build_summary(results, sca_maps_full_fit=None):
    """Build an astropy Table with one row per SCA."""
    from astropy.table import Table

    rows = []
    with_crowd = any('phot_method' in (r.get('diag') or {}) for r in results)
    with_dumo = any('dumo_n_jump' in (r.get('diag') or {}) for r in results)
    with_feedback = any('n_feedback_model' in (r.get('diag') or {}) for r in results)
    for r in results:
        sca = r['sca']
        det = r['detector']
        # Support both old (stats/sp/table) and new (diag/point_table/ext_table) structure.
        if 'diag' in r:
            diag = r['diag']
            pts  = r.get('point_table')
            ext  = r.get('ext_table')
            bkg_level = diag.get('bkg_level', float('nan'))
            bkg_rms   = diag.get('bkg_rms_median', float('nan'))
            n_sources = diag.get('n_sources', 0)
            n_point   = diag.get('n_point_final', len(pts) if pts is not None else 0)
            n_ext     = diag.get('n_extended_final', len(ext) if ext is not None else 0)
            # Fine background map stats (from bkg_map_full_fit if available)
            full_fit_map = (sca_maps_full_fit or {}).get(sca) if sca_maps_full_fit else r.get('bkg_map_full_fit')
            if full_fit_map is not None:
                finite = full_fit_map[np.isfinite(full_fit_map)]
                bkg_fit_median = float(np.median(finite)) if len(finite) else float('nan')
                bkg_fit_mean   = float(np.mean(finite))   if len(finite) else float('nan')
            else:
                bkg_fit_median = float('nan')
                bkg_fit_mean   = float('nan')
            # SNR from point sources (aperture-corrected preferred)
            snr_min = snr_max = snr_median = float('nan')
            if pts is not None and len(pts) > 0:
                snr_col = ('snr_apcorr' if 'snr_apcorr' in pts.colnames
                           else 'snr' if 'snr' in pts.colnames else None)
                if snr_col:
                    snr = np.asarray(pts[snr_col])
                    snr_min    = float(snr.min())
                    snr_max    = float(snr.max())
                    snr_median = float(np.median(snr))
            rows.append({
                'sca':         sca,
                'detector':    det,
                'bkg_level_mjysr': bkg_level,
                'bkg_rms':     bkg_rms,
                'bkg_fit_median': bkg_fit_median,
                'bkg_fit_mean':   bkg_fit_mean,
                # Predicted zodiacal light vs. the measured sky (both MJy/sr);
                # set by predict_zodi_maps, NaN when it did not run.
                'zodi_mjysr':  (_z := r.get('zodi_mjysr', float('nan'))),
                'bkg_fit_mjysr': (_m := r.get('bkg_fit_mjysr', float('nan'))),
                'bkg_over_zodi': _m / _z if _z and _z == _z else float('nan'),
                # STScI Roman Background Tool total (zodi + galactic light +
                # thermal) and its parts; set by predict_rbt_maps.
                'rbt_mjysr':   (_t := r.get('rbt_mjysr', float('nan'))),
                **{f'rbt_{k}_mjysr': r.get(f'rbt_{k}_mjysr', float('nan')) for k in _RBT_PARTS},
                'bkg_over_rbt': _m / _t if _t and _t == _t else float('nan'),
                'n_sources':   n_sources,
                'n_point':     n_point,
                'n_extended':  n_ext,
                'n_artifact':  int(diag.get('n_artifact_final', 0)),
                'n_bright_stars': int(diag.get('n_bright_star_final',
                                               diag.get('n_bright_stars', 0))),
                'snr_min':     snr_min,
                'snr_median':  snr_median,
                'snr_max':     snr_max,
                'zp_ab':       float(diag.get('zp_ab_used', float('nan'))),
                # WFI flux-scale correction already in zp_ab (issue #213;
                # roman-zp-correct reads these to move outputs to a new table).
                'zp_correction_dmag': float(diag.get('zp_correction_dmag', 0.0)),
                'zp_correction_table': str(diag.get('zp_correction_table', '')),
                'calibration_software_version': str(diag.get('calibration_software_version', '')),
                'crds_context': str(diag.get('crds_context', '')),
                # Measured PSF FWHM (Fix D; NaN if off or too few stars): a free
                # per-SCA image-quality monitor.
                'fwhm_psf':    float(diag.get('fwhm_psf', float('nan'))),
                'n_psf_stars': int(diag.get('n_psf_stars', 0)),
                # Fix E stellar locus and the ePSF built on it (roman_epsf).
                'locus_conc':  float(diag.get('locus_conc', float('nan'))),
                'n_locus_stars': int(diag.get('n_locus_stars', 0)),
                'epsf_fwhm':   float(diag.get('epsf_fwhm_pix', float('nan'))),
                'epsf_ee50':   float(diag.get('epsf_ee50_pix', float('nan'))),
                'epsf_ee80':   float(diag.get('epsf_ee80_pix', float('nan'))),
                'epsf_ellip':  float(diag.get('epsf_ellipticity', float('nan'))),
                'epsf_n_stars': int(_v) if (_v := diag.get('epsf_n_stars')) and _v == _v else 0,
                'epsf_reason': str(diag.get('epsf_reason', '')),
                # Aperture correction actually used (--mosaic-dir: measured
                # on the tile's stars or STPSF); NaN for SCAs.
                'ap_corr_used': float(diag.get('ap_corr_used', float('nan'))),
                'ap_corr_stpsf': float(diag.get('ap_corr_stpsf', float('nan'))),
                'ap_corr_source': str(diag.get('ap_corr_source', '')),
                'ap_corr_n_stars': int(diag.get('ap_corr_n_stars', 0)),
                # Measured-vs-STPSF difference in mag (+ = measured brighter):
                # a systematic error bar on the aperture/PSF magnitudes.
                'ap_corr_measured': float(diag.get('ap_corr_measured', float('nan'))),
                'ap_corr_sys_mag': float(diag.get('ap_corr_sys_mag', float('nan'))),
                # ePSF photometry: aperture-corrected / ePSF flux factor and
                # the stars behind it; rows fitted from < 10 % of their flux.
                'psf_flux_scale': float(diag.get('psf_flux_scale', float('nan'))),
                'n_psf_scale_stars': int(diag.get('n_psf_scale_stars', 0)),
                'n_psf_extrapolated': int(diag.get('n_psf_extrapolated', 0)),
                # Where the ePSF came from ('library' with --epsf-lib, else
                # 'exposure') and how well it fits this SCA's SNR >= 50 stars
                # ({exp}_psf_fit.csv has the 9 zones; roman_epsf_lib).
                'epsf_source': str(diag.get('epsf_source', 'exposure' if diag.get('epsf_n_stars') else '')),
                'psf_fit_chi2r': float(diag.get('psf_fit_chi2r', float('nan'))),
                'psf_fit_resid': float(diag.get('psf_fit_resid', float('nan'))),
                'psf_fit_n_flagged': int(diag.get('psf_fit_n_flagged', 0)),
                # Fix F: large-window stellar size locus and what the extended
                # screen changed (roman_pointext_demo.screen_extended).
                'win_big_locus': float(diag.get('win_big_locus', float('nan'))),
                # Fix H: share of the SCA treated as a crowded island, and
                # SNR bins of the PSF-width trend (0 = one width).
                'crowd_frac': float(diag.get('crowd_frac', float('nan'))),
                'n_psf_trend_bins': int(diag.get('n_psf_trend_bins', 0)),
                # 5-sigma point-source depth on empty sky (roman_depth): AB
                # mag in aperture and ePSF photometry, measured and from the
                # catalogue's own errors.
                **{k: diag.get(k, v) for k, v in _depth_defaults().items()},
                **{f'n_ext_screen_{k}': int(diag.get(f'n_ext_screen_{k}', 0))
                   for k in _EXT_SCREEN_REASONS},
                # --zoo-labels / --class-model: rows each changed.
                **({f'n_feedback_{k}': int(diag.get(f'n_feedback_{k}', 0))
                    for k in ('galaxy', 'star', 'artifact', 'model')}
                   if with_feedback else {}),
                # --crowdphot: which photometry ran and the crowding check
                # behind it (stars/arcmin^2 per 256 px box, |b|).
                **({'phot_method': str(diag.get('phot_method', '')),
                    **{k: float(diag.get(k, float('nan'))) for k in _CROWD_KEYS}}
                   if with_crowd else {}),
                # data + dumo (roman_dumo): JUMP_DET pixels, those set back to
                # the optimal value, and the median data+dumo / data flux of
                # the SNR >= 50 point sources.
                **({k: int(diag.get(k, 0)) for k in _DUMO_COUNT_KEYS}
                   | {k: float(diag.get(k, float('nan'))) for k in _DUMO_FLOAT_KEYS}
                   if with_dumo else {}),
            })
        else:
            # Legacy structure (old photometry.run_aperture_photometry path)
            stats = r.get('stats', {})
            sp = r.get('sp')
            tbl = r.get('table')
            snr_min = snr_max = snr_median = float('nan')
            if tbl is not None and len(tbl) > 0 and 'snr' in tbl.colnames:
                snr = tbl['snr']
                snr_min    = float(snr.min())
                snr_max    = float(snr.max())
                snr_median = float(np.median(snr))
            rows.append({
                'sca':               sca,
                'detector':          det,
                'bkg_level_mjysr':   stats.get('bkg_level', float('nan')),
                'bkg_rms':           stats.get('bkg_rms_median', float('nan')),
                'n_sources':         stats.get('n_sources', 0),
                'n_point':           stats.get('n_sources', 0),
                'n_extended':        0,
                'snr_min':           snr_min,
                'snr_median':        snr_median,
                'snr_max':           snr_max,
                'zp_ab':             float('nan'),
            })

    return Table(rows=rows) if rows else Table()


# ---------------------------------------------------------------------------
# Mosaic data persistence
# ---------------------------------------------------------------------------

def save_mosaic_data(sca_maps_fit, sca_maps_residual, sca_maps_full_fit, sca_maps_full_residual,
                     out_path, quiet=False, zodi_maps=None, rbt_maps=None):
    """Save background maps (and predicted zodi / rbt maps, MJy/sr) to a compressed .npz file."""
    arrays = {f'zodi_{sca_num:02d}': arr for sca_num, arr in (zodi_maps or {}).items()}
    arrays.update({f'rbt_{sca_num:02d}': arr for sca_num, arr in (rbt_maps or {}).items()})
    for sca_num, arr in sca_maps_fit.items():
        if arr is not None:
            arrays[f'bkg_fit_{sca_num:02d}'] = arr
    for sca_num, arr in sca_maps_residual.items():
        if arr is not None:
            arrays[f'bkg_res_{sca_num:02d}'] = arr
    for sca_num, arr in sca_maps_full_fit.items():
        if arr is not None:
            arrays[f'bkg_full_fit_{sca_num:02d}'] = arr
    for sca_num, arr in sca_maps_full_residual.items():
        if arr is not None:
            arrays[f'bkg_full_res_{sca_num:02d}'] = arr
    np.savez_compressed(out_path, **arrays)
    if not quiet:
        print(f'[roman_phot] mosaic data -> {out_path}', file=sys.stderr)


def load_mosaic_data(path):
    """Load background maps previously saved with save_mosaic_data.

    Returns
    -------
    sca_maps_fit, sca_maps_residual, sca_maps_full_fit, sca_maps_full_residual : dict
        Each maps SCA number → 2D array (or empty dict if not present in file).
    """
    data = np.load(path)
    sca_maps_fit = {}
    sca_maps_residual = {}
    sca_maps_full_fit = {}
    sca_maps_full_residual = {}
    for key in data.files:
        if key.startswith('bkg_full_fit_'):
            sca_maps_full_fit[int(key[13:])] = data[key]
        elif key.startswith('bkg_full_res_'):
            sca_maps_full_residual[int(key[13:])] = data[key]
        elif key.startswith('bkg_fit_'):
            sca_maps_fit[int(key[8:])] = data[key]
        elif key.startswith('bkg_res_'):
            sca_maps_residual[int(key[8:])] = data[key]
        # legacy keys from before fit/residual split
        elif key.startswith('bkg_full_'):
            sca_maps_full_fit[int(key[9:])] = data[key]
        elif key.startswith('bkg_'):
            sca_maps_fit[int(key[4:])] = data[key]
    print(
        f'[roman_phot] loaded mosaic data from {path} '
        f'({len(sca_maps_fit)} fit, {len(sca_maps_residual)} residual, '
        f'{len(sca_maps_full_fit)} full-fit, {len(sca_maps_full_residual)} full-residual)',
        file=sys.stderr,
    )
    return sca_maps_fit, sca_maps_residual, sca_maps_full_fit, sca_maps_full_residual


# ---------------------------------------------------------------------------
# Histogram generation
# ---------------------------------------------------------------------------

def reject_outliers(data, method='iqr', iqr_mult=1.5, clip_lo=True, clip_hi=True):
    """Reject outliers using IQR or sigma clipping."""
    if method == 'iqr':
        q1 = np.percentile(data, 25)
        q3 = np.percentile(data, 75)
        iqr = q3 - q1
        lower = q1 - iqr_mult * iqr
        upper = q3 + iqr_mult * iqr
        mask = np.ones(len(data), dtype=bool)
        if clip_lo:
            mask &= data >= lower
        if clip_hi:
            mask &= data <= upper
    else:
        raise ValueError(f'Unknown outlier method: {method}')

    n_rejected = len(data) - np.sum(mask)
    return data[mask], n_rejected


def make_histograms_from_csv(csv_path, output_path, columns=None, bins=30, outlier_method='iqr',
                             table=None, highlight_col=None, highlight_value=None,
                             highlight_label=None, overlay_table=None):
    """Generate histograms from a photometry CSV file.

    Parameters
    ----------
    csv_path : str
        Path to input CSV. Ignored when `table` is given.
    table : astropy Table, optional
        The same catalog already in memory — skips re-reading the CSV.
    output_path : str
        Path to save output image
    columns : list of str, optional
        Columns to histogram (default: aperture_sum_0, snr)
    bins : int
        Number of bins
    outlier_method : str
        Outlier rejection method ('iqr' or 'none')
    """
    import matplotlib.pyplot as plt
    from astropy.table import Table

    if columns is None:
        columns = ['aperture_sum_0', 'snr']

    if table is None:
        try:
            table = Table.read(csv_path, format='ascii.csv')
        except Exception as exc:
            print(f'[roman_phot] WARNING: failed to read {csv_path} for histograms: {exc}',
                  file=sys.stderr)
            return

    # Validate columns exist
    missing = [c for c in columns if c not in table.colnames]
    if missing:
        print(f'[roman_phot] WARNING: histogram columns not found: {missing}',
              file=sys.stderr)
        return

    n_cols = len(columns)
    n_rows = (n_cols + 1) // 2
    n_grid_cols = 1 if n_cols == 1 else 2
    fig, axes = plt.subplots(n_rows, n_grid_cols, figsize=(6 * n_grid_cols, 4 * n_rows),
                             squeeze=False)

    axes_flat = axes.flatten()

    for idx, colname in enumerate(columns):
        ax = axes_flat[idx]
        data = table[colname]

        # Filter non-finite
        valid_data = data[np.isfinite(data)]
        if len(valid_data) == 0:
            ax.text(0.5, 0.5, f'No valid data in {colname}',
                   ha='center', va='center', transform=ax.transAxes)
            ax.set_title(colname)
            continue

        # Reject outliers; magnitude columns are SNR-gated at detection time so
        # show the full range — no IQR clipping on either end.
        plot_data = valid_data
        n_rejected = 0
        if outlier_method == 'iqr' and 'mag' not in colname.lower():
            plot_data, n_rejected = reject_outliers(valid_data, method='iqr')

        if len(plot_data) == 0:
            ax.text(0.5, 0.5, f'No data left after outlier rejection',
                   ha='center', va='center', transform=ax.transAxes)
            ax.set_title(colname)
            continue

        _has_overlay = ((highlight_col and highlight_col in table.colnames)
                        or (overlay_table is not None and colname in overlay_table.colnames
                            and len(overlay_table) > 0))
        _, edges, _ = ax.hist(plot_data, bins=bins, edgecolor='black', alpha=0.7,
                              label='All' if _has_overlay else None)
        # Overlay a subset as a second histogram sharing the same bin edges,
        # stacked in a darker shade. Prefer an external overlay_table (e.g.
        # bright-star catalog) over an intra-table highlight_col selector.
        sub = None
        if overlay_table is not None and colname in overlay_table.colnames:
            sub = np.asarray(overlay_table[colname], dtype=float)
        elif highlight_col and highlight_col in table.colnames:
            mask = np.asarray(table[highlight_col]) == highlight_value
            sub = np.asarray(data)[mask]
        if sub is not None:
            sub = sub[np.isfinite(sub)]
            sub = sub[(sub >= edges[0]) & (sub <= edges[-1])]
            if len(sub):
                ax.hist(sub, bins=edges, color='#c00000', edgecolor='black',
                        alpha=0.85,
                        label=(highlight_label or highlight_value or 'overlay')
                              + f' ({len(sub)})')
                ax.legend(fontsize=9, loc='upper left')
        ax.set_xlabel(colname)
        ax.set_ylabel('Count')
        title_str = f'{colname} (n={len(plot_data)}'
        if n_rejected > 0:
            title_str += f', {n_rejected} outliers)'
        else:
            title_str += ')'
        ax.set_title(title_str)
        ax.grid(True, alpha=0.3)

        # Stats overlay
        stats_text = f'μ={np.mean(plot_data):.3g}\nσ={np.std(plot_data):.3g}\nmed={np.median(plot_data):.3g}'
        ax.text(0.98, 0.97, stats_text, transform=ax.transAxes,
               fontsize=9, verticalalignment='top', horizontalalignment='right',
               bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))

    # Hide extra
    for idx in range(len(columns), len(axes_flat)):
        axes_flat[idx].axis('off')

    fig.suptitle(f'Histograms: {", ".join(columns)}', fontsize=14, fontweight='bold')
    fig.tight_layout()
    _add_watermark(fig, dark=False)

    try:
        fig.savefig(output_path, dpi=300)
        print(f'[roman_phot] histograms -> {output_path}', file=sys.stderr)
    except Exception as exc:
        print(f'[roman_phot] WARNING: failed to save histograms: {exc}', file=sys.stderr)
    finally:
        plt.close(fig)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

class NoResultsError(RuntimeError):
    """No SCA of an exposure produced results (nothing to write)."""


def _timed_task(name, fn, *args, **kwargs):
    """Pool wrapper for output renders: run fn, report how long it took."""
    t0 = time.perf_counter()
    fn(*args, **kwargs)
    return {'task': name, 'wall_s': round(time.perf_counter() - t0, 3), 'pid': os.getpid()}


def _render_sca_overlay(thumb, pt, ext, out_path, *, art=None, bs=None, gaia=None,
                        quiet=False, max_point=2000, max_extended=1000, decimation=1,
                        bkg_level=None, bkg_rms=None, **kw):
    """Overlay render task; with ``gaia`` (fetch_gaia_for_sca kwargs) the Gaia
    query runs here too, in the pool, rather than serially in the main process."""
    gaia_xy = None
    if gaia is not None:
        _ny, _nx = thumb.shape[0] * decimation, thumb.shape[1] * decimation
        gaia_xy = fetch_gaia_for_sca(image_shape=(_ny, _nx), quiet=quiet, **gaia)
    make_sca_overlay_png(thumb, pt, ext, out_path, art_table=art, bs_table=bs,
                         quiet=quiet, gaia_xy=gaia_xy,
                         max_point=max_point, max_extended=max_extended,
                         decimation=decimation, bkg_level=bkg_level,
                         bkg_rms=bkg_rms, **kw)


def _run_phot_results(args, results, *, exp_label, exp_title, out_dir, p,
                      ra=None, dec=None, exp_start=None, pitch=None, roll=None,
                      pa_v3=None, exp_end=None, nea=None, program_dir=None, unit='MJy/sr',
                      pool=None, timer=None, l4_paths=None, yaw=None):
    """Write CSV/PNG outputs from a completed photometry results list.

    Shared by both the MAST and URI-file code paths so the output logic
    lives in one place. `results` is the list returned by `phot_exposure` or
    `phot_exposure_mast`; everything else mirrors the local variables that
    both callers already have. `nea` = exposure_nea's result (or None).
    `l4_paths` = exposure_l4's {sca: MAST L4 catalog} (or None): matched to
    every catalog row (l4_* columns), {exp_label}_l4.csv, summary l4_*.

    CSVs are written here. PNG renders (overlays, mosaics, histograms) are
    submitted to `pool` and their futures returned, so they overlap with the
    next exposure's photometry; with no pool they run in a private pool and
    this returns [] once they are done.
    """
    from astropy.table import vstack

    if not results:
        raise NoResultsError('no SCAs completed successfully')

    # Determine result structure (new point/ext or legacy single-table)
    _new_style = 'point_table' in results[0]
    render_tasks = []   # (name, fn, args, kwargs)

    def _p_sub(subdir, name):
        d = os.path.join(out_dir, subdir)
        os.makedirs(d, exist_ok=True)
        return os.path.join(d, name)

    l4_stats = l4_parts = None
    if l4_paths and _new_style:
        import roman_l4
        with _stage(timer, 'l4_merge'):
            try:
                l4_stats, l4_parts = roman_l4.attach_to_results(
                    results, l4_paths, radius=getattr(args, 'l4_match_radius', None)
                    or roman_l4.MATCH_RADIUS, quiet=args.quiet)
            except Exception as exc:           # noqa: BLE001 - optional product
                print(f'[roman_phot] WARNING: MAST L4 catalogs not merged: '
                      f'{type(exc).__name__}: {exc}', file=sys.stderr)

    with _stage(timer, 'write_csv'):
        if args.per_sca:
            for r in results:
                sca_id = r['sca']
                if _new_style:
                    for kind, key in (('point', 'point_table'), ('ext', 'ext_table'),
                                      ('artifact', 'artifact_table'),
                                      ('bright_star', 'bright_star_table')):
                        tbl = r.get(key)
                        if tbl is not None and len(tbl) > 0:
                            path = p(f'{exp_label}_sca{sca_id:02d}_{kind}.csv')
                            tbl.write(path, format='ascii.csv', overwrite=True)
                            if not args.quiet:
                                print(f'[roman_phot] wrote {path}', file=sys.stderr)
                else:
                    tbl = r.get('table')
                    if tbl is not None and len(tbl) > 0:
                        path = p(f'{exp_label}_sca{sca_id:02d}.csv')
                        tbl.write(path, format='ascii.csv', overwrite=True)
                        if not args.quiet:
                            print(f'[roman_phot] wrote {path}', file=sys.stderr)

        pt_combined = None
        ext_combined = None
        combined = None
        if _new_style:
            pt_tables  = [r['point_table'] for r in results
                          if r.get('point_table') is not None and len(r['point_table']) > 0]
            ext_tables = [r['ext_table'] for r in results
                          if r.get('ext_table') is not None and len(r['ext_table']) > 0]
            if pt_tables:
                pt_combined = vstack(pt_tables, metadata_conflicts='silent')
                pt_combined.write(p(f'{exp_label}_point_sources.csv'),
                                  format='ascii.csv', overwrite=True)
                if not args.quiet:
                    print(f'[roman_phot] point sources ({len(pt_combined)} rows) -> '
                          f'{p(f"{exp_label}_point_sources.csv")}', file=sys.stderr)
            if ext_tables:
                ext_combined = vstack(ext_tables, metadata_conflicts='silent')
                ext_combined.write(p(f'{exp_label}_extended_sources.csv'),
                                   format='ascii.csv', overwrite=True)
                if not args.quiet:
                    print(f'[roman_phot] extended sources ({len(ext_combined)} rows) -> '
                          f'{p(f"{exp_label}_extended_sources.csv")}', file=sys.stderr)
            # Artifacts (bright-star fragments, sharper-than-PSF events): their
            # own table, not in the combined catalog, so the cuts stay auditable.
            art_tables = [r['artifact_table'] for r in results
                          if r.get('artifact_table') is not None and len(r['artifact_table']) > 0]
            if art_tables:
                art_combined = vstack(art_tables, metadata_conflicts='silent')
                art_combined.write(p(f'{exp_label}_artifacts.csv'),
                                   format='ascii.csv', overwrite=True)
                if not args.quiet:
                    print(f'[roman_phot] artifacts ({len(art_combined)} rows) -> '
                          f'{p(f"{exp_label}_artifacts.csv")}', file=sys.stderr)
            # Bright-star cores: separate table because aperture flux is
            # untrustworthy (saturated core + sky annulus inside the halo),
            # so they bypass the SNR cut and stay out of the point catalog.
            bs_tables = [r['bright_star_table'] for r in results
                         if r.get('bright_star_table') is not None and len(r['bright_star_table']) > 0]
            bs_combined = None
            if bs_tables:
                bs_combined = vstack(bs_tables, metadata_conflicts='silent')
                bs_combined.write(p(f'{exp_label}_bright_stars.csv'),
                                  format='ascii.csv', overwrite=True)
                if not args.quiet:
                    print(f'[roman_phot] bright stars ({len(bs_combined)} rows) -> '
                          f'{p(f"{exp_label}_bright_stars.csv")}', file=sys.stderr)
            # Combined catalog (common columns only) — mirrors roman_pointext_demo
            all_tables = pt_tables + ext_tables
            if all_tables:
                common = None
                for tbl in all_tables:
                    if common is None:
                        common = set(tbl.colnames)
                    else:
                        common &= set(tbl.colnames)
                common = list(common) if common else []
                if common:
                    combined = vstack([t[common] for t in all_tables], metadata_conflicts='silent')
                    combined.write(p(f'{exp_label}_sources.csv'),
                                   format='ascii.csv', overwrite=True)
                    if not args.quiet:
                        print(f'[roman_phot] combined catalog ({len(combined)} rows) -> '
                              f'{p(f"{exp_label}_sources.csv")}', file=sys.stderr)
            tables = all_tables  # for downstream mosaic / histogram code that uses `tables`
        else:
            tables = [r['table'] for r in results if r.get('table') is not None and len(r['table']) > 0]
            if tables:
                combined = vstack(tables, metadata_conflicts='silent')
                combined.write(p(f'{exp_label}_sources.csv'), format='ascii.csv', overwrite=True)
                if not args.quiet:
                    print(f'[roman_phot] combined source table ({len(combined)} rows) -> '
                          f'{p(f"{exp_label}_sources.csv")}', file=sys.stderr)

        if not tables and not args.quiet:
            print('[roman_phot] WARNING: no sources detected in any SCA; combined CSV not written',
                  file=sys.stderr)

        zodi_maps, zodi_info, zodi_views = {}, None, ()
        if not getattr(args, 'no_zodi', False):
            with _stage(timer, 'zodi'):
                try:
                    zodi_maps, zodi_info = predict_zodi_maps(results, args.bkg_superpixel,
                                                             quiet=args.quiet)
                except Exception as exc:
                    print(f'[roman_phot] WARNING: zodi prediction failed: {exc}', file=sys.stderr)
        zodi_meta = _zodi_summary(results, zodi_info)
        if zodi_meta and zodi_meta['zodi_exp_mjysr'] is not None and not args.quiet:
            ratio = zodi_meta['bkg_over_zodi_exp']
            print(f'[roman_phot] predicted zodi ({zodi_meta["zodi_filter"]}): '
                  f'{zodi_meta["zodi_exp_mjysr"]:.4g} MJy/sr'
                  + (f'; measured background / zodi = {ratio:.3g}' if ratio is not None else ''),
                  file=sys.stderr)

        rbt_maps, rbt_info = {}, None
        if not getattr(args, 'no_rbt', False):
            with _stage(timer, 'rbt'):
                try:
                    rbt_maps, rbt_info = predict_rbt_maps(results, args.bkg_superpixel,
                                                          quiet=args.quiet)
                except Exception as exc:
                    print(f'[roman_phot] WARNING: rbt background prediction failed: {exc}',
                          file=sys.stderr)
        rbt_meta = _rbt_summary(results, rbt_info)
        if rbt_meta and rbt_meta['rbt_exp_mjysr'] is not None and not args.quiet:
            ratio = rbt_meta['bkg_over_rbt_exp']
            print(f'[roman_phot] predicted background (rbt, day {rbt_meta["rbt_day"]}): '
                  f'{rbt_meta["rbt_exp_mjysr"]:.4g} MJy/sr = zodi '
                  f'{rbt_meta["rbt_zodi_exp_mjysr"]:.3g} + galactic '
                  f'{rbt_meta["rbt_ism_exp_mjysr"]:.3g} + thermal '
                  f'{rbt_meta["rbt_thermal_exp_mjysr"]:.3g}'
                  + (f'; measured background / rbt = {ratio:.3g}' if ratio is not None else ''),
                  file=sys.stderr)

        summary = build_summary(results)
        nea_stats = (nea or {}).get('stats')
        if nea is not None and len(summary) > 0:
            # One value per exposure, repeated on every SCA row.
            for k, v in nea_stats.items():
                summary[k] = [v] * len(summary)
        if l4_stats is not None and len(summary) > 0:
            roman_l4.add_summary_columns(summary, l4_stats)
            roman_l4.write_l4_table(p(f'{exp_label}_l4.csv'), l4_parts)
        if len(summary) > 0:
            summary.write(p(f'{exp_label}_summary.csv'), format='ascii.csv', overwrite=True)
            if not args.quiet:
                print(f'[roman_phot] summary ({len(summary)} SCAs) -> {p(f"{exp_label}_summary.csv")}',
                      file=sys.stderr)
                _d = {k: np.asarray(summary[k], float) for k in ('depth_ap', 'depth_psf')
                      if k in summary.colnames}
                if any(np.isfinite(v).any() for v in _d.values()):
                    print('[roman_phot] 5-sigma point-source depth (AB, median over SCAs): '
                          + ', '.join(f'{k[6:]} {np.nanmedian(v):.2f} '
                                      f'({np.nanmin(v):.2f}-{np.nanmax(v):.2f})'
                                      for k, v in _d.items() if np.isfinite(v).any()),
                          file=sys.stderr)

        # Footprint of the sources, from the catalogs just written (point,
        # combined, extended: the order roman-sky reads them in).
        from roman_sky import footprint_metadata
        footprint = footprint_metadata([('point_sources', pt_combined), ('sources', combined),
                                        ('extended_sources', ext_combined)])
        _write_exposure_metadata_csv(
            p(f'{exp_label}_metadata.csv'),
            ra=ra, dec=dec, exp_start=exp_start, pitch=pitch, roll=roll, pa_v3=pa_v3,
            exp_label=exp_label, zodi=zodi_meta, rbt=rbt_meta, footprint=footprint,
            exp_end=exp_end, nea=nea_stats, yaw=yaw, quiet=args.quiet,
        )
        if nea is not None:
            import roman_nea
            roman_nea.write_samples_csv(nea['arrays'], p(f'{exp_label}_nea.csv'))
            render_tasks.append(('nea', roman_nea.plot_nea,
                                 (nea['arrays'], p(f'{exp_label}_nea.png')),
                                 dict(title=exp_title, stats=nea_stats,
                                      duration_s=nea['duration_s'], quiet=args.quiet)))

    # Per-SCA source overlay PNGs (always written when image_mosaic is enabled)
    if args.image_mosaic:
        _gaia_cache_dir = getattr(args, 'gaia_cache_dir', None) or out_dir
        for r in results:
            sca_id = r['sca']
            # Full-resolution overlay: use the un-decimated image so every
            # pixel shows.
            _full = r.get('full_image')
            overlay_img = _full if _full is not None else r.get('thumb')
            if overlay_img is None:
                continue
            overlay_dec = 1 if _full is not None else 2
            pt  = r.get('point_table') if _new_style else r.get('table')
            ext = r.get('ext_table')   if _new_style else None
            art = r.get('artifact_table') if _new_style else None
            bs  = r.get('bright_star_table') if _new_style else None
            gaia = None
            if getattr(args, 'gaia', False):
                gaia = dict(
                    wcs_hdr=r.get('wcs_hdr'),
                    g_limit=getattr(args, 'gaia_g_limit', 21.0),
                    cache_path=os.path.join(
                        _gaia_cache_dir, f'{exp_label}_sca{sca_id:02d}_gaia_dr3.ecsv'),
                    start_time=r.get('start_time'),
                )
            plot_all = getattr(args, 'plot_all_sources', True)
            _diag = r.get('diag', {}) or {}
            _bkg_level = _diag.get('bkg_level')
            _bkg_rms = _diag.get('bkg_rms_median')
            render_tasks.append((f'overlay_sca{sca_id:02d}', _render_sca_overlay,
                                 (overlay_img, pt, ext,
                                  _p_sub('overlays', f'{exp_label}_sca{sca_id:02d}_overlay.png')),
                                 dict(art=art, bs=bs, gaia=gaia, sca_num=sca_id,
                                      detector=r.get('detector'),
                                      title=exp_title, unit=unit, decimation=overlay_dec,
                                      quiet=args.quiet, bkg_level=_bkg_level,
                                      bkg_rms=_bkg_rms,
                                      max_point=None if plot_all else 2000,
                                      max_extended=None if plot_all else 1000,
                                      crowdphot_mode=getattr(args, 'crowdphot_overlay',
                                                             'good'))))

    # Effective PSFs: one FITS per SCA and a mosaic PNG.
    epsfs = {r['sca']: r.get('epsf') for r in results if r.get('epsf') and r['epsf'][0] is not None}
    if epsfs:
        import roman_epsf
        with _stage(timer, 'write_epsf'):
            for sca_id, (arr, info) in epsfs.items():
                roman_epsf.write_epsf_fits(
                    p(f'{exp_label}_sca{sca_id:02d}_epsf.fits'), arr, info, sca=sca_id,
                    detector=next((r.get('detector') for r in results if r['sca'] == sca_id), None),
                    filter_name=next((r['diag'].get('filter') for r in results if r['sca'] == sca_id), None),
                    exp_label=exp_label)
        render_tasks.append(('epsf_mosaic', roman_epsf.make_epsf_mosaic_png,
                             (epsfs, p(f'{exp_label}_epsf_mosaic.png')),
                             dict(title=f'{exp_title} — effective PSF', quiet=args.quiet)))

    # ePSF library (roman_epsf_lib): this exposure's star stamps
    # (--epsf-lib-add) and the per-zone PSF fit quality ({exp}_psf_fit.csv).
    if getattr(args, 'epsf_lib_add', None):
        import roman_epsf_lib
        with _stage(timer, 'epsf_lib_stars'):
            n_files = 0
            for r in results:
                if r.get('epsf_lib_stars'):
                    roman_epsf_lib.write_star_file(
                        args.epsf_lib_add, r['epsf_lib_stars'], exp_label=exp_label,
                        filter_name=r.get('filter'), sca=r['sca'], detector=r.get('detector'),
                        start_time=r.get('start_time'), version=_PHOT_VERSION)
                    n_files += 1
        if not args.quiet:
            print(f'[roman_phot] ePSF-library stars: {n_files} SCA file(s) -> '
                  f'{args.epsf_lib_add}/stars', file=sys.stderr)
    fit_rows = [dict(sca=r['sca'], detector=r.get('detector'), filter=r.get('filter'),
                     epsf_source=r['diag'].get('epsf_source', 'exposure'), **row)
                for r in results for row in (r.get('psf_fit_rows') or [])]
    if fit_rows:
        from astropy.table import Table as _Table
        _Table(rows=fit_rows, names=list(fit_rows[0])).write(
            p(f'{exp_label}_psf_fit.csv'), format='ascii.csv', overwrite=True)

    # Extended-source zoo: every extended source of the exposure, brightest
    # first, 400 per page. Stamps are cut here (the full-res images live in
    # `results`), each page renders in the pool.
    if args.image_mosaic and _new_style and not getattr(args, 'no_zoo', False):
        with _stage(timer, 'zoo_stamps'):
            zoo = extended_zoo_stamps(results, max_objects=getattr(args, 'zoo_max', None) or None,
                                      include_flagged=getattr(args, 'zoo_all', False))
        per_page = 400
        n_pages = int(np.ceil(len(zoo) / per_page))
        for k in range(n_pages):
            render_tasks.append((f'zoo_p{k + 1:02d}', make_extended_zoo_png,
                                 (zoo[k * per_page:(k + 1) * per_page],
                                  _p_sub('zoo', f'{exp_label}_extended_zoo_p{k + 1:02d}.png')),
                                 dict(title=exp_title, page=k + 1, n_pages=n_pages,
                                      n_total=len(zoo), quiet=args.quiet)))
        # The same zoo as one clickable page, plus what the screens took out
        # and the borderline points, for labelling (roman_zoo_label). The
        # page has every extended source (--zoo-max only limits the PNGs).
        if not getattr(args, 'no_zoo_html', False):
            try:
                import roman_zoo_label
                with _stage(timer, 'zoo_html'):
                    roman_zoo_label.write_zoo_html(
                        roman_zoo_label.zoo_tiles(results),
                        _p_sub('zoo', f'{exp_label}_zoo.html'), exp_label=exp_label,
                        title=exp_title, version=_PHOT_VERSION, quiet=args.quiet)
            except Exception as exc:
                print(f'[roman_phot] WARNING: zoo page not written: '
                      f'{type(exc).__name__}: {exc}', file=sys.stderr)
        # Persist per-source stamps + a DS9-ready GRID image. Reused later by
        # roman-zoo-align to build aligned zoos across exposures without
        # re-streaming from MAST. Off by default (~300 MB/exposure);
        # roman-zoo-force can re-cut from MAST when needed.
        if getattr(args, 'zoo_stamps_fits', False):
            try:
                from roman_zoo_stamps import write_zoo_stamps_fits
                _filter_for_stamps = None
                for r in results:
                    _filter_for_stamps = (r.get('diag') or {}).get('filter')
                    if _filter_for_stamps:
                        break
                with _stage(timer, 'zoo_stamps_fits'):
                    write_zoo_stamps_fits(
                        results,
                        p(f'{exp_label}_zoo_stamps.fits'),
                        exp_label=exp_label,
                        filter_name=_filter_for_stamps or 'UNKNOWN',
                        include_flagged=getattr(args, 'zoo_all', False),
                        quiet=args.quiet,
                    )
            except Exception as exc:
                print(f'[roman_phot] WARNING: zoo stamps FITS not written: '
                      f'{type(exc).__name__}: {exc}', file=sys.stderr)

    # Metadata to pass to mosaic functions (unit excluded — not all functions accept it)
    meta_kwargs = dict(ra=ra, dec=dec, exp_start=exp_start, pitch=pitch, roll=roll,
                       nea=nea_stats, quiet=args.quiet)

    if args.bkg_mosaic:
        sca_maps_fit      = {r['sca']: r['bkg_map_fit']          for r in results}
        sca_maps_residual = {r['sca']: r['bkg_map_residual']      for r in results}
        sca_maps_full_fit      = {r['sca']: r['bkg_map_full_fit']      for r in results}
        sca_maps_full_residual = {r['sca']: r['bkg_map_full_residual']  for r in results}
        with _stage(timer, 'save_npz'):
            save_mosaic_data(sca_maps_fit, sca_maps_residual,
                             sca_maps_full_fit, sca_maps_full_residual,
                             p(f'{exp_label}_mosaic_data.npz'), quiet=args.quiet,
                             zodi_maps=zodi_maps, rbt_maps=rbt_maps)
        # A corner note quoting the prediction in both units, so the DN/s
        # background mosaics can be read against it directly.
        zodi_note = None
        if zodi_meta and zodi_meta['zodi_exp_mjysr'] is not None:
            z = zodi_meta['zodi_exp_mjysr']
            convs = [c for c in map(_sky_photmjsr, results) if c]
            # Short lines: the note sits in the narrow gap under WFI18.
            zodi_note = f'Predicted zodi ({zodi_meta["zodi_model"]}, L2)\n{z:.3g} MJy/sr'
            if convs:
                zodi_note += f' ≈ {z / np.median(convs):.3g} DN/s'
            if zodi_meta['zodi_extrap_frac'] > 0:
                zodi_note += f'\n{zodi_meta["zodi_extrap_frac"]:.0%} of band extrapolated < 1.25 µm'
        if rbt_meta and rbt_meta['rbt_exp_mjysr'] is not None:
            t = rbt_meta['rbt_exp_mjysr']
            convs = [c for c in map(_sky_photmjsr, results) if c]
            rbt_note = f'rbt (zodi+gal+thermal)\n{t:.3g} MJy/sr'
            if convs:
                rbt_note += f' ≈ {t / np.median(convs):.3g} DN/s'
            zodi_note = f'{zodi_note}\n{rbt_note}' if zodi_note else rbt_note
        # Background mosaics always in DN/s (maps computed before MJy conversion)
        bkg_specs = [
            ('bkg_mosaic_fit', sca_maps_fit, args.bkg_superpixel, 'percentile',
             'fitted background', None),
            ('bkg_mosaic_residual', sca_maps_residual, args.bkg_superpixel, None,
             'background residual', None),
            # Full focal-plane mosaics at fine resolution
            ('bkg_mosaic_full_fit', sca_maps_full_fit, args.bkg_superpixel_full, 'percentile',
             'fitted background (fine)', None),
            ('bkg_mosaic_full_residual', sca_maps_full_residual, args.bkg_superpixel_full, None,
             'background residual (fine)', None),
            # Postage-stamp versions of the coarse bkg mosaics (dpi=75, quick-view)
            ('bkg_stamp_fit', sca_maps_fit, args.bkg_superpixel, 'percentile',
             'fitted background', 75),
            ('bkg_stamp_residual', sca_maps_residual, args.bkg_superpixel, None,
             'background residual', 75),
        ]
        for suffix, maps, sp, stretch, what, dpi in bkg_specs:
            kw = dict(superpixel=sp, title=f'{exp_title} — {what}', unit='DN/s', **meta_kwargs)
            if stretch:
                kw['stretch_mode'] = stretch
            if dpi:
                kw['dpi'] = dpi
            if stretch == 'percentile':
                kw['note'] = zodi_note
            render_tasks.append((suffix, make_bkg_mosaic_png,
                                 (maps, p(f'{exp_label}_{suffix}.png')), kw))

        if zodi_maps:
            # Predicted zodi, and measured / predicted: ~1 where the sky is
            # pure zodi; above 1 from stray light or telescope thermal (F184/F213).
            ratio_maps = {}
            for r in results:
                z, b, conv = zodi_maps.get(r['sca']), r.get('bkg_map_fit'), _sky_photmjsr(r)
                if z is not None and b is not None and conv and np.isfinite(b).any():
                    ratio_maps[r['sca']] = b * conv / z
            zodi_views = ('zodi_mosaic',) + (('bkg_over_zodi_mosaic',) if ratio_maps else ())
            render_tasks.append(('zodi_mosaic', make_bkg_mosaic_png,
                                 (zodi_maps, p(f'{exp_label}_zodi_mosaic.png')),
                                 dict(superpixel=args.bkg_superpixel, stretch_mode='percentile',
                                      title=f'{exp_title} — predicted zodiacal light',
                                      cbar_label='Predicted zodiacal light (MJy/sr)',
                                      note=zodi_note, **meta_kwargs)))
            if ratio_maps:
                render_tasks.append(('bkg_over_zodi_mosaic', make_bkg_mosaic_png,
                                     (ratio_maps, p(f'{exp_label}_bkg_over_zodi_mosaic.png')),
                                     dict(superpixel=args.bkg_superpixel, stretch_mode='percentile',
                                          title=f'{exp_title} — measured background / predicted zodi',
                                          cbar_label='Measured background / predicted zodi',
                                          note=zodi_note, **meta_kwargs)))
        if rbt_maps:
            # Same for the rbt total sky (zodi + galactic light + thermal):
            # ~1 if the model explains the whole sky, F184/F213 included.
            ratio_maps = {}
            for r in results:
                t, b, conv = rbt_maps.get(r['sca']), r.get('bkg_map_fit'), _sky_photmjsr(r)
                if t is not None and b is not None and conv and np.isfinite(b).any():
                    ratio_maps[r['sca']] = b * conv / t
            zodi_views += ('rbt_mosaic',) + (('bkg_over_rbt_mosaic',) if ratio_maps else ())
            render_tasks.append(('rbt_mosaic', make_bkg_mosaic_png,
                                 (rbt_maps, p(f'{exp_label}_rbt_mosaic.png')),
                                 dict(superpixel=args.bkg_superpixel, stretch_mode='percentile',
                                      title=f'{exp_title} — predicted background (rbt)',
                                      cbar_label='Predicted sky, rbt zodi + galactic + thermal (MJy/sr)',
                                      note=zodi_note, **meta_kwargs)))
            if ratio_maps:
                render_tasks.append(('bkg_over_rbt_mosaic', make_bkg_mosaic_png,
                                     (ratio_maps, p(f'{exp_label}_bkg_over_rbt_mosaic.png')),
                                     dict(superpixel=args.bkg_superpixel, stretch_mode='percentile',
                                          title=f'{exp_title} — measured background / rbt prediction',
                                          cbar_label='Measured background / rbt predicted sky',
                                          note=zodi_note, **meta_kwargs)))

        if tables:
            # Prefer the point catalog (has x/y cols) for the dot mosaic; fall
            # back to combined. Handed over in memory instead of re-reading CSV.
            dot_tbl = pt_combined if pt_combined is not None else combined
            render_tasks.append(('source_mosaic', make_source_dot_mosaic_png,
                                 (None, p(f'{exp_label}_source_mosaic.png')),
                                 dict(title=exp_title, table=dot_tbl, **meta_kwargs)))

    if args.image_mosaic:
        sca_thumbs = {r['sca']: r['thumb'] for r in results}
        render_tasks.append(('image_mosaic', make_image_mosaic_png,
                             (sca_thumbs, p(f'{exp_label}_image_mosaic.png')),
                             dict(title=exp_title, unit=unit, **meta_kwargs)))
        sca_stamps = {r['sca']: r.get('stamp') for r in results}
        render_tasks.append(('stamp_mosaic', make_image_mosaic_png,
                             (sca_stamps, p(f'{exp_label}_stamp_mosaic.png')),
                             dict(title=exp_title, unit=unit, dpi=75, **meta_kwargs)))

    if not args.no_hist and tables:
        # Point catalog uses flux_corrected/snr columns; fall back gracefully
        hist_tbl = pt_combined if (_new_style and pt_combined is not None) else combined
        render_tasks.append(('histograms', make_histograms_from_csv,
                             (None, p(f'{exp_label}_histograms.png')),
                             dict(columns=['flux_corrected', 'snr'] if _new_style
                                  else ['aperture_sum_0', 'snr'],
                                  table=hist_tbl)))
        # Magnitude histogram — only when mag_ab was computed (new-style point catalog)
        if _new_style and pt_combined is not None and 'mag_ab' in pt_combined.colnames:
            _bs_overlay = (bs_combined if bs_combined is not None
                           and 'mag_ab' in bs_combined.colnames else None)
            # "All" is every star: point sources plus bright stars, so the bins
            # span both and the bright end is not cut off at the point range.
            from astropy.table import Table as _Table
            _all_mag = _Table({'mag_ab': np.concatenate(
                [np.asarray(pt_combined['mag_ab'], float)]
                + ([np.asarray(_bs_overlay['mag_ab'], float)] if _bs_overlay is not None else []))})
            render_tasks.append(('magnitudes', make_histograms_from_csv,
                                 (None, p(f'{exp_label}_magnitudes.png')),
                                 dict(columns=['mag_ab'], table=_all_mag,
                                      overlay_table=_bs_overlay,
                                      highlight_label='Bright stars')))

    # Create symlinks in program-level background/ and image/ folders. Links
    # may briefly dangle until the renders above land; that's fine.
    with _stage(timer, 'symlinks'):
        _link_program_views(args, exp_label, program_dir, zodi_views=zodi_views)

    if not render_tasks:
        return []
    with _stage(timer, 'render_submit'):
        if pool is not None:
            return [pool.submit(_timed_task, name, fn, *a, **kw)
                    for name, fn, a, kw in render_tasks]
    with _stage(timer, 'render'), _TemporaryPool(None, len(render_tasks), len(render_tasks)) as own:
        futs = [own.submit(_timed_task, name, fn, *a, **kw) for name, fn, a, kw in render_tasks]
        for fut in as_completed(futs):
            fut.result()
    return []


def _relink(link, target):
    if os.path.lexists(link):
        os.remove(link)
    os.symlink(target, link)


def _link_program_views(args, exp_label, program_dir, zodi_views=()):
    """Program-level background/, image/, image/postage-stamp/ symlink views."""
    if not program_dir or not (args.bkg_mosaic or args.image_mosaic):
        return
    if args.bkg_mosaic:
        bkg_dir = os.path.join(program_dir, 'background')
        # (subfolder-relative-to-bkg_dir, kind, suffixes)
        # Depths: coarse/        = 3 levels up to program_dir, then exposures/{exp}
        #         postage-stamp/stamp_fit/   = 4 levels up
        #         postage-stamp/stamp_residual/ = 4 levels up
        #         full_fit/      = 3 levels up
        #         full_residual/ = 3 levels up
        # up = levels from link dir to program_dir; target = exposures/{exp}/{fname}
        # background/coarse/              -> ../..          (2)
        # background/postage-stamp/*/     -> ../../..       (3)
        # background/full_{fit,residual}/ -> ../..          (2)
        bkg_specs = [
            (os.path.join('coarse'),                           'bkg_mosaic', ('fit', 'residual'),    2),
            (os.path.join('postage-stamp', 'stamp_fit'),       'bkg_stamp',  ('fit',),               3),
            (os.path.join('postage-stamp', 'stamp_residual'),  'bkg_stamp',  ('residual',),           3),
            (os.path.join('full_fit'),                         'bkg_mosaic', ('full_fit',),           2),
            (os.path.join('full_residual'),                    'bkg_mosaic', ('full_residual',),      2),
        ]
        if zodi_views:
            # background/zodi/ -> ../.. (2): predicted zodi / rbt + measured/predicted
            d = os.path.join(bkg_dir, 'zodi')
            os.makedirs(d, exist_ok=True)
            for kind in zodi_views:
                fname = f'{exp_label}_{kind}.png'
                _relink(os.path.join(d, fname),
                        os.path.join('..', '..', 'exposures', exp_label, fname))
        for sub, kind, suffixes, up in bkg_specs:
            d = os.path.join(bkg_dir, sub)
            os.makedirs(d, exist_ok=True)
            for suffix in suffixes:
                fname = f'{exp_label}_{kind}_{suffix}.png'
                _relink(os.path.join(d, fname),
                        os.path.join(*(['..'] * up), 'exposures', exp_label, fname))
    if args.image_mosaic:
        for sub, kind in (('image', 'image_mosaic'),
                          (os.path.join('image', 'postage-stamp'), 'stamp_mosaic')):
            d = os.path.join(program_dir, sub)
            os.makedirs(d, exist_ok=True)
            fname = f'{exp_label}_{kind}.png'
            # image/ -> ..  (1); image/postage-stamp/ -> ../..  (2)
            up = 1 if sub == 'image' else 2
            _relink(os.path.join(d, fname),
                    os.path.join(*(['..'] * up), 'exposures', exp_label, fname))


def build_parser():
    ap = argparse.ArgumentParser(
        description='Aperture photometry across all SCAs of a Roman WFI exposure.',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )

    # MAST query flags — same set as roman_fits.py.  When any MAST filter is
    # supplied (and --uri-file is omitted), the script queries MAST, streams
    # the SCAs, and runs photometry without touching the local disk.
    from roman_mast import add_list_data_args
    add_list_data_args(ap)
    ap.add_argument(
        '--exposures', default=None, metavar='SPEC',
        help="Additional exposure filter, by **filename number** (the "
             "4-digit '_NNNN_' field). Accepts ranges: '1', '1-4', "
             "'1,3', or 'all'. If omitted, every exposure the query "
             "returns is used — combine with --exposure N (singular) to "
             "pin one via the MAST server-side filter. Ignored when "
             "--uri-file is used.",
    )
    ap.add_argument(
        '--scas', default=None, metavar='SPEC',
        help="Restrict to a subset of SCAs, e.g. '4' or '1-6' or '1,3,5'. "
             "Applies to both MAST and --uri-file modes.  Default: all SCAs.",
    )
    ap.add_argument(
        '--list', action='store_true',
        help='Query MAST and print the matching exposures, then exit without '
             'streaming or running photometry.  MAST mode only.',
    )

    ap.add_argument(
        '--uri-file', metavar='PATH',
        help='Text file with one S3 (or local) URI per line.  Mutually '
             'exclusive with the MAST query flags above; one of the two must '
             'be given unless --remake-mosaics is used. For local L2 '
             '(e.g. roman-l1-batch output) prefer --l2-dir: it splits the '
             'files into exposures and reads their pointing metadata.',
    )
    ap.add_argument(
        '--stack-dir', metavar='PATH',
        help='Directory of stacked per-SCA FITS written by '
             '`roman-fits --stack` (contains sca_NN.fits). Runs photometry '
             'on the stack as if it were a single exposure. Reprojected '
             'stacks carry ERR and DQ extensions, which are used; same-SCA '
             'stacks have neither, so err is synthesized and dq is treated '
             'as all-zero. Mutually exclusive with --uri-file and the MAST '
             'query flags.',
    )
    ap.add_argument(
        '--mosaic-dir', metavar='PATH',
        help='A roman-mosaic output folder (or its tiles/ folder). Each '
             'full-res tile is measured like an SCA, padded with '
             '--mosaic-pad px of its neighbours; a source belongs to the tile '
             'its centre is in. NEXP = 0 pixels are masked, the zeropoint '
             'comes from the MJy/sr pixel area. Writes to '
             '<root>/<program>/mosaic_phot/<label>/; image/background '
             'mosaics and sky models are off. Mutually exclusive with the '
             'other inputs. The WFI zp correction (--zp-correction) is not '
             'applied: a tile mixes SCAs, so it belongs in the images.',
    )
    ap.add_argument('--mosaic-pad', type=int, default=128, metavar='PX',
                    help='--mosaic-dir: neighbour pixels around each tile (default 128)')
    ap.add_argument('--mosaic-apcorr', choices=('stpsf', 'measured'), default='stpsf',
                    help='--mosaic-dir aperture correction: stpsf (default) = one STPSF '
                         'value (WFI10 centre); measured = EE(r_ap)/EE(4.95") from a '
                         'median stack of the tile\'s own isolated stars, times STPSF '
                         'for the tail. On the 1084 deep mosaics STPSF matches the '
                         'single-exposure catalogues and measured does not (deep tiles '
                         'carry extra light 0.4-1.1" round stars): '
                         'notes/phot1084_deep_2026-12-11.md')
    ap.add_argument('--mosaic-tiles', metavar='LIST',
                    help='--mosaic-dir: comma-separated tile names (x03y04) or '
                         '1-based tile numbers to run (default: all)')
    ap.add_argument(
        '--per-sca', action='store_true',
        help='Also write sca{NN}.csv for each SCA inside the output directory',
    )
    ap.add_argument(
        '--workers', type=int, default=None, metavar='N',
        help='Parallel worker processes (default: SLURM_CPUS_PER_TASK, else the '
             'CPUs this process may use, capped by --mem-per-worker under SLURM '
             'and at 18). Peak is ~1-3 GB per worker on a crowded 4k SCA; '
             'reduce if workers are OOM-killed.',
    )

    ap.add_argument(
        '--config', metavar='PATH',
        help='Path to configuration file (default: search ~/config.ini, '
             'then ./config.ini)',
    )


    # Photometry tuning
    # Defaults = DEFAULT_PHOT_PARAMS (Maxime's notebook settings).
    ap.add_argument('--fwhm',          type=float, default=DEFAULT_PHOT_PARAMS['fwhm_pix'], metavar='N',
                    help='Point-source PSF FWHM in pixels (default: %(default)s)')
    ap.add_argument('--det-sigma',     type=float, default=DEFAULT_PHOT_PARAMS['detection_sigma'], metavar='N',
                    help='Point-source detection threshold in σ (default: %(default)s)')
    ap.add_argument('--det-sigma-extended', type=float,
                    default=DEFAULT_PHOT_PARAMS['detection_sigma_extended'], metavar='N',
                    help='Extended-source detection threshold in σ (default: %(default)s)')
    ap.add_argument('--aper',          type=float, default=DEFAULT_PHOT_PARAMS['aperture_radius_fwhm'], metavar='N',
                    help='Aperture radius as multiple of FWHM (default: %(default)s)')
    ap.add_argument('--annulus-inner', type=float, default=DEFAULT_PHOT_PARAMS['annulus_inner_fwhm'], metavar='N',
                    help='Inner annulus radius as multiple of FWHM (default: %(default)s)')
    ap.add_argument('--annulus-outer', type=float, default=DEFAULT_PHOT_PARAMS['annulus_outer_fwhm'], metavar='N',
                    help='Outer annulus radius as multiple of FWHM (default: %(default)s)')
    ap.add_argument('--snr-threshold', type=float, default=DEFAULT_PHOT_PARAMS['snr_threshold'], metavar='N',
                    help='Minimum SNR to keep a point source; 0 = off (default: %(default)s)')
    ap.add_argument('--no-stpsf', action='store_true',
                    help='Disable STPSF aperture correction (apply flat correction = 1.0)')
    ap.add_argument('--no-pam', action='store_true',
                    help='Disable CRDS PAM correction (zeropoint is still computed)')
    ap.add_argument('--max-ellipticity', type=float, default=DEFAULT_PHOT_PARAMS['max_ellipticity'], metavar='N',
                    help='Maximum ellipticity for point-source classification (default: %(default)s)')
    # Bright-star / classification fixes A-D (notebooks/bright_stars_extended_sources.ipynb).
    ap.add_argument('--sat-dilate', type=int, default=DEFAULT_PHOT_PARAMS['sat_dilate'], metavar='PX',
                    help='Pixels grown around DQ SATURATED pixels before masking (default: %(default)s)')
    ap.add_argument('--no-hotpix-mask', action='store_true',
                    help='Fix A off: mask every pixel above 100x sky rms (the old flux ceiling, '
                         'which also masks bright-star cores) instead of single hot pixels only.')
    ap.add_argument('--no-bright-stars', action='store_true',
                    help='Fix B off: do not relabel the ring/spike fragments around bright '
                         'stars as artifacts.')
    ap.add_argument('--no-measure-fwhm', action='store_true',
                    help='Fix D off: detect with --fwhm and classify on the stellar locus '
                         'instead of measuring the PSF width and classifying by width vs PSF.')
    ap.add_argument('--no-stellar-locus', action='store_true',
                    help='Fix E off: take the PSF stars from the Fix-D point class and '
                         'classify by fitted width only (the 2026-09-26 behaviour), instead '
                         'of finding the stars as the most concentrated population and '
                         'also testing concentration.')
    ap.add_argument('--no-ext-screen', action='store_true',
                    help='Fix F off: keep every row Fix D/E calls extended (bright stars, '
                         'star pairs, star fans, streaks and coreless halo patches included) '
                         'instead of screening the extended class.')
    ap.add_argument('--no-ext-context', action='store_true',
                    help='Fix G off: keep extended rows that sit on a bright star\'s '
                         'diffraction spike, and do not flag spike-crossed sources or pieces '
                         'of a galaxy that has its own whole-segment row (ext_flag on_spike / '
                         'fragment, hidden from the zoo).')
    ap.add_argument('--no-crowded', action='store_true',
                    help='Fix H off: no local background in crowded islands (globular '
                         'clusters: the core is then one undeblended segment) and one PSF '
                         'width for all SNRs, even when the PSF stars are only the brightest '
                         '(then ordinary stars come out too_sharp artifacts). Sparse fields '
                         'are the same either way.')
    cp = ap.add_argument_group(
        'CrowdPhot.jl (crowded fields; needs Julia, see docs/reference/crowdphot.md)')
    cp.add_argument('--crowdphot', choices=('off', 'auto', 'on'), default='off',
                    help='auto: check each SCA for crowding (star-peak density, '
                         '--crowd-max-glat) and photometer crowded ones with CrowdPhot.jl '
                         '(simultaneous ePSF fit of every star, CRDS ePSF) instead of the '
                         'roman-phot pipeline; on: every SCA. Point sources only (no '
                         'extended/bright-star/artifact tables on those SCAs). '
                         '(default: %(default)s)')
    cp.add_argument('--crowd-density', type=float, default=1500.0, metavar='N',
                    help='auto: a 256 px box is crowded above N stars per arcmin^2 '
                         '(5-sigma peaks; default: %(default)s)')
    cp.add_argument('--crowd-min-frac', type=float, default=0.2, metavar='F',
                    help='auto: the SCA is crowded when crowded boxes cover this share '
                         'of it (default: %(default)s)')
    cp.add_argument('--crowd-max-glat', type=float, default=0.0, metavar='DEG',
                    help='auto: also crowded when the SCA centre is within DEG of the '
                         'galactic plane (default: %(default)s = off)')
    cp.add_argument('--crowdphot-fit', choices=('simultaneous', 'sequential'),
                    default='simultaneous',
                    help='CrowdPhot fitter (default: %(default)s)')
    cp.add_argument('--crowdphot-fit-rad', type=float, default=5.0, metavar='PX',
                    help='CrowdPhot fitting box half-width (default: %(default)s)')
    cp.add_argument('--crowdphot-sigma', type=float, default=5.0, metavar='N',
                    help='CrowdPhot detection threshold (default: %(default)s)')
    cp.add_argument('--crowdphot-max-iter', type=int, default=3, metavar='N',
                    help='CrowdPhot detect/fit passes at most (default: %(default)s)')
    cp.add_argument('--crowdphot-image', choices=('data', 'dumo'), default='data',
                    help='image CrowdPhot fits: the L2 data (optimal ramp fit) or data + '
                         'dumo (uniform-weight fit; JUMP_DET pixels as --dumo-jumps). The '
                         'crowding check always uses data (default: %(default)s)')
    cp.add_argument('--no-crowdphot-epsf', action='store_true',
                    help='CrowdPhot SCAs: skip estimating their ePSF from the SCA\'s own '
                         'stars (CrowdPhot seed + neighbour-subtracted rebuild, '
                         'roman_crowd_epsf; it replaces the standard path\'s ePSF in '
                         '{exp}_sca{NN}_epsf.fits, the ePSF mosaic and the epsf_* columns)')
    cp.add_argument('--crowdphot-refit-epsf', action='store_true',
                    help='CrowdPhot SCAs: fit again with the ePSF rebuilt from the SCA\'s own '
                         'stars instead of the CRDS model (+1.5-3 min per SCA). For defocused '
                         'or otherwise off-model PSFs: 1055 EP2 F213 EP1-EP2 scatter 0.07 -> 0.02 '
                         'mag. phot_method becomes "crowdphot own-ePSF ..."')
    cp.add_argument('--crowdphot-refit-psf', default=None, metavar='FITS',
                    help='with --crowdphot-refit-epsf: refit with this ePSF (roman_epsf FITS: '
                         'OVERSAMP header, sum / OVERSAMP**2 = 1) instead of the SCA\'s rebuild, e.g. '
                         'the median of good exposures when a rebuild fails (one SCA per run: use --scas)')
    cp.add_argument('--crowdphot-epsf-cycles', type=int, default=2, metavar='N',
                    help='neighbour-subtracted rebuild cycles of that ePSF (default: '
                         '%(default)s)')
    cp.add_argument('--crowdphot-epsf-stars', type=int, default=300, metavar='N',
                    help='stars per rebuild cycle; 0 = no cap, use every clean star above '
                         '--crowdphot-epsf-min-snr (default: %(default)s)')
    cp.add_argument('--crowdphot-epsf-min-snr', type=float, default=None, metavar='SNR',
                    help='rebuild stars need at least this PSF SNR (default: 50)')
    cp.add_argument('--crowdphot-mem', type=float, default=16.0, metavar='GB',
                    help='memory of one CrowdPhot SCA (Julia fit + ePSF rebuild + the '
                         'worker): under SLURM, at most (allocated - workers x '
                         '--mem-per-worker) / (this - --mem-per-worker) crowded SCAs run '
                         'at once on the node, the other workers keep going on ordinary '
                         'SCAs (default: %(default)s; measured peaks: '
                         'crowdphot_julia_rss_mb in the summary, timing.json)')
    cp.add_argument('--crowdphot-slots', type=int, default=None, metavar='N',
                    help='crowded SCAs at once, overriding the --crowdphot-mem estimate '
                         '(0 = no limit)')
    cp.add_argument('--crowdphot-keep', default=None, metavar='DIR',
                    help='keep each SCA\'s CrowdPhot job folder (inputs, catalog.csv, '
                         'residual.f32) under DIR, for debugging')
    cp.add_argument('--crowdphot-min-snr', type=float, default=10.0, metavar='N',
                    help='quality flags: cp_flag low_snr below this PSF SNR '
                         '(default: %(default)s)')
    cp.add_argument('--crowdphot-max-chisq-rel', type=float, default=3.0, metavar='R',
                    help='quality flags: cp_flag bad_fit when cp_chisq is more than R '
                         'times the SCA\'s median cp_chisq at that magnitude '
                         '(cp_chisq_rel; default: %(default)s)')
    cp.add_argument('--crowdphot-max-bright-q', type=float, default=1.0, metavar='Q',
                    help='quality flags: cp_flag near_bright when a brighter neighbour\'s '
                         'flux ratio x r_px^-3 (its PSF wing at the source vs the source; '
                         'cp_bright_q) exceeds Q: peaks on spikes and halos, close blends '
                         '(default: %(default)s)')
    cp.add_argument('--crowdphot-min-spread', type=float, default=-0.005, metavar='S',
                    help='quality flags: cp_flag too_sharp when cp_spread_model < S '
                         '(sharper than the PSF: cosmic rays, hot pixels; default: '
                         '%(default)s)')
    cp.add_argument('--crowdphot-overlay', choices=('good', 'all'), default='good',
                    help='CrowdPhot SCAs in the overlay PNGs: one small dot per source, '
                         'only rows without a cp_flag (good) or every row (all; flagged '
                         'ones in grey) (default: %(default)s)')
    ap.add_argument('--no-psf-phot', action='store_true',
                    help='Measure point sources and bright stars with aperture photometry '
                         '(the pre-2026-09-29 fluxes) instead of the ePSF fit. Bright-star '
                         'aperture fluxes are unreliable: their cores sit under the saturation '
                         'mask.')
    import roman_zp_correct
    roman_zp_correct.add_cli_options(ap, what='magnitudes and depths')
    ap.add_argument('--no-depth', action='store_true',
                    help='Skip the 5-sigma depth per SCA (random empty-sky apertures and '
                         'ePSF fits; depth_* columns in the summary stay NaN).')
    ap.add_argument('--depth-apertures', type=int, default=DEFAULT_PHOT_PARAMS['depth_n'],
                    metavar='N', help='Empty-sky positions per SCA for the depth '
                                      '(default: %(default)s)')
    ap.add_argument('--no-dumo', action='store_true',
                    help='Skip the second aperture + ePSF measurement on data + dumo (the '
                         'uniform-weight ramp fit in every L2 file; *_dumo columns). Saves '
                         'downloading the dumo array (~33 MB per SCA) and ~1 s per SCA.')
    ap.add_argument('--dumo-jumps', choices=['clip', 'keep', 'data'],
                    default=DEFAULT_PHOT_PARAMS['dumo_jumps'],
                    help='JUMP_DET pixels in data + dumo, which still carry the cosmic ray: '
                         "'clip' takes the optimal (data) value where |dumo| is large "
                         "(--dumo-cr-nsigma, --dumo-cr-frac), 'keep' keeps every one, "
                         "'data' replaces every one (default: %(default)s)")
    ap.add_argument('--dumo-cr-nsigma', type=float, default=DEFAULT_PHOT_PARAMS['dumo_cr_nsigma'],
                    metavar='N', help="--dumo-jumps clip: use data where |dumo| > N x "
                                      "sqrt(err^2 + (FRAC x signal)^2) (default: %(default)s)")
    ap.add_argument('--dumo-cr-frac', type=float, default=DEFAULT_PHOT_PARAMS['dumo_cr_frac'],
                    metavar='FRAC', help="--dumo-jumps clip: FRAC above; star cores differ by "
                                         "a few %% between the two fits (default: %(default)s)")
    ap.add_argument('--zoo-all', action='store_true',
                    help="Extended-source zoo: also show rows with ext_flag 'edge', "
                         "'multi', 'fragment' or 'on_spike' (hidden by default).")
    ap.add_argument('--conc-ext-nsigma', type=float, default=DEFAULT_PHOT_PARAMS['conc_ext_nsigma'],
                    metavar='N', help='Fix E: extended if the concentration is this many sigma '
                                      'below the stellar locus (default: %(default)s)')
    ap.add_argument('--psf-ext-nsigma', type=float, default=DEFAULT_PHOT_PARAMS['psf_ext_nsigma'],
                    metavar='N', help='Fix D/E: extended if the fitted FWHM is this many sigma '
                                      'wider than the PSF (default: %(default)s)')
    ap.add_argument('--legacy-classify', action='store_true',
                    help='All bright-star/classification fixes off (A-E): the pre-2026-09 '
                         'catalogs, with no artifact table.')
    ap.add_argument('--no-epsf', action='store_true',
                    help='Skip the effective-PSF build (roman_epsf: ~3-5 s per SCA; '
                         '{exp}_sca{NN}_epsf.fits, {exp}_epsf_mosaic.png, epsf_* summary columns).')
    ap.add_argument('--epsf-lib', metavar='DIR', default=None,
                    help='Use the ePSF library in DIR (roman-epsf-lib build) instead of an ePSF '
                         'built from this exposure\'s stars: 9 ePSFs per SCA, interpolated to '
                         'each star for the PSF fit, and the middle one as the point-source '
                         'detection kernel. SCAs/filters missing from the library fall back to '
                         'the exposure ePSF (summary column epsf_source).')
    ap.add_argument('--no-epsf-lib-detect', action='store_true',
                    help='With --epsf-lib: keep the --fwhm Gaussian detection kernel; use the '
                         'library only for the PSF fit.')
    ap.add_argument('--epsf-lib-add', metavar='DIR', default=None,
                    help='Save this exposure\'s clean ePSF stars (stellar locus, SNR >= 50, '
                         'isolated; up to 40 per zone of a 3x3 SCA grid) to the ePSF library in '
                         'DIR, as DIR/stars/FILTER/scaNN/EXP.fits. Rebuild the library with '
                         '`roman-epsf-lib build DIR`. Catalogs are unchanged.')
    ap.add_argument('--no-zoo', action='store_true',
                    help='Skip the extended-source zoo PNGs ({exp}_extended_zoo_pNN.png: '
                         'a stamp of every extended source, brightest first, 400 per page).')
    ap.add_argument('--zoo-max', type=int, default=1000, metavar='N',
                    help='Zoo PNG pages for the N brightest extended sources (default: 1000; '
                         '0 = all). Does not affect the catalog — every extended source is '
                         'still in {exp}_extended_sources.csv — nor the zoo page '
                         '({exp}_zoo.html), which shows them all.')
    ap.add_argument('--no-zoo-html', action='store_true',
                    help='Skip zoo/{exp}_zoo.html, the page where every extended source, the '
                         'screened rows and borderline points can be clicked as galaxy / star / '
                         'artifact (roman-zoo-label; right-click asks SIMBAD). Written whenever '
                         'the zoo PNGs are.')
    ap.add_argument('--zoo-labels', action='append', default=None, metavar='PATH',
                    help='Labels saved from zoo pages (a *_zoo_labels.csv, a merged '
                         'roman-zoo-label collect file, or a folder searched for them; '
                         'repeatable). Every detection within 0.3" of a labelled object '
                         'takes its class: galaxy -> extended, star -> point, artifact -> '
                         "artifact (psf_flag 'user_label'). Column class_source = 'label'.")
    ap.add_argument('--class-model', default=None, metavar='JSON',
                    help='Model from roman-zoo-trainer / roman-zoo-label train: extended rows it '
                         "scores below its threshold get ext_flag 'model_doubt' (see "
                         '--class-model-action); every row gets p_galaxy. Labels (--zoo-labels) '
                         'win over the model. Default: the repo-wide model '
                         'calib/zoo/class_model.json when it exists (roman-zoo-trainer writes it).')
    ap.add_argument('--no-class-model', action='store_true',
                    help='Do not apply any class model (not even calib/zoo/class_model.json).')
    ap.add_argument('--class-model-action', choices=('flag', 'remove'), default='flag',
                    help="flag: doubted rows stay in the extended catalog with ext_flag "
                         "'model_doubt' (shown on the zoo page's Screened tab); remove: they go "
                         "to the artifact table (psf_flag 'class_model'). (default: %(default)s)")
    ap.add_argument('--zoo-stamps-fits', action='store_true',
                    help='Also write {exp}_zoo_stamps.fits (per-source stamps, ~300 MB per '
                         'exposure). Off by default; needed only to re-run roman-zoo-align '
                         'without re-streaming from MAST (roman-zoo-force can re-cut on demand).')
    ap.add_argument('--legacy-phot', action='store_true',
                    help='Use the old DAOStarFinder + polynomial background pipeline '
                         '(photometry.py) instead of the two-pass segmentation pipeline. '
                         'Produces a single source catalog; no point/extended split, no STPSF.')
    ap.add_argument('--bkg-poly',      type=int,   default=3,    metavar='N',
                    help='2D polynomial degree for old-style background (default: 3; '
                         'only used when --bkg-method poly)')
    ap.add_argument('--bkg-method', choices=['mesh', 'poly'], default='mesh',
                    help='Background estimation method for mosaics: '
                         '"mesh" (default) uses Background2D to follow stray-light structure; '
                         '"poly" uses a global 2D polynomial (faster, simpler)')

    # Background mosaic options
    ap.add_argument('--bkg-only', action='store_true',
                    help='Skip source detection/photometry; compute and save background maps only. '
                         'Implies --bkg-mosaic.')
    ap.add_argument('--bkg-mosaic', action='store_true', default=True,
                    help='Produce background + source-density mosaic PNGs and save mosaic_data.npz (default: enabled)')
    ap.add_argument('--no-bkg-mosaic', dest='bkg_mosaic', action='store_false',
                    help='Disable background mosaic generation')
    ap.add_argument('--image-mosaic', action='store_true', default=True,
                    help='Produce a focal-plane image mosaic PNG (::2 decimation, 300 dpi) (default: enabled)')
    ap.add_argument('--no-image-mosaic', dest='image_mosaic', action='store_false',
                    help='Disable image mosaic generation')
    ap.add_argument('--remake-mosaics', metavar='PATH',
                    help='Skip photometry; regenerate mosaic PNGs from a previously saved mosaic_data.npz')
    ap.add_argument('--bkg-superpixel', type=int, default=512, metavar='N',
                    help='Superpixel bin size in pixels for bkg_mosaic.png (default: 512)')
    ap.add_argument('--bkg-superpixel-full', type=int, default=32, metavar='N',
                    help='Superpixel bin size for bkg_mosaic_full.png fitted background (default: 32)')
    ap.add_argument('--bkg-mask-sigma', type=float, default=1.5, metavar='N',
                    help='Source detection threshold for masking, in σ (default: 1.5)')
    ap.add_argument('--bkg-dilate', type=int, default=20, metavar='N',
                    help='Source mask dilation radius in pixels (default: 20)')

    # Gaia overlay
    ap.add_argument('--gaia', action='store_true',
                    help='Overlay Gaia DR3 positions on per-SCA overlay PNGs (requires --image-mosaic)')
    ap.add_argument('--gaia-g-limit', type=float, default=21.0, metavar='MAG',
                    help='Faint magnitude cut for Gaia DR3 query in G band (default: 21.0)')
    ap.add_argument('--gaia-cache-dir', metavar='DIR', default=None,
                    help='Directory to cache per-SCA Gaia ECSV files (default: output directory)')

    ap.add_argument('--no-zodi', action='store_true',
                    help='Skip the zodipy zodiacal-light prediction (zodi_mosaic.png, '
                         'bkg_over_zodi_mosaic.png, zodi_* CSV columns)')
    ap.add_argument('--no-nea', action='store_true',
                    help='Skip the guiding noise-equivalent angle (std of the WFIF_FAC_EPSILON/'
                         'DELTA/ZETA telemetry from the MAST Engineering DB over the exposure: '
                         'nea_*_mas CSV columns, NEA in the mosaic titles, {exp}_nea.csv/.png). '
                         'Needs MAST_API_TOKEN and pandas; skipped with a warning without them')
    ap.add_argument('--no-l4', action='store_true',
                    help="Skip MAST's own (L4) source catalogs. By default (MAST and --l2-dir "
                         'runs) each SCA\'s r..._cat.parquet is put in <exposure>/l4/ (from '
                         '<exposure>/l2/ (older outputs), <program>/l2/ or next to the '
                         'local _cal.asdf if there, else '
                         'downloaded), matched to every catalog row (l4_* columns: L4 label, '
                         'separation, class, PSF/aperture/Kron AB mags, flags), written whole '
                         'to {exp}_l4.csv with the roman-phot row each L4 source matched, and '
                         'summarised per SCA in the summary (l4_dmag_psf/aper = L4 - roman-phot '
                         'for clean stars at SNR > 50). Needs pyarrow (and a MAST token to '
                         'download); skipped with a warning without them')
    ap.add_argument('--l4-match-radius', type=float, default=None, metavar='ARCSEC',
                    help='Match radius for point sources, bright stars and artifacts '
                         '(default 0.1; extended sources: 0.3)')
    ap.add_argument('--no-rbt', action='store_true',
                    help='Skip the STScI Roman Background Tool prediction (rbt_mosaic.png, '
                         'bkg_over_rbt_mosaic.png, rbt_* CSV columns). It downloads ~0.6 MB '
                         'per 0.46-deg sky pixel the first time (cache: $ROMAN_RBT_CACHE, '
                         'default ~/.cache/roman-mast-tools/rbt)')

    # Histogram generation
    ap.add_argument('--no-hist', action='store_true',
                    help='Skip histogram generation at the end')
    ap.add_argument('--no-plot-all-sources', dest='plot_all_sources',
                    action='store_false',
                    help='Limit overlays to the 2000 brightest point sources and '
                         '1000 brightest extended sources. By default all sources are plotted.')
    ap.set_defaults(plot_all_sources=True)

    ap.add_argument(
        '--DN', action='store_true',
        help='Keep data in DN/s units instead of the default MJy/sr conversion. '
             'When set, conversion_megajanskys from the ASDF metadata is not applied.',
    )

    # Performance / profiling / batch
    ap.add_argument('--mem-per-worker', type=float, default=3.0, metavar='GB',
                    help='When --workers is not given, cap the auto worker count so '
                         'workers x GB fits the SLURM memory allocation (default: 3.0; '
                         'ignored outside SLURM).')
    ap.add_argument('--stream-threads', type=int, default=8, metavar='N',
                    help='Threads for --prefetch / --image-mosaic-only streaming (default: 8)')
    ap.add_argument('--prefetch', action='store_true',
                    help='MAST mode: stream all SCAs into the main process first, then fan '
                         'out (the pre-2026-09 flow). Default streams inside each worker.')
    ap.add_argument('--synth-err', action='store_true',
                    help='Ignore the L2 err array and synthesize sqrt(data + rms^2) '
                         '(the old MAST-path behaviour).')
    ap.add_argument('--share-bkg', action='store_true',
                    help='Reuse the photometry background fit for the background mosaics '
                         'instead of a second iterative Background2D fit (faster; masks '
                         'differ slightly, so maps are not bit-identical).')
    ap.add_argument('--deblend-nlevels', type=int, default=None, metavar='N',
                    help='deblend_sources multi-threshold levels for the point pass '
                         '(default: 32). Fewer is faster; changes the catalog.')
    ap.add_argument('--deblend-max-area', type=int, default=None, metavar='PX',
                    help='point-pass segments larger than PX pixels are not deblended '
                         '(default: 100000; 0 = deblend everything, can take hours on '
                         'crowded fields / bright-star halos)')
    ap.add_argument('--profile', metavar='DIR', default=os.environ.get('ROMAN_PHOT_PROFILE'),
                    help='cProfile the main process and every SCA worker into DIR '
                         '({exp_label}_main.prof, {exp_label}_scaNN.prof). View with '
                         'snakeviz or python -m pstats. Env: ROMAN_PHOT_PROFILE.')
    ap.add_argument('--no-timing', action='store_true',
                    help='Do not write {exp_label}_timing.json (per-stage wall/CPU/RSS).')

    return ap


# ---------------------------------------------------------------------------
# Exposure-level driver (shared by the CLI and roman_phot_batch)
# ---------------------------------------------------------------------------

@dataclass
class ExposureJob:
    """One exposure to process: a MAST `Exposure`, a (uri, filename) list,
    or a directory of stacked per-SCA FITS written by `roman-fits --stack`."""
    exp: Any = None
    pairs: Optional[list] = None
    stack_dir: Optional[str] = None
    mosaic_dir: Optional[str] = None


def _resolve_output_root(args):
    if getattr(args, 'config', None):
        config = configparser.ConfigParser()
        config.read(args.config)
        output_root = (config.get('paths', 'output_root', fallback=None)
                       if 'paths' in config else None)
        if output_root:
            output_root = os.path.expandvars(os.path.expanduser(output_root))
        if not output_root or not _is_writable_root(output_root):
            if output_root:
                print(f'[roman_phot] output_root from {args.config} ({output_root}) '
                      f'is not writable on this system; falling back to current directory',
                      file=sys.stderr)
            output_root = os.getcwd()
        return output_root
    return load_config(quiet=args.quiet)


def _exposure_names(job):
    """(exp_label, exp_title, program) for a job, matching the historical layout."""
    if job.exp is not None:
        exp = job.exp
        element = (exp.optical_element or 'unknown').lower()
        exp_label = f'{exp.visit_id}_{exp.exposure:04d}_{element}'
        exp_time_s = float(exp.exposure_time) if exp.exposure_time is not None else None
        exp_time_str = f'  {exp_time_s:.1f}s' if exp_time_s is not None else ''
        exp_title = (f'WFI {exp.visit_id}  '
                     f'Exp: {exp.exposure:04d}  '
                     f'{exp.optical_element or "?"}{exp_time_str}')
        return exp_label, exp_title, exp.visit_id[:5]
    if job.stack_dir is not None:
        meta = _stack_dir_header(job.stack_dir)
        visit_id = meta.get('visit_id') or 'stack'
        element = (meta.get('filter') or 'unknown').lower()
        n = meta.get('n_sca', 0)
        label_base = os.path.basename(os.path.normpath(job.stack_dir))
        exp_label = f'{label_base}_{element}'
        exp_title = (f'WFI {visit_id}  Stack ({n} SCA)  '
                     f'{meta.get("filter") or "?"}')
        program = (visit_id[:5] if visit_id and visit_id != 'stack' else 'stack')
        return exp_label, exp_title, program
    if job.mosaic_dir is not None:
        meta = _mosaic_dir_header(job.mosaic_dir)
        d = os.path.normpath(job.mosaic_dir)
        if os.path.basename(d) == 'tiles':
            d = os.path.dirname(d)
        exp_label = meta.get('label') or os.path.basename(d)
        exp_title = (f'Mosaic {exp_label}  {meta.get("filter") or "?"}  '
                     f'({meta.get("n_exp") or "?"} exp, {meta.get("n_tiles", 0)} tiles)')
        prog = str(meta.get('program') or '').strip()
        program = f'{int(prog):05d}' if prog.isdigit() else 'mosaic'
        return exp_label, exp_title, program
    first = parse_filename(job.pairs[0][1])
    # Filenames start with 'r'; MAST's visit_id (and the MAST-mode layout)
    # doesn't.
    visit_id = first['visit_id']
    visit_id = visit_id[1:] if visit_id.startswith('r') else visit_id
    exp_label = f'{visit_id}_{first["exposure_num"]}_{first["filter"].lower()}'
    exp_title = (f'WFI {visit_id}  '
                 f'Exp: {first["exposure_num"]}  '
                 f'{first["filter"]}')
    return exp_label, exp_title, visit_id[:5]


def _job_subdir(job):
    # Mosaic catalogs stay out of exposures/, which the program-level tools
    # (roman-catalog, roman-trend, ...) read as single exposures.
    return 'mosaic_phot' if job.mosaic_dir is not None else 'exposures'


def exposure_output_dir(job, output_root):
    exp_label, _, program = _exposure_names(job)
    return os.path.join(output_root, program, _job_subdir(job), exp_label), exp_label


def _class_model_from_args(args):
    """--class-model path; None with --no-class-model. Without either, the
    repo-wide model calib/zoo/class_model.json (roman-zoo-trainer, issue
    #235) if it exists and is good enough for a default
    (roman_zoo_trainer.default_model_status), else None."""
    if getattr(args, 'no_class_model', False):
        return None
    if getattr(args, 'class_model', None):
        return os.path.abspath(args.class_model)
    import roman_zoo_trainer
    return roman_zoo_trainer.default_model_path(quiet=getattr(args, 'quiet', False))


def _zp_correction_from_args(args):
    import roman_zp_correct
    return roman_zp_correct.from_cli(getattr(args, 'zp_correction', None),
                                     getattr(args, 'no_zp_correction', False))


def phot_kwargs_from_args(args):
    return dict(
        fwhm_pix=args.fwhm,
        detection_sigma=args.det_sigma,
        detection_sigma_extended=args.det_sigma_extended,
        aperture_radius_fwhm=args.aper,
        annulus_inner_fwhm=args.annulus_inner,
        annulus_outer_fwhm=args.annulus_outer,
        snr_threshold=args.snr_threshold,
        apply_stpsf=not args.no_stpsf,
        apply_pam=not args.no_pam,
        max_ellipticity=args.max_ellipticity,
        use_legacy=args.legacy_phot,
        synth_err=args.synth_err,
        deblend_nlevels=args.deblend_nlevels,
        deblend_max_area=args.deblend_max_area,
        bkg_only=args.bkg_only,
        sat_dilate=args.sat_dilate,
        mosaic_apcorr=getattr(args, 'mosaic_apcorr', 'stpsf'),
        hot_pixel_mask=not (args.no_hotpix_mask or args.legacy_classify),
        bright_stars=not (args.no_bright_stars or args.legacy_classify),
        windowed_size=not args.legacy_classify,
        measure_fwhm=not (args.no_measure_fwhm or args.legacy_classify),
        stellar_locus=not (args.no_stellar_locus or args.legacy_classify),
        ext_screen=not (args.no_ext_screen or args.no_stellar_locus or args.legacy_classify),
        ext_context=not (args.no_ext_context or args.no_ext_screen or args.no_stellar_locus
                         or args.legacy_classify),
        epsf=not args.no_epsf,
        psf_phot=not (args.no_psf_phot or args.no_epsf),
        depth=not args.no_depth,
        depth_n=args.depth_apertures,
        dumo=not args.no_dumo,
        dumo_jumps=args.dumo_jumps,
        dumo_cr_nsigma=args.dumo_cr_nsigma,
        dumo_cr_frac=args.dumo_cr_frac,
        epsf_lib=args.epsf_lib,
        epsf_lib_detect=not args.no_epsf_lib_detect,
        epsf_lib_add=bool(args.epsf_lib_add),
        zoo_labels=tuple(os.path.abspath(x) for x in (getattr(args, 'zoo_labels', None) or ())),
        class_model=_class_model_from_args(args),
        class_model_action=getattr(args, 'class_model_action', 'flag'),
        conc_ext_nsigma=args.conc_ext_nsigma,
        psf_ext_nsigma=args.psf_ext_nsigma,
        # Loaded once here: workers get a plain {(filter, sca): dmag} dict.
        zp_correction=_zp_correction_from_args(args),
        crowded=not (args.no_crowded or args.legacy_classify),
        crowdphot=getattr(args, 'crowdphot', 'off'),
        crowdphot_image=getattr(args, 'crowdphot_image', 'data'),
        crowdphot_opts=dict(
            crowd_density=args.crowd_density, crowd_min_frac=args.crowd_min_frac,
            crowd_max_glat=args.crowd_max_glat, fit_type=args.crowdphot_fit,
            fit_rad=args.crowdphot_fit_rad, detect_sigma=args.crowdphot_sigma,
            max_iter=args.crowdphot_max_iter,
            epsf=not args.no_crowdphot_epsf, epsf_cycles=args.crowdphot_epsf_cycles,
            refit_epsf=getattr(args, 'crowdphot_refit_epsf', False),
            refit_psf_file=(os.path.abspath(args.crowdphot_refit_psf) if getattr(args, 'crowdphot_refit_psf', None) else None),
            epsf_stars=args.crowdphot_epsf_stars,
            epsf_min_snr=args.crowdphot_epsf_min_snr,
            keep=(os.path.abspath(args.crowdphot_keep) if args.crowdphot_keep else None),
            flags=dict(min_snr=args.crowdphot_min_snr,
                       max_chisq_rel=args.crowdphot_max_chisq_rel,
                       max_bright_q=args.crowdphot_max_bright_q,
                       min_spread=args.crowdphot_min_spread)),
    )


def bkg_kwargs_from_args(args):
    if not (args.bkg_mosaic or args.bkg_only):
        return None
    return dict(
        superpixel=args.bkg_superpixel,
        superpixel_full=args.bkg_superpixel_full,
        mask_sigma=args.bkg_mask_sigma,
        dilate_radius=args.bkg_dilate,
        bkg_poly_degree=args.bkg_poly,
        bkg_method=args.bkg_method,
        share_bkg=args.share_bkg,
    )


def _host_info(n_workers):
    import platform
    info = {'hostname': platform.node(), 'workers': n_workers,
            'cpus_available': default_workers(), 'python': platform.python_version()}
    for var in ('SLURM_JOB_ID', 'SLURM_ARRAY_JOB_ID', 'SLURM_ARRAY_TASK_ID',
                'SLURM_CPUS_PER_TASK', 'SLURM_MEM_PER_NODE', 'SLURM_JOB_PARTITION'):
        if os.environ.get(var):
            info[var.lower()] = os.environ[var]
    return info


def write_timing_json(path, *, exp_label, main_timer, results, n_workers,
                      renders=None, render_errors=None, extra=None):
    """{exp_label}_timing.json: per-SCA and exposure-level stage timings.

    Written last, after every render finished, so its presence also marks
    the exposure as complete (roman_phot_batch uses it as the done marker).
    """
    import json
    doc = {
        'exp_label': exp_label,
        'written_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
        'host': _host_info(n_workers),
        'main': main_timer.as_dict(),
        'scas': [r['timing'] for r in results if r.get('timing')],
        'renders': renders or [],
        'render_errors': render_errors or [],
    }
    if extra:
        doc.update(extra)
    tmp = path + '.tmp'
    with open(tmp, 'w') as f:
        json.dump(doc, f, indent=1, default=str)
    os.replace(tmp, path)


class _PendingExposure:
    """Renders still running in the pool; finish() waits, then writes timing."""

    def __init__(self, futures, finalize):
        self.futures = futures
        self._finalize = finalize
        self._t_submit = time.perf_counter()

    def finish(self):
        renders, errors = [], []
        for fut in self.futures:
            try:
                renders.append(fut.result())
            except Exception as exc:
                errors.append(f'{type(exc).__name__}: {exc}')
                print(f'[roman_phot] WARNING: render task failed: {exc}', file=sys.stderr)
        # Time from render submission until all renders were collected —
        # overlapped with the next exposure, so not part of main total_wall_s.
        self._finalize(renders, errors, round(time.perf_counter() - self._t_submit, 3))


def process_exposure(args, job, *, pool, n_workers, output_root, phot_kwargs,
                     bkg_kwargs, missions=None):
    """Photometer one exposure and write its outputs; renders stay in flight.

    Returns a _PendingExposure whose finish() waits for the PNG renders and
    writes {exp_label}_timing.json. Raises NoResultsError if every SCA failed.
    """
    t_started = time.time()
    exp_label, exp_title, program = _exposure_names(job)
    program_dir = os.path.join(output_root, program)
    out_dir = os.path.join(program_dir, _job_subdir(job), exp_label)
    os.makedirs(out_dir, exist_ok=True)
    if not args.quiet:
        print(f'[roman_phot] output directory: {out_dir}/', file=sys.stderr)

    def p(name, _d=out_dir):
        return os.path.join(_d, name)

    profile_dir = getattr(args, 'profile', None)
    main_prof = os.path.join(profile_dir, f'{exp_label}_main.prof') if profile_dir else None
    timer = StageTimer('main')
    use_mjy = not args.DN
    common = dict(phot_kwargs=phot_kwargs, bkg_kwargs=bkg_kwargs, out_dir=out_dir,
                  max_workers=n_workers, image_mosaic=args.image_mosaic,
                  quiet=args.quiet, exp_label=exp_label, use_mjy=use_mjy,
                  pool=pool, profile_dir=profile_dir)
    ra = dec = exp_start = pitch_deg = roll_deg = pa_v3 = exp_end = nea = l4_paths = None
    stream_timings = None

    with _maybe_cprofile(main_prof):
        if job.exp is not None:
            exp = job.exp
            scas = None
            if getattr(args, 'scas', None):
                from roman_mast import parse_int_spec
                scas = parse_int_spec(args.scas)
            if args.prefetch:
                from roman_fits import stream_materialized
                from roman_mast import close_streams
                stream_timings = {}
                with timer.stage('stream_prefetch'):
                    dm_dict = stream_materialized(
                        exp, missions, scas=scas, max_workers=args.stream_threads,
                        timings=stream_timings,
                        extra_attrs=('dumo',) if _want_dumo(phot_kwargs) else (),
                    )
                try:
                    with timer.stage('photometry'):
                        results = phot_exposure_mast(dm_dict, **common)
                finally:
                    close_streams(dm_dict)
            else:
                with timer.stage('photometry'):
                    results = phot_exposure_mast_stream(
                        exp, server=getattr(args, 'server', None), scas=scas,
                        local=(missions if getattr(missions, 'is_local', False)
                               else None), **common)

            # Pitch/roll/yaw (roman_attitude: JPL Horizons Sun, astropy offline)
            with timer.stage('pitch_roll'):
                try:
                    from roman_mast import compute_pitch_roll
                    pitch_deg, roll_deg = compute_pitch_roll(exp)
                except Exception as e:      # noqa: BLE001 - bad metadata
                    if not args.quiet:
                        print(f'[roman_phot] WARNING: could not compute pitch/roll: {e}',
                              file=sys.stderr)
            ra, dec, pa_v3 = exp.ra_v1, exp.dec_v1, exp.pa_v3
            exp_start = str(exp.exposure_start_time) if exp.exposure_start_time else None
            exp_end = str(exp.exposure_end_time) if exp.exposure_end_time else None
            # Guiding noise-equivalent angle from the EDB's FAC telemetry.
            if not getattr(args, 'no_nea', False):
                with timer.stage('nea'):
                    nea = exposure_nea(exp_start, exp_end, server=getattr(args, 'server', None),
                                       quiet=args.quiet)
            # MAST's own (L4) source catalogs of the same SCA files, into <exp>/l4/.
            if not getattr(args, 'no_l4', False) and results:
                with timer.stage('l4_fetch'):
                    l4_paths = exposure_l4(exp, [r['sca'] for r in results], out_dir,
                                           missions=missions, program_dir=program_dir,
                                           server=getattr(args, 'server', None),
                                           quiet=args.quiet)
        elif job.stack_dir is not None:
            # Stacked-FITS path: load arrays from sca_NN.fits, dispatch
            # through the pool. No MAST exposure metadata available —
            # ra/dec/pitch/roll stay None; FILTER + DATE-BEG + photcal come
            # from the per-SCA FITS headers.
            if getattr(args, 'scas', None):
                from roman_mast import parse_int_spec
                scas = set(parse_int_spec(args.scas))
            else:
                scas = None
            with timer.stage('stack_load'):
                stack_arrays = load_stack_dir(job.stack_dir)
                if scas is not None:
                    stack_arrays = {s: a for s, a in stack_arrays.items() if s in scas}
            with timer.stage('photometry'):
                results = phot_exposure_stack(stack_arrays, **common)
            # Try to recover an exposure start time from any SCA's header.
            for a in stack_arrays.values():
                if a.get('start_time'):
                    exp_start = str(a['start_time'])
                    break
        elif job.mosaic_dir is not None:
            # Tiles load in the workers (each with its neighbours' edges).
            wanted = getattr(args, 'mosaic_tiles', None)
            with timer.stage('photometry'):
                results = phot_mosaic_dir(
                    job.mosaic_dir, pad=args.mosaic_pad,
                    tiles_wanted=set(wanted.split(',')) if wanted else None, **common)
        else:
            # URI-file path doesn't have exposure metadata, so all values are None
            with timer.stage('photometry'):
                results = phot_exposure(job.pairs, **common)

        futures = _run_phot_results(
            args, results,
            exp_label=exp_label, exp_title=exp_title,
            out_dir=out_dir, p=p,
            ra=ra, dec=dec, exp_start=exp_start, pitch=pitch_deg, roll=roll_deg,
            pa_v3=pa_v3, exp_end=exp_end, nea=nea, program_dir=program_dir,
            unit='DN/s' if args.DN else 'MJy/sr',
            pool=pool, timer=timer, l4_paths=l4_paths,
            yaw=getattr(job.exp, 'yaw', None),
        )

    timer.freeze()

    def finalize(renders, errors, render_wait_s):
        # One line per exposure in the roman-phot digest (roman-phot-digest).
        roman_phot_digest.record_exposure(
            out_dir, exp_label, program=program, input_mode=_input_mode(job, missions),
            wall_s=timer.as_dict()['total_wall_s'], started=t_started, quiet=args.quiet)
        if args.no_timing:
            return
        extra = {'render_wait_s': render_wait_s}
        if stream_timings:
            extra['stream_prefetch'] = stream_timings
        write_timing_json(p(f'{exp_label}_timing.json'), exp_label=exp_label,
                          main_timer=timer, results=results, n_workers=n_workers,
                          renders=renders, render_errors=errors, extra=extra)
        if not args.quiet:
            print(f'[roman_phot] timing -> {p(f"{exp_label}_timing.json")}', file=sys.stderr)

    return _PendingExposure(futures, finalize)


def exposure_nea(exp_start, exp_end, *, server=None, quiet=False):
    """The exposure's guiding NEA (roman_nea) as {'stats', 'arrays',
    'duration_s'} for _run_phot_results, or None when it can't be had (no
    token, no pandas, EDB down: a warning, the run goes on). `server` =
    roman-phot's MAST server URL (mastint → the EDB's 'int')."""
    try:
        import roman_nea
    except Exception as exc:                   # noqa: BLE001 - optional product
        print(f'[roman_phot] WARNING: NEA not computed: {exc}', file=sys.stderr)
        return None
    stats, samples = roman_nea.exposure_nea(
        exp_start, exp_end, server='int' if 'mastint' in str(server or '') else 'mast',
        quiet=quiet)
    if stats is None:
        return None
    return dict(stats=stats, arrays=roman_nea.sample_arrays(samples, exp_start),
                duration_s=(roman_nea._utc(exp_end) - roman_nea._utc(exp_start)).total_seconds())


def exposure_l4(exp, scas, out_dir, *, missions=None, program_dir=None, server=None,
                quiet=False):
    """{sca: path} of MAST's L4 source catalogs (roman_l4) of the exposure's
    SCA files, put in <out_dir>/l4/: already there, else copied from
    <out_dir>/l2/ (where they went before issue #242, and where roman-asdf
    puts them in an exposure folder), <program>/l2/ (roman-l4 fetch /
    roman-asdf) or from next to a local `_cal.asdf` (--l2-dir), else
    downloaded. None when that can't be done
    (no pyarrow, no token, MAST down: a warning, the run goes on)."""
    try:
        import pyarrow  # noqa: F401 - roman_l4 reads the catalogs with it
        import roman_l4
    except Exception as exc:                   # noqa: BLE001 - optional product
        print(f'[roman_phot] WARNING: MAST L4 catalogs not added: {exc}', file=sys.stderr)
        return None
    names = {s: roman_l4.l4_filename(exp.visit_id, exp.exposure, s, exp.optical_element)
             for s in scas}
    dest, search = roman_l4.exposure_l4_dirs(out_dir)
    if program_dir:
        search.append(os.path.join(program_dir, 'l2'))
    local = getattr(missions, 'is_local', False)
    if local:
        prefix = f'r{exp.visit_id}_{int(exp.exposure):04d}_'
        search += sorted({os.path.dirname(p) for fn, p in missions.paths.items()
                          if fn.startswith(prefix)})
    try:
        return roman_l4.find_or_fetch(names, dest, search_dirs=search,
                                      missions=None if local else missions, server=server,
                                      attempts=2, wait_s=5, quiet=quiet)
    except Exception as exc:                   # noqa: BLE001
        print(f'[roman_phot] WARNING: MAST L4 catalogs not added: {type(exc).__name__}: {exc}',
              file=sys.stderr)
        return None


def _input_mode(job, missions=None):
    if job.exp is not None:
        return 'l2' if getattr(missions, 'is_local', False) else 'mast'
    return ('stack' if job.stack_dir is not None else
            'mosaic' if job.mosaic_dir is not None else 'uri')


def _record_failed(job, label, error, output_root, missions=None, started=None):
    """A failed exposure's line in the roman-phot digest."""
    try:
        out_dir, _ = exposure_output_dir(job, output_root)
        program = _exposure_names(job)[2]
    except Exception:
        out_dir = program = None
    roman_phot_digest.record_failure(
        label, error, program=program, out_dir=out_dir,
        input_mode=_input_mode(job, missions), started=started,
        wall_s=time.time() - started if started else None)


def run_exposures(args, jobs, *, output_root=None, missions=None):
    """Process jobs through one shared worker pool. Returns failed exp labels.

    Each exposure's PNG renders are left running while the next exposure's
    SCAs start; they are collected (and the timing JSON written) once that
    next exposure's photometry is done.
    """
    output_root = output_root or _resolve_output_root(args)
    phot_kwargs = phot_kwargs_from_args(args)
    bkg_kwargs = bkg_kwargs_from_args(args)
    n_workers = resolve_workers(args.workers, args.mem_per_worker)
    if not args.quiet:
        print(f'[roman_phot] {len(jobs)} exposure(s), {n_workers} worker process(es)',
              file=sys.stderr)
    _setup_crowd_slots(args, n_workers)

    failed = []
    pending = None
    labels = [_exposure_names(job)[0] for job in jobs]
    try:
        pool = start_worker_pool(n_workers, quiet=args.quiet)
    except RuntimeError as exc:
        print(f'[roman_phot] ERROR: {exc}', file=sys.stderr)
        for job, label in zip(jobs, labels):
            _record_failed(job, label, f'no worker pool ({exc})', output_root, missions)
        return labels

    # A dead worker (OOM kill, /dev/shm wiped) breaks the whole pool; without
    # a rebuild every later exposure in this task fails instantly. Rebuild
    # (at most 3 times per run) and give the exposure one retry.
    rebuilds_left = 3

    def rebuild(pool):
        nonlocal rebuilds_left
        pool.shutdown(wait=False, cancel_futures=True)
        if rebuilds_left <= 0:
            return None
        rebuilds_left -= 1
        try:
            return start_worker_pool(n_workers, quiet=args.quiet)
        except RuntimeError as exc:
            print(f'[roman_phot] ERROR: {exc}', file=sys.stderr)
            return None

    try:
        for i, (job, label) in enumerate(zip(jobs, labels)):
            current = None
            t_job = time.time()
            for attempt in (1, 2):
                try:
                    current = process_exposure(
                        args, job, pool=pool, n_workers=n_workers, output_root=output_root,
                        phot_kwargs=phot_kwargs, bkg_kwargs=bkg_kwargs, missions=missions,
                    )
                    break
                except NoResultsError as exc:
                    err = str(exc)
                except Exception as exc:
                    import traceback
                    traceback.print_exc()
                    err = f'{type(exc).__name__}: {exc}'
                if not _pool_is_broken(pool):
                    print(f'[roman_phot] ERROR: {label}: {err}', file=sys.stderr)
                    failed.append(label)
                    _record_failed(job, label, err, output_root, missions, t_job)
                    break
                print(f'[roman_phot] WARNING: {label}: worker pool broke ({err}); '
                      f'rebuilding', file=sys.stderr)
                pool = rebuild(pool)
                if pool is None:
                    break
                if attempt == 2:
                    print(f'[roman_phot] ERROR: {label}: {err}', file=sys.stderr)
                    failed.append(label)
                    _record_failed(job, label, err, output_root, missions, t_job)
            if pool is None:
                rest = labels[i:]
                print(f'[roman_phot] ERROR: worker pool unusable; giving up on '
                      f'{len(rest)} remaining exposure(s)', file=sys.stderr)
                failed.extend(rest)
                for j, lab in zip(jobs[i:], rest):
                    _record_failed(j, lab, f'worker pool unusable ({err})', output_root,
                                   missions, t_job if j is job else None)
                break
            if pending is not None:
                pending.finish()
            pending = current
        if pending is not None:
            pending.finish()
    finally:
        if pool is not None:
            pool.shutdown(wait=True)
    return failed


def select_exposures(res, args):
    """Resolve --exposures / --visit-id against a MAST query result."""
    from roman_mast import parse_int_spec
    # Values are **filename exposure numbers** (the 4-digit '_NNNN_' field),
    # NOT positions in res.exposures. Also filter by --visit-id when
    # specified, since the server-side --exposure filter matches
    # observation_id='*NNNN' across all visits.
    exp_spec = getattr(args, 'exposures', None)
    wanted_visit_id = getattr(args, 'visit_id', None) or None
    if not exp_spec or str(exp_spec).strip().lower() in ('all', '*', ''):
        if wanted_visit_id:
            return [e for e in res.exposures if e.visit_id == str(wanted_visit_id)]
        return list(res.exposures)
    wanted = set(parse_int_spec(exp_spec))
    picked, matched = [], set()
    for e in res.exposures:
        if int(e.exposure) in wanted:
            if wanted_visit_id and e.visit_id != str(wanted_visit_id):
                continue
            picked.append(e)
            matched.add(int(e.exposure))
    missing = wanted - matched
    if missing:
        avail = sorted({int(e.exposure) for e in res.exposures})
        sys.exit(f'[roman_phot] ERROR: no exposures with filename '
                 f'number(s) {sorted(missing)}; available: {avail}')
    return picked


_MAST_FILTER_ARGS = ('program', 'execution_plan', 'pass_', 'segment', 'observation',
                     'visit', 'detector', 'visit_id', 'exposure', 'optical_element',
                     'exposure_type', 'product_type', 'l2_dir')


def has_mast_filter(args):
    return any(getattr(args, a, None) not in (None, '') for a in _MAST_FILTER_ARGS)


def _setup_quiet(args):
    # If --quiet is set (from roman_mast add_list_data_args), apply it to photometry
    if not hasattr(args, 'quiet'):
        args.quiet = False
    if args.quiet:
        warnings.filterwarnings('ignore')
        import logging
        # Suppress astroquery INFO messages
        logging.getLogger('astroquery').setLevel(logging.CRITICAL)
        logging.getLogger('roman_mast').setLevel(logging.CRITICAL)
        # Also suppress astropy log INFO messages that go to stderr
        from astropy import log as astropy_log
        astropy_log.setLevel('ERROR')


def _remake_mosaics(args):
    sca_maps_fit, sca_maps_residual, sca_maps_full_fit, sca_maps_full_residual = \
        load_mosaic_data(args.remake_mosaics)
    out_dir = os.path.dirname(os.path.abspath(args.remake_mosaics))
    exp_label = os.path.basename(out_dir)
    if sca_maps_fit:
        make_bkg_mosaic_png(
            sca_maps_fit, os.path.join(out_dir, f'{exp_label}_bkg_mosaic_fit.png'),
            superpixel=args.bkg_superpixel,
            stretch_mode='percentile',
            title=f'WFI {exp_label} — fitted background',
        )
        make_bkg_mosaic_png(
            sca_maps_fit, os.path.join(out_dir, f'{exp_label}_bkg_stamp_fit.png'),
            superpixel=args.bkg_superpixel,
            stretch_mode='percentile',
            title=f'WFI {exp_label} — fitted background',
            dpi=75,
        )
    if sca_maps_residual:
        make_bkg_mosaic_png(
            sca_maps_residual, os.path.join(out_dir, f'{exp_label}_bkg_mosaic_residual.png'),
            superpixel=args.bkg_superpixel,
            title=f'WFI {exp_label} — background residual',
        )
        make_bkg_mosaic_png(
            sca_maps_residual, os.path.join(out_dir, f'{exp_label}_bkg_stamp_residual.png'),
            superpixel=args.bkg_superpixel,
            title=f'WFI {exp_label} — background residual',
            dpi=75,
        )
    if sca_maps_full_fit:
        make_bkg_mosaic_png(
            sca_maps_full_fit, os.path.join(out_dir, f'{exp_label}_bkg_mosaic_full_fit.png'),
            superpixel=args.bkg_superpixel_full,
            stretch_mode='percentile',
            title=f'WFI {exp_label} — fitted background (fine)',
        )
    if sca_maps_full_residual:
        make_bkg_mosaic_png(
            sca_maps_full_residual, os.path.join(out_dir, f'{exp_label}_bkg_mosaic_full_residual.png'),
            superpixel=args.bkg_superpixel_full,
            title=f'WFI {exp_label} — background residual (fine)',
        )
    sources_csv = os.path.join(out_dir, f'{exp_label}_sources.csv')
    if os.path.exists(sources_csv):
        make_source_dot_mosaic_png(
            sources_csv, os.path.join(out_dir, f'{exp_label}_source_mosaic.png'),
            title=f'WFI {exp_label}',
        )


@roman_cmdlog.logged('roman-phot')
def main(argv=None):
    args = build_parser().parse_args(argv)
    _setup_quiet(args)
    _enable_stack_dump()

    # --remake-mosaics: skip photometry, load saved arrays and re-render PNGs
    if args.remake_mosaics:
        _remake_mosaics(args)
        return

    if args.crowdphot != 'off' and not (args.list or getattr(args, 'list_kinds', False)):
        import roman_crowdphot
        try:
            roman_crowdphot.check_install(quiet=args.quiet)
        except RuntimeError as exc:
            sys.exit(f'[roman_phot] ERROR: {exc}')

    # ---------------------------------------------------------------------------
    # Determine input mode: MAST query, local URI file, or stacked FITS dir
    # ---------------------------------------------------------------------------
    stack_dir = getattr(args, 'stack_dir', None)
    mosaic_dir = getattr(args, 'mosaic_dir', None)
    use_mast = (has_mast_filter(args) and not args.uri_file and not stack_dir
                and not mosaic_dir)

    if stack_dir and (args.uri_file or has_mast_filter(args)):
        sys.exit('[roman_phot] ERROR: --stack-dir is mutually exclusive with '
                 '--uri-file and the MAST query flags')
    if mosaic_dir and (stack_dir or args.uri_file or has_mast_filter(args)):
        sys.exit('[roman_phot] ERROR: --mosaic-dir is mutually exclusive with '
                 '--stack-dir, --uri-file and the MAST query flags')

    if mosaic_dir:
        if not mosaic_tiles(mosaic_dir):
            sys.exit(f'[roman_phot] ERROR: no roman-mosaic tiles (*_xNNyNN.fits '
                     f'with MOSX0) in {mosaic_dir}')
        # The focal-plane mosaics and sky models assume 18 SCAs of one exposure.
        args.image_mosaic = False
        args.bkg_mosaic = False
        args.no_zodi = args.no_rbt = True
        if args.crowdphot != 'off' or args.epsf_lib_add:
            sys.exit('[roman_phot] ERROR: --crowdphot / --epsf-lib-add need a real '
                     'detector; not with --mosaic-dir')
        if not args.quiet:
            print(f'[roman_phot] mosaic dir {mosaic_dir}: '
                  f'{len(mosaic_tiles(mosaic_dir))} tile(s)', file=sys.stderr)
        failed = run_exposures(args, [ExposureJob(mosaic_dir=mosaic_dir)])
        if failed:
            sys.exit(f'[roman_phot] ERROR: {", ".join(failed)} failed')
        return

    if not use_mast and not args.uri_file and not stack_dir:
        sys.exit(
            '[roman_phot] ERROR: supply --stack-dir, --mosaic-dir, --uri-file, --l2-dir OR MAST '
            'query flags (--program / --visit-id / --pass / etc.) unless '
            '--remake-mosaics is used'
        )

    missions = None
    if use_mast:
        # -----------------------------------------------------------------------
        # MAST path: query → stream (in the workers) → photometry
        # -----------------------------------------------------------------------
        from roman_mast import list_data_from_args, print_summary, print_kinds

        if getattr(args, 'list_kinds', False):
            print_kinds()
            return

        # Force sca_only=True so we only get per-SCA L2 cal files.
        args.sca_only = True

        res = list_data_from_args(args)

        if args.list:
            print_summary(res)
            return

        if res.n_exposures == 0:
            print_summary(res)
            sys.exit('[roman_phot] ERROR: no exposures found for the given MAST filters')

        jobs = [ExposureJob(exp=e) for e in select_exposures(res, args)]
        missions = res.missions   # used by --prefetch, and by --l2-dir's workers
    elif stack_dir:
        # -----------------------------------------------------------------------
        # Stacked-FITS path: load sca_NN.fits from roman-fits --stack output
        # -----------------------------------------------------------------------
        if not os.path.isdir(stack_dir):
            sys.exit(f'[roman_phot] ERROR: --stack-dir not a directory: {stack_dir}')
        files = _stack_sca_files(stack_dir)
        if not files:
            sys.exit(f'[roman_phot] ERROR: no sca_NN.fits files in {stack_dir}')
        if getattr(args, 'scas', None):
            from roman_mast import parse_int_spec
            wanted = set(parse_int_spec(args.scas))
            files = [(s, p) for s, p in files if s in wanted]
            if not files:
                sys.exit('[roman_phot] ERROR: no SCAs remain after --scas filter')
        if not args.quiet:
            print(f'[roman_phot] stack dir {stack_dir}: {len(files)} SCA(s)',
                  file=sys.stderr)
        jobs = [ExposureJob(stack_dir=stack_dir)]
    else:
        # -----------------------------------------------------------------------
        # URI-file path (existing behaviour)
        # -----------------------------------------------------------------------
        pairs = load_uri_file(args.uri_file)
        if not pairs:
            sys.exit(f'[roman_phot] ERROR: no valid URIs found in {args.uri_file}')

        # Apply --scas filter if given
        if getattr(args, 'scas', None):
            from roman_mast import parse_int_spec
            wanted_scas = set(parse_int_spec(args.scas))
            pairs = [(u, f) for u, f in pairs
                     if parse_filename(f)['sca_num'] in wanted_scas]
            if not pairs:
                sys.exit('[roman_phot] ERROR: no SCAs remain after --scas filter')

        if not args.quiet:
            print(f'[roman_phot] {len(pairs)} SCA(s) to process', file=sys.stderr)

        # --image-mosaic only: stream + decimate, skip all photometry
        if args.image_mosaic and not args.bkg_mosaic:
            _image_mosaic_only(args, pairs)
            return
        jobs = [ExposureJob(pairs=pairs)]

    failed = run_exposures(args, jobs, missions=missions)
    if failed:
        sys.exit(f'[roman_phot] ERROR: {len(failed)} of {len(jobs)} exposure(s) failed: '
                 f'{", ".join(failed)}')


def _image_mosaic_only(args, pairs):
    job = ExposureJob(pairs=pairs)
    exp_label, exp_title, program = _exposure_names(job)
    program_dir = os.path.join(_resolve_output_root(args), program)
    out_dir = os.path.join(program_dir, 'exposures', exp_label)
    os.makedirs(out_dir, exist_ok=True)
    use_mjy = not args.DN
    thumbs = stream_image_mosaic(pairs, max_workers=args.stream_threads, use_mjy=use_mjy)
    img_unit = 'DN/s' if args.DN else 'MJy/sr'
    make_image_mosaic_png(
        thumbs, os.path.join(out_dir, f'{exp_label}_image_mosaic.png'),
        title=exp_title,
        unit=img_unit,
    )
    stamps = {sca: t[::2, ::2] for sca, t in thumbs.items() if t is not None}
    make_image_mosaic_png(
        stamps, os.path.join(out_dir, f'{exp_label}_stamp_mosaic.png'),
        title=exp_title,
        unit=img_unit,
        dpi=75,
    )
    # Create symlinks in program-level image/ and image/postage-stamp/ folders
    for sub, kind in (('image', 'image_mosaic'), (os.path.join('image', 'postage-stamp'), 'stamp_mosaic')):
        d = os.path.join(program_dir, sub)
        os.makedirs(d, exist_ok=True)
        fname = f'{exp_label}_{kind}.png'
        up = 1 if sub == 'image' else 2
        _relink(os.path.join(d, fname),
                os.path.join(*(['..'] * up), 'exposures', exp_label, fname))


def _register_as_importable():
    # ProcessPoolExecutor pickles tasks by (module, name). When this script is
    # run via exec() — e.g. `python -m cProfile roman_phot.py` — cProfile owns
    # sys.modules['__main__'], so our functions' __module__='__main__' can't be
    # looked up there. Fix: register ourselves under 'roman_phot' and patch
    # __module__ on all callables so pickle resolves them correctly.
    import sys, types
    if 'roman_phot' not in sys.modules:
        mod = types.ModuleType('roman_phot')
        mod.__dict__.update(globals())
        sys.modules['roman_phot'] = mod
        for obj in globals().values():
            if callable(obj) and getattr(obj, '__module__', None) == '__main__':
                obj.__module__ = 'roman_phot'

_register_as_importable()

if __name__ == '__main__':
    main()
