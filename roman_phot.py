#!/usr/bin/env python
"""Run aperture photometry across all SCAs of a Roman WFI exposure.

Reads a plain-text file of S3 URIs (one per line), streams each SCA in
parallel, and writes a combined per-source CSV and a per-SCA summary CSV.

Usage
-----
    # Build a URI file (one S3 path per line, blank lines / # comments OK):
    #   s3://stpubdata/roman/.../r0103900004001001007_0001_wfi01_f106_cal.asdf
    #   s3://stpubdata/roman/.../r0103900004001001007_0001_wfi02_f106_cal.asdf
    #   ...

    python roman_phot.py --uri-file my_exposure.txt

    # All outputs land in {visit_id}_{exposure_num}/ e.g.:
    #   r0103900004001001007_0001/sources.csv
    #   r0103900004001001007_0001/summary.csv
    #   r0103900004001001007_0001/histograms.png
    #   r0103900004001001007_0001/bkg_mosaic.png       (with --bkg-mosaic)
    #   r0103900004001001007_0001/source_mosaic.png    (with --bkg-mosaic)
    #   r0103900004001001007_0001/mosaic_data.npz      (with --bkg-mosaic)
    #   r0103900004001001007_0001/sca{NN}.csv          (with --per-sca)

    # Photometry tuning:
    python roman_phot.py --uri-file my_exposure.txt \\
        --fwhm 1.5 --det-sigma 10 --snr-threshold 5

    # Per-SCA CSVs as well:
    python roman_phot.py --uri-file my_exposure.txt --per-sca

    # Background + source-density mosaics:
    python roman_phot.py --uri-file my_exposure.txt --bkg-mosaic

    # Re-render mosaics from a previous run (no photometry re-run):
    python roman_phot.py --remake-mosaics r0103900004001001007_0001/mosaic_data.npz
"""

import argparse
import configparser
import os
import sys
import warnings
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed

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
matplotlib.use('Agg')

import numpy as np

# ---------------------------------------------------------------------------
# WFI focal-plane constants
# ---------------------------------------------------------------------------

# Roman WFI detector constants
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


def _run_pointext_photometry(data, err, dq, detector, filter_name, start_time,
                              pixel_area, phot_kwargs):
    """Run the two-pass point+extended photometry pipeline on one SCA.

    Returns (point_table, ext_table, diag_dict) where tables are astropy Tables
    (may be empty) and diag contains background/detection diagnostics.
    """
    import warnings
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
        _make_source_catalog,
        ROMAN_PIXEL_SCALE_ARCSEC,
    )
    from roman_pointext_demo import (
        build_masks_and_background,
        two_pass_detection,
        merge_passes,
        compute_morphology,
        classify,
        photometer_points,
        photometer_extended,
    )
    import roman_pointext_demo as _rpd
    from astropy.table import Table
    import numpy as _np

    fwhm_pix        = float(phot_kwargs.get('fwhm_pix', 1.5))
    det_nsigma_pt   = float(phot_kwargs.get('detection_sigma', 10.0))
    snr_threshold   = float(phot_kwargs.get('snr_threshold', 5.0))
    apply_stpsf     = bool(phot_kwargs.get('apply_stpsf', True))
    apply_pam       = bool(phot_kwargs.get('apply_pam', False))
    max_ellipticity = float(phot_kwargs.get('max_ellipticity', 0.30))

    diag = {'detector': detector, 'filter': filter_name}

    # Zeropoint (CRDS; falls back to NaN gracefully). If CRDS raises for any
    # reason — unit-conversion quirks, missing refs, network — proceed with
    # the fallback zp so a broken zeropoint doesn't discard the whole SCA.
    try:
        _, _, zp_ab, zp_info = apply_pam_and_get_zeropoint(
            data, err if err is not None else _np.ones_like(data),
            detector, filter_name, start_time,
            pixel_area=pixel_area, apply_pam=apply_pam,
        )
    except Exception as _zp_exc:
        warnings.warn(f"Zeropoint retrieval failed for {detector}/{filter_name}: {_zp_exc}")
        zp_ab = float('nan')
        zp_info = {'error': str(_zp_exc)}
    if not _np.isfinite(zp_ab):
        zp_ab = 27.5
    diag['zeropoint'] = zp_info
    diag['zp_ab_used'] = float(zp_ab)

    # Synthesize err if absent
    if err is None:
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
    bkgd = build_masks_and_background(img)
    diag['bkg_level'] = bkgd['bkg_level_med']
    diag['bkg_rms_median'] = bkgd['rms_med']

    # Two-pass detection (thread det_nsigma_pt through module constant)
    _orig_det_pt = _rpd.DET_NSIGMA_POINT
    _rpd.DET_NSIGMA_POINT = det_nsigma_pt
    try:
        src_p, segm_p, src_e, segm_e = two_pass_detection(bkgd, err)
    finally:
        _rpd.DET_NSIGMA_POINT = _orig_det_pt
    diag['n_detected_point_pass']    = len(src_p)
    diag['n_detected_extended_pass'] = len(src_e)

    # Merge, morphology, classify; thread aperture/ellipticity params through module constants
    ap_radius_fwhm  = float(phot_kwargs.get('aperture_radius_fwhm', 2.5))
    ann_inner_fwhm  = float(phot_kwargs.get('annulus_inner_fwhm', 10.0))
    ann_outer_fwhm  = float(phot_kwargs.get('annulus_outer_fwhm', 15.0))
    _orig_ellip     = _rpd.MAX_ELLIP_POINT
    _orig_ap        = _rpd.AP_RADIUS_FWHM
    _orig_ann_in    = _rpd.ANN_INNER_FWHM
    _orig_ann_out   = _rpd.ANN_OUTER_FWHM
    _rpd.MAX_ELLIP_POINT = max_ellipticity
    _rpd.AP_RADIUS_FWHM  = ap_radius_fwhm
    _rpd.ANN_INNER_FWHM  = ann_inner_fwhm
    _rpd.ANN_OUTER_FWHM  = ann_outer_fwhm
    try:
        merged = merge_passes(src_p, src_e)
        merged = compute_morphology(merged, bkgd['data_sub'], bkgd['full_bad'], fwhm_pix=fwhm_pix)
        merged = classify(merged)
    finally:
        _rpd.MAX_ELLIP_POINT = _orig_ellip
        _rpd.AP_RADIUS_FWHM  = _orig_ap
        _rpd.ANN_INNER_FWHM  = _orig_ann_in
        _rpd.ANN_OUTER_FWHM  = _orig_ann_out

    pts_tbl = merged[merged['is_point']]
    ext_tbl = merged[~merged['is_point']]
    diag['n_point']    = int(len(pts_tbl))
    diag['n_extended'] = int(len(ext_tbl))

    # Aperture photometry on point sources (with position-dependent EE correction)
    import roman_photometry as _rp_mod
    if not apply_stpsf:
        _orig_ap_corr = _rp_mod.make_aperture_correction
        _rp_mod.make_aperture_correction = lambda *a, **kw: (lambda x, y: _np.ones_like(
            _np.atleast_1d(x), dtype=float))
    try:
        pts_phot = photometer_points(
            pts_tbl, bkgd['data_sub'], err, bkgd,
            segm_p, detector, filter_name, zp_ab,
        )
    finally:
        if not apply_stpsf:
            _rp_mod.make_aperture_correction = _orig_ap_corr

    # SNR cut on point sources
    if len(pts_phot) > 0:
        snr_col = ('snr_apcorr' if 'snr_apcorr' in pts_phot.colnames
                   else 'snr' if 'snr' in pts_phot.colnames
                   else None)
        if snr_col is not None:
            pts_phot = pts_phot[_np.asarray(pts_phot[snr_col]) >= snr_threshold]

    # Kron photometry on extended sources
    ext_phot = photometer_extended(
        ext_tbl, bkgd['data_sub'], err,
        segm_e if segm_e is not None else segm_p,
        bkgd['full_bad'], detector, filter_name, zp_ab,
    )

    diag['n_point_final']    = len(pts_phot)
    diag['n_extended_final'] = len(ext_phot)

    # Store slim background info for build_summary compatibility
    diag['n_sources'] = len(pts_phot) + len(ext_phot)

    return pts_phot, ext_phot, diag


def phot_one_sca(uri, filename, *, phot_kwargs, bkg_kwargs=None, png_path=None,
                 image_mosaic=False, quiet=False, use_mjy=True):
    """Stream one SCA and run point+extended photometry.

    Returns a dict with keys: sca, detector, point_table, ext_table, diag,
    bkg_map_fit, bkg_map_residual, bkg_map_full_fit, bkg_map_full_residual,
    thumb, stamp, conversion_megajanskys.
    bkg_map_* are None when bkg_kwargs is None; thumb is None when image_mosaic is False.
    Returns None on failure (logs a warning).
    """
    import time

    # Redirect stdout and stderr to suppress [phot] messages when quiet
    if quiet:
        import os as _os
        stdout_fd = sys.stdout.fileno()
        stderr_fd = sys.stderr.fileno()
        old_stdout = _os.dup(stdout_fd)
        old_stderr = _os.dup(stderr_fd)
        devnull = _os.open(_os.devnull, _os.O_WRONLY)
        _os.dup2(devnull, stdout_fd)
        _os.dup2(devnull, stderr_fd)
        _os.close(devnull)

    pid = os.getpid()
    t_start = time.perf_counter()
    def log(stage):
        if not quiet:
            print(f'[pid {pid}] {filename[-30:]} {stage} '
                  f'@ {time.perf_counter()-t_start:.1f}s', file=sys.stderr, flush=True)

    from roman_view_sca import stream_sca

    try:
        log('start')
        try:
            data, detector, _wcs_hdr, dq, err, conversion_megajanskys, meta = stream_sca(
                uri, filename, return_meta=True)
        except Exception as exc:
            print(f'[roman_phot] WARNING: failed to stream {filename}: {exc}', file=sys.stderr)
            return None
        log('stream done')

        data_dn = data  # keep DN/s copy for background maps
        if use_mjy and conversion_megajanskys is not None:
            data = data * conversion_megajanskys

        parsed = parse_filename(filename)
        sca_num = parsed['sca_num']
        filter_name = meta.get('filter_name') or parsed['filter'].upper()
        start_time  = meta.get('start_time') or '2027-01-01T00:00:00'
        pixel_area  = meta.get('pixel_area')

        _is_spectroscopic = filter_name.upper() in ('PRISM', 'GRISM')
        _bkg_only = phot_kwargs.get('bkg_only', False)
        if _is_spectroscopic and not quiet:
            print(f'[roman_phot] SCA {sca_num:02d}: {filter_name} is spectroscopic — '
                  f'skipping photometry, running background only', file=sys.stderr)
        if _bkg_only and not quiet:
            print(f'[roman_phot] SCA {sca_num:02d}: --bkg-only — skipping photometry',
                  file=sys.stderr)

        if _is_spectroscopic or _bkg_only:
            from astropy.table import Table
            pts_phot = Table()
            ext_phot = Table()
            diag = {'bkg_level': float('nan'), 'bkg_rms_median': float('nan'),
                    'n_point_final': 0, 'n_extended_final': 0, 'zp_ab_used': float('nan')}
        else:
            try:
                if phot_kwargs.get('use_legacy'):
                    pts_phot, ext_phot, diag = _run_legacy_photometry(data, dq, phot_kwargs)
                else:
                    pts_phot, ext_phot, diag = _run_pointext_photometry(
                        data, err, dq, detector, filter_name, start_time, pixel_area, phot_kwargs,
                    )
            except Exception as exc:
                print(f'[roman_phot] WARNING: photometry failed for SCA {sca_num}: {exc}', file=sys.stderr)
                return None
        log('phot done')

        for tbl in (pts_phot, ext_phot):
            if tbl is not None and len(tbl) > 0:
                tbl['sca'] = sca_num
                tbl['detector'] = detector
        _add_radec(pts_phot, _wcs_hdr)
        _add_radec(ext_phot, _wcs_hdr)

        if not quiet and not _is_spectroscopic and not _bkg_only:
            print(
                f'[roman_phot] SCA {sca_num:02d} ({detector}): '
                f'bkg={diag["bkg_level"]:.3g}  rms={diag["bkg_rms_median"]:.3g}  '
                f'point={diag["n_point_final"]}  extended={diag["n_extended_final"]}',
                file=sys.stderr,
            )

        bkg_map_fit = None
        bkg_map_residual = None
        bkg_map_full_fit = None
        bkg_map_full_residual = None
        if bkg_kwargs is not None:
            superpixel_full = bkg_kwargs.get('superpixel_full')
            bkg_kwargs_filtered = {k: v for k, v in bkg_kwargs.items() if k != 'superpixel_full'}
            _bkg_fit_full = None
            try:
                _res = background_map_one_sca(
                    data_dn, dq, quiet=quiet, return_full=(superpixel_full is not None),
                    **bkg_kwargs_filtered,
                )
                if superpixel_full is not None:
                    bkg_map_fit, bkg_map_residual, _bkg_fit_full, _ = _res
                else:
                    bkg_map_fit, bkg_map_residual = _res
            except Exception as exc:
                if not quiet:
                    print(f'[roman_phot] WARNING: background map failed for SCA {sca_num}: {exc}',
                          file=sys.stderr)
            if superpixel_full is not None:
                try:
                    bkg_map_full_fit, bkg_map_full_residual = background_map_one_sca(
                        data_dn, dq,
                        superpixel=superpixel_full,
                        mask_sigma=bkg_kwargs_filtered.get('mask_sigma', 1.5),
                        dilate_radius=bkg_kwargs_filtered.get('dilate_radius', 20),
                        bkg_poly_degree=bkg_kwargs_filtered.get('bkg_poly_degree', 3),
                        bkg_method=bkg_kwargs_filtered.get('bkg_method', 'mesh'),
                        bkg_fit=_bkg_fit_full,
                        quiet=quiet,
                    )
                except Exception as exc:
                    if not quiet:
                        print(f'[roman_phot] WARNING: full background map failed for SCA {sca_num}: {exc}',
                              file=sys.stderr)
            if _bkg_only and bkg_map_fit is not None:
                finite = bkg_map_fit[np.isfinite(bkg_map_fit)]
                diag['bkg_level'] = float(np.median(finite)) if len(finite) > 0 else float('nan')
                if bkg_map_residual is not None:
                    res_finite = bkg_map_residual[np.isfinite(bkg_map_residual)]
                    diag['bkg_rms_median'] = float(np.median(np.abs(res_finite))) if len(res_finite) > 0 else float('nan')
        log('bkg map done')

        thumb = data[::2, ::2].astype(np.float32) if image_mosaic else None
        stamp = data[::4, ::4].astype(np.float32) if image_mosaic else None

        log('return')
        return {
            'sca': sca_num,
            'detector': detector,
            'point_table': pts_phot,
            'ext_table': ext_phot,
            'diag': diag,
            'bkg_map_fit': bkg_map_fit,
            'bkg_map_residual': bkg_map_residual,
            'bkg_map_full_fit': bkg_map_full_fit,
            'bkg_map_full_residual': bkg_map_full_residual,
            'thumb': thumb,
            'stamp': stamp,
            'conversion_megajanskys': conversion_megajanskys,
            'wcs_hdr': _wcs_hdr,
            'start_time': start_time,
        }
    finally:
        if quiet:
            _os.dup2(old_stdout, stdout_fd)
            _os.dup2(old_stderr, stderr_fd)
            _os.close(old_stdout)
            _os.close(old_stderr)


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
                            return_full=False, bkg_fit=None):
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
    """
    from astropy.stats import sigma_clipped_stats
    from astropy.convolution import Gaussian2DKernel, convolve
    from photutils.segmentation import detect_sources
    from scipy.ndimage import binary_dilation, generate_binary_structure, iterate_structure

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
        conv = convolve(data_sub, kernel, mask=mask, nan_treatment='fill', preserve_nan=False)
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
        # Return unbinned bkg_fit + data_sub so a caller can bin at another
        # superpixel size without re-fitting.
        return binned_fit, binned_residual, bkg_fit, data_sub
    return binned_fit, binned_residual



def _write_exposure_metadata_csv(out_path, *, ra=None, dec=None, exp_start=None,
                                 pitch=None, roll=None, exp_label=None, quiet=False):
    """Write a small per-exposure metadata CSV: RA/DEC, ecliptic, galactic, time, pitch, roll."""
    import csv
    row = {'exp_label': exp_label,
           'exp_start': str(exp_start).split('.')[0] if exp_start is not None else '',
           'ra_deg': ra, 'dec_deg': dec,
           'ecl_lon_deg': None, 'ecl_lat_deg': None,
           'gal_l_deg': None, 'gal_b_deg': None,
           'pitch_deg': pitch, 'roll_deg': roll}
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
                          exp_start=None, pitch=None, roll=None, quiet=False,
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

    # Build title with RA, DEC, exp_start on first line, pitch/roll on second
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

    # Second line: pitch, roll
    if pitch is not None or roll is not None:
        line2_info = []
        if pitch is not None:
            line2_info.append(f'Pitch: {pitch:.3f}°')
        if roll is not None:
            line2_info.append(f'Roll: {roll:.3f}°')
        if line2_info:
            lines.append('  |  '.join(line2_info))

    if lines:
        title_text += '\n' + '\n'.join(lines)

    ax.text(0.5 * (x_hi + x_lo), y_hi - offset_data,
            title_text,
            color='white', fontsize=12, ha='center', va='top',
            transform=ax.transData, family='serif')

    ax.axis('off')
    fig.tight_layout()
    fig.savefig(out_path, dpi=fig_dpi, facecolor=fig.get_facecolor())
    plt.close(fig)
    if not quiet:
        print(f'[roman_phot] image mosaic -> {out_path}', file=sys.stderr)


_GAIA_COLS = [
    'source_id', 'ra', 'dec', 'pmra', 'pmdec', 'ref_epoch',
    'phot_g_mean_mag', 'phot_rp_mean_mag',
]
_GAIA_PAGE_SIZE = 5000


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
    from astropy.table import Table, vstack
    import astropy.units as u
    from astroquery.mast import Catalogs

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
            coords = SkyCoord(ra=center_sky.ra.deg, dec=center_sky.dec.deg, unit='deg')
            pages = []
            offset = 0
            while True:
                page = Catalogs.query_region(
                    coords, radius=radius_deg * u.deg, collection='gaiadr3',
                    select_cols=_GAIA_COLS, limit=_GAIA_PAGE_SIZE, offset=offset,
                    phot_g_mean_mag=f'<{g_limit}',
                )
                if len(page) == 0:
                    break
                pages.append(page)
                if len(page) < _GAIA_PAGE_SIZE:
                    break
                offset += _GAIA_PAGE_SIZE
            gcat = vstack(pages) if pages else Table(names=_GAIA_COLS)
            # Drop rows missing proper-motion data (needed for epoch propagation).
            pm_ok = (np.isfinite(np.asarray(gcat['pmra'],  dtype=float)) &
                     np.isfinite(np.asarray(gcat['pmdec'], dtype=float)))
            gcat = gcat[pm_ok]
            if cache_path:
                gcat.write(cache_path, overwrite=True)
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


def make_sca_overlay_png(thumb, point_table, ext_table, out_path, *,
                         sca_num=None, detector=None, title=None, unit='MJy/sr',
                         decimation=2, quiet=False, gaia_xy=None):
    """Render a single-SCA image with detected sources overlaid and save to PNG.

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
        vmin = np.percentile(finite, 0.5)
        vmax = np.percentile(finite, 99.5)
        vmin = max(vmin, 0.05)
    else:
        vmin, vmax = 0, 1

    norm = simple_norm(thumb, 'asinh', vmin=vmin, vmax=vmax)

    fig, ax = plt.subplots(figsize=(7, 7), facecolor='#1a1a1a')
    ax.set_facecolor('#1a1a1a')
    ax.imshow(thumb, origin='upper', cmap='viridis', norm=norm,
              interpolation='nearest', aspect='equal')
    ax.set_xticks([])
    ax.set_yticks([])

    def _scatter(tbl, color, marker, label, size):
        if tbl is None or len(tbl) == 0:
            return
        xcol = 'x_centroid' if 'x_centroid' in tbl.colnames else 'x'
        ycol = 'y_centroid' if 'y_centroid' in tbl.colnames else 'y'
        if xcol not in tbl.colnames:
            return
        x = np.asarray(tbl[xcol], dtype=float) / decimation
        y = np.asarray(tbl[ycol], dtype=float) / decimation
        ax.scatter(x, y, s=size, marker=marker, facecolors='none',
                   edgecolors=color, linewidths=0.6, label=label, alpha=0.8)

    _scatter(point_table,  '#00ffcc', 'o', f'Point ({len(point_table) if point_table else 0})', 30)
    _scatter(ext_table,    '#ff9900', 's', f'Extended ({len(ext_table) if ext_table else 0})', 50)

    if gaia_xy is not None and len(gaia_xy) > 0:
        ax.scatter(gaia_xy[:, 0] / decimation, gaia_xy[:, 1] / decimation,
                   s=45, marker='o', facecolors='none', edgecolors='#ffdd88',
                   linewidths=0.5, alpha=0.7, label=f'Gaia DR3 ({len(gaia_xy)})')

    if (point_table is not None and len(point_table) > 0) or \
       (ext_table   is not None and len(ext_table)   > 0) or \
       (gaia_xy is not None and len(gaia_xy) > 0):
        leg = ax.legend(fontsize=7, loc='upper right',
                        facecolor='#333333', edgecolor='#555555', labelcolor='white',
                        framealpha=0.8)

    label_parts = []
    if sca_num is not None:
        label_parts.append(f'WFI{sca_num:02d}')
    if detector:
        label_parts.append(detector)
    sca_label = '  '.join(label_parts)
    title_str = f'{title}  —  {sca_label}' if title and sca_label else (title or sca_label)

    fig.suptitle(title_str, color='white', fontsize=9, fontfamily='serif',
                 y=1.01, va='bottom')

    ax.axis('off')
    fig.subplots_adjust(left=0.01, right=0.99, bottom=0.01, top=0.99)
    fig_dpi = 150
    fig.savefig(out_path, dpi=fig_dpi, facecolor=fig.get_facecolor(),
                bbox_inches='tight', pad_inches=0.05)
    plt.close(fig)
    if not quiet:
        print(f'[roman_phot] SCA overlay -> {out_path}', file=sys.stderr)


def make_bkg_mosaic_png(sca_maps, out_path, *, superpixel=512, title=None,
                        pct_lo=2, pct_hi=98, stretch_mode='symmetric',
                        ra=None, dec=None, exp_start=None, pitch=None, roll=None, quiet=False,
                        unit='MJy/sr', dpi=None):
    """Render a WFI focal-plane background mosaic and save to a PNG.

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
        cmap = 'viridis'
        cbar_label = f'Background level ({unit})'
    else:
        # Symmetric around zero (viridis)
        abs_lim = max(abs(np.percentile(all_vals, pct_lo)), abs(np.percentile(all_vals, pct_hi)))
        norm = mcolors.Normalize(vmin=-abs_lim, vmax=abs_lim)
        cmap = 'viridis'
        cbar_label = f'Background residual ({unit})'

    aspect = (x_hi - x_lo) / (y_hi - y_lo)
    fig_w = 12.0
    fig_h = fig_w / aspect
    fig, ax = plt.subplots(figsize=(fig_w, fig_h), facecolor='#1a1a1a')
    ax.set_facecolor('#1a1a1a')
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
            edgecolor='white' if has_data else '#555555',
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
                color='white' if has_data else '#777777',
                alpha=0.8 if has_data else 0.4,
                fontweight='bold')

    sm = cm.ScalarMappable(norm=norm, cmap=cmap)
    cbar = fig.colorbar(sm, ax=ax, fraction=0.02, pad=0.02, location='right')
    cbar.set_label(cbar_label, color='white', fontsize=10, family='serif')
    cbar.ax.yaxis.set_tick_params(color='white')
    plt.setp(cbar.ax.yaxis.get_ticklabels(), color='white', family='serif')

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

    # Second line: pitch, roll
    if pitch is not None or roll is not None:
        line2_info = []
        if pitch is not None:
            line2_info.append(f'Pitch: {pitch:.3f}°')
        if roll is not None:
            line2_info.append(f'Roll: {roll:.3f}°')
        if line2_info:
            lines.append('  |  '.join(line2_info))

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
            color='white', fontsize=12, ha='center', va='top',
            transform=ax.transData, family='serif')

    ax.axis('off')
    fig.tight_layout()
    fig.savefig(out_path, dpi=fig_dpi, facecolor=fig.get_facecolor())
    plt.close(fig)
    if not quiet:
        print(f'[roman_phot] background mosaic -> {out_path}', file=sys.stderr)


def make_source_dot_mosaic_png(sources_csv_path, out_path, *, title=None,
                                ra=None, dec=None, exp_start=None, pitch=None, roll=None, quiet=False):
    """Render all detected sources as dots in the WFI focal-plane layout.

    Parameters
    ----------
    sources_csv_path : str
        Path to the sources CSV produced by roman_phot (must have sca,
        x_centroid, y_centroid columns).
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
    """
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    from astropy.table import Table

    # Set Times font globally for this plot
    plt.rcParams['font.family'] = 'serif'
    plt.rcParams['font.serif'] = ['Times New Roman', 'Times', 'DejaVu Serif']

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

    # Second line: pitch, roll
    if pitch is not None or roll is not None:
        line2_info = []
        if pitch is not None:
            line2_info.append(f'Pitch: {pitch:.3f}°')
        if roll is not None:
            line2_info.append(f'Roll: {roll:.3f}°')
        if line2_info:
            lines.append('  |  '.join(line2_info))

    if lines:
        title_text += '\n' + '\n'.join(lines)

    ax.set_title(title_text, color='white', fontsize=12, pad=10, family='serif')
    ax.axis('off')
    fig.tight_layout()
    fig.savefig(out_path, dpi=300, facecolor=fig.get_facecolor())
    plt.close(fig)
    if not quiet:
        print(f'[roman_phot] source dot mosaic -> {out_path}', file=sys.stderr)


# ---------------------------------------------------------------------------
# Parallel fan-out
# ---------------------------------------------------------------------------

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
            print(f'[roman_phot] {len(failures)} SCA failure(s) -> {path}', file=sys.stderr)
    except Exception as exc:
        print(f'[roman_phot] WARNING: could not write {path}: {exc}', file=sys.stderr)


def phot_exposure(uri_filename_pairs, *, phot_kwargs=None, bkg_kwargs=None,
                  out_dir=None, max_workers=8, image_mosaic=False, quiet=False, exp_label=None,
                  use_mjy=True):
    """Run photometry on a list of (uri, filename) pairs in parallel.

    Returns a list of result dicts (sorted by SCA number), with None entries
    removed. Per-SCA failures are collected and written to errors.json in
    out_dir so missing SCAs are always accounted for.
    """
    if phot_kwargs is None:
        phot_kwargs = {}

    import multiprocessing
    import importlib.metadata as _im
    _orig_pd = _im.packages_distributions
    _im.packages_distributions = lambda: {'photutils': ['photutils']}

    import photutils  # noqa: E402
    _im.packages_distributions = _orig_pd  # restore for anyone else


    n_tasks = len(uri_filename_pairs)
    n_workers = min(max_workers, n_tasks, os.cpu_count() or max_workers)
    # 'spawn' avoids fork-safety crashes from numpy/Accelerate BLAS threads
    ctx = multiprocessing.get_context('spawn')

    results = {}
    failures = []

    # Progress bar setup
    pbar = None
    if quiet:
        try:
            from tqdm import tqdm
            pbar = tqdm(total=n_tasks, desc='Processing SCAs', unit='SCA', file=sys.stderr)
        except ImportError:
            pass

    with ProcessPoolExecutor(max_workers=n_workers, mp_context=ctx) as pool:
        futures = {}
        for uri, fn in uri_filename_pairs:
            meta = parse_filename(fn)
            sca_num = meta['sca_num']
            if exp_label:
                png_path = os.path.join(out_dir, f'{exp_label}_sca{sca_num:02d}.png') if out_dir else None
            else:
                png_path = os.path.join(out_dir, f'sca{sca_num:02d}.png') if out_dir else None
            futures[pool.submit(phot_one_sca, uri, fn,
                                phot_kwargs=phot_kwargs, bkg_kwargs=bkg_kwargs,
                                png_path=png_path, image_mosaic=image_mosaic,
                                quiet=quiet, use_mjy=use_mjy)] = (fn, sca_num)
        for fut in as_completed(futures):
            fn, sca_num = futures[fut]
            try:
                res = fut.result()
            except Exception as exc:
                import traceback as _tb
                failures.append({
                    'sca': sca_num, 'filename': fn, 'stage': 'worker',
                    'error': f'{type(exc).__name__}: {exc}',
                    'traceback': _tb.format_exc(),
                })
                print(f'[roman_phot] WARNING: SCA {sca_num:02d} worker raised: {exc}',
                      file=sys.stderr)
                res = None
            if res is not None:
                results[res['sca']] = res
            else:
                # Worker returned None (logged its own warning). Record it.
                if not any(f['sca'] == sca_num for f in failures):
                    failures.append({
                        'sca': sca_num, 'filename': fn, 'stage': 'phot_one_sca',
                        'error': 'worker returned None (see stderr for details)',
                    })
            if pbar:
                pbar.update(1)

    if pbar:
        pbar.close()

    _write_failures_json(failures, out_dir, exp_label=exp_label, quiet=quiet)

    return [results[k] for k in sorted(results)]


def phot_one_sca_from_arrays(data, dq, detector, sca_num, *,
                              phot_kwargs, bkg_kwargs=None,
                              png_path=None, image_mosaic=False, quiet=False,
                              conversion_megajanskys=None, use_mjy=True,
                              filter_name='UNKNOWN', start_time='2027-01-01T00:00:00',
                              pixel_area=None, wcs_hdr=None):
    """Subprocess worker: run photometry on pre-loaded arrays (MAST path).

    Like `phot_one_sca` but receives numpy arrays directly instead of
    streaming from an S3 URI.  Called by `phot_exposure_mast`'s
    ProcessPoolExecutor — the caller extracts arrays from each DataModel
    before the fork so they pickle cleanly.

    Returns the same dict structure as `phot_one_sca`, or None on failure.
    """
    import time

    # Redirect stdout and stderr to suppress [phot] messages when quiet
    if quiet:
        import os as _os
        stdout_fd = sys.stdout.fileno()
        stderr_fd = sys.stderr.fileno()
        old_stdout = _os.dup(stdout_fd)
        old_stderr = _os.dup(stderr_fd)
        devnull = _os.open(_os.devnull, _os.O_WRONLY)
        _os.dup2(devnull, stdout_fd)
        _os.dup2(devnull, stderr_fd)
        _os.close(devnull)

    pid = os.getpid()
    t_start = time.perf_counter()
    def log(stage):
        if not quiet:
            print(f'[pid {pid}] SCA{sca_num:02d} {stage} '
                  f'@ {time.perf_counter()-t_start:.1f}s', file=sys.stderr, flush=True)

    try:
        log('start')

        data_dn = data  # keep DN/s copy for background maps
        if use_mjy and conversion_megajanskys is not None:
            data = data * conversion_megajanskys

        _is_spectroscopic = filter_name.upper() in ('PRISM', 'GRISM')
        _bkg_only = phot_kwargs.get('bkg_only', False)
        if _is_spectroscopic and not quiet:
            print(f'[roman_phot] SCA {sca_num:02d}: {filter_name} is spectroscopic — '
                  f'skipping photometry, running background only', file=sys.stderr)
        if _bkg_only and not quiet:
            print(f'[roman_phot] SCA {sca_num:02d}: --bkg-only — skipping photometry',
                  file=sys.stderr)

        if _is_spectroscopic or _bkg_only:
            from astropy.table import Table
            pts_phot = Table()
            ext_phot = Table()
            diag = {'bkg_level': float('nan'), 'bkg_rms_median': float('nan'),
                    'n_point_final': 0, 'n_extended_final': 0, 'zp_ab_used': float('nan')}
        else:
            try:
                if phot_kwargs.get('use_legacy'):
                    pts_phot, ext_phot, diag = _run_legacy_photometry(data, dq, phot_kwargs)
                else:
                    # err is not passed in from MAST path — synthesize if needed
                    pts_phot, ext_phot, diag = _run_pointext_photometry(
                        data, None, dq, detector, filter_name, start_time, pixel_area, phot_kwargs,
                    )
            except Exception as exc:
                print(f'[roman_phot] WARNING: photometry failed for SCA {sca_num}: {exc}',
                      file=sys.stderr)
                return None
        log('phot done')

        for tbl in (pts_phot, ext_phot):
            if tbl is not None and len(tbl) > 0:
                tbl['sca'] = sca_num
                tbl['detector'] = detector
        _add_radec(pts_phot, wcs_hdr)
        _add_radec(ext_phot, wcs_hdr)

        if not quiet and not _is_spectroscopic:
            print(
                f'[roman_phot] SCA {sca_num:02d} ({detector}): '
                f'bkg={diag["bkg_level"]:.3g}  rms={diag["bkg_rms_median"]:.3g}  '
                f'point={diag["n_point_final"]}  extended={diag["n_extended_final"]}',
                file=sys.stderr,
            )

        bkg_map_fit = None
        bkg_map_residual = None
        bkg_map_full_fit = None
        bkg_map_full_residual = None
        if bkg_kwargs is not None:
            superpixel_full = bkg_kwargs.get('superpixel_full')
            bkg_kwargs_filtered = {k: v for k, v in bkg_kwargs.items() if k != 'superpixel_full'}
            _bkg_fit_full = None
            try:
                _res = background_map_one_sca(
                    data_dn, dq, quiet=quiet, return_full=(superpixel_full is not None),
                    **bkg_kwargs_filtered,
                )
                if superpixel_full is not None:
                    bkg_map_fit, bkg_map_residual, _bkg_fit_full, _ = _res
                else:
                    bkg_map_fit, bkg_map_residual = _res
            except Exception as exc:
                if not quiet:
                    print(f'[roman_phot] WARNING: background map failed for SCA {sca_num}: {exc}',
                          file=sys.stderr)
            if superpixel_full is not None:
                try:
                    bkg_map_full_fit, bkg_map_full_residual = background_map_one_sca(
                        data_dn, dq,
                        superpixel=superpixel_full,
                        mask_sigma=bkg_kwargs_filtered.get('mask_sigma', 1.5),
                        dilate_radius=bkg_kwargs_filtered.get('dilate_radius', 20),
                        bkg_poly_degree=bkg_kwargs_filtered.get('bkg_poly_degree', 3),
                        bkg_method=bkg_kwargs_filtered.get('bkg_method', 'mesh'),
                        bkg_fit=_bkg_fit_full,
                        quiet=quiet,
                    )
                except Exception as exc:
                    print(f'[roman_phot] WARNING: full background map failed for SCA {sca_num}: {exc}',
                          file=sys.stderr)
            if _bkg_only and bkg_map_fit is not None:
                finite = bkg_map_fit[np.isfinite(bkg_map_fit)]
                diag['bkg_level'] = float(np.median(finite)) if len(finite) > 0 else float('nan')
                if bkg_map_residual is not None:
                    res_finite = bkg_map_residual[np.isfinite(bkg_map_residual)]
                    diag['bkg_rms_median'] = float(np.median(np.abs(res_finite))) if len(res_finite) > 0 else float('nan')
        log('bkg map done')

        thumb = data[::2, ::2].astype(np.float32) if image_mosaic else None
        stamp = data[::4, ::4].astype(np.float32) if image_mosaic else None
        log('return')
        return {
            'sca': sca_num,
            'detector': detector,
            'point_table': pts_phot,
            'ext_table': ext_phot,
            'diag': diag,
            'bkg_map_fit': bkg_map_fit,
            'bkg_map_residual': bkg_map_residual,
            'bkg_map_full_fit': bkg_map_full_fit,
            'bkg_map_full_residual': bkg_map_full_residual,
            'thumb': thumb,
            'stamp': stamp,
            'conversion_megajanskys': conversion_megajanskys,
            'wcs_hdr': wcs_hdr,
            'start_time': start_time,
        }
    finally:
        if quiet:
            _os.dup2(old_stdout, stdout_fd)
            _os.dup2(old_stderr, stderr_fd)
            _os.close(old_stdout)
            _os.close(old_stderr)


def phot_exposure_mast(dm_dict, *, phot_kwargs=None, bkg_kwargs=None,
                       out_dir=None, max_workers=8, image_mosaic=False, quiet=False, exp_label=None,
                       use_mjy=True):
    """Run photometry on a ``{sca: DataModel}`` dict from MAST streaming.

    Equivalent of `phot_exposure` for the MAST path.  Extracts numpy arrays
    from each DataModel on the main process (where they are already resident
    in memory — `stream_materialized` pre-loaded them), then fans photometry
    out over a ProcessPoolExecutor using `phot_one_sca_from_arrays`.

    Parameters
    ----------
    dm_dict : dict[int, DataModel]
        As returned by `roman_fits.stream_materialized`.
    phot_kwargs, bkg_kwargs, out_dir, max_workers, image_mosaic, quiet, exp_label
        Same semantics as in `phot_exposure`.

    Returns
    -------
    list of dict
        Same structure as `phot_exposure` — sorted by SCA number, None
        entries removed.
    """
    import multiprocessing
    import importlib.metadata as _im

    if phot_kwargs is None:
        phot_kwargs = {}

    # Same photutils import-hook dance as phot_exposure.
    _orig_pd = _im.packages_distributions
    _im.packages_distributions = lambda: {'photutils': ['photutils']}
    import photutils  # noqa: F401
    _im.packages_distributions = _orig_pd

    # Extract arrays from DataModels here, before the fork. Plain numpy
    # arrays pickle cleanly; roman_datamodels DataModels may not.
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
            data = np.asarray(dm.data[...]).astype(np.float32)
        except Exception as exc:
            pre_fail.append({'sca': sca_num, 'stage': 'stream_read',
                              'error': f'{type(exc).__name__}: {exc}'})
            print(f'[roman_phot] WARNING: cannot read data for SCA {sca_num}: {exc}',
                  file=sys.stderr)
            continue
        dq = None
        try:
            dq = np.asarray(dm.dq[...])
        except (AttributeError, KeyError):
            pass
        try:
            detector = str(dm.meta.instrument.detector)
        except AttributeError:
            detector = f'WFI{sca_num:02d}'
        photcal = None
        try:
            photcal = float(dm.meta.photometry.conversion_megajanskys)
        except (AttributeError, KeyError, TypeError):
            pass
        filter_name = 'UNKNOWN'
        try:
            filter_name = str(dm.meta.instrument.optical_element).upper()
        except (AttributeError, KeyError):
            pass
        start_time = '2027-01-01T00:00:00'
        try:
            t = dm.meta.exposure.start_time
            start_time = t.isot if hasattr(t, 'isot') else str(t)
        except (AttributeError, KeyError):
            pass
        pixel_area = None
        try:
            pixel_area = float(dm.meta.photometry.pixel_area)
        except (AttributeError, KeyError, TypeError):
            pass
        # SIP WCS was pre-computed by _stream_one_sca while the ASDF file was
        # still open; recomputing here would race against the 60 s URL expiry.
        try:
            from roman_fits import get_sip_wcs
            wcs_hdr = get_sip_wcs(dm)
        except Exception:
            wcs_hdr = None
        if exp_label:
            png_path = os.path.join(out_dir, f'{exp_label}_sca{sca_num:02d}.png') if out_dir else None
        else:
            png_path = os.path.join(out_dir, f'sca{sca_num:02d}.png') if out_dir else None
        tasks.append((data, dq, detector, sca_num, png_path, photcal,
                      filter_name, start_time, pixel_area, wcs_hdr))

    if not tasks:
        _write_failures_json(pre_fail, out_dir, exp_label=exp_label, quiet=quiet)
        return []

    n_workers = min(max_workers, len(tasks), os.cpu_count() or max_workers)
    # 'spawn' avoids fork-safety crashes from numpy/Accelerate BLAS threads
    ctx = multiprocessing.get_context('spawn')

    # Progress bar setup
    pbar = None
    if quiet:
        try:
            from tqdm import tqdm
            pbar = tqdm(total=len(tasks), desc='Processing SCAs', unit='SCA', file=sys.stderr)
        except ImportError:
            pass

    results = {}
    failures = list(pre_fail)
    with ProcessPoolExecutor(max_workers=n_workers, mp_context=ctx) as pool:
        futures = {}
        for data, dq, detector, sca_num, png_path, photcal, filter_name, start_time, pixel_area, wcs_hdr in tasks:
            futures[pool.submit(
                phot_one_sca_from_arrays,
                data, dq, detector, sca_num,
                phot_kwargs=phot_kwargs,
                bkg_kwargs=bkg_kwargs,
                png_path=png_path,
                image_mosaic=image_mosaic,
                quiet=quiet,
                conversion_megajanskys=photcal,
                use_mjy=use_mjy,
                filter_name=filter_name,
                start_time=start_time,
                pixel_area=pixel_area,
                wcs_hdr=wcs_hdr,
            )] = sca_num
        for fut in as_completed(futures):
            sca_num = futures[fut]
            try:
                res = fut.result()
            except Exception as exc:
                import traceback as _tb
                failures.append({
                    'sca': sca_num, 'stage': 'worker',
                    'error': f'{type(exc).__name__}: {exc}',
                    'traceback': _tb.format_exc(),
                })
                print(f'[roman_phot] WARNING: SCA {sca_num:02d} worker raised: {exc}',
                      file=sys.stderr)
                res = None
            if res is not None:
                results[res['sca']] = res
            else:
                if not any(f['sca'] == sca_num for f in failures):
                    failures.append({
                        'sca': sca_num, 'stage': 'phot_one_sca_from_arrays',
                        'error': 'worker returned None (see stderr for details)',
                    })
            if pbar:
                pbar.update(1)

    if pbar:
        pbar.close()

    _write_failures_json(failures, out_dir, exp_label=exp_label, quiet=quiet)

    return [results[k] for k in sorted(results)]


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

def build_summary(results):
    """Build an astropy Table with one row per SCA."""
    from astropy.table import Table

    rows = []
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
                'bkg_level':   bkg_level,
                'bkg_rms':     bkg_rms,
                'n_sources':   n_sources,
                'n_point':     n_point,
                'n_extended':  n_ext,
                'snr_min':     snr_min,
                'snr_median':  snr_median,
                'snr_max':     snr_max,
                'zp_ab':       float(diag.get('zp_ab_used', float('nan'))),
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
                'bkg_level':         stats.get('bkg_level', float('nan')),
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
                     out_path, quiet=False):
    """Save background maps to a compressed .npz file."""
    arrays = {}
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

def reject_outliers(data, method='iqr', iqr_mult=1.5):
    """Reject outliers using IQR or sigma clipping."""
    if method == 'iqr':
        q1 = np.percentile(data, 25)
        q3 = np.percentile(data, 75)
        iqr = q3 - q1
        lower = q1 - iqr_mult * iqr
        upper = q3 + iqr_mult * iqr
        mask = (data >= lower) & (data <= upper)
    else:
        raise ValueError(f'Unknown outlier method: {method}')

    n_rejected = len(data) - np.sum(mask)
    return data[mask], n_rejected


def make_histograms_from_csv(csv_path, output_path, columns=None, bins=30, outlier_method='iqr'):
    """Generate histograms from a photometry CSV file.

    Parameters
    ----------
    csv_path : str
        Path to input CSV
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
    fig, axes = plt.subplots(n_rows, 2, figsize=(12, 4 * n_rows))
    if n_cols == 1:
        axes = np.array([[axes, axes]])
    elif n_rows == 1:
        axes = axes.reshape(1, -1)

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

        # Reject outliers
        plot_data = valid_data
        n_rejected = 0
        if outlier_method == 'iqr':
            plot_data, n_rejected = reject_outliers(valid_data, method='iqr')

        if len(plot_data) == 0:
            ax.text(0.5, 0.5, f'No data left after outlier rejection',
                   ha='center', va='center', transform=ax.transAxes)
            ax.set_title(colname)
            continue

        ax.hist(plot_data, bins=bins, edgecolor='black', alpha=0.7)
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

def _run_phot_results(args, results, *, exp_label, exp_title, out_dir, p,
                      ra=None, dec=None, exp_start=None, pitch=None, roll=None,
                      program_dir=None, unit='MJy/sr'):
    """Write CSV/PNG outputs from a completed photometry results list.

    Shared by both the MAST and URI-file code paths so the output logic
    lives in one place. `results` is the list returned by `phot_exposure` or
    `phot_exposure_mast`; everything else mirrors the local variables that
    both callers already have.
    """
    from astropy.table import vstack

    if not results:
        sys.exit('[roman_phot] ERROR: no SCAs completed successfully')

    # Determine result structure (new point/ext or legacy single-table)
    _new_style = 'point_table' in results[0]

    if args.per_sca:
        for r in results:
            sca_id = r['sca']
            if _new_style:
                for kind, key in (('point', 'point_table'), ('ext', 'ext_table')):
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

    # Per-SCA source overlay PNGs (always written when image_mosaic is enabled)
    if args.image_mosaic:
        _gaia_cache_dir = getattr(args, 'gaia_cache_dir', None) or out_dir
        for r in results:
            sca_id = r['sca']
            thumb = r.get('thumb')
            if thumb is None:
                continue
            pt  = r.get('point_table') if _new_style else r.get('table')
            ext = r.get('ext_table')   if _new_style else None
            gaia_xy = None
            if getattr(args, 'gaia', False):
                _ny, _nx = thumb.shape[0] * 2, thumb.shape[1] * 2
                _cache = os.path.join(
                    _gaia_cache_dir,
                    f'{exp_label}_sca{sca_id:02d}_gaia_dr3.ecsv',
                )
                gaia_xy = fetch_gaia_for_sca(
                    r.get('wcs_hdr'), (_ny, _nx),
                    g_limit=getattr(args, 'gaia_g_limit', 21.0),
                    cache_path=_cache,
                    start_time=r.get('start_time'),
                    quiet=args.quiet,
                )
            overlay_path = p(f'{exp_label}_sca{sca_id:02d}_overlay.png')
            make_sca_overlay_png(
                thumb, pt, ext, overlay_path,
                sca_num=sca_id, detector=r.get('detector'),
                title=exp_title, unit=unit,
                decimation=2, quiet=args.quiet,
                gaia_xy=gaia_xy,
            )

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

    summary = build_summary(results)
    if len(summary) > 0:
        summary.write(p(f'{exp_label}_summary.csv'), format='ascii.csv', overwrite=True)
        if not args.quiet:
            print(f'[roman_phot] summary ({len(summary)} SCAs) -> {p(f"{exp_label}_summary.csv")}',
                  file=sys.stderr)

    _write_exposure_metadata_csv(
        p(f'{exp_label}_metadata.csv'),
        ra=ra, dec=dec, exp_start=exp_start, pitch=pitch, roll=roll,
        exp_label=exp_label, quiet=args.quiet,
    )

    # Metadata to pass to mosaic functions (unit excluded — not all functions accept it)
    meta_kwargs = dict(ra=ra, dec=dec, exp_start=exp_start, pitch=pitch, roll=roll, quiet=args.quiet)

    mosaic_tasks = []
    sca_maps = {}
    if args.bkg_mosaic:
        sca_maps_fit      = {r['sca']: r['bkg_map_fit']          for r in results}
        sca_maps_residual = {r['sca']: r['bkg_map_residual']      for r in results}
        sca_maps_full_fit      = {r['sca']: r['bkg_map_full_fit']      for r in results}
        sca_maps_full_residual = {r['sca']: r['bkg_map_full_residual']  for r in results}
        save_mosaic_data(sca_maps_fit, sca_maps_residual,
                         sca_maps_full_fit, sca_maps_full_residual,
                         p(f'{exp_label}_mosaic_data.npz'), quiet=args.quiet)
        # Background mosaics always in DN/s (maps computed before MJy conversion)
        mosaic_tasks.append((make_bkg_mosaic_png, (sca_maps_fit, p(f'{exp_label}_bkg_mosaic_fit.png')),
                             dict(superpixel=args.bkg_superpixel,
                                  stretch_mode='percentile',
                                  title=f'{exp_title} — fitted background',
                                  unit='DN/s',
                                  **meta_kwargs)))
        mosaic_tasks.append((make_bkg_mosaic_png, (sca_maps_residual, p(f'{exp_label}_bkg_mosaic_residual.png')),
                             dict(superpixel=args.bkg_superpixel,
                                  title=f'{exp_title} — background residual',
                                  unit='DN/s',
                                  **meta_kwargs)))

        # Full focal-plane mosaics at fine resolution
        mosaic_tasks.append((make_bkg_mosaic_png, (sca_maps_full_fit, p(f'{exp_label}_bkg_mosaic_full_fit.png')),
                             dict(superpixel=args.bkg_superpixel_full,
                                  stretch_mode='percentile',
                                  title=f'{exp_title} — fitted background (fine)',
                                  unit='DN/s',
                                  **meta_kwargs)))
        mosaic_tasks.append((make_bkg_mosaic_png, (sca_maps_full_residual, p(f'{exp_label}_bkg_mosaic_full_residual.png')),
                             dict(superpixel=args.bkg_superpixel_full,
                                  title=f'{exp_title} — background residual (fine)',
                                  unit='DN/s',
                                  **meta_kwargs)))

        # Postage-stamp versions of the coarse bkg mosaics (dpi=75, quick-view)
        mosaic_tasks.append((make_bkg_mosaic_png, (sca_maps_fit, p(f'{exp_label}_bkg_stamp_fit.png')),
                             dict(superpixel=args.bkg_superpixel,
                                  stretch_mode='percentile',
                                  title=f'{exp_title} — fitted background',
                                  unit='DN/s',
                                  dpi=75,
                                  **meta_kwargs)))
        mosaic_tasks.append((make_bkg_mosaic_png, (sca_maps_residual, p(f'{exp_label}_bkg_stamp_residual.png')),
                             dict(superpixel=args.bkg_superpixel,
                                  title=f'{exp_title} — background residual',
                                  unit='DN/s',
                                  dpi=75,
                                  **meta_kwargs)))

        if tables:
            # Prefer point_sources.csv (has x/y cols) for the dot mosaic; fall back to combined
            _dot_src = (p(f'{exp_label}_point_sources.csv')
                        if _new_style and os.path.exists(p(f'{exp_label}_point_sources.csv'))
                        else p(f'{exp_label}_sources.csv'))
            mosaic_tasks.append((make_source_dot_mosaic_png,
                                 (_dot_src, p(f'{exp_label}_source_mosaic.png')),
                                 dict(title=exp_title,
                                      **meta_kwargs)))

    if args.image_mosaic:
        sca_thumbs = {r['sca']: r['thumb'] for r in results}
        mosaic_tasks.append((make_image_mosaic_png, (sca_thumbs, p(f'{exp_label}_image_mosaic.png')),
                             dict(title=exp_title,
                                  unit=unit,
                                  **meta_kwargs)))
        sca_stamps = {r['sca']: r.get('stamp') for r in results}
        mosaic_tasks.append((make_image_mosaic_png, (sca_stamps, p(f'{exp_label}_stamp_mosaic.png')),
                             dict(title=exp_title,
                                  unit=unit,
                                  dpi=75,
                                  **meta_kwargs)))

    if mosaic_tasks:
        import multiprocessing
        with ProcessPoolExecutor(max_workers=len(mosaic_tasks),
                                 mp_context=multiprocessing.get_context('spawn')) as pool:
            futs = [pool.submit(fn, *a, **kw) for fn, a, kw in mosaic_tasks]
            for fut in as_completed(futs):
                fut.result()

    if not args.no_hist and tables:
        # Point catalog uses flux_corrected/snr columns; fall back gracefully
        make_histograms_from_csv(
            p(f'{exp_label}_point_sources.csv') if _new_style and os.path.exists(
                p(f'{exp_label}_point_sources.csv')) else p(f'{exp_label}_sources.csv'),
            p(f'{exp_label}_histograms.png'),
            columns=['flux_corrected', 'snr'] if _new_style else ['aperture_sum_0', 'snr'],
        )

    # Create symlinks in program-level background/ and image/ folders
    if program_dir and (args.bkg_mosaic or args.image_mosaic):
        if args.bkg_mosaic:
            bkg_dir = os.path.join(program_dir, 'background')
            os.makedirs(bkg_dir, exist_ok=True)

            # coarse mosaics go in a subfolder
            bkg_coarse_dir = os.path.join(bkg_dir, 'coarse')
            os.makedirs(bkg_coarse_dir, exist_ok=True)
            for suffix in ('fit', 'residual'):
                fname = f'{exp_label}_bkg_mosaic_{suffix}.png'
                lnk = os.path.join(bkg_coarse_dir, fname)
                tgt = os.path.join('..', '..', exp_label, fname)
                if os.path.lexists(lnk):
                    os.remove(lnk)
                os.symlink(tgt, lnk)

            # postage-stamp bkg mosaics
            bkg_stamp_dir = os.path.join(bkg_dir, 'postage-stamp')
            os.makedirs(bkg_stamp_dir, exist_ok=True)
            for suffix in ('fit', 'residual'):
                fname = f'{exp_label}_bkg_stamp_{suffix}.png'
                lnk = os.path.join(bkg_stamp_dir, fname)
                tgt = os.path.join('..', '..', exp_label, fname)
                if os.path.lexists(lnk):
                    os.remove(lnk)
                os.symlink(tgt, lnk)

            # fine mosaics go in the root of background/
            for suffix in ('full_fit', 'full_residual'):
                fname = f'{exp_label}_bkg_mosaic_{suffix}.png'
                lnk = os.path.join(bkg_dir, fname)
                tgt = os.path.join('..', exp_label, fname)
                if os.path.lexists(lnk):
                    os.remove(lnk)
                os.symlink(tgt, lnk)

        if args.image_mosaic:
            img_dir = os.path.join(program_dir, 'image')
            os.makedirs(img_dir, exist_ok=True)
            img_link = os.path.join(img_dir, f'{exp_label}_image_mosaic.png')
            img_target = os.path.join('..', exp_label, f'{exp_label}_image_mosaic.png')
            if os.path.lexists(img_link):
                os.remove(img_link)
            os.symlink(img_target, img_link)

            stamp_dir = os.path.join(program_dir, 'postage-stamp')
            os.makedirs(stamp_dir, exist_ok=True)
            stamp_link = os.path.join(stamp_dir, f'{exp_label}_stamp_mosaic.png')
            stamp_target = os.path.join('..', exp_label, f'{exp_label}_stamp_mosaic.png')
            if os.path.lexists(stamp_link):
                os.remove(stamp_link)
            os.symlink(stamp_target, stamp_link)


def main():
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
             'be given unless --remake-mosaics is used.',
    )
    ap.add_argument(
        '--per-sca', action='store_true',
        help='Also write sca{NN}.csv for each SCA inside the output directory',
    )
    ap.add_argument(
        '--workers', type=int, default=4, metavar='N',
        help='Maximum parallel worker processes (default: 4). The iterative '
             'Background2D pipeline uses ~600 MB per worker on a full 4k SCA; '
             'reduce further if workers are OOM-killed.',
    )

    ap.add_argument(
        '--config', metavar='PATH',
        help='Path to configuration file (default: search ~/config.ini, '
             'then ./config.ini)',
    )


    # Photometry tuning
    ap.add_argument('--fwhm',          type=float, default=1.5,  metavar='N',
                    help='Point-source PSF FWHM in pixels (default: 1.5)')
    ap.add_argument('--det-sigma',     type=float, default=10.0, metavar='N',
                    help='Point-source detection threshold in σ (default: 10.0)')
    ap.add_argument('--aper',          type=float, default=2.5,  metavar='N',
                    help='Aperture radius as multiple of FWHM (default: 2.5)')
    ap.add_argument('--annulus-inner', type=float, default=10.0, metavar='N',
                    help='Inner annulus radius as multiple of FWHM (default: 10.0)')
    ap.add_argument('--annulus-outer', type=float, default=15.0, metavar='N',
                    help='Outer annulus radius as multiple of FWHM (default: 15.0)')
    ap.add_argument('--snr-threshold', type=float, default=5.0,  metavar='N',
                    help='Minimum SNR to keep a point source (default: 5.0)')
    ap.add_argument('--no-stpsf', action='store_true',
                    help='Disable STPSF aperture correction (apply flat correction = 1.0)')
    ap.add_argument('--no-pam', action='store_true',
                    help='Disable CRDS PAM correction (zeropoint is still computed)')
    ap.add_argument('--max-ellipticity', type=float, default=0.30, metavar='N',
                    help='Maximum ellipticity for point-source classification (default: 0.30)')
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

    # Histogram generation
    ap.add_argument('--no-hist', action='store_true',
                    help='Skip histogram generation at the end')

    ap.add_argument(
        '--DN', action='store_true',
        help='Keep data in DN/s units instead of the default MJy/sr conversion. '
             'When set, conversion_megajanskys from the ASDF metadata is not applied.',
    )

    args = ap.parse_args()

    # If --quiet is set (from roman_mast add_list_data_args), apply it to photometry
    if not hasattr(args, 'quiet'):
        args.quiet = False

    # Suppress warnings and logging when quiet
    if args.quiet:
        import warnings
        warnings.filterwarnings('ignore')
        import logging
        # Suppress astroquery INFO messages
        logging.getLogger('astroquery').setLevel(logging.CRITICAL)
        logging.getLogger('roman_mast').setLevel(logging.CRITICAL)
        # Also suppress astropy log INFO messages that go to stderr
        from astropy import log as astropy_log
        astropy_log.setLevel('ERROR')

    from astropy.table import vstack, Table

    # --remake-mosaics: skip photometry, load saved arrays and re-render PNGs
    if args.remake_mosaics:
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
        return

    # ---------------------------------------------------------------------------
    # Determine input mode: MAST query or local URI file
    # ---------------------------------------------------------------------------
    _mast_args = ('program', 'execution_plan', 'pass_', 'segment', 'observation',
                  'visit', 'detector', 'visit_id', 'exposure', 'optical_element',
                  'exposure_type', 'product_type')
    _has_mast_filter = any(getattr(args, a, None) not in (None, '') for a in _mast_args)

    use_mast = _has_mast_filter and not args.uri_file

    if not use_mast and not args.uri_file:
        sys.exit(
            '[roman_phot] ERROR: supply either --uri-file OR MAST query flags '
            '(--program / --visit-id / --pass / etc.) unless --remake-mosaics is used'
        )

    if use_mast:
        # -----------------------------------------------------------------------
        # MAST path: query → stream → photometry
        # -----------------------------------------------------------------------
        from roman_mast import (
            list_data_from_args, print_summary, parse_int_spec, print_kinds,
        )
        from roman_fits import stream_materialized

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

        # Parse --exposures spec — values are **filename exposure numbers**
        # (the 4-digit '_NNNN_' field), NOT positions in res.exposures.
        # Also filter by --visit-id when specified, since the server-side
        # --exposure filter matches observation_id='*NNNN' across all visits.
        from roman_mast import parse_int_spec as _parse_int
        exp_spec = getattr(args, 'exposures', None)
        wanted_visit_id = getattr(args, 'visit_id', None) or None
        if not exp_spec or str(exp_spec).strip().lower() in ('all', '*', ''):
            if wanted_visit_id:
                exp_indices = [i for i, e in enumerate(res.exposures, start=1)
                               if e.visit_id == str(wanted_visit_id)]
            else:
                exp_indices = list(range(1, res.n_exposures + 1))
        else:
            wanted = set(_parse_int(exp_spec))
            exp_indices = []
            matched = set()
            for i, e in enumerate(res.exposures, start=1):
                if int(e.exposure) in wanted:
                    if wanted_visit_id and e.visit_id != str(wanted_visit_id):
                        continue
                    exp_indices.append(i)
                    matched.add(int(e.exposure))
            missing = wanted - matched
            if missing:
                avail = sorted({int(e.exposure) for e in res.exposures})
                sys.exit(f'[roman_phot] ERROR: no exposures with filename '
                         f'number(s) {sorted(missing)}; available: {avail}')

        scas = None
        if getattr(args, 'scas', None):
            scas = parse_int_spec(args.scas)

        for exp_idx in exp_indices:
            exp = res.select(exp_idx)
            element = (exp.optical_element or 'unknown').lower()
            exp_label = f'{exp.visit_id}_{exp.exposure:04d}_{element}'
            exp_time_s = float(exp.exposure_time) if exp.exposure_time is not None else None
            exp_time_str = f'  {exp_time_s:.1f}s' if exp_time_s is not None else ''
            exp_title  = (f'WFI {exp.visit_id}  '
                          f'Exp: {exp.exposure:04d}  '
                          f'{exp.optical_element or "?"}{exp_time_str}')

            # Extract program from visit_id (first 5 characters)
            program = exp.visit_id[:5]

            if getattr(args, 'config', None):
                config = configparser.ConfigParser()
                config.read(args.config)
                output_root = (config.get('paths', 'output_root', fallback=None)
                               if 'paths' in config else None)
                if output_root:
                    output_root = os.path.expanduser(output_root)
                    output_root = os.path.expandvars(output_root)
                if not output_root or not _is_writable_root(output_root):
                    if output_root:
                        print(f'[roman_phot] output_root from {args.config} ({output_root}) '
                              f'is not writable on this system; falling back to current directory',
                              file=sys.stderr)
                    output_root = os.getcwd()
            else:
                output_root = load_config(quiet=args.quiet)

            # Create program folder structure
            program_dir = os.path.join(output_root, program)
            os.makedirs(program_dir, exist_ok=True)
            out_dir = os.path.join(program_dir, exp_label)
            os.makedirs(out_dir, exist_ok=True)
            if not args.quiet:
                print(f'[roman_phot] output directory: {out_dir}/', file=sys.stderr)

            def p(name, _d=out_dir):
                return os.path.join(_d, name)

            dm_dict = stream_materialized(
                exp, res.missions, scas=scas, max_workers=args.workers,
            )

            try:
                phot_kwargs = dict(
                    fwhm_pix=args.fwhm,
                    detection_sigma=args.det_sigma,
                    aperture_radius_fwhm=args.aper,
                    annulus_inner_fwhm=args.annulus_inner,
                    annulus_outer_fwhm=args.annulus_outer,
                    snr_threshold=args.snr_threshold,
                    apply_stpsf=not args.no_stpsf,
                    apply_pam=not args.no_pam,
                    max_ellipticity=args.max_ellipticity,
                    use_legacy=args.legacy_phot,
                    bkg_only=args.bkg_only,
                )
                bkg_kwargs = None
                if args.bkg_mosaic or args.bkg_only:
                    bkg_kwargs = dict(
                        superpixel=args.bkg_superpixel,
                        superpixel_full=args.bkg_superpixel_full,
                        mask_sigma=args.bkg_mask_sigma,
                        dilate_radius=args.bkg_dilate,
                        bkg_poly_degree=args.bkg_poly,
                        bkg_method=args.bkg_method,
                    )

                use_mjy = not args.DN
                results = phot_exposure_mast(
                    dm_dict,
                    phot_kwargs=phot_kwargs,
                    bkg_kwargs=bkg_kwargs,
                    out_dir=out_dir,
                    max_workers=args.workers,
                    image_mosaic=args.image_mosaic,
                    quiet=args.quiet,
                    exp_label=exp_label,
                    use_mjy=use_mjy,
                )

                # Compute pitch/roll if roman_opup_tools is available
                pitch_deg, roll_deg = None, None
                try:
                    from roman_mast import compute_pitch_roll
                    pitch_deg, roll_deg = compute_pitch_roll(exp)
                except (ImportError, Exception) as e:
                    if not args.quiet:
                        print(f'[roman_phot] WARNING: could not compute pitch/roll: {e}',
                              file=sys.stderr)

                _run_phot_results(
                    args, results,
                    exp_label=exp_label, exp_title=exp_title,
                    out_dir=out_dir, p=p,
                    ra=exp.ra_v1, dec=exp.dec_v1,
                    exp_start=str(exp.exposure_start_time) if exp.exposure_start_time else None,
                    pitch=pitch_deg, roll=roll_deg,
                    program_dir=program_dir,
                    unit='DN/s' if args.DN else 'MJy/sr',
                )
            finally:
                from roman_mast import close_streams
                close_streams(dm_dict)
        return

    # ---------------------------------------------------------------------------
    # URI-file path (existing behaviour)
    # ---------------------------------------------------------------------------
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

    # Derive exposure label from the first filename: {visit_id}_{exposure_num}
    first_meta = parse_filename(pairs[0][1])
    element = first_meta['filter'].lower()
    exp_label = f'{first_meta["visit_id"]}_{first_meta["exposure_num"]}_{element}'
    exp_title = (f'WFI {first_meta["visit_id"]}  '
                 f'Exp: {first_meta["exposure_num"]}  '
                 f'{first_meta["filter"]}')

    # Extract program from visit_id (first 5 characters)
    program = first_meta["visit_id"][:5]

    if getattr(args, 'config', None):
        config = configparser.ConfigParser()
        config.read(args.config)
        output_root = config['paths']['output_root']
        output_root = os.path.expanduser(output_root)
        output_root = os.path.expandvars(output_root)
    else:
        output_root = load_config()

    # Create program folder structure
    program_dir = os.path.join(output_root, program)
    os.makedirs(program_dir, exist_ok=True)
    out_dir = os.path.join(program_dir, exp_label)
    os.makedirs(out_dir, exist_ok=True)
    if not args.quiet:
        print(f'[roman_phot] output directory: {out_dir}/', file=sys.stderr)

    def p(name):
        """Return path inside the exposure output directory."""
        return os.path.join(out_dir, name)

    use_mjy = not args.DN

    # --image-mosaic only: stream + decimate, skip all photometry
    if args.image_mosaic and not args.bkg_mosaic:
        thumbs = stream_image_mosaic(pairs, max_workers=args.workers, use_mjy=use_mjy)
        img_unit = 'DN/s' if args.DN else 'MJy/sr'
        make_image_mosaic_png(
            thumbs, p(f'{exp_label}_image_mosaic.png'),
            title=exp_title,
            unit=img_unit,
        )
        stamps = {sca: t[::2, ::2] for sca, t in thumbs.items() if t is not None}
        make_image_mosaic_png(
            stamps, p(f'{exp_label}_stamp_mosaic.png'),
            title=exp_title,
            unit=img_unit,
            dpi=75,
        )
        # Create symlinks in program-level image/ and postage-stamp/ folders
        img_dir = os.path.join(program_dir, 'image')
        os.makedirs(img_dir, exist_ok=True)
        img_link = os.path.join(img_dir, f'{exp_label}_image_mosaic.png')
        img_target = os.path.join('..', exp_label, f'{exp_label}_image_mosaic.png')
        if os.path.lexists(img_link):
            os.remove(img_link)
        os.symlink(img_target, img_link)
        stamp_dir = os.path.join(program_dir, 'postage-stamp')
        os.makedirs(stamp_dir, exist_ok=True)
        stamp_link = os.path.join(stamp_dir, f'{exp_label}_stamp_mosaic.png')
        stamp_target = os.path.join('..', exp_label, f'{exp_label}_stamp_mosaic.png')
        if os.path.lexists(stamp_link):
            os.remove(stamp_link)
        os.symlink(stamp_target, stamp_link)
        return

    phot_kwargs = dict(
        fwhm_pix=args.fwhm,
        detection_sigma=args.det_sigma,
        aperture_radius_fwhm=args.aper,
        annulus_inner_fwhm=args.annulus_inner,
        annulus_outer_fwhm=args.annulus_outer,
        snr_threshold=args.snr_threshold,
        apply_stpsf=not args.no_stpsf,
        apply_pam=not args.no_pam,
        max_ellipticity=args.max_ellipticity,
        use_legacy=args.legacy_phot,
        bkg_only=args.bkg_only,
    )

    bkg_kwargs = None
    if args.bkg_mosaic or args.bkg_only:
        bkg_kwargs = dict(
            superpixel=args.bkg_superpixel,
            superpixel_full=args.bkg_superpixel_full,
            mask_sigma=args.bkg_mask_sigma,
            dilate_radius=args.bkg_dilate,
            bkg_poly_degree=args.bkg_poly,
            bkg_method=args.bkg_method,
        )

    results = phot_exposure(pairs, phot_kwargs=phot_kwargs,
                            bkg_kwargs=bkg_kwargs, out_dir=out_dir,
                            max_workers=args.workers,
                            image_mosaic=args.image_mosaic, quiet=args.quiet,
                            exp_label=exp_label, use_mjy=use_mjy)

    # URI-file path doesn't have exposure metadata, so all values are None
    _run_phot_results(
        args, results,
        exp_label=exp_label, exp_title=exp_title,
        out_dir=out_dir, p=p,
        ra=None, dec=None, exp_start=None, pitch=None, roll=None,
        program_dir=program_dir,
        unit='DN/s' if args.DN else 'MJy/sr',
    )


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
