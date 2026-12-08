#!/usr/bin/env python3
"""roman-background: WFI background vs pitch and roll for Roman programs.

(Formerly plot_wfi_background.py, which still runs this.)

This script loads background measurements from roman-phot output folders of
the given programs, computes robust statistics per SCA using biweight
location, and produces a two-panel figure:

  - Left panel: background vs pitch (colored by filter, shaped by program)
  - Right panel: background vs roll (same encoding; shows roll dependence)
  - When roman-phot's prediction columns are present, one more row each for
    measured sky / zodipy zodi and measured sky / rbt (STScI Roman
    Background Tool: zodi + galactic light + thermal), both in MJy/sr.
    GRISM/PRISM are on these rows too: their L2 files have no MJy/sr
    conversion, so the measured sky uses the one roman_zodi derives from
    their CRDS effective areas (the sky per pixel is the band integral, as
    through a filter)

Background aggregation:
  - Per-SCA: biweight_location (robust, ~95% efficient vs mean)
  - Plotted value: median across 18 SCAs per exposure
  - Per-SCA scatter: biweight_scale (available in cache for diagnostics)

Input directory layout:
  /path/to/program/exposures/LABEL_FILTER/LABEL_metadata.csv
  /path/to/program/exposures/LABEL_FILTER/LABEL_mosaic_data.npz
  (or the older /path/to/program/LABEL_FILTER/...)

Output: PNG file with two-panel figure (14×6, log-y by default), a
`_heatmaps.png` next to it, plus a CSV with the per-SCA rows the figure is
drawn from (`--data`, default next to the PNG with a .csv suffix).

Updating: every run reads only the exposures that are new or whose
roman-phot files changed (size or modification time of the metadata CSV,
mosaic NPZ or summary CSV) since the last run, takes the rest from the cache
(`--cache`, default next to the CSV), drops exposures whose folder is gone,
and redraws the PNGs and CSV from the whole set. When nothing changed and the
outputs already exist, nothing is written (`--replot` redraws anyway).
`--dry-run` only reports what is new; `--refresh` re-reads everything.

Key assumptions:
  - Metadata CSV contains 'pitch_deg' and 'roll_deg' columns (first row used)
  - NPZ files contain 'bkg_fit_NN' arrays for SCA indices 1..18
  - All roll values (-15° to +15°) are retained; no filtering at load time
  - Programs are specified via CLI (`all` = every program folder under
    --base-path); base path configurable
"""

import argparse
import logging
import os
import warnings
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import matplotlib.lines as mlines
from matplotlib.colors import TwoSlopeNorm
from matplotlib.legend import Legend
from matplotlib.ticker import ScalarFormatter
from astropy.stats import biweight_location, biweight_scale

from roman_zodi import dispersed_photmjsr
import roman_cmdlog

# ────────────────────────────────────────────────────────────────────────────
# Constants
# ────────────────────────────────────────────────────────────────────────────

N_SCA = 18
NPZ_BKG_PREFIX = "bkg_fit_"
METADATA_SUFFIX = "_metadata.csv"
SUMMARY_SUFFIX = "_summary.csv"
MOSAIC_SUFFIX = "_mosaic_data.npz"
# v3: added bkg_mjysr / zodi_mjysr / bkg_over_zodi columns alongside the
# DN/s/pix per-SCA values, from roman-phot's zodi commit (summary CSV).
# v4: rbt_mjysr / bkg_over_rbt / exp_rbt_mjysr (STScI Roman Background Tool);
# bkg_location is the median over all SCAs on every row of an exposure.
# v5: GRISM/PRISM bkg_mjysr from their derived DN/s -> MJy/sr conversion.
# v6: ra_deg / dec_deg, exp_start, gal_l/b, ecl_lon/lat (exposure-level,
# from the metadata CSV).
# v7: every exposure (not deduplicated), with `source` (metadata CSV relative
# to --base-path) and `fingerprint` (size + mtime of its input files) so a
# run re-reads only new or changed exposures.
# v8: roman-phot's per-SCA PSF/ePSF summary columns (EPSF_COLUMNS) on every row.
CACHE_SCHEMA_VERSION = 8
# roman-phot summary columns carried on each per-SCA row (numeric only)
EPSF_COLUMNS = ("fwhm_psf", "epsf_fwhm", "epsf_ee50", "epsf_ee80", "epsf_ellip",
                "epsf_n_stars", "psf_flux_scale", "n_psf_scale_stars", "n_psf_extrapolated")
# Cache-only columns, not in the data CSV.
CACHE_COLUMNS = ["source", "fingerprint"]

# Suffixes that are NOT science filters (prism is now a filter, so removed)
NON_SCIENCE_SUFFIXES = frozenset({"background", "image", "postage-stamp"})

# Canonical wavelength-ordered list of Roman WFI filters
ROMAN_FILTER_ORDER = [
    "f062", "f087", "f106", "f129", "f146",
    "f158", "f184", "f213", "grism", "prism"
]

# Wavelength-ordered qualitative palette for filter colors.
# Violet (short λ) → Red (long λ) for imaging filters; brown/black for dispersive.
FILTER_COLORS = {
    "f062":  "#8B008B",  # dark magenta   (0.62 μm, UV-adjacent)
    "f087":  "#0000CD",  # medium blue    (0.87 μm)
    "f106":  "#1E90FF",  # dodger blue    (1.06 μm)
    "f129":  "#00CED1",  # dark turquoise (1.29 μm)
    "f146":  "#228B22",  # forest green   (1.46 μm, wide)
    "f158":  "#7FFF00",  # chartreuse     (1.58 μm)
    "f184":  "#FF8C00",  # dark orange    (1.84 μm)
    "f213":  "#DC143C",  # crimson        (2.13 μm)
    "grism": "#B8860B",  # dark goldenrod (dispersed)
    "prism": "#000000",  # black          (dispersed, UV-visible)
}

# Marker pool for program identity (auto-assigned in sorted order)
_MARKER_POOL = ["s", "o", "D", "^", "v", "P", "X", "*"]

def assign_program_markers(programs: list[str]) -> dict[str, str]:
    """Assign a unique marker to each program, in sorted order."""
    return {p: _MARKER_POOL[i % len(_MARKER_POOL)]
            for i, p in enumerate(sorted(programs))}

# ────────────────────────────────────────────────────────────────────────────
# Logging setup
# ────────────────────────────────────────────────────────────────────────────

logging.basicConfig(
    level=logging.INFO,
    format="%(levelname)s: %(message)s"
)
logger = logging.getLogger(__name__)


# ────────────────────────────────────────────────────────────────────────────
# Data Loading
# ────────────────────────────────────────────────────────────────────────────

def discover_metadata_files(base_path: Path) -> list[Path]:
    """Return every *_metadata.csv under one program.

    Supports two layouts:
      - Current roman-phot: `<program>/exposures/<label>/<label>_metadata.csv`
      - Older flat layout:  `<program>/<label>/<label>_metadata.csv`
    """
    out = sorted(base_path.glob("exposures/*_*/*_metadata.csv"))
    if not out:
        out = sorted(base_path.glob("*_*/*_metadata.csv"))
    return out


def load_observation(meta_path: Path, n_sca: int = N_SCA) -> Optional[list[dict]]:
    """Load one observation from metadata + NPZ, return list of row dicts.

    Each row represents one (SCA, measurement); also one row for the
    exposure-level mean across all SCAs (sca=None).

    Returns None on any error (missing file, bad CSV, bad NPZ).
    """
    try:
        meta = pd.read_csv(meta_path)
        pitch = meta["pitch_deg"].iloc[0]
        roll = meta["roll_deg"].iloc[0]
        ra = float(meta["ra_deg"].iloc[0]) if "ra_deg" in meta.columns else np.nan
        dec = float(meta["dec_deg"].iloc[0]) if "dec_deg" in meta.columns else np.nan
        exp_start = str(meta["exp_start"].iloc[0]) if "exp_start" in meta.columns else ""
        coords = {k: float(meta[k].iloc[0]) if k in meta.columns else np.nan
                  for k in ("gal_l_deg", "gal_b_deg", "ecl_lon_deg", "ecl_lat_deg")}
    except Exception as e:
        warnings.warn(f"Failed to read metadata {meta_path}: {e}")
        return None

    # Exposure-level zodi (from roman-phot's _metadata.csv, zodi commit).
    exp_zodi_mjysr = float(meta["zodi_exp_mjysr"].iloc[0]) \
        if "zodi_exp_mjysr" in meta.columns else np.nan
    exp_bkg_over_zodi = float(meta["bkg_over_zodi_exp"].iloc[0]) \
        if "bkg_over_zodi_exp" in meta.columns else np.nan
    exp_rbt_mjysr = float(meta["rbt_exp_mjysr"].iloc[0]) \
        if "rbt_exp_mjysr" in meta.columns else np.nan

    # Extract label and filter from directory structure
    # e.g., /path/to/<program>/exposures/LABEL_FILTER/LABEL_metadata.csv
    # (or legacy /path/to/<program>/LABEL_FILTER/LABEL_metadata.csv)
    dirpath = meta_path.parent
    # Remove "_metadata.csv" suffix properly
    label = meta_path.name.replace("_metadata.csv", "")
    filter_dir = dirpath.name
    filter_name = filter_dir.rsplit("_", 1)[-1]
    # Roman exposure labels start with a 5-digit program id (zero-padded).
    program_id = label[:5] if len(label) >= 5 and label[:5].isdigit() \
        else str(meta_path.parent.parent.name)

    # Extract exposure index from label
    # Label format: YYYYMMDDHHMMSSZZZ_NNNN_FILTER
    parts = label.rsplit("_", 2)
    if len(parts) >= 2:
        try:
            exposure_idx = int(parts[-2])
            pointing_key = f"{parts[0]}_{parts[-1]}"
        except ValueError:
            exposure_idx = 0
            pointing_key = label
    else:
        exposure_idx = 0
        pointing_key = label

    # Load NPZ (same directory as metadata)
    npz_path = dirpath / f"{label}{MOSAIC_SUFFIX}"
    try:
        # Only the bkg_fit_NN maps, read once and the file closed (the NPZ
        # also holds 128x128 maps this script doesn't use).
        with np.load(npz_path) as z:
            npz = {k: z[k] for k in z.files if k.startswith(NPZ_BKG_PREFIX)}
    except Exception as e:
        warnings.warn(f"Failed to load NPZ {npz_path}: {e}")
        return None

    # Per-SCA measured sky and zodipy prediction in MJy/sr, from roman-phot's
    # summary CSV (same stem). Keyed by sca so we can line them up below.
    sca_bkg_mjysr: dict[int, float] = {}
    sca_zodi_mjysr: dict[int, float] = {}
    sca_rbt_mjysr: dict[int, float] = {}
    # Per-SCA PSF/ePSF columns (--visits-csv); NaN where the summary lacks them.
    sca_epsf: dict[int, dict[str, float]] = {}
    summary_path = dirpath / f"{label}{SUMMARY_SUFFIX}"
    if summary_path.exists():
        try:
            summ = pd.read_csv(summary_path)
            if "sca" in summ.columns:
                for _, srow in summ.iterrows():
                    try:
                        s = int(srow["sca"])
                    except (ValueError, TypeError):
                        continue
                    if "bkg_fit_mjysr" in summ.columns:
                        sca_bkg_mjysr[s] = float(srow["bkg_fit_mjysr"])
                    if "zodi_mjysr" in summ.columns:
                        sca_zodi_mjysr[s] = float(srow["zodi_mjysr"])
                    if "rbt_mjysr" in summ.columns:
                        sca_rbt_mjysr[s] = float(srow["rbt_mjysr"])
                    sca_epsf[s] = {c: pd.to_numeric(srow[c], errors="coerce")
                                   if c in summ.columns else np.nan
                                   for c in EPSF_COLUMNS}
        except Exception as e:
            warnings.warn(f"Failed to read summary {summary_path}: {e}")

    # Extract per-SCA backgrounds using biweight location (robust estimator)
    bkg_arrays = [npz[k] for k in npz.keys()
                  if k.startswith(NPZ_BKG_PREFIX)]
    if not bkg_arrays:
        warnings.warn(f"No background arrays in {npz_path}")
        return None

    # Compute exposure-level background as median of per-SCA biweights
    sca_biweights = []
    rows = []

    for sca_idx in range(1, n_sca + 1):
        key = f"{NPZ_BKG_PREFIX}{sca_idx:02d}"
        bkg_mjysr = sca_bkg_mjysr.get(sca_idx, np.nan)
        # GRISM/PRISM written before roman-phot converted them: same
        # median of the fitted map x conversion that roman-phot uses.
        conv = dispersed_photmjsr(filter_name, sca_idx)
        if conv and not np.isfinite(bkg_mjysr) and key in npz:
            # (no warnings.catch_warnings: not thread-safe, and exposures
            # are read in threads)
            fit = np.asarray(npz[key], float)
            bkg_mjysr = (float(np.nanmedian(fit)) * conv
                         if np.isfinite(fit).any() else np.nan)
            sca_bkg_mjysr[sca_idx] = bkg_mjysr
        zodi_mjysr = sca_zodi_mjysr.get(sca_idx, np.nan)
        rbt_mjysr = sca_rbt_mjysr.get(sca_idx, np.nan)
        with np.errstate(divide="ignore", invalid="ignore"):
            bkg_over_zodi = (bkg_mjysr / zodi_mjysr) if zodi_mjysr else np.nan
            bkg_over_rbt = (bkg_mjysr / rbt_mjysr) if rbt_mjysr else np.nan
        if key not in npz:
            rows.append({
                "program": program_id,
                "label": label,
                "filter": filter_name,
                "pitch_deg": pitch,
                "roll_deg": roll,
                "ra_deg": ra,
                "dec_deg": dec,
                "exp_start": exp_start,
                **coords,
                "exposure_idx": exposure_idx,
                "pointing_key": pointing_key,
                "sca": sca_idx,
                "bkg": np.nan,
                "bkg_scale": np.nan,
                "bkg_mjysr": bkg_mjysr,
                "zodi_mjysr": zodi_mjysr,
                "bkg_over_zodi": bkg_over_zodi,
                "rbt_mjysr": rbt_mjysr,
                "bkg_over_rbt": bkg_over_rbt,
            })
            continue

        pixels = npz[key].ravel()
        pixels = pixels[np.isfinite(pixels)]

        if pixels.size == 0:
            sca_value = np.nan
            sca_scatter = np.nan
        else:
            try:
                sca_value = float(biweight_location(pixels))
                sca_scatter = float(biweight_scale(pixels))
                sca_biweights.append(sca_value)
            except Exception as e:
                warnings.warn(f"Biweight failed for {label} SCA {sca_idx}: {e}")
                sca_value = np.nan
                sca_scatter = np.nan

        rows.append({
            "program": program_id,
            "label": label,
            "filter": filter_name,
            "pitch_deg": pitch,
            "roll_deg": roll,
            "ra_deg": ra,
            "dec_deg": dec,
            "exp_start": exp_start,
            **coords,
            "exposure_idx": exposure_idx,
            "pointing_key": pointing_key,
            "sca": sca_idx,
            "bkg": sca_value,
            "bkg_scale": sca_scatter,
            "bkg_mjysr": bkg_mjysr,
            "zodi_mjysr": zodi_mjysr,
            "bkg_over_zodi": bkg_over_zodi,
            "rbt_mjysr": rbt_mjysr,
            "bkg_over_rbt": bkg_over_rbt,
        })

    # Exposure-level MJy/sr aggregates (median over SCAs — matches how
    # roman-phot writes bkg_over_zodi_exp) attached to every row for ease
    # of filtering upstream.
    sca_bkg_vals = np.array(list(sca_bkg_mjysr.values()), float)
    sca_zodi_vals = np.array(list(sca_zodi_mjysr.values()), float)
    sca_rbt_vals = np.array(list(sca_rbt_mjysr.values()), float)
    exp_bkg_mjysr = (float(np.nanmedian(sca_bkg_vals))
                     if np.isfinite(sca_bkg_vals).any() else np.nan)
    if np.isnan(exp_zodi_mjysr) and np.isfinite(sca_zodi_vals).any():
        exp_zodi_mjysr = float(np.nanmedian(sca_zodi_vals))
    if np.isnan(exp_bkg_over_zodi) and np.isfinite(exp_zodi_mjysr) \
            and exp_zodi_mjysr and np.isfinite(exp_bkg_mjysr):
        exp_bkg_over_zodi = exp_bkg_mjysr / exp_zodi_mjysr
    if np.isnan(exp_rbt_mjysr) and np.isfinite(sca_rbt_vals).any():
        exp_rbt_mjysr = float(np.nanmedian(sca_rbt_vals))
    # Exposure-level DN/s/pix background: median of the per-SCA biweights,
    # on every row (so it survives whichever row deduplication keeps).
    bkg_location = float(np.nanmedian(sca_biweights)) if sca_biweights else np.nan
    for r in rows:
        r["bkg_location"] = bkg_location
        r["exp_bkg_mjysr"] = exp_bkg_mjysr
        r["exp_zodi_mjysr"] = exp_zodi_mjysr
        r["exp_bkg_over_zodi"] = exp_bkg_over_zodi
        r["exp_rbt_mjysr"] = exp_rbt_mjysr
        r.update({c: np.nan for c in EPSF_COLUMNS})
        r.update(sca_epsf.get(r["sca"], {}))

    return rows


def load_all_observations(
    programs: list[str],
    base_path: Path,
    n_sca: int = N_SCA
) -> pd.DataFrame:
    """Load all observations across programs into a single long-format
    DataFrame.

    Per-SCA backgrounds use biweight location (robust estimator).
    Exposure-level background is median across 18 SCAs.

    Columns:
        program, label, filter, pitch_deg, roll_deg, exposure_idx,
        pointing_key, sca, bkg (per-SCA biweight), bkg_scale (per-SCA scatter),
        bkg_location (exposure-level median)
    """
    all_rows = []
    for prog_id in programs:
        prog_path = base_path / prog_id
        if not prog_path.exists():
            logger.warning(f"Program directory not found: {prog_path}")
            continue

        meta_files = discover_metadata_files(prog_path)
        logger.info(f"Program {prog_id}: found {len(meta_files)} metadata files")

        for meta_path in meta_files:
            rows = load_observation(meta_path, n_sca)
            if rows:
                all_rows.extend(rows)

    if not all_rows:
        logger.warning("No observations loaded")
        return pd.DataFrame()

    df = pd.DataFrame(all_rows)
    logger.info(
        f"Loaded {len(df)} rows across {df['label'].nunique()} exposures"
    )
    return df


# ────────────────────────────────────────────────────────────────────────────
# Incremental update (cache of every exposure read so far)
# ────────────────────────────────────────────────────────────────────────────

def resolve_programs(programs: list[str], base_path: Path) -> list[str]:
    """`--programs all` -> every program folder (name all digits) under
    `base_path`; anything else as given."""
    if [p.lower() for p in programs] != ["all"]:
        return list(programs)
    try:
        found = sorted(d.name for d in base_path.iterdir()
                       if d.is_dir() and d.name.isdigit())
    except OSError as e:
        logger.warning(f"Cannot list {base_path}: {e}")
        return []
    logger.info(f"--programs all: {len(found)} program folders under {base_path}")
    return found


def _stat_key(path: Path) -> str:
    try:
        st = path.stat()
    except OSError:
        return "-"
    return f"{st.st_size}:{st.st_mtime_ns}"


def input_fingerprint(meta_path: Path) -> str:
    """Size and modification time of the files load_observation reads for
    one exposure (metadata CSV, mosaic NPZ, summary CSV; '-' = missing).
    A roman-phot re-run rewrites them, so the exposure is read again."""
    label = meta_path.name.replace(METADATA_SUFFIX, "")
    return "|".join(_stat_key(meta_path.parent / f"{label}{sfx}")
                    for sfx in (METADATA_SUFFIX, MOSAIC_SUFFIX, SUMMARY_SUFFIX))


def scan_inputs(programs: list[str], base_path: Path, workers: int = 8
                ) -> tuple[list[tuple[str, Path, str, str]], list[str]]:
    """Every exposure of `programs` in the order load_all_observations reads
    them: [(program, metadata path, source, fingerprint)], source = the
    metadata path relative to `base_path`. Also returns the programs whose
    folder exists (the cache keeps the others' rows untouched). File stats
    in `workers` threads (S3 mounts: each one is a round trip)."""
    found, scanned = [], []
    for prog_id in programs:
        prog_path = base_path / prog_id
        if not prog_path.exists():
            logger.warning(f"Program directory not found: {prog_path}")
            continue
        scanned.append(prog_id)
        meta_files = discover_metadata_files(prog_path)
        logger.info(f"Program {prog_id}: found {len(meta_files)} metadata files")
        found += [(prog_id, m) for m in meta_files]
    with ThreadPoolExecutor(max(1, workers)) as pool:
        fps = list(pool.map(lambda pm: input_fingerprint(pm[1]), found))
    return ([(prog, m, m.relative_to(base_path).as_posix(), fp)
             for (prog, m), fp in zip(found, fps)], scanned)


def read_cache(path: Path, base_path: Path) -> tuple[Optional[pd.DataFrame], dict]:
    """A previous run's cache and its attrs, or (None, {}) when there is
    none or it can't be used (other schema version or --base-path)."""
    if not path.exists():
        return None, {}
    try:
        cache = pd.read_parquet(path)
    except Exception as e:
        logger.warning(f"Cache read failed: {e}; reloading from disk")
        return None, {}
    attrs = dict(cache.attrs)
    cached_schema = attrs.get("schema_version", 1)
    if cached_schema != CACHE_SCHEMA_VERSION:
        logger.warning(
            f"Cache schema version mismatch "
            f"(cached: {cached_schema}, current: {CACHE_SCHEMA_VERSION}); "
            f"reloading from disk"
        )
        return None, {}
    base = os.path.abspath(base_path)
    if attrs.get("base_path") != base:
        logger.warning(f"Cache {path} was made from base path "
                       f"{attrs.get('base_path')}, not {base}; reloading from disk")
        return None, {}
    logger.info(f"Loading from cache: {path} "
                f"({cache['source'].nunique() if len(cache) else 0} exposures)")
    return cache, attrs


def update_observations(
    programs: list[str],
    base_path: Path,
    cache: Optional[pd.DataFrame] = None,
    failed: Optional[dict] = None,
    n_sca: int = N_SCA,
    workers: int = 8,
) -> tuple[pd.DataFrame, pd.DataFrame, dict, dict]:
    """Rows for every exposure of `programs`, reading only exposures that are
    not in `cache` (a previous run's rows, with `source` / `fingerprint`)
    or whose input files changed since. `failed` = {source: fingerprint} of
    exposures that could not be read last time (skipped while unchanged).

    Returns (rows of `programs` in load_all_observations' order without the
    cache columns, the new cache, the new `failed`, a report per program:
    exposures, cached, new, changed, removed, unreadable)."""
    failed = dict(failed or {})
    inputs, scanned = scan_inputs(programs, base_path, workers)
    records = cache.to_dict("records") if cache is not None and len(cache) else []
    cached: dict[str, list[int]] = {}
    for j, r in enumerate(records):
        cached.setdefault(r["source"], []).append(j)

    def fp_of(src):
        return records[cached[src][0]]["fingerprint"]

    todo = [i for i, (_, _, src, fp) in enumerate(inputs)
            if not (src in cached and fp_of(src) == fp)
            and failed.get(src) != fp]
    if todo:
        logger.info(f"Reading {len(todo)} new or changed exposures "
                    f"({len(inputs) - len(todo)} unchanged)")
    with ThreadPoolExecutor(max(1, workers)) as pool:
        loaded = dict(zip(todo, pool.map(
            lambda i: load_observation(inputs[i][1], n_sca), todo)))

    report = {p: dict(exposures=0, cached=0, new=0, changed=0, removed=0,
                      unreadable=0, new_labels=[]) for p in scanned}
    rows_out, seen = [], set()
    for i, (prog, meta_path, src, fp) in enumerate(inputs):
        rep = report[prog]
        seen.add(src)
        if i not in loaded:
            if src in cached:
                rows_out.extend(records[j] for j in cached[src])
                rep["exposures"] += 1
                rep["cached"] += 1
            else:
                rep["unreadable"] += 1          # failed before, unchanged
            continue
        rows = loaded[i]
        if not rows:
            failed[src] = fp
            rep["unreadable"] += 1
            if src in cached:                   # was readable, now isn't
                rep["changed"] += 1
            continue
        failed.pop(src, None)
        for r in rows:
            r["source"], r["fingerprint"] = src, fp
        rows_out.extend(rows)
        rep["exposures"] += 1
        if src in cached:
            rep["changed"] += 1
        else:
            rep["new"] += 1
            rep["new_labels"].append(rows[0]["label"])

    # Cached exposures of a scanned program that are gone from disk.
    scanned_set = set(scanned)
    kept = []
    for src, idx in cached.items():
        prog = src.split("/", 1)[0]
        if prog not in scanned_set:
            kept.extend(records[j] for j in idx)   # not asked for this time
        elif src not in seen:
            report[prog]["removed"] += 1
    for src in [s for s in failed if s.split("/", 1)[0] in scanned_set
                and s not in seen]:
        del failed[src]

    new_cache = pd.DataFrame(rows_out + kept)
    df = pd.DataFrame(rows_out)
    if not df.empty:
        df = df.drop(columns=[c for c in CACHE_COLUMNS if c in df.columns])
        logger.info(
            f"Loaded {len(df)} rows across {df['label'].nunique()} exposures"
        )
    else:
        logger.warning("No observations loaded")
    return df, new_cache, failed, report


def write_cache(cache: pd.DataFrame, path: Path, attrs: dict) -> bool:
    """Write the cache (every exposure read so far + attrs); a failure is
    only logged (the next run then reads everything again)."""
    cache = cache.copy()
    cache.attrs = {"schema_version": CACHE_SCHEMA_VERSION, **attrs}
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        cache.to_parquet(path)
    except Exception as e:
        logger.warning(f"Could not write the cache {path} (pyarrow installed?), "
                       f"so the next run reads everything again: {e}")
        return False
    logger.info(f"Cached to: {path}")
    return True


def format_report(report: dict, max_labels: int = 10) -> str:
    """One line per program: exposures and what changed since the cache."""
    lines = []
    for prog, r in report.items():
        line = (f"  {prog}: {r['exposures']} exposures "
                f"({r['new']} new, {r['changed']} changed, "
                f"{r['removed']} removed, {r['cached']} from cache")
        line += f", {r['unreadable']} unreadable)" if r["unreadable"] else ")"
        lines.append(line)
        labels = r["new_labels"]
        if labels:
            more = f" ... (+{len(labels) - max_labels})" if len(labels) > max_labels else ""
            lines.append("      new: " + ", ".join(labels[:max_labels]) + more)
    return "\n".join(lines)


def deduplicate_pointings(
    df: pd.DataFrame,
    policy: str = "last"
) -> pd.DataFrame:
    """Remove duplicate pointings, keeping only one exposure per pointing.

    policy:
      "last" (default): keep row with maximum exposure_idx
      "first": keep row with minimum exposure_idx
      "mean": average bkg across exposures (not yet implemented)
    """
    if df.empty:
        return df

    if policy in ("last", "first"):
        # Group by (program, filter, pointing_key), pick the exposure with
        # the max (min) exposure_idx, and keep all of its per-SCA rows.
        g = df.groupby(["program", "filter", "pointing_key"], observed=True)
        idx = g["exposure_idx"].idxmax() if policy == "last" \
            else g["exposure_idx"].idxmin()
        keep = df.loc[idx, "label"]
        return df[df["label"].isin(keep)].reset_index(drop=True)

    elif policy == "mean":
        raise NotImplementedError("'mean' dedup policy not yet implemented")

    else:
        raise ValueError(f"Unknown dedup policy: {policy}")


# ────────────────────────────────────────────────────────────────────────────
# Visualization Helpers
# ────────────────────────────────────────────────────────────────────────────

def program_marker(program: str, marker_map: dict[str, str]) -> str:
    """Return marker shape for program from the provided map."""
    return marker_map.get(program, "D")


def filter_to_color(filter_name: str) -> tuple[float, float, float, float]:
    """Return RGBA color for a filter from the hand-picked palette.

    Uses FILTER_COLORS dict; unknown filters return gray.
    """
    if filter_name in FILTER_COLORS:
        hex_color = FILTER_COLORS[filter_name]
        # Convert hex to RGBA
        hex_color = hex_color.lstrip("#")
        r, g, b = tuple(int(hex_color[i:i+2], 16) / 255.0 for i in (0, 2, 4))
        return (r, g, b, 1.0)
    else:
        warnings.warn(f"Filter {filter_name} not in palette; using gray")
        return (0.5, 0.5, 0.5, 1.0)


def style_axes(ax: plt.Axes) -> None:
    """Apply consistent styling to an axes object."""
    ax.set_facecolor("#f8f8f8")
    ax.grid(True, which="major", color="#cccccc", linewidth=0.5, zorder=0)
    ax.grid(True, which="minor", color="#e8e8e8", linewidth=0.3, zorder=0)
    ax.minorticks_on()
    for spine in ax.spines.values():
        spine.set_linewidth(0.7)
        spine.set_color("#999999")
    ax.tick_params(axis="both", labelsize=10)


def make_marker_legend(
    entries: list[dict],
    title: Optional[str] = None
) -> list[mlines.Line2D]:
    """Create a legend from a list of entry dicts.

    Each entry should have 'label', and any of: 'color', 'marker', 'edgecolor'.
    Returns a Legend artist (not added to axes yet).
    """
    handles = []
    for entry in entries:
        h = mlines.Line2D(
            [], [],
            linestyle="None",
            markersize=7,
            label=entry.get("label", ""),
            color=entry.get("color", "gray"),
            marker=entry.get("marker", "o"),
            markeredgecolor=entry.get("edgecolor", "k"),
            markeredgewidth=0.6,
        )
        handles.append(h)
    return handles


# ────────────────────────────────────────────────────────────────────────────
# Main Plotting
# ────────────────────────────────────────────────────────────────────────────

def plot_pitch_scatter(
    df: pd.DataFrame,
    ax: plt.Axes,
    marker_map: dict[str, str],
    filter_order: list[str] = ROMAN_FILTER_ORDER,
    log_y: bool = False,
) -> None:
    """Plot mean_bkg vs pitch, colored by filter, shaped by program.

    Simplifies encoding: each point conveys pitch (x), bkg (y), filter
    (color), and program (shape). No roll encoding here.
    """
    if df.empty:
        return

    filters_in_data = df["filter"].unique()
    filters_in_data = [
        f for f in filter_order if f in filters_in_data
    ] + [f for f in filters_in_data if f not in filter_order]

    # One point per exposure (bkg_location is the same on all its SCA rows).
    df = df.drop_duplicates("label")
    for filt in filters_in_data:
        for prog in sorted(df["program"].unique()):
            sub = df[(df["filter"] == filt) & (df["program"] == prog)]
            if sub.empty:
                continue

            color = filter_to_color(filt)
            marker = program_marker(prog, marker_map)

            ax.scatter(
                sub["pitch_deg"],
                sub["bkg_location"],
                c=[color],
                s=80,
                marker=marker,
                edgecolors="k",
                linewidths=0.6,
                alpha=0.85,
                zorder=3,
            )

    ax.set_ylabel("Background (DN/s/pix)", fontsize=11)
    ax.set_title(
        "Background vs. pitch angle — programs 01020 & 01022",
        fontsize=13,
        pad=10
    )

    if log_y:
        ax.set_yscale("log")


def plot_roll_diagnostic(
    df: pd.DataFrame,
    ax: plt.Axes,
    marker_map: dict[str, str],
    filter_order: list[str] = ROMAN_FILTER_ORDER,
    log_y: bool = False,
) -> None:
    """Plot mean_bkg vs roll_deg with tie-lines showing roll dependence.

    Points colored by filter, shaped by program. Tie-lines connect points
    with the same (program, filter, pitch) triplet to show roll sensitivity.
    """
    if df.empty:
        return
    df = df.drop_duplicates("label")   # one point per exposure

    filters_in_data = df["filter"].unique()
    filters_in_data = [
        f for f in filter_order if f in filters_in_data
    ] + [f for f in filters_in_data if f not in filter_order]

    # Draw tie-lines for same (program, filter, pitch) at different rolls
    for prog in sorted(df["program"].unique()):
        for filt in filters_in_data:
            for pitch in df["pitch_deg"].unique():
                group = df[
                    (df["program"] == prog)
                    & (df["filter"] == filt)
                    & (df["pitch_deg"] == pitch)
                ]
                if len(group) > 1:
                    group_sorted = group.sort_values("roll_deg")
                    color = filter_to_color(filt)
                    ax.plot(
                        group_sorted["roll_deg"],
                        group_sorted["bkg_location"],
                        color=color,
                        linewidth=0.5,
                        alpha=0.3,
                        zorder=1,
                    )

    # Draw points on top
    for filt in filters_in_data:
        for prog in sorted(df["program"].unique()):
            sub = df[(df["filter"] == filt) & (df["program"] == prog)]
            if sub.empty:
                continue

            color = filter_to_color(filt)
            marker = program_marker(prog, marker_map)

            ax.scatter(
                sub["roll_deg"],
                sub["bkg_location"],
                c=[color],
                s=60,
                marker=marker,
                edgecolors="k",
                linewidths=0.5,
                alpha=0.8,
                zorder=3,
            )

    # Vertical line at roll = 0
    ax.axvline(0, color="gray", linestyle=":", linewidth=1, alpha=0.5, zorder=0)

    ax.set_xlabel("Roll angle (deg)", fontsize=11)
    ax.set_ylabel("Background (DN/s/pix)", fontsize=11)

    if log_y:
        ax.set_yscale("log")


# Predictions the MJy/sr ratio rows compare against:
# model -> (per-SCA column, legend name, panel title)
PREDICTIONS = {
    "zodi": ("zodi_mjysr", "zodipy",
             "Measured sky / zodipy zodiacal light (MJy/sr)"),
    "rbt": ("rbt_mjysr", "rbt",
            "Measured sky / rbt prediction: zodi + galactic light + thermal (MJy/sr)"),
}


def has_prediction(df: pd.DataFrame, model: str) -> bool:
    c = PREDICTIONS[model][0]
    return c in df.columns and df[c].notna().any()


def exposure_ratios(df: pd.DataFrame, model: str) -> pd.DataFrame:
    """One row per exposure: pitch, roll, median MJy/sr measured sky and
    `model` prediction over its SCAs, and their `ratio`."""
    pred = PREDICTIONS[model][0]
    exp = (df.groupby(["label", "program", "filter"], as_index=False, observed=True)
             .agg({"pitch_deg": "first", "roll_deg": "first",
                   "bkg_mjysr": "median", pred: "median"}))
    with np.errstate(divide="ignore", invalid="ignore"):
        exp["ratio"] = exp["bkg_mjysr"] / exp[pred]
    return exp


# Attitude heatmaps: 1° cells (exposures sit at a few exact pitches/rolls,
# so wider cells only merge neighbours), over Roman's |pitch| ≤ 36, |roll| ≤ 15.
HEATMAP_PITCH_EDGES = np.arange(-37.0, 37.5, 1.0)
HEATMAP_ROLL_EDGES = np.arange(-16.0, 16.5, 1.0)


def plot_attitude_heatmap(ax: plt.Axes, pitch, roll, value, program,
                          marker_map: dict[str, str], label: str) -> None:
    """Median `value` per program and pitch x roll cell (log colour scale,
    own colorbar; marker = program, as in the scatter figure), with the
    attitude limits drawn as in roman-sky's sky_pitch_roll.png."""
    from matplotlib.colors import LogNorm

    pitch, roll, value = (np.asarray(a, float) for a in (pitch, roll, value))
    ok = np.isfinite(pitch) & np.isfinite(roll) & np.isfinite(value) & (value > 0)
    ax.set_facecolor("#f0f0f0")
    ax.add_patch(plt.Rectangle((-36, -15), 72, 30, fill=False, ls="-.",
                               lw=0.8, ec="#4a7fc0", zorder=4))
    ax.axhline(0, color="gray", ls=":", lw=0.6, zorder=3)
    ax.axvline(0, color="gray", ls=":", lw=0.6, zorder=3)
    ax.set_xlim(-40, 40)
    ax.set_ylim(-18, 18)
    if not ok.any():
        ax.text(0.5, 0.5, "no data", transform=ax.transAxes,
                ha="center", va="center", color="#777", fontsize=9)
        return
    p, r, v = pitch[ok], roll[ok], value[ok]
    prog = np.asarray(program, dtype=object)[ok]
    ip = np.clip(np.digitize(p, HEATMAP_PITCH_EDGES) - 1, 0, len(HEATMAP_PITCH_EDGES) - 2)
    ir = np.clip(np.digitize(r, HEATMAP_ROLL_EDGES) - 1, 0, len(HEATMAP_ROLL_EDGES) - 2)
    cells = (pd.DataFrame({"prog": prog, "ir": ir, "ip": ip, "v": v})
               .groupby(["prog", "ir", "ip"], as_index=False)["v"].median())
    lo, hi = cells["v"].min(), cells["v"].max()
    if hi <= lo:
        lo, hi = lo / 1.05, hi * 1.05
    norm = LogNorm(lo, hi)
    # One marker per occupied cell, larger than the cell: exposures sit at a
    # few isolated attitudes, which 1° pixels would draw as specks.
    pc = 0.5 * (HEATMAP_PITCH_EDGES[:-1] + HEATMAP_PITCH_EDGES[1:])
    rc = 0.5 * (HEATMAP_ROLL_EDGES[:-1] + HEATMAP_ROLL_EDGES[1:])
    for pr, c in cells.groupby("prog"):
        mesh = ax.scatter(pc[c["ip"]], rc[c["ir"]], c=c["v"], s=60,
                          marker=program_marker(pr, marker_map),
                          cmap="viridis", norm=norm,
                          edgecolors="k", linewidths=0.4, alpha=0.9, zorder=2)
    cb = ax.figure.colorbar(mesh, ax=ax, pad=0.02, fraction=0.05)
    cb.set_label(label, fontsize=8)
    cb.ax.tick_params(labelsize=7, which="both")
    cb.ax.yaxis.set_minor_formatter(ticker.FormatStrFormatter("%.2g"))
    cb.ax.yaxis.set_major_formatter(ticker.FormatStrFormatter("%.2g"))


def plot_mjysr_ratio(
    df: pd.DataFrame,
    ax: plt.Axes,
    marker_map: dict[str, str],
    x_col: str,
    *,
    model: str = "zodi",
    filter_order: list[str] = ROMAN_FILTER_ORDER,
) -> None:
    """Measured/predicted sky ratio vs `x_col` (pitch or roll), with the
    median MJy/sr measured sky and prediction noted in the corner. `model`
    picks the prediction: "zodi" (zodipy) or "rbt" (Roman Background Tool).

    One scatter point per exposure (the per-SCA rows are collapsed by taking
    the median of `bkg_mjysr` and the prediction within each label). Colored
    by filter, shaped by program; horizontal guide at ratio = 1."""
    pred, name, _ = PREDICTIONS[model]
    if df.empty or not has_prediction(df, model):
        return
    if model == "zodi":
        # F213 is uncalibrated / unreliable for the zodi ratio — leave it out
        # of the zodipy panels (keep it on the DN/s/pix row above). rbt
        # includes the telescope thermal emission that dominates F213, so its
        # row keeps it.
        df = df[df["filter"].astype(str).str.lower() != "f213"]
    if df.empty:
        return

    exp = exposure_ratios(df, model)

    filters_in_data = exp["filter"].unique()
    filters_in_data = [f for f in filter_order if f in filters_in_data] \
        + [f for f in filters_in_data if f not in filter_order]

    for filt in filters_in_data:
        for prog in sorted(exp["program"].unique()):
            sub = exp[(exp["filter"] == filt) & (exp["program"] == prog)]
            if sub.empty:
                continue
            ax.scatter(
                sub[x_col], sub["ratio"],
                c=[filter_to_color(filt)], s=70,
                marker=program_marker(prog, marker_map),
                edgecolors="k", linewidths=0.5, alpha=0.85, zorder=3,
            )

    ax.axhline(1.0, color="gray", linestyle=":", linewidth=1, alpha=0.7, zorder=1)

    # Secondary y-axis: raw MJy/sr context (median measured and predicted
    # across every point visible, so one sees whether 'ratio > 1' means
    # bright zodi or faint zodi).
    med_bkg = float(np.nanmedian(exp["bkg_mjysr"])) if len(exp) else np.nan
    med_pred = float(np.nanmedian(exp[pred])) if len(exp) else np.nan
    info = []
    if np.isfinite(med_bkg):
        info.append(f"median measured = {med_bkg:.3f} MJy/sr")
    if np.isfinite(med_pred):
        info.append(f"median {name} = {med_pred:.3f} MJy/sr")
    if info:
        # A handle-less legend, so loc="best" keeps the note off the points
        # (a fixed corner hid the highest ratios, e.g. prism near pitch -8).
        ax.legend(handles=[mlines.Line2D([], [], linestyle="None", label=s)
                           for s in info],
                  loc="best", fontsize=8, handlelength=0, handletextpad=0,
                  borderpad=0.4, framealpha=0.85, edgecolor="#999")

    ax.set_ylabel(f"measured sky / {name} prediction", fontsize=11)


def plot_heatmap_grid(fig, spec, df: pd.DataFrame, filters: list[str],
                      models: list[str], marker_map: dict[str, str]) -> None:
    """Pitch x roll heatmaps in `spec`: a row per filter; columns = median
    DN/s/pix, then measured / predicted sky for each model (zodipy leaves
    F213 out, as its scatter rows do)."""
    one = df.drop_duplicates("label")
    ratios = {m: exposure_ratios(df, m) for m in models}
    cols = [("Background (DN/s/pix)", "DN/s/pix")] + \
        [(f"Measured / {PREDICTIONS[m][1]}", f"sky / {PREDICTIONS[m][1]}")
         for m in models]
    sub = spec.subgridspec(len(filters), len(cols), wspace=0.22, hspace=0.35)
    for i, filt in enumerate(filters):
        for j, (title, cb_label) in enumerate(cols):
            ax = fig.add_subplot(sub[i, j])
            if j == 0:
                d = one[one["filter"] == filt]
                vals = d["bkg_location"]
            else:
                m = models[j - 1]
                d = ratios[m][ratios[m]["filter"] == filt]
                if m == "zodi" and filt.lower() == "f213":
                    d = d.iloc[:0]
                vals = d["ratio"]
            plot_attitude_heatmap(ax, d["pitch_deg"], d["roll_deg"], vals,
                                  d["program"], marker_map, cb_label)
            ax.tick_params(labelsize=8)
            if i == 0:
                ax.set_title(f"{title}: median per 1° pitch x roll cell",
                             fontsize=10, pad=6)
            if i == len(filters) - 1:
                ax.set_xlabel("Pitch angle (deg)", fontsize=9)
            if j == 0:
                ax.set_ylabel(f"{filt.upper()}\nroll (deg)", fontsize=9)


def build_figure(
    df: pd.DataFrame,
    outpath: Path,
    programs: list[str],
    filter_order: list[str] = ROMAN_FILTER_ORDER,
    log_y: bool = False,
) -> None:
    """Build and save the two-panel figure.

    Layout: main scatter | roll diagnostic

    Encoding: filter → color, program → shape. Roll shown only in right panel.
    Per-SCA aggregation is performed at load time using biweight location.
    """
    if df.empty:
        logger.warning("Empty DataFrame; skipping figure generation")
        return

    marker_map = assign_program_markers(programs)

    # DN/s/pix pitch + roll on top (original view); then one row per MJy/sr
    # prediction roman-phot wrote (zodipy zodi, rbt total sky): measured /
    # predicted vs pitch + roll.
    models = [m for m in PREDICTIONS if has_prediction(df, m)]
    nrows = 1 + len(models)
    fig = plt.figure(figsize=(14, 6 * nrows))
    fig.patch.set_facecolor("#f8f8f8")

    gs = fig.add_gridspec(
        nrows, 2,
        width_ratios=[2.5, 1.3],
        wspace=0.12,
        hspace=0.28,
    )

    ax_main = fig.add_subplot(gs[0, 0])
    ax_roll = fig.add_subplot(gs[0, 1], sharey=ax_main)
    axes = [ax_main, ax_roll]
    ratio_axes = []
    for i, model in enumerate(models, start=1):
        ax_p = fig.add_subplot(gs[i, 0], sharex=ax_main)
        ax_r = fig.add_subplot(gs[i, 1], sharex=ax_roll, sharey=ax_p)
        ratio_axes.append((model, ax_p, ax_r))
        axes += [ax_p, ax_r]

    for ax in axes:
        style_axes(ax)

    # Plot data
    plot_pitch_scatter(df, ax_main, marker_map, filter_order, log_y)
    plot_roll_diagnostic(df, ax_roll, marker_map, filter_order, log_y)
    for model, ax_p, ax_r in ratio_axes:
        plot_mjysr_ratio(df, ax_p, marker_map, "pitch_deg", model=model,
                         filter_order=filter_order)
        plot_mjysr_ratio(df, ax_r, marker_map, "roll_deg", model=model,
                         filter_order=filter_order)
        ax_p.set_xlabel("Pitch angle (deg)", fontsize=12)
        ax_r.set_xlabel("Roll angle (deg)", fontsize=12)
        ax_r.set_ylabel("")
        ax_r.tick_params(labelleft=True)
        ax_p.set_title(PREDICTIONS[model][2], fontsize=12, pad=6)

    # Format y-axis: use decimal notation instead of scientific (especially for log scale)
    for ax in [ax_main, ax_roll]:
        ax.yaxis.set_major_formatter(ScalarFormatter())
        ax.yaxis.set_minor_formatter(ScalarFormatter())

    # Add program-agnostic title
    ax_main.set_title(
        f"Background vs. pitch angle — programs {', '.join(sorted(programs))}",
        fontsize=13,
        pad=6
    )

    # Set axis labels
    ax_main.set_xlabel("Pitch angle (deg)", fontsize=12)
    ax_main.set_ylabel("Median background across SCAs (DN/s/pix)", fontsize=12)

    ax_roll.set_xlabel("Roll angle (deg)", fontsize=12)
    ax_roll.set_ylabel("")  # no duplicate y-label; share via sharey
    ax_roll.tick_params(labelleft=True)  # show y-tick labels for readability

    # Build legend entries
    filter_handles = []
    for filt in filter_order:
        if filt in df["filter"].values:
            color = filter_to_color(filt)
            h = mlines.Line2D(
                [], [],
                marker="o",
                linestyle="None",
                markersize=7,
                color=color,
                markeredgecolor="k",
                markeredgewidth=0.5,
                label=filt.upper(),
            )
            filter_handles.append(h)

    program_handles = []
    for prog in sorted(programs):
        if prog in df["program"].values:
            marker = program_marker(prog, marker_map)
            h = mlines.Line2D(
                [], [],
                marker=marker,
                linestyle="None",
                markersize=7,
                color="gray",
                markeredgecolor="k",
                markeredgewidth=0.5,
                label=f"Program {prog}",
            )
            program_handles.append(h)

    # Place legends in right margin
    fig.legend(
        handles=program_handles,
        loc="upper right",
        bbox_to_anchor=(0.99, 0.95),
        title="Program",
        fontsize=9,
        title_fontsize=10,
        frameon=True,
        framealpha=0.95,
    )

    fig.legend(
        handles=filter_handles,
        loc="upper right",
        bbox_to_anchor=(0.99, 0.58),
        title="Filter",
        fontsize=9,
        title_fontsize=10,
        frameon=True,
        framealpha=0.95,
    )


    fig.subplots_adjust(right=0.86)

    # Save
    outpath.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(outpath, dpi=150, bbox_inches="tight")
    logger.info(f"Saved figure: {outpath}")
    plt.close(fig)

    build_heatmap_figure(df, outpath.with_name(outpath.stem + "_heatmaps.png"),
                         models, marker_map, program_handles, filter_order)


def build_heatmap_figure(df: pd.DataFrame, outpath: Path, models: list[str],
                         marker_map: dict[str, str], program_handles: list,
                         filter_order: list[str] = ROMAN_FILTER_ORDER) -> None:
    """Pitch x roll heatmaps (a row per filter; DN/s/pix, then measured /
    each prediction), laid out like roman-sky's sky_pitch_roll.png."""
    filters = [f for f in filter_order if f in df["filter"].values] \
        + [f for f in df["filter"].unique() if f not in filter_order]
    height = 2.6 * len(filters) + 0.8
    fig = plt.figure(figsize=(5 * (1 + len(models)), height))
    fig.patch.set_facecolor("#f8f8f8")
    plot_heatmap_grid(fig, fig.add_gridspec(1, 1, top=1 - 0.6 / height)[0],
                      df, filters, models, marker_map)
    fig.legend(handles=program_handles, loc="upper left",
               bbox_to_anchor=(0.91, 1 - 0.6 / height), title="Program",
               fontsize=9, title_fontsize=10, frameon=True, framealpha=0.95)
    fig.suptitle("WFI background vs. attitude, per filter "
                 "(dash-dot box: |pitch| ≤ 36°, |roll| ≤ 15°)",
                 fontsize=12, y=0.995)
    fig.savefig(outpath, dpi=150, bbox_inches="tight")
    logger.info(f"Saved figure: {outpath}")
    plt.close(fig)


# ────────────────────────────────────────────────────────────────────────────
# Main
# ────────────────────────────────────────────────────────────────────────────

@roman_cmdlog.logged('roman-background')
def main(argv: Optional[list[str]] = None) -> None:
    """Main entry point."""
    parser = argparse.ArgumentParser(
        prog="roman-background",
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--programs",
        nargs="+",
        default=["01020", "01022", "01043", "01062", "01087", "01086", "01084"],
        help="Program IDs to load (folder names under --base-path); "
             "'all' = every program folder there",
    )
    parser.add_argument(
        "--base-path",
        type=Path,
        default=Path(os.environ.get("ROMAN_PHOT_OUTPUT_ROOT", ".")),
        help="Base path containing program subdirectories",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path(os.environ.get("ROMAN_PHOT_OUTPUT_ROOT", "."))
        / "analysis" / "backgrounds" / "wfi_bkg_vs_pitch.png",
        help="Output PNG path (the heatmaps go next to it, *_heatmaps.png)",
    )
    parser.add_argument(
        "--data",
        type=Path,
        default=None,
        help="CSV path for the plotted per-SCA rows "
             "(default: the --output path with a .csv suffix)",
    )
    parser.add_argument(
        "--cache",
        type=Path,
        default=None,
        help="Parquet cache of every exposure read so far, so the next run "
             "reads only new or changed ones (default: next to the --data "
             "CSV, <name>_cache.parquet)",
    )
    parser.add_argument(
        "--refresh",
        action="store_true",
        help="Ignore the cache and re-read every exposure",
    )
    parser.add_argument(
        "--replot",
        action="store_true",
        help="Redraw the PNGs and CSV even when no exposure is new or changed",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Only report which exposures are new, changed or removed since "
             "the cache; read and write nothing",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=8,
        help="Threads for file checks and reading new exposures (default 8; "
             "S3 mounts are latency-bound)",
    )
    parser.add_argument(
        "--linear-y",
        action="store_true",
        help="Use linear scale for background axis (default: log)",
    )
    parser.add_argument(
        "--visits-csv",
        type=Path,
        default=None,
        help="Also write every exposure's per-SCA rows (background, zodi, RBT, ePSF) "
             "to this CSV, before pointing deduplication. Then stop: no plots, "
             "no data CSV",
    )

    args = parser.parse_args(argv)
    programs = resolve_programs(args.programs, args.base_path)
    data_path = args.data or args.output.with_suffix(".csv")
    cache_path = args.cache or data_path.with_name(data_path.stem + "_cache.parquet")
    heatmap_path = args.output.with_name(args.output.stem + "_heatmaps.png")

    if args.refresh:
        cache, attrs = None, {}
    else:
        cache, attrs = read_cache(cache_path, args.base_path)

    if args.dry_run:
        # File checks only: what a run would read.
        inputs, scanned = scan_inputs(programs, args.base_path, args.workers)
        cached = {} if cache is None or cache.empty else dict(
            zip(cache["source"], cache["fingerprint"]))
        failed = attrs.get("failed", {})
        print("\nDry run (nothing read or written):")
        for prog in scanned:
            mine = [(src, fp) for p, _, src, fp in inputs if p == prog]
            srcs = {src for src, _ in mine}
            new = sum(src not in cached and failed.get(src) != fp for src, fp in mine)
            chg = sum(src in cached and cached[src] != fp for src, fp in mine)
            gone = sum(src.split("/", 1)[0] == prog and src not in srcs
                       for src in cached)
            print(f"  {prog}: {len(mine)} exposures on disk "
                  f"({new} to read, {chg} changed, {gone} removed)")
        return

    df, new_cache, failed, report = update_observations(
        programs, args.base_path, cache, attrs.get("failed"),
        workers=args.workers)
    n_changes = sum(r["new"] + r["changed"] + r["removed"] for r in report.values())
    print("\nExposures since the last run:\n" + format_report(report), flush=True)

    if args.visits_csv is not None and not df.empty:
        # Every exposure, per SCA, before deduplication; the cache is still updated.
        visits = df.copy()
        visits.insert(0, "visit_id", visits["label"].str.slice(0, 19))
        visits.to_csv(args.visits_csv, index=False, float_format="%.6g")
        print(f"Wrote {len(visits)} per-SCA rows for every exposure: {args.visits_csv}")
        write_cache(new_cache, cache_path, {"base_path": os.path.abspath(args.base_path),
                                            "failed": failed})
        return

    # What the outputs were drawn from: the same programs and options, and
    # nothing new -> they are already up to date.
    state = {"programs": sorted(programs), "output": str(args.output),
             "data": str(data_path), "linear_y": bool(args.linear_y)}
    up_to_date = (cache is not None and n_changes == 0
                  and attrs.get("outputs") == state
                  and all(p.exists() for p in (args.output, heatmap_path, data_path)))
    cache_attrs = {"base_path": os.path.abspath(args.base_path), "failed": failed}
    if up_to_date and not args.replot:
        if failed != attrs.get("failed", {}):
            write_cache(new_cache, cache_path, {**cache_attrs, "outputs": state})
        print(f"\nNothing new since the last run; outputs unchanged:\n"
              f"  {args.output}\n  {data_path}\n(--replot redraws them anyway)")
        return

    if not df.empty:
        # Deduplicate by pointing, keeping last exposure
        df = deduplicate_pointings(df, policy="last")
        logger.info(f"After deduplication: {len(df)} rows")

        # Per-program summary
        for prog in sorted(df["program"].unique()):
            n_exp = df[df["program"] == prog]["label"].nunique()
            n_filt = df[df["program"] == prog]["filter"].nunique()
            logger.info(f"Program {prog}: {n_exp} exposures across {n_filt} filters")

    # Build figure (log-y by default)
    build_figure(
        df,
        args.output,
        programs=programs,
        filter_order=ROMAN_FILTER_ORDER,
        log_y=not args.linear_y,
    )

    # Machine-readable copy of the same rows the figure is drawn from
    if df.empty:
        logger.warning("Empty DataFrame; no data CSV written")
    else:
        data_path.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(data_path, index=False, float_format="%.6g")
        logger.info(f"Saved data: {data_path} ({len(df)} rows)")

    # Every exposure read so far (not deduplicated), for the next run.
    cached = write_cache(new_cache, cache_path,
                         {**cache_attrs, "outputs": state if not df.empty else None})

    print(
        f"\nDone. Figure saved to:\n  {args.output}\n  {heatmap_path}\n"
        f"Data saved to:\n  {data_path}\n"
        + (f"Data cached to:\n  {cache_path}" if cached else "Cache not written")
    )


if __name__ == "__main__":
    main()
