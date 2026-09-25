#!/usr/bin/env python3
"""Plot mean background level vs pitch angle for Roman WFI observations.

This script loads background measurements from specified programs (default:
01020, 01022, 01043), aggregates them into a long-format DataFrame, and produces
a three-panel visualization with roll-angle encoding:

  - Main panel: mean_bkg vs pitch, colored by roll (diverging from -15 to +15°)
  - Right panel: mean_bkg vs roll, one series per filter
  - Bottom panel: per-SCA bkg vs pitch, same roll encoding as main

Input directory layout:
  /path/to/program/LABEL_FILTER/LABEL_metadata.csv
  /path/to/program/LABEL_FILTER/LABEL_mosaic_data.npz

Output: PNG file with three-panel gridspec figure.

Key assumptions:
  - Metadata CSV contains 'pitch_deg' and 'roll_deg' columns (first row used)
  - NPZ files contain 'bkg_fit_NN' arrays for SCA indices 1..18
  - All roll values (-15° to +15°) are retained; no filtering at load time
  - Programs are specified via CLI; base path configurable

NOTE: When adding a new program, pass --refresh on the first run to rebuild
the cache with data from the new program.
"""

import argparse
import logging
import warnings
from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import matplotlib.lines as mlines
from matplotlib.colors import TwoSlopeNorm
from matplotlib.legend import Legend
from astropy.stats import biweight_location, biweight_scale

# ────────────────────────────────────────────────────────────────────────────
# Constants
# ────────────────────────────────────────────────────────────────────────────

N_SCA = 18
NPZ_BKG_PREFIX = "bkg_fit_"
METADATA_SUFFIX = "_metadata.csv"
MOSAIC_SUFFIX = "_mosaic_data.npz"
CACHE_SCHEMA_VERSION = 2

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
    """Recursively find all *_metadata.csv files under base_path."""
    return sorted(base_path.glob("*_*/*_metadata.csv"))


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
    except Exception as e:
        warnings.warn(f"Failed to read metadata {meta_path}: {e}")
        return None

    # Extract label and filter from directory structure
    # e.g., /path/to/LABEL_FILTER/LABEL_metadata.csv
    dirpath = meta_path.parent
    # Remove "_metadata.csv" suffix properly
    label = meta_path.name.replace("_metadata.csv", "")
    filter_dir = dirpath.name
    filter_name = filter_dir.rsplit("_", 1)[-1]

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
        npz = np.load(npz_path)
    except Exception as e:
        warnings.warn(f"Failed to load NPZ {npz_path}: {e}")
        return None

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
        if key not in npz:
            rows.append({
                "program": str(meta_path.parent.parent.name),
                "label": label,
                "filter": filter_name,
                "pitch_deg": pitch,
                "roll_deg": roll,
                "exposure_idx": exposure_idx,
                "pointing_key": pointing_key,
                "sca": sca_idx,
                "bkg": np.nan,
                "bkg_scale": np.nan,
                "bkg_location": np.nan,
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
            "program": str(meta_path.parent.parent.name),
            "label": label,
            "filter": filter_name,
            "pitch_deg": pitch,
            "roll_deg": roll,
            "exposure_idx": exposure_idx,
            "pointing_key": pointing_key,
            "sca": sca_idx,
            "bkg": sca_value,
            "bkg_scale": sca_scatter,
            "bkg_location": np.nanmedian(sca_biweights) if sca_biweights else np.nan,
        })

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

    if policy == "last":
        # Group by (program, filter, pointing_key) and keep max exposure_idx
        idx = df.groupby(
            ["program", "filter", "pointing_key"],
            observed=True
        )["exposure_idx"].idxmax()
        return df.loc[idx].reset_index(drop=True)

    elif policy == "first":
        idx = df.groupby(
            ["program", "filter", "pointing_key"],
            observed=True
        )["exposure_idx"].idxmin()
        return df.loc[idx].reset_index(drop=True)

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


def plot_sca_spread(
    df: pd.DataFrame,
    ax: plt.Axes,
    marker_map: dict[str, str],
    filter_order: list[str] = ROMAN_FILTER_ORDER,
    log_y: bool = False,
) -> None:
    """Plot per-SCA background with biweight scale as error bars.

    For each (program, filter, pitch, roll), show the per-SCA biweight
    location with ±1 biweight scale error bars. This is more statistically
    meaningful than min-max and always renders visible.
    """
    if df.empty:
        return

    # Filter to rows with valid SCA
    df_sca = df[(df["sca"] >= 1) & (df["sca"] <= N_SCA)].copy()

    if df_sca.empty:
        return

    filters_in_data = df_sca["filter"].unique()
    filters_in_data = [
        f for f in filter_order if f in filters_in_data
    ] + [f for f in filters_in_data if f not in filter_order]

    # Group by (program, filter, pitch, roll) and plot with error bars
    for prog in sorted(df_sca["program"].unique()):
        for filt in filters_in_data:
            for pitch in df_sca["pitch_deg"].unique():
                for roll in df_sca["roll_deg"].unique():
                    group = df_sca[
                        (df_sca["program"] == prog)
                        & (df_sca["filter"] == filt)
                        & (df_sca["pitch_deg"] == pitch)
                        & (df_sca["roll_deg"] == roll)
                    ]

                    if group.empty or group["bkg"].isna().all():
                        continue

                    # Use biweight-based values
                    bkg_vals = group["bkg"].dropna()
                    bkg_scales = group["bkg_scale"].dropna()

                    if bkg_vals.empty:
                        continue

                    bkg_med = bkg_vals.median()
                    bkg_scale_med = bkg_scales.median() if not bkg_scales.empty else 0

                    color = filter_to_color(filt)
                    marker = program_marker(prog, marker_map)

                    # Plot with error bars (±1 biweight scale)
                    ax.errorbar(
                        pitch,
                        bkg_med,
                        yerr=bkg_scale_med,
                        fmt=marker,
                        color=color,
                        markeredgecolor="k",
                        markeredgewidth=0.4,
                        markersize=6,
                        linewidth=1.2,
                        capsize=2,
                        alpha=0.8,
                        zorder=3,
                    )

                    logger.debug(
                        f"{prog}/{filt}/{pitch:.1f}/{roll:.1f}: "
                        f"bkg={bkg_med:.4f} ± {bkg_scale_med:.4f}"
                    )

    ax.set_xlabel("Pitch angle (deg)", fontsize=12)
    ax.set_ylabel("Per-SCA background (DN/s/pix)", fontsize=11)

    if log_y:
        ax.set_yscale("log")


def build_figure(
    df: pd.DataFrame,
    outpath: Path,
    programs: list[str],
    filter_order: list[str] = ROMAN_FILTER_ORDER,
    log_y: bool = False,
) -> None:
    """Build and save the three-panel figure.

    Layout: main scatter | roll diagnostic
            SCA spread (spans width)

    Encoding: filter → color, program → shape. Roll shown only in right panel.
    """
    if df.empty:
        logger.warning("Empty DataFrame; skipping figure generation")
        return

    marker_map = assign_program_markers(programs)

    # Create gridspec: main | roll_diag
    #                  sca_spread (full width)
    fig = plt.figure(figsize=(14, 10))
    fig.patch.set_facecolor("#f8f8f8")

    gs = fig.add_gridspec(
        2, 2,
        width_ratios=[2.5, 1.3],
        height_ratios=[1, 1],
        hspace=0.28,
        wspace=0.05
    )

    ax_main = fig.add_subplot(gs[0, 0])
    ax_roll = fig.add_subplot(gs[0, 1], sharey=ax_main)
    ax_sca = fig.add_subplot(gs[1, :], sharex=ax_main)

    # Style all axes
    for ax in [ax_main, ax_roll, ax_sca]:
        style_axes(ax)

    # Plot data
    plot_pitch_scatter(df, ax_main, marker_map, filter_order, log_y)
    plot_roll_diagnostic(df, ax_roll, marker_map, filter_order, log_y)
    plot_sca_spread(df, ax_sca, marker_map, filter_order, log_y)

    # Add program-agnostic title
    ax_main.set_title(
        f"Background vs. pitch angle — programs {', '.join(sorted(programs))}",
        fontsize=13,
        pad=10
    )

    # Suppress y-labels on roll diagnostic to avoid duplication
    ax_roll.set_ylabel("")
    ax_roll.yaxis.set_visible(False)

    # Suppress x-labels on main to avoid collision
    ax_main.tick_params(labelbottom=False)

    # Add x-label only to bottom panel
    ax_sca.set_xlabel("Pitch angle (deg)", fontsize=12)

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

    # Place legends in right margin (adjusted for 3+ programs)
    fig.legend(
        handles=program_handles,
        loc="upper right",
        bbox_to_anchor=(0.99, 0.94),
        title="Program",
        fontsize=9,
        title_fontsize=10,
        frameon=True,
        framealpha=0.95,
    )

    fig.legend(
        handles=filter_handles,
        loc="center right",
        bbox_to_anchor=(0.99, 0.50),
        title="Filter",
        fontsize=9,
        title_fontsize=10,
        frameon=True,
        framealpha=0.95,
    )

    # Add annotations
    ax_sca.text(
        0.01,
        0.97,
        "Error bars: ±1 biweight scale per SCA",
        transform=ax_sca.transAxes,
        fontsize=8,
        verticalalignment="top",
        bbox=dict(boxstyle="round", facecolor="white", alpha=0.7),
    )

    ax_main.text(
        0.02,
        0.02,
        "Background: biweight location (per SCA), median (across SCAs)",
        transform=ax_main.transAxes,
        fontsize=7,
        alpha=0.6,
    )

    fig.subplots_adjust(right=0.86)

    # Save
    outpath.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(outpath, dpi=150, bbox_inches="tight")
    logger.info(f"Saved figure: {outpath}")
    plt.close(fig)


# ────────────────────────────────────────────────────────────────────────────
# Main
# ────────────────────────────────────────────────────────────────────────────

def main() -> None:
    """Main entry point."""
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--programs",
        nargs="+",
        default=["01020", "01022", "01043"],
        help="Program IDs to load (default: 01020 01022 01043)",
    )
    parser.add_argument(
        "--base-path",
        type=Path,
        default=Path("/mnt/roman-science-east-2/mrizzo/outputs"),
        help="Base path containing program subdirectories",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path(
            "/mnt/roman-science-east-2/mrizzo/wfi_bkg_vs_pitch.png"
        ),
        help="Output PNG path",
    )
    parser.add_argument(
        "--cache",
        type=Path,
        default=Path("bkg_cache.parquet"),
        help="Parquet cache file for loaded data",
    )
    parser.add_argument(
        "--refresh",
        action="store_true",
        help="Force reload from disk, ignore cache",
    )
    parser.add_argument(
        "--linear-y",
        action="store_true",
        help="Use linear scale for background axis (default: log)",
    )

    args = parser.parse_args()

    # Load or retrieve from cache
    if args.cache.exists() and not args.refresh:
        logger.info(f"Loading from cache: {args.cache}")
        try:
            df = pd.read_parquet(args.cache)
            # Check schema version
            cached_schema = df.attrs.get("schema_version", 1)
            if cached_schema != CACHE_SCHEMA_VERSION:
                logger.warning(
                    f"Cache schema version mismatch "
                    f"(cached: {cached_schema}, current: {CACHE_SCHEMA_VERSION}); "
                    f"reloading from disk"
                )
                df = load_all_observations(args.programs, args.base_path)
        except Exception as e:
            logger.warning(f"Cache read failed: {e}; reloading from disk")
            df = load_all_observations(args.programs, args.base_path)
    else:
        df = load_all_observations(args.programs, args.base_path)

    if not df.empty:
        # Deduplicate by pointing, keeping last exposure
        df = deduplicate_pointings(df, policy="last")
        logger.info(f"After deduplication: {len(df)} rows")

        # Per-program summary
        for prog in sorted(df["program"].unique()):
            n_exp = df[df["program"] == prog]["label"].nunique()
            n_filt = df[df["program"] == prog]["filter"].nunique()
            logger.info(f"Program {prog}: {n_exp} exposures across {n_filt} filters")

        # Save to cache with schema version
        df.attrs["schema_version"] = CACHE_SCHEMA_VERSION
        df.to_parquet(args.cache)
        logger.info(f"Cached to: {args.cache}")

    # Build figure (log-y by default)
    build_figure(
        df,
        args.output,
        programs=args.programs,
        filter_order=ROMAN_FILTER_ORDER,
        log_y=not args.linear_y,
    )

    print(
        f"\nDone. Figure saved to:\n  {args.output}\n"
        f"Data cached to:\n  {args.cache}"
    )


if __name__ == "__main__":
    main()
