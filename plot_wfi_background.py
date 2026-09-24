#!/usr/bin/env python3
"""Plot mean background level vs pitch angle for Roman WFI observations.

This script loads background measurements from programs 01020 and 01022,
aggregates them into a long-format DataFrame, and produces a three-panel
visualization with roll-angle encoding:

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

# ────────────────────────────────────────────────────────────────────────────
# Constants
# ────────────────────────────────────────────────────────────────────────────

N_SCA = 18
NPZ_BKG_PREFIX = "bkg_fit_"
METADATA_SUFFIX = "_metadata.csv"
MOSAIC_SUFFIX = "_mosaic_data.npz"

# Suffixes that are NOT science filters (prism is now a filter, so removed)
NON_SCIENCE_SUFFIXES = frozenset({"background", "image", "postage-stamp"})

# Canonical wavelength-ordered list of Roman WFI filters
ROMAN_FILTER_ORDER = [
    "f062", "f087", "f106", "f129", "f146",
    "f158", "f184", "f213", "grism", "prism"
]

# Program metadata: edge color for marker edges (program identity)
PROGRAM_COLORS = {
    "01022": {"edge": "#1a4f7a"},
    "01020": {"edge": "#5a005a"},
}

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

    # Extract per-SCA backgrounds
    bkg_arrays = [npz[k] for k in npz.keys()
                  if k.startswith(NPZ_BKG_PREFIX)]
    if not bkg_arrays:
        warnings.warn(f"No background arrays in {npz_path}")
        return None

    mean_bkg = float(
        np.nanmean(np.concatenate([a.ravel() for a in bkg_arrays]))
    )

    rows = []
    for sca_idx in range(1, n_sca + 1):
        key = f"{NPZ_BKG_PREFIX}{sca_idx:02d}"
        if key in npz:
            sca_mean = float(np.nanmean(npz[key]))
        else:
            sca_mean = np.nan

        rows.append({
            "program": str(meta_path.parent.parent.name),
            "label": label,
            "filter": filter_name,
            "pitch_deg": pitch,
            "roll_deg": roll,
            "exposure_idx": exposure_idx,
            "pointing_key": pointing_key,
            "sca": sca_idx,
            "bkg": sca_mean,
            "mean_bkg": mean_bkg,
        })

    return rows


def load_all_observations(
    programs: list[str],
    base_path: Path,
    n_sca: int = N_SCA
) -> pd.DataFrame:
    """Load all observations across programs into a single long-format
    DataFrame.

    Columns:
        program, label, filter, pitch_deg, roll_deg, exposure_idx,
        pointing_key, sca, bkg, mean_bkg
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

def roll_marker(roll: float, deadband: float) -> str:
    """Return marker shape encoding roll sign with given deadband around zero.

    Returns "v" (down triangle) for roll < -deadband, "^" (up triangle) for
    roll > +deadband, "o" (circle) for |roll| <= deadband.
    """
    if roll < -deadband:
        return "v"
    elif roll > deadband:
        return "^"
    else:
        return "o"


def filter_to_color(
    filter_name: str,
    filter_order: list[str],
    cmap_name: str = "turbo"
) -> tuple[float, float, float, float]:
    """Map filter name to RGBA color based on position in filter_order.

    Filters not in the order list are appended at the end (gray).
    """
    cmap = plt.get_cmap(cmap_name)
    try:
        idx = filter_order.index(filter_name)
        normalized_idx = idx / max(len(filter_order) - 1, 1)
        return cmap(normalized_idx)
    except ValueError:
        warnings.warn(f"Filter {filter_name} not in canonical order")
        return (0.5, 0.5, 0.5, 1.0)  # gray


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
    roll_norm: TwoSlopeNorm,
    roll_cmap: str = "coolwarm",
    roll_deadband: float = 5.0,
    log_y: bool = False,
) -> None:
    """Plot mean_bkg vs pitch, colored by roll, shaped by roll sign.

    Also overlay filter-identity rings using different marker sizes.
    """
    if df.empty:
        return

    cmap = plt.get_cmap(roll_cmap)

    # Layer 1: all observations colored by roll
    markers_for_plot = df["roll_deg"].apply(
        lambda r: roll_marker(r, roll_deadband)
    )

    for marker_val in ["o", "^", "v"]:
        mask = markers_for_plot == marker_val
        sub = df[mask]
        if sub.empty:
            continue

        scatter = ax.scatter(
            sub["pitch_deg"],
            sub["mean_bkg"],
            c=sub["roll_deg"],
            cmap=cmap,
            norm=roll_norm,
            s=60,
            marker=marker_val,
            edgecolors="k",
            linewidths=0.5,
            alpha=0.8,
            zorder=3,
        )

    ax.set_xlabel("Pitch angle (deg)", fontsize=12)
    ax.set_ylabel("Mean background (DN/s/pix)", fontsize=11)
    ax.set_title(
        "Background vs. pitch angle — programs 01020 & 01022",
        fontsize=13,
        pad=10
    )

    if log_y:
        ax.set_yscale("log")

    # Roll direction legend
    roll_entries = [
        {"label": "Roll < −5°", "marker": "v", "color": "gray"},
        {"label": "|Roll| ≤ 5°", "marker": "o", "color": "gray"},
        {"label": "Roll > +5°", "marker": "^", "color": "gray"},
    ]
    roll_leg = ax.legend(
        handles=make_marker_legend(roll_entries),
        title="Roll",
        fontsize=8,
        title_fontsize=9,
        loc="upper left",
        framealpha=0.9,
    )
    ax.add_artist(roll_leg)


def plot_roll_diagnostic(
    df: pd.DataFrame,
    ax: plt.Axes,
    filter_order: list[str] = ROMAN_FILTER_ORDER,
    log_y: bool = False,
) -> None:
    """Plot mean_bkg vs roll_deg, one color per filter."""
    if df.empty:
        return

    filters_in_data = df["filter"].unique()
    filters_in_data = [
        f for f in filter_order if f in filters_in_data
    ] + [f for f in filters_in_data if f not in filter_order]

    for filt in filters_in_data:
        sub = df[df["filter"] == filt]
        if sub.empty:
            continue

        color = filter_to_color(filt, filter_order)
        ax.scatter(
            sub["roll_deg"],
            sub["mean_bkg"],
            c=[color],
            s=50,
            marker="o",
            alpha=0.7,
            edgecolors="k",
            linewidths=0.4,
            label=filt.upper(),
            zorder=3,
        )

    ax.set_xlabel("Roll angle (deg)", fontsize=11)
    ax.set_ylabel("Mean background (DN/s/pix)", fontsize=11)

    if log_y:
        ax.set_yscale("log")

    ax.legend(fontsize=8, loc="best", framealpha=0.9)


def plot_per_sca(
    df: pd.DataFrame,
    ax: plt.Axes,
    roll_norm: TwoSlopeNorm,
    roll_cmap: str = "coolwarm",
    roll_deadband: float = 5.0,
    log_y: bool = False,
) -> None:
    """Plot per-SCA bkg vs pitch, colored by roll, shaped by roll sign."""
    if df.empty:
        return

    # Filter to rows with valid SCA (exclude exposure-level rows if present)
    df_sca = df[(df["sca"] >= 1) & (df["sca"] <= N_SCA)].copy()

    if df_sca.empty:
        return

    cmap = plt.get_cmap(roll_cmap)

    # Layer 1: all SCA measurements colored by roll
    markers_for_plot = df_sca["roll_deg"].apply(
        lambda r: roll_marker(r, roll_deadband)
    )

    for marker_val in ["o", "^", "v"]:
        mask = markers_for_plot == marker_val
        sub = df_sca[mask]
        if sub.empty:
            continue

        scatter = ax.scatter(
            sub["pitch_deg"],
            sub["bkg"],
            c=sub["roll_deg"],
            cmap=cmap,
            norm=roll_norm,
            s=25,
            marker=marker_val,
            alpha=0.7,
            edgecolors="none",
            zorder=3,
        )

    ax.set_xlabel("Pitch angle (deg)", fontsize=12)
    ax.set_ylabel("Per-SCA background (DN/s/pix)", fontsize=11)

    if log_y:
        ax.set_yscale("log")


def build_figure(
    df: pd.DataFrame,
    outpath: Path,
    log_y: bool = False,
    roll_max: float = 15.0,
    roll_deadband: float = 5.0,
) -> None:
    """Build and save the three-panel figure."""
    if df.empty:
        logger.warning("Empty DataFrame; skipping figure generation")
        return

    # Prepare roll normalization
    roll_norm = TwoSlopeNorm(vmin=-roll_max, vcenter=0.0, vmax=roll_max)
    roll_cmap = "coolwarm"

    # Create gridspec: main | roll_diag
    #                  per_sca
    fig = plt.figure(figsize=(14, 10))
    fig.patch.set_facecolor("#f8f8f8")

    gs = fig.add_gridspec(
        2, 2,
        width_ratios=[3, 1],
        height_ratios=[1, 1],
        hspace=0.10,
        wspace=0.05
    )

    ax_main = fig.add_subplot(gs[0, 0])
    ax_roll = fig.add_subplot(gs[0, 1], sharey=ax_main)
    ax_sca = fig.add_subplot(gs[1, :], sharex=ax_main)

    # Style all axes
    for ax in [ax_main, ax_roll, ax_sca]:
        style_axes(ax)

    # Plot data
    plot_pitch_scatter(
        df, ax_main, roll_norm, roll_cmap, roll_deadband, log_y
    )
    plot_roll_diagnostic(df, ax_roll, log_y=log_y)
    plot_per_sca(df, ax_sca, roll_norm, roll_cmap, roll_deadband, log_y)

    # Suppress y-labels on roll diagnostic to avoid duplication
    ax_roll.set_ylabel("")
    ax_roll.yaxis.set_visible(False)

    # Shared colorbar for roll across top two panels
    sm = plt.cm.ScalarMappable(cmap=roll_cmap, norm=roll_norm)
    sm.set_array([])
    cbar = fig.colorbar(
        sm,
        ax=[ax_main, ax_roll, ax_sca],
        orientation="vertical",
        pad=0.02,
        shrink=0.6,
        label="Roll angle (deg)",
    )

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
        default=["01020", "01022"],
        help="Program IDs to load (default: 01020 01022)",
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
        "--log-y",
        action="store_true",
        help="Use log scale for background axis",
    )
    parser.add_argument(
        "--roll-max",
        type=float,
        default=15.0,
        help="Colorbar limit for roll angle (deg)",
    )
    parser.add_argument(
        "--roll-deadband",
        type=float,
        default=5.0,
        help="±deg dead-band for 'near-zero' roll marker",
    )

    args = parser.parse_args()

    # Load or retrieve from cache
    if args.cache.exists() and not args.refresh:
        logger.info(f"Loading from cache: {args.cache}")
        try:
            df = pd.read_parquet(args.cache)
        except Exception as e:
            logger.warning(f"Cache read failed: {e}; reloading from disk")
            df = load_all_observations(args.programs, args.base_path)
    else:
        df = load_all_observations(args.programs, args.base_path)

    if not df.empty:
        # Deduplicate by pointing, keeping last exposure
        df = deduplicate_pointings(df, policy="last")
        logger.info(f"After deduplication: {len(df)} rows")

        # Save to cache
        df.to_parquet(args.cache)
        logger.info(f"Cached to: {args.cache}")

    # Build figure
    build_figure(
        df,
        args.output,
        log_y=args.log_y,
        roll_max=args.roll_max,
        roll_deadband=args.roll_deadband,
    )

    print(
        f"\nDone. Figure saved to:\n  {args.output}\n"
        f"Data cached to:\n  {args.cache}"
    )


if __name__ == "__main__":
    main()
