#!/usr/bin/env python3
"""
Visualize the per-filter aggregated roman-phot summary (e.g. execution plan 3).

Reads the *_by_filter.csv produced by the aggregation script and generates a
QA dashboard, ordering filters by wavelength.

Usage:
    python plot_filter_summary.py plan3_summary_by_filter.csv
    python plot_filter_summary.py plan3_summary_by_filter.csv -o plan3_dashboard.png
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# Roman WFI filters ordered by pivot wavelength (blue -> red).
WAVELENGTH_ORDER = ["f062", "f087", "f106", "f129", "f146", "f158", "f184", "f213"]

def build_title(program=None, obs_prefix=None):
    """Compose the dashboard title with optional program number and obs prefix."""
    base = "roman-phot per-filter summary (ordered by wavelength)"
    tags = []
    if program:
        tags.append(f"Program {program}")
    if obs_prefix:
        tags.append(f"Obs prefix {obs_prefix}")
    if tags:
        return f"{base}\n{'  |  '.join(tags)}"
    return base


def load_and_order(csv_path: Path) -> pd.DataFrame:
    df = pd.read_csv(csv_path)
    # Order by wavelength; keep only filters actually present.
    order = [f for f in WAVELENGTH_ORDER if f in set(df["filter"])]
    df["filter"] = pd.Categorical(df["filter"], categories=order, ordered=True)
    df = df.sort_values("filter").reset_index(drop=True)
    # Coerce every non-key column to numeric (empty strings -> NaN).
    for c in df.columns:
        if c != "filter":
            df[c] = pd.to_numeric(df[c], errors="coerce")
    return df


def _bar_positions(n):
    return np.arange(n)


def plot_dashboard(df, out_path, program=None, obs_prefix=None):
    filters = df["filter"].astype(str).tolist()
    x = _bar_positions(len(filters))

    fig, axes = plt.subplots(3, 3, figsize=(20, 15))
    fig.suptitle(build_title(program, obs_prefix),
                 fontsize=16, fontweight="bold")
    # ... rest of the plotting code unchanged ...
    # --- (1) PSF size metrics vs. filter -------------------------------------
    ax = axes[0, 0]
    ax.plot(x, df["fwhm_psf"], "o-", label="fwhm_psf")
    ax.plot(x, df["epsf_fwhm"], "s-", label="epsf_fwhm")
    ax.set_ylabel("FWHM (pix)")
    ax2 = ax.twinx()
    ax2.plot(x, df["epsf_ee50"], "^--", color="tab:green", label="epsf_ee50")
    ax2.plot(x, df["epsf_ee80"], "v--", color="tab:red", label="epsf_ee80")
    ax2.set_ylabel("Encircled-energy radius (pix)")
    ax.set_title("1) PSF size vs. filter")
    _xticks(ax, x, filters)
    _merge_legends(ax, ax2)

    # --- (2) Source counts (stacked bar) -------------------------------------
    ax = axes[0, 1]
    ax.bar(x, df["n_point"], label="point")
    ax.bar(x, df["n_extended"], bottom=df["n_point"], label="extended")
    bottom2 = df["n_point"].fillna(0) + df["n_extended"].fillna(0)
    ax.bar(x, df["n_artifact"], bottom=bottom2, label="artifact")
    ax.set_ylabel("count")
    ax.set_title("2) Source counts by filter")
    _xticks(ax, x, filters)
    ax.legend()

    # --- (3) Point/extended/artifact fractions (normalized) ------------------
    ax = axes[0, 2]
    tot = (df["n_point"].fillna(0) + df["n_extended"].fillna(0)
           + df["n_artifact"].fillna(0)).replace(0, np.nan)
    fp = df["n_point"] / tot
    fe = df["n_extended"] / tot
    fa = df["n_artifact"] / tot
    ax.bar(x, fp, label="point")
    ax.bar(x, fe, bottom=fp, label="extended")
    ax.bar(x, fa, bottom=fp + fe, label="artifact")
    ax.set_ylabel("fraction")
    ax.set_ylim(0, 1)
    ax.set_title("3) Source-type fractions")
    _xticks(ax, x, filters)
    ax.legend()

    # --- (4) Background level & RMS ------------------------------------------
    ax = axes[1, 0]
    ax.bar(x - 0.2, df["bkg_fit_median"], width=0.4, label="bkg_fit_median",
           color="tab:blue")
    # bkg_level has NaNs for several filters; plot where available.
    ax.bar(x + 0.2, df["bkg_level"], width=0.4, label="bkg_level",
           color="tab:orange")
    ax.set_ylabel("background level")
    ax3 = ax.twinx()
    ax3.plot(x, df["bkg_rms"], "k^--", label="bkg_rms")
    ax3.set_ylabel("bkg_rms")
    ax.set_title("4) Background level & RMS")
    _xticks(ax, x, filters)
    _merge_legends(ax, ax3)

    # --- (5) Photometric zeropoint -------------------------------------------
    ax = axes[1, 1]
    bars = ax.bar(x, df["zp_ab"], color="tab:purple")
    ax.set_ylabel("zp_ab (AB mag)")
    ax.set_ylim(df["zp_ab"].min() - 0.3, df["zp_ab"].max() + 0.3)
    ax.set_title("5) AB zeropoint by filter")
    _xticks(ax, x, filters)
    for b, v in zip(bars, df["zp_ab"]):
        if np.isfinite(v):
            ax.text(b.get_x() + b.get_width() / 2, v, f"{v:.2f}",
                    ha="center", va="bottom", fontsize=8)

    # --- (6) SNR range (min / median / max), log scale -----------------------
    ax = axes[1, 2]
    for i in range(len(x)):
        lo, md, hi = df["snr_min"].iloc[i], df["snr_median"].iloc[i], df["snr_max"].iloc[i]
        ax.plot([i, i], [lo, hi], "-", color="gray", zorder=1)
        ax.plot(i, lo, "v", color="tab:blue", zorder=2)
        ax.plot(i, hi, "^", color="tab:red", zorder=2)
        ax.plot(i, md, "o", color="black", zorder=3)
    ax.set_yscale("log")
    ax.set_ylabel("SNR (log)")
    ax.set_title("6) SNR range (▼min ●median ▲max)")
    _xticks(ax, x, filters)

    # --- (7) PSF ellipticity --------------------------------------------------
    ax = axes[2, 0]
    ax.bar(x, df["epsf_ellip"], color="tab:cyan")
    ax.set_ylabel("epsf_ellip")
    ax.set_title("7) PSF ellipticity by filter")
    _xticks(ax, x, filters)

    # --- (8) PSF / calibration star availability -----------------------------
    ax = axes[2, 1]
    w = 0.4
    ax.bar(x - w/2, df["n_psf_stars"], width=w, label="n_psf_stars")
    ax.bar(x + w/2, df["epsf_n_stars"], width=w, label="epsf_n_stars")
    ax.set_ylabel("count")
    ax.set_title("8) PSF star availability")
    _xticks(ax, x, filters)
    ax.legend()

    # --- (9) Source counts normalized per SCA --------------------------------
    ax = axes[2, 2]
    per_sca = df["n_sources"] / df["n_sca"]
    ax.bar(x, per_sca, color="tab:olive")
    ax.set_ylabel("n_sources / SCA")
    ax.set_title("9) Sources per SCA (normalized)")
    _xticks(ax, x, filters)
    for xi, v, nsca in zip(x, per_sca, df["n_sca"]):
        if np.isfinite(v):
            ax.text(xi, v, f"nSCA={int(nsca)}", ha="center", va="bottom",
                    fontsize=7, rotation=0)

    fig.tight_layout(rect=[0, 0, 1, 0.97])
    fig.savefig(out_path, dpi=150)
    print(f"Wrote dashboard -> {out_path}")


def _xticks(ax, x, labels):
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=45)
    ax.grid(True, axis="y", alpha=0.3)


def _merge_legends(ax_left, ax_right):
    h1, l1 = ax_left.get_legend_handles_labels()
    h2, l2 = ax_right.get_legend_handles_labels()
    ax_left.legend(h1 + h2, l1 + l2, fontsize=8, loc="best")


import re

def infer_program(csv_path: Path):
    """Try to find a program number (e.g. 01043) from the path or filename."""
    # Look for a 5-digit program-like token in the full path.
    m = re.search(r"(?<!\d)(\d{5})(?!\d)", str(csv_path))
    return m.group(1) if m else None


def main():
    ap = argparse.ArgumentParser(description="Plot per-filter roman-phot summary.")
    ap.add_argument("csv", type=Path, help="Per-filter summary CSV.")
    ap.add_argument("-o", "--output", type=Path, default=None,
                    help="Output image path (default: <csv stem>_dashboard.png).")
    ap.add_argument("--program", type=str, default=None,
                    help="Program number for the title (e.g. 01043). "
                         "If omitted, inferred from the CSV path if possible.")
    ap.add_argument("--obs-prefix", type=str, default=None,
                    help="Observation prefix for the title (e.g. 0104303 for "
                         "execution plan 3). Optional.")
    args = ap.parse_args()

    if not args.csv.exists():
        raise SystemExit(f"CSV not found: {args.csv}")

    program = args.program or infer_program(args.csv)

    out = args.output or args.csv.with_name(args.csv.stem + "_dashboard.png")
    df = load_and_order(args.csv)
    plot_dashboard(df, out, program=program, obs_prefix=args.obs_prefix)


if __name__ == "__main__":
    main()