#!/usr/bin/env python3
"""Plot measured background vs a predicted sky as a function of spacecraft
pitch and roll, panelled by filter. The prediction is the zodipy zodiacal
light (default) or, with ``--model rbt``, the STScI Roman Background Tool
total (zodi + galactic light + thermal).

Reads an aggregate_summaries.py CSV that includes the prediction columns
(``bkg_fit_mjysr``, ``zodi_mjysr`` / ``rbt_mjysr``) and the exposure-level
``pitch_deg`` / ``roll_deg`` columns pulled in from each exposure's
``_metadata.csv``. One point per exposure: the per-SCA rows are collapsed to
their median first, so each pitch/roll draws a single value.

Usage:
    python plot_bkg_vs_zodi.py aggregated_summary.csv
    python plot_bkg_vs_zodi.py aggregated_summary.csv --metric ratio -o out.png
    python plot_bkg_vs_zodi.py aggregated_summary.csv --metric diff
    python plot_bkg_vs_zodi.py aggregated_summary.csv --model rbt
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import roman_cmdlog

WAVELENGTH_ORDER = ["f062", "f087", "f106", "f129", "f146", "f158", "f184", "f213"]


def _num(df, col):
    return pd.to_numeric(df[col], errors="coerce") if col in df.columns else None


# --model -> (predicted column, short name for labels)
MODELS = {"zodipy": ("zodi_mjysr", "zodipy"),
          "rbt": ("rbt_mjysr", "rbt")}


def _per_exposure(df: pd.DataFrame, model: str = "zodipy") -> pd.DataFrame:
    """One row per exposure: median over SCAs of the measured and predicted
    sky, first value of pitch/roll (constant across SCAs). The prediction
    lands in `zodi_mjysr` whichever model it came from."""
    pred = MODELS[model][0]
    if "exposure_id" not in df.columns:
        raise SystemExit("CSV has no 'exposure_id' column; was it produced "
                         "by aggregate_summaries.py?")
    needed = ("bkg_fit_mjysr", pred, "pitch_deg", "roll_deg", "filter")
    missing = [c for c in needed if c not in df.columns]
    if missing:
        raise SystemExit(f"CSV missing required columns: {missing}. "
                         "Re-run aggregate_summaries.py after the zodi "
                         "commit so pitch/roll and zodi_* flow through.")
    g = df.groupby("exposure_id", dropna=False, as_index=False)
    agg = g.agg(filter=("filter", "first"),
                pitch_deg=("pitch_deg", "first"),
                roll_deg=("roll_deg", "first"),
                bkg_fit_mjysr=("bkg_fit_mjysr", "median"),
                zodi_mjysr=(pred, "median"))
    agg["ratio"] = agg["bkg_fit_mjysr"] / agg["zodi_mjysr"]
    agg["diff"] = agg["bkg_fit_mjysr"] - agg["zodi_mjysr"]
    return agg


def _ordered_filters(df: pd.DataFrame) -> list[str]:
    f = df["filter"].astype(str).str.lower().unique().tolist()
    order = [x for x in WAVELENGTH_ORDER if x in f]
    extras = [x for x in f if x not in order]
    return order + extras


def _infer_program(csv_path: Path):
    m = re.search(r"(?<!\d)(\d{5})(?!\d)", str(csv_path))
    return m.group(1) if m else None


def _ylabel(metric: str, model: str = "zodipy") -> str:
    name = MODELS[model][1]
    return {"ratio": f"measured / {name}",
            "diff": f"measured − {name} (MJy/sr)",
            "measured": "measured sky (MJy/sr)"}[metric]


def _yvals(d: pd.DataFrame, metric: str) -> pd.Series:
    return {"ratio": d["ratio"],
            "diff": d["diff"],
            "measured": d["bkg_fit_mjysr"]}[metric]


def plot(df: pd.DataFrame, out_path: Path, *, metric: str = "ratio",
         program: str | None = None, model: str = "zodipy"):
    exp = _per_exposure(df, model)
    filters = _ordered_filters(exp)
    n = len(filters)
    if n == 0:
        raise SystemExit("No filters to plot.")

    fig, axes = plt.subplots(2, n, figsize=(3.6 * n + 0.6, 7.2),
                             sharey=True, squeeze=False)
    title = f"Measured background vs {MODELS[model][1]} prediction"
    if program:
        title += f"  —  Program {program}"
    title += f"  (metric: {metric})"
    fig.suptitle(title, fontsize=14, fontweight="bold")

    # Common y-limits across panels so pitch and roll rows can be compared.
    y_all = _yvals(exp, metric).replace([np.inf, -np.inf], np.nan).dropna()
    if len(y_all):
        pad = 0.05 * (y_all.max() - y_all.min() or 1.0)
        ymin, ymax = float(y_all.min() - pad), float(y_all.max() + pad)
    else:
        ymin, ymax = 0.0, 1.0

    for col_i, filt in enumerate(filters):
        d = exp[exp["filter"].astype(str).str.lower() == filt]
        y = _yvals(d, metric)
        for row_i, xcol, xlabel in ((0, "pitch_deg", "pitch (deg)"),
                                     (1, "roll_deg", "roll (deg)")):
            ax = axes[row_i, col_i]
            if len(d):
                ax.scatter(d[xcol], y, s=22, alpha=0.75,
                           edgecolor="black", linewidth=0.3)
                finite = np.isfinite(d[xcol]) & np.isfinite(y)
                if finite.sum() >= 2:
                    try:
                        a, b = np.polyfit(d.loc[finite, xcol], y[finite], 1)
                        xs = np.linspace(d.loc[finite, xcol].min(),
                                         d.loc[finite, xcol].max(), 50)
                        ax.plot(xs, a * xs + b, "r--", lw=0.9,
                                label=f"slope={a:+.3g}")
                        ax.legend(fontsize=7, loc="best")
                    except np.linalg.LinAlgError:
                        pass
            if metric == "ratio":
                ax.axhline(1.0, color="gray", lw=0.5, ls=":")
            elif metric == "diff":
                ax.axhline(0.0, color="gray", lw=0.5, ls=":")
            ax.set_ylim(ymin, ymax)
            ax.grid(True, alpha=0.3)
            if row_i == 0:
                ax.set_title(filt.upper(), fontsize=11)
            if row_i == 1:
                ax.set_xlabel(xlabel)
            if col_i == 0:
                ax.set_ylabel(f"{xlabel.split()[0]}:  {_ylabel(metric, model)}"
                              if row_i == 0 else _ylabel(metric, model))
        # Panel annotation: N exposures and median ratio.
        n_exp = int(np.isfinite(y).sum())
        if n_exp:
            axes[0, col_i].text(0.02, 0.97, f"N={n_exp}", transform=axes[0, col_i].transAxes,
                                ha="left", va="top", fontsize=8,
                                bbox=dict(boxstyle="round,pad=0.2",
                                          facecolor="white", alpha=0.7))

    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
    print(f"Wrote {out_path}")


@roman_cmdlog.logged('plot_bkg_vs_zodi.py')
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csv", type=Path,
                    help="Per-SCA aggregated CSV from aggregate_summaries.py "
                         "(must include zodi_* or rbt_* and pitch_deg/roll_deg).")
    ap.add_argument("-o", "--output", type=Path, default=None,
                    help="Output image path (default: <csv stem>_bkg_vs_zodi.png).")
    ap.add_argument("--metric", choices=("ratio", "diff", "measured"),
                    default="ratio",
                    help="Y-axis: 'ratio' = measured/predicted (default), "
                         "'diff' = measured-predicted (MJy/sr), "
                         "'measured' = raw measured sky (MJy/sr).")
    ap.add_argument("--model", choices=tuple(MODELS), default="zodipy",
                    help="Prediction to compare with: 'zodipy' zodiacal light "
                         "(default) or 'rbt' STScI Roman Background Tool total "
                         "sky (zodi + galactic light + thermal).")
    ap.add_argument("--program", type=str, default=None,
                    help="Program number for the title (inferred from path "
                         "if omitted).")
    args = ap.parse_args(argv)

    if not args.csv.exists():
        sys.exit(f"CSV not found: {args.csv}")
    df = pd.read_csv(args.csv)
    tag = "zodi" if args.model == "zodipy" else args.model
    out = args.output or args.csv.with_name(
        args.csv.stem + f"_bkg_vs_{tag}_{args.metric}.png")
    plot(df, out, metric=args.metric, model=args.model,
         program=args.program or _infer_program(args.csv))


if __name__ == "__main__":
    main()
