"""Daily NEA histograms (filter guiding, last week) and an NEA time series.

Reads roman-nea's nea_exposures.csv. Filter guiding = exp_start on or after
--filter-date (2026-10-01, the roman-nea default split). Colours = the first three
slots of the dataviz reference palette (imaging, grism, prism).

Usage:
    python scripts/plot_nea_week.py NEA_DIR [--days 7] [--end 2026-11-02]
"""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ELEMENT_COLORS = {"imaging": "#2a78d6", "grism": "#eb6834", "prism": "#1baf7a"}
NEA_COLS = {
    "nea_epsilon_mas": "epsilon",
    "nea_delta_mas": "delta",
    "nea_zeta_mas": "zeta",
}
TEXT = "#0b0b0b"
MUTED = "#52514e"


def load(nea_dir, filter_date):
    df = pd.read_csv(Path(nea_dir) / "nea_exposures.csv")
    df["t"] = pd.to_datetime(df["exp_start"], errors="coerce")
    df = df[df["t"] >= pd.Timestamp(filter_date)]
    df = df[df["element"].isin(ELEMENT_COLORS)]
    return df.dropna(subset=["t", "nea_epsilon_mas"])


def style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(colors=MUTED)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(MUTED)


def plot_days(df, out_dir, days, end):
    end = pd.Timestamp(end)
    day_list = pd.date_range(end - pd.Timedelta(days=days), end - pd.Timedelta(days=1), freq="D")
    # log bins per statistic; values outside are dropped from the histogram, not piled up
    edges_for = {
        "nea_epsilon_mas": np.logspace(np.log10(2), np.log10(1000), 61),
        "nea_delta_mas": np.logspace(np.log10(2), np.log10(1000), 61),
        "nea_zeta_mas": np.logspace(np.log10(20), np.log10(1e5), 61),
    }
    for day in day_list:
        sub = df[(df["t"] >= day) & (df["t"] < day + pd.Timedelta(days=1))]
        if sub.empty:
            continue
        fig, axes = plt.subplots(1, 3, figsize=(12, 3.8), constrained_layout=True)
        for ax, (col, name) in zip(axes, NEA_COLS.items()):
            edges = edges_for[col]
            bottom = np.zeros(len(edges) - 1)
            for el, color in ELEMENT_COLORS.items():
                vals = sub.loc[sub["element"] == el, col].dropna()
                vals = vals[(vals >= edges[0]) & (vals < edges[-1])]
                if vals.empty:
                    continue
                counts, _ = np.histogram(vals, bins=edges)
                ax.bar(edges[:-1], counts, width=np.diff(edges), align="edge", bottom=bottom,
                       color=color, label=f"{el} ({len(vals)})", linewidth=0)
                bottom += counts
            ax.set_xscale("log")
            ax.set_xlabel(f"{name} (mas)", color=TEXT)
            ax.set_ylabel("exposures", color=TEXT)
            style(ax)
            med = sub[col].median()
            ax.set_title(f"{name}: median {med:.1f} mas, n = {sub[col].notna().sum()}", color=TEXT, fontsize=10)
            ax.set_xlim(edges[0], edges[-1])
        axes[0].legend(frameon=False, fontsize=8)
        fig.suptitle(f"NEA, filter guiding, {day:%Y-%m-%d} (UTC)", color=TEXT)
        fig.savefig(out_dir / f"nea_hist_{day:%Y-%m-%d}.png", dpi=130)
        plt.close(fig)


def plot_series(df, out_dir, end):
    fig, axes = plt.subplots(3, 1, figsize=(12, 9), sharex=True, constrained_layout=True)
    for ax, (col, name) in zip(axes, NEA_COLS.items()):
        for el, color in ELEMENT_COLORS.items():
            sub = df[(df["element"] == el)].dropna(subset=[col])
            if sub.empty:
                continue
            ax.scatter(sub["t"], sub[col], s=5, color=color, alpha=0.5, linewidths=0, label=el)
            daily = sub.set_index("t")[col].resample("D").median().dropna()
            ax.plot(daily.index + pd.Timedelta(hours=12), daily.values, color=color, lw=2)
        ax.set_yscale("log")
        ax.set_ylabel(f"{name} (mas)", color=TEXT)
        ax.grid(True, which="major", color="#e5e4df", lw=0.6)
        style(ax)
    axes[0].legend(frameon=False, markerscale=3, fontsize=8, loc="upper left")
    axes[-1].set_xlabel("exposure start (UTC)", color=TEXT)
    axes[-1].set_xlim(pd.Timestamp("2026-10-01"), pd.Timestamp(end))
    fig.suptitle("Guiding NEA per exposure (dots) and daily median (line), filter guiding", color=TEXT)
    fig.savefig(out_dir / "nea_timeseries.png", dpi=130)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("nea_dir")
    ap.add_argument("--days", type=int, default=7)
    ap.add_argument("--end", default="2026-11-02", help="exclusive end date (UTC)")
    ap.add_argument("--filter-date", default="2026-10-01")
    a = ap.parse_args()
    out_dir = Path(a.nea_dir) / "week"
    out_dir.mkdir(exist_ok=True)
    df = load(a.nea_dir, a.filter_date)
    plot_days(df, out_dir, a.days, a.end)
    plot_series(df, out_dir, a.end)
    print(f"wrote plots to {out_dir}")


if __name__ == "__main__":
    main()
