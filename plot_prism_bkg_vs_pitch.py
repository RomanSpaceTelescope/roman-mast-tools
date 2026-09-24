#!/usr/bin/env python3
"""Plot mean prism background level vs pitch angle for 01020 and 01022 products,
with all broadband filter/grism backgrounds overlaid (one color per filter)."""

import glob
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import matplotlib.lines as mlines

PROGRAMS = {
    "01022": {
        "base": "/mnt/roman-science-east-2/mrizzo/outputs/01022",
        "color": "#2166ac",
        "edge":  "#1a4f7a",
    },
    "01020": {
        "base": "/mnt/roman-science-east-2/mrizzo/outputs/01020",
        "color": "#8b008b",
        "edge":  "#5a005a",
    },
}
N_SCA = 18

ROLL_ZERO_DEG = 1.0   # |roll| threshold to call "zero roll"

# Subdirectory suffixes that are not science filters
NON_FILTER_SUFFIXES = {"prism", "background", "image", "postage-stamp"}

# Color/marker cycle for filters (assigned in discovery order)
_FILTER_COLORS  = ["#d62728", "#ff7f0e", "#2ca02c", "#9467bd",
                   "#8c564b", "#e377c2", "#17becf", "#bcbd22", "#1f77b4"]
_FILTER_MARKERS = ["D", "s", "^", "v", "P", "X", "*", "h", "p"]


def load_bkg_from_npz(npz_path):
    """Return (mean_bkg, {sca: mean}) from a mosaic_data.npz."""
    npz = np.load(npz_path)
    bkg_arrays = [npz[k] for k in npz.keys() if k.startswith("bkg_fit_")]
    if not bkg_arrays:
        return None, {}
    mean_bkg = float(np.nanmean(np.concatenate([a.ravel() for a in bkg_arrays])))
    sca_means = {}
    for sca_idx in range(1, N_SCA + 1):
        key = f"bkg_fit_{sca_idx:02d}"
        if key in npz:
            sca_means[sca_idx] = float(np.nanmean(npz[key]))
    return mean_bkg, sca_means


def pointing_key(label):
    """Strip exposure index from label to get pointing key.
    e.g. '0102202003001002001_0002_prism' -> '0102202003001002001_prism'"""
    parts = label.rsplit("_", 2)   # [..., NNN, filter]
    return f"{parts[0]}_{parts[2]}" if len(parts) == 3 else label


# ── Load prism data ───────────────────────────────────────────────────────────
records = []
sca_records = []

for prog_id, prog_cfg in PROGRAMS.items():
    base = prog_cfg["base"]
    for meta_path in sorted(glob.glob(os.path.join(base, "*_prism", "*_metadata.csv"))):
        dirpath = os.path.dirname(meta_path)
        prefix = os.path.basename(meta_path).replace("_metadata.csv", "")
        npz_path = os.path.join(dirpath, f"{prefix}_mosaic_data.npz")
        if not os.path.exists(npz_path):
            continue
        meta = pd.read_csv(meta_path)
        pitch = meta["pitch_deg"].iloc[0]
        mean_bkg, sca_means = load_bkg_from_npz(npz_path)
        if mean_bkg is None:
            continue
        records.append({"program": prog_id, "label": prefix, "pitch_deg": pitch, "mean_bkg": mean_bkg})
        for sca_idx, val in sca_means.items():
            sca_records.append({"program": prog_id, "label": prefix, "pitch_deg": pitch, "sca": sca_idx, "bkg": val})

df_all = pd.DataFrame(records)
df_sca_all = pd.DataFrame(sca_records)

# When multiple exposures share the same pointing, keep only the last one.
if not df_all.empty:
    df_all["pointing_key"] = df_all["label"].apply(pointing_key)
    keep_labels = (df_all.sort_values("label")
                         .groupby(["program", "pointing_key"])["label"]
                         .last().values)
    keep_set = set(keep_labels)
    df = df_all[df_all["label"].isin(keep_set)].drop(columns="pointing_key").sort_values("pitch_deg")
    df_sca = df_sca_all[df_sca_all["label"].isin(keep_set)].sort_values(["sca", "pitch_deg"])
else:
    df = df_all.copy()
    df_sca = df_sca_all.copy()

for prog_id in PROGRAMS:
    n = len(df[df["program"] == prog_id]) if not df.empty else 0
    ns = len(df_sca[df_sca["program"] == prog_id]) if not df_sca.empty else 0
    print(f"Prism {prog_id}: {n} exposures, {ns} SCA measurements")

# ── Discover all filter subdirs across both programs ─────────────────────────
# Collect unique filter names (subdirectory suffix), sorted for stable ordering.
all_filter_names = set()
for prog_cfg in PROGRAMS.values():
    base = prog_cfg["base"]
    for d in glob.glob(os.path.join(base, "*_*")):
        if not os.path.isdir(d):
            continue
        suffix = os.path.basename(d).rsplit("_", 1)[-1]
        if suffix not in NON_FILTER_SUFFIXES:
            all_filter_names.add(suffix)

all_filter_names = sorted(all_filter_names)
FILTERS = {
    name: {
        "color":  _FILTER_COLORS[i % len(_FILTER_COLORS)],
        "marker": _FILTER_MARKERS[i % len(_FILTER_MARKERS)],
    }
    for i, name in enumerate(all_filter_names)
}
print(f"Filters discovered: {list(FILTERS)}")

# ── Load filter data at ~0 roll from all programs ────────────────────────────
# filter_points[fname] -> list of (pitch, mean_bkg, prog_id)
# filter_sca_pts[fname] -> list of (pitch, sca_idx, val, prog_id)
filter_points  = {f: [] for f in FILTERS}
filter_sca_pts = {f: [] for f in FILTERS}

for fname in FILTERS:
    for prog_id, prog_cfg in PROGRAMS.items():
        base = prog_cfg["base"]
        all_meta = sorted(glob.glob(os.path.join(base, f"*_{fname}", "*_metadata.csv")))
        by_pointing = {}
        for p in all_meta:
            prefix = os.path.basename(p).replace("_metadata.csv", "")
            by_pointing[pointing_key(prefix)] = p
        for meta_path in by_pointing.values():
            meta = pd.read_csv(meta_path)
            roll = meta["roll_deg"].iloc[0]
            if abs(roll) > ROLL_ZERO_DEG:
                continue
            pitch = meta["pitch_deg"].iloc[0]
            dirpath = os.path.dirname(meta_path)
            prefix = os.path.basename(meta_path).replace("_metadata.csv", "")
            npz_path = os.path.join(dirpath, f"{prefix}_mosaic_data.npz")
            if not os.path.exists(npz_path):
                continue
            mean_bkg, sca_means = load_bkg_from_npz(npz_path)
            if mean_bkg is None:
                continue
            filter_points[fname].append((pitch, mean_bkg, prog_id))
            for sca_idx, val in sca_means.items():
                filter_sca_pts[fname].append((pitch, sca_idx, val, prog_id))
            print(f"  {fname} [{prog_id}]  pitch={pitch:.2f}  roll={roll:.2f}  mean_bkg={mean_bkg:.3f}")

# ── Color map: one color per SCA ─────────────────────────────────────────────
cmap = plt.get_cmap("tab20", N_SCA)
sca_colors = {i: cmap(i - 1) for i in range(1, N_SCA + 1)}

# Program marker shapes: prism scatter + bottom-panel SCA scatter
prog_markers = {"01022": "o", "01020": "s"}

# ── Plot ──────────────────────────────────────────────────────────────────────
fig, axes = plt.subplots(2, 1, figsize=(10, 10), sharex=True,
                         gridspec_kw={"hspace": 0.08})
fig.patch.set_facecolor("#f8f8f8")

for ax in axes:
    ax.set_facecolor("#f8f8f8")
    ax.grid(True, which="major", color="#cccccc", linewidth=0.5, zorder=0)
    ax.grid(True, which="minor", color="#e8e8e8", linewidth=0.3, zorder=0)
    ax.minorticks_on()
    for spine in ax.spines.values():
        spine.set_linewidth(0.7)
        spine.set_color("#999999")
    ax.tick_params(axis="both", labelsize=10)

# ── Top panel ────────────────────────────────────────────────────────────────
ax0 = axes[0]
prism_handles = []
for prog_id, prog_cfg in PROGRAMS.items():
    if df.empty:
        continue
    sub = df[df["program"] == prog_id]
    ax0.scatter(sub["pitch_deg"], sub["mean_bkg"],
                s=60, color=prog_cfg["color"], edgecolors=prog_cfg["edge"],
                marker=prog_markers[prog_id], linewidths=0.8, zorder=3)
    prism_handles.append(
        mlines.Line2D([], [], color=prog_cfg["color"], marker=prog_markers[prog_id],
                      linestyle="None", markersize=7,
                      markeredgecolor=prog_cfg["edge"], markeredgewidth=0.8,
                      label=f"Prism {prog_id}")
    )

filter_handles = []
for fname, cfg in FILTERS.items():
    pts = filter_points[fname]
    if not pts:
        continue
    for pitch, mean_bkg, prog_id in pts:
        ax0.scatter(pitch, mean_bkg,
                    s=90, color=cfg["color"], marker=cfg["marker"],
                    edgecolors="k", linewidths=0.6, zorder=5)
    filter_handles.append(
        mlines.Line2D([], [], color=cfg["color"], marker=cfg["marker"],
                      linestyle="None", markersize=8, markeredgecolor="k",
                      markeredgewidth=0.6, label=f"{fname.upper()} (roll≈0°)")
    )

ax0.legend(handles=prism_handles + filter_handles, fontsize=9,
           loc="upper right", framealpha=0.9)
ax0.set_ylabel("Mean background\n(DN/s/pix)", fontsize=11)
ax0.set_title("Background vs. pitch angle — programs 01020 & 01022", fontsize=13, pad=10)

# ── Bottom panel ─────────────────────────────────────────────────────────────
ax1 = axes[1]
for sca in range(1, N_SCA + 1):
    for prog_id, prog_marker in prog_markers.items():
        if df_sca.empty:
            continue
        sub = df_sca[(df_sca["sca"] == sca) & (df_sca["program"] == prog_id)]
        ax1.scatter(sub["pitch_deg"], sub["bkg"],
                    s=20, color=sca_colors[sca], marker=prog_marker,
                    alpha=0.85, zorder=3,
                    label=f"SCA {sca:02d}" if prog_id == "01022" else "_nolegend_")

for fname, cfg in FILTERS.items():
    for pitch, sca_idx, val, prog_id in filter_sca_pts[fname]:
        ax1.scatter(pitch, val,
                    s=55, color=cfg["color"], marker=cfg["marker"],
                    edgecolors="k", linewidths=0.7, zorder=5, alpha=0.9)

ax1.set_xlabel("Pitch angle (deg)", fontsize=12)
ax1.set_ylabel("Per-SCA background\n(DN/s/pix)", fontsize=11)

# SCA legend outside right
sca_leg = ax1.legend(title="SCA", fontsize=7, title_fontsize=8,
                     loc="upper left", bbox_to_anchor=(1.01, 1),
                     borderaxespad=0, framealpha=0.9, ncol=1)

ax1.add_artist(sca_leg)

# Filter + program-marker legend below SCA legend
filt_handles_b = [
    mlines.Line2D([], [], color=cfg["color"], marker=cfg["marker"],
                  linestyle="None", markersize=7, markeredgecolor="k",
                  markeredgewidth=0.6, label=f"{fname.upper()} (roll≈0°)")
    for fname, cfg in FILTERS.items()
    if filter_sca_pts[fname]
]
prog_marker_handles = [
    mlines.Line2D([], [], color="gray", marker=m, linestyle="None",
                  markersize=6, label=f"prog {pid}")
    for pid, m in prog_markers.items()
]
ax1.legend(handles=filt_handles_b + prog_marker_handles, fontsize=8,
           loc="lower left", bbox_to_anchor=(1.01, 0),
           borderaxespad=0, framealpha=0.9)

ax0.xaxis.set_major_formatter(ticker.FormatStrFormatter("%.1f"))

fig.tight_layout()
fig.subplots_adjust(right=0.87)

outpath = "/mnt/roman-science-east-2/mrizzo/prism_bkg_vs_pitch_01020_01022.png"
fig.savefig(outpath, dpi=150, bbox_inches="tight")
print(f"\nSaved: {outpath}")
