"""Compact publication figure of the RCS photodiode trend from a
`roman-telem --ice-monitor -o ice_pd.csv` table.

Starts at --start-pass (default 1039 pass 71, the first pass after the
2026-10-06 MCE A->B swap, CAR-177/182.2) and references every step to it.

usage: python scripts/ice_monitor/rcs_trend_compact.py ice_pd.csv out.pdf [--split-pass 0103903071]
"""
import argparse
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("csv"); ap.add_argument("out", nargs="+")
ap.add_argument("--start-pass", default="0103903071",
                help="first pass shown and reference (default: first MCE-B pass, CAR-177)")
ap.add_argument("--pd", nargs="+", default=["PD1", "PD2"], help="photodiodes to plot")
ap.add_argument("--car-csv", help="car_summary.csv: shade WFI decon (CAR-176) spans")
a = ap.parse_args()

d = pd.read_csv(a.csv, dtype={"pass_id": str}, parse_dates=["time"])
d = d[~d.warmup].sort_values("time")
t0 = d.loc[d.pass_id == a.start_pass, "time"].min()
d = d[d.time >= t0]
d["seg"] = 0
# Reference: first pass of each segment, per mnemonic and step.
val = d["signal"].where(d.step != "dark", d["median"])
d["val"] = val
ref = d.groupby(["seg", "mnemonic", "step"]).val.transform("first")
d["pct"] = 100 * (d.val / ref - 1)

plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "dejavuserif",
                     "font.size": 8, "axes.linewidth": 0.6,
                     "xtick.direction": "in", "ytick.direction": "in"})
steps = ["band1", "band2", "band3", "band4", "band5", "band6", "dark"]
labels = {"dark": "dark"}
cmap = plt.get_cmap("viridis")
cols = {s: cmap(0.88 * i / 5) for i, s in enumerate(steps[:6])}; cols["dark"] = "0.45"
for s in steps[:6]:
    r = d[d.step == s].iloc[0]
    labels[s] = f"{int(r.band_center_nm)} nm"

npd = len(a.pd)
fig, axes = plt.subplots(npd, 1, figsize=(3.5, 1.2 + 1.8 * npd), sharex=True, sharey=True, squeeze=False)
axes = axes[:, 0]
events = []
if a.car_csv:
    c = pd.read_csv(a.car_csv, parse_dates=["Time_UTC"])
    c = c[c.Type == "CAR"]
    c["t1"] = c.Time_UTC + pd.to_timedelta(c.Duration.fillna("00:00:00"))
    for key, col, lab in [("CAR-176", "tab:red", "WFI decon (CAR-176)")]:
        e = c[c.ID.str.startswith(key)]
        events.append((e.Time_UTC.min(), e.t1.max(), e, col, lab))
for ax, pd_ in zip(axes, a.pd):
    for t0e, t1e, e, col, lab in events:
        for i, (_, r) in enumerate(e.iterrows()):
            ax.axvspan(r.Time_UTC, max(r.t1, r.Time_UTC + pd.Timedelta(hours=6)),
                       color=col, alpha=0.3, lw=0, label=None)
    for s in steps:
        for seg in (0,):
            x = d[(d.step == s) & d.mnemonic.str.contains(pd_) & (d.seg == seg)]
            ax.plot(x.time, x.pct, marker="o", ms=1.6, lw=0.7, color=cols[s],
                    ls="--" if s == "dark" else "-",
                    label=labels[s] )
    ax.axhline(0, color="0.7", lw=0.4)
    ax.text(0.02, 0.92, pd_, transform=ax.transAxes, va="top", fontweight="bold")
    ax.set_ylabel("Change (%)")
    ax.tick_params(top=True, right=True, width=0.6)
axes[-1].xaxis.set_major_locator(mdates.DayLocator(bymonthday=[8, 22]))
axes[-1].xaxis.set_major_formatter(mdates.DateFormatter("%b %d"))
axes[-1].set_xlabel(f"2026 (UTC); MCE side B, {d.pass_id.nunique()} passes")
for ax in axes:
    ax.set_xlim(t0 - pd.Timedelta(days=1), d.time.max() + pd.Timedelta(days=1))
if events:
    from matplotlib.patches import Patch
    leg2 = axes[-1].legend([Patch(color=col, alpha=0.3) for *_, col, lab in events],
                           [lab for *_, lab in events], fontsize=6, frameon=False,
                           loc="upper left", bbox_to_anchor=(0.0, 0.86))
    axes[-1].add_artist(leg2)
axes[0].legend(ncol=4, fontsize=6, frameon=False, loc="lower center",
               bbox_to_anchor=(0.5, 1.0), handlelength=1.5, columnspacing=0.8)
fig.tight_layout(h_pad=0.3)
for o in a.out:
    fig.savefig(o, dpi=300)
    print("wrote", o)
