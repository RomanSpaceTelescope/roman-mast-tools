#!/usr/bin/env python3
"""
Convert thickness-261023.txt (time + 18 detector ice-thickness columns)
to CSV and plot thickness vs. time.
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

INFILE   = "thickness-261023.txt"
OUTCSV   = "thickness-261023.csv"
OUTPNG   = "thickness-261023.png"
MJD0     = 61295.05972        # time zero
TIME_UNITS_TO_DAYS = 1.0      # first column assumed to be in days
THICK_UNITS = "thickness (units?)"   # put in the real units, e.g. "µm"

# ---------- Load ----------
data = np.loadtxt(INFILE)
if data.shape[1] != 19:
    raise ValueError(f"Expected 19 columns (time + 18 detectors), got {data.shape[1]}")

t_days = data[:, 0] * TIME_UNITS_TO_DAYS
thick  = data[:, 1:]
det_names = [f"DET{i:02d}" for i in range(1, 19)]   # rename if you like, e.g. SCA01..SCA18

# ---------- CSV ----------
df = pd.DataFrame(thick, columns=det_names)
df.insert(0, "MJD", MJD0 + t_days)
df.insert(0, "t_days", t_days)
df = df.sort_values("t_days").reset_index(drop=True)
df.to_csv(OUTCSV, index=False, float_format="%.9g")
print(f"Wrote {OUTCSV}: {len(df)} rows x {df.shape[1]} columns")

# ---------- Plot ----------
fig, ax = plt.subplots(figsize=(12, 6.5))
colors = plt.cm.tab20(np.linspace(0, 1, 18))
for name, c in zip(det_names, colors):
    ax.plot(df["t_days"], df[name], "-", lw=1.2, color=c, label=name)

# Mean across detectors and the min-max range
mean = df[det_names].mean(axis=1)
ax.fill_between(df["t_days"], df[det_names].min(axis=1), df[det_names].max(axis=1),
                color="gray", alpha=0.15, label="min–max")
ax.plot(df["t_days"], mean, "k--", lw=2, label="mean")

ax.axhline(0, color="k", lw=0.5)
ax.set_xlabel(f"Time since MJD {MJD0} [days]")
ax.set_ylabel(f"Ice {THICK_UNITS}")
ax.set_title("Ice thickness vs. time, 18 detectors")
ax.grid(alpha=0.3)

# Secondary x-axis in MJD
sec = ax.secondary_xaxis("top", functions=(lambda x: x + MJD0, lambda m: m - MJD0))
sec.set_xlabel("MJD")

ax.legend(ncol=2, fontsize=8, loc="upper left", bbox_to_anchor=(1.01, 1.0))
fig.tight_layout()
fig.savefig(OUTPNG, dpi=150)
plt.show()