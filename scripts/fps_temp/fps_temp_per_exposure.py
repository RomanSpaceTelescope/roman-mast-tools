"""FPS temperature stability within WFI exposures.

Inputs: a roman-telem parquet (temp_fps + temp_mpa_area + temp_offs_ctrl groups)
and the MAST exposure list (WFI04 rows, any kind) overlapping the same window.
For each exposure and each sensor: number of samples, peak-to-peak, rms about
a linear fit, and linear drift over the exposure. Writes a CSV + plots.

usage: python scripts/fps_temp/fps_temp_per_exposure.py TELEM.parquet OUTDIR START END
"""
import sys, os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "dejavuserif"})

sys.path.insert(0, os.getcwd())
from roman_mast import list_data, parse_visit_id
from roman_telem_mast import _exposure_time_window

telem, outdir, t_lo, t_hi = sys.argv[1:5]
os.makedirs(outdir, exist_ok=True)
t_lo, t_hi = pd.Timestamp(t_lo), pd.Timestamp(t_hi)

SENS = {  # column -> (short name, unit, scale to display unit)
    "WFI_MCU_B_MPA_T_CTRLSENS - MPA Control Sensor": ("MPA ctrl (WTSF00)", "mK", 1e3),
    "WFI_MCU_B_SCEA_T_CTRLSENS": ("SCEA ctrl (WTSF02)", "mK", 1e3),
    "WFI_MCU_B_OFFS_T_CTRLSENS": ("Offset/CPR ctrl (WTSF04)", "mK", 1e3),
    "WFI_MCE_ADC_WTSM04 - COBA near EWA": ("COBA near EWA", "mK", 1e3),
    "WFI_MCE_TEMP_EWA - EWA Motor": ("EWA motor", "mK", 1e3),
    "WFI_MCU_B_BOARD_T": ("MCU-B board", "mdegC", 1e3),
}

df = pd.read_parquet(telem)
df.index = pd.to_datetime(df.index)

# ---- exposures from MAST -------------------------------------------------
cache = os.path.join(outdir, "exposures.csv")
if os.path.exists(cache):
    ex = pd.read_csv(cache, parse_dates=["t0", "t1"])
else:
    res = list_data(detector="WFI04", kinds="all", data_level=None)
    rows = {}
    for e in res.exposures:
        w = _exposure_time_window(e)
        if w is None or w[1] < t_lo or w[0] > t_hi:
            continue
        try:
            prog = parse_visit_id(e.visit_id)["program"]
        except Exception:
            prog = -1
        key = (str(e.visit_id), str(w[0]))
        rows[key] = dict(visit_id=e.visit_id, program=prog, t0=w[0], t1=w[1],
                         exptime=getattr(e, "exposure_time", np.nan),
                         filt=getattr(e, "optical_element", ""))
    ex = pd.DataFrame(rows.values()).sort_values("t0").reset_index(drop=True)
    ex.to_csv(cache, index=False)
ex["dur_s"] = (ex.t1 - ex.t0).dt.total_seconds()
print(f"{len(ex)} exposures in window; duration median {ex.dur_s.median():.1f} s")

# ---- per-exposure stats --------------------------------------------------
out = []
for _, e in ex.iterrows():
    for col, (name, unit, sc) in SENS.items():
        s = df[col].dropna()
        s = s[(s.index >= e.t0) & (s.index <= e.t1)]
        r = dict(visit_id=e.visit_id, program=e.program, t0=e.t0, dur_s=e.dur_s,
                 sensor=name, unit=unit, n=len(s))
        if len(s) >= 3:
            t = (s.index - e.t0).total_seconds().values
            y = s.values * sc
            p = np.polyfit(t, y, 1)
            r.update(p2p=np.ptp(y), rms=np.std(y - np.polyval(p, t)),
                     drift=p[0] * e.dur_s)
        out.append(r)
st = pd.DataFrame(out)
st.to_csv(os.path.join(outdir, "fps_temp_per_exposure.csv"), index=False)

# quantisation step and cadence for each sensor over the day
print("\nsensor                    cadence_s  quant_step   N_exp  med_p2p  p95_p2p  med|drift|  med_rms  unit")
summ = []
for col, (name, unit, sc) in SENS.items():
    s = df[col].dropna()
    dt = np.median(np.diff(s.index.values).astype("timedelta64[ms]").astype(float)) / 1e3
    d = np.abs(np.diff(s.values * sc)); q = d[d > 0].min() if (d > 0).any() else np.nan
    g = st[(st.sensor == name) & st.p2p.notna()]
    row = dict(sensor=name, unit=unit, cadence_s=dt, quant=q, n_exp=len(g),
               med_p2p=g.p2p.median(), p95_p2p=g.p2p.quantile(.95),
               med_absdrift=g.drift.abs().median(), med_rms=g.rms.median(),
               day_p2p=np.ptp(s.values * sc))
    summ.append(row)
    print(f"{name:25s} {dt:9.2f} {q:11.3g} {len(g):7d} {row['med_p2p']:8.3g} "
          f"{row['p95_p2p']:8.3g} {row['med_absdrift']:10.3g} {row['med_rms']:8.3g}  {unit}"
          f"   (whole day p2p {row['day_p2p']:.3g})")
pd.DataFrame(summ).to_csv(os.path.join(outdir, "fps_temp_summary.csv"), index=False)

# ---- money plot: distribution of in-exposure peak-to-peak ---------------
names = [v[0] for v in SENS.values()]
fig, axs = plt.subplots(2, 3, figsize=(13, 7))
for ax, (col, (name, unit, sc)), sm in zip(axs.flat, SENS.items(), summ):
    g = st[(st.sensor == name) & st.p2p.notna()]
    if len(g) == 0:
        ax.set_title(f"{name}: no samples in exposures"); continue
    bins = np.linspace(0, max(g.p2p.quantile(.99), 3 * sm["quant"]) * 1.05, 40)
    ax.hist(g.p2p, bins=bins, color="#3b6ea5", alpha=.8, label="peak-to-peak")
    ax.hist(np.abs(g.drift), bins=bins, histtype="step", color="#c0504d", lw=1.5,
            label="|linear drift|")
    ax.axvline(sm["quant"], color="k", ls=":", label=f"1 ADC step = {sm['quant']:.3g}")
    ax.set_title(f"{name}\nmedian p2p {sm['med_p2p']:.3g} {unit} (N={len(g)})", fontsize=10)
    ax.set_xlabel(f"within one exposure [{unit}]"); ax.legend(fontsize=7)
fig.suptitle(f"FPS temperature change within each WFI exposure, "
             f"{t_lo:%Y-%m-%d} ({len(ex)} exposures, median {ex.dur_s.median():.0f} s)")
fig.tight_layout(); fig.savefig(os.path.join(outdir, "fps_temp_within_exposure_hist.png"), dpi=130)

# ---- example: a typical exposure, MPA + SCEA traces ---------------------
i = (ex.dur_s - ex.dur_s.median()).abs().idxmin()
e = ex.loc[i]
pad = pd.Timedelta(seconds=max(300, 2 * e.dur_s))
fig, axs = plt.subplots(len(SENS), 1, figsize=(9, 2 * len(SENS)), sharex=True)
for ax, (col, (name, unit, sc)) in zip(axs, SENS.items()):
    s = df[col].dropna(); s = s[(s.index > e.t0 - pad) & (s.index < e.t1 + pad)]
    ref = s[(s.index >= e.t0) & (s.index <= e.t1)]
    y0 = ref.mean() if len(ref) else s.mean()
    ax.plot((s.index - e.t0).total_seconds(), (s - y0) * sc, ".-", ms=3, lw=.7)
    ax.axvspan(0, e.dur_s, color="orange", alpha=.25)
    ax.set_ylabel(f"Δ [{unit}]"); ax.set_title(name, fontsize=9, loc="left")
axs[-1].set_xlabel(f"seconds from exposure start ({e.visit_id}, {e.dur_s:.0f} s, shaded)")
fig.tight_layout(); fig.savefig(os.path.join(outdir, "fps_temp_example_exposure.png"), dpi=130)

# ---- context: whole-day MPA ctrl with exposures marked ------------------
col = "WFI_MCU_B_MPA_T_CTRLSENS - MPA Control Sensor"
s = df[col].dropna()
fig, ax = plt.subplots(figsize=(12, 3.5))
ax.plot(s.index, (s - s.median()) * 1e3, lw=.4, color="k")
for _, e in ex.iterrows():
    ax.axvspan(e.t0, e.t1, color="orange", alpha=.15, lw=0)
ax.set_ylabel("MPA ctrl − median [mK]"); ax.set_title("MPA control sensor over the day; orange = exposures")
fig.tight_layout(); fig.savefig(os.path.join(outdir, "fps_mpa_day_context.png"), dpi=130)
print("done")
