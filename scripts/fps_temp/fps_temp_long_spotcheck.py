"""Spot check FPS temperatures over a few long exposures.
For each visit_id: roman-telem query of exposure +-10 min, then p2p / drift inside it + trace plot.
usage: python scripts/fps_temp/fps_temp_long_spotcheck.py ALL_EXPOSURES.csv OUTDIR VISIT [VISIT ...]"""
import sys, os, subprocess
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "serif"})
allx, outdir, visits = sys.argv[1], sys.argv[2], sys.argv[3:]
os.makedirs(outdir, exist_ok=True)
ex = pd.read_csv(allx, parse_dates=["t0", "t1"], dtype={"visit_id": str})
SENS = {"WFI_MCU_B_MPA_T_CTRLSENS": "MPA ctrl (WTSF00)",
        "WFI_MCU_B_SCEA_T_CTRLSENS": "SCEA ctrl (WTSF02)",
        "WFI_MCU_B_OFFS_T_CTRLSENS": "Offset/CPR ctrl (WTSF04)"}
pad = pd.Timedelta(minutes=10)
fig, axs = plt.subplots(len(SENS), len(visits), figsize=(4.2 * len(visits), 7), squeeze=False)
rows = []
for j, v in enumerate(visits):
    g = ex[ex.visit_id == v]; e = g.loc[(g.t1 - g.t0).idxmax()]; dur = (e.t1 - e.t0).total_seconds()
    f = os.path.join(outdir, f"telem_{v}.parquet")
    if not os.path.exists(f):
        subprocess.run(["roman-telem", "--plot-groups", "tlm_groups.yaml", "--select-groups",
                        "temp_mpa_ctrl,temp_scea_ctrl,temp_offs_ctrl", "-s", str(e.t0 - pad),
                        "-e", str(e.t1 + pad), "-o", f, "-q"], check=True)
    df = pd.read_parquet(f); df.index = pd.to_datetime(df.index)
    for i, (m, name) in enumerate(SENS.items()):
        col = next(c for c in df.columns if c.split(" - ")[0] == m)
        s = df[col].dropna(); inn = s[(s.index >= e.t0) & (s.index <= e.t1)]
        t = (inn.index - e.t0).total_seconds().values; y = inn.values * 1e3
        p = np.polyfit(t, y, 1)
        rows.append(dict(visit_id=v, program=e.program, t0=e.t0, dur_s=dur, sensor=name, n=len(y),
                         p2p_mK=np.ptp(y), drift_mK=p[0] * dur))
        ax = axs[i, j]
        ax.plot((s.index - e.t0).total_seconds(), (s - inn.mean()) * 1e3, ".-", ms=2, lw=.6)
        ax.axvspan(0, dur, color="orange", alpha=.25)
        ax.set_title(f"{name}\np2p {np.ptp(y):.2f} mK, drift {p[0]*dur:+.2f} mK", fontsize=9)
        if j == 0: ax.set_ylabel("Δ [mK]")
    axs[-1, j].set_xlabel(f"s from start: PID {e.program}, {v}\n{e.t0:%Y-%m-%d %H:%M}, {dur:.0f} s")
fig.tight_layout(); fig.savefig(os.path.join(outdir, "fps_temp_long_spotcheck.png"), dpi=130)
r = pd.DataFrame(rows); r.to_csv(os.path.join(outdir, "fps_temp_long_spotcheck.csv"), index=False)
print(r.to_string(index=False, float_format="%.3f"))
