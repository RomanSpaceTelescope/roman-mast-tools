"""Paper figure: 5-sigma depth vs real integration time per block, PID 1084 deep 1 deg^2 mosaics.
Each QA block (512^2 bin1 px = 64^2 bin8 px, one NEXP) gets t = mean of the exposure-time map
(exptime_map.py on the same mosaic grid; F158 = 294.11 s x NEXP + 306.76 s x N_long) over its footprint.
Blocks are then grouped in adaptive log-t bins holding >= 10 blocks.
Left: depth vs NEXP (as paper_depth_vs_nexp.py). Right: depth vs t [h]; dashed = ideal +1.25 log10 t.
Usage: python -I paper_depth_vs_time.py QADIR EXPDIR FIGDIR"""
import glob, os, sys, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from astropy.io import fits
plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "dejavuserif", "font.size": 10})
q, ed, fd = sys.argv[1:4]; os.makedirs(fd, exist_ok=True)
col = dict(F087="#3b4cc0", F106="#2c9fb8", F129="#3aa655", F158="#e0a100", F184="#c0392b")
NMIN = 10

def bins(b, key):
    b = b.sort_values(key).reset_index(drop=True); out, cur = [], []
    edges = np.round(np.log10(b[key]) * 40) if key == "t_h" else b[key]   # t: merge within 0.025 dex steps
    for _, grp in b.groupby(edges):
        cur.append(grp)
        if sum(len(x) for x in cur) >= NMIN: out.append(pd.concat(cur)); cur = []
    if cur: out[-1] = pd.concat([out[-1]] + cur)
    return pd.DataFrame([dict(x=x[key].median(), med=x.depth5_ab.median(), lo=x.depth5_ab.quantile(.16),
                              hi=x.depth5_ab.quantile(.84), n=len(x), xlo=x[key].min(), xhi=x[key].max()) for x in out])

fig, ax = plt.subplots(2, 2, figsize=(11, 6.6), sharex="col", sharey="row", gridspec_kw=dict(height_ratios=[2.2, 1], hspace=.05, wspace=.05))
rows = []
for p in sorted(glob.glob(f"{q}/*_blocks.csv")):
    lab = os.path.basename(p)[:-11]; f = lab.split("_")[1]; c = col[f]; b = pd.read_csv(p)
    T = fits.getdata(f"{ed}/exptime_{lab}_bin8.fits")
    b["t_h"] = [np.nanmean(T[y // 8:y // 8 + 64, x // 8:x // 8 + 64]) / 3600 for x, y in zip(b.x0, b.y0)]
    b["t_per_exp"] = b.t_h * 3600 / b.nexp
    b = b[np.isfinite(b.t_h) & (b.t_h > 0)]
    for k, key in enumerate(["nexp", "t_h"]):
        g = bins(b, key); i = g.n.idxmax(); x0, d0 = g.x[i], g.med[i]
        fit = np.polyfit(np.log10(g.x), g.med, 1, w=np.sqrt(g.n))
        ax[0, k].fill_between(g.x, g.lo, g.hi, color=c, alpha=.18, lw=0)
        ax[0, k].errorbar(g.x, g.med, xerr=[g.x - g.xlo, g.xhi - g.x], fmt="none", ecolor=c, lw=.6, alpha=.6)
        ax[0, k].plot(g.x, g.med, "o-", color=c, ms=3.5, lw=1.2, label=f"{f}  ({fit[0]:.2f} log)")
        xx = np.geomspace(g.x.min(), g.x.max(), 50); ax[0, k].plot(xx, d0 + 1.25 * np.log10(xx / x0), "--", color=c, lw=.8, alpha=.7)
        ax[1, k].plot(g.x, g.med - (d0 + 1.25 * np.log10(g.x / x0)), "o-", color=c, ms=3, lw=1)
        if key == "t_h":
            rows.append(dict(filter=f, t_max_h=round(g.x.iloc[-1], 2), depth_at_tmax=round(g.med.iloc[-1], 2),
                             slope_mag_per_dex_t=round(fit[0], 3), loss_at_tmax=round(g.med.iloc[-1] - d0 - 1.25 * np.log10(g.x.iloc[-1] / x0), 2),
                             t_per_exp_median_s=round(b.t_per_exp.median(), 1), t_per_exp_max_s=round(b.t_per_exp.max(), 1)))
    ax[0, 1].legend(fontsize=8, loc="upper right", title="filter (fitted slope, mag/dex)", title_fontsize=8, frameon=False)
ax[0, 0].set(xscale="log", ylabel=r"5$\sigma$ point-source depth [AB mag]"); ax[0, 0].invert_yaxis()
ax[0, 0].set_title("vs exposures per pixel", fontsize=10); ax[0, 1].set_title("vs integration time (exposure-time maps)", fontsize=10)
ax[1, 0].set(xscale="log", xlabel="exposures per pixel, $N$", ylabel="depth $-$ ideal [mag]\n(< 0: shallower)", ylim=(-0.8, 0.2))
ax[1, 1].set(xscale="log", xlabel="integration time per pixel, $t$ [h]")
for a in ax.flat: a.grid(alpha=.25, which="both", lw=.5)
for a in ax[1]: a.axhline(0, color="k", lw=.7)
ax[0, 0].text(.03, .05, r"dashed: ideal $+1.25\,\log_{10}$", transform=ax[0, 0].transAxes, fontsize=8)
fig.savefig(f"{fd}/paper_depth_vs_time.png", dpi=200, bbox_inches="tight"); fig.savefig(f"{fd}/paper_depth_vs_time.pdf", bbox_inches="tight")
s = pd.DataFrame(rows); s.to_csv(f"{fd}/paper_depth_vs_time.csv", index=False); print(s.to_string())
