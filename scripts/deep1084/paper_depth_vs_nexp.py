"""Paper figure: 5-sigma point-source depth vs number of exposures, PID 1084 deep 1 deg^2 mosaics.
Input: QA block tables from qa_filter.py (512^2-px blocks with one NEXP, 300 random r=3 px apertures each).
Usage: python -I paper_depth_vs_nexp.py QADIR FIGDIR
(a) median depth per NEXP with 16-84 % band; dashed = ideal sqrt(N) from N=1 extrapolated from the fit at the
    best-sampled NEXP; top axis = integration time at 294 s / exposure.
    Above N~35 single NEXP values have few blocks, so NEXP values are merged until each point has >=10 blocks
    (x = median N of the bin, horizontal bar = its N range).
(b) depth minus ideal sqrt(N) from that anchor = what is lost to non-sqrt(N) noise."""
import glob, os, sys, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "dejavuserif", "font.size": 10})
q, fd = sys.argv[1], sys.argv[2]; os.makedirs(fd, exist_ok=True)
col = dict(F087="#3b4cc0", F106="#2c9fb8", F129="#3aa655", F158="#e0a100", F184="#c0392b")
T1 = 294.11  # s per exposure (F158 also has 24 x 600.87 s, see notes/exptime_map_1084_2026-12-10.md)
fig, ax = plt.subplots(2, 1, figsize=(6.2, 6.6), sharex=True, gridspec_kw=dict(height_ratios=[2.2, 1], hspace=0.05))
rows = []
for p in sorted(glob.glob(f"{q}/*_blocks.csv")):
    f = os.path.basename(p).split("_")[1]; c = col[f]; b = pd.read_csv(p)
    # adaptive N bins: walk up in NEXP, close a bin once it holds >= NMIN blocks (last partial bin merged back)
    b = b.sort_values("nexp").reset_index(drop=True); NMIN = 10; out, cur = [], []
    for n, grp in b.groupby("nexp"):
        cur.append(grp)
        if sum(len(x) for x in cur) >= NMIN: out.append(pd.concat(cur)); cur = []
    if cur: out[-1] = pd.concat([out[-1]] + cur)
    g = pd.DataFrame([dict(nexp=x.nexp.median(), med=x.depth5_ab.median(), lo=x.depth5_ab.quantile(.16),
                           hi=x.depth5_ab.quantile(.84), n=len(x), nlo=x.nexp.min(), nhi=x.nexp.max()) for x in out])
    i = g.n.idxmax(); n0, d0 = g.nexp[i], g.med[i]
    fit = np.polyfit(np.log10(g.nexp), g.med, 1, w=np.sqrt(g.n))
    ax[0].fill_between(g.nexp, g.lo, g.hi, color=c, alpha=.18, lw=0)
    ax[0].errorbar(g.nexp, g.med, xerr=[g.nexp - g.nlo, g.nhi - g.nexp], fmt="none", ecolor=c, lw=.6, alpha=.6)
    ax[0].plot(g.nexp, g.med, "o-", color=c, ms=3.5, lw=1.2, label=f"{f}  ({fit[0]:.2f} log N)")
    nn = np.geomspace(1, g.nexp.max(), 50); ax[0].plot(nn, d0 + 1.25 * np.log10(nn / n0), "--", color=c, lw=.8, alpha=.7)
    ax[1].plot(g.nexp, g.med - (d0 + 1.25 * np.log10(g.nexp / n0)), "o-", color=c, ms=3, lw=1)
    rows.append(dict(filter=f, anchor_nexp=n0, anchor_depth=round(d0, 2), slope_mag_per_dex=round(fit[0], 3),
                     nexp_max=int(g.nexp.max()), depth_at_max=round(g.med.iloc[-1], 2),
                     loss_at_max=round(g.med.iloc[-1] - d0 - 1.25 * np.log10(g.nexp.iloc[-1] / n0), 2)))
ax[0].set(xscale="log", ylabel=r"5$\sigma$ point-source depth [AB mag]"); ax[0].invert_yaxis()
ax[0].legend(fontsize=8, loc="upper right", title="filter (fitted slope)", title_fontsize=8, frameon=False)
ax[0].text(.03, .05, r"dashed: ideal $\sqrt{N}$ ($+1.25\,\log_{10}N$)", transform=ax[0].transAxes, fontsize=8)
top = ax[0].secondary_xaxis("top", functions=(lambda n: n * T1 / 3600, lambda h: h * 3600 / T1))
top.set_xlabel("integration time at 294 s / exposure [h]")
ax[1].axhline(0, color="k", lw=.7); ax[1].set(xscale="log", xlabel="exposures per pixel, $N$", ylabel="depth $-$ ideal [mag]\n(< 0: shallower)")
ax[1].set_ylim(-0.8, 0.2)
for a in ax: a.grid(alpha=.25, which="both", lw=.5)
fig.savefig(f"{fd}/paper_depth_vs_nexp.png", dpi=200, bbox_inches="tight"); fig.savefig(f"{fd}/paper_depth_vs_nexp.pdf", bbox_inches="tight")
s = pd.DataFrame(rows); s.to_csv(f"{fd}/paper_depth_vs_nexp.csv", index=False); print(s.to_string())
