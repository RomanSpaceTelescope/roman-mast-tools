"""Plots for the 1084 deep1deg2 QA: sigma_ap vs NEXP (sqrt-N test), depth maps, preview. Usage: python -I plot_qa.py QADIR FIGDIR"""
import glob, json, os, sys, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from astropy.io import fits; from astropy.wcs import WCS
plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "dejavuserif"})
q, fd = sys.argv[1], sys.argv[2]; os.makedirs(fd, exist_ok=True)
labs = sorted(os.path.basename(p)[:-11] for p in glob.glob(f"{q}/*_blocks.csv"))
col = dict(F087="#3b4cc0", F106="#2c9fb8", F129="#3aa655", F158="#e0a100", F184="#c0392b")
summ = []
fig, ax = plt.subplots(1, 2, figsize=(11, 4.3))
for l in labs:
    b = pd.read_csv(f"{q}/{l}_blocks.csv"); f = l.split("_")[1]; c = col[f]
    g = b.groupby("nexp").agg(sig=("ap_sigma", "median"), dep=("depth5_ab", "median"), n=("ap_sigma", "size")).reset_index()
    g = g[g.n >= 5]
    ax[0].scatter(b.nexp, b.ap_sigma, s=2, color=c, alpha=.15)
    ax[0].plot(g.nexp, g.sig, "o", color=c, ms=4, label=f)
    i = g.n.idxmax(); n0, s0 = g.nexp[i], g.sig[i]
    nn = np.geomspace(max(1, g.nexp.min()), g.nexp.max(), 50); ax[0].plot(nn, s0 * np.sqrt(n0 / nn), "--", color=c, lw=1)
    ax[1].plot(g.nexp, g.dep, "o-", color=c, ms=4, label=f)
    ax[1].plot(nn, g.dep[i] + 1.25 * np.log10(nn / n0), ":", color=c, lw=1)
    fit = np.polyfit(np.log10(g.nexp), np.log10(g.sig), 1, w=np.sqrt(g.n)) if len(g) > 2 else [np.nan]
    summ.append(dict(filter=f, nexp_max=int(b.nexp.max()), nexp_typical=n0, depth_typical=round(g.dep[i], 2),
                     depth_deepest=round(g.dep.iloc[-1], 2), slope=round(fit[0], 3),
                     apcorr=round(json.load(open(f"{q}/{l}_apcorr.json"))["apcorr_r3_over_r10"], 3)))
ax[0].set(xscale="log", yscale="log", xlabel="exposures per pixel (NEXP)", ylabel=r"$\sigma$ in r = 0.33$''$ aperture [MJy/sr·px]",
          title=r"aperture noise vs depth (dashed: $\propto N^{-1/2}$)")
ax[1].set(xscale="log", xlabel="exposures per pixel (NEXP)", ylabel=r"5$\sigma$ point source, AB (aperture-corrected)",
          title=r"depth vs NEXP (dotted: ideal +1.25 log$_{10}$N)"); ax[1].invert_yaxis()
for a in ax: a.legend(fontsize=8); a.grid(alpha=.3)
fig.suptitle("PID 1084 deep 1 deg$^2$ mosaics (roman-mosaic --saturated-as-jump, 2026-12-11)")
fig.tight_layout(); fig.savefig(f"{fd}/money_depth_vs_nexp.png", dpi=140)
pd.DataFrame(summ).to_csv(f"{fd}/depth_summary.csv", index=False); print(pd.DataFrame(summ).to_string())
# depth maps + previews
fig, ax = plt.subplots(2, 5, figsize=(20, 8.4))
for j, l in enumerate(labs):
    h = fits.open(f"{q}/{l}_bin8.fits"); S, N = h[0].data, h[1].data
    b = pd.read_csv(f"{q}/{l}_blocks.csv"); dm = np.full((N.shape[0] // 64 + 1, N.shape[1] // 64 + 1), np.nan)
    dm[b.y0 // 512, b.x0 // 512] = b.depth5_ab
    v = np.nanpercentile(S, [20, 99.7]); s = np.arcsinh((S - v[0]) / (v[1] - v[0]) * 30) / np.arcsinh(30)
    ax[0, j].imshow(s, origin="lower", cmap="gray_r", vmin=0, vmax=1); ax[0, j].set_title(l.split("_")[1] + " (bin 8, asinh)")
    im = ax[1, j].imshow(dm, origin="lower", cmap="viridis_r", extent=[0, N.shape[1], 0, N.shape[0]],
                         vmin=np.nanpercentile(dm, 2), vmax=np.nanpercentile(dm, 98))
    plt.colorbar(im, ax=ax[1, j], fraction=.046, label=r"5$\sigma$ AB"); ax[1, j].set_title("depth per 512$^2$ block (56$''$)")
    for a in ax[:, j]: a.set_xticks([]); a.set_yticks([])
fig.suptitle("PID 1084 deep 1° × 1°: images and 5σ depth maps (grid axes; white = mixed-NEXP or no-data blocks)")
fig.tight_layout(); fig.savefig(f"{fd}/depth_maps.png", dpi=90)
