"""Per-filter 5-sigma depth map from NEXP + contours as DS9 fk5 .reg for Pixel Clarity.
usage: depth_contours.py QA_DIR OUT_DIR   (QA_DIR = <mosaics>/qa)"""
import sys, glob, json, os, numpy as np, pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter
from skimage.measure import find_contours
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams["font.family"] = "serif"
qa, out = sys.argv[1:3]
SM = float(sys.argv[3]) if len(sys.argv) > 3 else 2; STEP = float(sys.argv[4]) if len(sys.argv) > 4 else .25; NV = int(sys.argv[5]) if len(sys.argv) > 5 else 400; SUF = sys.argv[6] if len(sys.argv) > 6 else ""; os.makedirs(out, exist_ok=True)
COL = ["red", "orange", "yellow", "green", "cyan", "blue", "magenta", "white"]
fig, axs = plt.subplots(2, 5, figsize=(22, 9)); area = {}
for i, bf in enumerate(sorted(glob.glob(f"{qa}/*_bin8.fits"))):
    lab = os.path.basename(bf)[:-10]; flt = lab.split("_")[1]
    b = pd.read_csv(f"{qa}/{lab}_blocks.csv"); apc = json.load(open(f"{qa}/{lab}_apcorr.json"))["apcorr_r3_over_r10"]
    b = b[(b.nexp >= 1) & np.isfinite(b.depth5_ab) & (b.ap_sigma > 0)]
    x, y = np.log10(b.nexp), np.log10(b.ap_sigma); w = np.sqrt(b.nexp)
    bs, a = np.polyfit(x, y, 1, w=w)
    res = y - (a + bs * x)  # dex
    h = fits.open(bf); nexp = np.nan_to_num(h[1].data.astype(float)); wcs = WCS(h[1].header)
    pix_sr = (0.11 / 206265.) ** 2
    def d5(n):
        with np.errstate(all="ignore"):
            return -2.5 * np.log10(5 * 10 ** (a + bs * np.log10(n)) * pix_sr * 1e6 / apc / 3631.)
    ns = gaussian_filter(nexp, SM); ns[nexp == 0] = 0
    D = np.where(ns > 0.5, d5(np.maximum(ns, 1e-3)), np.nan)
    hd = wcs.to_header(); hd["BUNIT"] = "mag"; hd["COMMENT"] = "5sigma AB depth, r=0.33 arcsec ap + apcorr, model of NEXP"
    fits.PrimaryHDU(D.astype(np.float32), hd).writeto(f"{out}/depth5_{flt}_bin8{SUF}.fits", overwrite=True)
    lo, hi = np.floor(np.nanmin(D) / STEP) * STEP, np.nanmax(D)
    levels = np.arange(lo + STEP, hi, STEP); lines = ["# Region file format: DS9 version 4.1", "global width=2", "fk5"]
    ax = axs[0, i]; ax.imshow(D, origin="lower", cmap="viridis"); ax.set_title(f"{flt} 5σ depth (AB)"); ax.axis("off")
    for k, lv in enumerate(levels):
        c = COL[k % len(COL)]
        for p in find_contours(np.nan_to_num(D, nan=0), lv):
            if len(p) < 10: continue
            p = p[:: max(1, len(p) // NV)]; ax.plot(p[:, 1], p[:, 0], c="w", lw=.5)
            sky = wcs.pixel_to_world_values(p[:, 1], p[:, 0])
            pts = ",".join(f"{r:.6f},{d:.6f}" for r, d in zip(*sky))
            lines.append(f"polygon({pts}) # color={c} text={{{lv:.2f}}}")
    open(f"{out}/depth_{flt}{SUF}.reg", "w").write("\n".join(lines) + "\n")
    ok = np.isfinite(D); parea = (0.88 / 3600) ** 2
    ax2 = axs[1, i]; ax2.scatter(b.nexp, b.depth5_ab, s=4, alpha=.4); nn = np.logspace(0, np.log10(nexp.max()), 50)
    ax2.plot(nn, d5(nn), "r"); ax2.invert_yaxis(); ax2.set_xscale("log"); ax2.set_xlabel("NEXP"); ax2.set_ylabel("5σ AB")
    ax2.set_title(f"σ∝N^{bs:.2f}, rms {res.std():.2f} dex", fontsize=9)
    area[flt] = {f"{lv:.2f}": float((D >= lv).sum() * parea) for lv in np.arange(np.ceil(lo * 4) / 4, hi, .25)}
    print(flt, f"b={bs:.3f} a={a:.3f} resid rms={res.std():.3f} dex, depth {np.nanmin(D):.2f}..{np.nanmax(D):.2f}, {len(levels)} levels")
fig.tight_layout(); fig.savefig(f"{out}/depth_contours_money{SUF}.png", dpi=110)
json.dump(area, open(f"{out}/area_deg2_deeper_than.json", "w"), indent=1)
