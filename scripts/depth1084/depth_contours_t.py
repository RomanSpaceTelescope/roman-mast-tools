"""5-sigma depth map + DS9 fk5 contour .reg (for Pixel Clarity) from an EXPOSURE-TIME map.

    python depth_contours_t.py EXPTIME_FITS BLOCKS_CSV APCORR_JSON FILTER OUT_DIR [--t0 294.11]

Noise model: log10 sigma_ap = a + b log10 N, fitted (sqrt(N) weights) on the measured
blocks of a QA run (BLOCKS_CSV, whose nexp are all t0-second exposures in the fit range),
applied with N_eff = t / t0. So a 601 s exposure counts as 2.04 short ones, which NEXP
does not do (F158 = 189 x 294 s + 24 x 601 s).
Depth = -2.5 log10(5 sigma_ap * pix_sr * 1e6 / apcorr / 3631), r = 0.33" aperture, apcorr to r = 10 px.
Writes depth5_<F>_bin<B>.fits, depth_<F>.reg (sigma 2 px, 0.25 mag),
depth_<F>_coarse.reg (sigma 8 px, 0.5 mag, <= 60 vertices/contour), a PNG and area(depth >= m).
"""
import argparse, json, os
import numpy as np, pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter
from skimage.measure import find_contours
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams["font.family"] = "serif"

ap = argparse.ArgumentParser()
for k in ("exptime", "blocks", "apcorr", "filter", "out"):
    ap.add_argument(k)
ap.add_argument("--t0", type=float, default=294.11)
a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
COL = ["red", "orange", "yellow", "green", "cyan", "blue", "magenta", "white"]

b = pd.read_csv(a.blocks); apc = json.load(open(a.apcorr))["apcorr_r3_over_r10"]
b = b[(b.nexp >= 1) & np.isfinite(b.depth5_ab) & (b.ap_sigma > 0)]
bs, a0 = np.polyfit(np.log10(b.nexp), np.log10(b.ap_sigma), 1, w=np.sqrt(b.nexp))
pix_sr = (0.11 / 206265.) ** 2
def d5(n):
    with np.errstate(all="ignore"):
        return -2.5 * np.log10(5 * 10 ** (a0 + bs * np.log10(n)) * pix_sr * 1e6 / apc / 3631.)

h = fits.open(a.exptime); t = np.nan_to_num(h[0].data.astype(np.float32)); wcs = WCS(h[0].header).celestial
binpx = abs(wcs.proj_plane_pixel_scales()[0].to_value("arcsec"))
neff = t / a.t0
print(f"{a.filter}: fit b={bs:.3f} a={a0:.3f}; map {t.shape}, {binpx:.3f}\"/px, t max {t.max():.0f} s (N_eff {neff.max():.1f})")

def make(sm, step, nv, suf):
    ns = gaussian_filter(neff, sm); ns[neff <= 0] = 0
    D = np.where(ns > 0.5, d5(np.maximum(ns, 1e-3)), np.nan).astype(np.float32)
    lo, hi = np.floor(np.nanmin(D) / step) * step, np.nanmax(D)
    levels = np.arange(lo + step, hi, step)
    lines = ["# Region file format: DS9 version 4.1",
             f"# {a.filter} 5sigma AB depth (r=0.33\" ap, apcorr), model of exposure time, smooth {sm} px, step {step}",
             "global width=2 font=\"helvetica 12 bold\"", "fk5"]
    paths = []; Dz = np.nan_to_num(D, nan=0)
    for k, lv in enumerate(levels):
        c = COL[k % len(COL)]
        for p in find_contours(Dz, lv):
            if len(p) < 10: continue
            p = p[:: max(1, len(p) // nv)]; paths.append((lv, p))
            r, d = wcs.pixel_to_world_values(p[:, 1], p[:, 0])
            lines.append("polygon(" + ",".join(f"{x:.6f},{y:.6f}" for x, y in zip(r, d)) + f") # color={c} text={{{lv:.2f}}}")
    fn = f"{a.out}/depth_{a.filter}{suf}.reg"; open(fn, "w").write("\n".join(lines) + "\n")
    print(f"  {fn}: {len(levels)} levels {levels.min():.2f}..{levels.max():.2f}, {len(lines)-4} polygons, {os.path.getsize(fn)/1e6:.2f} MB")
    return D, levels, paths

D, levels, _ = make(2, 0.25, 400, "")
Dc, levc, pc = make(8, 0.5, 60, "_coarse")
hd = wcs.to_header(); hd["BUNIT"] = "mag"; hd["COMMENT"] = "5sigma AB depth from exposure time (N_eff=t/t0)"
binf = int(round(binpx / 0.11))
fits.PrimaryHDU(D, hd).writeto(f"{a.out}/depth5_{a.filter}_bin{binf}.fits", overwrite=True)

parea = (binpx / 3600) ** 2
area = {f"{m:.2f}": float((D >= m).sum() * parea) for m in np.arange(np.ceil(np.nanmin(D) * 4) / 4, np.nanmax(D), .25)}
json.dump(area, open(f"{a.out}/area_deg2_deeper_than_{a.filter}.json", "w"), indent=1)

# money plot: depth map + coarse contours | area deeper than m | noise model vs measured blocks
fig, ax = plt.subplots(1, 3, figsize=(19, 6), gridspec_kw=dict(width_ratios=[1.3, 1, 1]))
im = ax[0].imshow(D, origin="lower", cmap="viridis", interpolation="nearest")
for lv, p in pc:
    ax[0].plot(p[:, 1], p[:, 0], c="w", lw=.6)
plt.colorbar(im, ax=ax[0], label="5σ AB depth (mag)"); ax[0].set_title(f"{a.filter}: depth from exposure time, contours every 0.5 mag")
ax[0].set_xticks([]); ax[0].set_yticks([])
m = np.array([float(k) for k in area]); ax[1].plot(m, list(area.values()), "k-o", ms=3)
ax[1].set_yscale("log"); ax[1].set_xlabel("5σ AB depth m"); ax[1].set_ylabel("area deeper than m (deg²)"); ax[1].grid(alpha=.3)
ax[2].scatter(b.nexp, b.depth5_ab, s=5, alpha=.4, label="measured blocks (deep box)")
nn = np.logspace(0, np.log10(max(neff.max(), b.nexp.max())), 60); ax[2].plot(nn, d5(nn), "r", label=f"model σ∝N^{bs:.2f}")
ax[2].invert_yaxis(); ax[2].set_xscale("log"); ax[2].set_xlabel(f"N_eff = t / {a.t0:.0f} s"); ax[2].set_ylabel("5σ AB"); ax[2].legend()
fig.tight_layout(); fig.savefig(f"{a.out}/depth_{a.filter}_money.png", dpi=110)
print(f"  deepest {np.nanmax(D):.2f}, area {np.isfinite(D).sum()*parea:.2f} deg2")
