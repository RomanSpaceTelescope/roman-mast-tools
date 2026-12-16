"""romancal drizzle skycells (0.055") vs our roman-mosaic (0.110"), per cell, + optional reference drizzle run.

    python compare_cells.py RC_DIR MOSAIC_BIN1_FITS APCORR_JSON OUT_DIR [--ref RC_REF_DIR] [--cells a,b,...]

Per cell (same sky in both images):
  depth   : 5σ AB in r = 0.33" apertures (3 mosaic px, 6 drizzle px), σ = 1.4826 MAD of 3000 random
            apertures on source-free sky, apcorr r3->r10 from APCORR_JSON (the mosaic's; the same for both)
  stars   : r = 0.44" aperture - annulus 0.88-1.32" flux of bright isolated stars; drizzle/mosaic - 1
  sky     : median of each image on source-free pixels (MJy/sr)
  ref     : (optional) this run - reference run, same skycell grid: median, MAD (MJy/sr)
Writes compare_cells.csv, compare_cells.json, money plots compare_cells.png and cell_<name>.png (first cell).
"""
import argparse, glob, json, os
import numpy as np, pandas as pd
import roman_datamodels as rdm
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage as nd
from photutils.aperture import CircularAperture, CircularAnnulus, aperture_photometry
from photutils.detection import DAOStarFinder
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "dejavuserif"})

ap = argparse.ArgumentParser()
ap.add_argument("rc"); ap.add_argument("mosaic"); ap.add_argument("apcorr"); ap.add_argument("out")
ap.add_argument("--ref"); ap.add_argument("--cells")
a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
APC = json.load(open(a.apcorr))["apcorr_r3_over_r10"]
rng = np.random.default_rng(1)
hm = fits.open(a.mosaic, memmap=True); WM = WCS(hm[0].header)


def depth(sigma, pix):
    return -2.5 * np.log10(5 * sigma * (pix / 206265.) ** 2 * 1e6 / APC / 3631.)


def srcmask(img, ok):
    med = np.nanmedian(img[ok]); s = 1.4826 * np.nanmedian(np.abs(img[ok] - med))
    m = (img > med + 3 * s) | ~ok
    return nd.binary_dilation(m, iterations=4), med, s


def rand_sigma(img, mask, r, n=3000):
    ny, nx = img.shape; b = int(3 * r) + 2
    xs = rng.uniform(b, nx - b, n * 4); ys = rng.uniform(b, ny - b, n * 4)
    fr = nd.maximum_filter(mask.astype(np.uint8), size=int(2 * r) + 3)
    keep = fr[ys.astype(int), xs.astype(int)] == 0
    xs, ys = xs[keep][:n], ys[keep][:n]
    s = aperture_photometry(np.nan_to_num(img), CircularAperture(np.c_[xs, ys], r))["aperture_sum"].data
    return 1.4826 * np.median(np.abs(s - np.median(s))), len(s)


def phot(img, xy, r, r1, r2):
    t = aperture_photometry(np.nan_to_num(img), [CircularAperture(xy, r), CircularAnnulus(xy, r1, r2)])
    bk = t["aperture_sum_1"].data / (np.pi * (r2 ** 2 - r1 ** 2))
    return t["aperture_sum_0"].data - bk * np.pi * r ** 2


files = sorted(glob.glob(f"{a.rc}/*/*_coadd.asdf"))
if a.cells:
    want = set(a.cells.split(",")); files = [f for f in files if f.split("/")[-2] in want]
rows = []; first = None
for f in files:
    name = f.split("/")[-2]
    with rdm.open(f) as m:
        D = np.asarray(m.data, np.float32); Wt = np.asarray(m.weight, np.float32)
        WD = WCS(m.meta.wcs.to_fits_sip())
    okD = (Wt > 0) & np.isfinite(D)
    # mosaic cut-out covering the cell
    ny, nx = D.shape
    cx, cy = np.array([0, nx - 1, 0, nx - 1, nx / 2]), np.array([0, 0, ny - 1, ny - 1, ny / 2])
    r_, d_ = WD.all_pix2world(cx, cy, 0); mx, my = WM.all_world2pix(r_, d_, 0)
    x0, x1 = int(max(mx.min() - 5, 0)), int(mx.max() + 6); y0, y1 = int(max(my.min() - 5, 0)), int(my.max() + 6)
    M = np.asarray(hm[0].data[y0:y1, x0:x1], np.float32); N = np.asarray(hm[1].data[y0:y1, x0:x1], np.float32)
    WMc = WM.slice((slice(y0, y1), slice(x0, x1)))
    okM = (N > 0) & np.isfinite(M)
    # restrict both to the common footprint
    yy, xx = np.mgrid[0:M.shape[0], 0:M.shape[1]]
    rr, dd = WMc.all_pix2world(xx.ravel(), yy.ravel(), 0); px, py = WD.all_world2pix(rr, dd, 0)
    px, py = np.round(px).astype(int).reshape(M.shape), np.round(py).astype(int).reshape(M.shape)
    inD = (px >= 0) & (px < nx) & (py >= 0) & (py < ny)
    okM &= inD; okM[inD] &= okD[py[inD], px[inD]]
    mD, skyD, sD = srcmask(D, okD); mM, skyM, sM = srcmask(M, okM)
    sigD, nD = rand_sigma(D - skyD, mD, 6.0); sigM, nM = rand_sigma(M - skyM, mM, 3.0)
    # stars: detect on the mosaic, isolated, bright, inside both
    st = DAOStarFinder(fwhm=1.8, threshold=50 * sM)(np.where(okM, M - skyM, 0))
    row = dict(cell=name, nexp_med=float(np.median(N[okM])) if okM.any() else 0,
               sky_rc=float(skyD), sky_mos=float(skyM),
               sig_rc=float(sigD), sig_mos=float(sigM), depth_rc=float(depth(sigD, 0.055)),
               depth_mos=float(depth(sigM, 0.11)), n_rand=int(min(nD, nM)))
    if st is not None and len(st) > 5:
        xy = np.c_[st["xcentroid"], st["ycentroid"]]
        dmin = np.array([np.sort(np.hypot(*(xy - p).T))[1] for p in xy]) if len(xy) > 1 else np.inf
        sel = (dmin > 15) & (st["peak"] < 2000 * sM)
        xy = xy[sel]
        rr, dd = WMc.all_pix2world(xy[:, 0], xy[:, 1], 0); dx, dy = WD.all_world2pix(rr, dd, 0)
        inn = (dx > 30) & (dx < nx - 30) & (dy > 30) & (dy < ny - 30)
        fM = phot(M - skyM, xy[inn], 4, 8, 12) * 0.11 ** 2
        fD = phot(D - skyD, np.c_[dx, dy][inn], 8, 16, 24) * 0.055 ** 2
        g = (fM > 0) & (fD > 0)
        rat = fD[g] / fM[g] - 1
        row.update(n_stars=int(g.sum()), flux_ratio_med=float(np.median(rat)) if g.any() else np.nan,
                   flux_ratio_mad=float(1.4826 * np.median(np.abs(rat - np.median(rat)))) if g.any() else np.nan)
        if first is None: first = (name, D, M, okD, okM, fM[g], rat)
    if a.ref:
        rf = glob.glob(f"{a.ref}/{name}/*_coadd.asdf")
        if rf:
            with rdm.open(rf[0]) as m2:
                R = np.asarray(m2.data, np.float32); W2 = np.asarray(m2.weight, np.float32)
            o = okD & (W2 > 0) & ~mD; d = (D - R)[o]
            row.update(ref_diff_med=float(np.median(d)), ref_diff_mad=float(1.4826 * np.median(np.abs(d - np.median(d)))),
                       ref_wt_same=float(np.mean(W2[okD] == Wt[okD])))
    rows.append(row); print(row, flush=True)

t = pd.DataFrame(rows); t.to_csv(f"{a.out}/compare_cells.csv", index=False)
summ = dict(n_cells=len(t), depth_gain_med=float((t.depth_rc - t.depth_mos).median()),
            flux_ratio_med=float(t.flux_ratio_med.median()) if "flux_ratio_med" in t else None,
            n_stars=int(t.get("n_stars", pd.Series([0])).sum()))
if "ref_diff_med" in t: summ.update(ref_diff_med_med=float(t.ref_diff_med.median()), ref_diff_mad_med=float(t.ref_diff_mad.median()))
json.dump(summ, open(f"{a.out}/compare_cells.json", "w"), indent=1); print(summ)

# money plot
fig, ax = plt.subplots(1, 3, figsize=(17, 5))
ax[0].scatter(t.depth_mos, t.depth_rc, c=t.nexp_med, cmap="viridis", s=40)
lim = [t[["depth_mos", "depth_rc"]].min().min() - .1, t[["depth_mos", "depth_rc"]].max().max() + .1]
ax[0].plot(lim, lim, "k--", lw=1); ax[0].set_xlabel("roman-mosaic 5σ depth (AB)"); ax[0].set_ylabel("romancal drizzle 5σ depth (AB)")
ax[0].set_title(f"per cell, r = 0.33″; median Δ = {summ['depth_gain_med']:+.3f} mag")
if first is not None:
    ax[1].scatter(-2.5 * np.log10(first[5] * (1 / 206265.) ** 2 * 1e6 / 3631), first[6] * 100, s=6, alpha=.5)
    ax[1].axhline(0, c="k", lw=1); ax[1].set_ylim(-10, 10)
    ax[1].set_xlabel("star mag (r = 0.44″ aperture)"); ax[1].set_ylabel("drizzle / mosaic − 1 (%)")
    ax[1].set_title(f"cell {first[0]}: star fluxes")
if "flux_ratio_med" in t:
    ax[2].errorbar(range(len(t)), t.flux_ratio_med * 100, t.flux_ratio_mad * 100 / np.sqrt(t.n_stars.clip(1)), fmt="o")
    ax[2].axhline(0, c="k", lw=1); ax[2].set_xticks(range(len(t))); ax[2].set_xticklabels(t.cell.str[-6:], rotation=90, fontsize=7)
    ax[2].set_ylabel("median star flux drizzle / mosaic − 1 (%)"); ax[2].set_title("per cell")
fig.tight_layout(); fig.savefig(f"{a.out}/compare_cells.png", dpi=120)
if first is not None:
    name, D, M, okD, okM = first[:5]
    fig, ax = plt.subplots(1, 2, figsize=(13, 6.5))
    for x, img, ok, ttl in ((ax[0], D[2250:2750, 2250:2750], okD[2250:2750, 2250:2750], "romancal drizzle 0.055″"),
                            (ax[1], None, None, "roman-mosaic 0.110″")):
        if img is None:
            cy, cx = [s // 2 for s in M.shape]; img = M[cy - 125:cy + 125, cx - 125:cx + 125]
        v = np.nanpercentile(img, [5, 99.5]); x.imshow(img, origin="lower", cmap="gray", vmin=v[0], vmax=v[1]); x.set_title(f"{name}: {ttl}"); x.axis("off")
    fig.tight_layout(); fig.savefig(f"{a.out}/cell_{name}.png", dpi=110)
