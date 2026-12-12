"""QA of one finished PID 1084 deep 1 deg^2 mosaic filter (satjump run, 2026-12-11).

Usage: python -I scripts/deep1084/qa_filter.py FILTERDIR OUTDIR [OLD_FILTERDIR]

Writes to OUTDIR:
  <label>_bin8.fits         SCI (block mean, NaN-aware) + NEXP (block median) at bin 8
  <label>_blocks.csv        per 512x512 block: median NEXP, pixel sigma, random-aperture sigma, 5 sigma depth
  <label>_apcorr.json       aperture correction r=3 px -> r=10 px from bright isolated stars
  <label>_streak.png        (F184 only, if OLD_FILTERDIR) stamp at the known CR streak, old vs new mosaic

Method (per block): mask sources (> 3 sigma, dilated 4 px), put up to 300 random r=3 px (0.33")
apertures on fully unmasked pixels, sigma_ap = 1.4826*MAD of their sums. This includes the pixel-to-pixel
correlation the resampling adds, which a plain pixel sigma * sqrt(area) misses.
5 sigma AB = -2.5 log10(5 sigma_ap * pix_sr * 1e6 / apcorr / 3631).
"""
import csv, json, os, sys, warnings
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage as ndi
warnings.simplefilter("ignore", RuntimeWarning)

d, out = sys.argv[1].rstrip("/"), sys.argv[2]
old = sys.argv[3].rstrip("/") if len(sys.argv) > 3 else None
os.makedirs(out, exist_ok=True)
label = os.path.basename(d)
hdul = fits.open(f"{d}/{label}_bin1.fits", memmap=True)
S, N = hdul[0].data, hdul["NEXP"].data
h = hdul[0].header; w = WCS(h)
ny, nx = S.shape
pix_deg = float(np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix))))
pix_sr = (pix_deg * np.pi / 180) ** 2
mad = lambda a: 1.4826 * np.nanmedian(np.abs(a - np.nanmedian(a)))
rng = np.random.default_rng(1084)
R = 3.0
yy, xx = np.mgrid[-3:4, -3:4]; disk = (xx**2 + yy**2) <= R**2

# ---- pass 1: bin8 + per-block noise --------------------------------------------------------------
B, BL = 8, 512
sb = np.full((ny // B, nx // B), np.nan, np.float32); nb = np.zeros_like(sb)
rows = []
for y0 in range(0, ny - BL + 1, BL):
    strip = np.array(S[y0:y0 + BL], dtype=np.float32); nst = np.array(N[y0:y0 + BL], dtype=np.float32)
    hb = BL // B
    sb[y0 // B:y0 // B + hb, :(nx // B)] = np.nanmean(strip[:, :nx // B * B].reshape(hb, B, nx // B, B), axis=(1, 3))
    nb[y0 // B:y0 // B + hb, :(nx // B)] = np.median(nst[:, :nx // B * B].reshape(hb, B, nx // B, B), axis=(1, 3))
    for x0 in range(0, nx - BL + 1, BL):
        a = strip[:, x0:x0 + BL]; n = nst[:, x0:x0 + BL]
        good = np.isfinite(a) & (n > 0)
        if good.mean() < 0.9:
            continue
        nmed = float(np.median(n[good]))
        if (n[good] != nmed).mean() > 0.3:      # mixed-depth block (footprint edge): skip
            continue
        s0, m0 = mad(a[good]), np.nanmedian(a[good])
        src = ndi.binary_dilation(np.nan_to_num(a - m0) > 3 * s0, iterations=4) | ~good
        sky = ~src
        ok = ndi.binary_erosion(sky, structure=disk)          # centres whose whole aperture is sky
        cy, cx = np.nonzero(ok[4:-4, 4:-4])
        if len(cy) < 300:
            continue
        k = rng.choice(len(cy), 300, replace=False)
        sums = np.array([a[cy[i] + 4 - 3:cy[i] + 4 + 4, cx[i] + 4 - 3:cx[i] + 4 + 4][disk].sum() for i in k])
        sums -= disk.sum() * np.median(a[sky])
        rows.append(dict(x0=x0, y0=y0, nexp=nmed, sky=float(np.median(a[sky])), pix_sigma=float(mad(a[sky])),
                         ap_sigma=float(mad(sums)), sky_frac=float(sky.mean())))
    print(f"strip {y0}/{ny}", flush=True)

hw = w[::B, ::B].to_header(); hw["BUNIT"] = "MJy/sr"
fits.HDUList([fits.PrimaryHDU(sb, hw), fits.ImageHDU(nb, hw, name="NEXP")]).writeto(f"{out}/{label}_bin8.fits", overwrite=True)

# ---- aperture correction from bright isolated stars in the deepest region ----------------------------
from photutils.detection import DAOStarFinder
from photutils.aperture import CircularAperture, CircularAnnulus, aperture_photometry
cyx = np.unravel_index(np.nanargmax(np.where(np.isfinite(nb), nb, 0)), nb.shape)
c0y, c0x = [int(np.clip(v * B - 2048, 0, s - 4096)) for v, s in zip(cyx, (ny, nx))]
img = np.array(S[c0y:c0y + 4096, c0x:c0x + 4096], dtype=float)
good = np.isfinite(img); sg, md = mad(img[good]), np.nanmedian(img[good])
t = DAOStarFinder(fwhm=2.0, threshold=50 * sg, exclude_border=True)(np.where(good, img - md, 0))
ratios = []
if t is not None and len(t) > 5:
    pos = np.transpose([t["x_centroid"], t["y_centroid"]])
    from scipy.spatial import cKDTree
    dd, _ = cKDTree(pos).query(pos, 2); iso = dd[:, 1] > 25
    pos = pos[iso]
    imgz = np.where(good, img, np.nan)
    def ph(r):
        p = aperture_photometry(imgz, CircularAperture(pos, r)); bk = aperture_photometry(imgz, CircularAnnulus(pos, 14, 18))
        return np.array(p["aperture_sum"] - bk["aperture_sum"] / CircularAnnulus(pos, 14, 18).area * np.pi * r * r)
    f3, f10 = ph(R), ph(10.0)
    m = np.isfinite(f3) & np.isfinite(f10) & (f10 > 0)
    ratios = (f3[m] / f10[m]).tolist()
apc = float(np.median(ratios)) if len(ratios) >= 5 else float("nan")
json.dump(dict(label=label, filter=h["FILTER"], apcorr_r3_over_r10=apc, n_stars=len(ratios),
               ratio_mad=float(mad(np.array(ratios))) if ratios else None, pix_arcsec=pix_deg * 3600),
          open(f"{out}/{label}_apcorr.json", "w"), indent=1)

with open(f"{out}/{label}_blocks.csv", "w", newline="") as fh:
    wr = csv.DictWriter(fh, fieldnames=list(rows[0]) + ["depth5_ab"]); wr.writeheader()
    for r in rows:
        fl = 5 * r["ap_sigma"] * pix_sr * 1e6 / (apc if np.isfinite(apc) else 1.0)
        r["depth5_ab"] = float(-2.5 * np.log10(fl / 3631.0)) if fl > 0 else np.nan
        wr.writerow(r)
print(f"{label}: {len(rows)} blocks, apcorr {apc:.3f} from {len(ratios)} stars")

# ---- F184 known streak: old (12-09 noclean) vs new ----------------------------------------------------
if old and h["FILTER"] == "F184":
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    from astropy.coordinates import SkyCoord; import astropy.units as u
    plt.rcParams.update({"font.family": "serif"})
    c = SkyCoord("17:42:07.861 +73:07:43.25", unit=(u.hourangle, u.deg))
    fig, ax = plt.subplots(1, 2, figsize=(9, 4.6))
    for a_, (p, ttl) in zip(ax, [(f"{old}/{os.path.basename(old)}_bin1.fits", "12-09 noclean (before)"),
                                 (f"{d}/{label}_bin1.fits", "12-11 deep1deg2 --saturated-as-jump")]):
        with fits.open(p, memmap=True) as f:
            ww = WCS(f[0].header); x, y = [int(round(float(v))) for v in ww.world_to_pixel(c)]
            st = np.array(f[0].data[y - 60:y + 61, x - 60:x + 61], dtype=float)
        a_.imshow(st, origin="lower", cmap="gray_r", vmin=np.nanpercentile(st, 5), vmax=np.nanpercentile(st, 99.5))
        a_.set_title(ttl, fontsize=10); a_.set_xticks([]); a_.set_yticks([])
    fig.suptitle("F184 at 17:42:07.86 +73:07:43.3 (CR on a SATURATED pixel, 0108406001001002001 SCA09); 13.2\" stamps")
    fig.tight_layout(); fig.savefig(f"{out}/{label}_streak.png", dpi=130)
