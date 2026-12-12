"""Compare roman-mosaic baseline vs --outlier-reject on the 6' F184 crop (PID 1084)."""
import json, sys, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from astropy.io import fits; from astropy.wcs import WCS
from astropy.coordinates import SkyCoord; import astropy.units as u
from scipy import ndimage as ndi
from photutils.detection import DAOStarFinder
from photutils.aperture import CircularAperture, CircularAnnulus, aperture_photometry
plt.rcParams.update({"font.family": "serif"})
D = "/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/outlier_test_f184"; A, Bn, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
f = lambda k: fits.open(f"{D}/{k}/filter_F184_n108/filter_F184_n108_bin1.fits")
hb, ho = f(A), f(Bn)
B, O = hb[0].data.astype(float), ho[0].data.astype(float)
NB, NO = hb[1].data, ho[1].data; w = WCS(hb[0].header)
good = np.isfinite(B) & np.isfinite(O) & (NB > 0)
mad = lambda a: 1.4826 * np.nanmedian(np.abs(a - np.nanmedian(a)))
# sky mask: drop sources (>3 sigma, dilated)
sig0 = mad(O[good]); med0 = np.nanmedian(O[good])
src = ndi.binary_dilation(np.nan_to_num(O - med0) > 3 * sig0, iterations=6)
sky = good & ~src
res = {"sky_sigma_base": mad(B[sky]), "sky_sigma_outlier": mad(O[sky]),
       "sky_median_base": float(np.median(B[sky])), "sky_median_outlier": float(np.median(O[sky]))}
s = res["sky_sigma_outlier"]
# local noise map (NEXP-aware) via sky sigma * sqrt(median nexp / nexp)
nmed = np.median(NO[good]); sigmap = s * np.sqrt(nmed / np.maximum(NO, 1))
dlt = np.where(good, B - O, 0)
art = dlt > 10 * sigmap
lab, n = ndi.label(art); res["n_artifacts_base_minus_outlier_gt10sig"] = int(n)
res["n_artifact_px"] = int(art.sum())
neg = dlt < -10 * sigmap; res["n_px_outlier_brighter_gt10sig"] = int(neg.sum())
# >10 sigma compact positive features in each image NOT in the other = isolated hot spots
# stars: detect on outlier image, aperture r=4 px, annulus 8-12
fnd = DAOStarFinder(fwhm=2.5, threshold=30 * s, exclude_border=True)
tab = fnd(np.where(good, O - res["sky_median_outlier"], 0))
pos = np.transpose([tab["x_centroid"], tab["y_centroid"]])
ap, an = CircularAperture(pos, 4), CircularAnnulus(pos, 8, 12)
def phot(img):
    img = np.where(good, img, np.nan)
    t = aperture_photometry(img, ap); bk = aperture_photometry(img, an)
    return np.array(t["aperture_sum"] - bk["aperture_sum"] / an.area * ap.area)
fb, fo = phot(B), phot(O); ok = np.isfinite(fb) & np.isfinite(fo) & (fo > 0)
r = fb[ok] / fo[ok]; fl = fo[ok]
bright = fl > np.percentile(fl, 80)
res.update(n_stars=int(ok.sum()), ratio_median_all=float(np.median(r)),
           ratio_median_bright20pct=float(np.median(r[bright])),
           ratio_scatter_bright=float(mad(r[bright])),
           ratio_min_bright=float(r[bright].min()))
import os
jp = f"{D}/{Bn}/filter_F184_n108/filter_F184_n108_outliers.json"
res["outliers_json"] = json.load(open(jp)) if os.path.exists(jp) else None
json.dump(res, open(f"{OUT}/compare_{A}_vs_{Bn}.json", "w"), indent=1, default=float); print(json.dumps(res, indent=1, default=float))
# --- figures
x0, y0 = w.world_to_pixel(SkyCoord("17:42:07.861 +73:07:43.25", unit=(u.hourangle, u.deg)))
x0, y0 = int(x0), int(y0); h = 60
vl = dict(vmin=med0 - 3 * s, vmax=med0 + 20 * s, cmap="gray_r", origin="lower")
fig, ax = plt.subplots(1, 3, figsize=(12, 4.2))
for a, im, t in zip(ax, [B, O, B - O], [A, Bn, f"{A} − {Bn}"]):
    st = im[y0-h:y0+h, x0-h:x0+h]
    a.imshow(st, **(vl if "−" not in t else dict(vmin=-5*s, vmax=20*s, cmap="RdBu_r", origin="lower")))
    a.set_title(t); a.set_xticks([]); a.set_yticks([])
fig.suptitle("F184 streak 17:42:07.86 +73:07:43.3 (CR flagged SATURATED, one input)"); fig.tight_layout()
fig.savefig(f"{OUT}/streak_{A}_vs_{Bn}.png", dpi=130)
fig, ax = plt.subplots(1, 3, figsize=(15, 5))
ax[0].imshow(np.where(good, dlt / sigmap, np.nan), vmin=-5, vmax=10, cmap="RdBu_r", origin="lower")
ax[0].set_title(f"({A} − {Bn})/σ   {n} features >10σ")
op = f"{D}/{Bn}/filter_F184_n108/filter_F184_n108_outliers_bin8.fits"
ob = fits.getdata(op) if os.path.exists(op) else np.zeros((2, 2))
ax[1].imshow(ob, origin="lower", cmap="magma", vmax=np.percentile(ob[ob > 0], 99) if (ob > 0).any() else 1)
ax[1].set_title("rejected input px per bin-8 cell")
ax[2].semilogx(fl, r, ".", ms=3); ax[2].axhline(1, c="k", lw=.8)
ax[2].set_ylim(0.95, 1.05); ax[2].set_xlabel("aperture flux (outlier run, MJy/sr·px)"); ax[2].set_ylabel(f"flux {A} / {Bn}")
ax[2].set_title(f"{ok.sum()} stars, r=4 px; bright-20% median {np.median(r[bright]):.4f}")
for a in ax[:2]: a.set_xticks([]); a.set_yticks([])
fig.tight_layout(); fig.savefig(f"{OUT}/money_{A}_vs_{Bn}.png", dpi=120)
