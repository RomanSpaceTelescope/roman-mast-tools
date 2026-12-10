"""Stamps of stars whose r=4 px flux changes between two mosaic runs (PID 1084 F184 crop)."""
import sys, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from astropy.io import fits
from photutils.detection import DAOStarFinder
from photutils.aperture import CircularAperture, CircularAnnulus, aperture_photometry
plt.rcParams.update({"font.family": "serif"})
D = "/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/outlier_test_f184"
A, Bn, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
ld = lambda k: fits.open(f"{D}/{k}/filter_F184_n108/filter_F184_n108_bin1.fits")
ha, hb = ld(A), ld(Bn); a, b = ha[0].data.astype(float), hb[0].data.astype(float); n = hb[1].data
good = np.isfinite(a) & np.isfinite(b) & (n > 0)
mad = lambda x: 1.4826 * np.nanmedian(np.abs(x - np.nanmedian(x)))
med = np.median(b[good]); s = mad(b[good])
tab = DAOStarFinder(fwhm=2.5, threshold=30 * s, exclude_border=True)(np.where(good, b - med, 0))
pos = np.transpose([tab["x_centroid"], tab["y_centroid"]])
def phot(img, r):
    img = np.where(good, img, np.nan); ap, an = CircularAperture(pos, r), CircularAnnulus(pos, 8, 12)
    t = aperture_photometry(img, ap); k = aperture_photometry(img, an)
    return np.array(t["aperture_sum"] - k["aperture_sum"] / an.area * ap.area)
fa, fb = phot(a, 4), phot(b, 4); fa2, fb2 = phot(a, 2), phot(b, 2)
ok = np.isfinite(fa) & np.isfinite(fb) & (fb > 0); r = fa / fb; r2 = fa2 / fb2
pk = np.array([np.nanmax(b[int(y)-2:int(y)+3, int(x)-2:int(x)+3]) for x, y in pos])
sel = np.where(ok & (np.abs(r - 1) > 0.002) & (fb > 1))[0]
sel = sel[np.argsort(-fb[sel])][:12]
print(f"{len(pos)} stars; |dF|>0.2 % and F>1: {(ok & (np.abs(r-1)>0.002) & (fb>1)).sum()}")
print(" x      y      F_b     r4(a/b)  r2(a/b)  peak   nexp")
for i in sel:
    x, y = pos[i]; print(f"{x:6.0f} {y:6.0f} {fb[i]:9.1f} {r[i]:.4f}  {r2[i]:.4f}  {pk[i]:8.2f} {n[int(y), int(x)]:.0f}")
h = 15; fig, ax = plt.subplots(len(sel), 3, figsize=(7, 2.3 * len(sel)))
for row, i in zip(np.atleast_2d(ax), sel):
    x, y = (int(round(v)) for v in pos[i]); sa, sb = a[y-h:y+h+1, x-h:x+h+1], b[y-h:y+h+1, x-h:x+h+1]
    v = np.nanpercentile(sb, 99.5)
    row[0].imshow(np.arcsinh((sa - med) / s), origin="lower", cmap="gray_r", vmin=0, vmax=np.arcsinh((v - med) / s))
    row[1].imshow(np.arcsinh((sb - med) / s), origin="lower", cmap="gray_r", vmin=0, vmax=np.arcsinh((v - med) / s))
    d = (sa - sb) / s; m = np.nanmax(np.abs(d)) or 1
    row[2].imshow(d, origin="lower", cmap="RdBu_r", vmin=-m, vmax=m)
    row[0].set_ylabel(f"F={fb[i]:.0f}\nr4={r[i]:.4f}", fontsize=8)
    row[2].set_title(f"({A}−{Bn})/σ  max {m:.0f}", fontsize=8)
    for c in row: c.set_xticks([]); c.set_yticks([])
np.atleast_2d(ax)[0, 0].set_title(A); np.atleast_2d(ax)[0, 1].set_title(Bn)
fig.tight_layout(); fig.savefig(f"{OUT}/stars_{A}_vs_{Bn}.png", dpi=110)
