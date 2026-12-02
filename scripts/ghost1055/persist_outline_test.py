"""Try outlines of the persistence (star-shaped, spikes along the PSF spikes) in F146 0003."""
import sys, numpy as np, asdf
from scipy import ndimage
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams["font.family"] = "serif"
G, out = sys.argv[1:3]; L = f"{G}/l2/01055/l2"
z = np.load(f"{G}/meas5/r0105501001001003001_0001_wfi09_f146_resid.npz")
sx, sy, xa, ya, spk = float(z["sx"]), float(z["sy"]), int(z["xa"]), int(z["ya"]), z["spk"]
def load(e):
    with asdf.open(f"{L}/r0105501001001003001_{e}_wfi09_f146_cal.asdf", lazy_load=False, memmap=False) as af:
        return np.asarray(af["roman"]["data"], float), np.asarray(af["roman"]["dq"])
off, dq = load("0003"); on, _ = load("0001")
h = 160; X0, X1, Y0, Y1 = int(sx) - h, int(sx) + h, int(sy) - h, int(sy) + h
o = off[Y0:Y1, X0:X1] - np.nanmedian(off); a = on[Y0:Y1, X0:X1]
yy, xx = np.mgrid[Y0:Y1, X0:X1]; rr = np.hypot(xx - sx, yy - sy)
for (mx, my, mr) in [(2275, 1815, 30), (2253, 1750, 22)]:
    o[np.hypot(xx - mx, yy - my) < mr] = np.nan
spk_c = spk[Y0 - ya:Y1 - ya, X0 - xa:X1 - xa]
sm = ndimage.gaussian_filter(np.nan_to_num(o), 1.5)
sig = 1.4826 * np.median(np.abs(sm[rr > 120] - np.median(sm[rr > 120])))
print("sigma smoothed", sig, "peak", sm[rr < 10].max() / sig)
fig, ax = plt.subplots(1, 3, figsize=(18, 6.3)); ext = (X0, X1, Y0, Y1)
for i, axx in enumerate(ax):
    axx.imshow(np.arcsinh(o / 0.05), origin="lower", cmap="magma", vmin=-1, vmax=6, extent=ext)
ax[0].contour(xx, yy, np.where(rr < 150, sm, 0), [2 * sig, 5 * sig], colors=["cyan", "w"], linewidths=[1.2, 1.5])
ax[0].set_title("A: smoothed 1.5 px, 2$\\sigma$ (cyan) and 5$\\sigma$ (white)")
spkd = ndimage.binary_dilation(spk_c, iterations=3) | (rr < 25)
ax[1].contour(xx, yy, np.where(spkd & (rr < 150), sm, 0), [2 * sig], colors="cyan", linewidths=1.2)
ax[1].set_title("B: 2$\\sigma$, only along PSF spike directions + core")
lvl = np.nanpercentile(a[(rr > 60) & (rr < 70)], 90)
ax[2].contour(xx, yy, ndimage.gaussian_filter(np.nan_to_num(a), 1.5), [lvl], colors="lime", linewidths=1.2)
ax[2].contour(xx, yy, np.where(rr < 150, sm, 0), [2 * sig], colors="cyan", linewidths=1.0)
ax[2].set_title("C: 0001 star image contour (green) vs persistence 2$\\sigma$ (cyan)")
fig.tight_layout(); fig.savefig(out, dpi=90)
