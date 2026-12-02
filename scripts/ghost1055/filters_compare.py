"""Halo-subtracted ghost region in F087 / F146 / F158 / F213 (exposure 0001), F146 circles overlaid."""
import sys, json, numpy as np
from scipy import ndimage
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams["font.family"] = "serif"
G, out = sys.argv[1:3]
C = json.load(open(f"{G}/orders/refined_circles_f146_0001.json")); cols = ["C3", "C2", "C0", "C1"]
fr = [("F087", "0105501001001002001_0001_wfi09_f087"), ("F146", "0105501001001003001_0001_wfi09_f146"),
      ("F158", "0105501001001014001_0001_wfi09_f158"), ("F213", "0105501001001001001_0001_wfi09_f213")]
fig, axs = plt.subplots(2, 2, figsize=(16, 12))
for ax, (f, lab) in zip(axs.flat, fr):
    z = np.load(f"{G}/meas5/r{lab}_resid.npz")
    cut, mod0, spk = z["cut"], z["model"], z["spk"]; xa, ya = int(z["xa"]), int(z["ya"])
    sx, sy = float(z["sx"]), float(z["sy"])
    good = (cut != 0) & ~spk
    D = ndimage.median_filter(np.where(good, cut - mod0, 0.0), 7)
    X0, X1, Y0, Y1 = int(sx) - 120, int(sx) + 900, int(sy) - 560, int(sy) + 160
    d = np.where(good, D, np.nan)[Y0 - ya:Y1 - ya, X0 - xa:X1 - xa]
    # common relative stretch: scale by the residual level in the order-1 annulus-free sky
    ref = np.nanpercentile(d, 99.0)
    ax.imshow(np.arcsinh(d / (0.02 * ref)), origin="lower", cmap="gray_r", vmin=-2, vmax=np.arcsinh(1 / 0.02) * 0.75,
              extent=(X0, X1, Y0, Y1))
    for c, col in zip(C, cols):
        x, y, R = c["refined"]
        ax.add_patch(plt.Circle((x - 2232.46 + sx, y - 1854.09 + sy), R, fill=False, color=col, lw=1.2, ls="--"))
    ax.plot(sx, sy, "b+", ms=14); ax.set_title(f"{f}  (F146 circles dashed)"); ax.set_xlim(X0, X1); ax.set_ylim(Y0, Y1)
fig.suptitle("Ghost pattern by filter, halo subtracted, same position (WFI09, exposure 0001)", fontsize=14)
fig.tight_layout(); fig.savefig(out, dpi=80)
