"""Dragon's-breath RGB composite, program 1020, WFI06 (F106/F129/F158).

Cutouts are IRAF/DS9-style sections [x1:x2,y1:y2] (1-based, inclusive), converted
to numpy [y1-1:y2, x1-1:x2]. Stretch: clip 1..25 DN/s, then sqrt.
Usage: python -I composite.py L2_DIR OUT_DIR
"""
import sys, os, json
import numpy as np, asdf
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import shift as ndshift

plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "dejavuserif"})
l2, out = sys.argv[1], sys.argv[2]; os.makedirs(out, exist_ok=True)
# Reference section (F129) as given; the other bands are offset by the integer
# star-centroid shift measured below (no resampling).
REF = (801, 1301, 1, 501)  # x1,x2,y1,y2 (user gave numpy [rows 1:501, cols 801:1301])
BANDS = [
    ("r0102001002001003001_0004_wfi06_f106_cal.asdf", "F106"),
    ("r0102001002001004001_0004_wfi06_f129_cal.asdf", "F129"),
    ("r0102001002001005001_0004_wfi06_f158_cal.asdf", "F158"),
]
from photutils.detection import DAOStarFinder
from scipy.spatial import cKDTree
import warnings; warnings.filterwarnings("ignore")
def stars(d):
    b = np.nan_to_num(d[0:800, 600:1500]); b = b - np.median(b)
    t = DAOStarFinder(fwhm=2.0, threshold=30 * np.median(np.abs(b)))(b)
    return np.c_[t["xcentroid"], t["ycentroid"]]
LO, HI = 1.0, 25.0
cuts, meta = [], {}
full = {}
for fn, band in BANDS:
    with asdf.open(os.path.join(l2, fn), lazy_load=False) as af:
        d = np.array(af["roman"]["data"], dtype=float)
        dq = np.array(af["roman"]["dq"])
        m = af["roman"]["meta"]
        meta[band] = dict(file=fn, exptime=float(m["exposure"]["exposure_time"]),
                          start=str(m["exposure"]["start_time"]))
    # display-only: fill DQ-flagged / non-finite pixels with the local 3x3 median
    from scipy.ndimage import median_filter
    bad = (dq != 0) | ~np.isfinite(d)
    bad &= (dq & 2) == 0          # keep saturated cores (DQ bit 2)
    d = np.where(np.isfinite(d), d, 0.0); d[bad] = median_filter(d, 3)[bad]
    meta[band]["n_filled"] = int(bad.sum())
    full[band] = d
cref = stars(full["F129"])
for fn, band in BANDS:
    dx = dy = 0.0
    if band != "F129":
        c = stars(full[band]); dd, j = cKDTree(cref).query(c, distance_upper_bound=8)
        ok = np.isfinite(dd); dx, dy = np.median(c[ok] - cref[j[ok]], 0)
        meta[band].update(n_stars=int(ok.sum()), shift_dx=float(dx), shift_dy=float(dy))
    ix, iy = int(round(dx)), int(round(dy)); x1, x2, y1, y2 = REF
    meta[band]["section"] = f"[{x1+ix}:{x2+ix},{y1+iy}:{y2+iy}]"
    cuts.append(np.nan_to_num(full[band][y1 - 1 + iy:y2 + iy, x1 - 1 + ix:x2 + ix]))
    print(band, "shift (%.2f, %.2f) -> section" % (dx, dy), meta[band]["section"])

def stretch(a): return np.sqrt(np.clip((a - LO) / (HI - LO), 0, 1))
rgb = np.dstack([stretch(cuts[2]), stretch(cuts[1]), stretch(cuts[0])])  # R=F158 G=F129 B=F106

PIX = 0.11  # arcsec / px
def decorate(ax, label=None, color="w"):
    ax.set_xticks([]); ax.set_yticks([])
    n = rgb.shape[1]; L = 10 / PIX  # 10 arcsec bar
    ax.plot([n - 30 - L, n - 30], [25, 25], color=color, lw=2)
    ax.text(n - 30 - L / 2, 33, '10"', color=color, ha="center", va="bottom", fontsize=11)
    if label: ax.text(12, rgb.shape[0] - 14, label, color=color, va="top", fontsize=13)

# 1) money plot
fig, ax = plt.subplots(figsize=(7.2, 7.2), dpi=200)
ax.imshow(rgb, origin="lower", interpolation="nearest"); decorate(ax)
ax.text(12, rgb.shape[0] - 14, "Roman WFI06  ·  PID 1020", color="w", va="top", fontsize=12)
for i, (b, col) in enumerate((("F106", "#6fa8ff"), ("F129", "#7dff7d"), ("F158", "#ff6f6f"))):
    ax.text(12, 14 + 22 * (2 - i), b, color=col, fontsize=12, fontweight="bold")
fig.subplots_adjust(0, 0, 1, 1); fig.savefig(f"{out}/dragons_breath_rgb.png"); plt.close(fig)

# 2) per-band panels + composite
fig, axs = plt.subplots(1, 4, figsize=(16, 4.3), dpi=150)
for ax, c, b in zip(axs, cuts, ("F106 (blue)", "F129 (green)", "F158 (red)")):
    ax.imshow(stretch(c), origin="lower", cmap="gray", interpolation="nearest"); decorate(ax, b)
axs[3].imshow(rgb, origin="lower", interpolation="nearest"); decorate(axs[3], "RGB")
fig.suptitle("Dragon's breath, WFI06: 1–25 DN/s, sqrt stretch", fontsize=13)
fig.tight_layout(); fig.savefig(f"{out}/dragons_breath_panels.png"); plt.close(fig)
json.dump(meta, open(f"{out}/dragons_breath_meta.json", "w"), indent=1)
print("wrote", out)
