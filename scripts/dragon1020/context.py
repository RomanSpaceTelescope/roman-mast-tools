"""Focal-plane context figure: 18-SCA RGB (F158/F129/F106, exp 0004, PID 1020
pass 2) in the fixed WFI layout, with a box on WFI06 and a full-res inset of
the dragon's-breath cutout. Same stretch as composite.py (1..25 DN/s, sqrt).
Usage: python -I context.py L2_DIR OUT_DIR [BIN]
"""
import sys, os, glob
import numpy as np, asdf
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, ConnectionPatch
from scipy.ndimage import median_filter
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))
from roman_phot import _WFI_SCA_LAYOUT

plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "dejavuserif"})
l2, out = sys.argv[1], sys.argv[2]; B = int(sys.argv[3]) if len(sys.argv) > 3 else 8
os.makedirs(out, exist_ok=True)
LO, HI, N = 1.0, 25.0, 4088
OBS = {"F106": 3, "F129": 4, "F158": 5}
SHIFT = {"F106": (3, 3), "F129": (0, 0), "F158": (2, 0)}   # (dx,dy) vs F129, from composite.py
CUT = (801, 1301, 1, 501)                                     # F129 x1,x2,y1,y2 (1-based)
stretch = lambda a: np.sqrt(np.clip((a - LO) / (HI - LO), 0, 1))

def load(band, sca):
    fn = glob.glob(f"{l2}/r01020010020010{OBS[band]:02d}001_0004_wfi{sca:02d}_{band.lower()}_cal.asdf")
    if not fn: return None
    with asdf.open(fn[0], lazy_load=False) as af:
        d = np.array(af["roman"]["data"], float); dq = np.array(af["roman"]["dq"])
    bad = ((dq != 0) & ((dq & 2) == 0)) | ~np.isfinite(d)
    d = np.where(np.isfinite(d), d, 0.0); d[bad] = median_filter(d, 3)[bad]
    return d

def block(a, b): return a[:N // b * b, :N // b * b].reshape(N // b, b, N // b, b).mean((1, 3))

# canvas geometry (same convention as roman_color._focal_plane_canvas: col -> -X, row -> -Y)
mmpp, half, pad = 0.01 * B, N * 0.01 / 2, 3.0
xs = [v[0] for v in _WFI_SCA_LAYOUT.values()]; ys = [v[1] for v in _WFI_SCA_LAYOUT.values()]
xhi, xlo, yhi, ylo = max(xs) + half + pad, min(xs) - half - pad, max(ys) + half + pad, min(ys) - half - pad
W, H = int(np.ceil((xhi - xlo) / mmpp)), int(np.ceil((yhi - ylo) / mmpp))
px = lambda x, y: (int(round((xhi - x) / mmpp)), int(round((yhi - y) / mmpp)))
canvas = np.zeros((H, W, 3)); n = N // B
cut = {}
cache = f"{out}/context_canvas_bin{B}.npy"
REPLOT = os.path.exists(cache) and "--recompute" not in sys.argv
for sca in ([] if REPLOT else range(1, 19)):
    c0, r0 = px(_WFI_SCA_LAYOUT[sca][0] + half, _WFI_SCA_LAYOUT[sca][1] + half)
    for k, band in enumerate(("F158", "F129", "F106")):
        d = load(band, sca)
        if d is None: print("missing", band, sca); continue
        dx, dy = SHIFT[band]
        d = np.roll(d, (-dy, -dx), (0, 1))                   # register on stars (integer px)
        if sca == 6:
            x1, x2, y1, y2 = CUT; cut[band] = d[y1 - 1:y2, x1 - 1:x2].copy()
        canvas[r0:r0 + n, c0:c0 + n, k] = np.flipud(stretch(block(d, B)))
    print("SCA", sca, "done", flush=True)
if REPLOT:
    canvas = np.load(cache).astype(float); inset = np.load(f"{out}/context_inset.npy").astype(float)
else:
    inset = np.dstack([stretch(cut[b]) for b in ("F158", "F129", "F106")])
    np.save(cache, canvas.astype(np.float16)); np.save(f"{out}/context_inset.npy", inset.astype(np.float16))

# ---- figure ----
fig = plt.figure(figsize=(16, 7.4), dpi=200)
axF = fig.add_axes([0.005, 0.05, 0.60, 0.88]); axI = fig.add_axes([0.62, 0.06, 0.37, 0.88])
axF.imshow(canvas, interpolation="lanczos"); axF.set_axis_off()
for sca in range(1, 19):
    c0, r0 = px(_WFI_SCA_LAYOUT[sca][0] + half, _WFI_SCA_LAYOUT[sca][1] + half)
    axF.text(c0 + 8, r0 + 8, f"{sca:02d}", color="0.75", fontsize=8, va="top")
# box: array (x, y) -> tile (col = x/B, row = (N - y)/B) after flipud
c0, r0 = px(_WFI_SCA_LAYOUT[6][0] + half, _WFI_SCA_LAYOUT[6][1] + half)
x1, x2, y1, y2 = CUT
bx, by = c0 + (x1 - 1) / B, r0 + (N - y2) / B
axF.add_patch(Rectangle((bx, by), (x2 - x1 + 1) / B, (y2 - y1 + 1) / B, fill=False, ec="w", lw=1.4))
axI.imshow(inset, origin="lower", interpolation="nearest"); axI.set_xticks([]); axI.set_yticks([])
for s in axI.spines.values(): s.set_color("w"); s.set_lw(1.4)
m = inset.shape[0]
for (xa, ya), (xb, yb) in [((bx + (x2 - x1 + 1) / B, by), (0, m - 1)),
                           ((bx + (x2 - x1 + 1) / B, by + (y2 - y1 + 1) / B), (0, 0))]:
    fig.add_artist(ConnectionPatch((xa, ya), (xb, yb), "data", "data", axesA=axF, axesB=axI, color="w", lw=0.9, alpha=0.8))
L = 10 / 0.11
axI.plot([m - 25 - L, m - 25], [22, 22], color="w", lw=2)
axI.text(m - 25 - L / 2, 30, '10"', color="w", ha="center", fontsize=12)
axI.text(10, m - 12, "WFI06 — scattered-light plume", color="w", va="top", fontsize=13)
L = 60 / 0.11 / B                                            # 1 arcmin bar on the focal plane
x0 = px(_WFI_SCA_LAYOUT[1][0] + half, 0)[0] + 20          # bottom of the central gap, under SCA 01-03 column
# 1' bar below the canvas, in focal-plane data units (clip_on=False)
axF.plot([x0, x0 + L], [H + 70, H + 70], color="w", lw=2, clip_on=False)
axF.text(x0 + L + 15, H + 70, "1′", color="w", va="center", fontsize=12, clip_on=False)
fig.text(0.305, 0.975, "Roman WFI  ·  PID 1020  ·  pass 2, observations 3–5, exposure 4", color="w",
         ha="center", va="top", fontsize=14)
for i, (b, col) in enumerate((("F106", "#6fa8ff"), ("F129", "#7dff7d"), ("F158", "#ff6f6f"))):
    fig.text(0.02 + 0.045 * i, 0.04, b, color=col, fontsize=13, fontweight="bold")
fig.patch.set_facecolor("k")
fig.savefig(f"{out}/dragons_breath_context.png", facecolor="k"); print("wrote", out)
