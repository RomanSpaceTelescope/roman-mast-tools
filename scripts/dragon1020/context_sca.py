"""One-SCA context: full WFI06 RGB (F158/F129/F106, exp 0004) with a box on the
dragon's-breath cutout and a full-res inset. Stretch 1..25 DN/s, sqrt.
Usage: python -I context_sca.py L2_DIR OUT_DIR [BIN]
"""
import sys, os
import numpy as np, asdf
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, ConnectionPatch
from scipy.ndimage import median_filter

plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "dejavuserif"})
l2, out = sys.argv[1], sys.argv[2]; B = int(sys.argv[3]) if len(sys.argv) > 3 else 4
LO, HI, N = 1.0, 25.0, 4088
OBS = {"F106": 3, "F129": 4, "F158": 5}
SHIFT = {"F106": (3, 3), "F129": (0, 0), "F158": (2, 0)}  # (dx,dy) vs F129 (composite.py)
CUT = (801, 1301, 1, 501)                                  # F129 x1,x2,y1,y2, 1-based
stretch = lambda a: np.sqrt(np.clip((a - LO) / (HI - LO), 0, 1))
cache = f"{out}/context_sca06_bin{B}.npy"
if os.path.exists(cache) and "--recompute" not in sys.argv:
    full = np.load(cache).astype(float); inset = np.load(f"{out}/context_inset.npy").astype(float)
else:
    chans, cut = [], []
    for band in ("F158", "F129", "F106"):
        fn = f"{l2}/r01020010020010{OBS[band]:02d}001_0004_wfi06_{band.lower()}_cal.asdf"
        with asdf.open(fn, lazy_load=False) as af:
            d = np.array(af["roman"]["data"], float); dq = np.array(af["roman"]["dq"])
        bad = ((dq != 0) & ((dq & 2) == 0)) | ~np.isfinite(d)
        d = np.where(np.isfinite(d), d, 0.0); d[bad] = median_filter(d, 3)[bad]
        dx, dy = SHIFT[band]; d = np.roll(d, (-dy, -dx), (0, 1))
        x1, x2, y1, y2 = CUT; cut.append(stretch(d[y1 - 1:y2, x1 - 1:x2]))
        n = N // B
        chans.append(stretch(d[:n * B, :n * B].reshape(n, B, n, B).mean((1, 3))))
        print(band, "done", flush=True)
    full, inset = np.dstack(chans), np.dstack(cut)
    np.save(cache, full.astype(np.float16)); np.save(f"{out}/context_inset.npy", inset.astype(np.float16))

LIGHT = "--dark" not in sys.argv          # default: white page for print
FG, BG = ("k", "w") if LIGHT else ("w", "k")
fig = plt.figure(figsize=(15, 7.2), dpi=300); fig.patch.set_facecolor(BG)
axF = fig.add_axes([0.015, 0.06, 0.465, 0.86]); axI = fig.add_axes([0.52, 0.06, 0.465, 0.86])
axF.imshow(full, origin="lower", interpolation="lanczos")
axI.imshow(inset, origin="lower", interpolation="nearest")
for ax in (axF, axI):
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_color(FG); s.set_lw(1.0)
x1, x2, y1, y2 = CUT
bx, by, bw, bh = (x1 - 1) / B, (y1 - 1) / B, (x2 - x1 + 1) / B, (y2 - y1 + 1) / B
axF.add_patch(Rectangle((bx - .5, by - .5), bw, bh, fill=False, ec="w", lw=1.5))
m = inset.shape[0]
for ya, yb in ((by + bh, m - 1), (by, 0)):
    fig.add_artist(ConnectionPatch((bx + bw - .5, ya - .5), (-.5, yb), "data", "data",
                                   axesA=axF, axesB=axI, color=FG, lw=0.8))
n = full.shape[0]; L = 60 / 0.11 / B
axF.plot([n - 25 - L, n - 25], [n - 30, n - 30], color="w", lw=2)
axF.text(n - 25 - L / 2, n - 40, "1′", color="w", ha="center", va="top", fontsize=12)
L = 10 / 0.11
axI.plot([m - 25 - L, m - 25], [22, 22], color="w", lw=2)
axI.text(m - 25 - L / 2, 30, '10"', color="w", ha="center", fontsize=12)
axF.text(15, n - 15, "WFI06 (full detector, 7.5′)", color="w", va="top", fontsize=13)
axI.text(10, m - 12, "Scattered-light plume (55″)", color="w", va="top", fontsize=13)
NOTITLE = "--no-title" in sys.argv
if not NOTITLE: fig.text(0.5, 0.975, "Roman WFI  ·  PID 1020  ·  pass 2, observations 3–5, exposure 4", color=FG,
         ha="center", va="top", fontsize=14)
LEG = (("F106", "#1f4fbf"), ("F129", "#1a7f1a"), ("F158", "#b21f1f")) if LIGHT else \
      (("F106", "#6fa8ff"), ("F129", "#7dff7d"), ("F158", "#ff6f6f"))
fig.text(0.015, 0.02, "RGB:", color=FG, fontsize=13)
for i, (b, col) in enumerate(LEG[::-1]):
    fig.text(0.05 + 0.07 * i, 0.02, ("R " if i == 0 else "G " if i == 1 else "B ") + b, color=col, fontsize=13, fontweight="bold")
tag = ("" if LIGHT else "_dark") + ("_notitle" if NOTITLE else "")
for ext in ("png", "pdf"):
    fig.savefig(f"{out}/dragons_breath_context_sca06{tag}.{ext}", facecolor=BG,
                **({"bbox_inches": "tight", "pad_inches": 0.05} if NOTITLE else {})); print("wrote", out)
