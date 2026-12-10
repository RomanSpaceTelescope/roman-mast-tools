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

# Black point at the sky (2026-12-05). The cache holds sqrt((a-LO)/(HI-LO)); invert to DN/s
# (pixels below LO stay at LO), measure the sky per band (sigma-clipped median of the binned
# frame), and re-stretch from that sky, so the background is black and colour-neutral.
from astropy.stats import sigma_clipped_stats
dn = lambda v: LO + (HI - LO) * v ** 2
SKY = [sigma_clipped_stats(dn(full[..., i]), sigma=3)[1] for i in range(3)]
print("sky DN/s (F158, F129, F106):", ["%.3f" % s for s in SKY])
if "--old-stretch" not in sys.argv:
    re = lambda a, s: np.sqrt(np.clip((a - s) / (HI - s), 0, 1))
    full = np.dstack([re(dn(full[..., i]), SKY[i]) for i in range(3)])
    inset = np.dstack([re(dn(inset[..., i]), SKY[i]) for i in range(3)])

LIGHT = "--dark" not in sys.argv          # default: white page for print
FG, BG = ("k", "w") if LIGHT else ("w", "k")
fig = plt.figure(figsize=(15, 7.2), dpi=300); fig.patch.set_facecolor(BG)
axF = fig.add_axes([0.06, 0.08, 0.42, 0.84]); axI = fig.add_axes([0.54, 0.08, 0.42, 0.84])
x1, x2, y1, y2 = CUT
EF = (0.5, (N // B) * B + 0.5, 0.5, (N // B) * B + 0.5)       # detector pixels, 1-based
EI = (x1 - 0.5, x2 + 0.5, y1 - 0.5, y2 + 0.5)
axF.imshow(full, origin="lower", interpolation="lanczos", extent=EF)
axI.imshow(inset, origin="lower", interpolation="nearest", extent=EI)
axF.set_xticks([1, 1024, 2048, 3072, 4088]); axF.set_yticks([1, 1024, 2048, 3072, 4088])
axI.set_xticks([801, 901, 1001, 1101, 1201, 1301]); axI.set_yticks([1, 101, 201, 301, 401, 501])
for ax in (axF, axI):
    ax.tick_params(colors=FG, labelsize=10, direction="out", length=4)
    ax.set_xlabel("detector x [pix]", color=FG, fontsize=11)
    for s_ in ax.spines.values(): s_.set_color(FG); s_.set_lw(1.0)
axF.set_ylabel("detector y [pix]", color=FG, fontsize=11)
axF.add_patch(Rectangle((x1 - .5, y1 - .5), x2 - x1 + 1, y2 - y1 + 1, fill=False, ec="w", lw=1.5))
for ya, yb in ((y2 + .5, y2 + .5), (y1 - .5, y1 - .5)):
    # mid-grey: visible on the white page and on the dark image (black vanished on the data)
    fig.add_artist(ConnectionPatch((x2 + .5, ya), (x1 - .5, yb), "data", "data",
                                   axesA=axF, axesB=axI, color="0.6", lw=1.0, zorder=20))
L = 60 / 0.11
axF.plot([4088 - 100 - L, 4088 - 100], [4088 - 120, 4088 - 120], color="w", lw=2)
axF.text(4088 - 100 - L / 2, 4088 - 160, "1′", color="w", ha="center", va="top", fontsize=12)
L = 10 / 0.11
axI.plot([x2 - 25 - L, x2 - 25], [22, 22], color="w", lw=2)
axI.text(x2 - 25 - L / 2, 30, '10"', color="w", ha="center", fontsize=12)
axF.text(60, 4088 - 60, "WFI06 (full detector, 7.5′)", color="w", va="top", fontsize=13)
axI.text(x1 + 10, y2 - 12, "Scattered-light plume (55″)", color="w", va="top", fontsize=13)
NOTITLE = "--title" not in sys.argv   # 2026-12-05: no title by default
if not NOTITLE: fig.text(0.5, 0.975, "Roman WFI  ·  PID 1020  ·  pass 2, observations 3–5, exposure 4", color=FG,
         ha="center", va="top", fontsize=14)
tag = ("" if LIGHT else "_dark") + ("" if NOTITLE else "_title")
for ext in ("png", "pdf"):
    fig.savefig(f"{out}/dragons_breath_context_sca06{tag}.{ext}", facecolor=BG,
                **({"bbox_inches": "tight", "pad_inches": 0.05} if NOTITLE else {})); print("wrote", out)
