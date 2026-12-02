"""Refine the 4 user-marked ghost circles on the F146 0001 residual by edge contrast.

usage: python refine_circles.py RESID_NPZ OUT_PREFIX
For each circle, search centre +-25 px and radius +-25 px (2-px steps) for the maximum of
    C = mean(resid in band R-8..R-2)  -  mean(resid in band R+2..R+8)
counting only the arc away from the star (where the edge is not lost in the inner halo) and
unmasked pixels. Writes OUT_PREFIX.json and OUT_PREFIX.png (user circles dashed, refined solid).
"""
import sys, json, numpy as np
from scipy import ndimage
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams["font.family"] = "serif"
ORDERS = [("1", 2366, 1798, 75), ("2", 2489, 1749, 121),
          ("3", 2624, 1705, 180), ("4", 2757, 1652, 250)]
COLS = ["C3", "C2", "C0", "C1"]

z = np.load(sys.argv[1]); pre = sys.argv[2]
cut, model, spk = z["cut"], z["model"], z["spk"]
xa, ya, sx, sy = int(z["xa"]), int(z["ya"]), float(z["sx"]), float(z["sy"])
good = (cut != 0) & ~spk
res = ndimage.median_filter(np.where(good, cut - model, 0.0), 5)
# work in a sub-box covering the ghosts, at full resolution
x0, x1, y0, y1 = 2250, 3050, 1350, 1950
sub = res[y0 - ya:y1 - ya, x0 - xa:x1 - xa]; g = good[y0 - ya:y1 - ya, x0 - xa:x1 - xa]
yy, xx = np.mgrid[y0:y1, x0:x1].astype(float)
far = np.hypot(xx - sx, yy - sy) > 150


def contrast(x, y, R):
    r = np.hypot(xx - x, yy - y)
    away = ((xx - x) * (x - sx) + (yy - y) * (y - sy)) > -0.3 * R * np.hypot(x - sx, y - sy)
    m = g & far & away
    inn = m & (r > R - 8) & (r < R - 2); out = m & (r > R + 2) & (r < R + 8)
    if inn.sum() < 50 or out.sum() < 50:
        return -np.inf
    return np.mean(sub[inn]) - np.mean(sub[out])


refined = []
for (name, x, y, R) in ORDERS:
    best = (-np.inf, x, y, R)
    for dx in range(-24, 25, 4):
        for dy in range(-24, 25, 4):
            for dR in range(-24, 25, 4):
                c = contrast(x + dx, y + dy, R + dR)
                if c > best[0]:
                    best = (c, x + dx, y + dy, R + dR)
    c0, bx, by, bR = best          # fine pass, 1-px steps
    for dx in range(-3, 4):
        for dy in range(-3, 4):
            for dR in range(-3, 4):
                c = contrast(bx + dx, by + dy, bR + dR)
                if c > best[0]:
                    best = (c, bx + dx, by + dy, bR + dR)
    refined.append(dict(order=name, user=[x, y, R], refined=[best[1], best[2], best[3]],
                        contrast_user=float(contrast(x, y, R)), contrast_refined=float(best[0])))
    print(refined[-1], flush=True)
json.dump(refined, open(pre + ".json", "w"), indent=1)

fig, axs = plt.subplots(1, 2, figsize=(18, 8.5))
for ax, zoom in zip(axs, [False, True]):
    ax.imshow(np.arcsinh(sub / 0.05), origin="lower", cmap="gray_r", vmin=-3, vmax=np.arcsinh(0.4 / 0.05),
              extent=(x0, x1, y0, y1))
    for r, col in zip(refined, COLS):
        ux, uy, uR = r["user"]; bx, by, bR = r["refined"]
        ax.add_patch(plt.Circle((ux, uy), uR, fill=False, color=col, lw=1.2, ls="--"))
        ax.add_patch(plt.Circle((bx, by), bR, fill=False, color=col, lw=1.8))
        ax.text(bx + 0.7 * bR, by + 0.7 * bR, r["order"], color=col, fontsize=14, weight="bold")
    ax.plot(sx, sy, "b+", ms=14); ax.set_xlabel("detector x [px]"); ax.set_ylabel("detector y [px]")
    ax.set_xticks(range(x0, x1 + 1, 50), minor=True); ax.set_yticks(range(y0, y1 + 1, 50), minor=True)
    ax.grid(True, which="both", color="r", alpha=0.15)
    if zoom:
        ax.set_xlim(2280, 2700); ax.set_ylim(1580, 1930); ax.set_title("zoom on orders 1-2")
    else:
        ax.set_title("F146 0001 halo-subtracted: dashed = user circles, solid = edge-refined")
fig.tight_layout(); fig.savefig(pre + ".png", dpi=85)
