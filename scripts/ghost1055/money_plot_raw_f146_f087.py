"""Two-panel money plot: raw F146 and F087 L2 images (exposure 0001) with short arcs marking the ghost edges.
F146: orders 1-4 from the hand-refined circles. F087: only order 1 is detected; its circle is
the bounce-model order 1 (centre = star + c0 + d, radius = R0 + rho, bounce_fit.csv).
usage: money_plot_raw_f146_f087.py G_DIR BOUNCE_CSV OUT.png [--panel-labels]
--panel-labels: no titles, panels labelled (a) and (b) instead."""
import sys, json, csv, numpy as np, asdf
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Arc, Rectangle
plt.rcParams.update({"font.family": "serif", "font.size": 9, "axes.labelsize": 9,
                     "xtick.labelsize": 9, "ytick.labelsize": 9})  # true size: 9 pt at \textwidth (7.0 in) in figure*
G, bcsv, out = sys.argv[1:4]; plabels = "--panel-labels" in sys.argv[4:]; L = f"{G}/l2/01055/l2"
C146 = json.load(open(f"{G}/orders/refined_circles_f146_0001.json"))
B = {r["label"]: r for r in csv.DictReader(open(bcsv))}
b = B["r0105501001001002001_0001_wfi09_f087"]
f = lambda k: float(b[k])
s87 = (2232.12, 1854.09)  # star position in F087 0001 (ghost_results.csv)
C087 = [{"order": 1, "refined": (s87[0] + f("c0x") + f("dx"), s87[1] + f("c0y") + f("dy"), f("R0") + f("rho"))}]

def load(name):
    with asdf.open(f"{L}/{name}", lazy_load=False, memmap=False) as af:
        return np.asarray(af["roman"]["data"], float)
sx, sy = 2232.46, 1854.09
X0, X1, Y0, Y1 = int(sx) - 160, int(sx) + 900, int(sy) - 600, int(sy) + 200
d146 = load("r0105501001001003001_0001_wfi09_f146_cal.asdf")
sky146 = np.nanmedian(load("r0105501001001003001_0003_wfi09_f146_cal.asdf"))
d087 = load("r0105501001001002001_0001_wfi09_f087_cal.asdf")
sky087 = np.nanmedian(d087[Y0:Y1, X0 + 600:X1])  # far right of cutout, away from star/ghost
# ghost-A surface brightness: F146 3.36, F087 0.49 DN/s/px -> scale the asinh softening
panels = [("F146", d146, sky146, 0.05, C146, "orders 1-4"),
          ("F087", d087, sky087, 0.05 * 0.49 / 3.36, C087, "order 1 (2-4 not detected)")]
fig, axs = plt.subplots(1, 2, figsize=(7.0, 3.0), sharey=True)
for ax, (filt, d, sky, soft, C, lab) in zip(axs, panels):
    ax.imshow(np.arcsinh((d[Y0:Y1, X0:X1] - sky) / soft), origin="lower", cmap="magma",
              vmin=-1, vmax=10, extent=(X0, X1, Y0, Y1))
    for c in C:
        x, y, R = c["refined"]
        # short arc (30 deg) of the ghost edge at its lower right, next to the order label
        ax.add_patch(Arc((x, y), 2 * R, 2 * R, theta1=-60, theta2=-30, color="w", lw=0.8, alpha=0.8))
        ax.text(x + 0.71 * R + 16, y - 0.71 * R - 22, f"{c['order']}", color="w", alpha=0.85, fontsize=9, ha="left", va="center")
    ax.set_xlim(X0, X1); ax.set_ylim(Y0, Y1); ax.set_xlabel("detector x [px]")
    if filt == "F087":  # "X-wing feature" streak to the right of the star
        ax.add_patch(Rectangle((2680, 1822), 165, 40, fill=False, color="w", lw=0.8, alpha=0.9))
        ax.text(2762, 1868, "X-wing feature", color="w", ha="center", va="bottom", fontsize=9)
    if plabels:
        ax.text(0.02, 0.97, "(a)" if filt == "F146" else "(b)", transform=ax.transAxes, color="w",
                fontsize=9, ha="left", va="top")
        continue
    ax.set_title(f"{filt} exposure 0001 (asinh softening {soft:.3g} DN/s); arcs = ghost edge, {lab}", fontsize=9)
axs[0].set_ylabel("detector y [px]")
if not plabels: fig.suptitle("PID 1055 EP1, WFI09: G = 6.3 red giant and its filter ghosts in F146 and F087 (L2, DN/s)",
             fontsize=9)
fig.tight_layout(); fig.savefig(out, dpi=300, bbox_inches="tight"); print("wrote", out)
