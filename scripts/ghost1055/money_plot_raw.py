"""Single-panel money plot: raw F146 L2 image with faint outlines of the 4 ghost orders.
usage: money_plot_raw.py G_DIR OUT.png"""
import sys, json, numpy as np, asdf
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams["font.family"] = "serif"
G, out = sys.argv[1:3]; L = f"{G}/l2/01055/l2"
C = json.load(open(f"{G}/orders/refined_circles_f146_0001.json"))
sx, sy = 2232.46, 1854.09
with asdf.open(f"{L}/r0105501001001003001_0001_wfi09_f146_cal.asdf", lazy_load=False, memmap=False) as af:
    d = np.asarray(af["roman"]["data"], float)
with asdf.open(f"{L}/r0105501001001003001_0003_wfi09_f146_cal.asdf", lazy_load=False, memmap=False) as af:
    sky = np.nanmedian(np.asarray(af["roman"]["data"], float))
X0, X1, Y0, Y1 = int(sx) - 160, int(sx) + 900, int(sy) - 600, int(sy) + 200
fig, ax = plt.subplots(figsize=(11, 8.6))
ax.imshow(np.arcsinh((d[Y0:Y1, X0:X1] - sky) / 0.05), origin="lower", cmap="magma", vmin=-1, vmax=10,
          extent=(X0, X1, Y0, Y1))
for c in C:
    x, y, R = c["refined"]
    ax.add_patch(plt.Circle((x, y), R, fill=False, color="w", lw=1.0, alpha=0.45))
    ax.text(x + 0.71 * R + 4, y - 0.71 * R - 4, f"{c['order']}", color="w", alpha=0.7, fontsize=12)
ax.set_xlim(X0, X1); ax.set_ylim(Y0, Y1)
ax.set_xlabel("detector x [px]"); ax.set_ylabel("detector y [px]")
ax.set_title("PID 1055 EP1, WFI09, F146 exposure 0001: G = 6.3 red giant and its filter ghosts\n"
             "(L2, DN/s, asinh stretch; faint circles = ghost orders 1-4)", fontsize=12)
fig.tight_layout(); fig.savefig(out, dpi=110); print("wrote", out)
