"""Money plot, observations only (no model): PID 1055 EP1 WFI09 filter ghosts.
usage: money_plot_observed.py G_DIR OUT.png"""
import sys, csv, json, numpy as np
from scipy import ndimage
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams["font.family"] = "serif"
G, out = sys.argv[1:3]
lab = "r0105501001001003001_0001_wfi09_f146"
z = np.load(f"{G}/meas5/{lab}_resid.npz")
cut, mod0, spk = z["cut"], z["model"], z["spk"]
xa, ya, sx, sy = int(z["xa"]), int(z["ya"]), float(z["sx"]), float(z["sy"])
good = (cut != 0) & ~spk
C = json.load(open(f"{G}/orders/refined_circles_f146_0001.json"))
O = list(csv.DictReader(open(f"{G}/orders_refined/ghost_orders.csv")))
with __import__("asdf").open(f"{G}/l2/01055/l2/r0105501001001003001_0003_wfi09_f146_cal.asdf",
                             lazy_load=False, memmap=False) as af:
    doff = np.asarray(af["roman"]["data"], float)
X0, X1, Y0, Y1 = int(sx) - 120, int(sx) + 900, int(sy) - 560, int(sy) + 160
D = ndimage.median_filter(np.where(good, cut - mod0, 0.0), 5)[Y0 - ya:Y1 - ya, X0 - xa:X1 - xa]
g = good[Y0 - ya:Y1 - ya, X0 - xa:X1 - xa]
cols = ["C3", "C2", "C0", "C1"]
fig = plt.figure(figsize=(18, 11)); gs = fig.add_gridspec(2, 3)
st = lambda a: np.arcsinh(a / 0.01)
ax = fig.add_subplot(gs[0, 0:2])
ax.imshow(st(np.where(g, D, np.nan)), origin="lower", cmap="gray_r", vmin=st(-0.05), vmax=st(1.2),
          extent=(X0, X1, Y0, Y1))
for c, col in zip(C, cols):
    x, y, R = c["refined"]
    ax.add_patch(plt.Circle((x, y), R, fill=False, color=col, lw=1.6))
    ax.text(x + 0.62 * R, y - 0.9 * R, f"n={c['order']}", color=col, fontsize=14, weight="bold")
ax.plot(sx, sy, "b+", ms=16, mew=2); ax.set_xlim(X0, X1); ax.set_ylim(Y0, Y1)
ax.set_xlabel("detector x [px]"); ax.set_ylabel("detector y [px]")
ax.set_title("(a) F146 exposure 0001, star halo subtracted: four ghost orders (rims marked by eye, edge-refined)")
ax = fig.add_subplot(gs[0, 2])
sky = np.nanmedian(doff)
ax.imshow(np.arcsinh((doff - sky) / 0.05), origin="lower", cmap="magma", vmin=-1, vmax=9)
for c, col in zip(C, cols):
    x, y, R = c["refined"]; ax.add_patch(plt.Circle((x, y), R, fill=False, color=col, lw=1, ls="--"))
ax.set_xlim(X0, X1); ax.set_ylim(Y0, Y1); ax.set_xlabel("detector x [px]")
ax.set_title("(b) same pixels, exposure 0003: star off chip, no ghosts")
# (c) geometry
ax = fig.add_subplot(gs[1, 0]); n = np.arange(1, 5)
off = [np.hypot(c["refined"][0] - sx, c["refined"][1] - sy) for c in C]; rad = [c["refined"][2] for c in C]
ax.plot(n, off, "ks-", ms=9, label="distance from star"); ax.plot(n, rad, "ko--", mfc="w", ms=9, label="radius")
for k in range(3):
    ax.annotate(f"+{off[k+1]-off[k]:.0f}", ((n[k] + n[k+1]) / 2, (off[k] + off[k+1]) / 2), xytext=(-30, 6), textcoords="offset points", fontsize=9)
    ax.annotate(f"+{rad[k+1]-rad[k]:.0f}", ((n[k] + n[k+1]) / 2, (rad[k] + rad[k+1]) / 2), xytext=(4, -14), textcoords="offset points", fontsize=9)
ax.set_xticks(n); ax.set_xlabel("ghost order n"); ax.set_ylabel("pixels"); ax.grid(alpha=.3); ax.legend()
ax.set_title("(c) F146 geometry: equal steps per order")
# (d) order fluxes per filter
ax = fig.add_subplot(gs[1, 1])
fc = dict(F087="C0", F146="C3", F158="C2", F213="C1"); dx = dict(F087=-.15, F146=-.05, F158=.05, F213=.15)
for f in fc:
    for k in (1, 2, 4):
        v = [float(r["ratio"]) for r in O if r["filter"] == f and r["order"] == str(k)]
        ax.semilogy(np.full(len(v), k) + dx[f], v, "o", color=fc[f], ms=6, mec="k", mew=.4,
                    label=f if k == 1 else None, alpha=1 if k == 1 else .55)
ax.axvspan(2.5, 3.5, color="0.9"); ax.text(3, 2e-6, "order 3\nnot separable\n(inside 2 and 4)", ha="center", fontsize=9)
ax.set_xticks([1, 2, 3, 4]); ax.set_ylim(1e-6, 2e-3)
ax.set_xlabel("ghost order n"); ax.set_ylabel("ghost flux / star flux")
ax.set_title("(d) measured flux per order (each exposure)\norder 1 robust; 2 and 4 tentative (faded)", fontsize=11); ax.legend()
# (e) order 1 vs filter
ax = fig.add_subplot(gs[1, 2])
piv = dict(F087=.869, F146=1.464, F158=1.577, F213=2.125)
for f in fc:
    v = np.array([float(r["ratio"]) for r in O if r["filter"] == f and r["order"] == "1"])
    ax.plot(np.full(len(v), piv[f]), v * 1e4, "o", color=fc[f], ms=8, mec="k", mew=.4)
    ax.text(piv[f] + .03, v.mean() * 1e4, f"{f}\n{-2.5*np.log10(v.mean()):.1f} mag", fontsize=9, va="center")
ax.set_xlabel("filter pivot wavelength [$\\mu$m]"); ax.set_ylabel("order-1 ghost / star  [$10^{-4}$]")
ax.set_ylim(0, 8); ax.set_title("(e) brightest ghost (order 1) by filter")
fig.suptitle("PID 1055 EP1, WFI09: ghost orders of the G = 6.3 red giant (Gaia DR3 1328050965069314944)", fontsize=14)
fig.tight_layout(); fig.savefig(out, dpi=100); print("wrote", out)
