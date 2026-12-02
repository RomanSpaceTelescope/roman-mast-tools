"""Money plot: 4 filter-ghost orders + multiple-bounce model (PID 1055 EP1 WFI09).
usage: money_plot_bounce.py G_DIR OUT.png"""
import sys, csv, json, numpy as np
from scipy import ndimage
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from ghost_bounce_model import model, disks
plt.rcParams["font.family"] = "serif"
G, out = sys.argv[1:3]
lab = "r0105501001001003001_0001_wfi09_f146"
z = np.load(f"{G}/meas5/{lab}_resid.npz")
cut, mod0, spk = z["cut"], z["model"], z["spk"]
xa, ya, sx, sy = int(z["xa"]), int(z["ya"]), float(z["sx"]), float(z["sy"])
good = (cut != 0) & ~spk
B = list(csv.DictReader(open(f"{G}/bounce/bounce_fit.csv")))
rb = [r for r in B if r["label"] == lab][0]
star = {r["label"]: float(r["star_flux_wing_dns"]) for r in csv.DictReader(open(f"{G}/meas5/ghost_results.csv"))}
p = [float(rb[k]) for k in ["dx", "dy", "c0x", "c0y", "R0", "rho"]] + \
    [np.log(float(rb["A"])), np.log(float(rb["q"])), float(rb["bkg"])]
# evaluate model on a 2x-binned grid of the plotted box only
X0, X1, Y0, Y1 = int(sx) - 120, int(sx) + 900, int(sy) - 560, int(sy) + 160
yy, xx = np.mgrid[Y0:Y1, X0:X1].astype(float)
M = model(p, xx, yy, sx, sy, star[lab]) - p[-1]
sl = (slice(Y0 - ya, Y1 - ya), slice(X0 - xa, X1 - xa))
D = ndimage.median_filter(np.where(good, cut - mod0, 0.0), 5)[sl] - p[-1]
g = good[sl]
ext = (X0, X1, Y0, Y1)

fig = plt.figure(figsize=(18, 11))
gs = fig.add_gridspec(2, 3, height_ratios=[1, 1])
st = lambda a: np.arcsinh(a / 0.01)
vmin, vmax = st(-0.05), st(1.2)
cols = ["C3", "C2", "C0", "C1", "C4"]
for i, (img, t) in enumerate([(np.where(g, D, np.nan), "(a) F146 exposure 0001: image $-$ star halo"),
                              (M, "(b) bounce model, 9 parameters"),
                              (np.where(g, D - M, np.nan), "(c) data $-$ model")]):
    ax = fig.add_subplot(gs[0, i])
    ax.imshow(st(img), origin="lower", cmap="gray_r", vmin=vmin, vmax=vmax, extent=ext)
    for n, cx, cy, R, _ in disks(p, np.zeros(1), np.zeros(1), sx, sy, nmax=4):
        ax.add_patch(plt.Circle((cx, cy), R, fill=False, color=cols[n - 1], lw=1.4, ls="--" if i == 2 else "-"))
        if i == 0:
            ax.text(cx + 0.62 * R, cy - 0.9 * R, f"n={n}", color=cols[n - 1], fontsize=13, weight="bold")
    ax.plot(sx, sy, "b+", ms=16, mew=2)
    ax.set_xlim(X0, X1); ax.set_ylim(Y0, Y1); ax.set_title(t, fontsize=12)
    ax.set_xlabel("detector x [px]")
    if i == 0:
        ax.set_ylabel("detector y [px]")

# (d) flux vs order
piv = dict(F087=.869, F146=1.464, F158=1.577, F213=2.125)
fc = dict(F087="C0", F146="C3", F158="C2", F213="C1")
O = list(csv.DictReader(open(f"{G}/orders_refined/ghost_orders.csv")))
ax = fig.add_subplot(gs[1, 0]); n = np.arange(1, 6)
for f in piv:
    bb = [r for r in B if r["filter"] == f]
    Fn = np.array([[float(r[f"F{k}_over_star"]) for k in n] for r in bb])
    ax.semilogy(n, Fn.mean(0), "-", color=fc[f], lw=2.5, label=f"{f}: q = {np.mean([float(r['q']) for r in bb]):.2f}")
    for k in (1, 2):
        v = [float(r["ratio"]) for r in O if r["filter"] == f and r["order"] == str(k)]
        ax.semilogy(np.full(len(v), k) + {"F087": -.12, "F146": -.04, "F158": .04, "F213": .12}[f], v, "o", color=fc[f], ms=6, mec="k", mew=.5)
ax.semilogy(n, 0.9 * 0.0025 ** n, "k:", lw=2, label="R = 5 % per surface")
ax.set_ylim(1e-6, 1e-2); ax.set_xticks(n)
ax.set_xlabel("ghost order n (round trips in the filter)"); ax.set_ylabel("ghost flux / star flux")
ax.set_title("(d) flux per order: model lines, free-fit points (n=1,2)", fontsize=12)
ax.legend(fontsize=9, loc="upper right")

# (e) geometry linear in n
ax = fig.add_subplot(gs[1, 1])
C = json.load(open(f"{G}/orders/refined_circles_f146_0001.json"))
off = [np.hypot(c["refined"][0] - sx, c["refined"][1] - sy) for c in C]
rad = [c["refined"][2] for c in C]; nn = np.arange(1, 5)
ax.plot(nn, off, "ks", ms=9, label="offset from star (measured rims)")
ax.plot(nn, rad, "ko", ms=9, mfc="w", label="radius (measured rims)")
ax.plot(nn, float(rb["step_px"]) * nn, "C3-", lw=2, label=f"model: {float(rb['step_px']):.0f} px / order")
ax.plot(nn, float(rb["R0"]) + float(rb["rho"]) * nn, "C3--", lw=2,
        label=f"model: R = {float(rb['R0']):.0f} + {float(rb['rho']):.0f} n px")
ax.set_xticks(nn); ax.set_xlabel("ghost order n"); ax.set_ylabel("pixels")
ax.set_title("(e) F146 geometry: fixed walk + fixed defocus per round trip", fontsize=12)
ax.legend(fontsize=9); ax.grid(alpha=.3)

# (f) q per filter
ax = fig.add_subplot(gs[1, 2])
for f in piv:
    bb = [r for r in B if r["filter"] == f]
    q = np.array([float(r["q"]) for r in bb])
    ax.plot(np.full(len(q), piv[f]), q, "o", color=fc[f], ms=9, mec="k", mew=.5)
    ax.text(piv[f] + 0.03, q.mean(), f, fontsize=11, va="center")
ax.axhline(0.0025, color="k", ls=":", lw=2); ax.text(0.85, 0.004, "R = 5 % per surface ($q = R^2$)", fontsize=9)
ax.set_yscale("log"); ax.set_ylim(1e-3, 1)
ax.set_xlabel("filter pivot wavelength [$\\mu$m]"); ax.set_ylabel("q = flux ratio per extra round trip")
ax.set_title("(f) loss per order is 20-90x weaker than 5 % reflections", fontsize=12)

fig.suptitle("PID 1055 EP1, WFI09: four ghost orders from multiple reflections inside the filter "
             "(G = 6.3 red giant, Gaia DR3 1328050965069314944)", fontsize=14)
fig.tight_layout(); fig.savefig(out, dpi=100); print("wrote", out)
