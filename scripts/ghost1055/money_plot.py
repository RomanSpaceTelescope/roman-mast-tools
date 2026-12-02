"""Money plot for the 1055 EP1 WFI09 ghost.
usage: money_plot.py MEASDIR OFF_CAL_ASDF OUT.png"""
import sys, csv, numpy as np, asdf
from scipy import ndimage
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams["font.family"] = "serif"
meas, off, out = sys.argv[1:4]
lab = "r0105501001001003001_0001_wfi09_f146"
z = np.load(f"{meas}/{lab}_resid.npz")
cut = np.where(z["cut"] == 0, np.nan, z["cut"]); model = z["model"]
xa, ya, sx, sy = int(z["xa"]), int(z["ya"]), float(z["sx"]), float(z["sy"])
ext = (xa, xa + cut.shape[1], ya, ya + cut.shape[0])
res = ndimage.median_filter(np.nan_to_num(cut - model), 5)
with asdf.open(off, lazy_load=False, memmap=False) as af:
    doff = np.asarray(af["roman"]["data"], float)
rows = list(csv.DictReader(open(f"{meas}/ghost_results.csv")))
comps = {r["component"]: r for r in rows if r["label"] == lab}
XL, YL = (2100, 2950), (1350, 2150)

fig = plt.figure(figsize=(17, 10.5))
gs = fig.add_gridspec(2, 3, height_ratios=[1.15, 1])
ax = fig.add_subplot(gs[0, 0])
sky = np.nanmedian(doff)
ax.imshow(np.arcsinh((cut - sky) / 0.05), origin="lower", cmap="magma", vmin=-1, vmax=9, extent=ext)
ax.set_title("(a) F146 L2, exposure 0001 (DN/s, asinh)")
ax2 = fig.add_subplot(gs[0, 1])
ax2.imshow(np.arcsinh(res / 0.05), origin="lower", cmap="RdBu_r", vmin=-4, vmax=4, extent=ext)
for name, col in [("A", "k"), ("B", "g")]:
    c = comps[name]; gx, gy, R = float(c["ghost_x"]), float(c["ghost_y"]), float(c["ghost_R_px"])
    ax2.add_patch(plt.Circle((gx, gy), R, fill=False, color=col, lw=1.8, ls="--"))
    ax2.text(gx + 0.72 * R, gy + 0.72 * R, name, color=col, fontsize=15, weight="bold")
ax2.set_title("(b) image $-$ azimuthal-median halo: pupil ghost A + B")
ax3 = fig.add_subplot(gs[0, 2])
ax3.imshow(np.arcsinh((doff - sky) / 0.05), origin="lower", cmap="magma", vmin=-1, vmax=9)
ax3.set_title("(c) same pixels, exposure 0003: star off chip, no ghost")
for a in (ax, ax2, ax3):
    a.set_xlim(*XL); a.set_ylim(*YL); a.plot(sx, sy, "c+", ms=16, mew=2)
    a.set_xlabel("detector x [px]")
ax.set_ylabel("detector y [px]")

# (d) wing scaling image
ax4 = fig.add_subplot(gs[1, 0])
ax4.imshow(plt.imread(f"{meas}/{lab}_wings.png")); ax4.axis("off")
ax4.set_title("(d) star flux from unsaturated wings vs 2MASS stars", fontsize=11)

# (e) ratio vs filter
ax5 = fig.add_subplot(gs[1, 1:])
piv = dict(F087=0.869, F146=1.464, F158=1.577, F213=2.125)
for comp, col, mk in [("total", "k", "o"), ("A", "C3", "s"), ("B", "C2", "^")]:
    for f in piv:
        rr = [r for r in rows if r["filter"] == f and (r["component"] == comp or
              (comp == "total" and f != "F146" and False))]
        if not rr:
            continue
        v = np.array([float(r["ratio_wing"]) for r in rr]); e = np.array([float(r["ratio_wing_err"]) for r in rr])
        jit = np.linspace(-0.015, 0.015, len(v))
        ax5.errorbar(piv[f] + jit + {"total": 0, "A": -0.04, "B": 0.04}[comp], v, np.abs(e),
                     fmt=mk, color=col, ms=6, capsize=2,
                     label=comp if f == "F146" else None)
ax5.axhline(0, color="0.6", lw=0.8)
ax5.set_xlabel("filter pivot wavelength [$\\mu$m]"); ax5.set_ylabel("ghost flux / star flux")
for f, l in piv.items():
    ax5.text(l, ax5.get_ylim()[1] * 0.92, f, ha="center", fontsize=10)
t = comps["total"]
ax5.set_title(f"(e) F146: ghost/star = {float(t['ratio_wing']):.1e} "
              f"($\\Delta m$ = {float(t['dmag']):.1f}); all filters, same apertures, every exposure")
ax5.legend(title="component", loc="upper left")
fig.suptitle("PID 1055 EP1, WFI09: pupil ghost of the G = 6.3 red giant (Gaia DR3 1328050965069314944)",
             fontsize=14)
fig.tight_layout(); fig.savefig(out, dpi=110)
print("wrote", out)
