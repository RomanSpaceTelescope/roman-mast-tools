"""3-panel money plot: raw F146 | halo-subtracted with ghost orders | star off chip (+ persistence).
usage: money_plot_3panel.py G_DIR OUT.png"""
import sys, json, numpy as np, asdf
from scipy import ndimage
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams["font.family"] = "serif"
G, out = sys.argv[1:3]
L = f"{G}/l2/01055/l2"
z = np.load(f"{G}/meas5/r0105501001001003001_0001_wfi09_f146_resid.npz")
cut, mod0, spk = z["cut"], z["model"], z["spk"]
xa, ya, sx, sy = int(z["xa"]), int(z["ya"]), float(z["sx"]), float(z["sy"])
good = (cut != 0) & ~spk
C = json.load(open(f"{G}/orders/refined_circles_f146_0001.json"))
def load(e):
    with asdf.open(f"{L}/r0105501001001003001_{e}_wfi09_f146_cal.asdf", lazy_load=False, memmap=False) as af:
        return np.asarray(af["roman"]["data"], float)
raw, off = load("0001"), load("0003")
X0, X1, Y0, Y1 = int(sx) - 160, int(sx) + 900, int(sy) - 600, int(sy) + 200
sl = (slice(Y0, Y1), slice(X0, X1)); ext = (X0, X1, Y0, Y1)
sky = np.nanmedian(off)
D = ndimage.median_filter(np.where(good, cut - mod0, 0.0), 5)[Y0 - ya:Y1 - ya, X0 - xa:X1 - xa]
g = good[Y0 - ya:Y1 - ya, X0 - xa:X1 - xa]
# persistence core: in 0003, pixels near the old star position above sky + 5 sigma
o = off[sl] - sky
yy0, xx0 = np.mgrid[Y0:Y1, X0:X1]
for (mx, my, mr) in [(2275, 1815, 30), (2253, 1750, 22)]:   # detector blobs, present with star off
    o[np.hypot(xx0 - mx, yy0 - my) < mr] = np.nan
sig = 1.4826 * np.nanmedian(np.abs(o - np.nanmedian(o)))
yy, xx = np.mgrid[Y0:Y1, X0:X1]; rr = np.hypot(xx - sx, yy - sy)
# persistence = round core + spikes at the PSF spike angles, centrally symmetric (user, 2026-11-28)
#  * spike angles: from the exposure-0001 spike mask at r = 200-600 px (clean spikes)
#  * core radius: azimuthal median (spike wedges excluded) above NSIG
#  * spike length: mean in a +-HW deg wedge, theta and theta+180 averaged, above NSIG;
#    sigma from same-size wedges between the spikes at the same radii
NSIG, HW, DR, RMAX = 3.0, 1.5, 3.0, 200.0
yyF, xxF = np.indices(spk.shape); xxF = xxF + xa; yyF = yyF + ya
rF = np.hypot(xxF - sx, yyF - sy); tF = (np.degrees(np.arctan2(yyF - sy, xxF - sx)) + 360) % 360
# fold to 0-180 deg (a spike and its opposite = one pair), 0.25 deg bins
h180, e180 = np.histogram(tF[spk & (rF > 200) & (rF < 600)] % 180, bins=720, range=(0, 180))
h180 = ndimage.gaussian_filter1d(h180.astype(float), 2, mode="wrap")
lab1, nl1 = ndimage.label(h180 > 0.15 * h180.max())
peaks = [(h180[lab1 == k].sum(), np.average((e180[:-1] + 0.125)[lab1 == k], weights=h180[lab1 == k]))
         for k in range(1, nl1 + 1)]
peaks.sort(reverse=True)
A = sorted(a_ for _, a_ in peaks[:6])        # Roman PSF: 12 spikes = 6 pairs (user)
th = (np.degrees(np.arctan2(yy - sy, xx - sx)) + 360) % 360
ok = np.isfinite(o) & (rr < RMAX)
rb = np.arange(0, RMAX + DR, DR); rc = rb[:-1] + DR / 2
def dth(t, a0):
    return np.minimum(np.abs((t - a0 + 180) % 360 - 180), np.abs((t - a0 - 0) % 360 - 180 - 180 + 360) )
def wedge(a0):          # pixels within HW of a0 or a0+180
    d1 = np.abs((th - a0 + 180) % 360 - 180); d2 = np.abs((th - a0 - 180 + 180) % 360 - 180)
    return (d1 < HW) | (d2 < HW)
def prof(mask):
    m = ok & mask
    i = np.digitize(rr[m], rb) - 1
    S = np.bincount(i, o[m], len(rc)); N = np.bincount(i, None, len(rc))
    return np.where(N > 0, S / np.maximum(N, 1), np.nan)
spike_w = np.zeros(o.shape, bool)
for a0 in A:
    spike_w |= wedge(a0)
# noise wedges: halfway between neighbouring spikes
mids = [(A[i] + A[(i + 1) % len(A)] + (180 if i == len(A) - 1 else 0)) / 2 % 180 for i in range(len(A))]
noise_prof = np.array([prof(wedge(m)) for m in mids])
bg = np.nanmedian(noise_prof[:, rc > 150])
sig_w = 1.4826 * np.nanmedian(np.abs(noise_prof - np.nanmedian(noise_prof, axis=0)), axis=0)
sig_w = np.where(np.isfinite(sig_w) & (sig_w > 0), sig_w, np.nanmedian(sig_w))
def extent(p_, r_start=6):
    for k in range(int(r_start / DR), len(rc) - 1):
        if (p_[k] - bg) < NSIG * sig_w[k] and (p_[k + 1] - bg) < NSIG * sig_w[k + 1]:
            return rc[k]
    return rc[-1]
# core: azimuthal median outside the spike wedges
mc = ok & ~spike_w; i = np.digitize(rr[mc], rb) - 1
core_p = np.array([np.median(o[mc][i == k]) if np.any(i == k) else np.nan for k in range(len(rc))])
# empirical: scatter of the core profile itself at r > 150 px (the 1/sqrt(N) estimate was ~10x too small)
bgc = np.nanmedian(core_p[rc > 150])
sig_core = np.full(len(rc), 1.4826 * np.nanmedian(np.abs(core_p[rc > 150] - bgc)))
# one common level for core and spikes: FRAC x the core's central level (profiles inspected:
# core 0.25 DN/s at r<20 falling to 0 at ~80 px; spikes 0.1-0.3 DN/s out to ~85-95 px)
FRAC = 0.2
lev = FRAC * np.nanmax(core_p[:8] - bgc)
def edge(p_, k0=3):
    q = np.convolve(np.nan_to_num(p_, nan=0.0), np.ones(3) / 3, mode="same")
    for k in range(k0, len(rc) - 1):
        if q[k] < lev and q[k + 1] < lev:
            return rc[k]
    return rc[-1]
Rcore = edge(core_p - bgc)
# one common spike length from the median profile of the 6 spike pairs (single spikes have dips
# from masked pixels and sky sources that end them early)
spike_med = np.nanmedian(np.array([prof(wedge(a0)) - bg for a0 in A]), axis=0)
Lspike = max(edge(spike_med), Rcore)
Lsp = {a0: Lspike for a0 in A}
import json as _j
dbg = dict(rc=rc.tolist(), core=(core_p - bgc).tolist(), sig_core=float(sig_core[0]), bg=float(bg),
           sig_w=np.asarray(sig_w).tolist(), spikes={str(round(a0, 1)): (prof(wedge(a0)) - bg).tolist() for a0 in A},
           pix_sigma=float(sig))
_j.dump(dbg, open(out.replace(".png", "_persist_profiles.json"), "w"))
print("spike angles", A); print("core radius", Rcore, "spike lengths", {k: round(v) for k, v in Lsp.items()})
# star polygon: core circle, plus a thin ray (half-width HW) out to L at each spike angle and +180
pts = []
for t in np.arange(0, 360, 0.25):
    R = Rcore
    for a0, L in Lsp.items():
        if min(abs((t - a0 + 180) % 360 - 180), abs((t - a0) % 360 - 180)) < HW:
            R = max(R, L)
    pts.append((sx + R * np.cos(np.radians(t)), sy + R * np.sin(np.radians(t))))
pts.append(pts[0]); ox, oy = np.array(pts).T
from matplotlib.path import Path
keep = Path(np.c_[ox, oy]).contains_points(np.c_[xx.ravel(), yy.ravel()]).reshape(xx.shape)
Rp = max(Lsp.values())
pe = np.nansum(o[keep])
print(f"persistence (2 sig, spikes+core): extent {Rp:.0f} px, area {keep.sum()} px, peak {np.nanmax(o[rr<10]):.2f} DN/s, sum {pe:.0f} DN/s (sky sigma {sig:.3f})")
cols = ["C3", "C2", "C0", "C1"]
fig, ax = plt.subplots(1, 3, figsize=(21, 6.6))
ax[0].imshow(np.arcsinh((raw[sl] - sky) / 0.05), origin="lower", cmap="magma", vmin=-1, vmax=10, extent=ext)
ax[0].set_title("(a) F146 exposure 0001, L2 image (DN/s, asinh)")
st = lambda a: np.arcsinh(a / 0.01)
ax[1].imshow(st(np.where(g, D, np.nan)), origin="lower", cmap="gray_r", vmin=st(-0.05), vmax=st(1.2), extent=ext)
ax[1].set_title("(b) star halo subtracted: four ghost orders")
ax[2].imshow(np.arcsinh((off[sl] - sky) / 0.05), origin="lower", cmap="magma", vmin=-1, vmax=10, extent=ext)
ax[2].set_title("(c) exposure 0003, star off chip: no ghosts; persistence of the star's core (zoom)")
for i, a in enumerate(ax):
    if i:
        for c, col in zip(C, cols):
            x, y, R = c["refined"]
            a.add_patch(plt.Circle((x, y), R, fill=False, color=col, lw=1.6, ls="-" if i == 1 else "--"))
            if i == 1:
                a.text(x + 0.62 * R, y - 0.9 * R, f"n={c['order']}", color=col, fontsize=14, weight="bold")
    if i < 2:
        a.plot(sx, sy, "c+", ms=16, mew=2)
    a.set_xlim(X0, X1); a.set_ylim(Y0, Y1); a.set_xlabel("detector x [px]")
ax[0].set_ylabel("detector y [px]")
ys, xs = np.nonzero(keep)
k0 = np.argmin(yy[ys, xs]); ex, ey = (xx[ys, xs][k0], yy[ys, xs][k0]) if keep.any() else (sx, sy)
# zoomed inset of the persistence, same stretch, both outlines
ins = ax[2].inset_axes([0.60, 0.02, 0.38, 0.40])
h = 110
ins.imshow(np.arcsinh(np.where(np.isfinite(o), o, np.nan) / 0.05), origin="lower", cmap="magma", vmin=-1, vmax=6,
           extent=ext)
ins.set_xlim(sx - h, sx + h); ins.set_ylim(sy - h, sy + h); ins.set_xticks([]); ins.set_yticks([])
for sp in ins.spines.values():
    sp.set_color("cyan"); sp.set_linewidth(1.5)
ins.set_title("zoom: persistence at the star's old position", color="w", fontsize=9, pad=2,
              bbox=dict(fc="black", ec="none", alpha=0.8))
ax[2].indicate_inset_zoom(ins, edgecolor="cyan", alpha=0.8)
fig.suptitle("PID 1055 EP1, WFI09, F146: filter ghosts of the G = 6.3 red giant (Gaia DR3 1328050965069314944)", fontsize=14)
fig.tight_layout(); fig.savefig(out, dpi=100); print("wrote", out)
