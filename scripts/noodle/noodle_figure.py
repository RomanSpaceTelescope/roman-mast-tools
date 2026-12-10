"""Remake the WFI04 RCS-flat "noodle" figure (3 panels) with readable fonts.

usage: python scripts/noodle/noodle_figure.py CAL.asdf OUT.png [--box 31]
Detection: ratio = data / median_filter(data, box); low = ratio < 0.8;
connected blobs; keep the largest elongated one (the noodle).
"""
import argparse
import numpy as np
import asdf
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from scipy import ndimage as ndi

p = argparse.ArgumentParser()
p.add_argument("cal"); p.add_argument("out")
p.add_argument("--box", type=int, default=31)
p.add_argument("--thresh", type=float, default=0.8)
p.add_argument("--grow", type=float, default=None, help="hysteresis: grow seeds into connected pixels with ratio < GROW")
p.add_argument("--paper", help="also write a 2-panel (full SCA + zoom) paper figure, 7.1 in wide, 9 pt, no titles")
a = p.parse_args()

with asdf.open(a.cal, lazy_load=False, memmap=False) as af:
    d = np.array(af["roman"]["data"], dtype=float)
    dq = np.array(af["roman"]["dq"])
name = a.cal.split("/")[-1].replace(".asdf", "")
bad = (dq & 1) > 0 | ~np.isfinite(d)
d[bad] = np.nan
med = ndi.median_filter(np.nan_to_num(d, nan=np.nanmedian(d)), size=a.box)
ratio = d / med
low = (ratio < a.thresh) & ~bad
low[:5] = low[-5:] = False; low[:, :5] = low[:, -5:] = False
lab, n = ndi.label(low, structure=np.ones((3, 3)))
sizes = ndi.sum(low, lab, range(1, n + 1))
best, bscore = None, 0
for i in np.argsort(sizes)[::-1][:50]:
    if sizes[i] < 200: break
    yy, xx = np.nonzero(lab == i + 1)
    ev = np.linalg.eigvalsh(np.cov(np.vstack([xx, yy])))
    el = np.sqrt(ev[1] / max(ev[0], 1e-3))
    # noodle: big, thin (fill fraction of bbox low), elongated
    fill = sizes[i] / ((np.ptp(xx) + 1) * (np.ptp(yy) + 1))
    score = sizes[i] * el * (1 - fill)
    if score > bscore:
        best, bscore, bel = i + 1, score, el
m = lab == best
if a.grow:
    wide = (ratio < a.grow) & ~bad
    lw, _ = ndi.label(wide, structure=np.ones((3, 3)))
    ids = np.unique(lw[m]); ids = ids[ids > 0]
    m = np.isin(lw, ids)
    # keep only pixels near the noodle (avoid leaking into large-scale structure)
    m &= ndi.binary_dilation(lab == best, iterations=15)
yy, xx = np.nonzero(m)
fr = ratio[m] - 1
print(f"blob {best}: {m.sum()} px, min {fr.min()*100:.1f}%, median {np.median(fr)*100:.1f}%, elong {bel:.1f}")

plt.rcParams.update({"font.family": "serif", "font.size": 14,
                     "axes.titlesize": 15, "axes.labelsize": 14,
                     "xtick.labelsize": 12, "ytick.labelsize": 12})
fig, ax = plt.subplots(1, 3, figsize=(17, 5.6),
                       gridspec_kw={"width_ratios": [1.15, 0.6, 1.3]})
v1, v2 = np.nanpercentile(d, [1, 99])
ax[0].imshow(d, origin="lower", cmap="gray", vmin=v1, vmax=v2)
pad = 40
x0, x1, y0, y1 = xx.min() - pad, xx.max() + pad, yy.min() - pad, yy.max() + pad
ax[0].add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fill=False, ec="red", lw=1.8))
ax[0].set_title("Full SCA (WFI04)"); ax[0].set_xlabel("x [px]"); ax[0].set_ylabel("y [px]")

sub = d[y0:y1, x0:x1]
s1, s2 = np.nanpercentile(sub, [1, 99.5])
ax[1].imshow(sub, origin="lower", cmap="gray", vmin=s1, vmax=s2,
             extent=(x0 - .5, x1 - .5, y0 - .5, y1 - .5))
ax[1].contour(np.arange(x0, x1), np.arange(y0, y1), m[y0:y1, x0:x1].astype(float),
              levels=[0.5], colors="red", linewidths=1.2)
ax[1].set_title(f"Zoom: {m.sum()} px, elong. {bel:.1f}")
ax[1].set_xlabel("x [px]"); ax[1].set_ylabel("y [px]")

ax[2].hist(fr * 100, bins=np.linspace(-90, 0, 46), color="#3b6ea8")
ax[2].axvline((a.thresh - 1) * 100, color="0.3", ls=":", lw=1.5, label=f"seed cut ({(a.thresh-1)*100:.0f}%)")
if a.grow: ax[2].axvline((a.grow - 1) * 100, color="0.5", ls="-.", lw=1.5, label=f"grow cut ({(a.grow-1)*100:.0f}%)")
ax[2].axvline(-80, color="red", ls="--", lw=1.8, label="LOW_QE (< 20% of local)")
ax[2].axvline(np.median(fr) * 100, color="k", lw=1.5, label=f"median {np.median(fr)*100:.1f}%")
ax[2].set_xlabel("pixel response relative to local median [%]")
ax[2].set_ylabel("number of pixels"); ax[2].set_title(f"Noodle pixels (min {fr.min()*100:.0f}%)")
ax[2].legend(frameon=False, fontsize=12, loc="upper left")
fig.suptitle(name, fontsize=16)
fig.tight_layout()
fig.savefig(a.out, dpi=200)
print("wrote", a.out)

if a.paper:
    plt.rcParams.update({"font.family": "serif", "font.size": 9, "axes.labelsize": 9,
                         "xtick.labelsize": 9, "ytick.labelsize": 9, "legend.fontsize": 9,
                         "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
    fig, ax = plt.subplots(1, 2, figsize=(7.1, 3.4), gridspec_kw={"width_ratios": [1, 0.62]})
    ax[0].imshow(d, origin="lower", cmap="gray", vmin=v1, vmax=v2)
    ax[0].add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fill=False, ec="red", lw=1.0))
    ax[0].set_xlabel("x [px]"); ax[0].set_ylabel("y [px]")
    ax[1].imshow(sub, origin="lower", cmap="gray", vmin=s1, vmax=s2,
                 extent=(x0 - .5, x1 - .5, y0 - .5, y1 - .5))
    ax[1].contour(np.arange(x0, x1), np.arange(y0, y1), m[y0:y1, x0:x1].astype(float),
                  levels=[0.5], colors="red", linewidths=0.7)
    ax[1].set_xlabel("x [px]"); ax[1].set_ylabel("y [px]")
    fig.tight_layout(pad=0.3, w_pad=1.0)
    for ext in ("pdf", "png"):
        fig.savefig(a.paper.rsplit(".", 1)[0] + "." + ext, dpi=300)
    print("wrote", a.paper)
