"""Zoom around star with hard stretch; usage: zoom.py OUT file1 file2 ..."""
import sys, os, numpy as np, asdf
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams["font.family"] = "serif"
RA, DEC = 250.76759258663205, 36.509679961435864
out = sys.argv[1]; fs = sys.argv[2:]
fig, axs = plt.subplots(1, len(fs), figsize=(6*len(fs), 6))
for ax, f in zip(np.atleast_1d(axs), fs):
    with asdf.open(f, lazy_load=False, memmap=False) as af:
        r = af["roman"]; d = np.asarray(r["data"], float); x, y = r["meta"]["wcs"].invert(RA, DEC)
        filt = r["meta"]["instrument"]["optical_element"]
    h = 700; xi, yi = int(x), int(y)
    c = d[max(yi-h,0):yi+h, max(xi-h,0):xi+h]; med = np.nanmedian(d)
    ax.imshow(np.arcsinh((c-med)/0.02), origin="lower", cmap="magma", vmin=-1, vmax=7,
              extent=(max(xi-h,0), max(xi-h,0)+c.shape[1], max(yi-h,0), max(yi-h,0)+c.shape[0]))
    ax.plot(x, y, "c+", ms=15); ax.set_title(f"{os.path.basename(f)[:26]} {filt}", fontsize=9)
fig.tight_layout(); fig.savefig(out, dpi=100)
