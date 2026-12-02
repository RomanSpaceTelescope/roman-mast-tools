"""Same detector cutout in star-on (0001) and star-off (0005/0003) frames: ghost vs detector feature.
usage: fixed_pixel_check.py OUT.png X Y HALF  file_on1 file_off1 [file_on2 file_off2 ...]"""
import sys, os, numpy as np, asdf
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams["font.family"] = "serif"
out, X, Y, h = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); fs = sys.argv[5:]
n = len(fs) // 2
fig, axs = plt.subplots(n, 2, figsize=(9, 4.5 * n), squeeze=False)
for i, f in enumerate(fs):
    with asdf.open(f, lazy_load=False, memmap=False) as af:
        d = np.asarray(af["roman"]["data"], float); dq = np.asarray(af["roman"]["dq"])
        filt = af["roman"]["meta"]["instrument"]["optical_element"]
    c = d[Y-h:Y+h, X-h:X+h]; c = np.where((dq[Y-h:Y+h, X-h:X+h] & 1) > 0, np.nan, c)
    bg = np.nanmedian(c)
    ax = axs[i // 2, i % 2]
    ax.imshow(np.arcsinh((c - bg) / 0.1), origin="lower", cmap="magma", vmin=-2, vmax=10,
              extent=(X-h, X+h, Y-h, Y+h))
    ax.set_title(f"{filt} {os.path.basename(f)[20:24]} ({'star on chip' if i % 2 == 0 else 'star off chip'})", fontsize=10)
fig.tight_layout(); fig.savefig(out, dpi=90)
