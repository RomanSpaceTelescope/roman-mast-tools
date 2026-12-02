"""Quicklook of WFI09 L2 frames around the G=6.3 star (1055 EP1 ghost study).
usage: python quicklook.py L2DIR OUTDIR [max_files]"""
import sys, glob, os, numpy as np, asdf
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams["font.family"] = "serif"
RA, DEC = 250.76759258663205, 36.509679961435864
l2, out = sys.argv[1], sys.argv[2]; os.makedirs(out, exist_ok=True)
files = sorted(glob.glob(f"{l2}/**/*wfi09*_cal.asdf", recursive=True))
nmax = int(sys.argv[3]) if len(sys.argv) > 3 else len(files)
rows = []
for f in files[:nmax]:
    with asdf.open(f, lazy_load=False, memmap=False) as af:
        r = af["roman"]; d = np.asarray(r["data"], float); dq = np.asarray(r["dq"])
        w = r["meta"]["wcs"]; x, y = w.invert(RA, DEC, with_bounding_box=False)
        filt = r["meta"]["instrument"]["optical_element"]
        unit = getattr(r["data"], "unit", "?")
    lab = os.path.basename(f).replace("_cal.asdf", "")
    rows.append((lab, filt, float(x), float(y)))
    print(lab, filt, unit, f"star x={x:.1f} y={y:.1f}", flush=True)
    med = np.nanmedian(d)
    fig, ax = plt.subplots(figsize=(9, 9))
    ax.imshow(np.arcsinh((d - med) / 0.02), origin="lower", cmap="magma", vmin=-1, vmax=6)
    ax.plot(x, y, "r+", ms=20); ax.set_title(f"{lab} {filt}  star at ({x:.0f},{y:.0f})")
    fig.savefig(f"{out}/{lab}_ql.png", dpi=110); plt.close(fig)
np.savetxt(f"{out}/star_positions.txt", np.array(rows, dtype=object), fmt="%s")
