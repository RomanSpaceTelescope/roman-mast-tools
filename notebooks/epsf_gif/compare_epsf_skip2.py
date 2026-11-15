"""EE50 / EE80 / FWHM of the CrowdPhot self-built ePSF per dither: full ramps vs first 2 resultants dropped.

Usage (repo root): python -I notebooks/epsf_gif/compare_epsf_skip2.py FULL_ROOT SKIP_ROOT OUT.png OUT.csv
FULL_ROOT / SKIP_ROOT each hold data/ and dumo/ roman-phot output roots (SCA01, F106, 0100601001001003xxx tight,
0100601002001003xxx wide). Only exposures whose phot_method contains "own-ePSF" in a root are used from it.
"""
import glob
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.io import fits

full, skip, png, csv = sys.argv[1:5]
rows = []
for tag, root in (("full", full), ("skip2", skip)):
    for img in ("data", "dumo"):
        for f in sorted(glob.glob(f"{root}/{img}/01006/exposures/*/*_summary.csv")):
            if "own-ePSF" not in str(pd.read_csv(f)["phot_method"].iloc[0]):
                continue
            d = os.path.dirname(f)
            e = glob.glob(f"{d}/*_sca01_epsf.fits")
            if not e:
                continue
            h = fits.getheader(e[0])
            lab = os.path.basename(d)[:19]
            rows.append(dict(ramp=tag, image=img, visit=lab[:16], dither=int(lab[16:]), EE50=h["EE50"],
                             EE80=h["EE80"], FWHM=h["FWHM"], ELLIP=h["ELLIP"], NSTARS=h["NSTARS"]))
df = pd.DataFrame(rows)
df.to_csv(csv, index=False)
print(df.groupby(["ramp", "image", "visit"])[["EE50", "EE80", "FWHM"]].agg(["median", "std", "count"]).round(3).to_string())

fig, ax = plt.subplots(2, 2, figsize=(12, 7), sharex="col")
vis = sorted(df.visit.unique())
for j, v in enumerate(vis[:2]):
    for i, q in enumerate(("EE50", "EE80")):
        a = ax[i, j]
        for (ramp, img), g in df[df.visit == v].groupby(["ramp", "image"]):
            a.plot(g.dither, g[q], "o-" if ramp == "skip2" else "x--", ms=3, lw=0.8,
                   label=f"{img}, {'first 2 resultants dropped' if ramp == 'skip2' else 'full ramp'}")
        a.set_ylabel(f"{q} [px]")
        a.set_title(f"visit {v} ({'tight' if v.endswith('001003') else 'wide'} grid)" if i == 0 else "")
        a.grid(alpha=.3)
    ax[1, j].set_xlabel("dither number")
ax[0, 0].legend(fontsize=7)
fig.tight_layout()
fig.savefig(png, dpi=130)
print("wrote", png, csv)
