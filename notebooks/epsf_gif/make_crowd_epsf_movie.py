"""GIF of the CrowdPhot self-built ePSF (SCA01, F106, program 1006, 49 close dithers), data vs data+dumo.

Panels per frame (dither): data ePSF (log), dumo ePSF (log), data - median over dithers, dumo - data
(both differences in units of the ePSF peak). Only dithers whose phot_method contains "own-ePSF" in both runs.

Usage (repo root):
    python -I notebooks/epsf_gif/make_crowd_epsf_movie.py ROOT OUT.gif [VISIT_PREFIX [LABEL]]
    ROOT holds data/ and dumo/ roman-phot output roots; VISIT_PREFIX keeps only exposures whose label starts with it
    (e.g. 0100601001001003 = tight grid, 0100601002001003 = wide grid); LABEL goes in the title.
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
from matplotlib.animation import PillowWriter

root, out = sys.argv[1], sys.argv[2]
prefix = sys.argv[3] if len(sys.argv) > 3 else ''
label = sys.argv[4] if len(sys.argv) > 4 else ''


def load(img):
    d = {}
    for f in sorted(glob.glob(f"{root}/{img}/01006/exposures/*/*_summary.csv")):
        if "own-ePSF" not in str(pd.read_csv(f)["phot_method"].iloc[0]):
            continue
        folder = os.path.dirname(f)
        if not os.path.basename(folder).startswith(prefix):
            continue
        e = glob.glob(f"{folder}/*_sca01_epsf.fits")
        if e:
            with fits.open(e[0]) as h:
                a = h[0].data.astype(float)
                d[os.path.basename(folder)[:19]] = (a / a.sum(), h[0].header)
    return d


D, U = load("data"), load("dumo")
ids = sorted(set(D) & set(U))
print(len(D), "data,", len(U), "dumo,", len(ids), "common")
med = np.median([D[i][0] for i in ids], axis=0)
pk = max(D[i][0].max() for i in ids)
lo, hi = np.log10(pk) - 4.5, np.log10(pk)

fig, ax = plt.subplots(1, 4, figsize=(17, 4.8), dpi=90)
L = lambda a: np.log10(np.clip(a, 10**lo, None))
ims = [ax[0].imshow(L(med), origin="lower", cmap="magma", vmin=lo, vmax=hi),
       ax[1].imshow(L(med), origin="lower", cmap="magma", vmin=lo, vmax=hi),
       ax[2].imshow(med * 0, origin="lower", cmap="RdBu_r", vmin=-0.01, vmax=0.01),
       ax[3].imshow(med * 0, origin="lower", cmap="RdBu_r", vmin=-0.01, vmax=0.01)]
for a, t in zip(ax, ["data ePSF (log)", "data+dumo ePSF (log)", "data - median over dithers", "dumo - data"]):
    a.set_title(t, fontsize=10); a.set_xticks([]); a.set_yticks([])
for k, a in enumerate(ax):
    fig.colorbar(ims[k], ax=a, fraction=0.046, pad=0.02,
                 label="log10 flux" if k < 2 else "fraction of ePSF peak")
sup = fig.suptitle("")
with PillowWriter(fps=2).saving(fig, out, dpi=90) as w:
    for n, i in enumerate(ids):
        a, ha = D[i]; b, hb = U[i]
        ims[0].set_data(L(a)); ims[1].set_data(L(b))
        ims[2].set_data((a - med) / pk); ims[3].set_data((b - a) / pk)
        sup.set_text(f"1006 F106 SCA01 CrowdPhot ePSF {label}, visit {i[:16]} dither {i[-3:]}  ({n+1}/{len(ids)})   "
                     f"EE50 data/dumo = {ha['EE50']:.3f}/{hb['EE50']:.3f} px   stars {ha['NSTARS']}/{hb['NSTARS']}")
        w.grab_frame()
print("wrote", out)
