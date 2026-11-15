"""FWHM and EE50 of SCA01 ePSFs vs exposure, all F106 exposures in program 1006.

Usage (repo root):  python -I notebooks/epsf_gif/plot_fwhm_ee50.py --out notes/figures/epsf_fwhm_ee50_sca01_f106_p1006.png
"""
import argparse
import glob
import os

import numpy as np
from astropy.io import fits
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = "s3-nexus/01006/exposures"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--sca", default="01")
    ap.add_argument("--filter", default="f106")
    args = ap.parse_args()

    files = sorted(glob.glob(f"{ROOT}/*_{args.filter}/*_{args.filter}_sca{args.sca}_epsf.fits"))
    rows = []
    for f in files:
        h = fits.getheader(f, 0)
        rows.append((os.path.basename(f).split("_")[0], h["FWHM"], h["EE50"], h["EE80"], h["ELLIP"]))
    exp = [r[0] for r in rows]
    x = np.arange(len(rows))
    fwhm = np.array([r[1] for r in rows])
    ee50 = np.array([r[2] for r in rows])
    ee80 = np.array([r[3] for r in rows])
    ell = np.array([r[4] for r in rows])

    fig, (a1, a2, a3) = plt.subplots(3, 1, figsize=(9, 8.5), sharex=True, dpi=110,
                                     gridspec_kw={"height_ratios": [1.2, 1.2, 1]})
    a1.plot(x, fwhm, "o-", color="#1f4e79", ms=5)
    a1.set_ylabel("FWHM [oversampled px]")
    a1.axhline(np.median(fwhm), ls=":", color="grey", lw=1)

    a2.plot(x, ee50, "s-", color="#c0504d", ms=5, label="EE50")
    a2.set_ylabel("EE50 [px]")
    a2.axhline(np.median(ee50), ls=":", color="grey", lw=1)
    a2b = a2.twinx()
    a2b.plot(x, ee80, "^--", color="#7f7f7f", ms=4, lw=1, label="EE80")
    a2b.set_ylabel("EE80 [px]", color="#7f7f7f")

    a3.plot(x, ell, "d-", color="#4f6228", ms=5)
    a3.set_ylabel("ellipticity")
    a3.set_xlabel("exposure (sorted by ID, time order)")
    a3.set_xticks(x)
    a3.set_xticklabels([e[-7:] for e in exp], rotation=60, fontsize=7)

    fig.suptitle(f"Program 1006, {args.filter.upper()}, SCA{args.sca}: ePSF size vs exposure  (N={len(rows)})", fontsize=11)
    fig.tight_layout()
    fig.savefig(args.out)
    print(f"wrote {args.out}")
    print(f"FWHM median {np.median(fwhm):.3f} std {fwhm.std():.3f} | EE50 median {np.median(ee50):.3f} std {ee50.std():.3f}")


if __name__ == "__main__":
    main()
