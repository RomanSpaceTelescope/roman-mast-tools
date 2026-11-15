"""One aligned figure: ePSF FWHM / EE50 / EE80 / ellipticity and NEA std(epsilon), std(delta),
per exposure, program 1006, F106, SCA01. Exposures are aligned on the exposure ID (x-axis is shared;
a point is missing where that exposure has no file for that product).

Usage (repo root):  python -I notebooks/epsf_gif/plot_combined.py --out notes/figures/combined_epsf_nea_p1006_f106_sca01.png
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


def exp_id(path):
    return os.path.basename(path).split("_")[0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--sca", default="01")
    ap.add_argument("--filter", default="f106")
    ap.add_argument("--extra", default="notes/nea_1006",
                    help="fetched NEA CSVs for exposures with no local file")
    args = ap.parse_args()
    f = args.filter

    epsf = {}
    for p in sorted(glob.glob(f"{ROOT}/*_{f}/*_{f}_sca{args.sca}_epsf.fits")):
        h = fits.getheader(p, 0)
        epsf[exp_id(p)] = (h["FWHM"], h["EE50"], h["EE80"], h["ELLIP"])

    nea = {}
    nea_files = sorted(glob.glob(f"{ROOT}/*_{f}/*_{f}_nea.csv"))
    have = {exp_id(p) for p in nea_files}
    nea_files += [p for p in sorted(glob.glob(f"{args.extra}/*_{f}_nea.csv")) if exp_id(p) not in have]
    for p in nea_files:
        d = np.genfromtxt(p, delimiter=",", names=True, dtype=None, encoding="utf-8")
        nea[exp_id(p)] = (np.nanstd(d["epsilon_mas"].astype(float)), np.nanstd(d["delta_mas"].astype(float)))

    ids = sorted(set(epsf) | set(nea))
    x = np.arange(len(ids))

    def col(src, k):
        return np.array([src[i][k] if i in src else np.nan for i in ids], float)

    fwhm, ee50, ee80, ell = (col(epsf, k) for k in range(4))
    s_eps, s_del = (col(nea, k) for k in range(2))

    fig, axes = plt.subplots(4, 1, figsize=(10, 11), sharex=True, dpi=110,
                             gridspec_kw={"height_ratios": [1, 1, 0.8, 1]})
    a_f, a_e, a_l, a_n = axes

    a_f.plot(x, fwhm, "o-", color="#1f4e79", ms=5)
    a_f.axhline(np.nanmedian(fwhm), ls=":", color="grey", lw=1)
    a_f.set_ylabel("FWHM\n[oversampled px]")
    a_f.set_title(f"Program 1006, {f.upper()}, SCA{args.sca}: ePSF and NEA per exposure  "
                  f"(ePSF N={len(epsf)}, NEA N={len(nea)})", fontsize=11)

    a_e.plot(x, ee50, "s-", color="#c0504d", ms=5, label="EE50")
    a_e.axhline(np.nanmedian(ee50), ls=":", color="grey", lw=1)
    a_e.set_ylabel("EE50 [px]", color="#c0504d")
    a_e2 = a_e.twinx()
    a_e2.plot(x, ee80, "^--", color="#7f7f7f", ms=4, lw=1, label="EE80")
    a_e2.set_ylabel("EE80 [px]", color="#7f7f7f")

    a_l.plot(x, ell, "d-", color="#4f6228", ms=5)
    a_l.set_ylabel("ellipticity")

    a_n.plot(x, s_eps, "o-", color="#1f4e79", ms=5, label=r"std $\epsilon$ [mas]")
    a_n.plot(x, s_del, "s-", color="#c0504d", ms=5, label=r"std $\delta$ [mas]")
    a_n.axhline(np.nanmedian(s_eps), ls=":", color="#1f4e79", lw=1)
    a_n.axhline(np.nanmedian(s_del), ls=":", color="#c0504d", lw=1)
    a_n.set_ylabel("NEA scatter\n[mas]")
    a_n.legend(frameon=False, fontsize=8, loc="upper left")

    a_n.set_xticks(x)
    a_n.set_xticklabels([i[-7:] for i in ids], rotation=60, fontsize=7)
    a_n.set_xlabel("exposure (sorted by ID, time order)")
    for a in axes:
        a.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(args.out)
    print(f"wrote {args.out}  ({len(ids)} exposures on the shared axis)")


if __name__ == "__main__":
    main()
