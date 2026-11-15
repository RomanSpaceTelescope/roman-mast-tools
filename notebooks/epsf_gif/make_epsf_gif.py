"""Animate SCA01 ePSFs over the first N F106 exposures of program 1006.

Usage (from repo root):
    python -I notebooks/epsf_gif/make_epsf_gif.py --n 10 --out notes/figures/epsf_sca01_f106_p1006.gif
"""
import argparse
import glob
import os

import numpy as np
from astropy.io import fits
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import PillowWriter

ROOT = "s3-nexus/01006/exposures"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=10)
    ap.add_argument("--out", required=True)
    ap.add_argument("--sca", default="01")
    args = ap.parse_args()

    files = sorted(glob.glob(f"{ROOT}/*_f106/*_f106_sca{args.sca}_epsf.fits"))[: args.n]
    if not files:
        raise SystemExit("no ePSF files found")

    stamps, meta = [], []
    for f in files:
        with fits.open(f) as h:
            d = h[0].data.astype(float)
            hdr = h[0].header
        d = d / d.sum()  # unit-flux normalisation so frames are comparable
        stamps.append(d)
        meta.append((os.path.basename(f).split("_")[0], hdr.get("FWHM", np.nan), hdr.get("EE50", np.nan), hdr.get("NSTARS", -1)))

    # shared log scale across all frames so changes between exposures are visible
    peak = max(s.max() for s in stamps)
    vmin, vmax = np.log10(peak) - 4.5, np.log10(peak)

    fig, ax = plt.subplots(figsize=(5.2, 5.6), dpi=110)
    im = ax.imshow(np.log10(np.clip(stamps[0], 10**vmin, None)), origin="lower", cmap="magma", vmin=vmin, vmax=vmax)
    ax.set_xlabel("x [oversampled pix]")
    ax.set_ylabel("y [oversampled pix]")
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cb.set_label(r"$\log_{10}$ normalised flux")
    title = ax.set_title("")

    writer = PillowWriter(fps=1.5)
    with writer.saving(fig, args.out, dpi=110):
        for i, (s, m) in enumerate(zip(stamps, meta)):
            im.set_data(np.log10(np.clip(s, 10**vmin, None)))
            exp, fwhm, ee50, nst = m
            title.set_text(f"SCA{args.sca}  F106  {exp}\n"
                           f"exp {i+1}/{len(stamps)}   FWHM={fwhm:.3f} px(ov)   EE50={ee50:.3f}   N*={nst}")
            writer.grab_frame()
    plt.close(fig)
    print(f"wrote {args.out} with {len(stamps)} frames")
    for m in meta:
        print(*m)


if __name__ == "__main__":
    main()
