"""Per-exposure std of NEA epsilon and delta (mas), program 1006, F106.

Usage (repo root):  python -I notebooks/epsf_gif/plot_nea_std.py --out notes/figures/nea_std_epsilon_delta_p1006_f106.png
Reads the *_nea.csv files written by roman-nea (columns: time, t_s, epsilon_mas, delta_mas, zeta_mas).
"""
import argparse
import glob
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = "s3-nexus/01006/exposures"


def gather_nea_files(filt, extra):
    """Local roman-phot NEA files, plus the fetched ones for exposures that have no local file."""
    local = {os.path.basename(p).split("_nea.csv")[0]: p
             for p in glob.glob(f"{ROOT}/*_{filt}/*_{filt}_nea.csv")}
    if extra and os.path.isdir(extra):
        for p in glob.glob(f"{extra}/*_{filt}_nea.csv"):
            local.setdefault(os.path.basename(p).split("_nea.csv")[0], p)
    return [local[k] for k in sorted(local)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--filter", default="f106")
    ap.add_argument("--extra", default="notes/nea_1006",
                    help="folder of NEA CSVs for exposures with no local file (fills the gaps)")
    args = ap.parse_args()

    files = gather_nea_files(args.filter, args.extra)
    ids, sd_eps, sd_del, n = [], [], [], []
    for f in files:
        data = np.genfromtxt(f, delimiter=",", names=True, dtype=None, encoding="utf-8")
        eps = np.asarray(data["epsilon_mas"], float)
        dlt = np.asarray(data["delta_mas"], float)
        ids.append(os.path.basename(f).split("_")[0])
        sd_eps.append(np.nanstd(eps))
        sd_del.append(np.nanstd(dlt))
        n.append(np.isfinite(eps).sum())

    ids = np.array(ids)
    sd_eps = np.array(sd_eps)
    sd_del = np.array(sd_del)
    x = np.arange(len(ids))

    fig, ax = plt.subplots(figsize=(9, 4.6), dpi=110)
    ax.plot(x, sd_eps, "o-", color="#1f4e79", ms=5, label=r"std of $\epsilon$ (mas)")
    ax.plot(x, sd_del, "s-", color="#c0504d", ms=5, label=r"std of $\delta$ (mas)")
    ax.axhline(np.median(sd_eps), ls=":", color="#1f4e79", lw=1)
    ax.axhline(np.median(sd_del), ls=":", color="#c0504d", lw=1)
    ax.set_xticks(x)
    ax.set_xticklabels([i[-7:] for i in ids], rotation=60, fontsize=7)
    ax.set_xlabel("exposure (sorted by ID, time order)")
    ax.set_ylabel("NEA scatter within exposure [mas]")
    ax.set_title(f"Program 1006, {args.filter.upper()}: NEA std per exposure  (N={len(ids)}, "
                 f"~{int(np.median(n))} samples each)", fontsize=11)
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(args.out)
    print(f"wrote {args.out}")
    print(f"eps std median {np.median(sd_eps):.2f} mas (range {sd_eps.min():.2f}-{sd_eps.max():.2f}); "
          f"delta std median {np.median(sd_del):.2f} mas (range {sd_del.min():.2f}-{sd_del.max():.2f})")


if __name__ == "__main__":
    main()
