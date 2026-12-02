#!/usr/bin/env python
"""Compare SSC prism spectra of the same stars in two `*_spec.asdf` files.

Built on the reader in roman_ssc_spec.py. Stars are matched by Gaia
source_id (every exposure of A against every exposure of B holding the star, on any
SCA; --same-sca restricts to the same SCA). B is interpolated onto A's
wavelength grid over the overlap.

Usage::

    roman-ssc-spec-compare A_spec.asdf B_spec.asdf OUTDIR [--labels A B] [--max-plots 40]

Writes OUTDIR/compare_summary.csv, OUTDIR/compare_grid_*.png (overlay + ratio
per star) and OUTDIR/compare_ratio_all.png (median B/A over all stars).
Reads only the matched spectra, but still opens two large files: use SLURM.
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

import numpy as np

import roman_ssc_spec as rss

try:
    import roman_cmdlog
except Exception:  # pragma: no cover
    roman_cmdlog = None


def _xy(rec):
    r = rss.as_arrays(rec)
    x = r["wav_shift"] if "wav_shift" in r else r["wav"]
    return x, r["flux"], r["err"]


def _records(sp):
    """Yield (obj_id, exposure, det, rec) over EVERY group of a file.

    A file can hold several exposures (one group per exposure and SCA);
    SSCSpectra.group(det) only returns the first, so walk _data directly.
    """
    for key, grp in sp._data.items():
        m = rss.DET_RE.search(key)
        det = m.group(1) if m else key
        exp = key[:m.start()] if m else key
        for oid, rec in grp.items():
            yield int(oid), exp, det, rec


def matches(sa, sb, same_det=False):
    """[(obj_id, exp_a, det_a, rec_a, exp_b, det_b, rec_b)] for stars in both files.

    Every exposure of A is paired with every exposure of B that holds the star.
    """
    by_b = {}
    for oid, exp, det, rec in _records(sb):
        by_b.setdefault(oid, []).append((exp, det, rec))
    out = []
    for oid, ea, da, ra in _records(sa):
        for eb, db, rb in by_b.get(oid, []):
            if same_det and db != da:
                continue
            out.append((oid, ea, da, ra, eb, db, rb))
    return out


def compare_one(rec_a, rec_b):
    """Return dict with common grid, fluxes and summary numbers (or None)."""
    xa, fa, ea = _xy(rec_a)
    xb, fb, eb = _xy(rec_b)
    ga = np.isfinite(xa) & np.isfinite(fa)
    gb = np.isfinite(xb) & np.isfinite(fb)
    if ga.sum() < 5 or gb.sum() < 5:
        return None
    xa, fa, ea, xb, fb, eb = xa[ga], fa[ga], ea[ga], xb[gb], fb[gb], eb[gb]
    ob, oa = np.argsort(xb), np.argsort(xa)
    xa, fa, ea, xb, fb, eb = xa[oa], fa[oa], ea[oa], xb[ob], fb[ob], eb[ob]
    ok = (xa >= xb[0]) & (xa <= xb[-1])
    if ok.sum() < 5:
        return None
    x = xa[ok]
    a, b = fa[ok], np.interp(x, xb, fb)
    ea_, eb_ = ea[ok], np.interp(x, xb, eb)
    # restrict ratio stats to pixels where both spectra are above 20 % of their peak
    strong = (a > 0.2 * np.nanmax(a)) & (b > 0.2 * np.nanmax(b))
    ratio = np.where(strong, b / np.where(a == 0, np.nan, a), np.nan)
    sig = np.hypot(ea_, eb_)
    chi = (b - a) / np.where(sig > 0, sig, np.nan)
    return dict(x=x, a=a, b=b, ea=ea_, eb=eb_, ratio=ratio,
                med_ratio=float(np.nanmedian(ratio)) if strong.any() else np.nan,
                rms_ratio=float(np.nanstd(ratio)) if strong.any() else np.nan,
                chi_rms=float(np.sqrt(np.nanmean(chi ** 2))),
                n=int(ok.sum()))


def run(file_a, file_b, outdir, labels=("A", "B"), max_plots=40, per_page=12,
        same_det=False):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    rows, results = [], []
    with rss.open_spectra(file_a) as sa, rss.open_spectra(file_b) as sb:
        pairs = matches(sa, sb, same_det)
        print(f"{len(pairs)} matched (star, SCA-pair) spectra")
        for oid, ea, da, ra, eb, db, rb in pairs:
            c = compare_one(ra, rb)
            if c is None:
                continue
            mag = ra.get("mag", [np.nan])
            c.update(oid=oid, da=da, db=db, ea=ea, eb=eb)
            results.append(c)
            rows.append(dict(obj_id=oid, exp_a=ea[-18:], det_a=da, exp_b=eb[-18:], det_b=db,
                             same_sca=int(da == db),
                             mag=f"{float(mag[0]):.3f}" if len(mag) else "",
                             status_a=int(ra.get("status", -1)),
                             status_b=int(rb.get("status", -1)),
                             median_ratio_BoverA=f"{c['med_ratio']:.4f}",
                             rms_ratio=f"{c['rms_ratio']:.4f}",
                             chi_rms=f"{c['chi_rms']:.3f}", n_pix=c["n"]))
    if not results:
        print("no overlapping stars")
        return 1
    with open(outdir / "compare_summary.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    # grids: flux overlay (top) + ratio (bottom) per star
    results_sorted = sorted(results, key=lambda c: -np.nanmax(c["a"]))[:max_plots]
    for p0 in range(0, len(results_sorted), per_page):
        chunk = results_sorted[p0:p0 + per_page]
        ncol = 4
        nrow = int(np.ceil(len(chunk) / ncol))
        fig, axs = plt.subplots(nrow * 2, ncol, figsize=(4 * ncol, 3.2 * nrow),
                                sharex=True, squeeze=False,
                                gridspec_kw=dict(height_ratios=[3, 1] * nrow),
                                constrained_layout=True)
        for ax in axs.flat:
            ax.set_visible(False)
        for i, c in enumerate(chunk):
            top, bot = axs[2 * (i // ncol), i % ncol], axs[2 * (i // ncol) + 1, i % ncol]
            top.set_visible(True); bot.set_visible(True)
            top.plot(c["x"], c["a"], color="C0", lw=1, label=labels[0])
            top.plot(c["x"], c["b"], color="C3", lw=1, label=labels[1])
            top.set_title(f"{c['oid']} {c['da']}/{c['db']}  B/A={c['med_ratio']:.3f}",
                          fontsize=8)
            bot.plot(c["x"], c["ratio"], color="k", lw=0.8)
            bot.axhline(1, color="C2", lw=0.6)
            bot.set_ylim(0.5, 1.5)
            bot.set_ylabel("B/A", fontsize=7)
            if i == 0:
                top.legend(fontsize=7)
        for ax in axs[-1]:
            ax.set_xlabel("wavelength (Å)", fontsize=8)
        fig.savefig(outdir / f"compare_grid_{p0 // per_page + 1:02d}.png", dpi=110)
        plt.close(fig)

    # money plot: median ratio vs wavelength over all stars
    grid = np.linspace(7500., 18000., 300)
    R = np.array([np.interp(grid, c["x"], c["ratio"], left=np.nan, right=np.nan)
                  if np.isfinite(c["ratio"]).sum() > 5 else np.full(grid.size, np.nan)
                  for c in results])
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.5), constrained_layout=True)
    for r in R:
        axs[0].plot(grid, r, color="0.7", lw=0.4)
    same = np.array([c["da"] == c["db"] for c in results])
    axs[0].plot(grid, np.nanmedian(R, 0), color="C3", lw=2, label=f"median, all ({len(R)})")
    for m, col, nm in ((same, "C0", "same SCA"), (~same, "C2", "different SCA")):
        if m.sum() > 2:
            axs[0].plot(grid, np.nanmedian(R[m], 0), color=col, lw=1.5, label=f"median, {nm} ({m.sum()})")
    lo, hi = np.nanpercentile(R, [16, 84], axis=0)
    axs[0].fill_between(grid, lo, hi, color="C3", alpha=0.25, label="16-84 %")
    axs[0].axhline(1, color="k", lw=0.6)
    axs[0].set_ylim(0.5, 1.5)
    axs[0].set_xlabel("wavelength (Å)")
    axs[0].set_ylabel(f"{labels[1]} / {labels[0]}")
    axs[0].legend()
    axs[0].set_title(f"{len(results)} matched spectra")
    meds = [c["med_ratio"] for c in results if np.isfinite(c["med_ratio"])]
    axs[1].hist(meds, bins=np.linspace(0.5, 1.5, 41), color="C0")
    axs[1].axvline(1, color="k", lw=0.6)
    axs[1].set_xlabel(f"per-star median {labels[1]}/{labels[0]}")
    axs[1].set_ylabel("N spectra")
    axs[1].set_title(f"median {np.median(meds):.3f}, scatter {np.std(meds):.3f}")
    fig.savefig(outdir / "compare_ratio_all.png", dpi=130)
    plt.close(fig)
    print(f"wrote {outdir}/compare_summary.csv, compare_grid_*.png, compare_ratio_all.png")
    print(f"median B/A = {np.median(meds):.4f}, scatter {np.std(meds):.4f}")
    return 0


def build_parser():
    p = argparse.ArgumentParser(prog="roman-ssc-spec-compare",
                                description=__doc__.split("\n\n")[0])
    p.add_argument("file_a")
    p.add_argument("file_b")
    p.add_argument("outdir")
    p.add_argument("--labels", nargs=2, default=["A", "B"])
    p.add_argument("--max-plots", type=int, default=40,
                   help="number of brightest stars in the per-star grids")
    p.add_argument("--same-sca", action="store_true",
                   help="only pair a star with itself on the same SCA (default: all SCAs)")
    return p


def main(argv=None):
    a = build_parser().parse_args(argv)
    return run(a.file_a, a.file_b, a.outdir, tuple(a.labels), a.max_plots,
               same_det=a.same_sca)


if roman_cmdlog is not None:
    main = roman_cmdlog.logged("roman-ssc-spec-compare")(main)

if __name__ == "__main__":
    raise SystemExit(main())
