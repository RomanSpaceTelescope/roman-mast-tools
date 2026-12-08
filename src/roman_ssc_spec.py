#!/usr/bin/env python
"""Read the SSC prism spectra file (one ASDF per exposure) and list, plot or
export the spectra it holds.

File layout (verified on com-dev/CAR-192.1/r0104201001001001001_0001_spec.asdf)::

    roman:
      meta:     calspectra_created_date, optical_model, ...
      products: {'blue': {edge_coeff, errors, ...}, 'red': {...}}
      data:     { '<exposure>_wfi01_prism_cal': { obj_id: record, ... },
                  '<exposure>_wfi02_prism_cal': { ... }, ... }   (18 SCAs)

Each record is one spectrum. The keys used here:

    obj_id              Gaia DR3 source_id (int)
    flux, err, dq       1-D arrays on the spectral grid
    wav                 wavelength grid (um)
    wav_shift           wav shifted by the blue edge (use this for plots)
    xb0, xb1, yb0, yb1  bounding box of the cutout on the detector (pixels)
    blue_edge, red_edge spectral edges (pixels, with their _err)
    mag, filt           catalogue magnitude(s) and filter name(s)
    ra, dec             sky position (deg)
    det, obs_id         detector number and observation id
    status, flags       SSC quality flags (0 is clean)

Usage::

    roman-ssc-spec FILE                       # per-detector counts and a summary table
    roman-ssc-spec FILE --det wfi01 --list    # objects on one SCA, with key numbers
    roman-ssc-spec FILE --obj 1440755678616690176 --plot star.png
    roman-ssc-spec FILE --csv summary.csv     # one row per spectrum (scalars only)

Loading is lazy: only the arrays of the spectra you ask for are read, so a
1.2 GB file opens in about a second.

The code runs on the login node because it only reads metadata and one or a
few spectra. Bulk export of every spectrum belongs on SLURM.
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

try:
    import roman_cmdlog
except Exception:  # pragma: no cover - cmdlog is optional for plain library use
    roman_cmdlog = None


DET_RE = re.compile(r"_(wfi\d{2})_prism_cal$")
ARRAY_KEYS = ("flux", "err", "dq", "wav", "wav_shift", "mask", "spec2d",
              "x_trace_pix", "y_trace_pix")
SCALAR_KEYS = ("obj_id", "det", "obs_id", "status", "flags", "ra", "dec",
               "xb0", "xb1", "yb0", "yb1", "blue_edge", "red_edge",
               "blue_edge_err", "red_edge_err", "exposure_time",
               "effective_exposure_time", "apply_spatial_offset",
               "median_offset", "mean_offset", "spec_type", "cal_type")


@dataclass
class SSCSpectra:
    """Handle on one spec.asdf file. Records are read on demand."""

    path: Path
    meta: dict = field(default_factory=dict)
    products: dict = field(default_factory=dict)
    _data: dict = field(default_factory=dict, repr=False)
    _asdf: object = field(default=None, repr=False)

    # -- detectors -------------------------------------------------------
    @property
    def detectors(self) -> list[str]:
        """Detector names, e.g. ['wfi01', ..., 'wfi18'], in file order."""
        out = []
        for key in self._data:
            m = DET_RE.search(key)
            out.append(m.group(1) if m else key)
        return out

    def _group_key(self, det: str) -> str:
        for key in self._data:
            m = DET_RE.search(key)
            if (m and m.group(1) == det) or key == det:
                return key
        raise KeyError(f"detector {det!r} not in {self.path.name}; "
                       f"have {self.detectors}")

    def group(self, det: str) -> dict:
        """The {obj_id: record} dict of one detector."""
        return self._data[self._group_key(det)]

    def object_ids(self, det: str) -> list[int]:
        return [int(k) for k in self.group(det)]

    def find(self, obj_id: int) -> list[tuple[str, dict]]:
        """All (detector, record) pairs for one Gaia source_id.

        One star can land on several SCAs (dithers, overlapping prism
        traces), so this returns a list.
        """
        hits = []
        for key, group in self._data.items():
            m = DET_RE.search(key)
            det = m.group(1) if m else key
            rec = group.get(obj_id)
            if rec is None:
                rec = group.get(str(obj_id))
            if rec is not None:
                hits.append((det, rec))
        return hits

    def close(self):
        if self._asdf is not None:
            self._asdf.close()
            self._asdf = None

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()


def open_spectra(path: str | Path) -> SSCSpectra:
    """Open a spec.asdf file lazily and return an SSCSpectra handle."""
    import asdf

    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(path)
    af = asdf.open(str(path), lazy_load=True)
    roman = af.tree["roman"]
    return SSCSpectra(path=path, meta=dict(roman.get("meta", {})),
                      products=dict(roman.get("products", {})),
                      _data=roman["data"], _asdf=af)


def as_arrays(rec: dict) -> dict:
    """Copy a record with every array key materialised as a numpy array."""
    out = dict(rec)
    for k in ARRAY_KEYS:
        if k in out and out[k] is not None:
            out[k] = np.asarray(out[k])
    return out


def scalar_row(det: str, rec: dict) -> dict:
    """One flat dict of scalars for a record (no arrays)."""
    row = {"det": det}
    for k in SCALAR_KEYS:
        v = rec.get(k)
        if isinstance(v, (np.generic,)):
            v = v.item()
        if isinstance(v, (list, tuple)):
            v = ";".join(str(x) for x in v)
        row[k] = v
    row["filt"] = ";".join(str(x) for x in rec.get("filt", []))
    row["mag"] = ";".join(f"{float(x):.3f}" for x in rec.get("mag", []))
    row["n_pix"] = int(np.size(rec.get("flux", [])))
    return row


def _fmt(v, width=10):
    if v is None:
        return "-".rjust(width)
    if isinstance(v, float):
        return f"{v:.4g}".rjust(width)
    return str(v).rjust(width)


def summarise(sp: SSCSpectra) -> list[tuple[str, int, int]]:
    """(detector, n_spectra, n_with_status_0) for every SCA."""
    rows = []
    for det in sp.detectors:
        grp = sp.group(det)
        n_ok = 0
        for rec in grp.values():
            if int(rec.get("status", -1)) == 0:
                n_ok += 1
        rows.append((det, len(grp), n_ok))
    return rows


def plot_spectrum(det: str, rec: dict, out: str | Path, title: str | None = None):
    """Flux vs wavelength with the 1-sigma band (wav_shift if present, else wav)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    r = as_arrays(rec)
    x = r.get("wav_shift")
    if x is None:
        x = r["wav"]
    flux, err = r["flux"], r["err"]
    good = np.isfinite(flux) & np.isfinite(err) & np.isfinite(x)

    fig, ax = plt.subplots(figsize=(7, 4.2), constrained_layout=True)
    ax.fill_between(x[good], (flux - err)[good], (flux + err)[good],
                    color="0.85", lw=0, label="±1σ")
    ax.plot(x[good], flux[good], color="C0", lw=1.2, label="flux")
    ax.axhline(0, color="k", lw=0.5)
    # wav / wav_shift are stored in Angstrom (8116-20078 for a prism spectrum).
    # blue_edge / red_edge are detector pixels, so they are not drawn here.
    ax.set_xlabel(f"{'wav_shift' if 'wav_shift' in r else 'wav'} (Å)")
    ax.set_ylabel("flux")
    mags = ", ".join(f"{f} {m:.2f}" for f, m in zip(r.get("filt", []), r.get("mag", [])))
    ax.set_title(title or f"Gaia {int(r['obj_id'])}  {det}  ({mags})", fontsize=10)
    ax.legend(fontsize=8, loc="best")
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=150)
    plt.close(fig)
    return out


# ---------------------------------------------------------------------------
# Mask-aware re-extraction from the 2-D cutout
# ---------------------------------------------------------------------------
def extract_masked(rec: dict, nsig: float = 5.0, n_iter: int = 3,
                   min_pix: int = 3, smooth: int = 31) -> dict:
    """Profile-weighted extraction of one spectrum from its `spec2d` cutout.

    `spec2d` is (n_wavelength_rows, n_cross_dispersion_pixels); `mask` is True
    for good pixels. Per row w, with cross-dispersion profile P(x) (sums to 1):

        f(w) = sum_x M P d / sum_x M P^2          (least squares, equal weights)

    so a masked pixel does not bias the flux (a plain sum would lose its share
    of the light). Steps:

      1. P = median over rows of d / (row sum over good pixels), taken on the
         brightest 50 % of rows, smoothed over `smooth` rows along the trace.
      2. Fit f per row with the good pixels only.
      3. Residuals r = d - f P; sigma = 1.4826 MAD of r per star. Pixels with
         |r| > nsig sigma are masked (cosmic rays, spikes); refit, `n_iter` times.
      4. err(w) = sigma / sqrt(sum M P^2). Rows with fewer than `min_pix` good
         pixels, or that the SSC left empty (err == 0), are NaN.

    Returns flux, err (counts), flux_cal, err_cal (SSC response applied, see
    below), wav (Angstrom), n_good (pixels used per row) and
    n_clipped (pixels rejected beyond the SSC mask).
    """
    d = np.asarray(rec["spec2d"], float)
    m0 = np.asarray(rec["mask"], bool) & np.isfinite(d)
    wav = np.asarray(rec["wav"], float)
    ssc_err = np.asarray(rec["err"], float)
    m = m0.copy()
    for _ in range(n_iter):
        dm = np.where(m, d, 0.0)
        tot = dm.sum(1)
        with np.errstate(invalid="ignore", divide="ignore"):
            norm = np.where(m, d, np.nan) / tot[:, None]
        ok = (m.sum(1) >= d.shape[1] - 1) & (tot > 0)
        if ok.sum() < 5:
            ok = m.sum(1) >= min_pix
        bright = ok & (tot >= np.nanmedian(tot[ok]))
        P = np.nanmedian(norm[bright], axis=0)
        P = np.where(np.isfinite(P), np.clip(P, 0, None), 0.0)
        P = P / P.sum()
        den = (m * P ** 2).sum(1)
        with np.errstate(invalid="ignore", divide="ignore"):
            f = (m * P * d).sum(1) / den
        res = np.where(m, d - f[:, None] * P, np.nan)
        sig = 1.4826 * np.nanmedian(np.abs(res - np.nanmedian(res)))
        clip = m & (np.abs(d - f[:, None] * P) > nsig * max(sig, 1e-9))
        if not clip.any():
            break
        m = m & ~clip
    den = (m * P ** 2).sum(1)
    n_good = m.sum(1)
    bad = (n_good < min_pix) | (den <= 0) | (ssc_err <= 0)
    with np.errstate(invalid="ignore", divide="ignore"):
        flux = (m * P * d).sum(1) / den
        err = sig / np.sqrt(den)
    flux = np.where(bad, np.nan, flux)
    err = np.where(bad, np.nan, err)
    # Flux calibration: borrow the SSC response, smoothly. The SSC flux is
    # calibrated, our extraction is in detector counts, so the ratio is the
    # response seen by this star. Smooth it with a running median over `smooth`
    # rows so SSC's pixel-level spikes and zero rows do not enter, then multiply.
    ssc = np.asarray(rec["flux"], float)
    good = np.isfinite(flux) & (flux > 0) & (ssc > 0)
    flux_cal, err_cal = np.full_like(flux, np.nan), np.full_like(flux, np.nan)
    if good.sum() >= smooth:
        ratio = np.where(good, ssc / np.where(good, flux, 1.0), np.nan)
        h = smooth // 2
        rs = np.full_like(ratio, np.nan)
        for i in range(len(ratio)):
            w = ratio[max(0, i - h): i + h + 1]
            if np.isfinite(w).sum() >= 5:
                rs[i] = np.nanmedian(w)
        flux_cal, err_cal = flux * rs, err * rs
        # drop the off-trace pedestal: rows not above the faint-end floor
        fl = np.nanpercentile(flux_cal[np.isfinite(flux_cal)], 10)
        on = flux_cal > fl + 3 * err_cal
        flux_cal = np.where(on, flux_cal, np.nan)
    return dict(wav=wav, flux=flux, err=err, flux_cal=flux_cal, err_cal=err_cal,
                n_good=n_good, n_clipped=int((m0 & ~m).sum()), profile=P)


def diversity_plot(path, out, dets=None, wmin=7500., wmax=18000., nbin=300,
                   cache=None):
    """One figure with every spectrum of the file: normalised flux vs wavelength.

    Each spectrum (re-extracted with `extract_masked`) is divided by its median
    in 12000-17000 A and drawn as a thin line coloured by its first catalogue
    magnitude. The black line and band are the median and 16-84 % range of the
    stack; a lower strip counts how many spectra are valid in each bin.
    """
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import Normalize

    grid = np.linspace(wmin, wmax, nbin + 1)
    cen = 0.5 * (grid[1:] + grid[:-1])
    stack, mags, ids, dnames, nclip = [], [], [], [], []
    with open_spectra(path) as sp:
        for det in (dets or sp.detectors):
            for rec in sp.group(det).values():
                r = as_arrays(rec)
                try:
                    ex = extract_masked(r)
                except Exception as e:  # keep going; report how many failed
                    print(f"skip {det} {r.get('obj_id')}: {e}", file=sys.stderr)
                    continue
                f = ex["flux_cal"]
                ok = np.isfinite(f)
                if ok.sum() < 20:
                    continue
                y = np.full(nbin, np.nan)
                idx = np.digitize(ex["wav"][ok], grid) - 1
                for b in np.unique(idx[(idx >= 0) & (idx < nbin)]):
                    y[b] = np.nanmedian(f[ok][idx == b])
                sel = (cen > 12000) & (cen < 17000) & np.isfinite(y)
                if sel.sum() < 5:
                    continue
                norm = np.nanmedian(y[sel])
                if not np.isfinite(norm) or norm <= 0:
                    continue
                stack.append(y / norm)
                mg = r.get("mag", [])
                mags.append(float(mg[0]) if len(mg) else np.nan)
                ids.append(int(r["obj_id"]))
                dnames.append(det)
                nclip.append(ex["n_clipped"])
    S = np.array(stack)
    mags = np.array(mags)
    if cache:
        np.savez(cache, wav=cen, flux=S, mag=mags, obj_id=ids,
                 det=dnames, n_clipped=nclip)

    fig, (ax, ax2) = plt.subplots(2, 1, figsize=(11, 7.5), sharex=True,
                                  gridspec_kw=dict(height_ratios=[6, 1]),
                                  constrained_layout=True)
    norm_c = Normalize(np.nanpercentile(mags, 2), np.nanpercentile(mags, 98))
    cmap = plt.get_cmap("viridis_r")
    for y, mg in zip(S[np.argsort(-mags)], np.sort(mags)[::-1]):
        ax.plot(cen / 1e4, y, lw=0.35, alpha=0.25,
                color=cmap(norm_c(mg)) if np.isfinite(mg) else "0.5")
    p16, p50, p84 = np.nanpercentile(S, [16, 50, 84], axis=0)
    ax.fill_between(cen / 1e4, p16, p84, color="k", alpha=0.18, lw=0,
                    label="16-84 % of all spectra")
    ax.plot(cen / 1e4, p50, "k", lw=1.8, label="median")
    ax.set_ylim(-0.3, 3.0)
    ax.axhline(0, color="k", lw=0.5)
    ax.set_ylabel("flux / median(1.2-1.7 um)")
    ax.set_title(f"{Path(path).name}: {len(S)} spectra, mask-aware extraction")
    ax.legend(loc="upper right", fontsize=9)
    sm = plt.cm.ScalarMappable(norm=norm_c, cmap=cmap)
    fig.colorbar(sm, ax=[ax, ax2], label="catalogue magnitude (first filter)",
                 pad=0.01)
    ax2.plot(cen / 1e4, np.isfinite(S).sum(0), color="C0")
    ax2.set_ylabel("N valid")
    ax2.set_xlabel("wavelength (um)")
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=170)
    plt.close(fig)
    return S, mags


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="roman-ssc-spec",
        description="List, plot or export spectra from an SSC prism spec.asdf file.")
    p.add_argument("file", help="path to *_spec.asdf")
    p.add_argument("--det", help="one detector, e.g. wfi01 (or full key)")
    p.add_argument("--list", action="store_true",
                   help="list objects on --det (needs --det)")
    p.add_argument("--obj", type=int,
                   help="Gaia source_id to show (all detectors it appears on)")
    p.add_argument("--plot", metavar="PNG",
                   help="with --obj: write a spectrum plot (one file per hit if several: suffix _wfiNN)")
    p.add_argument("--csv", metavar="CSV",
                   help="write one row per spectrum (scalars only) to CSV")
    p.add_argument("--diversity", metavar="PNG",
                   help="one plot of every spectrum (mask-aware re-extraction from "
                        "spec2d, normalised); use --diversity-npz to save the stack. "
                        "Slow for a whole file: run through SLURM")
    p.add_argument("--diversity-npz", metavar="NPZ",
                   help="with --diversity: save the normalised stack")
    p.add_argument("--print-arrays", action="store_true",
                   help="with --obj: print flux/err/wav_shift arrays")
    return p


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    if args.list and not args.det:
        print("--list needs --det", file=sys.stderr)
        return 2

    if args.diversity:
        S, mags = diversity_plot(args.file, args.diversity,
                                 dets=[args.det] if args.det else None,
                                 cache=args.diversity_npz)
        print(f"diversity plot of {len(S)} spectra -> {args.diversity}")
        return 0

    with open_spectra(args.file) as sp:
        if args.obj is None and args.csv is None and not args.list:
            print(f"{sp.path.name}")
            print(f"  roman/meta: {sp.meta}")
            print(f"  {'det':<8}{'n_spectra':>10}{'status==0':>12}")
            for det, n, n_ok in summarise(sp):
                print(f"  {det:<8}{n:>10}{n_ok:>12}")

        if args.list:
            grp = sp.group(args.det)
            print(f"{'obj_id':>20} {'status':>7} {'xb0':>6} {'xb1':>6} "
                  f"{'yb0':>6} {'yb1':>6} {'blue':>9} {'red':>9} {'mag':>8}")
            for oid, rec in grp.items():
                mag = rec.get("mag", [np.nan])
                mag0 = float(mag[0]) if len(mag) else float("nan")
                print(f"{int(oid):>20} {int(rec.get('status', -1)):>7} "
                      f"{int(rec['xb0']):>6} {int(rec['xb1']):>6} "
                      f"{int(rec['yb0']):>6} {int(rec['yb1']):>6} "
                      f"{_fmt(rec.get('blue_edge'), 9)} {_fmt(rec.get('red_edge'), 9)} "
                      f"{mag0:>8.3f}")

        if args.obj is not None:
            hits = sp.find(args.obj)
            if not hits:
                print(f"obj_id {args.obj} not found in {sp.path.name}", file=sys.stderr)
                return 1
            for det, rec in hits:
                row = scalar_row(det, rec)
                print(f"--- obj_id {args.obj} on {det} ---")
                for k in ("obs_id", "ra", "dec", "xb0", "xb1", "yb0", "yb1",
                          "status", "flags", "blue_edge", "red_edge",
                          "exposure_time", "filt", "mag", "n_pix"):
                    print(f"  {k:<16} {row.get(k)}")
                if args.print_arrays:
                    r = as_arrays(rec)
                    for i in range(r["flux"].size):
                        print(f"  {r['wav_shift'][i]:10.5f} {r['flux'][i]:14.6e} "
                              f"{r['err'][i]:14.6e} {int(r['dq'][i])}")
                if args.plot:
                    base = Path(args.plot)
                    out = base if len(hits) == 1 else base.with_name(
                        f"{base.stem}_{det}{base.suffix}")
                    print(f"  plot -> {plot_spectrum(det, rec, out)}")

        if args.csv:
            rows = []
            for det in sp.detectors:
                for oid, rec in sp.group(det).items():
                    rows.append(scalar_row(det, rec))
            if rows:
                out = Path(args.csv)
                out.parent.mkdir(parents=True, exist_ok=True)
                with open(out, "w", newline="") as fh:
                    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
                    w.writeheader()
                    w.writerows(rows)
                print(f"wrote {len(rows)} rows -> {out}")
    return 0


if roman_cmdlog is not None:  # log like every other roman-* CLI
    main = roman_cmdlog.logged("roman-ssc-spec")(main)


if __name__ == "__main__":
    raise SystemExit(main())
