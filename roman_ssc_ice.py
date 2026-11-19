#!/usr/bin/env python
"""roman-ssc-ice: compare SSC prism spectra between epochs and look for ice.

Ice on the detectors changes how much light they reflect, by a different
amount at each wavelength (thin-film interference). The SSC prism spectra of
the spectroscopic ice monitor (program 1042, CAR-192) see the same stars at the
same detector pixels again and again. For one star, the ratio of its spectrum at
epoch t to its spectrum at a reference epoch removes the star's own SED and the
system throughput; what is left is the change of the detector:

    R(s, t, lam) = F(s, t, lam) / F(s, ref, lam)        (same star, SCA, pixel)

Each R is divided by its median over --norm (default 1.2-1.7 um), which removes
grey changes (exposure level, pointing, a grey throughput loss), so only the
*shape* is left. The median over stars per SCA and epoch is what is plotted and
fitted.

    *_spec.asdf (any number, any folders)
        │  stage 1, per file (SLURM array: --count, --slurm-array)
        ▼
    extract_masked() per spectrum ─► binned on one lam grid ─► OUT/cache/<file>.npz
        │  stage 2 (--merge, or the default when all caches exist)
        ▼
    match (Gaia id, SCA, pointing, |Δpixel| < --max-shift) ─► ratio to the family's
    reference epoch ─► normalise ─► median per SCA x epoch  ─► OUT/ssc_ice_ratios.csv
        │
        ▼
    thin-film fit per SCA: d_ref + Δd(epoch), vs a flat (grey-only) model
        ─► OUT/ssc_ice_fit.csv, OUT/ssc_ice_summary.json, plots

The film model is roman_ice's (vacuum | ice n = 1.29 | coating | HgCdTe), the
detected fraction is 1 - |r|^2, so the model ratio is

    M(lam) = [1 - R(lam, d_ref + Δd)] / [1 - R(lam, d_ref)],   normalised like the data.

"Family" = a set of epochs that point the same way (default: same pass of the
program, because 1042's pass 1 and pass 2 use different dither patterns). Each
family has its own reference epoch (its earliest), so ratios never mix pointings.

Usage::

    roman-ssc-ice /mnt/ssc/com-dev/com-dev --out-dir OUT --times p1042.csv --workers 8
    roman-ssc-ice DIR --out-dir OUT --count                    # number of files
    sbatch --array=0-N ... roman-ssc-ice DIR --out-dir OUT --slurm-array
    roman-ssc-ice DIR --out-dir OUT --merge --times p1042.csv  # stage 2 only

--times takes the CSV of `roman-mast --program 1042 --detector 1 --data-level none
--csv p1042.csv` (columns visit_id, exposure, exposure_start_time); without it the
epochs are only ordered (EP, pass) and no growth rate is fitted.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import sys
from pathlib import Path

import numpy as np

try:
    import roman_cmdlog
except Exception:  # pragma: no cover
    roman_cmdlog = None

FILE_RE = re.compile(r"r(\d{19})_(\d{4})_spec\.asdf$")
FLUX_MODES = ("counts", "cal", "ssc")
WMIN, WMAX, NBIN = 7500.0, 18000.0, 105          # Angstrom; 100 A bins
NORM_UM = (1.2, 1.7)
D_GRID_NM = np.arange(0.0, 3000.0 + 1e-9, 2.0)   # film thickness grid
D_REF_GRID_NM = np.arange(0.0, 2000.0 + 1e-9, 10.0)
DD_MAX_NM = 400.0                                # |Δd| scanned per epoch
DEFAULT_COATING = (1.87, 154.0)                  # 1043 EP3 one-layer fit (docs/workflows/ice.md §4)
PROBE_UM = (0.85, 1.0, 1.1, 1.3, 1.5, 1.7)


def _log(msg):
    print(f"[roman_ssc_ice] {msg}", flush=True)


# --------------------------------------------------------------------------- #
# files
# --------------------------------------------------------------------------- #
def find_files(paths):
    """Every *_spec.asdf under the given files / folders (recursive, sorted)."""
    out = []
    for p in paths:
        p = Path(p)
        if p.is_file():
            out.append(p)
        elif p.is_dir():
            out.extend(sorted(q for q in p.rglob("*_spec.asdf") if q.is_file()))
    seen, uniq = set(), []
    for p in out:
        k = str(p.resolve())
        if k not in seen:
            seen.add(k)
            uniq.append(p)
    return uniq


def file_info(path):
    """dict(visit_id, exposure, program, execution_plan, pass, segment,
    observation, visit, dataset) from a file name r<visit>_<exp>_spec.asdf."""
    import roman_mast
    m = FILE_RE.search(Path(path).name)
    if not m:
        raise ValueError(f"{path}: not r<19-digit visit>_<exposure>_spec.asdf")
    info = roman_mast.parse_visit_id(m.group(1))
    info.update(visit_id=m.group(1), exposure=int(m.group(2)),
                dataset=Path(path).parent.name, file=str(path))
    return info


def cache_path(out_dir, path):
    return Path(out_dir) / "cache" / (Path(path).name.replace(".asdf", "") +
                                      f"__{Path(path).parent.name}.npz")


# --------------------------------------------------------------------------- #
# stage 1: extract and bin every spectrum of one file
# --------------------------------------------------------------------------- #
def _bin(wav, f, edges):
    """Median of f in each wavelength bin (NaN where empty)."""
    nb = len(edges) - 1
    y = np.full(nb, np.nan)
    ok = np.isfinite(f) & np.isfinite(wav)
    if not ok.any():
        return y
    idx = np.digitize(wav[ok], edges) - 1
    fo = f[ok]
    for b in np.unique(idx[(idx >= 0) & (idx < nb)]):
        y[b] = np.median(fo[idx == b])
    return y


def _clean_ssc(rec):
    """SSC 1-D flux with its spikes and empty rows removed (5-row running
    median, |x - med| > 5 MAD -> NaN; err == 0 -> NaN)."""
    f = np.asarray(rec["flux"], float).copy()
    e = np.asarray(rec["err"], float)
    f[~(e > 0)] = np.nan
    n = f.size
    med = np.array([np.nanmedian(f[max(0, i - 2): i + 3]) if
                    np.isfinite(f[max(0, i - 2): i + 3]).any() else np.nan
                    for i in range(n)])
    r = f - med
    s = 1.4826 * np.nanmedian(np.abs(r))
    if np.isfinite(s) and s > 0:
        f[np.abs(r) > 5 * s] = np.nan
    return f


def extract_file(path, out_dir, edges=None, overwrite=False):
    """Bin every spectrum of one file on `edges` (Angstrom) in the three flux
    modes and save OUT/cache/<file>.npz. Returns the cache path."""
    import roman_ssc_spec as rss
    edges = np.linspace(WMIN, WMAX, NBIN + 1) if edges is None else edges
    cp = cache_path(out_dir, path)
    if cp.exists() and not overwrite:
        return cp
    cp.parent.mkdir(parents=True, exist_ok=True)
    info = file_info(path)
    cols = {k: [] for k in ("obj_id", "det", "xb0", "yb0", "mag", "n_clipped")}
    flux = {k: [] for k in FLUX_MODES}
    n_fail = 0
    with rss.open_spectra(path) as sp:
        for det in sp.detectors:
            for rec in sp.group(det).values():
                r = rss.as_arrays(rec)
                try:
                    ex = rss.extract_masked(r)
                except Exception as e:      # keep going, count failures
                    n_fail += 1
                    if n_fail <= 5:
                        _log(f"skip {Path(path).name} {det} {r.get('obj_id')}: {e}")
                    continue
                wav = np.asarray(r["wav"], float)
                flux["counts"].append(_bin(wav, ex["flux"], edges))
                flux["cal"].append(_bin(wav, ex["flux_cal"], edges))
                flux["ssc"].append(_bin(wav, _clean_ssc(r), edges))
                mg = r.get("mag", [])
                cols["obj_id"].append(int(r["obj_id"]))
                cols["det"].append(int(det[3:]) if det.startswith("wfi") else -1)
                cols["xb0"].append(float(r.get("xb0", np.nan)))
                cols["yb0"].append(float(r.get("yb0", np.nan)))
                cols["mag"].append(float(mg[0]) if len(mg) else np.nan)
                cols["n_clipped"].append(int(ex["n_clipped"]))
    arrays = {k: np.asarray(v) for k, v in cols.items()}
    nb = len(edges) - 1
    for k, v in flux.items():
        arrays[f"flux_{k}"] = np.asarray(v, float).reshape(-1, nb)
    meta = dict(info, n_spectra=int(arrays["obj_id"].size), n_fail=n_fail)
    np.savez(cp, edges=edges, meta=json.dumps(meta), **arrays)
    _log(f"{Path(path).name}: {meta['n_spectra']} spectra ({n_fail} failed) -> {cp}")
    return cp


def _extract_one(args):
    path, out_dir, overwrite = args
    return str(extract_file(path, out_dir, overwrite=overwrite))


# --------------------------------------------------------------------------- #
# stage 2: epochs, matching, ratios
# --------------------------------------------------------------------------- #
def read_times(path):
    """{(visit_id, exposure): start time as MJD} from a roman-mast --csv."""
    from astropy.time import Time
    out = {}
    with open(path) as fh:
        for row in csv.DictReader(fh):
            t = row.get("exposure_start_time")
            if not t:
                continue
            out[(row["visit_id"], int(row["exposure"]))] = Time(t, scale="utc").mjd
    return out


def load_caches(out_dir, files):
    caches = []
    for p in files:
        cp = cache_path(out_dir, p)
        if not cp.exists():
            raise SystemExit(f"[roman_ssc_ice] missing cache {cp}: run stage 1 first")
        z = np.load(cp, allow_pickle=False)
        d = {k: z[k] for k in z.files if k != "meta"}
        d["meta"] = json.loads(str(z["meta"]))
        caches.append(d)
    return caches


def assign_epochs(caches, times=None, family="pass"):
    """Label every cache with its epoch ('EP2 P1') and family; time = mean MJD of
    its exposures when `times` has them. Two files of the same visit + exposure
    from different folders are different processings: the folder goes into the
    label so they stay apart."""
    seen = {}
    for c in caches:
        m = c["meta"]
        seen.setdefault((m["visit_id"], m["exposure"]), set()).add(m["dataset"])
    dup = any(len(v) > 1 for v in seen.values())
    for c in caches:
        m = c["meta"]
        lab = f"EP{m['execution_plan']} P{m['pass']}"
        if dup:
            lab = f"{m['dataset']}:{lab}"
        m["epoch"] = lab
        m["family"] = (f"P{m['pass']}" if family == "pass" else "all")
        if dup:
            m["family"] = f"{m['dataset']}:{m['family']}"
        m["pointing"] = (m["segment"], m["observation"], m["visit"], m["exposure"])
        m["mjd"] = (times or {}).get((m["visit_id"], m["exposure"]), np.nan)
    ep = {}
    for c in caches:
        m = c["meta"]
        ep.setdefault(m["epoch"], dict(family=m["family"], mjd=[], n_files=0,
                                       ep=m["execution_plan"], ps=m["pass"]))
        ep[m["epoch"]]["mjd"].append(m["mjd"])
        ep[m["epoch"]]["n_files"] += 1
    for v in ep.values():
        mj = np.asarray(v["mjd"], float)
        v["mjd"] = float(np.nanmean(mj)) if np.isfinite(mj).any() else np.nan
    return ep


def _order(ep):
    """Epoch labels ordered by time (if known), then (EP, pass)."""
    return sorted(ep, key=lambda k: (np.nan_to_num(ep[k]["mjd"], nan=1e9),
                                     ep[k]["ep"], ep[k]["ps"], k))


def norm_window(edges, norm_um=NORM_UM):
    cen = 0.5 * (edges[1:] + edges[:-1]) / 1e4
    return (cen >= norm_um[0]) & (cen <= norm_um[1])


def ratios(caches, ep, mode="counts", ref=None, max_shift=20.0, norm_um=NORM_UM,
           min_bins=10):
    """Per-star normalised ratios to the family's reference epoch.

    Returns {family: dict(ref=label, epochs=[labels], stars={epoch: dict(R (n, nb),
    det, obj_id, mag)})}. A star counts when it is on the same SCA, at the same
    pointing (segment, observation, visit, exposure) and within `max_shift` px
    of its reference cutout corner."""
    edges = caches[0]["edges"]
    win = norm_window(edges, norm_um)
    fams = {}
    for lab in _order(ep):
        fams.setdefault(ep[lab]["family"], []).append(lab)
    out = {}
    for fam, labs in fams.items():
        r = ref if (ref and ref in labs) else labs[0]
        # reference spectra keyed (obj, det, pointing)
        refd = {}
        for c in caches:
            m = c["meta"]
            if m["epoch"] != r:
                continue
            f = c[f"flux_{mode}"]
            for i in range(f.shape[0]):
                refd[(int(c["obj_id"][i]), int(c["det"][i]), tuple(m["pointing"]))] = (
                    f[i], c["xb0"][i], c["yb0"][i])
        stars = {}
        for lab in labs:
            R, det, oid, mag = [], [], [], []
            for c in caches:
                m = c["meta"]
                if m["epoch"] != lab:
                    continue
                f = c[f"flux_{mode}"]
                for i in range(f.shape[0]):
                    k = (int(c["obj_id"][i]), int(c["det"][i]), tuple(m["pointing"]))
                    hit = refd.get(k)
                    if hit is None:
                        continue
                    f0, x0, y0 = hit
                    if (np.isfinite(x0) and np.isfinite(c["xb0"][i]) and
                            max(abs(c["xb0"][i] - x0), abs(c["yb0"][i] - y0)) > max_shift):
                        continue
                    with np.errstate(invalid="ignore", divide="ignore"):
                        q = np.where((f0 > 0) & (f[i] > 0), f[i] / f0, np.nan)
                    if np.isfinite(q[win]).sum() < 3 or np.isfinite(q).sum() < min_bins:
                        continue
                    q = q / np.nanmedian(q[win])
                    R.append(q)
                    det.append(k[1])
                    oid.append(k[0])
                    mag.append(c["mag"][i])
            nb = len(edges) - 1
            stars[lab] = dict(R=np.asarray(R, float).reshape(-1, nb), det=np.asarray(det, int),
                              obj_id=np.asarray(oid, np.int64), mag=np.asarray(mag, float))
        out[fam] = dict(ref=r, epochs=labs, stars=stars)
    return out


def robust_median(R, clip=5.0):
    """Median over stars per bin, its error (1.2533 x 1.4826 MAD / sqrt(N)) and N,
    after dropping stars more than `clip` MAD away in that bin."""
    if R.shape[0] == 0:
        nb = R.shape[1]
        return np.full(nb, np.nan), np.full(nb, np.nan), np.zeros(nb, int)
    with np.errstate(all="ignore"), _quiet():
        med = np.nanmedian(R, 0)
        mad = 1.4826 * np.nanmedian(np.abs(R - med), 0)
        keep = np.abs(R - med) <= clip * np.where(mad > 0, mad, np.inf)
        Rc = np.where(keep, R, np.nan)
        med = np.nanmedian(Rc, 0)
        mad = 1.4826 * np.nanmedian(np.abs(Rc - med), 0)
        n = np.isfinite(Rc).sum(0)
        err = 1.2533 * mad / np.sqrt(np.maximum(n, 1))
    err = np.where(n >= 3, err, np.nan)
    med = np.where(n >= 3, med, np.nan)
    return med, err, n


class _quiet:
    def __enter__(self):
        import warnings
        self._w = warnings.catch_warnings()
        self._w.__enter__()
        warnings.simplefilter("ignore", RuntimeWarning)

    def __exit__(self, *a):
        self._w.__exit__(*a)


def summarise(fams, edges):
    """Long table: family, epoch, det (0 = all SCAs), bin centre, median, err, n."""
    cen = 0.5 * (edges[1:] + edges[:-1]) / 1e4
    rows = []
    for fam, F in fams.items():
        for lab in F["epochs"]:
            s = F["stars"][lab]
            for det in [0] + sorted(set(s["det"].tolist())):
                R = s["R"] if det == 0 else s["R"][s["det"] == det]
                med, err, n = robust_median(R)
                n_st = int(R.shape[0])
                for j in range(cen.size):
                    rows.append(dict(family=fam, epoch=lab, ref=F["ref"], det=det,
                                     wav_um=round(float(cen[j]), 5), ratio=med[j],
                                     err=err[j], n=int(n[j]), n_stars=n_st))
    return rows


# --------------------------------------------------------------------------- #
# thin-film model
# --------------------------------------------------------------------------- #
def film_T(lam_um, coating=DEFAULT_COATING, d_grid=D_GRID_NM, n_ice=None):
    """(len(d_grid), len(lam)) detected fraction 1 - |r|^2 for ice thickness d."""
    import roman_ice
    n_ice = roman_ice.N_ICE if n_ice is None else n_ice
    layers = tuple(zip(coating[0::2], coating[1::2]))
    coat = roman_ice.Coating(layers, roman_ice.N_SUB)
    T = np.empty((d_grid.size, np.size(lam_um)))
    for i, d in enumerate(d_grid):
        T[i] = 1.0 - np.abs(roman_ice.reflection(lam_um, float(d), coat, n_ice)) ** 2
    return T


def model_ratio(T, i_ref, i_d, win):
    """Normalised model ratio T[i_d] / T[i_ref] (median over `win` = 1)."""
    m = T[i_d] / T[i_ref]
    return m / np.median(m[..., win], axis=-1, keepdims=True)


def fit_film(lam_um, curves, win, coating=DEFAULT_COATING, d_ref=None, n_ice=None,
             fit_mask=None):
    """Fit one SCA: shared d_ref (grid, unless given) + Δd per epoch.

    curves: [(med, err), ...] for the non-reference epochs. Returns dict with
    d_ref, dd (per epoch), dd_err (Δχ² = 1), chi2_film, chi2_flat, dof, model
    curves. The flat model is R = 1 (shape unchanged)."""
    T = film_T(lam_um, coating, D_GRID_NM, n_ice)
    step = D_GRID_NM[1] - D_GRID_NM[0]
    n_dd = int(DD_MAX_NM / step)
    fm = np.ones(lam_um.size, bool) if fit_mask is None else fit_mask
    data = []
    for med, err in curves:
        ok = fm & np.isfinite(med) & np.isfinite(err) & (err > 0)
        data.append((med, err, ok))
    refs = (np.array([int(round(d_ref / step))]) if d_ref is not None else
            np.round(D_REF_GRID_NM / step).astype(int))
    best = None
    for ir in refs:
        lo, hi = max(0, ir - n_dd), min(D_GRID_NM.size - 1, ir + n_dd)
        M = model_ratio(T, ir, np.arange(lo, hi + 1), win)          # (nd, nl)
        tot, picks = 0.0, []
        for med, err, ok in data:
            if ok.sum() < 3:
                picks.append((np.nan, np.full(M.shape[0], np.nan)))
                continue
            c2 = np.sum(((med[ok] - M[:, ok]) / err[ok]) ** 2, axis=1)
            picks.append((int(np.argmin(c2)), c2))
            tot += float(np.min(c2))
        if best is None or tot < best[0]:
            best = (tot, ir, lo, picks, M)
    tot, ir, lo, picks, M = best
    dd, dde, chi_film, models = [], [], [], []
    chi_flat, dof = 0.0, 0
    for (med, err, ok), (k, c2) in zip(data, picks):
        if not np.isfinite(k):
            dd.append(np.nan); dde.append(np.nan); chi_film.append(np.nan)
            models.append(np.full(lam_um.size, np.nan))
            continue
        k = int(k)
        dd.append(float(D_GRID_NM[lo + k] - D_GRID_NM[ir]))
        within = np.where(c2 <= c2[k] + 1.0)[0]
        dde.append(float(max(step / 2, 0.5 * step * (within.max() - within.min()))))
        chi_film.append(float(c2[k]))
        models.append(M[k])
        chi_flat += float(np.sum(((med[ok] - 1.0) / err[ok]) ** 2))
        dof += int(ok.sum())
    n_par = (0 if d_ref is not None else 1) + int(np.isfinite(dd).sum())
    return dict(d_ref=float(D_GRID_NM[ir]), d_ref_fixed=d_ref is not None, dd=dd,
                dd_err=dde, chi2_film=float(np.nansum(chi_film)), chi2_flat=chi_flat,
                dof=dof, n_par=n_par, chi2_epoch=chi_film, models=models)


def fit_rate(mjd, dd, dde):
    """Weighted straight line Δd = rate x Δt through the origin (the reference
    epoch has Δd = 0 by definition). mjd = days since the reference. Returns
    rate (nm/day) and its error, scaled by sqrt(chi2_r) when that is > 1."""
    t = np.asarray(mjd, float)
    y = np.asarray(dd, float)
    e = np.asarray(dde, float)
    ok = np.isfinite(t) & np.isfinite(y) & np.isfinite(e) & (e > 0)
    if ok.sum() < 1:
        return np.nan, np.nan
    x = t[ok]
    w = 1 / e[ok] ** 2
    rate = np.sum(w * x * y[ok]) / np.sum(w * x * x)
    err = 1 / np.sqrt(np.sum(w * x * x))
    chi = np.sum(w * (y[ok] - rate * x) ** 2)
    dof = max(ok.sum() - 1, 1)
    return float(rate), float(err * np.sqrt(max(chi / dof, 1.0)))


# --------------------------------------------------------------------------- #
# plots
# --------------------------------------------------------------------------- #
def _plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    return plt


FP_POS = {  # focal-plane layout (row, col) as in roman_ice_public_plots.fp_axes
    3: (0, 0), 6: (0, 1), 9: (0, 2), 12: (0, 3), 15: (0, 4), 18: (0, 5),
    2: (1, 0), 5: (1, 1), 8: (1, 2), 11: (1, 3), 14: (1, 4), 17: (1, 5),
    1: (2, 0), 4: (2, 1), 7: (2, 2), 10: (2, 3), 13: (2, 4), 16: (2, 5)}


def plot_money(fam, F, rows, fits, ep, path, title=""):
    """Focal-plane median ratio per epoch (data with errors, film fit dashed),
    residual panel, star count strip."""
    plt = _plt()
    labs = [l for l in F["epochs"] if l != F["ref"]]
    fig, (a1, a2, a3) = plt.subplots(3, 1, figsize=(10, 9), sharex=True,
                                     gridspec_kw=dict(height_ratios=[5, 2, 1]),
                                     constrained_layout=True)
    cmap = plt.get_cmap("viridis")
    fit0 = fits.get((fam, 0))
    for i, lab in enumerate(labs):
        rr = [r for r in rows if r["family"] == fam and r["epoch"] == lab and r["det"] == 0]
        x = np.array([r["wav_um"] for r in rr])
        y = np.array([r["ratio"] for r in rr], float)
        e = np.array([r["err"] for r in rr], float)
        n = np.array([r["n"] for r in rr])
        col = cmap(i / max(len(labs) - 1, 1))
        dt = ep[lab]["mjd"] - ep[F["ref"]]["mjd"]
        tag = f"{lab}" + (f" (+{dt:.1f} d)" if np.isfinite(dt) else "")
        a1.errorbar(x, 100 * (y - 1), 100 * e, fmt="o", ms=2.5, lw=0.8, color=col,
                    label=tag)
        a3.plot(x, n, color=col, lw=1)
        if fit0 is not None:
            k = labs.index(lab)
            mdl = fit0["models"][k]
            a1.plot(x, 100 * (mdl - 1), "--", color=col, lw=1.4)
            a2.errorbar(x, 100 * (y - mdl), 100 * e, fmt="o", ms=2, lw=0.6, color=col)
    a1.axhline(0, color="k", lw=0.6)
    a2.axhline(0, color="k", lw=0.6)
    a1.axvspan(*NORM_UM, color="0.92", zorder=0, label="normalisation window")
    a1.set_ylabel(f"spectrum / {F['ref']}  − 1  (%)")
    if fit0 is not None:
        a1.set_title(f"{title}\nfamily {fam}: all SCAs; dashed = thin-film fit "
                     f"(d_ref {fit0['d_ref']:.0f} nm, χ² film {fit0['chi2_film']:.0f} "
                     f"vs flat {fit0['chi2_flat']:.0f}, {fit0['dof']} points)", fontsize=10)
    a1.legend(fontsize=8, ncol=2)
    a2.set_ylabel("data − film (%)")
    a3.set_ylabel("N stars")
    a3.set_xlabel("wavelength (µm)")
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_heatmap(fam, F, rows, path, vmax=None, title=""):
    """3 x 6 focal-plane grid: x = wavelength, y = epoch, colour = R − 1 (%)."""
    plt = _plt()
    from matplotlib.colors import TwoSlopeNorm
    labs = F["epochs"]
    rr = [r for r in rows if r["family"] == fam and r["det"] > 0]
    if not rr:
        return
    x = np.unique([r["wav_um"] for r in rr])
    vals = np.array([r["ratio"] for r in rr], float)
    vmax = vmax or max(0.2, float(np.nanpercentile(np.abs(100 * (vals - 1)), 98)))
    fig, axes = plt.subplots(3, 6, figsize=(16, 7.5), sharex=True, sharey=True,
                             constrained_layout=True)
    norm = TwoSlopeNorm(0, -vmax, vmax)
    im = None
    for det, (i, j) in FP_POS.items():
        ax = axes[i, j]
        img = np.full((len(labs), x.size), np.nan)
        for r in rr:
            if r["det"] == det:
                img[labs.index(r["epoch"]), np.searchsorted(x, r["wav_um"])] = 100 * (r["ratio"] - 1)
        im = ax.pcolormesh(np.r_[x - 0.005, x[-1] + 0.005], np.arange(len(labs) + 1),
                           img, cmap="RdBu_r", norm=norm, shading="flat")
        ax.set_title(f"SCA {det}", fontsize=9)
        if j == 0:
            ax.set_yticks(np.arange(len(labs)) + 0.5)
            ax.set_yticklabels(labs, fontsize=7)
        if i == 2:
            ax.set_xlabel("λ (µm)")
    fig.colorbar(im, ax=axes, label=f"spectrum / {F['ref']} − 1 (%)", shrink=0.8)
    fig.suptitle(f"{title} family {fam}: median ratio to {F['ref']} per SCA "
                 "(blank = no matched stars)", fontsize=11)
    fig.savefig(path, dpi=130)
    plt.close(fig)


def plot_vs_time(fam, F, rows, ep, path, probes=PROBE_UM, title=""):
    """Ratio − 1 at a few wavelengths vs time (or epoch order): thin = SCAs,
    thick = all SCAs."""
    plt = _plt()
    labs = F["epochs"]
    t = np.array([ep[l]["mjd"] for l in labs], float)
    use_t = np.isfinite(t).all()
    xs = (t - t[0]) if use_t else np.arange(len(labs))
    fig, axes = plt.subplots(2, (len(probes) + 1) // 2, figsize=(14, 6.5), sharex=True,
                             constrained_layout=True)
    for ax, lam in zip(axes.ravel(), probes):
        dets = sorted({r["det"] for r in rows if r["family"] == fam})
        for det in dets:
            yy, ee = [], []
            for lab in labs:
                rr = [r for r in rows if r["family"] == fam and r["epoch"] == lab and r["det"] == det]
                if not rr:
                    yy.append(np.nan); ee.append(np.nan); continue
                k = int(np.argmin([abs(r["wav_um"] - lam) for r in rr]))
                yy.append(100 * (rr[k]["ratio"] - 1)); ee.append(100 * rr[k]["err"])
            if det == 0:
                ax.errorbar(xs, yy, ee, fmt="o-", color="k", lw=2, ms=4, zorder=5,
                            label="all SCAs")
            else:
                ax.plot(xs, yy, "-", lw=0.6, alpha=0.6)
        ax.axhline(0, color="k", lw=0.5)
        ax.set_title(f"{lam:.2f} µm", fontsize=10)
        ax.set_ylabel("ratio − 1 (%)")
    for ax in axes[-1]:
        ax.set_xlabel("days since " + labs[0] if use_t else "epoch")
        if not use_t:
            ax.set_xticks(xs)
            ax.set_xticklabels(labs, rotation=45, fontsize=7)
    axes.ravel()[0].legend(fontsize=8)
    fig.suptitle(f"{title} family {fam}: shape change vs time (thin lines = single SCAs)",
                 fontsize=11)
    fig.savefig(path, dpi=140)
    plt.close(fig)


def plot_focal_plane(fam, F, rows, fits, path, title=""):
    """Per SCA, last epoch: rms of R − 1 over the band, and the fitted Δd."""
    plt = _plt()
    last = F["epochs"][-1]
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.2), constrained_layout=True)
    for ax, what in zip(axes, ("rms", "dd")):
        img = np.full((3, 6), np.nan)
        for det, (i, j) in FP_POS.items():
            if what == "rms":
                v = [r["ratio"] for r in rows if r["family"] == fam and r["epoch"] == last
                     and r["det"] == det]
                v = np.asarray(v, float)
                if np.isfinite(v).sum() >= 5:
                    img[i, j] = 100 * np.sqrt(np.nanmean((v - 1) ** 2))
            else:
                f = fits.get((fam, det))
                if f is not None and np.isfinite(f["dd"][-1]):
                    img[i, j] = f["dd"][-1]
        if what == "rms" or not np.isfinite(img).any():
            im = ax.imshow(img, cmap="viridis")
        else:
            lim = max(float(np.nanmax(np.abs(img))), 1.0)
            im = ax.imshow(img, cmap="RdBu_r", vmin=-lim, vmax=lim)
        for det, (i, j) in FP_POS.items():
            s = "" if not np.isfinite(img[i, j]) else (f"{img[i, j]:.2f}" if what == "rms" else f"{img[i, j]:.0f}")
            ax.text(j, i, f"{det}\n{s}", ha="center", va="center", fontsize=8,
                    color="w" if what == "rms" else "k")
        ax.set_xticks([]); ax.set_yticks([])
        fig.colorbar(im, ax=ax, label="rms(ratio − 1) (%)" if what == "rms" else "Δd (nm)")
        ax.set_title(f"{last} vs {F['ref']}: " + ("rms of shape change" if what == "rms"
                                                  else "fitted ice change Δd"), fontsize=10)
    fig.suptitle(f"{title} family {fam}", fontsize=11)
    fig.savefig(path, dpi=140)
    plt.close(fig)


def plot_stars(fam, F, path, n_show=6, title=""):
    """The brightest matched stars of the SCA with most matches: ratio per epoch."""
    plt = _plt()
    last = F["epochs"][-1]
    s = F["stars"][last]
    if s["R"].shape[0] == 0:
        return
    dets, cnt = np.unique(s["det"], return_counts=True)
    det = int(dets[np.argmax(cnt)])
    sel = np.where(s["det"] == det)[0]
    sel = sel[np.argsort(s["mag"][sel])][:n_show]
    ids = s["obj_id"][sel]
    fig, axes = plt.subplots(2, (n_show + 1) // 2, figsize=(14, 6), sharex=True, sharey=True,
                             constrained_layout=True)
    nb = s["R"].shape[1]
    x = np.linspace(WMIN, WMAX, nb + 1)
    x = 0.5 * (x[1:] + x[:-1]) / 1e4
    cmap = plt.get_cmap("viridis")
    for ax, oid in zip(axes.ravel(), ids):
        for k, lab in enumerate(F["epochs"]):
            st = F["stars"][lab]
            m = np.where((st["obj_id"] == oid) & (st["det"] == det))[0]
            for i in m:
                ax.plot(x, 100 * (st["R"][i] - 1), lw=0.9,
                        color=cmap(k / max(len(F["epochs"]) - 1, 1)), label=lab)
        mg = s["mag"][s["obj_id"] == oid][0]
        ax.set_title(f"Gaia {oid}  mag {mg:.1f}", fontsize=8)
        ax.axhline(0, color="k", lw=0.5)
        ax.set_ylim(-10, 10)
    axes.ravel()[0].legend(fontsize=6)
    for ax in axes[-1]:
        ax.set_xlabel("λ (µm)")
    fig.suptitle(f"{title} family {fam}, SCA {det}: brightest matched stars, ratio to "
                 f"{F['ref']} − 1 (%)", fontsize=11)
    fig.savefig(path, dpi=130)
    plt.close(fig)


# --------------------------------------------------------------------------- #
# driver
# --------------------------------------------------------------------------- #
def compare(files, out_dir, *, times=None, mode="counts", family="pass", ref=None,
            max_shift=20.0, coating=DEFAULT_COATING, d_ref=None, fit_um=(0.8, 1.75),
            title=""):
    out_dir = Path(out_dir)
    caches = load_caches(out_dir, files)
    ep = assign_epochs(caches, times, family)
    edges = caches[0]["edges"]
    lam = 0.5 * (edges[1:] + edges[:-1]) / 1e4
    win = norm_window(edges)
    fmask = (lam >= fit_um[0]) & (lam <= fit_um[1])
    fams = ratios(caches, ep, mode=mode, ref=ref, max_shift=max_shift)
    rows = summarise(fams, edges)
    _write_csv(out_dir / "ssc_ice_ratios.csv", rows)
    # epochs table
    erows = []
    for lab in _order(ep):
        e = ep[lab]
        F = fams[e["family"]]
        s = F["stars"][lab]
        erows.append(dict(epoch=lab, family=e["family"], ref=F["ref"], mjd=e["mjd"],
                          n_files=e["n_files"], n_matched=int(s["R"].shape[0]),
                          n_scas=int(len(set(s["det"].tolist())))))
    _write_csv(out_dir / "ssc_ice_epochs.csv", erows)
    # fits per family x SCA (0 = all)
    fits, frows = {}, []
    for fam, F in fams.items():
        labs = [l for l in F["epochs"] if l != F["ref"]]
        if not labs:
            continue
        for det in sorted({r["det"] for r in rows if r["family"] == fam}):
            curves = []
            for lab in labs:
                rr = [r for r in rows if r["family"] == fam and r["epoch"] == lab and r["det"] == det]
                if rr:
                    curves.append((np.array([r["ratio"] for r in rr], float),
                                   np.array([r["err"] for r in rr], float)))
                else:
                    curves.append((np.full(lam.size, np.nan), np.full(lam.size, np.nan)))
            f = fit_film(lam, curves, win, coating=coating, d_ref=d_ref, fit_mask=fmask)
            fits[(fam, det)] = f
            mj = [ep[l]["mjd"] - ep[F["ref"]]["mjd"] for l in labs]
            rate, rate_e = fit_rate(mj, f["dd"], f["dd_err"])
            for k, lab in enumerate(labs):
                frows.append(dict(family=fam, det=det, epoch=lab, ref=F["ref"],
                                  dt_days=mj[k], d_ref_nm=f["d_ref"], dd_nm=f["dd"][k],
                                  dd_err_nm=f["dd_err"][k], chi2_film_epoch=f["chi2_epoch"][k],
                                  chi2_film=f["chi2_film"], chi2_flat=f["chi2_flat"],
                                  dof=f["dof"], rate_nm_day=rate, rate_err=rate_e))
    _write_csv(out_dir / "ssc_ice_fit.csv", frows)
    summary = dict(mode=mode, family=family, coating=list(coating), d_ref=d_ref,
                   n_files=len(files), epochs=erows,
                   fits={f"{fam}:{det}": dict(d_ref=v["d_ref"], dd=v["dd"], dd_err=v["dd_err"],
                                              chi2_film=v["chi2_film"], chi2_flat=v["chi2_flat"],
                                              dof=v["dof"])
                         for (fam, det), v in fits.items()})
    (out_dir / "ssc_ice_summary.json").write_text(json.dumps(summary, indent=1, default=float))
    pd = out_dir / "plots"
    pd.mkdir(parents=True, exist_ok=True)
    for fam, F in fams.items():
        if len(F["epochs"]) < 2:
            continue
        tag = fam.replace(":", "_").replace("/", "_")
        plot_money(fam, F, rows, fits, ep, pd / f"ssc_ice_money_{tag}.png", title=title)
        plot_heatmap(fam, F, rows, pd / f"ssc_ice_heatmap_{tag}.png", title=title)
        plot_vs_time(fam, F, rows, ep, pd / f"ssc_ice_vs_time_{tag}.png", title=title)
        plot_focal_plane(fam, F, rows, fits, pd / f"ssc_ice_focal_plane_{tag}.png", title=title)
        plot_stars(fam, F, pd / f"ssc_ice_stars_{tag}.png", title=title)
    _log(f"wrote {out_dir}/ssc_ice_{{ratios,epochs,fit}}.csv, ssc_ice_summary.json, plots/")
    return fams, rows, fits, ep


def _write_csv(path, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("")
        return
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def build_parser():
    p = argparse.ArgumentParser(
        prog="roman-ssc-ice",
        description="Compare SSC prism spectra (*_spec.asdf) between epochs: per-star "
                    "ratios to a reference epoch, per SCA, with a thin-film ice fit.")
    p.add_argument("paths", nargs="+", help="spec.asdf files or folders (searched recursively)")
    p.add_argument("--out-dir", required=True, help="output folder (cache/, CSVs, plots/)")
    p.add_argument("--times", metavar="CSV",
                   help="roman-mast --csv of the program (visit_id, exposure, "
                        "exposure_start_time): epoch times and a growth rate")
    p.add_argument("--flux", choices=FLUX_MODES, default="counts",
                   help="which spectrum to ratio: counts = mask-aware re-extraction "
                        "from spec2d (default; no SSC calibration in it), cal = the same "
                        "with the SSC response borrowed, ssc = SSC 1-D flux, despiked")
    p.add_argument("--family", choices=("pass", "none"), default="pass",
                   help="epochs that share a pointing pattern: pass (default) or one family")
    p.add_argument("--ref", help="reference epoch label (e.g. 'EP1 P2'); default: "
                                 "each family's earliest")
    p.add_argument("--max-shift", type=float, default=20.0,
                   help="largest cutout-corner shift (px) for a star to match its reference")
    p.add_argument("--coating", default=",".join(str(v) for v in DEFAULT_COATING),
                   help="coating layers n1,t1[,n2,t2] (nm, top first) for the film fit "
                        "(default: the 1043 EP3 one-layer fit 1.87,154)")
    p.add_argument("--d-ref", type=float,
                   help="ice thickness (nm) at the reference epoch; default: fitted per SCA")
    p.add_argument("--fit-um", default="0.8,1.75",
                   help="wavelength range (um) the film fit uses (default 0.8,1.75)")
    p.add_argument("--title", default="", help="plot title prefix")
    p.add_argument("--workers", type=int, default=1, help="stage 1 processes (one file each)")
    p.add_argument("--overwrite", action="store_true", help="redo existing caches")
    g = p.add_mutually_exclusive_group()
    g.add_argument("--count", action="store_true",
                   help="print the number of files (array size) and exit")
    g.add_argument("--slurm-array", action="store_true",
                   help="stage 1 for file number $SLURM_ARRAY_TASK_ID only")
    g.add_argument("--merge", action="store_true",
                   help="stage 2 only (every cache must exist)")
    return p


def main(argv=None):
    a = build_parser().parse_args(argv)
    files = find_files(a.paths)
    if not files:
        raise SystemExit(f"[roman_ssc_ice] no *_spec.asdf under {a.paths}")
    if a.count:
        print(len(files))
        return 0
    if a.slurm_array:
        i = int(os.environ["SLURM_ARRAY_TASK_ID"])
        extract_file(files[i], a.out_dir, overwrite=a.overwrite)
        return 0
    if not a.merge:
        jobs = [(str(f), a.out_dir, a.overwrite) for f in files]
        if a.workers > 1:
            from multiprocessing import Pool
            with Pool(a.workers) as pool:
                for _ in pool.imap_unordered(_extract_one, jobs):
                    pass
        else:
            for j in jobs:
                _extract_one(j)
    coating = tuple(float(v) for v in a.coating.split(","))
    fit_um = tuple(float(v) for v in a.fit_um.split(","))
    compare(files, a.out_dir, times=read_times(a.times) if a.times else None,
            mode=a.flux, family=a.family, ref=a.ref, max_shift=a.max_shift,
            coating=coating, d_ref=a.d_ref, fit_um=fit_um, title=a.title)
    return 0


if roman_cmdlog is not None:
    main = roman_cmdlog.logged("roman-ssc-ice")(main)


if __name__ == "__main__":
    raise SystemExit(main())
