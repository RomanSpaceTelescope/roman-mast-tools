"""One CSV row per program exposure with its NEA (guiding noise-equivalent angle) statistics.
Covers every filter and visit of the program. Local roman-phot NEA files plus the fetched ones
(notes/nea_1006); the filter and visit come from the MAST manifest.

Usage (repo root):
    python -I notebooks/epsf_gif/export_csv.py --out notes/nea_p1006_all.csv
Empty cells = no NEA for that exposure.
"""
import argparse
import csv
import glob
import os

import numpy as np


def exp_id(p):
    return os.path.basename(p).split("_")[0]


def load_manifest(path):
    """{exposure_id: row} from the MAST manifest (exposure, filter, exposure_start, exposure_end)."""
    if not os.path.exists(path):
        return {}
    with open(path, newline="") as fh:
        return {r["exposure"].split("_")[0]: r for r in csv.DictReader(fh)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--program", default="01006")
    ap.add_argument("--local", default="s3-nexus/01006/exposures")
    ap.add_argument("--extra", default="notes/nea_1006")
    ap.add_argument("--manifest", default="notes/nea_1006/manifest_mast.csv")
    args = ap.parse_args()
    man = load_manifest(args.manifest)

    nea_src = {}
    for p in glob.glob(f"{args.local}/*/*_nea.csv"):
        nea_src[exp_id(p)] = (p, "local")
    for p in glob.glob(f"{args.extra}/*_nea.csv"):
        nea_src.setdefault(exp_id(p), (p, "fetched"))

    rows = {}
    for k in set(nea_src) | set(man):
        m = man.get(k, {})
        r = dict(exposure=k, program=args.program,
                 visit=k[:16] if len(k) >= 16 else "",
                 filter=m.get("filter", ""), exposure_start=m.get("exposure_start", ""),
                 has_nea=k in nea_src, nea_source=nea_src[k][1] if k in nea_src else "")
        if k in nea_src:
            e = np.genfromtxt(nea_src[k][0], delimiter=",", names=True, dtype=None, encoding="utf-8")
            eps = e["epsilon_mas"].astype(float)
            dlt = e["delta_mas"].astype(float)
            r.update(nea_std_eps_mas=np.nanstd(eps), nea_std_del_mas=np.nanstd(dlt),
                     nea_mean_eps_mas=np.nanmean(eps), nea_mean_del_mas=np.nanmean(dlt),
                     nea_n_samples=int(np.isfinite(eps).sum()))
        rows[k] = r

    cols = ["exposure", "program", "visit", "filter", "exposure_start", "has_nea", "nea_source",
            "nea_std_eps_mas", "nea_std_del_mas", "nea_mean_eps_mas", "nea_mean_del_mas", "nea_n_samples"]
    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for k in sorted(rows):
            r = rows[k]
            w.writerow({c: ("" if r.get(c) is None else
                            (f"{r[c]:.6g}" if isinstance(r.get(c), float) else r.get(c, "")))
                        for c in cols})
    print(f"wrote {args.out}: {len(rows)} rows, {sum(r['has_nea'] for r in rows.values())} with NEA")


if __name__ == "__main__":
    main()
