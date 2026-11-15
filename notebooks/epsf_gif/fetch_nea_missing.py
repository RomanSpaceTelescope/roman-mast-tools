"""NEA (guiding noise-equivalent angle) for every program-1006 F106 exposure that has no local
nea.csv. Exposure times come from one MAST query for the program (roman_nea.query_mast_times), the
telemetry from the EDB (roman_nea.exposure_nea). Output: one {label}_nea.csv per exposure in --out
(same columns as roman-nea). No roman-phot folder is needed for these exposures.

Usage (on SLURM, see slurm/nea_f106_missing.sbatch):
    python notebooks/epsf_gif/fetch_nea_missing.py --program 1006 --filter f106 \
        --local s3-nexus/01006/exposures --out notes/nea_1006
"""
import argparse
import glob
import os
import sys

sys.path.insert(0, os.getcwd())
import roman_nea as rn  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--program", default="1006")
    ap.add_argument("--filter", default="", help="filter name, or '' for every filter")
    ap.add_argument("--local", default="s3-nexus/01006/exposures")
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--visit", default="",
                    help="visit-id prefix to keep, '' for all visits")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    times = rn.query_mast_times([args.program], workers=args.workers)
    suffix = "_" + args.filter if args.filter else ""
    mast = {k: v for k, v in times.items() if k.endswith(suffix) and k.startswith(args.visit)}
    print(f"MAST: {len(mast)} exposures for program {args.program} "
          f"({args.filter.upper() or 'all filters'}, visit prefix '{args.visit}')", flush=True)

    # already have NEA: local roman-phot folders, or CSVs fetched in an earlier run
    have = {os.path.basename(p).split("_nea.csv")[0]
            for p in glob.glob(f"{args.local}/*/*_nea.csv")}
    have |= {os.path.basename(p).split("_nea.csv")[0] for p in glob.glob(f"{args.out}/*_nea.csv")}
    todo = sorted(k for k in mast if k not in have)
    # a failed fetch leaves no file, so it is retried by the next run
    print(f"NEA already present: {len(have & set(mast))}; to compute: {len(todo)}", flush=True)

    ok = []
    for label in todo:
        t = mast[label]
        stats, samples = rn.exposure_nea(t["start"], t["end"], quiet=False)
        if stats is None or stats["nea_n_samples"] < 2:
            print(f"{label}: no NEA", flush=True)
            continue
        rn.write_samples_csv(rn.sample_arrays(samples, t["start"]),
                             os.path.join(args.out, f"{label}_nea.csv"))
        ok.append(label)
        print(f"{label}: wrote {len(samples)} samples", flush=True)
    print(f"done: {len(ok)} of {len(todo)} missing exposures have NEA", flush=True)


if __name__ == "__main__":
    main()
