#!/usr/bin/env python3
"""
Aggregate roman-phot *_summary.csv files, optionally restricted to an
execution plan identified by the observation-ID prefix.

Filename format:
    <observation_id>_<counter>_<filter>_summary.csv
e.g. 0104303001001007001_0002_f087_summary.csv

Execution plan 3 = observation IDs beginning with "0104303".

Usage:
    # only execution plan 3
    python aggregate_summaries.py /path/to/01043/exposures --obs-prefix 0104303 --rollups

    # all exposures (default)
    python aggregate_summaries.py /path/to/01043/exposures --rollups
"""

import argparse
import re
import sys
from pathlib import Path

import pandas as pd

import roman_cmdlog

EXP_RE = re.compile(
    r"^(?P<exposure>(?P<obs>\d+)_(?P<counter>\d+)_(?P<filter>f\d+))_summary\.csv$"
)

SUM_COLS = ["n_sources", "n_point", "n_extended", "n_artifact",
            "n_bright_stars", "n_psf_stars", "n_locus_stars", "epsf_n_stars"]
MEAN_COLS = ["bkg_level", "bkg_rms", "bkg_fit_median", "bkg_fit_mean",
             "snr_median", "zp_ab", "fwhm_psf", "locus_conc",
             "epsf_fwhm", "epsf_ee50", "epsf_ee80", "epsf_ellip",
             # Zodi columns (added by roman_phot.predict_zodi_maps):
             # per-SCA predicted + measured sky in MJy/sr and their ratio.
             "zodi_mjysr", "bkg_fit_mjysr", "bkg_over_zodi",
             # STScI Roman Background Tool (roman_phot.predict_rbt_maps):
             # total predicted sky and its parts, and measured / total.
             "rbt_mjysr", "rbt_zodi_mjysr", "rbt_ism_mjysr", "rbt_thermal_mjysr",
             "bkg_over_rbt",
             # Moran's I sky (roman_phot._moransi_background) and its ratios.
             "bkg_moransi_mjysr", "bkg_moransi_rms_mjysr", "moransi_source_frac",
             "bkg_moransi_over_fit", "bkg_moransi_over_zodi", "bkg_moransi_over_rbt",
             # Exposure-level (same for every SCA in the exposure; mean is fine).
             "pitch_deg", "roll_deg", "ra_deg", "dec_deg",
             "ecl_lon_deg", "ecl_lat_deg", "gal_l_deg", "gal_b_deg",
             "zodi_exp_mjysr", "bkg_over_zodi_exp", "zodi_extrap_frac",
             "rbt_exp_mjysr", "bkg_over_rbt_exp",
             "bkg_moransi_exp_mjysr", "bkg_moransi_over_zodi_exp", "bkg_moransi_over_rbt_exp"]
MIN_COLS = ["snr_min"]
MAX_COLS = ["snr_max"]

# Canonical name -> list of accepted raw column names (first match wins).
COLUMN_ALIASES = {
    "bkg_level": ["bkg_level", "bkg_level_mjysr"],
    # add more here if the schema drifts again, e.g.:
    # "snr_median": ["snr_median", "snr_med"],
}


def normalize_columns(df: pd.DataFrame) -> pd.DataFrame:
    """Rename known aliases to their canonical names (in place-ish)."""
    rename_map = {}
    for canonical, aliases in COLUMN_ALIASES.items():
        if canonical in df.columns:
            continue  # already canonical
        for alias in aliases:
            if alias in df.columns:
                rename_map[alias] = canonical
                break
    if rename_map:
        df = df.rename(columns=rename_map)
    return df


def find_summary_files(root: Path, obs_prefix: str | None):
    """Yield *_summary.csv files, optionally filtered by observation-ID prefix."""
    for f in sorted(root.rglob("*_summary.csv")):
        m = EXP_RE.match(f.name)
        if obs_prefix is None:
            yield f
        elif m and m.group("obs").startswith(obs_prefix):
            yield f


def parse_metadata(csv_path: Path) -> dict:
    name = csv_path.name
    meta = {"summary_file": str(csv_path), "exposure_dir": csv_path.parent.name}
    m = EXP_RE.match(name)
    if m:
        meta.update({
            "exposure_id": m.group("exposure"),
            "observation_id": m.group("obs"),
            "counter": m.group("counter"),
            "filter": m.group("filter"),
        })
    else:
        meta["exposure_id"] = name.replace("_summary.csv", "")
    return meta


def load_all(root: Path, obs_prefix: str | None) -> pd.DataFrame:
    frames = []
    files = list(find_summary_files(root, obs_prefix))
    if not files:
        scope = f"obs prefix '{obs_prefix}'" if obs_prefix else "any observation"
        print(f"No *_summary.csv files found under {root} for {scope}",
              file=sys.stderr)
        return pd.DataFrame()

    print(f"Found {len(files)} summary file(s)"
          + (f" for observation prefix '{obs_prefix}'." if obs_prefix else "."))
    for f in files:
        try:
            df = pd.read_csv(f, skipinitialspace=True)
        except Exception as e:  # noqa: BLE001
            print(f"  ! Skipping {f}: {e}", file=sys.stderr)
            continue
        df = normalize_columns(df)          # <-- add this line
        for k, v in parse_metadata(f).items():
            df[k] = v
        # Merge in exposure-level metadata (pitch/roll, ecl/gal, zodi, rbt) if
        # roman-phot wrote one alongside the summary.
        meta_path = f.with_name(f.name.replace("_summary.csv", "_metadata.csv"))
        if meta_path.exists():
            try:
                meta_df = pd.read_csv(meta_path, skipinitialspace=True)
            except Exception as e:  # noqa: BLE001
                print(f"  ! Could not read {meta_path}: {e}", file=sys.stderr)
            else:
                if len(meta_df):
                    for col_name, val in meta_df.iloc[0].items():
                        # Don't clobber per-SCA columns of the same name.
                        if col_name not in df.columns:
                            df[col_name] = val
        frames.append(df)
    if not frames:
        return pd.DataFrame()

    combined = pd.concat(frames, ignore_index=True, sort=False)
    id_cols = [c for c in ["exposure_id", "observation_id", "counter",
                           "filter", "sca", "detector", "exposure_dir",
                           "summary_file"] if c in combined.columns]
    other = [c for c in combined.columns if c not in id_cols]
    return combined[id_cols + other]


def _agg_spec(df: pd.DataFrame) -> dict:
    spec = {}
    for c in SUM_COLS:
        if c in df.columns:
            spec[c] = "sum"
    for c in MEAN_COLS:
        if c in df.columns:
            spec[c] = "mean"
    for c in MIN_COLS:
        if c in df.columns:
            spec[c] = "min"
    for c in MAX_COLS:
        if c in df.columns:
            spec[c] = "max"
    return spec


def rollup(df, by):
    spec = _agg_spec(df)
    if not spec:
        return pd.DataFrame()
    work = df.copy()
    for c in spec:
        work[c] = pd.to_numeric(work[c], errors="coerce")
    grouped = work.groupby(by, dropna=False).agg(spec)
    grouped["n_sca"] = work.groupby(by, dropna=False).size()
    for c in spec:                          # transparency: valid-value counts
        grouped[f"{c}_n_valid"] = work.groupby(by, dropna=False)[c].count().values
    out = grouped.reset_index()
    # Warn if any aggregated column is entirely empty across all groups.
    for c in spec:
        if out[c].notna().sum() == 0:
            print(f"  ! WARNING: '{c}' is empty in all groups "
                  f"(missing/renamed column in raw files?)")
    return out

@roman_cmdlog.logged('aggregate_summaries.py')
def main():
    ap = argparse.ArgumentParser(description="Aggregate roman-phot *_summary.csv files.")
    ap.add_argument("root", type=Path,
                    help="Root directory to search (e.g. .../01043/exposures)")
    ap.add_argument("-o", "--output", type=Path,
                    default=Path("aggregated_summary.csv"),
                    help="Output CSV for the full per-SCA table.")
    ap.add_argument("--obs-prefix", type=str, default=None,
                    help="Only include exposures whose observation ID starts "
                         "with this prefix (e.g. 0104303 for execution plan 3).")
    ap.add_argument("--rollups", action="store_true",
                    help="Also write per-exposure and per-filter roll-up CSVs.")
    args = ap.parse_args()

    if not args.root.exists():
        sys.exit(f"Root path does not exist: {args.root}")

    combined = load_all(args.root, args.obs_prefix)
    if combined.empty:
        sys.exit("Nothing aggregated; no output written.")

    combined.to_csv(args.output, index=False)
    print(f"Wrote {len(combined)} row(s) x {combined.shape[1]} col(s) -> {args.output}")

    if args.rollups:
        stem = args.output.with_suffix("")
        per_exp = rollup(combined, ["exposure_id", "filter"])
        exp_path = Path(f"{stem}_by_exposure.csv")
        per_exp.to_csv(exp_path, index=False)
        print(f"Wrote per-exposure roll-up ({len(per_exp)} rows) -> {exp_path}")

        per_filt = rollup(combined, ["filter"])
        filt_path = Path(f"{stem}_by_filter.csv")
        per_filt.to_csv(filt_path, index=False)
        print(f"Wrote per-filter roll-up ({len(per_filt)} rows) -> {filt_path}")


if __name__ == "__main__":
    main()