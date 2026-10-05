import argparse
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import roman_cmdlog

WAVELENGTH_ORDER = ["f062", "f087", "f106", "f129", "f146", "f158", "f184", "f213"]

# Non-numeric / provenance columns that should not be coerced to float.
NON_NUMERIC = {"filter", "program", "obs_prefix", "epsf_reason",
               "exposure_id", "observation_id", "exposure_dir", "summary_file"}


# --------------------------------------------------------------------------- #
# Helpers
# --------------------------------------------------------------------------- #
def has(df: pd.DataFrame, *cols) -> bool:
    """True only if ALL requested columns exist AND have at least one finite value."""
    for c in cols:
        if c not in df.columns:
            return False
        if not pd.to_numeric(df[c], errors="coerce").notna().any():
            return False
    return True


def col(df: pd.DataFrame, name, default=np.nan):
    """Return a numeric Series for `name`, or a NaN series if missing."""
    if name in df.columns:
        return pd.to_numeric(df[name], errors="coerce")
    return pd.Series([default] * len(df), index=df.index)


def infer_program(csv_path: Path):
    m = re.search(r"(?<!\d)(\d{5})(?!\d)", str(csv_path))
    return m.group(1) if m else None


def build_title(program=None, obs_prefix=None):
    base = "roman-phot per-filter summary (ordered by wavelength)"
    tags = []
    if program:
        tags.append(f"Program {program}")
    if obs_prefix:
        tags.append(f"Obs prefix {obs_prefix}")
    return f"{base}\n{'  |  '.join(tags)}" if tags else base


def _xticks(ax, x, labels):
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=45)
    ax.grid(True, axis="y", alpha=0.3)


def _merge_legends(ax_left, ax_right):
    h1, l1 = ax_left.get_legend_handles_labels()
    h2, l2 = ax_right.get_legend_handles_labels()
    if h1 or h2:
        ax_left.legend(h1 + h2, l1 + l2, fontsize=8, loc="best")


def _no_data(ax, title):
    ax.text(0.5, 0.5, "no data", ha="center", va="center",
            transform=ax.transAxes, fontsize=12, color="gray")
    ax.set_title(title)
    ax.set_xticks([])
    ax.set_yticks([])


# --------------------------------------------------------------------------- #
# Load
# --------------------------------------------------------------------------- #
def load_and_order(csv_path: Path) -> pd.DataFrame:
    df = pd.read_csv(csv_path)
    if "filter" not in df.columns:
        raise SystemExit("CSV has no 'filter' column; cannot plot per-filter summary.")

    order = [f for f in WAVELENGTH_ORDER if f in set(df["filter"].astype(str))]
    # Include any unexpected filters at the end so nothing is silently dropped.
    extras = [f for f in df["filter"].astype(str).unique() if f not in order]
    order = order + extras
    df["filter"] = pd.Categorical(df["filter"].astype(str),
                                  categories=order, ordered=True)
    df = df.sort_values("filter").reset_index(drop=True)

    for c in df.columns:
        if c not in NON_NUMERIC:
            df[c] = pd.to_numeric(df[c], errors="coerce")
    return df


# --------------------------------------------------------------------------- #
# Plot
# --------------------------------------------------------------------------- #
def plot_dashboard(df, out_path, program=None, obs_prefix=None):
    filters = df["filter"].astype(str).tolist()
    x = np.arange(len(filters))

    fig, axes = plt.subplots(3, 3, figsize=(20, 15))
    fig.suptitle(build_title(program, obs_prefix), fontsize=16, fontweight="bold")

    # (1) PSF size metrics --------------------------------------------------
    ax = axes[0, 0]
    plotted = False
    if has(df, "fwhm_psf"):
        ax.plot(x, col(df, "fwhm_psf"), "o-", label="fwhm_psf"); plotted = True
    if has(df, "epsf_fwhm"):
        ax.plot(x, col(df, "epsf_fwhm"), "s-", label="epsf_fwhm"); plotted = True
    if has(df, "epsf_ee50") or has(df, "epsf_ee80"):
        ax2 = ax.twinx()
        if has(df, "epsf_ee50"):
            ax2.plot(x, col(df, "epsf_ee50"), "^--", color="tab:green", label="epsf_ee50")
        if has(df, "epsf_ee80"):
            ax2.plot(x, col(df, "epsf_ee80"), "v--", color="tab:red", label="epsf_ee80")
        ax2.set_ylabel("EE radius (pix)")
        _merge_legends(ax, ax2)
    if plotted:
        ax.set_ylabel("FWHM (pix)"); ax.set_title("1) PSF size vs. filter"); _xticks(ax, x, filters)
        if not (has(df, "epsf_ee50") or has(df, "epsf_ee80")):
            ax.legend(fontsize=8)
    else:
        _no_data(ax, "1) PSF size vs. filter")

    # (2) Source counts (stacked) ------------------------------------------
    ax = axes[0, 1]
    if has(df, "n_point") or has(df, "n_extended") or has(df, "n_artifact"):
        np_ = col(df, "n_point", 0).fillna(0)
        ne_ = col(df, "n_extended", 0).fillna(0)
        na_ = col(df, "n_artifact", 0).fillna(0)
        ax.bar(x, np_, label="point")
        ax.bar(x, ne_, bottom=np_, label="extended")
        ax.bar(x, na_, bottom=np_ + ne_, label="artifact")
        ax.set_ylabel("count"); ax.set_title("2) Source counts by filter")
        _xticks(ax, x, filters); ax.legend()
    else:
        _no_data(ax, "2) Source counts by filter")

    # (3) Source-type fractions --------------------------------------------
    ax = axes[0, 2]
    if has(df, "n_point") or has(df, "n_extended") or has(df, "n_artifact"):
        np_ = col(df, "n_point", 0).fillna(0)
        ne_ = col(df, "n_extended", 0).fillna(0)
        na_ = col(df, "n_artifact", 0).fillna(0)
        tot = (np_ + ne_ + na_).replace(0, np.nan)
        fp, fe, fa = np_ / tot, ne_ / tot, na_ / tot
        ax.bar(x, fp, label="point")
        ax.bar(x, fe, bottom=fp, label="extended")
        ax.bar(x, fa, bottom=fp + fe, label="artifact")
        ax.set_ylim(0, 1); ax.set_ylabel("fraction")
        ax.set_title("3) Source-type fractions"); _xticks(ax, x, filters); ax.legend()
    else:
        _no_data(ax, "3) Source-type fractions")

    # (4) Measured vs predicted sky (MJy/sr) ------------------------------
    # bkg_fit_mjysr (measured sky, roman-phot bkg fit), zodi_mjysr (zodipy
    # zodi) and rbt_mjysr (STScI Roman Background Tool: zodi + galactic light
    # + thermal) live on the same scale, so we can plot them side by side per
    # filter. Falls back to the old bkg_fit_median / bkg_level view if the
    # prediction columns are absent.
    ax = axes[1, 0]
    if has(df, "bkg_fit_mjysr") or has(df, "zodi_mjysr") or has(df, "rbt_mjysr"):
        bars = [(c, lab, color) for c, lab, color in (
            ("bkg_fit_mjysr", "measured (MJy/sr)", "tab:blue"),
            ("zodi_mjysr", "zodipy zodi (MJy/sr)", "tab:green"),
            ("rbt_mjysr", "rbt total sky (MJy/sr)", "tab:orange")) if has(df, c)]
        w = 0.8 / len(bars)
        for i, (c, lab, color) in enumerate(bars):
            ax.bar(x + (i - (len(bars) - 1) / 2) * w, col(df, c), width=w,
                   label=lab, color=color)
        ax.set_ylabel("MJy/sr")
        if has(df, "bkg_over_zodi") or has(df, "bkg_over_rbt"):
            axr = ax.twinx()
            if has(df, "bkg_over_zodi"):
                axr.plot(x, col(df, "bkg_over_zodi"), "k^--", label="measured / zodipy")
            if has(df, "bkg_over_rbt"):
                axr.plot(x, col(df, "bkg_over_rbt"), "s:", color="tab:red",
                         label="measured / rbt")
            axr.axhline(1.0, color="gray", lw=0.5, ls=":")
            axr.set_ylabel("measured / predicted")
            _merge_legends(ax, axr)
        else:
            ax.legend(fontsize=8)
        ax.set_title("4) Measured vs predicted sky (zodipy, rbt)")
        _xticks(ax, x, filters)
    elif has(df, "bkg_fit_median") or has(df, "bkg_level") or has(df, "bkg_rms"):
        if has(df, "bkg_fit_median"):
            ax.bar(x - 0.2, col(df, "bkg_fit_median"), width=0.4,
                   label="bkg_fit_median (DN/s)", color="tab:blue")
        if has(df, "bkg_level"):
            ax.bar(x + 0.2, col(df, "bkg_level"), width=0.4,
                   label="bkg_level (MJy/sr)", color="tab:orange")
        ax.set_ylabel("background level")
        if has(df, "bkg_rms"):
            axr = ax.twinx()
            axr.plot(x, col(df, "bkg_rms"), "k^--", label="bkg_rms")
            axr.set_ylabel("bkg_rms")
            _merge_legends(ax, axr)
        else:
            ax.legend(fontsize=8)
        ax.set_title("4) Background level & RMS")
        _xticks(ax, x, filters)
    else:
        _no_data(ax, "4) Background level & RMS")

    # (5) Zeropoint ---------------------------------------------------------
    ax = axes[1, 1]
    if has(df, "zp_ab"):
        z = col(df, "zp_ab")
        bars = ax.bar(x, z, color="tab:purple")
        lo, hi = np.nanmin(z), np.nanmax(z)
        ax.set_ylim(lo - 0.3, hi + 0.3)
        ax.set_ylabel("zp_ab (AB mag)"); ax.set_title("5) AB zeropoint by filter")
        _xticks(ax, x, filters)
        for b, v in zip(bars, z):
            if np.isfinite(v):
                ax.text(b.get_x() + b.get_width()/2, v, f"{v:.2f}",
                        ha="center", va="bottom", fontsize=8)
    else:
        _no_data(ax, "5) AB zeropoint by filter")

    # (6) SNR range ---------------------------------------------------------
    ax = axes[1, 2]
    if has(df, "snr_min") or has(df, "snr_median") or has(df, "snr_max"):
        lo_s, md_s, hi_s = col(df, "snr_min"), col(df, "snr_median"), col(df, "snr_max")
        for i in range(len(x)):
            lo, md, hi = lo_s.iloc[i], md_s.iloc[i], hi_s.iloc[i]
            if np.isfinite(lo) and np.isfinite(hi):
                ax.plot([i, i], [lo, hi], "-", color="gray", zorder=1)
            if np.isfinite(lo):
                ax.plot(i, lo, "v", color="tab:blue", zorder=2)
            if np.isfinite(hi):
                ax.plot(i, hi, "^", color="tab:red", zorder=2)
            if np.isfinite(md):
                ax.plot(i, md, "o", color="black", zorder=3)
        # Use log scale only if all plotted values are positive.
        allvals = pd.concat([lo_s, md_s, hi_s]).dropna()
        if len(allvals) and (allvals > 0).all():
            ax.set_yscale("log")
            ax.set_ylabel("SNR (log)")
        else:
            ax.set_ylabel("SNR")
        ax.set_title("6) SNR range (▼min ●median ▲max)")
        _xticks(ax, x, filters)
    else:
        _no_data(ax, "6) SNR range")

    # (7) PSF ellipticity ---------------------------------------------------
    ax = axes[2, 0]
    if has(df, "epsf_ellip"):
        ax.bar(x, col(df, "epsf_ellip"), color="tab:cyan")
        ax.set_ylabel("epsf_ellip")
        ax.set_title("7) PSF ellipticity by filter")
        _xticks(ax, x, filters)
    else:
        _no_data(ax, "7) PSF ellipticity by filter")

    # (8) PSF / calibration star availability -------------------------------
    ax = axes[2, 1]
    if has(df, "n_psf_stars") or has(df, "epsf_n_stars") or has(df, "n_locus_stars"):
        w = 0.27
        offset = 0
        n_series = sum(has(df, c) for c in
                       ["n_psf_stars", "epsf_n_stars", "n_locus_stars"])
        # Center the grouped bars.
        start = -(n_series - 1) / 2.0
        idx = 0
        for name, label in [("n_psf_stars", "n_psf_stars"),
                            ("epsf_n_stars", "epsf_n_stars"),
                            ("n_locus_stars", "n_locus_stars")]:
            if has(df, name):
                ax.bar(x + (start + idx) * w, col(df, name), width=w, label=label)
                idx += 1
        ax.set_ylabel("count")
        ax.set_title("8) PSF / calibration star availability")
        _xticks(ax, x, filters)
        ax.legend(fontsize=8)
    else:
        _no_data(ax, "8) PSF / calibration star availability")

    # (9) Sources per SCA (normalized) -------------------------------------
    ax = axes[2, 2]
    if has(df, "n_sources") and has(df, "n_sca"):
        nsca = col(df, "n_sca")
        per_sca = col(df, "n_sources") / nsca.replace(0, np.nan)
        ax.bar(x, per_sca, color="tab:olive")
        ax.set_ylabel("n_sources / SCA")
        ax.set_title("9) Sources per SCA (normalized)")
        _xticks(ax, x, filters)
        for xi, v, ns in zip(x, per_sca, nsca):
            if np.isfinite(v) and np.isfinite(ns):
                ax.text(xi, v, f"nSCA={int(ns)}", ha="center", va="bottom",
                        fontsize=7)
    elif has(df, "n_sources"):
        # Fall back to raw source counts if n_sca isn't available.
        ax.bar(x, col(df, "n_sources"), color="tab:olive")
        ax.set_ylabel("n_sources (total)")
        ax.set_title("9) Total sources by filter (n_sca missing)")
        _xticks(ax, x, filters)
    else:
        _no_data(ax, "9) Sources per SCA")

    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
    print(f"Wrote dashboard -> {out_path}")


# --------------------------------------------------------------------------- #
# Main
# --------------------------------------------------------------------------- #
@roman_cmdlog.logged('plot_filter_summary.py')
def main():
    ap = argparse.ArgumentParser(description="Plot per-filter roman-phot summary.")
    ap.add_argument("csv", type=Path, help="Per-filter summary CSV.")
    ap.add_argument("-o", "--output", type=Path, default=None,
                    help="Output image path (default: <csv stem>_dashboard.png).")
    ap.add_argument("--program", type=str, default=None,
                    help="Program number for the title (e.g. 01043). "
                         "If omitted, inferred from the CSV path if possible.")
    ap.add_argument("--obs-prefix", type=str, default=None,
                    help="Observation prefix for the title (e.g. 0104303). Optional.")
    args = ap.parse_args()

    if not args.csv.exists():
        raise SystemExit(f"CSV not found: {args.csv}")

    df = load_and_order(args.csv)

    # Prefer values embedded in the CSV, then CLI, then inference.
    program = args.program
    obs_prefix = args.obs_prefix
    if "program" in df.columns and df["program"].astype(str).str.len().gt(0).any():
        program = program or str(df["program"].iloc[0])
    if "obs_prefix" in df.columns and df["obs_prefix"].astype(str).str.len().gt(0).any():
        obs_prefix = obs_prefix or str(df["obs_prefix"].iloc[0])
    program = program or infer_program(args.csv)

    out = args.output or args.csv.with_name(args.csv.stem + "_dashboard.png")
    plot_dashboard(df, out, program=program, obs_prefix=(obs_prefix or None))


if __name__ == "__main__":
    main()