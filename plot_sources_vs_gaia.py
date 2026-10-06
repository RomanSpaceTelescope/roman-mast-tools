"""
Sky plot: roman_phot detected sources vs Gaia DR3 + L4 parquet catalog.

Usage:
    python plot_sources_vs_gaia.py \
        01043/0104302002001001001_0001_f062/0104302002001001001_0001_f062_point_sources.csv

The script auto-discovers L4 parquet catalogs by searching for
  v<obs_id>_exp*/catalog/*.parquet
relative to the working directory, where <obs_id> is extracted from the CSV filename.
Pass --parquet <path> to specify one explicitly, or --no-parquet to skip.
"""

import os
import glob
import argparse
import re

import numpy as np
import matplotlib.pyplot as plt
from astropy.table import Table, vstack
from astropy.coordinates import SkyCoord
import astropy.units as u
from astroquery.mast import Catalogs

import roman_cmdlog

_GAIA_COLS = [
    "source_id", "ra", "dec",
    "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag",
    "classprob_dsc_combmod_star",
]
_PAGE_SIZE = 5000


def load_gaia(ra_c, dec_c, radius_deg, cache_path):
    if os.path.exists(cache_path):
        print(f"Loading cached Gaia catalog: {cache_path}")
        return Table.read(cache_path, format="ascii.ecsv")

    print(f"Querying Gaia DR3 via MAST (r = {radius_deg} deg around {ra_c:.4f}, {dec_c:.4f})...")
    coords = SkyCoord(ra=ra_c, dec=dec_c, unit="deg")
    radius = radius_deg * u.deg

    pages = []
    offset = 0
    while True:
        page = Catalogs.query_region(
            coords, radius=radius, collection="gaiadr3",
            select_cols=_GAIA_COLS, limit=_PAGE_SIZE, offset=offset,
        )
        if len(page) == 0:
            break
        pages.append(page)
        if len(page) < _PAGE_SIZE:
            break
        offset += _PAGE_SIZE

    gaia = vstack(pages) if pages else Table(names=_GAIA_COLS)
    gaia.write(cache_path, format="ascii.ecsv", overwrite=True)
    print(f"  {len(gaia)} sources saved to {cache_path}")
    return gaia


def filter_gaia_stars(gaia, bright_limit=14.0):
    mask = np.ones(len(gaia), dtype=bool)
    if "classprob_dsc_combmod_star" in gaia.colnames:
        prob = np.nan_to_num(np.array(gaia["classprob_dsc_combmod_star"]))
        mask &= prob >= 0.5
    mag = np.array(gaia["phot_g_mean_mag"])
    mask &= np.isfinite(mag) & (mag > bright_limit)
    return gaia[mask]


def find_parquets(catalog_path):
    """Auto-discover L4 parquet catalogs for the same obs_id as the CSV."""
    basename = os.path.basename(catalog_path)
    # obs_id is the leading digits-and-underscores group, e.g. 0104302002001001001
    m = re.match(r"(\d{19})", basename)
    if not m:
        return []
    obs_id = m.group(1)
    pattern = os.path.join("v" + obs_id + "_exp*", "catalog", "*.parquet")
    hits = glob.glob(pattern)
    return sorted(hits)


@roman_cmdlog.logged('plot_sources_vs_gaia.py')
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("catalog", help="roman_phot point_sources CSV")
    ap.add_argument("--radius", type=float, default=0.18,
                    help="Gaia query radius in deg (default 0.18)")
    ap.add_argument("--bright-limit", type=float, default=14.0,
                    help="Gaia bright-end cut in G mag (default 14)")
    ap.add_argument("--parquet", nargs="*", default=None,
                    help="L4 parquet file(s) to overlay (auto-discovered if omitted)")
    ap.add_argument("--no-parquet", action="store_true",
                    help="Skip parquet overlay entirely")
    ap.add_argument("--output", default=None,
                    help="Output PNG path (default: <catalog_stem>_sky.png)")
    args = ap.parse_args()

    import pandas as pd
    cat = pd.read_csv(args.catalog)
    print(f"Loaded {len(cat)} roman_phot sources from {args.catalog}")

    ra_c  = (cat.ra.min()  + cat.ra.max())  / 2
    dec_c = (cat.dec.min() + cat.dec.max()) / 2

    stem = os.path.splitext(args.catalog)[0]
    cache_path = stem + "_gaia_dr3.ecsv"
    outpath = args.output or stem + "_sky.png"

    # --- L4 parquets ---
    parquet_frames = []
    if not args.no_parquet:
        parquet_paths = args.parquet if args.parquet is not None else find_parquets(args.catalog)
        for pp in parquet_paths:
            pq = pd.read_parquet(pp)
            parquet_frames.append((os.path.basename(pp), pq))
            print(f"Loaded {len(pq)} L4 sources from {pp}")
        if not parquet_frames:
            print("No L4 parquet files found — skipping overlay")

    # --- Gaia DR3 via MAST ---
    stars = None
    try:
        gaia_raw = load_gaia(ra_c, dec_c, args.radius, cache_path)
        stars = filter_gaia_stars(gaia_raw, bright_limit=args.bright_limit)
        print(f"{len(stars)} Gaia stars after filtering (G > {args.bright_limit})")
    except Exception as e:
        print(f"WARNING: Gaia query failed ({e}); skipping Gaia overlay.")

    # --- figure ---
    fig, ax = plt.subplots(figsize=(9, 7))

    # Gaia: size ~ brightness, color ~ G mag
    if stars is not None:
        gaia_ra  = np.array(stars["ra"],  dtype=float)
        gaia_dec = np.array(stars["dec"], dtype=float)
        gaia_g   = np.array(stars["phot_g_mean_mag"], dtype=float)
        gsize = np.clip(0.5 * (22 - gaia_g) ** 2, 2, 200)
        sc_g = ax.scatter(gaia_ra, gaia_dec, s=gsize, c=gaia_g,
                          cmap="viridis_r", vmin=gaia_g.min(), vmax=gaia_g.max(),
                          alpha=0.7, linewidths=0, zorder=2,
                          label=f"Gaia DR3 (n={len(stars)})")
        cb = fig.colorbar(sc_g, ax=ax, pad=0.01, shrink=0.85)
        cb.set_label("Gaia G (mag)", fontsize=10)

    # L4 parquet sources
    pq_colors = ["#1f77b4", "#ff7f0e", "#2ca02c", "#9467bd"]
    for i, (pq_name, pq) in enumerate(parquet_frames):
        pq_ra  = pq["ra"].to_numpy(dtype=float)
        pq_dec = pq["dec"].to_numpy(dtype=float)
        short = pq_name.replace("_cat.parquet", "")
        ax.scatter(pq_ra, pq_dec, s=12, marker="s", linewidths=0,
                   color=pq_colors[i % len(pq_colors)], alpha=0.6, zorder=4,
                   label=f"L4 {short} (n={len(pq)})")

    # roman_phot detections
    ax.scatter(cat.ra, cat.dec, s=18, marker="+", linewidths=0.9,
               color="tomato", zorder=5,
               label=f"roman_phot sources (n={len(cat)})")

    # axes — RA increases right-to-left by convention
    ax.invert_xaxis()
    ax.set_xlabel("RA (deg)", fontsize=11)
    ax.set_ylabel("Dec (deg)", fontsize=11)
    ax.set_aspect("equal", adjustable="datalim")

    field_label = os.path.basename(os.path.dirname(args.catalog))
    ax.set_title(f"{field_label}\nroman_phot + L4 parquet vs Gaia DR3", fontsize=11)

    ax.legend(loc="upper right", fontsize=8, framealpha=0.85)
    fig.tight_layout()
    fig.savefig(outpath, dpi=150)
    print(f"Saved: {outpath}")

    # --- magnitude plot ---
    plot_magnitudes(cat, stars, parquet_frames,
                    outpath=stem + "_mags.png",
                    field_label=field_label)


def plot_magnitudes(cat, gaia_stars, parquet_frames, outpath, field_label):
    """Histogram + sky scatter coloured by magnitude for all catalogs."""
    import pandas as pd

    # Gaia sources clipped to SCA bounding box
    gaia_in = None
    if gaia_stars is not None:
        ra_min, ra_max   = cat.ra.min(),  cat.ra.max()
        dec_min, dec_max = cat.dec.min(), cat.dec.max()
        mask = (
            (np.array(gaia_stars["ra"])  >= ra_min) & (np.array(gaia_stars["ra"])  <= ra_max) &
            (np.array(gaia_stars["dec"]) >= dec_min) & (np.array(gaia_stars["dec"]) <= dec_max)
        )
        gaia_in = gaia_stars[mask]

    n_pq = len(parquet_frames)
    n_rows = 2
    n_cols = 1 + (1 if gaia_in is not None else 0) + n_pq  # one sky panel per catalog
    fig = plt.figure(figsize=(4 * n_cols, 8))
    gs  = fig.add_gridspec(2, n_cols, hspace=0.38, wspace=0.35)

    # ---- row 0: histograms (all in one panel) ----
    ax_hist = fig.add_subplot(gs[0, :])
    bins = np.arange(9, 23.5, 0.5)

    roman_mag = cat["mag_ab"].to_numpy(dtype=float)
    ax_hist.hist(roman_mag, bins=bins, histtype="step", linewidth=1.5,
                 color="tomato", label=f"roman_phot F062 AB (n={len(cat)})")

    if gaia_in is not None:
        g_mag = np.array(gaia_in["phot_g_mean_mag"], dtype=float)
        g_mag = g_mag[np.isfinite(g_mag)]
        ax_hist.hist(g_mag, bins=bins, histtype="step", linewidth=1.5,
                     color="steelblue", label=f"Gaia DR3 G (n={len(gaia_in)})")

    pq_colors = ["#ff7f0e", "#2ca02c", "#9467bd"]
    for i, (pq_name, pq) in enumerate(parquet_frames):
        if "kron_abmag" in pq.columns:
            pq_mag = pq["kron_abmag"].to_numpy(dtype=float)
            pq_mag = pq_mag[np.isfinite(pq_mag)]
            short  = pq_name.replace("_cat.parquet", "")
            ax_hist.hist(pq_mag, bins=bins, histtype="step", linewidth=1.5,
                         color=pq_colors[i % len(pq_colors)],
                         label=f"L4 {short} kron AB (n={len(pq_mag)})")

    ax_hist.set_xlabel("Magnitude", fontsize=11)
    ax_hist.set_ylabel("N sources / 0.5 mag bin", fontsize=10)
    ax_hist.set_title(f"{field_label} — magnitude distributions", fontsize=11)
    ax_hist.legend(fontsize=8, framealpha=0.85)
    ax_hist.set_yscale("log")

    # ---- row 1: sky panels coloured by mag ----
    col = 0

    def sky_panel(ax_sky, ra, dec, mag, label, cmap, vmin, vmax, marker="o", s=12):
        sc = ax_sky.scatter(ra, dec, c=mag, s=s, marker=marker,
                            cmap=cmap, vmin=vmin, vmax=vmax,
                            linewidths=0, alpha=0.8)
        fig.colorbar(sc, ax=ax_sky, pad=0.01, shrink=0.9, label="mag")
        ax_sky.invert_xaxis()
        ax_sky.set_aspect("equal", adjustable="datalim")
        ax_sky.set_xlabel("RA (deg)", fontsize=9)
        ax_sky.set_ylabel("Dec (deg)", fontsize=9)
        ax_sky.set_title(label, fontsize=9)

    if gaia_in is not None:
        g_ra  = np.array(gaia_in["ra"],  dtype=float)
        g_dec = np.array(gaia_in["dec"], dtype=float)
        g_mag = np.array(gaia_in["phot_g_mean_mag"], dtype=float)
        sky_panel(fig.add_subplot(gs[1, col]),
                  g_ra, g_dec, g_mag,
                  f"Gaia G  (n={len(gaia_in)})", "viridis_r",
                  np.nanmin(g_mag), np.nanmax(g_mag), s=10)
        col += 1

    sky_panel(fig.add_subplot(gs[1, col]),
              cat["ra"].to_numpy(dtype=float),
              cat["dec"].to_numpy(dtype=float),
              roman_mag,
              f"roman_phot F062 AB  (n={len(cat)})", "plasma_r",
              roman_mag.min(), roman_mag.max(), marker="+", s=30)
    col += 1

    for i, (pq_name, pq) in enumerate(parquet_frames):
        if "kron_abmag" in pq.columns:
            pq_mag = pq["kron_abmag"].to_numpy(dtype=float)
            finite  = np.isfinite(pq_mag)
            short   = pq_name.replace("_cat.parquet", "")
            sky_panel(fig.add_subplot(gs[1, col]),
                      pq["ra"].to_numpy(dtype=float)[finite],
                      pq["dec"].to_numpy(dtype=float)[finite],
                      pq_mag[finite],
                      f"L4 {short}  (n={finite.sum()})", "cividis_r",
                      np.nanmin(pq_mag), np.nanmax(pq_mag), marker="s", s=8)
            col += 1

    fig.savefig(outpath, dpi=150)
    print(f"Saved: {outpath}")


if __name__ == "__main__":
    main()
