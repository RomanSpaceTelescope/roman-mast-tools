"""Aligned zoo images across exposures.

Reads the per-exposure `{exp_label}_zoo_stamps.fits` files produced by
roman-phot, picks a reference exposure, and for every other exposure
crossmatches each reference source to the on-disk catalog by RA/Dec — the
matched stamp goes into a fixed grid slot so tile (r,c) is the same object in
every exposure's PNG. Blink or GIF the PNGs to hunt for variability.

Output: `s3-nexus/{prog:05d}/analysis/zoos/{exp_label}_aligned_zoo.png`
(and an aligned `_aligned_grid.fits` with the raw stamp cube for DS9).
"""
from __future__ import annotations

import argparse
import glob
import os
import sys
from typing import Optional

import numpy as np

from roman_zoo_stamps import read_zoo_stamps_fits


_DEFAULT_NEXUS = '/home/mrizzo/roman-mast-tools/s3-nexus'
_MATCH_ARCSEC = 0.3      # crossmatch tolerance


def _log(msg):
    print(f'[roman_zoo_align] {msg}', file=sys.stderr)


def _program_dir(program: int, nexus: str) -> str:
    return os.path.join(nexus, f'{program:05d}')


def _discover_stamp_files(prog_dir: str) -> list[tuple[str, str]]:
    """Return [(exp_label, path)] for every zoo_stamps.fits under exposures/."""
    pattern = os.path.join(prog_dir, 'exposures', '*', '*_zoo_stamps.fits')
    paths = sorted(glob.glob(pattern))
    out = []
    for path in paths:
        label = os.path.basename(path).replace('_zoo_stamps.fits', '')
        out.append((label, path))
    return out


def _sort_by_mjd(entries):
    """Order (label, path) by MJDSTART, falling back to label."""
    from astropy.io import fits
    rows = []
    for label, path in entries:
        try:
            with fits.open(path, memmap=True) as hdul:
                mjd = float(hdul['PRIMARY'].header.get('MJDSTART', np.nan))
        except Exception:
            mjd = float('nan')
        rows.append((mjd, label, path))
    rows.sort(key=lambda t: (np.inf if not np.isfinite(t[0]) else t[0], t[1]))
    return [(l, p) for _, l, p in rows]


def _crossmatch(ref_ra, ref_dec, tgt_ra, tgt_dec, tol_arcsec):
    """Return index_in_tgt (or -1) for each ref source."""
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    if len(tgt_ra) == 0:
        return np.full(len(ref_ra), -1, np.int32)
    ref = SkyCoord(ref_ra * u.deg, ref_dec * u.deg)
    tgt = SkyCoord(tgt_ra * u.deg, tgt_dec * u.deg)
    idx, sep, _ = ref.match_to_catalog_sky(tgt)
    hit = sep.to(u.arcsec).value <= tol_arcsec
    out = np.where(hit, idx, -1).astype(np.int32)
    return out


def _stretch_tile(v: np.ndarray) -> np.ndarray:
    finite = np.isfinite(v)
    if not finite.any():
        return np.zeros_like(v, dtype=np.float32)
    border = np.concatenate([v[:3].ravel(), v[-3:].ravel(),
                              v[:, :3].ravel(), v[:, -3:].ravel()])
    sky = np.nanmedian(border)
    noise = 1.4826 * np.nanmedian(np.abs(border - sky)) or 1e-6
    hi = np.nanpercentile(v - sky, 99.7)
    w = (v - sky) / max(hi, 5 * noise)
    w = np.arcsinh(10 * np.clip(w, -0.05, 1.0)) / np.arcsinh(10)
    return w.astype(np.float32)


def _resample(stamp: np.ndarray, tile: int) -> np.ndarray:
    from scipy.ndimage import zoom
    if stamp.shape[0] == tile:
        return stamp
    s = tile / stamp.shape[0]
    filled = np.nan_to_num(stamp, nan=np.nanmedian(stamp)
                          if np.any(np.isfinite(stamp)) else 0.0)
    return zoom(filled, s, order=1)[:tile, :tile]


def _render_zoo(tiles, ref_cat, out_path, title, ncols, tile_px):
    import matplotlib.pyplot as plt

    plt.rcParams['font.family'] = 'serif'
    n = len(tiles)
    nrows = int(np.ceil(n / ncols))
    canvas = np.full((nrows * tile_px, ncols * tile_px), np.nan, np.float32)
    for k, st in enumerate(tiles):
        r, c = divmod(k, ncols)
        if st is None:
            continue
        w = _stretch_tile(_resample(st, tile_px))
        canvas[(nrows - 1 - r) * tile_px:(nrows - r) * tile_px,
               c * tile_px:(c + 1) * tile_px] = w

    fig_w = ncols * 0.8
    fig, ax = plt.subplots(figsize=(fig_w, fig_w * nrows / ncols + 0.6),
                            facecolor='#111111')
    ax.imshow(canvas, origin='lower', cmap='magma', vmin=0, vmax=1,
              interpolation='nearest')
    for k in range(len(tiles)):
        r, c = divmod(k, ncols)
        if tiles[k] is None:
            ax.plot([c * tile_px + 4, (c + 1) * tile_px - 4],
                    [(nrows - 1 - r) * tile_px + 4, (nrows - r) * tile_px - 4],
                    color='#555555', lw=0.4)
            ax.plot([c * tile_px + 4, (c + 1) * tile_px - 4],
                    [(nrows - r) * tile_px - 4, (nrows - 1 - r) * tile_px + 4],
                    color='#555555', lw=0.4)
        mag = float(ref_cat['mag_ab'][k]) if k < len(ref_cat) else float('nan')
        lab = f"{k + 1}"
        if np.isfinite(mag):
            lab += f"  {mag:.1f}"
        ax.text(c * tile_px + 2, (nrows - 1 - r) * tile_px + 2, lab,
                color='white', fontsize=4.5, va='bottom', ha='left',
                family='monospace')
    for k in range(1, ncols):
        ax.axvline(k * tile_px - 0.5, color='#111111', lw=0.6)
    for k in range(1, nrows):
        ax.axhline(k * tile_px - 0.5, color='#111111', lw=0.6)
    ax.set_axis_off()
    ax.set_title(title, color='white', fontsize=8)
    import datetime
    ax.text(1.0, -0.004,
            f'{datetime.date.today().isoformat()}  roman-zoo-align',
            transform=ax.transAxes, ha='right', va='top', fontsize=5,
            color='#888888', family='monospace')
    fig.savefig(out_path, dpi=150, facecolor=fig.get_facecolor(),
                bbox_inches='tight', pad_inches=0.05)
    plt.close(fig)
    _log(f'wrote {out_path}')


def _write_aligned_fits(tiles, ref_cat, out_path, ncols):
    """Native-pixel stamp cube + stretched grid image, aligned to the
    reference catalog. Missing tiles are all-NaN."""
    from astropy.io import fits
    from astropy.table import Table

    n = len(tiles)
    H = next((t.shape[0] for t in tiles if t is not None), 65)
    cube = np.full((n, H, H), np.nan, np.float32)
    for k, t in enumerate(tiles):
        if t is not None and t.shape == (H, H):
            cube[k] = t

    # Grid: match the PNG layout — brightest at top-left, origin=lower in DS9.
    nrows = int(np.ceil(n / ncols))
    grid = np.full((nrows * H, ncols * H), np.nan, np.float32)
    for k in range(n):
        if tiles[k] is None:
            continue
        r, c = divmod(k, ncols)
        grid[(nrows - 1 - r) * H:(nrows - r) * H,
             c * H:(c + 1) * H] = _stretch_tile(cube[k])

    ids = np.arange(1, n + 1, dtype=np.int32)
    grid_row = np.array([k // ncols for k in range(n)], np.int32)
    grid_col = np.array([k %  ncols for k in range(n)], np.int32)
    tbl = Table({
        'id':       ids,
        'ra':       np.asarray(ref_cat['ra']),
        'dec':      np.asarray(ref_cat['dec']),
        'mag_ab':   np.asarray(ref_cat['mag_ab']),
        'matched':  np.array([t is not None for t in tiles], np.int32),
        'grid_row': grid_row,
        'grid_col': grid_col,
    })

    primary = fits.PrimaryHDU()
    primary.header['NSRC']    = (n, 'aligned to reference catalog')
    primary.header['GRIDCOL'] = (ncols, 'columns in the GRID image')
    fits.HDUList([
        primary,
        fits.BinTableHDU(data=tbl, name='CATALOG'),
        fits.ImageHDU(data=cube, name='STAMPS'),
        fits.ImageHDU(data=grid, name='GRID'),
    ]).writeto(out_path, overwrite=True)
    _log(f'wrote {out_path}')


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--program', type=int, required=True,
                   help='APT program ID (e.g. 1062).')
    p.add_argument('--nexus-dir', default=_DEFAULT_NEXUS,
                   help='Base directory holding s3-nexus/{program} tree.')
    p.add_argument('--n-objects', type=int, default=400,
                   help='How many brightest reference sources to track (default 400).')
    p.add_argument('--ncols', type=int, default=20,
                   help='Zoo grid columns (default 20).')
    p.add_argument('--reference', type=int, default=1,
                   help='1-based index (by MJDSTART) of the reference exposure.')
    p.add_argument('--tile', type=int, default=64,
                   help='Output tile pixel size after resampling (default 64).')
    p.add_argument('--match-arcsec', type=float, default=_MATCH_ARCSEC,
                   help=f'Crossmatch radius in arcsec (default {_MATCH_ARCSEC}).')
    p.add_argument('--only', type=str, default=None,
                   help='Comma-separated 1-based exposure indices to render (default all).')
    p.add_argument('--list', action='store_true',
                   help='Print available exposures then exit.')
    p.add_argument('--no-fits', action='store_true',
                   help='Skip writing per-exposure aligned FITS (only PNG).')
    return p


def main(argv=None):
    args = _build_parser().parse_args(argv)
    prog_dir = _program_dir(args.program, args.nexus_dir)
    entries = _discover_stamp_files(prog_dir)
    if not entries:
        print(f'No zoo_stamps.fits files found under {prog_dir}/exposures/. '
              f'Run roman-phot first.', file=sys.stderr)
        return 1
    entries = _sort_by_mjd(entries)
    _log(f'{len(entries)} exposures with stamp FITS')
    for i, (label, path) in enumerate(entries, 1):
        print(f'  [{i:3d}] {label}   ({os.path.basename(path)})')
    if args.list:
        return 0

    if args.reference < 1 or args.reference > len(entries):
        print(f'ERROR: --reference {args.reference} out of range 1..{len(entries)}',
              file=sys.stderr)
        return 2

    ref_label, ref_path = entries[args.reference - 1]
    ref_cat, ref_stamps, ref_hdr = read_zoo_stamps_fits(ref_path)
    if args.n_objects and len(ref_cat) > args.n_objects:
        ref_cat = ref_cat[:args.n_objects]
        ref_stamps = ref_stamps[:args.n_objects]
    _log(f'reference: {ref_label}  ({len(ref_cat)} anchors)')

    out_dir = os.path.join(prog_dir, 'analysis', 'zoos')
    os.makedirs(out_dir, exist_ok=True)

    only = None
    if args.only:
        only = set(int(x) for x in args.only.split(',') if x.strip())

    ref_ra = np.asarray(ref_cat['ra'], float)
    ref_dec = np.asarray(ref_cat['dec'], float)

    for i, (label, path) in enumerate(entries, 1):
        if only is not None and i not in only:
            continue
        if label == ref_label:
            tiles = [ref_stamps[k] for k in range(len(ref_cat))]
            n_hit = len(tiles)
        else:
            cat, stamps, _ = read_zoo_stamps_fits(path)
            tgt_ra = np.asarray(cat['ra'], float)
            tgt_dec = np.asarray(cat['dec'], float)
            idx = _crossmatch(ref_ra, ref_dec, tgt_ra, tgt_dec, args.match_arcsec)
            tiles = [stamps[j] if j >= 0 else None for j in idx]
            n_hit = int(np.sum(idx >= 0))
        _log(f'[{i}/{len(entries)}] {label}: matched {n_hit}/{len(ref_cat)}')

        title = (f'{label} — aligned zoo of top-{len(ref_cat)} extended '
                 f'sources from {ref_label} (reference); {n_hit} matched '
                 f'@ {args.match_arcsec:.2f}"')
        _render_zoo(tiles, ref_cat,
                     os.path.join(out_dir, f'{label}_aligned_zoo.png'),
                     title=title, ncols=args.ncols, tile_px=args.tile)
        if not args.no_fits:
            _write_aligned_fits(tiles, ref_cat,
                                 os.path.join(out_dir, f'{label}_aligned_zoo.fits'),
                                 ncols=args.ncols)
    return 0


if __name__ == '__main__':
    sys.exit(main())
