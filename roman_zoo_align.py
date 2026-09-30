"""Aligned zoo images across exposures.

Reads the per-exposure `{exp_label}_zoo_stamps.fits` files produced by
roman-phot, picks a reference exposure, and for every other exposure
crossmatches each reference source to the on-disk catalog by RA/Dec — the
matched stamp goes into a fixed grid slot so tile (r,c) is the same object in
every exposure's PNG. Blink or GIF the PNGs to hunt for variability.

Output: `s3-nexus/{prog:05d}/analysis/zoos/{exp_label}_aligned_zoo.png`
(and an aligned `_aligned_grid.fits` with the raw stamp cube for DS9).

If roman-ext-vet has run (`analysis/ext_vet/*_ext_vet.csv`), tiles whose
detection it flags get a corner letter: D detector-fixed, P persistence,
S screened as an artifact in another exposure, T transient. `--drop-artifacts` leaves flagged sources out of the anchors.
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
_FIELD_SPLIT_DEG = 0.35   # pointings farther apart than this go to separate fields
                          # (WFI FOV ~0.28° per side — no overlap beyond ~0.35°)


def _log(msg):
    print(f'[roman_zoo_align] {msg}', file=sys.stderr)


def _program_dir(program: int, nexus: str) -> str:
    return os.path.join(nexus, f'{program:05d}')


def _discover_stamp_files(prog_dir: str, forced: bool = False) -> list[tuple[str, str]]:
    """Return [(exp_label, path)] for every zoo_stamps.fits under exposures/,
    or with `forced` every roman-zoo-force stamp file under analysis/forced/."""
    suffix = '_forced_stamps.fits' if forced else '_zoo_stamps.fits'
    pattern = (os.path.join(prog_dir, 'analysis', 'forced', f'*{suffix}') if forced
               else os.path.join(prog_dir, 'exposures', '*', f'*{suffix}'))
    paths = sorted(glob.glob(pattern))
    out = []
    for path in paths:
        label = os.path.basename(path).replace(suffix, '')
        out.append((label, path))
    return out


def _read_pointing(prog_dir: str, label: str) -> tuple[float, float]:
    """Return (ra_deg, dec_deg) for an exposure from its metadata.csv;
    (nan, nan) if unavailable."""
    path = os.path.join(prog_dir, 'exposures', label, f'{label}_metadata.csv')
    if not os.path.exists(path):
        return float('nan'), float('nan')
    try:
        import csv
        with open(path) as f:
            reader = csv.DictReader(f)
            row = next(reader, None)
        if not row:
            return float('nan'), float('nan')
        return float(row.get('ra_deg', 'nan')), float(row.get('dec_deg', 'nan'))
    except Exception:
        return float('nan'), float('nan')


def _cluster_fields(labels: list[str], ras: list[float], decs: list[float],
                     split_deg: float) -> list[int]:
    """Greedy single-link clustering on the sphere. Any two exposures within
    `split_deg` (great-circle) go in the same cluster. Returns a cluster id
    per exposure (0-based, ordered by first appearance)."""
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    n = len(labels)
    coords = SkyCoord(np.asarray(ras) * u.deg, np.asarray(decs) * u.deg)
    parent = list(range(n))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def union(i, j):
        ri, rj = find(i), find(j)
        if ri != rj:
            parent[rj] = ri

    for i in range(n):
        if not np.isfinite(ras[i]) or not np.isfinite(decs[i]):
            continue
        for j in range(i + 1, n):
            if not np.isfinite(ras[j]) or not np.isfinite(decs[j]):
                continue
            sep = coords[i].separation(coords[j]).deg
            if sep <= split_deg:
                union(i, j)

    # Assign cluster ids in order of first appearance of each root.
    order: dict[int, int] = {}
    out = []
    for i in range(n):
        root = find(i)
        if root not in order:
            order[root] = len(order)
        out.append(order[root])
    return out


def _read_filter(path: str) -> str:
    """Return the exposure filter recorded in a stamps FITS PRIMARY."""
    from astropy.io import fits
    try:
        with fits.open(path, memmap=True) as hdul:
            return str(hdul['PRIMARY'].header.get('FILTER', 'UNKNOWN'))
    except Exception:
        return 'UNKNOWN'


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


# roman-ext-vet verdict -> (corner letter, colour); same colours as its plot.
_VET_MARK = {'detector': ('D', '#3987e5'), 'persistence': ('P', '#d95926'),
             'screened': ('S', '#c98500'), 'transient': ('T', '#199e70')}


def _tile_verdicts(vet, label, cat, rows):
    """roman-ext-vet verdict for catalog rows `rows` (-1 = no tile) of one
    exposure's stamps catalog; '' where unknown or not vetted."""
    out = np.full(len(rows), '', dtype='U16')
    if vet is None or len(cat) == 0:
        return out
    ok = np.asarray(rows) >= 0
    if ok.any():
        r = np.asarray(rows)[ok]
        out[ok] = vet(label, np.asarray(cat['sca'])[r].astype(int),
                      np.asarray(cat['x'], float)[r], np.asarray(cat['y'], float)[r])
    return out


def _render_zoo(tiles, ref_cat, out_path, title, ncols, tile_px, verdicts=None):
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
        mark = _VET_MARK.get(verdicts[k]) if verdicts is not None else None
        if mark:
            ax.text((c + 1) * tile_px - 2, (nrows - r) * tile_px - 2, mark[0],
                    color=mark[1], fontsize=6, fontweight='bold', va='top', ha='right',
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


def _build_wcses_for_rows(cat, stamp_hw):
    """Return one WCS per row of `cat` (or None if the row lacks WCS cols)."""
    needed = ('crval1', 'crval2', 'cd11', 'cd12', 'cd21', 'cd22')
    if not all(col in cat.colnames for col in needed):
        return [None] * len(cat)
    out = []
    for row in cat:
        out.append(_tile_wcs(row['crval1'], row['crval2'],
                              row['cd11'], row['cd12'],
                              row['cd21'], row['cd22'], stamp_hw))
    return out


def _tile_wcs(crval1, crval2, cd11, cd12, cd21, cd22, stamp_hw):
    """Local tangent-plane WCS for a stamp of half-width `stamp_hw`, with
    the source (CRVAL) at the stamp center (CRPIX = center+1 in 1-based).
    Returns astropy.wcs.WCS or None if any input is non-finite."""
    from astropy.wcs import WCS
    vals = (crval1, crval2, cd11, cd12, cd21, cd22)
    if any((v is None) or (not np.isfinite(v)) for v in vals):
        return None
    w = WCS(naxis=2)
    w.wcs.ctype = ['RA---TAN', 'DEC--TAN']
    w.wcs.crval = [float(crval1), float(crval2)]
    # CRPIX is 1-indexed; put source at stamp center.
    w.wcs.crpix = [stamp_hw + 1, stamp_hw + 1]
    w.wcs.cd = [[float(cd11), float(cd12)],
                [float(cd21), float(cd22)]]
    return w


def _reproject_onto(src_tile, src_wcs, dst_wcs, out_shape):
    """Reproject `src_tile` from `src_wcs` onto `dst_wcs` grid of `out_shape`.
    Uses reproject_interp (bilinear). Returns None if either WCS is missing
    or reprojection fails."""
    if src_wcs is None or dst_wcs is None:
        return None
    try:
        from reproject import reproject_interp
        arr, _ = reproject_interp((np.nan_to_num(src_tile, nan=0.0), src_wcs),
                                   dst_wcs, shape_out=out_shape, order='bilinear')
        return arr.astype(np.float32)
    except Exception:
        return None


def _register_tile(a: np.ndarray, b: np.ndarray, max_shift: float = 3.0):
    """Sub-pixel cross-correlation registration: shift `a` so it aligns with
    `b`. Correlates the sky-subtracted tiles (peak dominated by the source),
    fits a parabola around the peak for sub-pixel accuracy, then applies a
    bilinear shift. Returns the shifted `a` and (dy, dx) applied.
    Falls back to `a` unchanged if the correlation is degenerate."""
    from scipy.ndimage import shift as ndshift
    from scipy.signal import fftconvolve

    a = np.asarray(a, np.float32)
    b = np.asarray(b, np.float32)
    if a.shape != b.shape:
        return a, (0.0, 0.0)

    # Sky-subtract each tile using the border median so the correlation
    # peak isn't dominated by DC offsets.
    def _sky_sub(v):
        border = np.concatenate([v[:3].ravel(), v[-3:].ravel(),
                                  v[:, :3].ravel(), v[:, -3:].ravel()])
        return v - np.nanmedian(border)

    a0 = np.nan_to_num(_sky_sub(a), nan=0.0)
    b0 = np.nan_to_num(_sky_sub(b), nan=0.0)
    # Downweight the borders so cross-correlation isn't biased by edges.
    ny, nx = a.shape
    yy, xx = np.mgrid[:ny, :nx]
    cy, cx = (ny - 1) / 2, (nx - 1) / 2
    r = np.hypot(yy - cy, xx - cx)
    w = np.clip(1.0 - r / (0.45 * min(ny, nx)), 0.0, 1.0)
    a0 *= w; b0 *= w
    if not (np.any(a0) and np.any(b0)):
        return a, (0.0, 0.0)

    corr = fftconvolve(b0, a0[::-1, ::-1], mode='same')
    py, px = np.unravel_index(np.argmax(corr), corr.shape)
    # Parabolic refinement in 3-pixel neighborhood; skip if on edge.
    dy = dx = 0.0
    if 1 <= py <= corr.shape[0] - 2 and 1 <= px <= corr.shape[1] - 2:
        cy0 = corr[py, px]
        d2y = corr[py + 1, px] - 2 * cy0 + corr[py - 1, px]
        d2x = corr[py, px + 1] - 2 * cy0 + corr[py, px - 1]
        if d2y != 0:
            dy = 0.5 * (corr[py - 1, px] - corr[py + 1, px]) / d2y
        if d2x != 0:
            dx = 0.5 * (corr[py, px - 1] - corr[py, px + 1]) / d2x
    # Integer offset of correlation peak from center of the tile:
    sy = (py + dy) - (a.shape[0] - 1) / 2
    sx = (px + dx) - (a.shape[1] - 1) / 2
    # Clip outrageous shifts (bad match) to avoid ripping the tile apart.
    if abs(sy) > max_shift or abs(sx) > max_shift or not np.isfinite(sy + sx):
        return a, (0.0, 0.0)
    shifted = ndshift(np.nan_to_num(a, nan=0.0), shift=(-sy, -sx), order=1,
                      mode='constant', cval=0.0)
    return shifted.astype(np.float32), (float(sy), float(sx))


def _render_diff_zoo(tiles_a, tiles_b, ref_cat, out_path, title, ncols, tile_px,
                      sigma_scale=5.0, register: bool = True,
                      wcses_a=None, wcses_b=None, stamp_hw=None):
    """Difference zoo: (tiles_a - tiles_b) per slot, diverging colormap,
    symmetric around 0 at ±sigma_scale × robust noise from the whole diff.
    Missing tile in either → NaN slot marked with X."""
    import matplotlib.pyplot as plt

    plt.rcParams['font.family'] = 'serif'
    n = min(len(tiles_a), len(tiles_b))
    nrows = int(np.ceil(n / ncols))
    canvas = np.full((nrows * tile_px, ncols * tile_px), np.nan, np.float32)
    diffs = []
    shifts_applied = []
    reprojected = 0
    for k in range(n):
        r, c = divmod(k, ncols)
        a, b = tiles_a[k], tiles_b[k]
        if a is None or b is None:
            continue
        # WCS-driven reprojection first — handles roll and distortion. Only
        # possible if we have both WCSes (pipeline runs with WCS columns).
        wa = wcses_a[k] if wcses_a is not None else None
        wb = wcses_b[k] if wcses_b is not None else None
        if wa is not None and wb is not None:
            # Reproject `a` onto `b`'s pixel grid at native stamp size.
            a_native = _reproject_onto(a.astype(np.float32), wa, wb, b.shape)
            if a_native is not None:
                a = a_native
                reprojected += 1
        # Resample both to the display tile size, then subtract.
        da = _resample(a.astype(np.float32), tile_px)
        db = _resample(b.astype(np.float32), tile_px)
        # Border-median sky subtraction on each tile before diff — cancels
        # any residual bg drift so the diff shows source variability.
        for m, aa in ((0, da), (1, db)):
            border = np.concatenate([aa[:3].ravel(), aa[-3:].ravel(),
                                      aa[:, :3].ravel(), aa[:, -3:].ravel()])
            sky = np.nanmedian(border)
            if m == 0:
                da = aa - sky
            else:
                db = aa - sky
        if register:
            da, shift = _register_tile(da, db)
            shifts_applied.append(shift)
        d = da - db
        diffs.append(d)
        canvas[(nrows - 1 - r) * tile_px:(nrows - r) * tile_px,
               c * tile_px:(c + 1) * tile_px] = d

    if diffs:
        pool = np.concatenate([x.ravel() for x in diffs])
        pool = pool[np.isfinite(pool)]
        rms = 1.4826 * np.nanmedian(np.abs(pool - np.nanmedian(pool))) or 1e-6
    else:
        rms = 1.0
    vlim = sigma_scale * rms

    fig_w = ncols * 0.8
    fig, ax = plt.subplots(figsize=(fig_w, fig_w * nrows / ncols + 0.6),
                            facecolor='#111111')
    ax.imshow(canvas, origin='lower', cmap='RdBu_r', vmin=-vlim, vmax=vlim,
              interpolation='nearest')
    for k in range(n):
        r, c = divmod(k, ncols)
        if tiles_a[k] is None or tiles_b[k] is None:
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
                color='black', fontsize=4.5, va='bottom', ha='left',
                family='monospace')
    for k in range(1, ncols):
        ax.axvline(k * tile_px - 0.5, color='#111111', lw=0.6)
    for k in range(1, nrows):
        ax.axhline(k * tile_px - 0.5, color='#111111', lw=0.6)
    ax.set_axis_off()
    subtitle = f'  (±{sigma_scale:.0f}σ, σ≈{rms:.3g})'
    if wcses_a is not None and wcses_b is not None:
        subtitle += f'; wcs-reprojected {reprojected}/{len(diffs) or 1}'
    if register and shifts_applied:
        sy = np.array([s[0] for s in shifts_applied])
        sx = np.array([s[1] for s in shifts_applied])
        subtitle += (f'; xcorr shift median (dy,dx)=({np.median(sy):+.2f},'
                     f'{np.median(sx):+.2f}) px, |Δ| p95='
                     f'{np.percentile(np.hypot(sy, sx), 95):.2f} px')
    ax.set_title(title + subtitle, color='white', fontsize=8)
    import datetime
    ax.text(1.0, -0.004,
            f'{datetime.date.today().isoformat()}  roman-zoo-align diff',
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
    p.add_argument('--ncols', type=int, default=None,
                   help='Zoo grid columns. Default: choose so the grid '
                        'matches --aspect (roughly 16:9).')
    p.add_argument('--aspect', type=float, default=16 / 9,
                   help='Target width:height aspect ratio of the zoo grid '
                        '(default 16/9 ≈ 1.78).')
    p.add_argument('--reference', type=int, default=1,
                   help='1-based index (by MJDSTART, within each field) of the '
                        'reference exposure. Applied per field.')
    p.add_argument('--tile', type=int, default=64,
                   help='Output tile pixel size after resampling (default 64).')
    p.add_argument('--match-arcsec', type=float, default=_MATCH_ARCSEC,
                   help=f'Crossmatch radius in arcsec (default {_MATCH_ARCSEC}).')
    p.add_argument('--field-split-deg', type=float, default=_FIELD_SPLIT_DEG,
                   help=f'Split exposures into separate fields when the '
                        f'pointing gap exceeds this (default '
                        f'{_FIELD_SPLIT_DEG}°, roughly WFI FOV).')
    p.add_argument('--field', type=str, default=None,
                   help='Comma-separated 1-based field indices to process '
                        '(default all).')
    p.add_argument('--only', type=str, default=None,
                   help='Comma-separated 1-based exposure indices (within a '
                        'field) to render (default all).')
    p.add_argument('--list', action='store_true',
                   help='Print exposures with field assignments then exit.')
    p.add_argument('--forced', action='store_true',
                   help='Use roman-zoo-force stamps (analysis/forced/): every '
                        'covered target has a tile, detected or not.')
    p.add_argument('--vet', default='auto',
                   help='roman-ext-vet CSV used to mark flagged tiles (D/P/T). '
                        '"auto" looks in analysis/ext_vet/; "none" turns it off.')
    p.add_argument('--drop-artifacts', action='store_true',
                   help='Leave anchors that roman-ext-vet flags (detector, '
                        'persistence, transient) out of the reference set.')
    p.add_argument('--save-fits', action='store_true',
                   help='Also write per-exposure aligned FITS (DS9 cube + '
                        'GRID image). Off by default; PNG is always written.')
    p.add_argument('--no-register', action='store_true',
                   help='Skip sub-pixel cross-correlation registration '
                        'before differencing (diagnostic).')
    return p


def main(argv=None):
    args = _build_parser().parse_args(argv)
    prog_dir = _program_dir(args.program, args.nexus_dir)
    entries = _discover_stamp_files(prog_dir, forced=args.forced)
    if not entries:
        where = 'analysis/forced/' if args.forced else 'exposures/'
        print(f'No stamp files found under {prog_dir}/{where}. Run '
              f'{"roman-zoo-force" if args.forced else "roman-phot"} first.',
              file=sys.stderr)
        return 1
    entries = _sort_by_mjd(entries)
    labels = [e[0] for e in entries]
    ras = [_read_pointing(prog_dir, lab)[0] for lab in labels]
    decs = [_read_pointing(prog_dir, lab)[1] for lab in labels]
    cluster_ids = _cluster_fields(labels, ras, decs, args.field_split_deg)
    n_fields = max(cluster_ids) + 1 if cluster_ids else 0
    _log(f'{len(entries)} exposures split into {n_fields} field(s) '
         f'(split={args.field_split_deg}°)')
    # Group entries by field, preserving MJD order within each.
    by_field: dict[int, list[tuple[int, str, str]]] = {}
    for i, ((label, path), cid) in enumerate(zip(entries, cluster_ids), 1):
        by_field.setdefault(cid, []).append((i, label, path))
    for cid in sorted(by_field):
        field_ras = [ras[i - 1] for i, _, _ in by_field[cid]]
        field_decs = [decs[i - 1] for i, _, _ in by_field[cid]]
        cra = float(np.nanmean(field_ras)) if field_ras else float('nan')
        cdec = float(np.nanmean(field_decs)) if field_decs else float('nan')
        print(f'  field {cid + 1}/{n_fields}: {len(by_field[cid])} exposures, '
              f'center ({cra:.3f}, {cdec:.3f})')
        for i, label, path in by_field[cid]:
            print(f'    [{i:3d}] {label}   ({os.path.basename(path)})')
    if args.list:
        return 0

    out_dir = os.path.join(prog_dir, 'analysis', 'zoos_forced' if args.forced else 'zoos')
    os.makedirs(out_dir, exist_ok=True)

    vet = None
    if args.vet != 'none':
        from roman_ext_vet import VetLookup, find_vet_csv, ARTIFACT_VERDICTS
        vet_path = find_vet_csv(prog_dir) if args.vet == 'auto' else args.vet
        if vet_path:
            vet = VetLookup(vet_path)
            _log(f'marking tiles from {vet_path}')
        elif args.vet != 'auto':
            print(f'ERROR: --vet {args.vet} not found', file=sys.stderr)
            return 2
    if args.drop_artifacts and vet is None:
        print('ERROR: --drop-artifacts needs a roman-ext-vet CSV (run roman-ext-vet '
              'first, or pass --vet)', file=sys.stderr)
        return 2

    only = None
    if args.only:
        only = set(int(x) for x in args.only.split(',') if x.strip())
    wanted_fields = None
    if args.field:
        wanted_fields = set(int(x) - 1 for x in args.field.split(',') if x.strip())

    for cid in sorted(by_field):
        if wanted_fields is not None and cid not in wanted_fields:
            continue
        field = by_field[cid]
        field_tag = f'field{cid + 1:02d}'
        if args.reference < 1 or args.reference > len(field):
            print(f'ERROR: --reference {args.reference} out of range 1..'
                  f'{len(field)} for field {cid + 1}', file=sys.stderr)
            return 2
        _, ref_label, ref_path = field[args.reference - 1]
        # Reference cube: only load the top-N stamps we'll actually use,
        # after leaving out the anchors roman-ext-vet flags (--drop-artifacts).
        ref_cat_full, _, _ = read_zoo_stamps_fits(ref_path, load_stamps=False)
        rows = np.arange(len(ref_cat_full))
        if args.drop_artifacts:
            v = _tile_verdicts(vet, ref_label, ref_cat_full, rows)
            flagged = np.isin(v, ARTIFACT_VERDICTS)
            _log(f'{field_tag}: dropping {int(flagged.sum())} flagged anchors '
                 f'({", ".join(f"{n} {int((v == n).sum())}" for n in ARTIFACT_VERDICTS)})')
            rows = rows[~flagged]
        if args.n_objects:
            rows = rows[:args.n_objects]
        ref_cat = ref_cat_full[rows]
        _, ref_stamps, _ = read_zoo_stamps_fits(ref_path, indices=rows)
        _log(f'{field_tag}: reference={ref_label} ({len(ref_cat)} anchors, '
             f'{len(field)} exposures in this field)')

        ref_ra = np.asarray(ref_cat['ra'], float)
        ref_dec = np.asarray(ref_cat['dec'], float)

        # Aspect-driven ncols: for a grid of square tiles, ncols/nrows
        # ≈ aspect and ncols*nrows ≥ N → ncols = ceil(sqrt(N * aspect)).
        n_src = len(ref_cat)
        if args.ncols is not None:
            ncols_eff = max(1, args.ncols)
        else:
            ncols_eff = max(1, int(np.ceil(np.sqrt(max(n_src, 1) * args.aspect))))

        png_dir = os.path.join(out_dir, field_tag, 'png')
        fits_dir = os.path.join(out_dir, field_tag, 'fits')
        diff_dir = os.path.join(out_dir, field_tag, 'diff')
        os.makedirs(png_dir, exist_ok=True)

        # Keep aligned tile stacks per exposure so we can diff same-filter
        # repeats after the loop. Each entry: (label, filter, tiles, wcses).
        aligned: list[tuple[str, str, list, list]] = []
        # Reference WCS per tile — built from the ref cube's catalog rows.
        # These are the "target" WCSes when diffing later.
        stamp_hw = int(ref_stamps.shape[1] // 2) if ref_stamps.ndim == 3 else 32
        ref_wcses = _build_wcses_for_rows(ref_cat, stamp_hw)

        for local_idx, (global_idx, label, path) in enumerate(field, 1):
            if only is not None and local_idx not in only:
                continue
            filt = _read_filter(path)
            if label == ref_label:
                # Copy so aligned[] doesn't pin ref_stamps' backing memmap.
                tiles = [np.array(ref_stamps[k], copy=True)
                         for k in range(len(ref_cat))]
                wcses = list(ref_wcses)
                n_hit = len(tiles)
                verdicts = _tile_verdicts(vet, label, ref_cat, np.arange(len(ref_cat)))
            else:
                # Two-pass: crossmatch on ra/dec only, then load just the
                # matched stamps. Otherwise every full 300-MB cube pinned
                # 24 exposures deep = OOM.
                cat, _, _ = read_zoo_stamps_fits(path, load_stamps=False)
                tgt_ra = np.asarray(cat['ra'], float)
                tgt_dec = np.asarray(cat['dec'], float)
                idx = _crossmatch(ref_ra, ref_dec, tgt_ra, tgt_dec,
                                   args.match_arcsec)
                hit_idx = idx[idx >= 0]
                if len(hit_idx):
                    _, sub_stamps, _ = read_zoo_stamps_fits(
                        path, indices=hit_idx)
                    hit_wcses = _build_wcses_for_rows(cat[hit_idx], stamp_hw)
                    # Map back from row-in-hit_idx to row-in-idx.
                    hit_pos = 0
                    tiles = []
                    wcses = []
                    for j in idx:
                        if j < 0:
                            tiles.append(None)
                            wcses.append(None)
                        else:
                            tiles.append(sub_stamps[hit_pos])
                            wcses.append(hit_wcses[hit_pos])
                            hit_pos += 1
                else:
                    tiles = [None] * len(idx)
                    wcses = [None] * len(idx)
                n_hit = int(np.sum(idx >= 0))
                verdicts = _tile_verdicts(vet, label, cat, idx)
            _log(f'  [{local_idx}/{len(field)}] {label} ({filt}): matched '
                 f'{n_hit}/{len(ref_cat)}')

            title = (f'{label} — {field_tag} aligned zoo of top-'
                     f'{len(ref_cat)} sources from {ref_label} (reference); '
                     f'{n_hit} matched @ {args.match_arcsec:.2f}"')
            png_path = os.path.join(png_dir, f'{label}_aligned_zoo.png')
            _render_zoo(tiles, ref_cat, png_path, title=title,
                         ncols=ncols_eff, tile_px=args.tile, verdicts=verdicts)
            if args.save_fits:
                os.makedirs(fits_dir, exist_ok=True)
                fits_path = os.path.join(fits_dir,
                                          f'{label}_aligned_zoo.fits')
                _write_aligned_fits(tiles, ref_cat, fits_path,
                                     ncols=ncols_eff)
            aligned.append((label, filt, tiles, wcses))

        # Difference zoos: group by filter, subtract each later exposure
        # from the earliest in that filter.
        by_filter: dict[str, list[tuple[str, list, list]]] = {}
        for label, filt, tiles, wcses in aligned:
            by_filter.setdefault(filt, []).append((label, tiles, wcses))
        for filt, group in by_filter.items():
            if len(group) < 2:
                continue
            os.makedirs(diff_dir, exist_ok=True)
            base_label, base_tiles, base_wcses = group[0]
            for tgt_label, tgt_tiles, tgt_wcses in group[1:]:
                out_name = f'{filt}_{tgt_label}_minus_{base_label}.png'
                out_path = os.path.join(diff_dir, out_name)
                title = (f'{field_tag} {filt} — {tgt_label} minus {base_label}')
                _render_diff_zoo(tgt_tiles, base_tiles, ref_cat, out_path,
                                  title=title, ncols=ncols_eff,
                                  tile_px=args.tile,
                                  register=not args.no_register,
                                  wcses_a=tgt_wcses, wcses_b=base_wcses,
                                  stamp_hw=stamp_hw)
    return 0


if __name__ == '__main__':
    sys.exit(main())
