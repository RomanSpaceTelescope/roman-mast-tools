"""Aligned zoo images across exposures.

Reads the per-exposure `{exp_label}_zoo_stamps.fits` files produced by
roman-phot, picks a reference exposure, and for every other exposure
crossmatches each reference source to the on-disk catalog by RA/Dec — the
matched stamp goes into a fixed grid slot so tile (r,c) is the same object in
every exposure's PNG. Blink or GIF the PNGs to hunt for variability.

Output, under `--nexus-dir` (the roman-phot output_root):
`{prog:05d}/analysis/zoos/fieldNN/png/{exp_label}_aligned_zoo.png`, plus
`fieldNN/fits/{exp_label}_aligned_zoo.fits` with --save-fits (FITS cube), and
`analysis/zoos_forced/` with --forced. Pass --nexus-dir: the default is a
path on one developer's machine.

If roman-ext-vet has run (`analysis/ext_vet/*_ext_vet.csv`), tiles whose
detection it flags get a corner letter: D detector-fixed, P persistence,
S screened as an artifact in another exposure, T transient. `--drop-artifacts` leaves flagged sources out of the anchors.

Same-filter repeats also get difference zoos (`diff/`, later minus earliest).
Each later stamp is reprojected onto the earlier stamp's pixels through the
per-stamp WCS (so a roll change between passes is taken out), then the small
offset left over is measured by cross-correlation and removed per SCA pair
(`--register`).
"""
from __future__ import annotations

import argparse
import glob
import os
import sys
from typing import Optional

import numpy as np

from roman_zoo_stamps import read_zoo_stamps_fits
import roman_cmdlog


_DEFAULT_NEXUS = os.environ.get('ROMAN_PHOT_OUTPUT_ROOT')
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
    has_xy = 'x' in cat.colnames and 'y' in cat.colnames
    out = []
    for row in cat:
        out.append(_tile_wcs(row['crval1'], row['crval2'],
                              row['cd11'], row['cd12'],
                              row['cd21'], row['cd22'], stamp_hw,
                              x=row['x'] if has_xy else None,
                              y=row['y'] if has_xy else None))
    return out


def _tile_wcs(crval1, crval2, cd11, cd12, cd21, cd22, stamp_hw, x=None, y=None):
    """Local tangent-plane WCS for a stamp of half-width `stamp_hw`.
    CRVAL is the sky position of the source centroid (x, y); the stamp was
    cut around the nearest pixel (round(x), round(y)), so the centroid sits
    at stamp pixel hw + (x - round(x)), not at the stamp center. Ignoring
    that puts each stamp's WCS up to 0.5 px off, differently per exposure.
    Returns astropy.wcs.WCS or None if any input is non-finite."""
    from astropy.wcs import WCS
    vals = (crval1, crval2, cd11, cd12, cd21, cd22)
    if any((v is None) or (not np.isfinite(v)) for v in vals):
        return None
    fx = float(x) - round(float(x)) if x is not None and np.isfinite(x) else 0.0
    fy = float(y) - round(float(y)) if y is not None and np.isfinite(y) else 0.0
    w = WCS(naxis=2)
    w.wcs.ctype = ['RA---TAN', 'DEC--TAN']
    w.wcs.crval = [float(crval1), float(crval2)]
    w.wcs.crpix = [stamp_hw + 1 + fx, stamp_hw + 1 + fy]   # 1-based
    w.wcs.cd = [[float(cd11), float(cd12)],
                [float(cd21), float(cd22)]]
    return w


def _roll_deg(wcs) -> float:
    """Detector +y position angle (deg E of N) of a stamp WCS."""
    cd = wcs.wcs.cd
    return float(np.degrees(np.arctan2(cd[0, 1], cd[1, 1])))


def _reproject_onto(src_tile, src_wcs, dst_wcs, out_shape, shift=(0.0, 0.0)):
    """Reproject `src_tile` from `src_wcs` onto the `dst_wcs` grid.

    Bicubic: the PSF is barely Nyquist-sampled, and bilinear smooths the
    reprojected tile but not the one it is subtracted from, which leaves a
    ring around every compact source. A bicubic spline turns the whole tile
    NaN if any input pixel is NaN, so NaNs (masked pixels, stamp edges) are
    filled with the sky for the interpolation and the pixels they touch are
    blanked again afterwards; the corners a roll rotates out of the source
    stamp come back NaN too. `shift` = (dy, dx) in destination pixels moves
    the result so out[p] = reprojected[p + shift]: the registration offset
    is folded into the one interpolation.
    Returns None if either WCS is missing or reprojection fails."""
    if src_wcs is None or dst_wcs is None:
        return None
    try:
        from reproject import reproject_interp
        if shift[0] or shift[1]:
            dst_wcs = dst_wcs.deepcopy()
            dst_wcs.wcs.crpix = dst_wcs.wcs.crpix - np.array([shift[1], shift[0]])
        src = np.asarray(src_tile, np.float64)
        bad = ~np.isfinite(src)
        if bad.all():
            return None
        if bad.any():
            src = np.where(bad, np.nanmedian(src), src)
        arr, _ = reproject_interp((src, src_wcs), dst_wcs, shape_out=out_shape,
                                   order='bicubic')
        if bad.any():
            spread, _ = reproject_interp((bad.astype(np.float64), src_wcs), dst_wcs,
                                         shape_out=out_shape, order='bilinear')
            arr[~(spread < 0.01)] = np.nan
        return arr.astype(np.float32)
    except Exception as exc:
        _log(f'reproject failed: {exc}')
        return None


def _sky_sub(v: np.ndarray) -> np.ndarray:
    """Subtract the median of the 3-px border (NaN-aware)."""
    border = np.concatenate([v[:3].ravel(), v[-3:].ravel(),
                              v[:, :3].ravel(), v[:, -3:].ravel()])
    border = border[np.isfinite(border)]
    return v - (np.median(border) if border.size else 0.0)


def _measure_shift(a: np.ndarray, b: np.ndarray, max_shift: float = 3.0):
    """Sub-pixel offset (dy, dx) of `a` relative to `b`: a[p] ≈ b[p - shift].
    Cross-correlates the sky-subtracted, centrally tapered tiles, searches
    only lags within `max_shift` (so a brighter neighbour can't win), and
    refines the peak with a parabola. None if degenerate or on the edge."""
    from scipy.signal import fftconvolve
    a = np.asarray(a, np.float64)
    b = np.asarray(b, np.float64)
    if a.shape != b.shape:
        return None
    ny, nx = a.shape
    yy, xx = np.mgrid[:ny, :nx]
    r = np.hypot(yy - (ny - 1) / 2, xx - (nx - 1) / 2)
    w = np.clip(1.0 - r / (0.45 * min(ny, nx)), 0.0, 1.0)
    a0 = np.nan_to_num(_sky_sub(a), nan=0.0) * w
    b0 = np.nan_to_num(_sky_sub(b), nan=0.0) * w
    if not (np.any(a0) and np.any(b0)):
        return None
    # Full correlation: zero lag sits exactly at (ny-1, nx-1), whatever the
    # tile parity; corr[(ny-1)+t] = sum_p a[p] b[p - t], peaks at t = shift.
    corr = fftconvolve(a0, b0[::-1, ::-1], mode='full')
    m = int(np.ceil(max_shift)) + 1
    win = corr[ny - 1 - m:ny + m, nx - 1 - m:nx + m]
    py, px = np.unravel_index(np.argmax(win), win.shape)
    if not (1 <= py <= win.shape[0] - 2 and 1 <= px <= win.shape[1] - 2):
        return None
    c0 = win[py, px]
    d2y = win[py + 1, px] - 2 * c0 + win[py - 1, px]
    d2x = win[py, px + 1] - 2 * c0 + win[py, px - 1]
    dy = 0.5 * (win[py - 1, px] - win[py + 1, px]) / d2y if d2y < 0 else 0.0
    dx = 0.5 * (win[py, px - 1] - win[py, px + 1]) / d2x if d2x < 0 else 0.0
    sy, sx = py - m + dy, px - m + dx
    if abs(sy) > max_shift or abs(sx) > max_shift or not np.isfinite(sy + sx):
        return None
    return float(sy), float(sx)


def _shift_tile(v: np.ndarray, shift) -> np.ndarray:
    """out[p] = v[p + shift] (cubic), NaNs kept as NaN. For tiles without WCS."""
    from scipy.ndimage import shift as ndshift
    finite = np.isfinite(v)
    out = ndshift(np.where(finite, v, 0.0), (-shift[0], -shift[1]), order=3,
                  mode='constant', cval=0.0)
    bad = ndshift((~finite).astype(float), (-shift[0], -shift[1]), order=1,
                  mode='constant', cval=1.0) > 0.01
    out[bad] = np.nan
    return out.astype(np.float32)


def _pooled_shifts(shifts, groups, min_n: int = 5):
    """Robust registration offset per slot: the median of the per-tile
    offsets over all slots in the same group (SCA pair), or over every slot
    if the group has fewer than `min_n` measurements. Per-tile offsets are
    noisy on faint sources and would absorb real changes (a transient or a
    moving object next to the galaxy); the WCS error they correct is smooth
    across an SCA."""
    ok = [k for k, s in enumerate(shifts) if s is not None]
    if not ok:
        return {}
    all_med = np.median(np.array([shifts[k] for k in ok]), axis=0)
    by_group: dict = {}
    for k in ok:
        by_group.setdefault(groups[k], []).append(shifts[k])
    med = {g: (np.median(np.array(v), axis=0) if len(v) >= min_n else all_med)
           for g, v in by_group.items()}
    return {k: tuple(med.get(groups[k], all_med)) for k in range(len(shifts))}


def _diff_tiles(tiles_a, tiles_b, wcses_a=None, wcses_b=None, groups=None,
                 register: str = 'sca', n_iter: int = 3):
    """Native-pixel differences a - b per slot, `a` put on `b`'s pixel grid.

    With WCS on both stamps, `a` is reprojected onto `b` (handles roll,
    offset and plate-scale changes); without, the tiles are assumed to share
    the detector orientation and only a shift is fixed. `register`:
    'sca' (default) measures the offset left after reprojection per tile and
    applies the median over the SCA pair, 'tile' applies each tile's own
    offset, 'none' trusts the WCS alone. The cross-correlation offset reads
    low on broad or elongated sources, but is unbiased at zero, so it is
    iterated (`n_iter` rounds): apply, re-measure what is left, add.
    Returns (diffs list with None for missing slots, stats dict)."""
    n = min(len(tiles_a), len(tiles_b))
    wcses_a = wcses_a if wcses_a is not None else [None] * n
    wcses_b = wcses_b if wcses_b is not None else [None] * n
    groups = groups if groups is not None else [0] * n
    slots = [k for k in range(n)
             if tiles_a[k] is not None and tiles_b[k] is not None]
    use_wcs = [k in slots and wcses_a[k] is not None and wcses_b[k] is not None
               for k in range(n)]

    first = {}
    for k in slots:
        ra = (_reproject_onto(tiles_a[k], wcses_a[k], wcses_b[k],
                              tiles_b[k].shape) if use_wcs[k] else None)
        if ra is None:
            use_wcs[k] = False
            ra = np.asarray(tiles_a[k], np.float32)
        first[k] = ra

    def _place(k, s):
        """`a` on `b`'s grid, moved by the registration offset `s`
        (folded into the one reprojection when there is a WCS)."""
        if not (s[0] or s[1]):
            return first[k]
        if use_wcs[k]:
            out = _reproject_onto(tiles_a[k], wcses_a[k], wcses_b[k],
                                  tiles_b[k].shape, shift=s)
            return out if out is not None else first[k]
        return _shift_tile(first[k], s)

    placed = dict(first)
    applied = {k: (0.0, 0.0) for k in slots}
    first_meas = []
    for it in range(n_iter if register != 'none' else 0):
        meas = [None] * n
        for k in slots:
            meas[k] = _measure_shift(placed[k], tiles_b[k])
        if it == 0:
            first_meas = [m for m in meas if m is not None]
        step = ({k: m for k, m in enumerate(meas) if m is not None}
                if register == 'tile' else _pooled_shifts(meas, groups))
        if not step:
            break
        for k in slots:
            d = step.get(k, (0.0, 0.0))
            applied[k] = (applied[k][0] + d[0], applied[k][1] + d[1])
            placed[k] = _place(k, applied[k])
        if max(np.hypot(*d) for d in step.values()) < 0.01:
            break

    diffs = [None] * n
    for k in slots:
        diffs[k] = (_sky_sub(placed[k]) - _sky_sub(np.asarray(tiles_b[k], np.float32))
                    ).astype(np.float32)

    rolls = [_roll_deg(wcses_a[k]) - _roll_deg(wcses_b[k])
             for k in range(n) if use_wcs[k]]
    tot = np.array([applied[k] for k in slots]).reshape(-1, 2)
    raw = np.array(first_meas).reshape(-1, 2)
    stats = dict(
        n=len(slots),
        reprojected=int(sum(use_wcs)),
        droll=float(np.median((np.array(rolls) + 180) % 360 - 180)) if rolls else float('nan'),
        shift_med=tuple(np.median(tot, axis=0)) if len(tot) else (np.nan, np.nan),
        shift_p95=float(np.percentile(np.hypot(*raw.T), 95)) if len(raw) else float('nan'),
    )
    return diffs, stats


def _resample_nan(v: np.ndarray, tile: int) -> np.ndarray:
    """`_resample` that keeps NaN regions NaN (for difference tiles)."""
    finite = np.isfinite(v)
    if finite.all():
        return _resample(v, tile)
    out = _resample(np.where(finite, v, 0.0), tile)
    frac = _resample(finite.astype(np.float32), tile)
    out[frac < 0.5] = np.nan
    return out


def _render_diff_zoo(tiles_a, tiles_b, ref_cat, out_path, title, ncols, tile_px,
                      sigma_scale=5.0, register: str = 'sca',
                      wcses_a=None, wcses_b=None, groups=None):
    """Difference zoo: (tiles_a - tiles_b) per slot, `a` reprojected onto
    `b`'s pixels (see `_diff_tiles`), diverging colormap, symmetric around 0
    at ±sigma_scale × robust noise from the whole diff.
    Missing tile in either → NaN slot marked with X."""
    import matplotlib.pyplot as plt

    plt.rcParams['font.family'] = 'serif'
    n = min(len(tiles_a), len(tiles_b))
    nrows = int(np.ceil(n / ncols))
    canvas = np.full((nrows * tile_px, ncols * tile_px), np.nan, np.float32)
    native, stats = _diff_tiles(tiles_a, tiles_b, wcses_a, wcses_b, groups,
                                register=register)
    diffs = []
    for k in range(n):
        if native[k] is None:
            continue
        r, c = divmod(k, ncols)
        d = _resample_nan(native[k], tile_px)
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
    subtitle += f'; wcs-reprojected {stats["reprojected"]}/{stats["n"]}'
    if np.isfinite(stats['droll']):
        subtitle += f', Δroll {stats["droll"]:+.2f}°'
    if register != 'none' and np.isfinite(stats['shift_p95']):
        sy, sx = stats['shift_med']
        subtitle += (f'; registration offset median (dy,dx)=({sy:+.2f},{sx:+.2f}) px '
                     f'(per-tile |Δ| p95 {stats["shift_p95"]:.2f}), register={register}')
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

    # Grid: match the PNG layout — brightest at top-left, origin=lower in a FITS viewer.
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
                   help='roman-phot output_root: the folder holding {program:05d}/. '
                        'Default: $ROMAN_PHOT_OUTPUT_ROOT.')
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
                   help='roman-ext-vet CSV used to mark flagged tiles (D/P/S/T). '
                        '"auto" looks in analysis/ext_vet/; "none" turns it off.')
    p.add_argument('--drop-artifacts', action='store_true',
                   help='Leave anchors that roman-ext-vet flags (detector, '
                        'persistence, screened, transient) out of the reference set.')
    p.add_argument('--save-fits', action='store_true',
                   help='Also write per-exposure aligned FITS (FITS cube + '
                        'GRID image). Off by default; PNG is always written.')
    p.add_argument('--register', choices=('sca', 'tile', 'none'), default='sca',
                   help='Difference zoos: after reprojecting onto the earlier '
                        'exposure\'s pixels, remove the leftover offset '
                        'measured by cross-correlation — the median over each '
                        'SCA pair (sca, default), per tile (tile), or not at '
                        'all (none: trust the WCS).')
    p.add_argument('--no-register', dest='register', action='store_const',
                   const='none', help='Same as --register none.')
    return p


@roman_cmdlog.logged('roman-zoo-align')
def main(argv=None):
    parser = _build_parser()
    args = parser.parse_args(argv)
    if not args.nexus_dir:
        parser.error('give --nexus-dir (the roman-phot output root) or set '
                     '$ROMAN_PHOT_OUTPUT_ROOT')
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
        # repeats after the loop. Each entry: (label, filter, tiles, wcses, scas).
        aligned: list[tuple[str, str, list, list, list]] = []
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
                scas = [int(v) for v in ref_cat['sca']]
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
                sca_col = np.asarray(cat['sca']).astype(int)
                scas = [int(sca_col[j]) if j >= 0 else -1 for j in idx]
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
            aligned.append((label, filt, tiles, wcses, scas))

        # Difference zoos: group by filter, subtract each later exposure
        # from the earliest in that filter.
        by_filter: dict[str, list[tuple[str, list, list, list]]] = {}
        for label, filt, tiles, wcses, scas in aligned:
            by_filter.setdefault(filt, []).append((label, tiles, wcses, scas))
        for filt, group in by_filter.items():
            if len(group) < 2:
                continue
            os.makedirs(diff_dir, exist_ok=True)
            base_label, base_tiles, base_wcses, base_scas = group[0]
            for tgt_label, tgt_tiles, tgt_wcses, tgt_scas in group[1:]:
                out_name = f'{filt}_{tgt_label}_minus_{base_label}.png'
                out_path = os.path.join(diff_dir, out_name)
                title = (f'{field_tag} {filt} — {tgt_label} minus {base_label}')
                _render_diff_zoo(tgt_tiles, base_tiles, ref_cat, out_path,
                                  title=title, ncols=ncols_eff,
                                  tile_px=args.tile,
                                  register=args.register,
                                  wcses_a=tgt_wcses, wcses_b=base_wcses,
                                  groups=list(zip(tgt_scas, base_scas)))
    return 0


if __name__ == '__main__':
    sys.exit(main())
