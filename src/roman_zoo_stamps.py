"""Zoo-stamp FITS writer + reader.

For each exposure, roman-phot writes `{exp_label}_zoo_stamps.fits` — a small
MEF that lets us:

  * Blink extended-source zoos across exposures in a FITS viewer (open the
    GRID HDU from each exposure in tiled frames — same grid position = same object).
  * Rebuild aligned zoos offline without re-streaming from MAST.

Layout
------
PRIMARY   header-only. NAXIS=0. Records EXPLABEL, FILTER, MJDSTART, NSRC,
          STAMPHW (stamp half-width in native px), GRIDCOL (ncols in GRID).
CATALOG   BinTable, one row per extended source (brightest first by mag_ab):
          id, ra, dec, mag_ab, sca, x, y, flux_kron, semimajor, semiminor,
          orientation, ext_score, ext_flag, grid_row, grid_col.
STAMPS    3D image cube (N, H, H), native detector pixels. Same order as
          CATALOG rows. `H = 2*STAMPHW + 1`.
GRID      2D image, native pixels, laid out ncols wide × ceil(N/ncols) tall,
          brightest at top-left, in row-major order. This is what a blink comparison wants:
          open the GRID HDU of exposure A and exposure B in matched frames,
          blink — tile (r,c) is the same source in both.
"""
from __future__ import annotations

import os
import sys
from typing import Optional

import numpy as np


_DEFAULT_STAMP_HW = 32     # native px half-width → 65×65 stamps
_DEFAULT_GRID_NCOLS = 40


def _log(msg):
    print(f'[roman_zoo_stamps] {msg}', file=sys.stderr)


def _cut_stamp(image: np.ndarray, x: float, y: float, hw: int) -> Optional[np.ndarray]:
    """Native-pixel stamp centered at (x,y), NaN-padded at edges. None if
    fully off the SCA."""
    ny, nx = image.shape
    xi, yi = int(round(x)), int(round(y))
    if xi + hw < 0 or xi - hw >= nx or yi + hw < 0 or yi - hw >= ny:
        return None
    H = 2 * hw + 1
    st = np.full((H, H), np.nan, np.float32)
    y0 = max(yi - hw, 0); y1 = min(yi + hw + 1, ny)
    x0 = max(xi - hw, 0); x1 = min(xi + hw + 1, nx)
    st[y0 - (yi - hw):y1 - (yi - hw),
       x0 - (xi - hw):x1 - (xi - hw)] = image[y0:y1, x0:x1]
    return st


def _local_linear_wcs(wcs_obj, x: float, y: float):
    """Evaluate a linear tangent-plane WCS at (x, y) matching the full SIP
    WCS locally. Returns (crval1, crval2, cd11, cd12, cd21, cd22). The CRPIX
    stays at the source pixel by convention — the caller sets CRPIX = (x, y).
    For 65-px stamps at 0.11″/px, this drops <0.05 px of SIP distortion
    across the stamp — enough for image differencing."""
    if wcs_obj is None:
        return (np.nan,) * 6
    try:
        # RA, Dec at (x, y). Use SIP-aware WCS so we anchor at the true sky
        # position, then read the local Jacobian.
        sky = wcs_obj.pixel_to_world(x, y)
        ra0 = float(sky.ra.deg); dec0 = float(sky.dec.deg)
        # Finite-difference the Jacobian at the source pixel (1-px step).
        s_xp = wcs_obj.pixel_to_world(x + 1, y)
        s_yp = wcs_obj.pixel_to_world(x, y + 1)
        # ΔRA scaled by cos(Dec) so units are consistent (degrees on sky).
        # Wrap ΔRA into ±180° so a source near RA = 0/360 gets a sane CD.
        cosd = np.cos(np.deg2rad(dec0))
        cd11 = ((float(s_xp.ra.deg) - ra0 + 180) % 360 - 180) * cosd
        cd21 = float(s_xp.dec.deg) - dec0
        cd12 = ((float(s_yp.ra.deg) - ra0 + 180) % 360 - 180) * cosd
        cd22 = float(s_yp.dec.deg) - dec0
        return ra0, dec0, cd11, cd12, cd21, cd22
    except Exception:
        return (np.nan,) * 6


def _collect_sources(results, include_flagged: bool):
    """Flatten per-SCA extended catalogs into one list, sorted brightest
    first by mag_ab (kron flux breaks ties). Returns a list of dicts."""
    from astropy.wcs import WCS
    # Build one WCS object per SCA once; reuse for every source on that SCA.
    wcs_by_sca = {}
    for r in results:
        wh = r.get('wcs_hdr')
        try:
            wcs_by_sca[int(r['sca'])] = WCS(wh) if wh is not None else None
        except Exception:
            wcs_by_sca[int(r['sca'])] = None
    rows = []
    for r in results:
        img = r.get('full_image')
        ext = r.get('ext_table')
        if img is None or ext is None or len(ext) == 0:
            continue
        cols = ext.colnames
        n = len(ext)
        mag = (np.asarray(ext['mag_ab'], float) if 'mag_ab' in cols
               else np.full(n, np.nan))
        flux = (np.asarray(ext['kron_flux'], float) if 'kron_flux' in cols
                else np.full(n, np.nan))
        a = np.asarray(ext['semimajor_axis'], float) if 'semimajor_axis' in cols else np.full(n, np.nan)
        b = np.asarray(ext['semiminor_axis'], float) if 'semiminor_axis' in cols else np.full(n, np.nan)
        th = np.asarray(ext['orientation'], float) if 'orientation' in cols else np.full(n, np.nan)
        score = np.asarray(ext['ext_score'], float) if 'ext_score' in cols else np.full(n, np.nan)
        ra = np.asarray(ext['ra'], float) if 'ra' in cols else np.full(n, np.nan)
        dec = np.asarray(ext['dec'], float) if 'dec' in cols else np.full(n, np.nan)
        xs = np.asarray(ext['x_centroid'], float)
        ys = np.asarray(ext['y_centroid'], float)
        flags = (np.asarray(ext['ext_flag']).astype(str) if 'ext_flag' in cols
                 else np.array([''] * n))
        wcs_obj = wcs_by_sca.get(int(r['sca']))
        for i in range(n):
            if not (np.isfinite(xs[i]) and np.isfinite(ys[i])):
                continue
            if not include_flagged and flags[i] in ('edge', 'multi', 'fragment', 'on_spike'):
                continue
            crval1, crval2, cd11, cd12, cd21, cd22 = _local_linear_wcs(
                wcs_obj, xs[i], ys[i])
            rows.append(dict(
                sca=int(r['sca']), x=float(xs[i]), y=float(ys[i]),
                ra=float(ra[i]), dec=float(dec[i]),
                mag=float(mag[i]), flux=float(flux[i]),
                a=float(a[i]), b=float(b[i]), theta=float(th[i]),
                score=float(score[i]), flag=str(flags[i]),
                crval1=crval1, crval2=crval2,
                cd11=cd11, cd12=cd12, cd21=cd21, cd22=cd22,
                _img=img,   # kept for stamp cutting; stripped before return
            ))
    rows.sort(key=lambda d: (
        d['mag'] if np.isfinite(d['mag']) else np.inf,
        -d['flux'] if np.isfinite(d['flux']) else np.inf))
    return rows


def stretch_peak(v: np.ndarray) -> float:
    """Top of a zoo tile's stretch, from a native-pixel stamp: the brightest
    3x3 median in the central half. The old top (the tile's 99.7th
    percentile) let one hot pixel, cosmic ray or bright neighbour near the
    edge set it, and the source itself then looked like an empty tile."""
    from scipy.ndimage import median_filter
    finite = np.isfinite(v)
    if not finite.any():
        return float('nan')
    q = v.shape[0] // 4, v.shape[1] // 4
    med = median_filter(np.where(finite, v, np.nanmedian(v)), size=3)
    return float(np.max(med[q[0]:v.shape[0] - q[0], q[1]:v.shape[1] - q[1]]))


def _stretch_tile(v: np.ndarray) -> np.ndarray:
    """Per-tile asinh stretch matching make_extended_zoo_png. For the GRID
    image so a FITS viewer shows the same-looking mosaic as the PNG."""
    finite = np.isfinite(v)
    if not finite.any():
        return np.zeros_like(v, dtype=np.float32)
    border = np.concatenate([v[:3].ravel(), v[-3:].ravel(),
                              v[:, :3].ravel(), v[:, -3:].ravel()])
    sky = np.nanmedian(border)
    noise = 1.4826 * np.nanmedian(np.abs(border - sky)) or 1e-6
    hi = stretch_peak(v) - sky
    w = (v - sky) / max(hi, 5 * noise)
    w = np.arcsinh(10 * np.clip(w, -0.05, 1.0)) / np.arcsinh(10)
    return w.astype(np.float32)


def _build_grid(stamps: np.ndarray, ncols: int, stretch: bool = True) -> np.ndarray:
    """Lay stamps out in row-major order, ncols wide. Optionally per-tile
    stretch so a FITS viewer renders like the zoo PNG."""
    n = len(stamps)
    if n == 0:
        return np.zeros((1, 1), np.float32)
    H = stamps.shape[1]
    nrows = int(np.ceil(n / ncols))
    canvas = np.full((nrows * H, ncols * H), np.nan, np.float32)
    for k in range(n):
        r, c = divmod(k, ncols)
        tile = stamps[k].astype(np.float32)
        if stretch:
            tile = _stretch_tile(tile)
        # Row 0 (brightest) at the top so a viewer with origin=lower shows the
        # same layout as the PNG (which also flips r).
        canvas[(nrows - 1 - r) * H:(nrows - r) * H, c * H:(c + 1) * H] = tile
    return canvas


def write_zoo_stamps_fits(results, out_path: str, *,
                           exp_label: str, filter_name: str = 'UNKNOWN',
                           mjd_start: Optional[float] = None,
                           stamp_hw: int = _DEFAULT_STAMP_HW,
                           grid_ncols: int = _DEFAULT_GRID_NCOLS,
                           include_flagged: bool = False,
                           max_sources: Optional[int] = None,
                           quiet: bool = False) -> Optional[str]:
    """Write `{exp_label}_zoo_stamps.fits`. Returns the path, or None if no
    sources qualified. `results` is roman-phot's per-SCA results list."""
    from astropy.io import fits
    from astropy.table import Table

    rows = _collect_sources(results, include_flagged=include_flagged)
    if not rows:
        if not quiet:
            _log(f'{exp_label}: no extended sources — skipping stamp FITS')
        return None
    if max_sources and len(rows) > max_sources:
        rows = rows[:max_sources]

    H = 2 * stamp_hw + 1
    stamps = np.full((len(rows), H, H), np.nan, np.float32)
    for k, r in enumerate(rows):
        st = _cut_stamp(r['_img'], r['x'], r['y'], stamp_hw)
        if st is not None:
            stamps[k] = st
    # Free image refs before writing (large arrays).
    for r in rows:
        r.pop('_img', None)

    ncols = min(grid_ncols, len(rows))
    grid = _build_grid(stamps, ncols=ncols, stretch=True)

    ids = np.arange(1, len(rows) + 1, dtype=np.int32)
    grid_row = np.array([k // ncols for k in range(len(rows))], np.int32)
    grid_col = np.array([k %  ncols for k in range(len(rows))], np.int32)
    tbl = Table({
        'id':          ids,
        'ra':          np.array([r['ra'] for r in rows], np.float64),
        'dec':         np.array([r['dec'] for r in rows], np.float64),
        'mag_ab':      np.array([r['mag'] for r in rows], np.float64),
        'kron_flux':   np.array([r['flux'] for r in rows], np.float64),
        'sca':         np.array([r['sca'] for r in rows], np.int32),
        'x':           np.array([r['x'] for r in rows], np.float64),
        'y':           np.array([r['y'] for r in rows], np.float64),
        'semimajor':   np.array([r['a'] for r in rows], np.float64),
        'semiminor':   np.array([r['b'] for r in rows], np.float64),
        'orientation': np.array([r['theta'] for r in rows], np.float64),
        'ext_score':   np.array([r['score'] for r in rows], np.float64),
        'ext_flag':    np.array([r['flag'] for r in rows]),
        # Local linear WCS at the source pixel — enough to reproject a 65-px
        # stamp onto another exposure's grid (SIP contribution is <0.05 px
        # across the stamp). CRPIX is the source pixel; store x,y for that.
        'crval1':      np.array([r['crval1'] for r in rows], np.float64),
        'crval2':      np.array([r['crval2'] for r in rows], np.float64),
        'cd11':        np.array([r['cd11']  for r in rows], np.float64),
        'cd12':        np.array([r['cd12']  for r in rows], np.float64),
        'cd21':        np.array([r['cd21']  for r in rows], np.float64),
        'cd22':        np.array([r['cd22']  for r in rows], np.float64),
        'grid_row':    grid_row,
        'grid_col':    grid_col,
    })

    primary = fits.PrimaryHDU()
    primary.header['EXPLABEL'] = (exp_label, 'roman-phot exposure label')
    primary.header['FILTER']   = (filter_name, 'optical element')
    if mjd_start is not None:
        primary.header['MJDSTART'] = (float(mjd_start), 'exposure start (MJD)')
    primary.header['NSRC']    = (len(rows), 'number of extended sources stored')
    primary.header['STAMPHW'] = (stamp_hw, 'stamp half-width in native px')
    primary.header['GRIDCOL'] = (ncols, 'columns in the GRID image')

    cat_hdu = fits.BinTableHDU(data=tbl, name='CATALOG')
    stamps_hdu = fits.ImageHDU(data=stamps, name='STAMPS')
    stamps_hdu.header['BUNIT'] = ('native', 'per-SCA units at phot time')
    grid_hdu = fits.ImageHDU(data=grid, name='GRID')
    grid_hdu.header['COMMENT'] = 'Per-tile asinh-stretched, brightest at top-left.'

    fits.HDUList([primary, cat_hdu, stamps_hdu, grid_hdu]).writeto(
        out_path, overwrite=True)
    if not quiet:
        _log(f'wrote {out_path}  ({len(rows)} sources, grid {grid.shape[1]}×{grid.shape[0]})')
    return out_path


def read_zoo_stamps_fits(path: str, *, indices=None, load_stamps: bool = True):
    """Return (catalog Table, stamps ndarray, header dict). GRID is never
    returned — the aligned-zoo tool rebuilds a fresh grid after crossmatching.

    Parameters
    ----------
    indices : array-like of int, optional
        If given, only these stamp rows are loaded (returned in the same
        order). Cuts memory for large catalogs — the on-disk STAMPS cube can
        be hundreds of MB.
    load_stamps : bool
        If False, skip STAMPS entirely and return None. Used for the
        catalog-only crossmatch pass.
    """
    from astropy.io import fits
    from astropy.table import Table
    with fits.open(path, memmap=True) as hdul:
        hdr = dict(hdul['PRIMARY'].header)
        cat = Table(hdul['CATALOG'].data)
        if not load_stamps:
            stamps = None
        elif indices is None:
            stamps = np.array(hdul['STAMPS'].data, dtype=np.float32)
        else:
            # np.take on the memmapped array pulls only the requested slices.
            stamps = np.asarray(
                hdul['STAMPS'].data[np.asarray(indices, int)],
                dtype=np.float32).copy()
    return cat, stamps, hdr
