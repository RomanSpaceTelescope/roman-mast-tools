"""Cumulative integration-time (exposure-time) maps for the 1084 mosaics.

For each filter folder in MOSDIR:
  t(pixel) = Σ_exposures exptime_i over exposures that put a good pixel there.

Exact recipe:
  * NEXP plane of every tile (number of inputs contributing per mosaic pixel,
    masked pixels already excluded) -> block-mean on a BIN x BIN grid.
  * If all members share one exptime t0: t = t0 * NEXP.
  * Otherwise (F158: 189 x 294.11 s + 24 x 600.87 s): t = t0 * NEXP + (t1 - t0) * N_long,
    with N_long = count of long exposures covering the pixel, rasterised from the
    reference SCA footprint (mosaic_footprint.csv) translated by each long
    exposure's boresight offset (dx_arcsec east, dy_arcsec north; all long
    exposures have dPA <= 0.002 deg so a pure translation is exact to < 1 px).
    N_long is clipped to NEXP (bad pixels in long exposures).

Writes <OUT>/exptime_<label>_bin<BIN>.fits (seconds, with WCS), an all-filter
sum, and PNG figures.
Usage: python exptime_map.py MOSDIR OUTDIR [BIN]
"""
import glob
import os
import re
import sys

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
from matplotlib.path import Path

TILE = 4096


def mosaic_wcs(d):
    h = fits.getheader(glob.glob(d + '/*_bin1.fits')[0])
    return h, WCS(h)


def binned_nexp(d, ny, nx, B):
    out = np.zeros((ny // B + 1, nx // B + 1), np.float32)
    for t in sorted(glob.glob(d + '/tiles/*.fits')):
        with fits.open(t, memmap=True) as f:
            h = f[0].header
            x0, y0 = h['MOSX0'], h['MOSY0']
            n = f['NEXP'].data.astype(np.float32)
        hy, hx = n.shape
        n = n[: hy // B * B, : hx // B * B]
        b = n.reshape(hy // B, B, hx // B, B).mean(axis=(1, 3))
        out[y0 // B: y0 // B + b.shape[0], x0 // B: x0 // B + b.shape[1]] = b
    return out[: ny // B, : nx // B]


def long_count(d, w, shape, B, long_rows):
    """Number of long exposures covering each binned pixel (fractional at edges
    is ignored: sampled at the bin centre)."""
    fp = pd.read_csv(d + '/mosaic_footprint.csv')
    c = SkyCoord(fp.ra.mean() * u.deg, fp.dec.mean() * u.deg)
    cx, cy = w.world_to_pixel(c)
    yy, xx = np.mgrid[0:shape[0], 0:shape[1]]
    pts_x, pts_y = (xx + 0.5) * B - 0.5, (yy + 0.5) * B - 0.5
    N = np.zeros(shape, np.int16)
    for _, r in long_rows.iterrows():
        c2 = c.spherical_offsets_by(r.dx_arcsec * u.arcsec, r.dy_arcsec * u.arcsec)
        px, py = w.world_to_pixel(c2)
        sx, sy = px - cx, py - cy
        for sca, g in fp.groupby('sca'):
            vx, vy = g.x.values + sx, g.y.values + sy
            P = Path(np.c_[vx, vy])
            j0, j1 = int(max(vx.min() // B, 0)), int(min(vx.max() // B + 2, shape[1]))
            i0, i1 = int(max(vy.min() // B, 0)), int(min(vy.max() // B + 2, shape[0]))
            if j1 <= j0 or i1 <= i0:
                continue
            q = np.c_[pts_x[i0:i1, j0:j1].ravel(), pts_y[i0:i1, j0:j1].ravel()]
            N[i0:i1, j0:j1] += P.contains_points(q).reshape(i1 - i0, j1 - j0)
    return N


def main():
    mosdir, out = sys.argv[1], sys.argv[2]
    B = int(sys.argv[3]) if len(sys.argv) > 3 else 8
    os.makedirs(out, exist_ok=True)
    total, rows = None, []
    for d in sorted(glob.glob(mosdir + '/filter_*/')):
        d = d.rstrip('/')
        label = os.path.basename(d)
        h, w = mosaic_wcs(d)
        nx, ny = h['NAXIS1'], h['NAXIS2']
        m = pd.read_csv(d + '/mosaic_members.csv')
        nexp = binned_nexp(d, ny, nx, B)
        t_vals = np.sort(m.exptime.unique())
        t0 = t_vals[0]
        t = t0 * nexp
        note = f'{len(m)} x {t0:.2f} s'
        if len(t_vals) > 1:
            assert len(t_vals) == 2
            L = m[m.exptime == t_vals[1]]
            assert L.dpa_deg.abs().max() < 0.01, 'long exposures must share roll'
            NL = np.minimum(long_count(d, w, nexp.shape, B, L), nexp)
            t = t + (t_vals[1] - t0) * NL
            note = (f'{(m.exptime == t0).sum()} x {t0:.2f} s + '
                    f'{len(L)} x {t_vals[1]:.2f} s')
            fits.writeto(f'{out}/nlong_{label}_bin{B}.fits', NL.astype(np.float32),
                         w[::B, ::B].to_header(), overwrite=True)
        hb = w[::B, ::B].to_header()
        hb['BUNIT'] = 's'
        hb['FILTER'] = h.get('FILTER', label)
        hb['BINFAC'] = B
        hb['EXPNOTE'] = note
        fits.writeto(f'{out}/exptime_{label}_bin{B}.fits', t.astype(np.float32), hb,
                     overwrite=True)
        fits.writeto(f'{out}/nexp_{label}_bin{B}.fits', nexp, hb, overwrite=True)
        total = t.copy() if total is None else total + t
        cov = t > 0
        rows.append(dict(label=label, members=note, max_s=float(t.max()),
                         median_cov_s=float(np.median(t[cov])),
                         area_deg2=float(cov.sum() * (B * 0.11 / 3600) ** 2),
                         sum_area_s=float(t.sum())))
        print(rows[-1], flush=True)
    hb['FILTER'] = 'ALL'
    hb['EXPNOTE'] = 'sum over all filters'
    fits.writeto(f'{out}/exptime_all_filters_bin{B}.fits', total.astype(np.float32),
                 hb, overwrite=True)
    pd.DataFrame(rows).to_csv(f'{out}/exptime_summary.csv', index=False)


if __name__ == '__main__':
    main()
