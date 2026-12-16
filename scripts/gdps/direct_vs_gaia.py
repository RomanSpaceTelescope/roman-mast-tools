#!/usr/bin/env python
"""Pointing error of a direct-image (filter) exposure: roman-phot detections vs Gaia, in detector pixels.

Uses the exposure folder's <label>_point_sources.csv (x, y, ra, dec of each detection, ra/dec from the L2 WCS
= the V1 pointing keywords) and the per-SCA Gaia ecsv. Gaia is moved to the exposure epoch with its proper motion.
Per SCA: match within 2", fit a local affine (ra,dec)->(x,y) to the detections, then dx,dy = measured - Gaia-predicted.
A pointing error shows as the same sky shift on every SCA. Usage: direct_vs_gaia.py EXPOSURE_DIR [snr_min] [gmax]
"""
import sys, glob, numpy as np, pandas as pd
from astropy.table import Table
from astropy.coordinates import SkyCoord
import astropy.units as u
D = sys.argv[1].rstrip('/'); snr0 = float(sys.argv[2]) if len(sys.argv) > 2 else 50; gmax = float(sys.argv[3]) if len(sys.argv) > 3 else 18
lab = D.split('/')[-1]
ps = pd.read_csv(f'{D}/{lab}_point_sources.csv'); ps = ps[ps.snr > snr0]
meta = pd.read_csv(f'{D}/{lab}_metadata.csv').iloc[0]; yr = 2026.0 + (pd.Timestamp(meta.exp_start).dayofyear - 1) / 365.25
out = []
for det in sorted(ps.detector.unique()):
    s = ps[ps.detector == det]; n = int(det[-2:])
    g = Table.read(f'{D}/{lab}_sca{n:02d}_gaia_dr3.ecsv'); g = g[(g['phot_g_mean_mag'] < gmax)]
    dt = yr - np.array(g['ref_epoch']); pmra = np.nan_to_num(np.array(g['pmra']), nan=0.0); pmde = np.nan_to_num(np.array(g['pmdec']), nan=0.0)
    gdec = np.array(g['dec']) + pmde * dt / 3.6e6; gra = np.array(g['ra']) + pmra * dt / 3.6e6 / np.cos(np.radians(gdec))
    c1 = SkyCoord(s.ra.values * u.deg, s.dec.values * u.deg); c2 = SkyCoord(gra * u.deg, gdec * u.deg)
    i, sep, _ = c1.match_to_catalog_sky(c2); ok = sep.arcsec < 2.0
    if ok.sum() < 8: continue
    m = s[ok]; gm = np.c_[gra[i[ok]], gdec[i[ok]]]
    cd = np.cos(np.radians(m.dec.values.mean()))
    A = np.c_[(m.ra.values - m.ra.values.mean()) * cd, m.dec.values - m.dec.values.mean(), np.ones(len(m))]
    cx, *_ = np.linalg.lstsq(A, m.x.values, rcond=None); cy, *_ = np.linalg.lstsq(A, m.y.values, rcond=None)
    B = np.c_[(gm[:, 0] - m.ra.values.mean()) * cd, gm[:, 1] - m.dec.values.mean(), np.ones(len(m))]
    dx = m.x.values - B @ cx; dy = m.y.values - B @ cy
    dra = (m.ra.values - gm[:, 0]) * cd * 3600; dde = (m.dec.values - gm[:, 1]) * 3600
    k = np.abs(dx - np.median(dx)) < 3 * 1.4826 * np.median(np.abs(dx - np.median(dx))) + 0.2
    out.append((n, len(m), np.median(dx[k]), np.median(dy[k]), np.median(dra[k]), np.median(dde[k]), np.std(dx[k]) / np.sqrt(k.sum())))
print(f'{lab} (epoch {yr:.3f}), snr>{snr0:.0f}, G<{gmax:g}: measured minus Gaia')
print(' SCA  n   dx[px]  dy[px]  dRA["]  dDec["]  err_x')
for r in out: print(' %3d %4d %7.2f %7.2f %7.2f %7.2f %6.2f' % r)
a = np.array(out); print(' median over SCAs: dx %.2f  dy %.2f  dRA %.2f"  dDec %.2f"' % tuple(np.median(a[:, [2, 3, 4, 5]], 0)))
