"""Local pixel scale (arcsec/px) at Vega's pixel, per exposure, along the
grating arm directions (0° = detector +x for B, 60° for A), from the MAST L2
source catalog of Vega's SCA: quadratic fit of the tangent-plane offsets
(ξ, η) vs (x, y), Jacobian at Vega's (x, y).  Usage: python platescale.py OUT_DIR"""
import os, sys, glob, json, numpy as np, pandas as pd
out = sys.argv[1]
EXP = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01085/exposures'
rows = []
for p in sorted(glob.glob(os.path.join(out, 'cache', '*.json'))):
    m = json.load(open(p)); vis, f, sca = m['visit'], m['filter'].lower(), m['sca']
    # roman-phot keeps the L4 catalogs in <exp>/l4/ (in <exp>/l2/ before issue #242)
    cat = [c for sub in ('l4', 'l2') for c in glob.glob(
        f'{EXP}/{vis}_0001_{f}/{sub}/r{vis}_0001_wfi{sca:02d}_{f}_cat.parquet')]
    if not cat:
        print('no catalog', vis); continue
    t = pd.read_parquet(cat[0], columns=['x_centroid', 'y_centroid', 'ra_centroid', 'dec_centroid'])
    t = t.dropna()
    x, y = t.x_centroid.values, t.y_centroid.values
    ra0, de0 = np.radians(np.median(t.ra_centroid)), np.radians(np.median(t.dec_centroid))
    ra, de = np.radians(t.ra_centroid.values), np.radians(t.dec_centroid.values)
    cosc = np.sin(de0) * np.sin(de) + np.cos(de0) * np.cos(de) * np.cos(ra - ra0)
    xi = np.cos(de) * np.sin(ra - ra0) / cosc * 206264.806
    eta = (np.cos(de0) * np.sin(de) - np.sin(de0) * np.cos(de) * np.cos(ra - ra0)) / cosc * 206264.806
    u, v = (x - 2044) / 2044, (y - 2044) / 2044
    A = np.c_[np.ones_like(u), u, v, u * u, u * v, v * v, u ** 3, u * u * v, u * v * v, v ** 3]
    cx, *_ = np.linalg.lstsq(A, xi, rcond=None); cy, *_ = np.linalg.lstsq(A, eta, rcond=None)
    rms = np.std(np.r_[xi - A @ cx, eta - A @ cy])
    u0, v0 = (m['x'] - 2044) / 2044, (m['y'] - 2044) / 2044
    dA_du = np.array([0, 1, 0, 2 * u0, v0, 0, 3 * u0 ** 2, 2 * u0 * v0, v0 ** 2, 0]) / 2044
    dA_dv = np.array([0, 0, 1, 0, u0, 2 * v0, 0, u0 ** 2, 2 * u0 * v0, 3 * v0 ** 2]) / 2044
    J = np.array([[dA_du @ cx, dA_dv @ cx], [dA_du @ cy, dA_dv @ cy]])   # arcsec per px
    row = {'visit': vis, 'filt': m['filter'].upper(), 'sca': sca, 'n_cat': len(t), 'fit_rms_arcsec': rms}
    row['area_arcsec2'] = float(abs(np.linalg.det(J)))
    row['x_vega'], row['y_vega'] = m['x'], m['y']
    for ang in (0, 60, 180, 240):
        d = np.array([np.cos(np.radians(ang)), np.sin(np.radians(ang))])
        row[f'scale_{ang}'] = float(np.linalg.norm(J @ d))
    rows.append(row)
pd.DataFrame(rows).to_csv(os.path.join(out, 'platescale.csv'), index=False)
print(pd.DataFrame(rows).groupby('sca')[['scale_0', 'scale_60', 'fit_rms_arcsec']].mean())
