"""Exposure time that went into each cutout box (1084 F158 mosaic, 185 exposures).

Per exposure and SCA, fit a 2-D quadratic (x, y) -> tangent-plane (xi, eta) from the
roman-phot point_sources.csv stars (real WCS incl. roll), then test a grid of points in
each box: covered if the inverse-mapped pixel lies inside 0..4087. Sum exptime per point.
"""
import glob, numpy as np, pandas as pd
P = 's3-nexus/01084/mosaics_selfcal/filter_F158_n185/'
H = lambda h, m, s: 15 * (h + m / 60 + s / 3600)
D = lambda d, m, s: d + m / 60 + s / 3600
BOX = {'Cutout 1': (H(17, 40, 0.1), H(17, 40, 46.2), D(73, 5, 7), D(73, 8, 15)),
       'Cutout 2': (H(17, 33, 15.8), H(17, 34, 18.6), D(72, 57, 8), D(73, 0, 30))}
mem = pd.read_csv(P + 'mosaic_members.csv', dtype={'visit_id': str})
used = pd.read_csv(P + 'mosaic_inputs.csv', dtype={'visit_id': str})
used = set(zip(used.visit_id[used.used], used.exposure[used.used], used.in_sca[used.used]))


def tp(ra, dec, r0, d0):            # gnomonic projection about (r0, d0), degrees
    ra, dec, r0, d0 = map(np.radians, (ra, dec, r0, d0))
    c = np.sin(d0) * np.sin(dec) + np.cos(d0) * np.cos(dec) * np.cos(ra - r0)
    return (np.degrees(np.cos(dec) * np.sin(ra - r0) / c),
            np.degrees((np.cos(d0) * np.sin(dec) - np.sin(d0) * np.cos(dec) * np.cos(ra - r0)) / c))


def design(u, v):
    return np.c_[np.ones_like(u), u, v, u * u, u * v, v * v]


grids = {}
for k, (r0, r1, d0, d1) in BOX.items():
    rr, dd = np.meshgrid(np.linspace(r0, r1, 30), np.linspace(d0, d1, 30))
    grids[k] = (rr.ravel(), dd.ravel(), np.zeros(rr.size), np.zeros(rr.size))  # time, count
rc, dc = H(17, 37, 0), 73.0
rows = []
for _, m in mem.iterrows():
    f = glob.glob(f's3-nexus/01084/exposures/{m.visit_id}_{m.exposure:04d}_f158/*_point_sources.csv')
    if not f: print('missing', m.visit_id, m.exposure); continue
    s = pd.read_csv(f[0], usecols=['x', 'y', 'ra', 'dec', 'detector']).dropna()
    for det, g in s.groupby('detector'):
        sca = int(str(det).lower().replace('wfi', ''))
        if (m.visit_id, m.exposure, sca) not in used or len(g) < 30: continue
        xi, eta = tp(g.ra.values, g.dec.values, rc, dc)
        A = design(xi, eta)                       # sky -> pixel (inverse map, fit directly)
        cx = np.linalg.lstsq(A, g.x.values, rcond=None)[0]
        cy = np.linalg.lstsq(A, g.y.values, rcond=None)[0]
        res = np.hypot(A @ cx - g.x, A @ cy - g.y)
        for k, (r, d, t, n) in grids.items():
            B = design(*tp(r, d, rc, dc))
            x, y = B @ cx, B @ cy
            inside = (x > 0) & (x < 4087) & (y > 0) & (y < 4087)
            if inside.any():
                t[inside] += m.exptime; n[inside] += 1
                rows.append(dict(box=k, visit_id=m.visit_id, exposure=m.exposure, sca=sca,
                                 exptime=m.exptime, frac=inside.mean(), fit_rms_px=np.median(res)))
pd.DataFrame(rows).to_csv(P + 'cutout_exposures.csv', index=False)
for k, (r, d, t, n) in grids.items():
    print(f'{k}: mean time {t.mean():.0f} s = {t.mean()/3600:.2f} h '
          f'(min {t.min():.0f}, max {t.max():.0f}); mean NEXP {n.mean():.1f} '
          f'(min {n.min():.0f}, max {n.max():.0f})')
# cross-check: mosaic NEXP map (24x binned) at the same points
from astropy.io import fits; from astropy.wcs import WCS
nx = np.load(P + 'F158_nexp_bin24.npy')
w = WCS(fits.Header.fromstring(str(np.load(P + 'F158_figure_bin24.npz')['header'])))
for k, (r, d, t, n) in grids.items():
    X, Y = w.wcs_world2pix(r, d, 0)
    print(f'{k}: mosaic NEXP mean {nx[(Y/24).astype(int), (X/24).astype(int)].mean():.1f}')
