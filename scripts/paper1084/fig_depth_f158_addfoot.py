"""Add footprint layers (any program/element) to the fig_depth_f158 layers .npz. Login node, seconds.

usage: python fig_depth_f158_addfoot.py LAYERS_NPZ NAME FOOTPRINT_CSV [--program P] [--element E]
  FOOTPRINT_CSV from prism_footprints.py (one row per exposure x SCA, s_region corners).
  Writes cov_<NAME> (union of the SCAs, closed over SCA gaps, 0..1), n_<NAME> (exposures per pixel),
  and meta_<NAME> (JSON: programs, exposures, pointings, exposure times, area, area on m5>=27.5, area inside F158).
Run again with the same NAME to replace the layer.
"""
import sys, json, argparse
import numpy as np, pandas as pd
from matplotlib.path import Path
from scipy.ndimage import gaussian_filter
from astropy.io import fits
from astropy.wcs import WCS

ap = argparse.ArgumentParser()
ap.add_argument('npz'); ap.add_argument('name'); ap.add_argument('csv')
ap.add_argument('--program', type=int); ap.add_argument('--element')
ap.add_argument('--times', help='CSV from roman-mast --csv, for exposure times and dates (optional)')
a = ap.parse_args()
Z = dict(np.load(a.npz))
w = WCS(fits.Header.fromstring(str(Z['wcs']))); ny, nx = Z['img'].shape
P = pd.read_csv(a.csv)
if a.program: P = P[P.program == a.program]
if a.element: P = P[P.element.str.upper() == a.element.upper()]
n = np.zeros((ny, nx), np.int16); on = []   # exposures that touch F158
for (vid, ex), g in P.groupby(['visit_id', 'exposure']):
    m = np.zeros((ny, nx), bool)
    for _, q in g.iterrows():
        vx, vy = w.wcs_world2pix([q[f'ra{i}'] for i in range(4)], [q[f'dec{i}'] for i in range(4)], 0)
        x0, x1 = max(int(vx.min()), 0), min(int(vx.max()) + 2, nx); y0, y1 = max(int(vy.min()), 0), min(int(vy.max()) + 2, ny)
        if x1 <= x0 or y1 <= y0: continue
        yy, xx = np.mgrid[y0:y1, x0:x1]
        m[y0:y1, x0:x1] |= Path(np.c_[vx, vy]).contains_points(np.c_[xx.ravel(), yy.ravel()]).reshape(yy.shape)
    if (m & (Z['cov_F158'] > 0.5)).any():
        n += m; on.append((str(vid).zfill(19), int(ex)))
cov = (gaussian_filter((n > 0) * 1., 10) > 0.5) * 1.   # σ = 10 bin-16 px, as the filters' gap closing in prep
px = abs(w.wcs.cdelt[0]) ** 2
meta = dict(programs=sorted(int(p) for p in P.program.unique()), elements=sorted(P.element.unique()),
            n_exposures=len(on), n_visits=len({v for v, _ in on}),
            area=float((cov > 0.5).sum() * px), area_f158=float(((cov > 0.5) & (Z['cov_F158'] > 0.5)).sum() * px),
            area_m275=float(((cov > 0.5) & (Z['depth'] >= 27.5)).sum() * px), max_exp_per_px=int(n.max()))
if a.times:
    T = pd.read_csv(a.times, dtype={'visit_id': str}); T['visit_id'] = T.visit_id.str.zfill(19)
    T = T[T.visit_id.isin({v for v, _ in on}) & (T.optical_element.str.upper().isin([e.upper() for e in meta['elements']]))]
    # the MAST list is authoritative for exposures per visit (footprint CSVs may hold one exposure per pointing)
    meta.update(n_exposures=len(T), n_visits=int(T.visit_id.nunique()), t_sum_s=float(T.exposure_time.sum()),t_exp=sorted(set(T.exposure_time.round(1))), dates=sorted(T.exposure_start_time.str[:10].unique()))
    meta['exp_per_visit'] = float(len(T) / max(T.visit_id.nunique(), 1))
Z[f'cov_{a.name}'] = cov.astype(np.float32); Z[f'n_{a.name}'] = n; Z[f'meta_{a.name}'] = json.dumps(meta)
np.savez_compressed(a.npz, **Z); print(a.name, json.dumps(meta))
