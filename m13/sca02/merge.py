# Merge the 64 tile catalogs (tile.py) into one SCA02 master list: each source from the tile whose
# unpadded core holds it; near_saturated as in step3_mask.py (inside the radius where a saturated
# star's model halo > M13_MASK_T = 5 DN/s per drz px); iso = no master neighbour > 0.3x within 2 native px.
# Same columns as master_box_x2300-2812_y1800-2312.csv + id, tile, iso, local_nexp.
import os, sys, glob
from pathlib import Path
import numpy as np
from astropy.table import Table, vstack
from scipy.spatial import cKDTree

W = Path(__file__).resolve().parent
OUTP = Path('/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_timeseries_sca02')
UP, T = 4, float(os.environ.get('M13_MASK_T', 5))

files = sorted(glob.glob(str(W / 'tiles' / 'tile_*_*.csv')))
if len(files) < 64 and not os.environ.get('M13_PARTIAL'):
    sys.exit(f'only {len(files)} of 64 tiles finished; rerun the missing ones (tiles.sbatch --array=...)')
parts = []
for f in files:
    t = Table.read(f)
    if len(t) == 0:
        continue
    for c in ('saturated', 'in_core'):
        t[c] = np.array([str(v) == 'True' for v in t[c]])
    parts.append(t[t['in_core']])
m = vstack(parts)
m.remove_column('in_core')
# a star on a tile edge can land in both cores (positions differ by tile): keep one within 0.5 px
pairs = cKDTree(np.c_[m['x_nat'], m['y_nat']]).query_pairs(0.5, output_type='ndarray')
pairs = pairs[m['tile'][pairs[:, 0]] != m['tile'][pairs[:, 1]]]
drop = np.where(m['flux'][pairs[:, 0]] < m['flux'][pairs[:, 1]], pairs[:, 0], pairs[:, 1])
print(f'{len(pairs)} cross-tile duplicates removed')
m.remove_rows(np.unique(drop))
m['id'] = np.arange(len(m))
A = np.load(OUTP / 'psf_drz_full.npy').astype(np.float64)
n = A.shape[0]; c = n // 2
yy, xx = np.mgrid[:n, :n]; rr = np.hypot(xx - c, yy - c) / UP
rb = np.arange(0, c // UP + 1)
prof = np.array([A[(rr >= r) & (rr < r + 1)].mean() for r in rb])
sat = np.flatnonzero(m['saturated'])
R = np.array([rb[np.flatnonzero(prof * f > T)[-1]] + 1 if (prof * f > T).any() else 0 for f in m['flux'][sat]])
tr = cKDTree(np.c_[m['x_drz'], m['y_drz']])
near = np.zeros(len(m), bool)
for i, r in zip(sat, R):
    near[tr.query_ball_point((m['x_drz'][i], m['y_drz'][i]), r)] = True
near &= ~m['saturated']
m['near_saturated'] = near
tn = cKDTree(np.c_[m['x_nat'], m['y_nat']])
fl = np.asarray(m['flux_nat'], float)
iso = np.ones(len(m), bool)
for i, nb in enumerate(tn.query_ball_point(np.c_[m['x_nat'], m['y_nat']], 2.0)):
    iso[i] = not any(fl[j] > 0.3 * fl[i] for j in nb if j != i)
m['iso'] = iso
m.write(W / os.environ.get('M13_MASTER', 'master_sca02.csv'), overwrite=True)
clean = ~m['saturated'] & ~m['near_saturated']
print(f'{len(m)} sources from {len(parts)} tiles: {m["saturated"].sum()} saturated, {near.sum()} near_saturated, '
      f'{clean.sum()} clean, {(clean & iso & (fl > 200) & (fl < 5000)).sum()} clean+iso at 200-5000 DN/s')
