import sys, numpy as np, pandas as pd, json
from scipy.spatial import cKDTree
from astropy.wcs import WCS
O = sys.argv[1]
t = pd.read_csv(O + '/forced.csv', usecols=['x', 'y', 'flux'])
c = pd.read_csv('/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_ep2/catalog/01055_catalog.csv', usecols=['ra', 'dec', 'n_det'])
c = c[c.n_det >= 2].reset_index(drop=True)
idx = np.load(O + '/forced_index.npy')
old = pd.read_csv(sys.argv[2], usecols=['x', 'y', 'ra', 'dec', 'sca']); old = old[old.sca == 14]
# fit a linear map old ra/dec -> x,y to project catalog (no WCS file here)
A = np.c_[np.ones(len(old)), old.ra, old.dec, old.ra**2, old.dec**2, old.ra*old.dec, old.ra**3, old.dec**3, old.ra**2*old.dec, old.ra*old.dec**2]
cx = np.linalg.lstsq(A, old.x, rcond=None)[0]; cy = np.linalg.lstsq(A, old.y, rcond=None)[0]
r, d = c.ra.values[idx], c.dec.values[idx]
B = np.c_[np.ones(len(r)), r, d, r**2, d**2, r*d, r**3, d**3, r**2*d, r*d**2]
xi, yi = B @ cx, B @ cy
for off in (0, 1):
    dd, ii = cKDTree(np.c_[xi + off, yi + off]).query(np.c_[t.x, t.y])
    print('offset', off, 'dist pct', np.percentile(dd, [10, 50, 90, 99]).round(4))
dd, ii = cKDTree(np.c_[xi + 1, yi + 1]).query(np.c_[t.x, t.y])
print('frac within 0.01 px', (dd < 0.01).mean())
dd, ii = cKDTree(np.c_[xi, yi]).query(np.c_[t.x, t.y])
dx, dy = t.x.values - xi[ii], t.y.values - yi[ii]
print('dx pct', np.percentile(dx, [1, 10, 50, 90, 99]).round(3), 'dy pct', np.percentile(dy, [1, 10, 50, 90, 99]).round(3))
print('frac x out', np.histogram(t.x.values % 1, bins=10, range=(0, 1))[0])
print('frac x in ', np.histogram(xi % 1, bins=10, range=(0, 1))[0])
print('n in', len(xi), 'n out', len(t), 'unique ii', len(np.unique(ii)))
