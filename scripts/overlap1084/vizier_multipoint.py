"""For each survey catalog: fraction of 9 sample points (inside the >=2-filter 1084 area) with rows within 3 arcmin. CfA VizieR mirror."""
import numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
from astroquery.vizier import Vizier
from astropy.coordinates import SkyCoord
import astropy.units as u
D = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/analysis/overlap/'
c = pd.read_csv(D + 'filter_coverage_cells.csv'); c = c[c.n >= 2]
rng = np.random.default_rng(1); pts = c.iloc[rng.choice(len(c), 9, replace=False)]
P = SkyCoord(pts.ra.values, pts.dec.values, unit='deg')
cats = {'SDSS DR16': 'V/154/sdss16', 'GALEX GR6/7 AIS': 'II/335/galex_ais', 'LoTSS DR2': 'J/A+A/659/A1/catalog',
        'PS1 DR1': 'II/349/ps1', 'unWISE': 'II/363/unwise', '2MASS': 'II/246/out', 'LAMOST DR5': 'V/164/dr5',
        'NVSS': 'VIII/65/nvss', 'ROSAT 2RXS': 'J/A+A/588/A103/cat2rxs', 'XMM 4XMM-DR13': 'IX/69/xmm4d13s',
        'Chandra CSC2.1': 'IX/70/csc21mas', 'Swift 2SXPS': 'IX/58/2sxps', 'Gaia DR3': 'I/355/gaiadr3',
        'SkyMapper': 'II/379/smssdr4', 'UKIDSS/UHS J': 'II/319/las9', 'Legacy DR9 north (via VizieR?)': 'VII/292/north'}
v = Vizier(row_limit=50, timeout=60); v.VIZIER_SERVER = 'vizier.cfa.harvard.edu'
rows = []
for name, cat in cats.items():
    hits = 0; err = None
    for p in P:
        try:
            r = v.query_region(p, radius=3*u.arcmin, catalog=cat); hits += int(len(r) > 0 and len(r[0]) > 0)
        except Exception as e: err = type(e).__name__
    rows.append((name, cat, hits, err)); print(f'{name:30s} {cat:26s} {hits}/9 {err or ""}', flush=True)
pd.DataFrame(rows, columns=['survey', 'catalog', 'hits_of_9', 'error']).to_csv(D + 'vizier_multipoint.csv', index=False)
