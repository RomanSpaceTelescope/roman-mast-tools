"""Retry of the euclid_spherex.py parts that failed in job 84057:
Euclid DR1 Wide MER in small cones at the 9 test points, NED/PSZ1 for the cluster."""
import warnings; warnings.filterwarnings('ignore')
import pandas as pd, astropy.units as u
from astropy.coordinates import SkyCoord
from astroquery.ipac.irsa import Irsa
D = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/analysis/overlap/'
pts = pd.read_csv(D + 'direct_checks.csv')[['ra', 'dec']].drop_duplicates()
for ra, dec in zip(pts.ra, pts.dec):
    try:
        n = len(Irsa.query_tap(f"SELECT TOP 10 ra FROM euclid_dr1_mer_catalogue_wide_survey WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.02))=1").to_table())
    except Exception as e: n = 'ERR ' + str(e)[:80]
    print(f'Euclid wide ({ra:.3f},{dec:.3f}): {n}', flush=True)
from astroquery.ipac.ned import Ned
for name in ['PSZ1 G103.50+31.36', 'PSZ2 G103.48+31.37']:
    try:
        t = Ned.query_object(name); print('NED', name, t.colnames); print(t.to_pandas().to_string())
    except Exception as e: print('NED', name, 'ERROR', str(e)[:200])
try:
    t = Ned.query_region(SkyCoord(264.15, 72.53, unit='deg'), radius=3*u.arcmin).to_pandas()
    zc = [c for c in t.columns if 'Redshift' in c][0]
    print(t[t[zc].notna()].sort_values(zc).head(40).to_string())
except Exception as e: print('NED region ERROR', str(e)[:200])
from astroquery.vizier import Vizier
for srv in ['vizier.cds.unistra.fr', 'vizier.cfa.harvard.edu']:
    Vizier.VIZIER_SERVER = srv
    try:
        r = Vizier(columns=['**'], row_limit=5).query_region(SkyCoord(264.15, 72.53, unit='deg'), radius=5*u.arcmin, catalog=['J/A+A/571/A29', 'J/A+A/594/A27'])
        for t in r: print(srv, t.meta.get('name'), t.to_pandas().iloc[:, :25].to_string())
        break
    except Exception as e: print(srv, 'ERROR', str(e)[:120])
