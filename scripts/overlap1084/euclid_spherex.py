import warnings; warnings.filterwarnings('ignore')
from astropy.coordinates import SkyCoord; import astropy.units as u
from astroquery.ipac.irsa import Irsa
import pandas as pd, numpy as np
c = SkyCoord(264.175, 73.106, unit='deg')
for tab in ['euclid_dr1_mer_catalogue_wide_survey', 'euclid_dr1_mer_catalogue_deep_survey', 'euclid_q1_mer_catalogue']:
    try:
        t = Irsa.query_region(c, catalog=tab, spatial='Cone', radius=1.0*u.deg, columns='ra,dec')
        print(tab, len(t), (np.round([min(t['ra']), max(t['ra']), min(t['dec']), max(t['dec'])], 2) if len(t) else ''))
    except Exception as e: print(tab, 'ERROR', str(e)[:120])
try:
    t = Irsa.query_tap("SELECT TOP 5000 s_ra, s_dec, energy_bandpassname, t_min, obs_id FROM spherex.obscore WHERE CONTAINS(POINT('ICRS', s_ra, s_dec), CIRCLE('ICRS', 264.175, 73.106, 1.0)) = 1").to_table()
    print('SPHEREx obscore images within 1 deg:', len(t)); print(pd.Series(np.array(t['energy_bandpassname'])).value_counts().head(8))
    print('t_min range MJD', np.min(t['t_min']), np.max(t['t_min']))
except Exception as e: print('spherex ERROR', str(e)[:200])
try:
    from astroquery.ipac.ned import Ned
    t = Ned.query_region(SkyCoord(264.15, 72.53, unit='deg'), radius=3*u.arcmin)
    print(t[['Object Name', 'RA', 'DEC', 'Type', 'Redshift']][:40])
except Exception as e: print('NED ERROR', str(e)[:200])
