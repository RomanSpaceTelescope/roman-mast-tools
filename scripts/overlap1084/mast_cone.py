"""Cone-search MAST CAOM (all missions) around the 1084 PFAC deep field."""
import sys, numpy as np
from astroquery.mast import Observations
from astropy.coordinates import SkyCoord
import astropy.units as u
ra, dec, rad = 264.3505, 73.1844, float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
out = sys.argv[1]
t = Observations.query_region(SkyCoord(ra, dec, unit='deg'), radius=rad*u.deg)
keep = ['obs_collection','instrument_name','filters','target_name','s_ra','s_dec','t_exptime',
        't_min','dataproduct_type','proposal_id','calib_level','obs_id','s_region','intentType']
t = t[[c for c in keep if c in t.colnames]]
t.write(out, overwrite=True, format='ascii.ecsv')
c = SkyCoord(t['s_ra'], t['s_dec'], unit='deg').separation(SkyCoord(ra, dec, unit='deg')).deg
print(len(t), 'rows')
import collections
cnt = collections.Counter(zip(t['obs_collection'], t['instrument_name']))
for k, v in sorted(cnt.items(), key=lambda x: -x[1]):
    m = (t['obs_collection'] == k[0]) & (t['instrument_name'] == k[1])
    print(f'{k[0]:12s} {str(k[1])[:28]:28s} {v:6d}  min sep {c[m].min():.3f} deg  exptime sum {np.nansum(t["t_exptime"][m])/3600:.1f} h')
