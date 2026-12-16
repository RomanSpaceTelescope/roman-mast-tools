#!/usr/bin/env python
"""One Gaia DR3 query per exposure via the MAST catalog service (roman_phot.query_gaia_region):
G < gmax within RADIUS deg of WFI_CEN (target_ra/dec of the given L2). Usage: gaia_for_exposure.py OUT.ecsv gmax radius L2"""
import sys, asdf, warnings; warnings.filterwarnings('ignore')
import roman_phot
out, gmax, rad, l2 = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
with asdf.open(l2) as a: p = a['roman']['meta']['pointing']; ra, dec = p['target_ra'], p['target_dec']
t = roman_phot.query_gaia_region(ra, dec, rad, g_limit=gmax); t.write(out, overwrite=True); print(out, len(t), t.colnames)
