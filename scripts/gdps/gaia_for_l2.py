#!/usr/bin/env python
"""Gaia DR3 stars (G < gmax) in a 0.25 deg cone around each L2's centre (cone is wider than the SCA so traces entering from off-chip are kept).
Usage: gaia_for_l2.py OUTDIR gmax L2 [L2 ...] -> OUTDIR/<l2 stem>_gaia_dr3.ecsv"""
import sys, os, asdf, warnings; warnings.filterwarnings('ignore')
from astroquery.gaia import Gaia
out, gmax = sys.argv[1], float(sys.argv[2]); os.makedirs(out, exist_ok=True)
for f in sys.argv[3:]:
    with asdf.open(f) as a: w = a['roman']['meta']['wcs']; ra, dec = w(2044, 2044)
    q = (f"SELECT source_id, ra, dec, pmra, pmdec, ref_epoch, phot_g_mean_mag, bp_rp FROM gaiadr3.gaia_source "
         f"WHERE 1=CONTAINS(POINT(ra,dec), CIRCLE({ra},{dec},0.25)) AND phot_g_mean_mag < {gmax}")
    t = Gaia.launch_job_async(q).get_results(); p = f"{out}/{os.path.basename(f).replace('_cal.asdf','')}_gaia_dr3.ecsv"
    t.write(p, overwrite=True); print(p, len(t))
