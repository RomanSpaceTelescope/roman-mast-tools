"""Apply calib/wfi_zp_correction (newest) to a roman-catalog CSV of one SCA.
*_mag columns += dmag, *_flux and *_flux_err columns *= k (per filter); errors in mag, nobs, chi2nu unchanged.
python -I apply_zp_correction.py CATALOG.csv OUT.csv SCA TABLE.ecsv
"""
import sys
import re
import pandas as pd
from astropy.table import Table

src, dst, sca, tab = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
t = Table.read(tab, format='ascii.ecsv')
t = t[t['sca'] == sca]
k = {r['filter'].lower(): (float(r['k']), float(r['dmag'])) for r in t}
print(k, flush=True)
first = True
for ch in pd.read_csv(src, chunksize=200000, float_precision='round_trip'):
    for c in ch.columns:
        m = re.match(r'(f\d{3})_', c)
        if not m or m.group(1) not in k:
            continue
        kk, dm = k[m.group(1)]
        if c.endswith('_mag'):
            ch[c] = ch[c] + dm
        elif c.endswith('_flux') or c.endswith('_flux_err'):
            ch[c] = ch[c] * kk
    ch.to_csv(dst, mode='w' if first else 'a', header=first, index=False)
    first = False
