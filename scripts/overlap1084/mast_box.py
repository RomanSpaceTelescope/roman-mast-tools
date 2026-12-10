"""MAST CAOM box query (1084 multi-filter bbox) per collection; keep rows whose centre lies in a >=2-filter cell."""
import numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
from astroquery.mast import Observations
D = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/analysis/overlap/'
c = pd.read_csv(D + 'filter_coverage_cells.csv'); good = set(zip(c.i[c.n >= 2], c.j[c.n >= 2]))
Observations.TIMEOUT = 240
rows = []
import sys
for col in sys.argv[1:]:
    try:
        t = Observations.query_criteria(obs_collection=col, s_ra=[261.0, 267.4], s_dec=[72.2, 73.9])
    except Exception as e:
        print(col, 'ERROR', type(e).__name__, flush=True); continue
    if len(t) == 0: print(col, 0, flush=True); continue
    d = t[['obs_collection', 'instrument_name', 'filters', 'target_name', 's_ra', 's_dec', 't_exptime', 'proposal_id', 'dataproduct_type', 'obs_id']].to_pandas()
    i = ((d.s_ra - 264) * np.cos(np.radians(73.1)) / 0.04).round().astype(int); j = ((d.s_dec - 73.1) / 0.04).round().astype(int)
    d['in_multifilter'] = [(a, b) in good for a, b in zip(i, j)]
    rows.append(d); dd = d[d.in_multifilter]
    print(col, len(d), 'rows,', len(dd), 'centred in >=2-filter area', flush=True)
    if col not in ('TESS',):
        print(dd.groupby(['instrument_name', 'proposal_id']).agg(n=('obs_id', 'size'), filt=('filters', lambda x: ','.join(sorted(set(map(str, x))))[:60]),
              texp_h=('t_exptime', lambda x: np.nansum(x) / 3600), tgt=('target_name', 'first')).to_string()[:3000], flush=True)
if rows: pd.concat(rows).to_csv(D + f'mast_box_{sys.argv[1]}.csv', index=False)
