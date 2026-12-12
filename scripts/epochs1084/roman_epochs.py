"""Roman WFI imaging (MAST CAOM) over the PID 1084 footprint, with dates.
Per program x filter x epoch (night): overlap area with 1084 cells (>=1 filter), exposures, exposure time."""
import sys, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
from astroquery.mast import Observations
D = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/analysis/overlap/'
c = pd.read_csv(D + 'filter_coverage_cells.csv'); cells = set(zip(c.i, c.j)); s, dec0 = 0.04, 73.1
Observations.TIMEOUT = 600
if len(sys.argv) > 1 and sys.argv[1] == 'query':
    out = []
    # tile the box in RA (big CAOM box queries hang; see the overlap note)
    for r0 in np.arange(260.6, 267.8, 0.8):
        t = Observations.query_criteria(obs_collection='Roman', dataproduct_type='image',
                                        s_ra=[r0, r0 + 0.8], s_dec=[72.1, 74.1])
        print(r0, len(t), flush=True)
        if len(t): out.append(t[['obs_id', 'filters', 's_ra', 's_dec', 't_min', 't_max', 't_exptime', 'calib_level', 'proposal_id']].to_pandas())
    d = pd.concat(out).drop_duplicates('obs_id'); d.to_csv(D + 'roman_epochs_raw.csv', index=False)
d = pd.read_csv(D + 'roman_epochs_raw.csv')
d = d[d.obs_id.str.match(r'r\d{13}')].copy()
d['pid'] = d.obs_id.str[1:6].astype(int)
d['filt'] = d.filters.str.upper()
d = d[d['filt'].str.match(r'F\d{3}$')]
# one row per exposure x SCA; prefer L2
d = d.sort_values('calib_level').drop_duplicates(d.obs_id.name if False else 'obs_id', keep='last')
d['i'] = ((d.s_ra - 264) * np.cos(np.radians(dec0)) / s).round().astype(int); d['j'] = ((d.s_dec - dec0) / s).round().astype(int)
d['in1084'] = [(a, b) in cells for a, b in zip(d.i, d.j)]
d = d[d.in1084]
d['mjd_night'] = np.floor(d.t_min - 0.5).astype(int)   # group by date
# epochs: split a program/filter into groups separated by > 2 days
rows = []
for (p, f), g in d.groupby(['pid', 'filt']):
    g = g.sort_values('t_min'); ep = np.cumsum(np.r_[0, np.diff(g.t_min.values) > 2]); g = g.assign(ep=ep)
    for e, h in g.groupby('ep'):
        hc = set(zip(h.i, h.j))
        rows.append(dict(pid=p, filt=f, epoch=e + 1, mjd_start=h.t_min.min(), mjd_end=h.t_max.max(),
                         date=pd.Timestamp('1858-11-17') + pd.Timedelta(days=h.t_min.min()),
                         n_sca_images=len(h), n_exp=h.obs_id.str[:25].nunique(),
                         texp_med=h.t_exptime.median(), overlap_deg2=len(hc) * s**2))
e = pd.DataFrame(rows); e['date'] = e.date.dt.strftime('%Y-%m-%d')
e.to_csv(D + 'roman_epochs_1084.csv', index=False)
d.to_csv(D + 'roman_epochs_in1084.csv', index=False)
pd.set_option('display.width', 200); print(e.to_string(index=False))
