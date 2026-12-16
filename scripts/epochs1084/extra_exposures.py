"""List every exposure from other Roman WFI programs that touches the 1084 footprint (candidates to add to the mosaic).
Per exposure: PID, group tag, filter, UT start, exposure time, number of SCAs that touch the footprint, overlap area.
usage: python scripts/epochs1084/extra_exposures.py   -> <root>/01084/analysis/overlap/extra_exposures_1084.csv"""
import numpy as np, pandas as pd
D = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/analysis/overlap/'
c = pd.read_csv(D + 'filter_coverage_cells.csv'); s, dec0 = 0.04, 73.1
cells = set(zip(c.i, c.j)); n1084 = dict(zip(zip(c.i, c.j), c.n)); cd = np.cos(np.radians(dec0)); off = np.arange(-1, 2)
d = pd.read_csv(D + 'roman_epochs_raw.csv'); d = d[d.obs_id.str.match(r'r\d{13}')].copy()
d['pid'] = d.obs_id.str[1:6].astype(int); d['filt'] = d.filters.str.upper(); d = d[d.filt.str.match(r'F\d{3}$') & (d.pid != 1084)]
d = d.sort_values('calib_level').drop_duplicates('obs_id', keep='last')
d['cells'] = [{(round((r-264)*cd/s)+a, round((q-dec0)/s)+b) for a in off for b in off} & cells for r, q in zip(d.s_ra, d.s_dec)]
d = d[d.cells.map(len) > 0]
d['exposure'] = d.obs_id.str.replace(r'_wfi\d+_.*', '', regex=True)
GRP = {1035: 'PFAC', 1036: 'PFAC', 1037: 'PFAC', 1031: 'PFAC?', 1033: 'SPEC', 1088: 'SPEC', 1028: 'FGS'}
rows = []
for (p, e, f), g in d.groupby(['pid', 'exposure', 'filt']):
    u = set().union(*g.cells)
    rows.append(dict(pid=p, group=GRP.get(p, '?'), exposure=e, filter=f,
        utc=(pd.Timestamp('1858-11-17') + pd.Timedelta(days=g.t_min.min())).strftime('%Y-%m-%d %H:%M'),
        mjd=round(g.t_min.min(), 4), t_exp_s=round(g.t_exptime.median(), 1), n_sca=len(g),
        overlap_deg2=round(len(u)*s**2, 3), n1084_filters_here=round(np.mean([n1084[k] for k in u]), 1),
        sca_ids=','.join(sorted(g.obs_id.str.extract(r'_wfi(\d+)_')[0]))))
x = pd.DataFrame(rows).sort_values(['mjd']); x.to_csv(D + 'extra_exposures_1084.csv', index=False)
print(len(x), 'exposures'); print(x.groupby(['pid', 'filter']).agg(n_exp=('exposure', 'size'), t_exp_s=('t_exp_s', 'median'), first=('utc', 'min'), last=('utc', 'max'), mean_sca=('n_sca', 'mean')).round(1).to_string())
