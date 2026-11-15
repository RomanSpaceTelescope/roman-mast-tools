# DIA (whole SCA) vs the aperture pass 1: collect candidates from the three searches the same way as pass 1,
# group within 12 px, and flag the groups with no pass-1 candidate or decontam variable within 12 px.
#   python dia/var/compare.py -> dia/var/ls_all.csv (merged), var2/candidates_pass2.csv, prints new ones
import glob
from pathlib import Path
import numpy as np, pandas as pd
from scipy.spatial import cKDTree

V2 = Path(__file__).resolve().parent; S = V2.parent.parent
D = S / 'dia/lc'
m = pd.read_csv(S / 'master_sca02.csv', usecols=['x_nat', 'y_nat', 'flux_nat', 'saturated'])
x, y = m.x_nat.values, m.y_nat.values

v = pd.read_csv(V2 / 'var_stats.csv')
v['score'] = v.std_obs / (1.25 * v.rms_exp / np.sqrt(72))
parts = sorted(glob.glob(str(V2 / 'ls_[0-9]*.csv')))
ls = pd.concat([pd.read_csv(p) for p in parts]).merge(v[['id', 'score']], on='id', how='left')
ls.to_csv(V2 / 'ls_all.csv', index=False)
alias = ((ls.period_h > 0.38) & (ls.period_h < 0.45)) | ((ls.period_h > 0.7) & (ls.period_h < 0.95))
rows = []
for r in v[v.score > 10].itertuples():
    rows.append(dict(id=r.id, source='var_score', value=r.score))
for r in ls[(ls.power > 0.3) & ~alias].itertuples():
    rows.append(dict(id=r.id, source='lomb_scargle', value=r.power, period_h=r.period_h, amp=r.amp_model))
dc = D / 'candidates_clean.csv'
if dc.exists():
    for r in pd.read_csv(dc).itertuples():
        rows.append(dict(id=r.id, source='dip_search', value=r.snr, depth=r.depth, t0_h=r.t0_h, dur_min=r.dur_min))
c = pd.DataFrame(rows)
c['x_nat'], c['y_nat'], c['flux_nat'] = x[c.id], y[c.id], m.flux_nat.values[c.id]
# group within 12 px; keep the strongest entry per source in each group
tree = cKDTree(c[['x_nat', 'y_nat']].values)
grp = -np.ones(len(c), int); g = 0
for i in range(len(c)):
    if grp[i] < 0:
        nb = [j for j in tree.query_ball_point(c[['x_nat', 'y_nat']].values[i], 12) if grp[j] < 0]
        grp[nb] = g; g += 1
c['group'] = grp
old = pd.read_csv(S / 'var/candidates_final.csv')
known = np.r_[old.id.values, np.load(S / 'phot/lc_r2.5_decontam/lightcurves.npz', allow_pickle=True)['variables']]
dk, _ = cKDTree(np.c_[x[known], y[known]]).query(c[['x_nat', 'y_nat']].values)
c['dist_pass1'] = dk
c['new'] = c.groupby('group').dist_pass1.transform('min') > 12
c['sources'] = c.groupby('group').source.transform(lambda s: '+'.join(sorted(set(s))))
c.sort_values(['new', 'group', 'value'], ascending=[False, True, False]).to_csv(V2 / 'candidates_pass2.csv', index=False)
reps = c.sort_values('value', ascending=False).drop_duplicates('group')
print(f'{len(c)} entries, {c.group.nunique()} groups; new groups: {reps.new.sum()}')
print('by source:', c.drop_duplicates(['group', 'source']).source.value_counts().to_dict())
pd.set_option('display.width', 250)
print(reps[reps.new].to_string(float_format='%.4g'))
# pass-1 candidates not found again
lost = [i for i in old.id if np.hypot(c.x_nat - x[i], c.y_nat - y[i]).min() > 12]
print('pass-1 candidates not recovered in pass 2:', lost)
