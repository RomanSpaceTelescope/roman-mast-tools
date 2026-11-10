"""Where does the EP2-EP1 scatter come from? For one filter: EP2 exposure-to-exposure scatter (same pointing triplets)
vs single EP2 detection - EP1. Bright (17.5-20.5 mag) point detections, r > 2' from the M13 centre."""
import sys, numpy as np, pandas as pd
C, F = sys.argv[1], sys.argv[2]
d = pd.read_csv(f'{C}/01055_detections.csv', usecols=['roman_source_id', 'exp_label', 'filter', 'kind', 'ra', 'dec', 'mag_ab', 'mag_err', 'in_mean'])
d = d[(d['filter'] == F) & d.in_mean & (d.kind == 'point')]
r = 60 * np.hypot((d.ra - 250.4235) * np.cos(np.radians(36.4613)), d.dec - 36.4613)
d = d[(r > 2) & (d.mag_ab > 17.5) & (d.mag_ab < 20.5)]
d['ep'] = d.exp_label.str[6]; d['exp'] = d.exp_label.str[20:24].astype(int)
e1 = d[d.ep == '1'].groupby('roman_source_id').mag_ab.median()
e2 = d[d.ep == '2'].copy(); e2['m1'] = e2.roman_source_id.map(e1)
rob = lambda x: 1.4826 * np.median(np.abs(x - np.median(x)))
print(F, 'EP1 detections per source:', d[d.ep == '1'].groupby('roman_source_id').size().value_counts().to_dict())
for k, g in e2.groupby('exp'):
    v = (g.mag_ab - g.m1).dropna()
    print(f'exp {k:2d}: n {len(g)}  vs EP1 med {v.median():+.3f} rstd {rob(v):.3f}')
# EP2 exposure 1 vs 2 (same pointing)
p = e2.pivot_table(index='roman_source_id', columns='exp', values='mag_ab', aggfunc='first')
for a, b in ((1, 2), (2, 3), (1, 4)):
    if a in p and b in p:
        v = (p[a] - p[b]).dropna(); print(f'EP2 exp{a}-exp{b}: n {len(v)} med {v.median():+.3f} rstd {rob(v):.3f}')
