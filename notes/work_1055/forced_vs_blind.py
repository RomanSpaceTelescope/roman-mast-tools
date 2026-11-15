"""Forced part CSV vs the blind CrowdPhot point sources of the same exposure (stars with err < 0.02 in both, within 1 px).
python -I forced_vs_blind.py PART.csv"""
import sys, os
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
part = sys.argv[1]
exp = os.path.basename(part)[:-4]
E = f'/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/cmd_sca02/single_dumo/01055/exposures/{exp}/{exp}_point_sources.csv'
b = pd.read_csv(E, usecols=['x', 'y', 'mag_ab', 'mag_err'])
s = pd.read_csv(part)
print(f'{exp}: {s.flux.notna().sum()} of {len(s)} sources kept; targets measured {s[s.target.notna()].flux.notna().sum()}/{s.target.notna().sum()}')
s = s[s.flux.notna()]
d, j = cKDTree(b[['x', 'y']].values).query(s[['x', 'y']].values)
s = s.assign(d=d, bmag=b.mag_ab.values[j], berr=b.mag_err.values[j])
g = s[(s.mag_err < 0.02) & (s.berr < 0.02) & (d < 0.2)].copy()
g['dm'] = g.mag_raw - g.bmag
print('forced raw - blind (d < 0.2 px): n %d median %.4f rstd %.4f' % (len(g), g.dm.median(), 1.4826 * (g.dm - g.dm.median()).abs().median()))
print(g.groupby(pd.cut(g.bmag, [10, 16, 18, 19, 20, 21, 22]), observed=True).dm.agg(['count', 'median', 'std']).round(3).T)
