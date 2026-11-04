"""Summary of the v3 CAR-94 closure runs (car94_flat_transfer.py, 18 SCAs x pass pairs):
the change of each LED flat's shape within an SCA (16 px superpixels, each map / its SCA
median) without and with the model's transfer, and the same on 1024 px cells (4 x 4 per
SCA), the scale of roman-trend's --cell 1024 rows, for comparison with the stars.

    python -I car94_closure.py CLOSURE_DIR [STAR_TREND_DIR]
"""
import glob
import json
import os
import sys

import h5py
import numpy as np
import pandas as pd

d = sys.argv[1]
rows = []
for f in sorted(glob.glob(os.path.join(d, 'SCA*_*_*', 'summary.json'))):
    s = json.load(open(f))
    with h5py.File(os.path.join(os.path.dirname(f), 'transfer.h5')) as h:
        ratio, resid, rep = h['ratio'][()], h['residual'][()], h['reportable'][()]
    n = ratio.shape[1]
    k = n // 4
    for j, (filt, b) in enumerate(s['bands'].items()):
        cell = {}
        for name, v in (('ratio', ratio[j]), ('resid', resid[j])):
            v = np.where(rep, v, np.nan)
            v = v / np.nanmedian(v)
            c = np.nanmedian(v.reshape(4, k, 4, k).transpose(0, 2, 1, 3).reshape(16, -1), axis=1)
            cell[name] = 100 * np.nanstd(c / np.nanmedian(c))
        rows.append(dict(sca=s['sca'], pair=f"{s['pass_a']}->{s['pass_b']}", filter=filt,
                         rms_without_pct=b['rms_without_ppm'] / 1e4, rms_with_pct=b['rms_with_ppm'] / 1e4,
                         slope=b['slope_measured_on_model'], corr=b['corr'],
                         cell_without_pct=cell['ratio'], cell_with_pct=cell['resid'],
                         extrapolated=bool(s['extrapolated'])))
t = pd.DataFrame(rows)
t.to_csv(os.path.join(d, 'closure.csv'), index=False)
g = t.groupby(['pair', 'filter'])[['rms_without_pct', 'rms_with_pct', 'cell_without_pct',
                                    'cell_with_pct', 'slope', 'corr']].median()
g.to_csv(os.path.join(d, 'closure_summary.csv'))
pd.set_option('display.width', 200)
print('median over 18 SCAs (16 px rms, 1024 px cell std; %):')
print(g.round(3).to_string())
