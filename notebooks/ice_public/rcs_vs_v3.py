#!/usr/bin/env python
"""How well does a release's own LED band response reproduce the RCS digests?
(Sets the RCS error for a stars + RCS joint fit of the reflectance mode amplitudes.)

Per SCA: led_band_response on an 8 x 8 superpixel sample at every digest epoch inside
the model's range, median over the sample, vs the digest's LED{k} columns in three
forms (raw, _tgcorr, _tgcorr / side_bridge). Both normalised to the first epoch.

    python -I rcs_vs_v3.py DIGEST_DIR VERSION OUT_DIR
"""
import os
import sys

import numpy as np
import pandas as pd
from astropy.table import Table

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import roman_ice_public as rip      # noqa: E402

dig, version, out = sys.argv[1:4]
os.makedirs(out, exist_ok=True)
m, core, man = rip.load_release(version)
last = np.datetime64(man['last_epoch_utc'][:19])
g = ((np.arange(8) + 0.5) * 4096 / 8).astype(int)
gx, gy = [v.ravel() for v in np.meshgrid(g, g)]
rows = []
for sca in range(1, 19):
    t = Table.read(os.path.join(dig, f'time_series_SCA{sca}.ecsv')).to_pandas()
    ts = np.array([np.datetime64(str(s)[:23]) for s in t.timestamp])
    ok = ts <= last
    t, ts = t[ok].reset_index(drop=True), ts[ok]
    L = m.led_band_response(np.full(gx.size, sca), gx, gy, [str(x) for x in ts])  # (n, T, 6)
    Lm = np.nanmedian(L, axis=0)
    Lm = Lm / Lm[0]
    for k in range(6):
        c = f'LED{k + 1}'
        forms = {'raw': t[c].to_numpy(float), 'tg': t[f'{c}_tgcorr'].to_numpy(float)}
        forms['tg_bridge'] = forms['tg'] / t[f'side_bridge_{c}'].to_numpy(float)
        for name, y in forms.items():
            y = y / y[0]
            r = (y / Lm[:, k] - 1) * 100
            for i in range(len(t)):
                rows.append(dict(sca=sca, led=k + 1, form=name, timestamp=str(ts[i]),
                                 decon=t.decon_cycle[i], digest=y[i], model=Lm[i, k], resid_pct=r[i]))
d = pd.DataFrame(rows)
d.to_csv(os.path.join(out, 'rcs_vs_model.csv'), index=False)
s = d.groupby(['form', 'led']).resid_pct.agg(
    rms=lambda x: np.sqrt(np.nanmean(x ** 2)),
    rstd=lambda x: 1.4826 * np.nanmedian(np.abs(x - np.nanmedian(x))),
    med='median').round(3)
s.to_csv(os.path.join(out, 'rcs_vs_model_summary.csv'))
print(s.to_string())
# epoch-to-epoch scatter (noise) after removing a running median, tg_bridge form
x = d[d.form == 'tg_bridge'].sort_values('timestamp')
n = x.groupby(['sca', 'led']).resid_pct.apply(lambda v: 1.4826 * np.nanmedian(np.abs(np.diff(v.to_numpy()))) / np.sqrt(2))
print('epoch-to-epoch noise (%), median over SCAs per LED:')
print(n.groupby('led').median().round(3).to_string())
