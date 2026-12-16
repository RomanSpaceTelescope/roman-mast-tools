#!/usr/bin/env python
"""Expected band-edge wavelengths per SCA from the GDPS absflux sensitivity curves, with the same half-max definition
as calib_measure.py (half the median level in 1.05-1.15 um / 1.78-1.86 um). Usage: absflux_edges.py OUT.csv [ASDF]"""
import sys, asdf, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
p = sys.argv[2] if len(sys.argv) > 2 else '/home/mrizzo/GDPS_optical_model/roman_gdps_optical_model/config/roman_wfi_grism_absflux_20261214.asdf'
rows = []
with asdf.open(p) as a:
    for k, v in a.tree.get('roman', a.tree)['products'].items():
        w = np.array(v['wavelength']) / 1e3; s = np.array(v['sensitivity']); o = np.argsort(w); w, s = w[o], s[o]
        r = dict(sca=int(k[-2:]))
        for name, lo, hi, band in (('blue', 1.05, 1.15, (w > .9) & (w < 1.15)), ('red', 1.78, 1.86, (w > 1.75) & (w < 2.0))):
            f = s[band] / np.median(s[(w > lo) & (w < hi)]); lw = w[band]
            cr = np.where((f[:-1] - .5) * (f[1:] - .5) < 0)[0]; j = cr[0] if name == 'blue' else cr[-1]
            r[f'lam_{name}_true'] = lw[j] + (.5 - f[j]) * (lw[j + 1] - lw[j]) / (f[j + 1] - f[j])
        rows.append(r)
d = pd.DataFrame(rows).sort_values('sca'); d.to_csv(sys.argv[1], index=False); print((d.set_index('sca') * 1e3).round(1).T.to_string())
