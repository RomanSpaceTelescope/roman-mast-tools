"""Check roman_ice_public's --null code on one exposure x SCA: no null reproduces the
stored v3 factors; print what each null does to the factor.

    python -I null_check.py FACTORS_DIR CATALOG SEDS
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import roman_ice_public as rip      # noqa: E402

fac_dir, cat, seds_path = sys.argv[1:4]
f = pd.read_parquet(os.path.join(fac_dir, 'parts', 'factors_sca03.parquet'))
lab = sorted(f.exp_label.unique())[-40]
g = f[f.exp_label == lab].head(400).reset_index(drop=True)
m, core, _ = rip.load_release('v3')
seds = rip.SEDs(seds_path)
tm = np.datetime64(g.t_mid.iloc[0])
base = rip.detection_factors(m, core, g, tm, seds)
print(lab, tm, 'max |new - stored| factor:', np.nanmax(np.abs(base['factor'] - g.factor)))
for n in ('sca+1', 'rot180', 'shift:64', 'shift:1024', 'bin:64', 'bin:4096'):
    v = rip.detection_factors(m, core, g, tm, seds, null=n)
    d = 100 * (v['factor'] / base['factor'] - 1)
    print(f'{n:10s} median {np.nanmedian(d):+.3f} %  rms {np.sqrt(np.nanmean(d**2)):.3f} %  nan {np.isnan(d).sum()}')
v = rip.detection_factors(m, core, g, tm, seds, tput_sca=1)
d = 100 * (v['factor'] / base['factor'] - 1)
print(f'tput WFI01 median {np.nanmedian(d):+.4f} %  rms {np.sqrt(np.nanmean(d**2)):.4f} %')
times = {'a': np.datetime64('2026-09-28T06:00'), 'b': np.datetime64('2026-09-28T07:00'),
         'c': np.datetime64('2026-10-05T00:00'), 'd': np.datetime64('2026-10-30T00:00')}
print(rip.reverse_times(times))
