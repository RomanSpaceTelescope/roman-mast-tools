"""Compare SED sets in the ice trends: F062/F087 colour slope per epoch and scorecard per filter.

    python -I plot_sed_compare.py SED_CHECKS_DIR OUT.png
SED_CHECKS_DIR = analysis/ice_public/sed_checks (trends/<run>_aper_dumo_groups_{all,ps1}, score/).
"""
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

d, out = sys.argv[1], sys.argv[2]
RUNS = [('R0', 'raw (no ice correction)', '0.6'), ('R1_v3qe_noS0', 'pivot SEDs', 'C0'),
        ('R1_v3picklesqe_noS0', 'Pickles x CCM89', 'C1'), ('R1_v3pickleszpqe_noS0', 'Pickles + zp corr.', 'C2'),
        ('R1_v3boszqe_noS0', 'BOSZ + MIST + Bayestar19', 'C3')]
import os
RUNS = [r for r in RUNS if os.path.exists(f'{d}/trends/{r[0]}_aper_dumo_groups_all')]
fig, ax = plt.subplots(2, 2, figsize=(13, 8.5))
for col, f in enumerate(['f062', 'f087']):
    a = ax[0, col]
    for run, lab, c in RUNS:
        for sub, ls, mk in (('all', '-', 'o'), ('ps1', '--', 's')):
            t = pd.read_csv(f'{d}/trends/{run}_aper_dumo_groups_{sub}/01043_aper_dumo_color_slope.csv')
            t = t[(t['filter'] == f) & (t.sca == 0)]
            x = np.arange(len(t))
            a.errorbar(x + (0.06 if sub == 'ps1' else 0), t.slope_mmag, t.slope_err_mmag, color=c, ls=ls, marker=mk,
                       ms=4, lw=1.2, label=f'{lab}, {"all stars" if sub == "all" else "PS1 stars"}')
    a.set_xticks(x, t.epoch, rotation=45, fontsize=8)
    a.axhline(0, color='k', lw=0.6)
    a.set(ylabel='colour slope (mmag per mag of F062 - F213)', title=f'{f.upper()}: change vs stellar colour')
ax[0, 0].legend(fontsize=7, ncol=2)
s = pd.read_csv(f'{d}/score/scorecard_summary.csv')
filters = sorted(s['filter'].unique())
w = 0.1
for col, (key, lab) in enumerate([('bias_rms', 'field bias rms over epochs (%)'), ('sca_rms_med', 'median per-SCA rms (%)')]):
    a = ax[1, col]
    for k, (run, name, c) in enumerate(RUNS):
        for j, (sub, hatch) in enumerate((('all', None), ('ps1', '//'))):
            r = s[s.run == f'{run}_aper_dumo_groups_{sub}'].set_index('filter').reindex(filters)
            a.bar(np.arange(len(filters)) + (2 * k + j - (len(RUNS) - 0.5)) * w, r[key], w, color=c, hatch=hatch,
                  edgecolor='k', lw=0.3, label=f'{name}, {sub}' if col == 0 else None)
    a.set_xticks(range(len(filters)), [f.upper() for f in filters])
    a.set(ylabel=lab, yscale='log', title=lab)
    a.axhline(0.5 if key == 'sca_rms_med' else 0.2, color='k', ls=':', lw=1)
ax[1, 0].legend(fontsize=7, ncol=2)
fig.suptitle('1043 ice correction (v3 + flight QE, aper_dumo, segments auto): does the SED choice matter?\n'
             'dashed / hatched = only the 8,467 stars with PS1 optical photometry; dotted = targets', fontsize=10)
fig.tight_layout()
fig.savefig(out, dpi=110)
print('wrote', out)
