"""Money plot: 1043 field trend per filter, three ways: old reduction (one flat), L2 roman_0104 as delivered
(time-dependent flats), and roman_0104 with the flats divided out (flux x median(flat_k)/median(flat_ref)).
Bottom row of each filter: corrected − old.

python -I scripts/ice_reproc1043/plot_flatfix.py OLD_R0 ASIS_R0 FIXED_R0 FLATS_CSV OUT_PREFIX
"""
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

plt.rcParams.update({'font.family': 'serif', 'font.size': 9})
FILT = ['f062', 'f087', 'f106', 'f129', 'f146', 'f158', 'f184', 'f213']
T0 = 61311.2362


def load(d):
    t = pd.read_csv(f'{d}/01043_aper_dumo_trend.csv').query('sca == 0 and cell_x == -1').copy()
    t['day'] = t.mjd - T0
    return t


def main(old_d, asis_d, fix_d, flats_csv, out):
    runs = [(load(old_d), 'old reduction (one flat)', '0.5', 'o-'),
            (load(asis_d), 'roman_0104 as delivered', 'C3', 'o-'),
            (load(fix_d), 'roman_0104, flat medians divided out', 'C0', 's--')]
    flats = pd.read_csv(flats_csv)
    fig, axs = plt.subplots(4, 4, figsize=(13, 8.5), sharex=True,
                            gridspec_kw={'height_ratios': [3, 1.2, 3, 1.2]})
    rows = []
    for i, f in enumerate(FILT):
        a, b = axs[2 * (i // 4), i % 4], axs[2 * (i // 4) + 1, i % 4]
        g = flats[flats.filt == f.upper()].sort_values('day')
        for k, (_, r) in enumerate(g[g.flat != g.flat.shift()].iterrows()):
            for ax in (a, b):
                ax.axvline(r.day, color='C2', lw=0.7, ls=':',
                           label='new CRDS flat' if (k == 0 and i == 0 and ax is a) else None)
        for t, lab, c, st in runs:
            x = t[t['filter'] == f].sort_values('mjd')
            for seg, s in x.groupby('segment'):
                a.plot(s.day, s.pct, st, ms=3, lw=1.1, color=c, label=lab if (seg == x.segment.min() and i == 0) else None)
        o = runs[0][0].query('filter == @f').set_index('epoch_key')
        fx = runs[2][0].query('filter == @f').set_index('epoch_key')
        d = (fx.pct - o.pct).dropna()
        b.plot(fx.day.reindex(d.index), d, 's-', ms=3, color='C0')
        b.axhline(0, color='k', lw=0.5)
        b.set_ylim(-1, 1)
        a.axhline(0, color='k', lw=0.5)
        a.set_title(f.upper())
        for ax in (a, b):
            ax.grid(alpha=0.3)
        ep4 = d[d.index < 5000]
        rows.append({'filter': f.upper(), 'fixed_minus_old_rms_to_EP4P7': np.sqrt((ep4 ** 2).mean()),
                     'fixed_minus_old_EP5_mean': d[d.index >= 5000].mean(),
                     'asis_minus_old_rms': np.sqrt(((runs[1][0].query('filter == @f').set_index('epoch_key').pct
                                                     - o.pct).dropna() ** 2).mean())})
    for k in (0, 2):
        axs[k, 0].set_ylabel('flux change vs EP3 P1 (%)')
        axs[k + 1, 0].set_ylabel('fixed − old (%)')
    for b in axs[3]:
        b.set_xlabel('days since EP3 P1 (2026-09-28)')
    h, l = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc='lower center', ncol=4, fontsize=8, frameon=False)
    fig.suptitle('PID 1043 field trend: dividing out the CRDS flat medians recovers the one-flat (ice) trend')
    fig.tight_layout(rect=(0, 0.035, 1, 1))
    fig.savefig(f'{out}.png', dpi=150)
    s = pd.DataFrame(rows).set_index('filter')
    s.to_csv(f'{out}_stats.csv')
    print(s.round(2).to_string())


if __name__ == '__main__':
    main(*sys.argv[1:6])
