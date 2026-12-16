"""Colour-split version of plot_flatfix.py: 1043 field trend per filter and per F062-F213 colour tercile
(roman-trend *_trend_color.csv), old reduction (one flat, thin solid) vs roman_0104 with the flat medians
divided out (dashed). The as-delivered run is drawn faint. Bottom row: fixed - old per colour group.

python -I scripts/ice_reproc1043/plot_flatfix_color.py OLD_R0 ASIS_R0 FIXED_R0 FLATS_CSV OUT_PREFIX
"""
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

plt.rcParams.update({'font.family': 'serif', 'font.size': 9})
FILT = ['f062', 'f087', 'f106', 'f129', 'f146', 'f158', 'f184', 'f213']
T0 = 61311.2362
GCOL = {1: '#2c6fbb', 2: '#e0a000', 3: '#c0282d'}
GNAME = {1: 'blue', 2: 'middle', 3: 'red'}


def load(d):
    t = pd.read_csv(f'{d}/01043_aper_dumo_trend_color.csv').query('sca == 0 and cell_x == -1').copy()
    t['day'] = t.mjd - T0
    return t


def main(old_d, asis_d, fix_d, flats_csv, out):
    old, asis, fix = load(old_d), load(asis_d), load(fix_d)
    labels = fix.drop_duplicates('color_group').set_index('color_group').color_label
    flats = pd.read_csv(flats_csv)
    fig, axs = plt.subplots(4, 4, figsize=(13, 9), sharex=True,
                            gridspec_kw={'height_ratios': [3, 1.2, 3, 1.2]})
    rows = []
    for i, f in enumerate(FILT):
        a, b = axs[2 * (i // 4), i % 4], axs[2 * (i // 4) + 1, i % 4]
        g = flats[flats.filt == f.upper()].sort_values('day')
        for _, r in g[g.flat != g.flat.shift()].iterrows():
            for ax in (a, b):
                ax.axvline(r.day, color='C2', lw=0.7, ls=':')
        for cg, col in GCOL.items():
            for t, st, kw in ((asis, '-', dict(lw=0.6, alpha=0.3)), (old, '-', dict(lw=0.9, alpha=0.7)),
                              (fix, 's--', dict(lw=1.1, ms=2.5))):
                x = t[(t['filter'] == f) & (t.color_group == cg)].sort_values('mjd')
                for _, s in x.groupby('segment'):
                    a.plot(s.day, s.pct, st, color=col, **kw)
            o = old.query('filter == @f and color_group == @cg').set_index('epoch_key')
            fx = fix.query('filter == @f and color_group == @cg').set_index('epoch_key')
            d = (fx.pct - o.pct).dropna()
            b.plot(fx.day.reindex(d.index), d, 's-', ms=2.5, lw=1, color=col)
            rows.append({'filter': f.upper(), 'group': GNAME[cg],
                         'fixed_minus_old_rms_to_EP4P7': np.sqrt((d[d.index < 5000] ** 2).mean()),
                         'fixed_minus_old_EP5_mean': d[d.index >= 5000].mean()})
        b.axhline(0, color='k', lw=0.5)
        b.set_ylim(-1, 1)
        a.axhline(0, color='k', lw=0.5)
        a.set_title(f.upper())
        for ax in (a, b):
            ax.grid(alpha=0.3)
    for k in (0, 2):
        axs[k, 0].set_ylabel('flux change vs EP3 P1 (%)')
        axs[k + 1, 0].set_ylabel('fixed − old (%)')
    for b in axs[3]:
        b.set_xlabel('days since EP3 P1 (2026-09-28)')
    h = [Line2D([], [], color=GCOL[c], lw=2, label=f'{GNAME[c]}: {labels[c]}') for c in GCOL]
    h += [Line2D([], [], color='k', lw=0.9, alpha=0.7, label='old reduction (one flat)'),
          Line2D([], [], color='k', ls='--', marker='s', ms=2.5, label='roman_0104, flat medians divided out'),
          Line2D([], [], color='k', lw=0.6, alpha=0.3, label='roman_0104 as delivered'),
          Line2D([], [], color='C2', ls=':', label='new CRDS flat')]
    fig.legend(handles=h, loc='lower center', ncol=4, fontsize=8, frameon=False)
    fig.suptitle('PID 1043 field trend by star colour (F062 − F213 terciles): flat medians divided out vs one-flat trend')
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.savefig(f'{out}.png', dpi=150)
    s = pd.DataFrame(rows).set_index(['filter', 'group'])
    s.to_csv(f'{out}_stats.csv')
    print(s.round(2).unstack().to_string())


if __name__ == '__main__':
    main(*sys.argv[1:6])
