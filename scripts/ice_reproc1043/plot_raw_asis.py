"""Money plot: 1043 raw trend on L2 as delivered (CRDS roman_0104, time-dependent flats) vs the old
reduction (one flat per filter/SCA, ice visible), per filter, field median and per-SCA spread.

python -I scripts/ice_reproc1043/plot_raw_asis.py NEW_R0_DIR OLD_R0_DIR OUT_PREFIX [FLATS_CSV]
FLATS_CSV (filt, day, flat) marks the first pass on each new CRDS flat.
"""
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

plt.rcParams.update({'font.family': 'serif', 'font.size': 9})
FILT = ['f062', 'f087', 'f106', 'f129', 'f146', 'f158', 'f184', 'f213']


def load(d):
    t = pd.read_csv(f'{d}/01043_aper_dumo_trend.csv')
    t = t[t.cell_x == -1]
    t['day'] = t.mjd - 61311.2362          # days since EP3 P1
    return t


def main(new_dir, old_dir, out, flats_csv=None):
    flats = pd.read_csv(flats_csv) if flats_csv else None
    new, old = load(new_dir), load(old_dir)
    fig, axs = plt.subplots(2, 4, figsize=(13, 6), sharex=True)
    rows = []
    for ax, f in zip(axs.flat, FILT):
        for t, lab, c in ((old, 'old reduction (one flat)', '0.55'),
                          (new, 'L2 roman_0104 (time-dep. flats)', 'C3')):
            fld = t[(t['filter'] == f) & (t.sca == 0)].sort_values('mjd')
            sca = t[(t['filter'] == f) & (t.sca > 0)]
            if t is new:
                q = sca.groupby('epoch_key').agg(day=('day', 'first'), lo=('pct', lambda x: np.percentile(x, 16)),
                                                 hi=('pct', lambda x: np.percentile(x, 84)))
                ax.fill_between(q.day, q.lo, q.hi, color=c, alpha=0.18, lw=0, label='SCA 16–84 %')
            for seg, g in fld.groupby('segment'):
                ax.plot(g.day, g.pct, 'o-', ms=3, color=c, lw=1.2,
                        label=lab if seg == fld.segment.min() else None)
            rows.append({'filter': f.upper(), 'run': 'new' if t is new else 'old',
                         'field_rms_pct': np.sqrt(np.mean(fld.pct ** 2)),
                         'field_maxabs_pct': fld.pct.abs().max(),
                         'sca_rms_pct': np.sqrt(np.mean(sca.pct ** 2)) if len(sca) else np.nan,
                         'n_epochs': len(fld)})
        ax.axhline(0, color='k', lw=0.5)
        if flats is not None:                     # first pass on each new CRDS flat (SCA 1)
            g = flats[flats.filt == f.upper()].sort_values('day')
            g = g[g.flat != g.flat.shift()]
            for k, (_, r) in enumerate(g.iterrows()):
                ax.axvline(r.day, color='C2', lw=0.8, ls=':', alpha=0.9,
                           label='new CRDS flat (SCA 1)' if k == 0 and f == 'f062' else None)
                ax.text(r.day, 1.0, f' {r.flat:04d}', transform=ax.get_xaxis_transform(),
                        rotation=90, va='top', ha='left', fontsize=6, color='C2')
        ax.set_title(f.upper())
        ax.grid(alpha=0.3)
    for ax in axs[1]:
        ax.set_xlabel('days since EP3 P1 (2026-09-28)')
    for ax in axs[:, 0]:
        ax.set_ylabel('flux change vs EP3 P1, stitched (%)')
    h, l = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc='lower center', ncol=4, fontsize=8, frameon=False)
    fig.suptitle('PID 1043 photometric trend, field median of the snapshot stars (aper_dumo, COG 10 px)')
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    fig.savefig(f'{out}.png', dpi=150)
    s = pd.DataFrame(rows).pivot(index='filter', columns='run')
    s.to_csv(f'{out}_stats.csv')
    print(s.round(2).to_string())


if __name__ == '__main__':
    main(*sys.argv[1:5])
