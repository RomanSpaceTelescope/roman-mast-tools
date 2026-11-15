"""Grey (wavelength-independent) offset per epoch taken out of an ice-corrected
roman-trend table, held out by filter: framework review item 3 fallback (2026-11-07).

    python -I grey_nuisance.py CORR_TREND_DIR OUT_ROOT [--exclude f062]

The grey for filter f at epoch e (and SCA s) = median of the other filters'
residual pct at (s, e), so filter f's own residual never enters its correction
(leave-one-filter-out; F062 is left out of every estimate by default: its
residual is the ice model's, not grey). Two variants, each a new trend folder
that roman-ice-public score reads as is:
  OUT_ROOT_greyfield/  one grey per epoch from the field rows (sca 0), applied to
                       the field, every SCA and every cell
  OUT_ROOT_greysca/    one grey per SCA x epoch from that SCA's rows, applied to the
                       SCA and its cells; the field rows get the field grey
Also grey.csv in each folder: the grey per (sca, epoch, filter left out).
"""
import argparse
import glob
import os
import shutil

import numpy as np
import pandas as pd


def apply(t, mode, exclude):
    t = t.copy()
    filters = sorted(t['filter'].unique())
    est = [f for f in filters if f not in exclude]
    piv = t[t.cell_x < 0].pivot_table(index=['sca', 'epoch'], columns='filter', values='pct')
    rows = []
    for f in filters:
        grey = piv[[g for g in est if g != f]].median(axis=1)
        rows.append(grey.rename('grey_pct').reset_index().assign(filter=f))
    g = pd.concat(rows)
    if mode == 'field':          # sca-0 grey for every row
        g0 = g[g.sca == 0].drop(columns='sca')
        t = t.merge(g0, on=['filter', 'epoch'], how='left')
        g = g0
    else:                        # own SCA's grey (sca 0 rows: the field's)
        t = t.merge(g, on=['filter', 'sca', 'epoch'], how='left')
    t['grey_pct'] = t.grey_pct.fillna(0.0)
    # (1 + pct) / (1 + grey) - 1, mags shifted consistently
    t['pct'] = ((1 + t.pct / 100) / (1 + t.grey_pct / 100) - 1) * 100
    t['dmag_mmag'] = -2500 * np.log10(1 + t.pct / 100)
    return t.drop(columns='grey_pct'), g


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('corr')
    ap.add_argument('out_root')
    ap.add_argument('--exclude', default='f062')
    a = ap.parse_args()
    csv = sorted(glob.glob(os.path.join(a.corr, '*_trend.csv')))[0]
    t = pd.read_csv(csv)
    for mode in ('field', 'sca'):
        out = f'{a.out_root}_grey{mode}'
        os.makedirs(out, exist_ok=True)
        new, g = apply(t, mode, set(a.exclude.split(',')))
        new.to_csv(os.path.join(out, os.path.basename(csv)), index=False, float_format='%.4f')
        g.to_csv(os.path.join(out, 'grey.csv'), index=False, float_format='%.4f')
        for extra in glob.glob(os.path.join(a.corr, '*_segments.csv')) + \
                glob.glob(os.path.join(a.corr, '*_segment_links.csv')):
            shutil.copy(extra, out)
        print(f'[grey] {mode}: grey rms {np.sqrt(np.mean(g.grey_pct ** 2)):.3f} % -> {out}')


if __name__ == '__main__':
    main()
