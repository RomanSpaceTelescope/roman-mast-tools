"""Split plot_sca_epoch_changes.py's per-star changes by BOSZ SED goodness of fit (chi2r
terciles from sed_fit.csv) and redraw the per-SCA x epoch figure per group, plus a
table of the across-star spread and SCA-median scatter per filter x group.

python -I notebooks/ice_public/plot_sca_epoch_by_sedfit.py --changes star_changes_cog.parquet \
    --sed-fit sed_fit.csv --segments SEGMENTS.csv --out-dir DIR
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import plot_sca_epoch_changes as P  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--changes', required=True)
    ap.add_argument('--sed-fit', required=True)
    ap.add_argument('--segments', required=True)
    ap.add_argument('--groups', type=int, default=3)
    ap.add_argument('--out-dir', required=True)
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    m = pd.read_parquet(a.changes)
    fit = pd.read_csv(a.sed_fit, usecols=['roman_source_id', 'chi2r', 'n_bands', 'optical_rs'])
    fit = fit[fit.roman_source_id.isin(m.roman_source_id.unique())]
    edges = np.quantile(fit.chi2r, np.linspace(0, 1, a.groups + 1))
    fit['grp'] = np.clip(np.searchsorted(edges, fit.chi2r, side='right') - 1, 0, a.groups - 1)
    m = m.merge(fit, on='roman_source_id', how='inner')
    mjd = pd.read_csv(a.segments).set_index('epoch').mjd
    rows = []
    for g in range(a.groups):
        lo, hi = edges[g], edges[g + 1]
        u = m[m.grp == g]
        ns = u.roman_source_id.nunique()
        tag = f'chi2r{g + 1}'
        for col, kind in (('corr_pct', 'corrected'), ('raw_pct', 'raw')):
            q = P.summarize(u, col, 20)
            q.to_csv(os.path.join(a.out_dir, f'sca_epoch_{kind}_{tag}.csv'), index=False)
            if kind == 'corrected':
                P.plot(q, mjd, os.path.join(a.out_dir, f'sca_epoch_{kind}_{tag}.png'),
                       f'Corrected star changes, BOSZ fit chi2r {lo:.2g}-{hi:.2g} ({ns} stars)',
                       'Corrected relative flux change (%)',
                       f'Group {g + 1}/{a.groups} by reduced chi2 of the BOSZ+MIST SED fit. '
                       'Points: SCA medians; bars: 16th-84th percentiles across stars. Green: +-0.5%.')
                q = q[q.n > 0]
                for f, v in q.groupby('filter'):
                    w = u[(u['filter'] == f)]
                    rows.append(dict(group=g + 1, chi2r_lo=lo, chi2r_hi=hi, filter=f, n_stars=ns,
                                     n_per_point=int(v.n.median()),
                                     spread_p84_p16_half=float(((v.p84 - v.p16) / 2).median()),
                                     sca_median_rms=float(v.groupby('epoch').p50.std().median()),
                                     field_bias=float(v.p50.abs().median()),
                                     frac_roman_only=float((w.drop_duplicates('roman_source_id')
                                                            .optical_rs == 'roman').mean())))
    s = pd.DataFrame(rows)
    s.to_csv(os.path.join(a.out_dir, 'sedfit_groups_summary.csv'), index=False)
    print('chi2r edges', np.round(edges, 3))
    print(s.round(3).to_string(index=False))


if __name__ == '__main__':
    main()
