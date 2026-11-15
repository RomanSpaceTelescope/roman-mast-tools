"""Redraw plot_sca_epoch_changes.py's figures for an external star list keyed by Gaia DR3
id + detector (e.g. car201_modulation_fit_stars.csv). Gaia id -> roman_source_id from the
roman-catalog catalog (gaia_source_id column); a star is kept only on the listed detector.

python -I notebooks/ice_public/plot_sca_epoch_subset.py --changes star_changes_cog.parquet \
    --catalog 01043_catalog.csv --list car201_modulation_fit_stars.csv --segments SEG.csv --out-dir DIR
"""
import argparse
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import plot_sca_epoch_changes as P  # noqa: E402


def refactor(m, a):
    """corr_pct with another set of ice factors: per star x SCA x epoch, the ratio of the
    exposure-mean new factor to the old one (epoch and reference) rescales the corrected change."""
    def ep_factor(path):
        f = pd.read_parquet(path, columns=['roman_source_id', 'exp_label', 'filter', 'sca', 'factor'])
        f = f[f.roman_source_id.isin(m.roman_source_id.unique())]
        lab = f.exp_label.str
        f = f[~((f['filter'] == 'f062') & (lab[5:7] == '03') & (lab[20:24] == '0001'))]
        f['epoch'] = P.epoch_of(f.exp_label)
        return f.groupby(['roman_source_id', 'filter', 'sca', 'epoch']).factor.mean()
    r = (ep_factor(a.old_factors) / ep_factor(a.new_factors)).rename('r').reset_index()
    m = m.merge(r, on=['roman_source_id', 'filter', 'sca', 'epoch'], how='inner')
    ref = r.rename(columns={'epoch': 'ref', 'r': 'r_ref'})
    m = m.merge(ref, on=['roman_source_id', 'filter', 'sca', 'ref'], how='inner')
    # stitched segment 2: rescale only the within-segment part, keep the SCA link as before
    m['corr_pct'] = ((1 + m.corr_pct / 100) * m.r / m.r_ref - 1) * 100
    print(f'refactored: {len(m)} rows; median new/old factor ratio change '
          f'{((m.r / m.r_ref - 1) * 100).median():.3f} %')
    return m


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--changes', required=True)
    ap.add_argument('--catalog', required=True)
    ap.add_argument('--list', required=True)
    ap.add_argument('--segments', required=True)
    ap.add_argument('--label', default='car201 modulation-fit stars')
    ap.add_argument('--min-stars', type=int, default=10)
    ap.add_argument('--model', default='v3')
    ap.add_argument('--seds', help='SED description for the figure note')
    ap.add_argument('--old-factors', help='factors.parquet behind --changes (with --new-factors)')
    ap.add_argument('--new-factors', help='factors.parquet to use instead: corrected = raw / new factor')
    ap.add_argument('--out-dir', required=True)
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    s = pd.read_csv(a.list)
    s['sca'] = s.detector.str[3:].astype(int)
    c = pd.read_csv(a.catalog, usecols=['roman_source_id', 'gaia_source_id'])
    c = c.dropna(subset=['gaia_source_id'])
    c['gaia_source_id'] = c.gaia_source_id.astype('int64')
    s = s.merge(c, left_on='gaia_dr3_source_id', right_on='gaia_source_id', how='left')
    print(f'list rows {len(s)}, with a catalog match {s.roman_source_id.notna().sum()}')
    pairs = s.dropna(subset=['roman_source_id'])[['roman_source_id', 'sca']].drop_duplicates()
    m = pd.read_parquet(a.changes).merge(pairs, on=['roman_source_id', 'sca'])
    if a.new_factors:
        m = refactor(m, a)
    print(f'rows in star changes {len(m)}, star x SCA pairs with data '
          f'{m[["roman_source_id", "sca"]].drop_duplicates().shape[0]}')
    mjd = pd.read_csv(a.segments).set_index('epoch').mjd
    note = (f'{a.label}: {len(pairs)} star x detector pairs matched by Gaia DR3 id, each on its listed '
            'detector. Points: SCA medians; bars: 16th-84th percentiles across stars. Green: +-0.5%.\n'
            f'Model: {a.model}, SEDs: {a.seds or ("CAR-201 Teff + A_V (BOSZ)" if a.new_factors else "our BOSZ fits")}, aper_dumo, COG 10 px; changes since EP3 P1 (segment 2 stitched '
            f'at EP4 P1 per SCA). SCA x epoch with < {a.min_stars} stars omitted.')
    rows = []
    for col, kind, title, yl in (
            ('corr_pct', 'corrected', 'Corrected star changes by epoch and detector',
             'Corrected relative flux change (%)'),
            ('raw_pct', 'raw', 'Uncorrected star changes by epoch and detector', 'Relative flux change (%)')):
        q = P.summarize(m, col, a.min_stars)
        q.to_csv(os.path.join(a.out_dir, f'sca_epoch_{kind}.csv'), index=False)
        P.plot(q, mjd, os.path.join(a.out_dir, f'sca_epoch_{kind}.png'), f'{title} ({a.label})', yl, note)
        q = q[q.n > 0]
        for f, v in q.groupby('filter'):
            rows.append(dict(kind=kind, filter=f, n_per_point=int(v.n.median()),
                             spread_half=float(((v.p84 - v.p16) / 2).median()),
                             sca_median_rms=float(v.groupby('epoch').p50.std().median()),
                             field_bias=float(v.p50.abs().median())))
    t = pd.DataFrame(rows)
    t.to_csv(os.path.join(a.out_dir, 'subset_summary.csv'), index=False)
    print(t.round(3).to_string(index=False))


if __name__ == '__main__':
    main()
