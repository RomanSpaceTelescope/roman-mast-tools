"""Factors that put every 1043 detection back on the CRDS flat in force at EP3 P1 (USEAFTER 2026-09-24 18:00),
for roman-ice-public apply (flux / factor). L2 flux = signal / flat_k, so on the reference flat:
flux_ref = flux * flat_k / flat_ref  ->  factor = flat_ref / flat_k, from flat medians.

Columns written:
  factor          median(flat_ref) / median(flat_k)                  whole SCA (DQ == 0 pixels)
  factor_cell     same with the 1022-px cell medians at the detection's (x, y)
  factor_icenorm  ice_norm_ref / ice_norm_k                          only the CRDS ice renormalisation
  flat_k, flat_ref, useafter_k

python -I scripts/ice_reproc1043/make_flat_factors.py FLAT_MEDIANS_CSV CATALOG_DIR KEYS_PARQUET OUT_DIR
KEYS_PARQUET: any factors.parquet on this catalog (only its detection keys are used).
"""
import os
import sys
import numpy as np
import pandas as pd

REF_UA = '2026-09-24 18:00:00'


def main(med_csv, cat_dir, keys_pq, out):
    fm = pd.read_csv(med_csv)
    fm['filter'] = fm['filter'].str.lower()
    exps = pd.read_csv(f'{cat_dir}/01043_exposures.csv', usecols=['exp_label', 'exp_start'])
    keys = pd.read_parquet(keys_pq, columns=['roman_source_id', 'exp_label', 'filter', 'sca', 'x', 'y'])
    eu = keys[['exp_label', 'filter', 'sca']].drop_duplicates().merge(exps, on='exp_label')
    eu['t'] = pd.to_datetime(eu.exp_start)
    fm['t_ua'] = pd.to_datetime(fm.useafter)
    rows = []
    for (sca, f), g in eu.groupby(['sca', 'filter']):
        h = fm[(fm.sca == sca) & (fm['filter'] == f)].sort_values('t_ua')
        ref = h[h.useafter == REF_UA].iloc[0]
        idx = np.searchsorted(h.t_ua.values, g.t.values, side='right') - 1   # flat in force at t
        k = h.iloc[idx].reset_index(drop=True)
        r = g.reset_index(drop=True)[['exp_label', 'sca']].copy()
        r['flat_k'], r['flat_ref'], r['useafter_k'] = k.file.values, ref.file, k.useafter.values
        r['factor'] = ref['median'] / k['median'].values
        r['factor_icenorm'] = ref['ice_norm'] / k['ice_norm'].values
        for i in range(4):
            for j in range(4):
                c = f'med_y{i}_x{j}'
                r[f'c_{i}{j}'] = ref[c] / k[c].values
        rows.append(r)
    per = pd.concat(rows)
    per.drop(columns=[c for c in per if c.startswith('c_')]).to_csv(f'{out}_per_exposure_sca.csv', index=False)
    d = keys.merge(per, on=['exp_label', 'sca'], how='left')
    iy = np.clip((d.y.values // 1022).astype(int), 0, 3)
    ix = np.clip((d.x.values // 1022).astype(int), 0, 3)
    cell = np.stack([d[f'c_{i}{j}'].values for i in range(4) for j in range(4)], 1)
    d['factor_cell'] = cell[np.arange(len(d)), iy * 4 + ix]
    d = d.drop(columns=[c for c in d if c.startswith('c_')])
    os.makedirs(out, exist_ok=True)
    d.to_parquet(f'{out}/factors.parquet', index=False)
    print(len(d), 'detections; missing factor:', int(d.factor.isna().sum()))
    print(per.groupby(per.exp_label.str[-4:]).factor.describe().round(4).to_string())


if __name__ == '__main__':
    main(*sys.argv[1:5])
