"""Factor table = v3 factors for every filter, with the filters fitted by v3_bluefit.py replaced by
one of its columns (default factor_fitall). Rows the blue fit did not cover keep their v3 factor.

python -I merge_bluefit_factors.py --v3 V3_FACTORS --bluefit BLUEFIT_DIR --column factor_fitall \
    --filters f062 --out-dir OUT     # -> OUT/parts/factors_scaNN.parquet, OUT/factors.parquet
"""
import argparse
import json
import os

import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--v3', required=True)
    ap.add_argument('--bluefit', required=True)
    ap.add_argument('--column', default='factor_fitall')
    ap.add_argument('--filters', nargs='+', default=['f062'])
    ap.add_argument('--out-dir', required=True)
    a = ap.parse_args()
    os.makedirs(os.path.join(a.out_dir, 'parts'), exist_ok=True)
    keep = [f.lower() for f in a.filters]
    allp = []
    for s in range(1, 19):
        v = pd.read_parquet(os.path.join(a.v3, 'parts', f'factors_sca{s:02d}.parquet'))
        b = pd.read_parquet(os.path.join(a.bluefit, 'parts', f'factors_sca{s:02d}.parquet'),
                            columns=['roman_source_id', 'exp_label', a.column])
        v['factor_v3'] = v['factor']
        v = v.merge(b, on=['roman_source_id', 'exp_label'], how='left')
        sel = v['filter'].str.lower().isin(keep) & v[a.column].notna()
        v.loc[sel, 'factor'] = v.loc[sel, a.column]
        v['bluefit'] = sel
        v = v.drop(columns=[a.column])
        v.to_parquet(os.path.join(a.out_dir, 'parts', f'factors_sca{s:02d}.parquet'), index=False)
        allp.append(v)
        print(f'SCA {s}: {len(v)} rows, {sel.sum()} replaced', flush=True)
    t = pd.concat(allp, ignore_index=True)
    t.to_parquet(os.path.join(a.out_dir, 'factors.parquet'), index=False)
    with open(os.path.join(a.out_dir, 'factors.json'), 'w') as f:
        json.dump(dict(model='v3 + star-calibrated blue term', v3=a.v3, bluefit=a.bluefit,
                       column=a.column, filters=keep, version='v3'), f, indent=1)


if __name__ == '__main__':
    main()
