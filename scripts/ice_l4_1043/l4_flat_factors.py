"""Per-detection factors for roman-ice-public apply on the L4 catalog (flux / factor):
  factor          flat_ref / flat_k (whole-SCA flat medians; per exposure x SCA, from
                  scripts/ice_reproc1043/make_flat_factors.py's *_per_exposure_sca.csv)
  factor_icenorm  ice_norm_ref / ice_norm_k
  ice_vN          (optional) the v3/v4 ice factor alone, and ice_vN_flat = factor * ice_vN (both at once)

python -I scripts/ice_l4_1043/l4_flat_factors.py L4_DETECTIONS_CSV PER_EXP_SCA_CSV OUT_DIR [vN=ICE_FACTORS_DIR ...]
"""
import os, sys
import pandas as pd


def main(det, per_csv, out, *ice):
    per = pd.read_csv(per_csv, usecols=['exp_label', 'sca', 'factor', 'factor_icenorm'])
    d = pd.concat(c for c in pd.read_csv(det, usecols=['roman_source_id', 'exp_label', 'sca', 'x', 'y'],
                                          chunksize=4_000_000))
    n = len(d)
    d = d.merge(per, on=['exp_label', 'sca'], how='left')
    for spec in ice:
        v, path = spec.split('=', 1)
        f = pd.read_parquet(f'{path}/factors.parquet', columns=['roman_source_id', 'exp_label', 'x', 'y', 'factor'])
        d = d.merge(f.rename(columns={'factor': f'ice_{v}'}), on=['roman_source_id', 'exp_label', 'x', 'y'], how='left')
        d[f'ice_{v}_flat'] = d[f'ice_{v}'] * d.factor
        print(v, 'ice factor present for', int(d[f'ice_{v}'].notna().sum()), 'detections')
    print(n, 'detections; no flat factor:', int(d.factor.isna().sum()),
          '(exposures:', d[d.factor.isna()].exp_label.nunique(), ')')
    d = d.dropna(subset=['factor'])
    os.makedirs(out, exist_ok=True)
    d.to_parquet(f'{out}/factors.parquet', index=False)


if __name__ == '__main__':
    main(*sys.argv[1:])
