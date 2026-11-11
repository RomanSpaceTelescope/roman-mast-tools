"""SEDs for the ice stars from CAR-201's per-star SED parameters (Teff, A_V).

car201_modulation_fit_stars.csv gives sed_teff_k_median / sed_av_mag_median per Gaia DR3 star x
detector (median over a star's rows). Gaia id -> roman_source_id through the roman-catalog
catalog. Spectrum = the BOSZ 2024 + MIST library point (model_lib.npz of fit_seds_models.py) with
our fit's [Fe/H] (nearest grid value) closest in (log Teff / 0.01, log g / 0.25) to (car201 Teff, our
log g), reddened by car201's A_V on the same G23 curve: logfnu = lfnu - 0.4 A_V a(lam).

python -I make_car201_seds.py --list CSV --catalog CATALOG.csv --sed-fit sed_fit.csv \
    --lib model_lib.npz --stars stars.csv --out-dir DIR
Writes DIR/01043_seds.npz (roman-seds layout), DIR/stars.csv (matched ids), DIR/car201_sed_params.csv.
"""
import argparse
import os

import numpy as np
import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--list', required=True)
    ap.add_argument('--catalog', required=True)
    ap.add_argument('--sed-fit', required=True)
    ap.add_argument('--lib', required=True)
    ap.add_argument('--stars', required=True, help='our star list (only these have detections in the trends)')
    ap.add_argument('--out-dir', required=True)
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    s = pd.read_csv(a.list)
    p = s.groupby('gaia_dr3_source_id').agg(teff_car=('sed_teff_k_median', 'median'),
                                            av_car=('sed_av_mag_median', 'median'),
                                            chi2_car=('sed_chi2', 'median')).reset_index()
    c = pd.read_csv(a.catalog, usecols=['roman_source_id', 'gaia_source_id']).dropna()
    c['gaia_source_id'] = c.gaia_source_id.astype('int64')
    p = p.merge(c, left_on='gaia_dr3_source_id', right_on='gaia_source_id')
    ours = set(pd.read_csv(a.stars).roman_source_id)
    f = pd.read_csv(a.sed_fit, usecols=['roman_source_id', 'teff', 'logg', 'feh', 'av'])
    p = p[p.roman_source_id.isin(ours)].merge(f, on='roman_source_id').drop_duplicates('roman_source_id')
    p = p[np.isfinite(p.teff_car) & np.isfinite(p.av_car)].reset_index(drop=True)
    L = np.load(a.lib)
    fehs = np.unique(L['feh'])
    lt, lg = np.log10(L['teff']), L['logg']
    idx = np.empty(len(p), int)
    for i, r in p.iterrows():
        fe = fehs[np.argmin(np.abs(fehs - r.feh))]
        k = np.flatnonzero(L['feh'] == fe)
        d = ((lt[k] - np.log10(r.teff_car)) / 0.01) ** 2 + ((lg[k] - r.logg) / 0.25) ** 2
        idx[i] = k[np.argmin(d)]
    p['teff_lib'] = L['teff'][idx]
    p['logg_lib'] = L['logg'][idx]
    p['feh_lib'] = L['feh'][idx]
    logfnu = L['lfnu'][idx] - 0.4 * p.av_car.to_numpy()[:, None] * L['a_um'][None, :]
    ids = p.roman_source_id.to_numpy()
    np.savez(os.path.join(a.out_dir, '01043_seds.npz'), roman_source_id=ids, lam_um=L['lam_um'],
             logfnu=logfnu.astype(np.float32), logfnu_std=np.zeros_like(logfnu, np.float32),
             gaia_source_id=p.gaia_dr3_source_id.to_numpy(np.int64),
             optical=np.full(len(ids), 'bosz'), nir=np.full(len(ids), 'bosz'))
    p[['roman_source_id']].to_csv(os.path.join(a.out_dir, 'stars.csv'), index=False)
    p.to_csv(os.path.join(a.out_dir, 'car201_sed_params.csv'), index=False)
    print(f'{len(p)} stars; Teff car201 - ours median {np.median(p.teff_car - p.teff):.0f} K '
          f'(rstd {1.4826 * np.median(np.abs(p.teff_car - p.teff - np.median(p.teff_car - p.teff))):.0f}); '
          f'A_V car201 - ours median {np.median(p.av_car - p.av):.3f}; '
          f'|Teff_lib - Teff_car| median {np.median(np.abs(p.teff_lib - p.teff_car)):.0f} K')


if __name__ == '__main__':
    main()
