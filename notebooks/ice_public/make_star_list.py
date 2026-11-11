"""Star list for the ice analysis: catalog class star, measured (aper_dumo
nobs > 0) in at least N of the 8 filters (default 7), Gaia match or not.

analysis/clean/seven_band_sources.csv (45,033 stars) was made with this rule from
the catalog_ep3_ep4 build before the 2026-10-20 rebuild; on the rebuilt catalog the
rule gives 48,266 stars, all 45,033 among them. --no-gaia drops Gaia-matched stars.

    python make_star_list.py CATALOG.csv OUT.csv [--min-bands 7] [--compare OLD.csv]
"""
import argparse

import pandas as pd

FILTERS = ('f062', 'f087', 'f106', 'f129', 'f146', 'f158', 'f184', 'f213')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('catalog')
    ap.add_argument('out')
    ap.add_argument('--min-bands', type=int, default=7)
    ap.add_argument('--compare')
    ap.add_argument('--no-gaia', action='store_true')
    a = ap.parse_args()
    cols = ['roman_source_id', 'class', 'gaia_source_id'] + [f'{f}_aper_dumo_nobs' for f in FILTERS]
    t = pd.read_csv(a.catalog, usecols=cols, low_memory=False)
    nb = (t[[f'{f}_aper_dumo_nobs' for f in FILTERS]].fillna(0) > 0).sum(axis=1)
    ok = (t['class'] == 'star') & (nb >= a.min_bands)
    if a.no_gaia:
        ok &= t['gaia_source_id'].isna()
    sel = t[ok]
    sel[['roman_source_id']].to_csv(a.out, index=False)
    print(f'{len(sel)} of {len(t)} sources: class star, >= {a.min_bands} bands'
          f'{", no Gaia match" if a.no_gaia else ""} -> {a.out}')
    if a.compare:
        old = set(pd.read_csv(a.compare).roman_source_id)
        new = set(sel.roman_source_id)
        print(f'vs {a.compare}: {len(old)} old, {len(new & old)} in both, '
              f'{len(old - new)} only old, {len(new - old)} only new')


if __name__ == '__main__':
    main()
