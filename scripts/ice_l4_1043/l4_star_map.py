"""Carry the 1043 ice star sample (snapshot/stars.csv) and its BOSZ SEDs over to the L4 catalog's source IDs.
Old star positions = catalog_ice_ep5 mean positions; nearest L4 source within RADIUS (0.15"), one to one.

python -I scripts/ice_l4_1043/l4_star_map.py OLD_CATALOG_CSV STARS_CSV SEDS_NPZ L4_CATALOG_CSV OUT_DIR
-> OUT_DIR/stars_l4.csv, OUT_DIR/seds_l4.npz, OUT_DIR/star_map.csv
"""
import os, sys
import numpy as np, pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
RADIUS = 0.15


def main(old_cat, stars, seds, l4_cat, out):
    os.makedirs(out, exist_ok=True)
    want = set(pd.read_csv(stars).roman_source_id)
    old = pd.concat(c[c.roman_source_id.isin(want)] for c in
                    pd.read_csv(old_cat, usecols=['roman_source_id', 'ra', 'dec'], chunksize=1_000_000))
    new = pd.read_csv(l4_cat, usecols=['roman_source_id', 'ra', 'dec', 'class'])
    co, cn = SkyCoord(old.ra.values * u.deg, old.dec.values * u.deg), SkyCoord(new.ra.values * u.deg, new.dec.values * u.deg)
    i, sep, _ = co.match_to_catalog_sky(cn)
    m = pd.DataFrame({'old_id': old.roman_source_id.values, 'l4_id': new.roman_source_id.values[i],
                      'l4_class': new['class'].values[i], 'sep_arcsec': sep.arcsec})
    m = m[m.sep_arcsec < RADIUS].sort_values('sep_arcsec').drop_duplicates('l4_id')
    m.to_csv(f'{out}/star_map.csv', index=False)
    m[['l4_id']].rename(columns={'l4_id': 'roman_source_id'}).to_csv(f'{out}/stars_l4.csv', index=False)
    d = dict(np.load(seds, allow_pickle=True))
    pos = {s: k for k, s in enumerate(d['roman_source_id'])}
    m = m[m.old_id.isin(pos)]
    k = np.array([pos[s] for s in m.old_id])
    o = {n: (v[k] if v.ndim and v.shape[0] == len(d['roman_source_id']) else v) for n, v in d.items()}
    o['roman_source_id'] = m.l4_id.values.astype(object)
    np.savez(f'{out}/seds_l4.npz', **o)
    print(f'{len(want)} stars, {len(old)} with old positions, {len(m)} matched to L4 (< {RADIUS}"), '
          f'median sep {m.sep_arcsec.median():.3f}"; L4 class: {m.l4_class.value_counts().to_dict()}')


if __name__ == '__main__':
    main(*sys.argv[1:6])
