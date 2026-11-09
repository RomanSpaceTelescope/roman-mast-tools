"""Give a freshly built roman-catalog the roman_source_ids of an older catalog of the same field.

python -I carry_ids.py NEW_CATALOG_DIR OLD_CATALOG_DIR [--radius 0.1] [--prefix 01055]
Mutual nearest neighbours within --radius arcsec take the old id; other new sources keep
their own name unless it is an old id given to a different source (then suffix '_n').
Rewrites NEW/{prefix}_catalog.csv and NEW/{prefix}_detections.csv in place (originals kept
as *.orig_ids.csv) and writes NEW/{prefix}_id_map.csv (new -> carried id, separation).
"""
import argparse, os
import numpy as np, pandas as pd
from scipy.spatial import cKDTree

ap = argparse.ArgumentParser()
ap.add_argument('new'); ap.add_argument('old')
ap.add_argument('--radius', type=float, default=0.1)
ap.add_argument('--prefix', default='01055')
a = ap.parse_args()
cn = f'{a.new}/{a.prefix}_catalog.csv'; dn = f'{a.new}/{a.prefix}_detections.csv'
new = pd.read_csv(cn, dtype={'roman_source_id': str}, low_memory=False)
old = pd.read_csv(f'{a.old}/{a.prefix}_catalog.csv', usecols=['roman_source_id', 'ra', 'dec'],
                  dtype={'roman_source_id': str})
dec0 = np.radians(np.median(new.dec)); ra0 = np.median(new.ra)
xy = lambda t: np.c_[(t.ra.values - ra0) * np.cos(dec0), t.dec.values] * 3600
pn, po = xy(new), xy(old)
d1, i1 = cKDTree(po).query(pn, distance_upper_bound=a.radius)
d2, i2 = cKDTree(pn).query(po, distance_upper_bound=a.radius)
ok = np.isfinite(d1)
ok[ok] &= i2[i1[ok]] == np.flatnonzero(ok)          # mutual nearest
ids = new.roman_source_id.values.copy()
ids[ok] = old.roman_source_id.values[i1[ok]]
taken = set(ids[ok])
oldset = set(old.roman_source_id)
clash = ~ok & np.isin(ids, list(oldset))
ids[clash] = [s + '_n' for s in ids[clash]]
assert len(set(ids)) == len(ids), 'duplicate ids after carry-over'
m = pd.DataFrame({'new_id': new.roman_source_id.values, 'id': ids, 'carried': ok,
                  'sep_arcsec': np.where(ok, d1, np.nan)})
m.to_csv(f'{a.new}/{a.prefix}_id_map.csv', index=False)
print(f'{ok.sum()} of {len(new)} new sources take an old id ({ok.sum() / len(old):.1%} of {len(old)} old); '
      f'{clash.sum()} renamed _n; sep p50/p99 {np.nanpercentile(m.sep_arcsec, [50, 99]).round(4)}')
lut = dict(zip(m.new_id, m.id))
os.replace(cn, cn.replace('.csv', '.orig_ids.csv'))
new['roman_source_id'] = ids
new.to_csv(cn, index=False)
os.replace(dn, dn.replace('.csv', '.orig_ids.csv'))
first = True
for ch in pd.read_csv(dn.replace('.csv', '.orig_ids.csv'), dtype={'roman_source_id': str}, chunksize=2_000_000):
    ch['roman_source_id'] = ch.roman_source_id.map(lut).fillna(ch.roman_source_id)
    ch.to_csv(dn, index=False, mode='w' if first else 'a', header=first); first = False
print('rewrote', cn, dn)
