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
new = pd.read_csv(cn, usecols=['roman_source_id', 'ra', 'dec'], dtype={'roman_source_id': str})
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
clash = ~ok & pd.Series(ids).isin(oldset).values
ids[clash] = [s + '_n' for s in ids[clash]]
assert len(set(ids)) == len(ids), 'duplicate ids after carry-over'
m = pd.DataFrame({'new_id': new.roman_source_id.values, 'id': ids, 'carried': ok,
                  'sep_arcsec': np.where(ok, d1, np.nan)})
m.to_csv(f'{a.new}/{a.prefix}_id_map.csv', index=False)
print(f'{ok.sum()} of {len(new)} new sources take an old id ({ok.sum() / len(old):.1%} of {len(old)} old); '
      f'{clash.sum()} renamed _n; sep p50/p99 {np.nanpercentile(m.sep_arcsec, [50, 99]).round(4)}')
lut = {a: b for a, b in zip(m.new_id, m.id) if a != b}


def swap_first_column(path):
    """Replace the first CSV field (roman_source_id, no quotes/commas in IAU names) line by line."""
    orig = path.replace('.csv', '.orig_ids.csv')
    os.replace(path, orig)
    n = 0
    with open(orig) as fi, open(path + '.tmp', 'w') as fo:
        fo.write(fi.readline())
        for line in fi:
            k, sep, rest = line.partition(',')
            if k in lut:
                line = lut[k] + sep + rest; n += 1
            fo.write(line)
    os.replace(path + '.tmp', path)
    print('rewrote', path, n, 'ids changed')


swap_first_column(cn)
swap_first_column(dn)
