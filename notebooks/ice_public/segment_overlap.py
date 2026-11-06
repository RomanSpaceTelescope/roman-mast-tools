"""How many stars are seen in both pointing segments (PA_V3 276.65 before EP4 P2,
250.88 from EP4 P2 on)? Point detections of a star list, per filter and SCA.

    python segment_overlap.py DETECTIONS.csv STARS.csv OUT_DIR

Also writes stars_both_segments.csv: the stars with >= 7 bands in each segment (the
star list for test C, roman-trend --segments none --sources).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def segment(exp_label):
    # visit id digits 6-7 = execution plan (03 = EP3, 04 = EP4), 8-10 = pass
    ep, ps = exp_label.str[5:7].astype(int), exp_label.str[7:10].astype(int)
    return np.where((ep == 4) & (ps >= 2), 2, 1)


def main():
    det, stars, out = sys.argv[1], sys.argv[2], Path(sys.argv[3])
    out.mkdir(parents=True, exist_ok=True)
    keep = set(pd.read_csv(stars).roman_source_id)
    parts = []
    for c in pd.read_csv(det, usecols=['roman_source_id', 'exp_label', 'filter', 'sca', 'kind'],
                         chunksize=2_000_000):
        c = c[(c.kind == 'point') & c.roman_source_id.isin(keep)]
        c = c.assign(seg=segment(c.exp_label))
        parts.append(c.drop_duplicates(['roman_source_id', 'filter', 'seg', 'sca']))
    d = pd.concat(parts).drop_duplicates(['roman_source_id', 'filter', 'seg', 'sca'])
    # per star x filter: segments it is seen in
    s = d.groupby(['roman_source_id', 'filter']).seg.agg(lambda x: tuple(sorted(set(x))))
    tab = s.groupby('filter').value_counts().unstack(fill_value=0)
    tab.columns = ['only seg 1' if c == (1,) else 'only seg 2' if c == (2,) else 'both'
                   for c in tab.columns]
    tab['both_frac'] = tab['both'] / tab.sum(axis=1)
    tab.to_csv(out / 'segment_overlap_filters.csv')
    print(tab.to_string())
    # bands per star in each segment
    nb = d.groupby(['roman_source_id', 'seg'])['filter'].nunique().unstack(fill_value=0)
    nb.columns = [f'n_bands_seg{c}' for c in nb.columns]
    nb.to_csv(out / 'segment_bands_per_star.csv')
    sel = (nb.n_bands_seg1 >= 7) & (nb.get('n_bands_seg2', 0) >= 7)
    nb[sel].reset_index()[['roman_source_id']].to_csv(out / 'stars_both_segments.csv', index=False)
    for k in (1, 7, 8):
        print(f'stars with >= {k} bands in both segments:',
              int(((nb.n_bands_seg1 >= k) & (nb.get('n_bands_seg2', 0) >= k)).sum()), 'of', len(nb))
    # per SCA in segment 1: fraction of its stars also seen (any SCA) in segment 2
    both = s[s.apply(len) == 2].reset_index()[['roman_source_id', 'filter']]
    both['both'] = True
    d1 = d[d.seg == 1].merge(both, on=['roman_source_id', 'filter'], how='left')
    fr = d1.groupby(['filter', 'sca']).both.apply(lambda x: x.fillna(False).mean()).unstack()
    fr.to_csv(out / 'segment_overlap_scas.csv')
    print('fraction of segment-1 stars also seen in segment 2, per SCA (F158):')
    print(fr.loc['f158'].round(2).to_string() if 'f158' in fr.index else fr.round(2))


if __name__ == '__main__':
    main()
