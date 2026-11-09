"""Top-N stars by SNR from the snapshot star list (point sources only: saturated stars
are in roman-phot's bright-star table, not here).

    python -I select_top_snr.py DETECTIONS.parquet STARS.csv N OUT.csv

SNR per star = median over filters of its median aper_dumo flux / err. Also writes
OUT_counts.csv (stars per SCA x filter).
"""
import sys
import pandas as pd

det, stars, n, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
keep = set(pd.read_csv(stars).roman_source_id.astype(str))
d = pd.read_parquet(det, columns=['roman_source_id', 'filter', 'sca', 'flux_aper_dumo', 'flux_aper_dumo_err'])
d = d[d.roman_source_id.isin(keep) & (d.flux_aper_dumo_err > 0)]
d['snr'] = d.flux_aper_dumo / d.flux_aper_dumo_err
per = d.groupby(['roman_source_id', 'filter']).snr.median().groupby('roman_source_id').median()
top = per.sort_values(ascending=False).head(n)
pd.DataFrame(dict(roman_source_id=top.index, snr=top.values)).to_csv(out, index=False)
sel = d[d.roman_source_id.isin(top.index)]
c = sel.groupby(['sca', 'filter']).roman_source_id.nunique().unstack()
c.to_csv(out.replace('.csv', '_counts.csv'))
print(f'{len(keep)} snapshot stars, {per.size} with detections; top {n}: SNR {top.min():.0f}-{top.max():.0f}')
print(c.to_string())
