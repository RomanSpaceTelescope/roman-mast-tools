"""Median (good pixels, DQ == 0) and normalisation metadata of every CRDS WFI imaging flat in a context
with USEAFTER >= --since, per (SCA, filter). Downloads into $CRDS_PATH (kept: the cache is shared).

python -I scripts/ice_reproc1043/flat_medians.py list  --context roman_0104.pmap --out DIR
python -I scripts/ice_reproc1043/flat_medians.py run   --out DIR          # SLURM array: SLURM_ARRAY_TASK_ID/COUNT
python -I scripts/ice_reproc1043/flat_medians.py merge --out DIR
"""
import argparse
import glob
import os
import re
import numpy as np
import pandas as pd


def list_flats(context, since):
    import crds
    rmap = crds.get_cached_mapping(context).get_imap('wfi').get_rmap('flat')
    text = open(crds.locate_mapping(rmap.name, 'roman')).read()
    rows = []
    for det, filt, body in re.findall(r"\('(WFI\d\d)', '(F\d+)'\) : UseAfter\(\{(.*?)\}\)", text, re.S):
        for ua, f in re.findall(r"'([\d\- :]+)' : '(roman_wfi_flat_\d+\.asdf)'", body):
            rows.append({'sca': int(det[3:]), 'filter': filt, 'useafter': ua, 'file': f})
    d = pd.DataFrame(rows)
    # keep the flat in force at `since` too (the last one before it)
    d = d.sort_values(['sca', 'filter', 'useafter'])
    nxt = d.groupby(['sca', 'filter']).useafter.shift(-1)
    keep = d[(d.useafter >= since) | (nxt > since)]       # in force at or after `since`
    return keep.reset_index(drop=True)


def measure(path):
    import asdf
    with asdf.open(path) as a:
        m = a['roman']
        d, q = np.asarray(m['data'], np.float64), np.asarray(m['dq'])
        good = (q == 0) & np.isfinite(d)
        meta = m['meta']
        out = {'median': float(np.median(d[good])), 'mean': float(d[good].mean()),
               'good_frac': float(good.mean())}
        for i in range(4):                                   # 1022-px cells (4088 / 4)
            for j in range(4):
                s = (slice(1022 * i, 1022 * (i + 1)), slice(1022 * j, 1022 * (j + 1)))
                out[f'med_y{i}_x{j}'] = float(np.median(d[s][good[s]]))
        for k in ('ice_norm', 'lflat_corr', 'pivot_rescale', 'baseline_pass', 'ice_model'):
            out[k] = meta.get(k)
        out['pedigree'] = meta.get('pedigree')
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('step', choices=['list', 'run', 'merge'])
    ap.add_argument('--context', default='roman_0104.pmap')
    ap.add_argument('--since', default='2026-09-24')
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    os.makedirs(f'{a.out}/parts', exist_ok=True)
    if a.step == 'list':
        d = list_flats(a.context, a.since)
        d.to_csv(f'{a.out}/flats.csv', index=False)
        print(len(d), 'flat entries,', d.file.nunique(), 'files')
        return
    if a.step == 'merge':
        p = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(f'{a.out}/parts/*.csv'))])
        d = pd.read_csv(f'{a.out}/flats.csv').merge(p, on='file', how='left')
        d.to_csv(f'{a.out}/flat_medians.csv', index=False)
        print(len(d), 'rows,', d['median'].isna().sum(), 'missing')
        return
    import crds
    from crds.client import api
    files = sorted(pd.read_csv(f'{a.out}/flats.csv').file.unique())
    i, n = int(os.environ['SLURM_ARRAY_TASK_ID']), int(os.environ['SLURM_ARRAY_TASK_COUNT'])
    mine = files[i::n]
    api.dump_references(a.context, baserefs=mine)
    rows = []
    for f in mine:
        path = crds.locate_file(f, 'roman')
        rows.append({'file': f, **measure(path)})
        print(f, rows[-1]['median'], rows[-1]['ice_norm'], flush=True)
    pd.DataFrame(rows).to_csv(f'{a.out}/parts/part_{i:03d}.csv', index=False)


if __name__ == '__main__':
    main()
