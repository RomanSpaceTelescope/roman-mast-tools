#!/usr/bin/env python
"""Merge per-SCA roman-phot runs (slurm/lflat1006_phot_sca.sbatch) into one exposure folder.

<root>/_sca/scaNN/01006/exposures/<label>/  (18 of them, one SCA each)
        -> <root>/01006/exposures/<label>/   (same file names as a whole-exposure run)

CSV tables are concatenated (summary sorted by sca); per-SCA files (sca??_* , overlays/) are copied;
exposure-level files with one copy per run (metadata.csv, nea.csv) are taken from the first SCA.
The merged {label}_timing.json is written LAST, holding every SCA's timing, so it keeps its
"exposure done" meaning. An exposure is merged only when all expected SCAs have finished.

    python slurm/lflat1006_merge_sca.py ROOT [--scas 1-18] [--dry-run]
"""
import argparse, glob, json, os, shutil
import pandas as pd

CONCAT = ['point_sources', 'sources', 'summary', 'extended_sources', 'bright_stars', 'artifacts']
FIRST = ['metadata', 'nea']


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('root'); ap.add_argument('--scas', default='1-18'); ap.add_argument('--dry-run', action='store_true')
    a = ap.parse_args()
    from roman_mast import parse_int_spec
    scas = sorted(parse_int_spec(a.scas))
    labels = {}
    for s in scas:
        for t in glob.glob(f'{a.root}/_sca/sca{s:02d}/*/exposures/*/*_timing.json'):
            d = os.path.dirname(t); labels.setdefault(os.path.relpath(d, f'{a.root}/_sca/sca{s:02d}'), {})[s] = d
    n_done = n_wait = 0
    for rel, by in sorted(labels.items()):
        out = os.path.join(a.root, rel); lab = os.path.basename(rel)
        if os.path.exists(f'{out}/{lab}_timing.json'):
            continue
        if len(by) < len(scas):
            n_wait += 1; continue
        n_done += 1
        print(f'merge {lab}: {len(by)} SCAs -> {out}')
        if a.dry_run: continue
        os.makedirs(out, exist_ok=True)
        for k in CONCAT:
            parts = [f'{d}/{lab}_{k}.csv' for d in by.values() if os.path.exists(f'{d}/{lab}_{k}.csv')]
            if parts:
                df = pd.concat([pd.read_csv(p) for p in parts], ignore_index=True)
                if k == 'summary' and 'sca' in df: df = df.sort_values('sca')
                df.to_csv(f'{out}/{lab}_{k}.csv.part', index=False); os.replace(f'{out}/{lab}_{k}.csv.part', f'{out}/{lab}_{k}.csv')
        first = by[scas[0]]
        for k in FIRST:
            if os.path.exists(f'{first}/{lab}_{k}.csv'): shutil.copy(f'{first}/{lab}_{k}.csv', out)
        for s, d in by.items():
            for f in glob.glob(f'{d}/{lab}_sca{s:02d}_*'): shutil.copy(f, out)
            for f in glob.glob(f'{d}/overlays/*sca{s:02d}*'):
                os.makedirs(f'{out}/overlays', exist_ok=True); shutil.copy(f, f'{out}/overlays/')
        tim = {'exp_label': lab, 'merged_from': {f'sca{s:02d}': d for s, d in by.items()}, 'scas': []}
        for s, d in sorted(by.items()):
            j = json.load(open(f'{d}/{lab}_timing.json')); tim['scas'] += j.get('scas', [])
        json.dump(tim, open(f'{out}/{lab}_timing.json', 'w'), indent=1)
    print(f'merged {n_done}, waiting for SCAs {n_wait}')


if __name__ == '__main__':
    main()
