#!/usr/bin/env python
"""Keep only the SCA files named in a CSV (column 'filename') from a
roman-l1-batch manifest, renumber index/task for --chunk, write a new one.
usage: filter_manifest.py FULL_MANIFEST CSV OUT_MANIFEST CHUNK"""
import csv, sys
import roman_l1_batch as b
full, csv_path, out, chunk = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
want = {r['filename'] for r in csv.DictReader(open(csv_path))}
hdr, items = b.read_manifest(full)
keep = [it for it in items if it['filename'] in want]
missing = want - {it['filename'] for it in keep}
for i, it in enumerate(keep):
    it['index'], it['task'] = i, i // chunk
hdr.update(chunk=chunk, n_items=len(keep), n_tasks=-(-len(keep) // chunk))
b.write_manifest(out, hdr, keep)
print(f'kept {len(keep)}/{len(want)} CSV files; {len(missing)} not on MAST L1; tasks={hdr["n_tasks"]}', file=sys.stderr)
print(hdr['n_tasks'])
