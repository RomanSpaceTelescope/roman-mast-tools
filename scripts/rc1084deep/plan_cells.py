"""Plan the romancal skycell run over a box: which skycells, which L2 inputs,
grouped into blocks (one SLURM node each).

    python plan_cells.py INPUTS_CSV L2_DIR FILTER RA DEC WIDTH_ARCMIN HEIGHT_ARCMIN OUT_JSON [--block 3]

INPUTS_CSV = roman-mosaic mosaic_inputs.csv of the part-1 run (only used=True inputs).
A skycell is kept when any part of it lies in the box (centre within box + half a cell).
Blocks = BLOCKxBLOCK neighbouring cells of the same projection region (name '<reg>x<NN>y<MM>').
"""
import argparse, csv, json, os, re
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument('inputs_csv'); ap.add_argument('l2_dir'); ap.add_argument('filter')
ap.add_argument('ra', type=float); ap.add_argument('dec', type=float)
ap.add_argument('w', type=float); ap.add_argument('h', type=float); ap.add_argument('out')
ap.add_argument('--block', type=int, default=3)
ap.add_argument('--workers', type=int, default=16)
a = ap.parse_args()


def matches(f):
    import roman_datamodels as rdm
    import romancal.skycell.match as sm
    with rdm.open(f) as dm:
        return f, [int(i) for i in sm.find_skycell_matches(dm.meta.wcs)]


rows = [r for r in csv.DictReader(open(a.inputs_csv)) if r['used'] == 'True']
filt = a.filter.lower()
files = sorted({f"{a.l2_dir}/r{r['visit_id']}_{int(r['exposure']):04d}_wfi{int(r['in_sca']):02d}_{filt}_cal.asdf"
                for r in rows})
files = [f for f in files if os.path.exists(f)]
print(len(files), 'used inputs', flush=True)
cell_files = defaultdict(list)
with ProcessPoolExecutor(a.workers) as ex:
    for f, idx in ex.map(matches, files, chunksize=8):
        for i in idx:
            cell_files[i].append(f)

import romancal.skycell.skymap as sc
idx = sorted(cell_files)
cells = sc.SkyCells(np.array(idx))
cosd = np.cos(np.radians(a.dec))
half = 5000 * 0.055 / 60 / 2            # arcmin, half a cell
keep = []
for i, name, (ra, dec) in zip(idx, cells.names, cells.radec_centers):
    dx = ((ra - a.ra + 180) % 360 - 180) * cosd * 60
    dy = (dec - a.dec) * 60
    if abs(dx) <= a.w / 2 + half and abs(dy) <= a.h / 2 + half:
        keep.append(dict(index=i, name=name, ra=float(ra), dec=float(dec), files=sorted(cell_files[i])))
blocks = defaultdict(list)
for c in keep:
    m = re.match(r'(.+)x(\d+)y(\d+)$', c['name'])
    blocks[(m.group(1), int(m.group(2)) // a.block, int(m.group(3)) // a.block)].append(c)
out = [dict(block=k, region=r, cells=v, n_files=len({f for c in v for f in c['files']}))
       for k, ((r, _, _), v) in enumerate(sorted(blocks.items()))]
json.dump(dict(filter=a.filter, box=[a.ra, a.dec, a.w, a.h], blocks=out), open(a.out, 'w'), indent=1)
nf = [len(c['files']) for c in keep]
print(f"{len(keep)} skycells in {len(out)} blocks; inputs per cell median {np.median(nf):.0f} max {max(nf)}; "
      f"unique inputs per block median {np.median([b['n_files'] for b in out]):.0f}", flush=True)
