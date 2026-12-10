"""Pick the romancal skycell at the 1084 crop centre and list the F158 L2
files that touch it (romancal's own find_skycell_matches)."""
import sys, glob, os, json, csv
import numpy as np
import roman_datamodels as rdm
import romancal.skycell.skymap as sc
import romancal.skycell.match as sm

l2dir, inputs_csv, out = sys.argv[1:4]
ra0, dec0 = 264.3505, 73.1844
names = sorted({os.path.basename(f).split('_')[3] for f in glob.glob(f'{l2dir}/../l3/*_f158_coadd.asdf')})
cells = sc.SkyCells.from_names(names)
hit = [n for n, c in zip(cells.names, cells.wcs) if 0 <= c.world_to_pixel_values(ra0, dec0)[0] < 5000
       and 0 <= c.world_to_pixel_values(ra0, dec0)[1] < 5000]
cell = hit[0]
idx = int(sc.SkyCells.from_names([cell]).indices[0])
print('skycell', cell, 'index', idx, 'centre', sc.SkyCells.from_names([cell]).radec_centers)
rows = list(csv.DictReader(open(inputs_csv)))
files = sorted({f"{l2dir}/r{r['visit_id']}_{int(r['exposure']):04d}_wfi{int(r['in_sca']):02d}_f158_cal.asdf" for r in rows})
keep = []
for f in files:
    with rdm.open(f) as dm:
        if idx in list(sm.find_skycell_matches(dm.meta.wcs)):
            keep.append(f)
print(len(files), 'crop inputs;', len(keep), 'touch', cell)
json.dump(dict(skycell=cell, index=idx, files=keep), open(out, 'w'), indent=1)
