"""romancal MosaicPipeline on one skycell from corrected L2 (run by run_block.py).

    python run_cell.py FILES_JSON OUT_DIR PIXFRAC
"""
import glob, json, os, sys, time
from romancal.associations.skycell_asn import skycell_asn
from romancal.pipeline import MosaicPipeline

files_json, out_dir, pixfrac = sys.argv[1], sys.argv[2], float(sys.argv[3])
sel = json.load(open(files_json))
cell = sel['skycell']
os.chdir(out_dir)
skycell_asn(sel['files'], 'r01084', 'full')
asn = [x for x in glob.glob('r01084*_full_*_asn.json') if cell in x]
for x in glob.glob('r01084*_full_*_asn.json'):
    if x not in asn:
        os.remove(x)
assert len(asn) == 1, asn
print(cell, len(sel['files']), 'inputs', asn[0], flush=True)
steps = dict(source_catalog={'skip': True}, skymatch={'skip': True},
             resample={'pixfrac': pixfrac}, outlier_detection={'pixfrac': pixfrac})
t0 = time.time()
MosaicPipeline.call(asn[0], save_results=True, on_disk=True, resample_on_skycell=True, steps=steps)
print(cell, 'done in', round((time.time() - t0) / 60, 1), 'min', flush=True)
