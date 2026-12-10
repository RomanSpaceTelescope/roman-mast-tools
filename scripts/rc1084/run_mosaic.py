"""romancal MosaicPipeline on one skycell. VARIANT:
  rc_default : raw L2, pipeline defaults (skymatch match, subtract=False; drizzle pixfrac 1)
  rc_raw_sub : raw L2, skymatch match + subtract=True, pixfrac 0.7
  rc_ours    : corrected L2 (correct_l2.py: selfcal strong + overlap offsets + GW corners), skymatch skipped, pixfrac 0.7
All: resample on the skycell grid (0.055"/px), outlier detection on, source catalog skipped, on_disk."""
import sys, os, json, glob, time
from romancal.associations.skycell_asn import skycell_asn
from romancal.pipeline import MosaicPipeline

files_json, variant, out_dir = sys.argv[1:4]
corr_dir = sys.argv[4] if len(sys.argv) > 4 else None
sel = json.load(open(files_json))
cell = sel['skycell']
files = sel['files']
if variant == 'rc_ours':
    files = [os.path.join(corr_dir, os.path.basename(f)) for f in files]
    files = [f for f in files if os.path.exists(f)]
os.makedirs(out_dir, exist_ok=True); os.chdir(out_dir)
skycell_asn(files, 'r01084', 'full')
asn = [a for a in glob.glob('r01084*_full_*.json') if cell in a]
for a in glob.glob('r01084*_full_*.json'):
    if a not in asn:
        os.remove(a)
assert len(asn) == 1, asn
print(variant, cell, len(files), 'inputs, asn', asn[0], flush=True)
steps = {'source_catalog': {'skip': True}}
if variant == 'rc_default':
    pass
elif variant == 'rc_raw_sub':
    steps.update(skymatch={'subtract': True}, resample={'pixfrac': 0.7}, outlier_detection={'pixfrac': 0.7})
elif variant == 'rc_ours':
    steps.update(skymatch={'skip': True}, resample={'pixfrac': 0.7}, outlier_detection={'pixfrac': 0.7})
else:
    raise SystemExit(f'unknown variant {variant}')
t0 = time.time()
MosaicPipeline.call(asn[0], save_results=True, on_disk=True, resample_on_skycell=True, steps=steps)
print(variant, 'done in', round((time.time() - t0) / 60, 1), 'min', flush=True)
