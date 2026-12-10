"""Calibrate one MAST L1 ramp with an OLD romancal (1.0.3 venv), whose schemas
predate the current L1 format. Makes a compatibility copy in SCRATCH with the
SAME file name (so the products keep their normal names):
  1. top tag wfi_science_raw-2.2.0 -> 2.0.0 (same length, blocks don't move)
  2. meta.guide_star.guide_mode 'WIM' -> 'WIM-TRACK' (old enum; no step reads it)
ASDF schema validation is switched off. Pixels are not touched.
usage: <rc103 python> -I run_rc103_novalidate.py UNCAL OUT_DIR SCRATCH"""
import os, sys, asdf
src, out, scratch = sys.argv[1:4]
cfg = asdf.get_config(); cfg.validate_on_read = False; cfg.validate_on_save = False
os.makedirs(scratch, exist_ok=True); os.makedirs(out, exist_ok=True)
name = os.path.basename(src)
tmp = os.path.join(scratch, 'retag_' + name); fixed = os.path.join(scratch, name)
d = bytearray(open(src, 'rb').read()); i = d.find(b'\n...')
d[:i] = bytes(d[:i]).replace(b'wfi_science_raw-2.2.0', b'wfi_science_raw-2.0.0')
open(tmp, 'wb').write(d); del d
with asdf.open(tmp, lazy_load=False, memmap=False) as af:
    g = af.tree['roman']['meta']['guide_star']
    print('guide_mode', g.get('guide_mode'), '-> WIM-TRACK', flush=True)
    if g.get('guide_mode') == 'WIM':
        g['guide_mode'] = 'WIM-TRACK'
    af.write_to(fixed)
os.remove(tmp)
from romancal.pipeline import ExposurePipeline
ExposurePipeline.call(fixed, output_dir=out, save_results=True)
os.remove(fixed)
