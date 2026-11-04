#!/usr/bin/env python
"""A derived release: a public release with a star-calibrated mode-amplitude shift
from roman_ice_phase.py (variant with `modes`) added to every superpixel's amplitudes.
Same reader code (copied), same everything else; MANIFEST records the source,
the fit and the shift. Load with `roman-ice-public ... --version PATH`.

    python -I make_derived_release.py FIT_JSON PHASE_JSON OUT_DIR [--source v3]
"""
import argparse
import hashlib
import json
import os
import shutil
import sys

import h5py
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import roman_ice_public as rip      # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument('fit_json')
ap.add_argument('phase_json')
ap.add_argument('out_dir')
ap.add_argument('--source', default='v3')
a = ap.parse_args()

fit = json.load(open(a.fit_json))
cfg = json.load(open(a.phase_json))
v = cfg['variants'][fit['variant']]
nm = v['modes']
src = os.path.join(rip.RELEASE_ROOT, a.source)
man = json.load(open(os.path.join(src, 'MANIFEST.json')))
os.makedirs(a.out_dir, exist_ok=True)
h5 = os.path.join(a.out_dir, man['file'].replace('.h5', f"_{fit['variant']}.h5"))
shutil.copyfile(os.path.join(src, man['file']), h5 + '.part')
with h5py.File(h5 + '.part', 'r+') as f:
    amp = f['reflectance/amplitudes']
    A = amp[()]
    ok = f['superpixels/reportable'][()].astype(bool)
    rms = np.sqrt(np.mean(np.abs(A[ok]) ** 2, axis=0))      # as roman_ice_phase
    p = np.asarray(fit['params'])[-2 * nm:]
    d = np.zeros(A.shape[1], complex)
    d[:nm] = (p[:nm] + 1j * p[nm:]) * rms[:nm]
    amp[...] = A + d[None, :]
    f.attrs['derived_note'] = (f"{a.source} + star-calibrated amplitude shift "
                               f"({fit['variant']}, fold {fit['fold']}) from {a.fit_json}")
os.replace(h5 + '.part', h5)
for name in man['code']:
    dst = os.path.join(a.out_dir, name)
    if not os.path.exists(dst):
        shutil.copyfile(os.path.join(src, name), dst)   # copy2 fails on the NFS mount (xattrs)
sha = hashlib.sha256()
with open(h5, 'rb') as f:
    for chunk in iter(lambda: f.read(1 << 24), b''):
        sha.update(chunk)
man.update(version=f"{a.source}_{fit['variant']}", file=os.path.basename(h5), sha256=sha.hexdigest(),
           derived_from=a.source, derived_fit=os.path.abspath(a.fit_json),
           derived_variant=fit['variant'], derived_params=fit['params'],
           derived_shift=[[float(x.real), float(x.imag)] for x in d], mode_rms=rms.tolist(),
           note=f"{a.source} with the {fit['variant']} amplitude shift (stars + RCS joint fit, "
                f"roman_ice_phase.py); NOT a car-190 release")
json.dump(man, open(os.path.join(a.out_dir, 'MANIFEST.json'), 'w'), indent=1)
print('shift', np.round(d, 4))
print('wrote', a.out_dir)
