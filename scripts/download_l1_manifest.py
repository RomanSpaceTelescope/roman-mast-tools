"""Download the uncal files listed in a roman-l1-batch manifest (no calibration).
usage: download_l1_manifest.py MANIFEST DEST_DIR [WORKERS]"""
import json, os, sys
from concurrent.futures import ThreadPoolExecutor
import roman_mast, roman_l1_batch as b
man, dest = sys.argv[1], sys.argv[2]
nw = int(sys.argv[3]) if len(sys.argv) > 3 else 4
names = [json.loads(l)['filename'] for l in open(man)
         if json.loads(l)['type'] == 'sca_file']
m = roman_mast.connect()
def go(n):
    if os.path.exists(os.path.join(dest, n)):
        return n, 'exists'
    b._download(m, n, dest); return n, 'ok'
with ThreadPoolExecutor(nw) as ex:
    for i, (n, s) in enumerate(ex.map(go, names), 1):
        print(f'{i}/{len(names)} {s} {n}', flush=True)
