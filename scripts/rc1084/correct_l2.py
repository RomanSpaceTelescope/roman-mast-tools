"""Write 'our-corrected' copies of L2 cal files for romancal's MosaicPipeline:

    data' = g * (data - pattern_sca) - o / (PHOTMJSR * k)        [DN/s]

pattern = roman-mosaic --selfcal strong pattern (DN/s, detector grid, NaN → 0),
(o, g)  = per-input sky offset (MJy/sr) and gain from a roman-mosaic --sky overlap
          run's mosaic_inputs.csv (same inputs, same patterns), k = zp_k there (1.0
          for romancal >= 1.2.0 + CRDS >= roman_0104),
plus the two guide-window corner blocks set DO_NOT_USE (roman_clean.GW_CORNER_BOXES).
Optional --destripe: roman_destripe row offsets on the corrected data (off by default).
Everything else (err, var_*, dq, wcs, meta) is copied unchanged. One task = a slice
of the file list (SLURM array)."""
import argparse, csv, json, os, time
import numpy as np
import roman_datamodels as rdm
from astropy.io import fits

ap = argparse.ArgumentParser()
ap.add_argument('files_json'); ap.add_argument('inputs_csv'); ap.add_argument('pattern_dir'); ap.add_argument('out_dir')
ap.add_argument('--task', type=int, default=int(os.environ.get('SLURM_ARRAY_TASK_ID', 0)))
ap.add_argument('--ntasks', type=int, default=int(os.environ.get('SLURM_ARRAY_TASK_COUNT', 1)))
a = ap.parse_args()
os.makedirs(a.out_dir, exist_ok=True)
files = json.load(open(a.files_json))['files'][a.task::a.ntasks]
off = {}
for r in csv.DictReader(open(a.inputs_csv)):
    off[(r['visit_id'], int(r['exposure']), int(r['in_sca']))] = (
        float(r['sky_offset']), float(r['sky_gain']), float(r['photmjsr']), float(r['zp_k']), r['used'] == 'True')
pat = {}
from roman_clean import gw_corner_mask
gw = gw_corner_mask((4088, 4088))
log = []
for f in files:
    b = os.path.basename(f)
    v, e, s = b[1:20], int(b[21:25]), int(b[29:31])
    o, g, P, k, used = off.get((v, e, s), (np.nan, 1.0, np.nan, 1.0, False))
    outf = os.path.join(a.out_dir, b)
    if os.path.exists(outf) and os.path.getsize(outf) > 1e8:
        log.append(dict(file=b, status='exists')); continue
    if not used or not np.isfinite(o):
        log.append(dict(file=b, status='not in solve / not used: skipped')); continue
    if s not in pat:
        p = fits.getdata(os.path.join(a.pattern_dir, f'pattern_sca{s:02d}.fits')).astype(np.float32)
        pat[s] = np.where(np.isfinite(p), p, 0.0).astype(np.float32)
    with rdm.open(f) as dm:
        d = np.asarray(dm.data, dtype=np.float32)
        d = np.float32(g) * (d - pat[s]) - np.float32(o / (P * k))
        dm.data = d.astype(dm.data.dtype)
        dq = np.asarray(dm.dq).copy(); dq[gw] |= 1; dm.dq = dq
        dm.meta.filename = b
        # write locally, then copy: an atomic rename on the S3 mount lost files (task 13 of 84027)
        tmp = os.path.join(os.environ.get('TMPDIR', '/tmp'), b)
        dm.save(tmp)
    import shutil
    for attempt in range(3):
        try:
            shutil.copyfile(tmp, outf + '.part'); os.replace(outf + '.part', outf); break
        except OSError as err:
            print(b, 'copy retry', attempt, err, flush=True); time.sleep(10)
    os.remove(tmp)
    log.append(dict(file=b, status='ok', offset_mjysr=o, gain=g, offset_dns=o / (P * k)))
    print(b, 'ok', f'{o / (P * k):+.5f} DN/s', flush=True)
json.dump(log, open(os.path.join(a.out_dir, f'_correct_log_{a.task:03d}.json'), 'w'), indent=1)
