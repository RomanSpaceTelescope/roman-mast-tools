"""One block of skycells on one node: correct the L2 inputs onto local NVMe once,
then run romancal's MosaicPipeline on each cell of the block side by side.

    python run_block.py PLAN_JSON BLOCK INPUTS_CSV PATTERN_DIR OUT_DIR [--par N] [--workers N] [--cells NAME,...]

BLOCK = block number in PLAN_JSON (default: $SLURM_ARRAY_TASK_ID).

Correction of each L2 (same order as roman-mosaic's loader, so our mosaic and this one
share one sky solution):
    d1 = data - pattern_sca                         (selfcal strong pattern, DN/s)
    d2 = d1 - row_offsets(d1)                       (--destripe, roman_destripe defaults)
    d' = g * d2 - o / (PHOTMJSR * k)                (overlap sky offset o [MJy/sr], gain g)
plus DO_NOT_USE on the GW corner blocks and the outer EDGE_TRIM rows/columns.
romancal: skymatch skipped, outlier_detection + resample pixfrac 0.7, 0.055"/px skycell,
source_catalog skipped, on_disk with its temp files on local NVMe.
"""
import argparse, csv, glob, json, os, shutil, subprocess, sys, time
from concurrent.futures import ProcessPoolExecutor

EDGE_TRIM = 7
PIXFRAC = 0.7

ap = argparse.ArgumentParser()
ap.add_argument('plan'); ap.add_argument('block', nargs='?', type=int,
                                         default=int(os.environ.get('SLURM_ARRAY_TASK_ID', 0)))
ap.add_argument('inputs_csv'); ap.add_argument('pattern_dir'); ap.add_argument('out_dir')
ap.add_argument('--par', type=int, default=None, help='cells at once (default: all of the block)')
ap.add_argument('--workers', type=int, default=24, help='correction processes')
ap.add_argument('--cells', default=None, help='only these cell names (pilot)')
ap.add_argument('--scratch', default=os.environ.get('SCRATCH_DIR', '/scratch'))
a = ap.parse_args()


def correct(job):
    """Write the corrected copy of one L2 file; returns a log dict."""
    f, outf, o, g, P, k, pat_path = job
    import numpy as np
    import roman_datamodels as rdm
    from astropy.io import fits
    from roman_fits import stack_dq_classes
    from roman_destripe import row_offsets
    from roman_destripe import destripe_kwargs
    if os.path.exists(outf):
        return dict(file=os.path.basename(f), status='exists')
    # F087 has no selfcal pattern by design (same as roman-mosaic): no pattern = subtract nothing
    p = fits.getdata(pat_path).astype(np.float32) if os.path.exists(pat_path) else np.zeros((4088, 4088), np.float32)
    p = np.where(np.isfinite(p), p, 0.0).astype(np.float32)
    with rdm.open(f) as dm:
        d = np.asarray(dm.data, dtype=np.float32) - p
        dq = np.asarray(dm.dq).copy()
        bad, jump = stack_dq_classes(dq, d)       # incl. GW corner boxes
        off, _ = row_offsets(d, ~bad & ~jump, **destripe_kwargs(True, None))
        d -= off[:, None].astype(np.float32)
        d = np.float32(g) * d - np.float32(o / (P * k))
        dm.data = d.astype(dm.data.dtype)
        from roman_clean import gw_corner_mask
        dq[gw_corner_mask(dq.shape)] |= 1
        e = EDGE_TRIM
        edge = np.zeros(dq.shape, bool)
        edge[:e] = edge[-e:] = True
        edge[:, :e] = edge[:, -e:] = True
        dq[edge] |= 1
        dm.dq = dq
        dm.meta.filename = os.path.basename(f)
        dm.save(outf + '.part.asdf')
    os.replace(outf + '.part.asdf', outf)
    return dict(file=os.path.basename(f), status='ok', offset_dns=o / (P * k), gain=g,
                destripe_rms=float(np.std(off)))


plan = json.load(open(a.plan))
blk = plan['blocks'][a.block]
cells = blk['cells']
if a.cells:
    want = set(a.cells.split(','))
    cells = [c for c in cells if c['name'] in want]
filt = plan['filter'].lower()
job = os.environ.get('SLURM_JOB_ID', str(os.getpid()))
work = os.path.join(a.scratch, f'rc_{job}_{a.block}')
indir = os.path.join(work, 'in')
os.makedirs(indir, exist_ok=True)
os.makedirs(a.out_dir, exist_ok=True)
t0 = time.time()
print(f"block {a.block}: {len(cells)} cell(s) {[c['name'] for c in cells]}, work {work}", flush=True)

off = {}
for r in csv.DictReader(open(a.inputs_csv)):
    off[(r['visit_id'], int(r['exposure']), int(r['in_sca']))] = (
        float(r['sky_offset']), float(r['sky_gain']), float(r['photmjsr']), float(r['zp_k']),
        r['used'] == 'True')
files = sorted({f for c in cells for f in c['files']})
jobs = []
for f in files:
    b = os.path.basename(f)
    v, e, s = b[1:20], int(b[21:25]), int(b[29:31])
    o, g, P, k, used = off.get((v, e, s), (None,) * 4 + (False,))
    if not used:
        continue
    jobs.append((f, os.path.join(indir, b), o, g, P, k,
                 os.path.join(a.pattern_dir, f'pattern_sca{s:02d}.fits')))
with ProcessPoolExecutor(a.workers) as ex:
    log = list(ex.map(correct, jobs, chunksize=2))
t1 = time.time()
print(f"corrected {len(log)} inputs in {(t1 - t0) / 60:.1f} min", flush=True)

here = os.path.dirname(os.path.abspath(__file__))


def run_cell(c):
    cdir = os.path.join(work, c['name'])
    os.makedirs(cdir, exist_ok=True)
    loc = [os.path.join(indir, os.path.basename(f)) for f in c['files']]
    loc = [f for f in loc if os.path.exists(f)]
    json.dump(dict(skycell=c['name'], files=loc), open(os.path.join(cdir, 'files.json'), 'w'))
    env = dict(os.environ, TMPDIR=cdir, OMP_NUM_THREADS='2', OPENBLAS_NUM_THREADS='2',
               MKL_NUM_THREADS='2')
    logf = os.path.join(cdir, 'pipeline.log')
    t = time.time()
    with open(logf, 'w') as lf:
        rc = subprocess.call(['/usr/bin/time', '-v', sys.executable, os.path.join(here, 'run_cell.py'),
                              os.path.join(cdir, 'files.json'), cdir, str(PIXFRAC)],
                             stdout=lf, stderr=subprocess.STDOUT, env=env, cwd=cdir)
    dest = os.path.join(a.out_dir, c['name'])
    os.makedirs(dest, exist_ok=True)
    for f in glob.glob(os.path.join(cdir, '*_coadd.asdf')) + glob.glob(os.path.join(cdir, '*_asn.json')) + [logf]:
        shutil.copyfile(f, os.path.join(dest, os.path.basename(f)))
    rss = None
    for line in open(logf):
        if 'Maximum resident set size' in line:
            rss = int(line.split(':')[1]) / 1e6
    return dict(cell=c['name'], n_in=len(loc), rc=rc, minutes=round((time.time() - t) / 60, 1), max_rss_gb=rss)


par = a.par or len(cells)
with ProcessPoolExecutor(par) as ex:
    res = list(ex.map(run_cell, cells))
for r in res:
    print(r, flush=True)
json.dump(dict(block=a.block, filter=plan['filter'], correct_minutes=round((t1 - t0) / 60, 1),
               total_minutes=round((time.time() - t0) / 60, 1), cells=res, correct_log=log),
          open(os.path.join(a.out_dir, f'_block_{a.block:03d}.json'), 'w'), indent=1)
shutil.rmtree(work, ignore_errors=True)
sys.exit(0 if all(r['rc'] == 0 for r in res) else 1)
