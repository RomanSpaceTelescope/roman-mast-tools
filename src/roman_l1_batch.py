#!/usr/bin/env python
"""Run romancal's full L1 → L2 exposure pipeline over MAST L1 ramps, as a
SLURM job array, one task per SCA file.

Some programs have no L2 on MAST, only the L1 `_uncal` ramps (for example
1024, whose 16-resultant ramps the archive pipeline did not process). This
downloads each ramp, runs `romancal.pipeline.ExposurePipeline` on it with
the pipeline's own steps for that exposure type (dq_init ... photom,
flat_field, source_catalog, tweakreg), and keeps the products MAST would
have: `_cal.asdf`, `_wcs.asdf`, `_cat.parquet`, `_segm.asdf`. See
slurm/submit_l1.sh and slurm/README.md.

    # 1. Plan: list the program's L1 SCA files on MAST (product_type UNCAL),
    #    drop the ones MAST already has an L2 for and the ones already done;
    #    the last stdout line is the number of array tasks.
    roman-l1-batch plan --manifest runs/X/manifest.jsonl --program 1024

    # 2. Run: array task I calibrates SCA files [I*chunk, (I+1)*chunk).
    roman-l1-batch run --manifest runs/X/manifest.jsonl --index $SLURM_ARRAY_TASK_ID

    # 3. Report: one row per SCA file in l1_summary.csv, retry.txt with the
    #    tasks to rerun, and cal_files.txt lists (the other tools read the
    #    folder itself with --l2-dir).
    roman-l1-batch report --manifest runs/X/manifest.jsonl

    # Calibrate one local ramp (what each task runs, in a child process).
    roman-l1-batch calibrate r..._uncal.asdf --out-dir DIR [--skip refpix]

Outputs go to <root>/<program>/l2/<exp_label>/ (root = --output-root,
default $ROMAN_PHOT_OUTPUT_ROOT; exp_label as roman-phot names exposures,
e.g. 0102405027001002001_0001_f087). An SCA file counts as done when its
`_cal.asdf` is there; it is moved into place last, so a killed task leaves
nothing that looks done. roman-phot, roman-fits, roman-mosaic, roman-color
and slurm/submit.sh read the result with --l2-dir, in place of MAST:

    roman-phot --l2-dir <root>/01024/l2 --filter F158 --exposure 1
    roman-mosaic --l2-dir <root>/01024/l2 --filter F158
    slurm/submit.sh --l2-dir <root>/01024/l2

The report also writes one cal_files.txt per exposure folder and one for
the program (for --l2-dir, roman-phot --uri-file or submit.sh --uri-list).
"""

import argparse
import csv
import json
import os
import shutil
import socket
import subprocess
import sys
import time
import warnings

CRDS_SERVER_DEFAULT = 'https://roman-crds.stsci.edu'
CRDS_PATH_DEFAULT = os.path.join('~', 'crds_cache')

# MAST takes at most 4 user filters per search (it adds product_type).
_MAX_SERVER_FILTERS = 4


def _log(msg):
    print(f'[l1-batch] {msg}', file=sys.stderr, flush=True)


def _utc_now():
    return time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())


def _write_json(path, obj):
    tmp = f'{path}.tmp{os.getpid()}'
    with open(tmp, 'w') as f:
        json.dump(obj, f, indent=1)
    os.replace(tmp, path)


# ---------------------------------------------------------------------------
# romancal / CRDS
# ---------------------------------------------------------------------------

def _setup_crds():
    """Default the CRDS env vars (must happen before crds is imported)."""
    os.environ.setdefault('CRDS_SERVER_URL', CRDS_SERVER_DEFAULT)
    os.environ.setdefault('CRDS_PATH', os.path.expanduser(CRDS_PATH_DEFAULT))


def _pipeline():
    """Import romancal's ExposurePipeline, with a clear error if missing."""
    _setup_crds()
    try:
        from romancal.pipeline import ExposurePipeline
    except ImportError as e:
        raise ImportError(
            f'L1 → L2 needs romancal (pip install romancal). Import failed: {e}'
        ) from e
    return ExposurePipeline


def parse_skip(spec):
    """'refpix,tweakreg' → ('refpix', 'tweakreg'); validates the names
    against the pipeline's steps (imports romancal)."""
    names = tuple(s.strip() for s in str(spec or '').split(',') if s.strip())
    if names:
        valid = list(_pipeline().step_defs)
        bad = [n for n in names if n not in valid]
        if bad:
            raise ValueError(f'unknown romancal step(s) {bad}; valid: {valid}')
    return names


def prefetch_references(path, skip=(), attempts=4, wait_s=30):
    """Download the CRDS reference files the pipeline will ask for, with
    retries.

    Array tasks share one CRDS_PATH. When two of them fetch the same file
    at once, CRDS lets the second one skip the download and then fails its
    checksum on the missing file. stpipe prefetches too, but once, so that
    task fails. Fetching here and retrying after a pause lets the second
    task find the first one's copy. Best effort: the pipeline fetches
    anything still missing itself.
    """
    ExposurePipeline = _pipeline()
    reftypes = sorted({r for name, step in ExposurePipeline.step_defs.items()
                       if name not in skip
                       for r in step.reference_file_types})
    if not reftypes:            # crds reads [] as "every type"
        return {}
    import crds
    import roman_datamodels as rdm
    with rdm.open(path) as dm:          # arrays stay on disk
        params = dm.get_crds_parameters()
    for i in range(1, attempts + 1):
        try:
            refs = crds.getreferences(params, reftypes=reftypes,
                                      observatory='roman')
            n = sum(1 for p in refs.values() if 'N/A' not in str(p).upper())
            _log(f'CRDS: {n} reference file(s) ready for {len(reftypes)} types')
            return refs
        except Exception as e:      # crds raises its own error classes
            if i == attempts:
                _log(f'WARNING: CRDS prefetch failed {attempts}x ({e}); '
                     f'leaving it to the pipeline')
                return None
            _log(f'CRDS prefetch attempt {i} failed ({e}); retry in {wait_s}s')
            time.sleep(wait_s)


def _peak_rss_gb():
    """This process's peak RSS since exec (VmHWM). ru_maxrss would also
    count the parent's peak, which it inherits through fork/exec."""
    try:
        with open('/proc/self/status') as f:
            for line in f:
                if line.startswith('VmHWM:'):
                    return round(int(line.split()[1]) / 1024 ** 2, 2)
    except OSError:
        pass
    import resource
    return round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
                 / 1024 ** 2, 2)


def _fill_missing_keys(path):
    """Add the metadata keys romancal 1.2.0 / rad 1.2.1 require but current L1 ramps lack.

    The ramps of program 1006 (2026-11) carry the newest datamodel tag but not
    meta.visit.wfi_acm_z_defocus_size nor meta.ref_file.{darkdecaysignal,
    integralnonlinearity, inverselinearity, bam}. romancal's own migration
    (romancal.datamodels.migration) adds them with the same values, but returns
    early for files whose tag is already current, so the run dies at the first
    save (after ~2 min, nothing written). Fill them in place with the values
    that migration uses (None / "?"; the steps overwrite the ref_file ones, only
    `bam` stays "?"), through a temp file and a rename. True if changed."""
    import roman_datamodels as rdm
    with rdm.open(path) as m:
        changed = []
        if 'wfi_acm_z_defocus_size' not in m.meta.visit:
            m.meta.visit.wfi_acm_z_defocus_size = None
            changed.append('visit.wfi_acm_z_defocus_size')
        for k in ('darkdecaysignal', 'integralnonlinearity', 'inverselinearity', 'bam'):
            if k not in m.meta.ref_file:
                setattr(m.meta.ref_file, k, '?')
                changed.append('ref_file.' + k)
        if not changed:
            return []
        tmp = path + '.tmp.asdf'
        m.save(tmp)
    os.replace(tmp, path)
    return changed


def drop_first_resultants(path, nskip, tmp_dir, nkeep=0):
    """Copy of the ramp `path` in `tmp_dir` with its first `nskip` resultants
    marked DO_NOT_USE, and the pipeline's dq_init already applied.

    Same recipe as a colleague's script: run DQInitStep by hand, set bit 1
    (DO_NOT_USE) in groupdq[:nskip], then let ExposurePipeline skip dq_init so
    the flag survives. OR-ing the bit, not adding 1: groupdq already holds
    other bits (adding 1 to a pixel with DO_NOT_USE set would turn it into
    SATURATED). The saved file has the original basename, so the products
    get the usual names. Returns its path."""
    import numpy as np
    import roman_datamodels as rdm
    from romancal.dq_init import DQInitStep
    os.makedirs(tmp_dir, exist_ok=True)
    out = os.path.join(tmp_dir, os.path.basename(path))
    with rdm.open(path) as dm:
        res = DQInitStep.call(dm)
        nres = res.groupdq.shape[0]
        stop = nkeep if 0 < nkeep < nres else nres
        if stop - nskip < 2:
            raise ValueError(f'cannot fit resultants {nskip}..{stop - 1} of a '
                             f'{nres}-resultant ramp')
        res.groupdq[:nskip, :, :] |= 1
        if stop < nres:                    # --keep-resultants: drop the end of the ramp
            # Run the saturation step here (the pipeline then skips it) and keep its flags
            # only on the fitted resultants: otherwise saturation reached after resultant
            # stop-1 still ends up as SATURATED in the L2 dq (roman-lolo/roman-phot reject
            # those pixels). The data are not touched (a flattened end makes fake jumps).
            from romancal.saturation import SaturationStep
            res = SaturationStep.call(res)
            res.groupdq[stop:, :, :] &= ~np.uint8(2)
            res.groupdq[stop:, :, :] |= 1
            sat = np.bitwise_or.reduce(res.groupdq[:stop] & 2, axis=0)
            res.pixeldq[:] = (res.pixeldq & ~np.uint32(2)) | sat.astype(res.pixeldq.dtype)
        res.save(out)
    return out


def _drop_resultants_from_dumo(nskip, nkeep=0):
    """Make romancal's uniform-weight slope (the L2 `dumo` array = uniform - optimal)
    ignore the first `nskip` resultants too.

    Flagging them DO_NOT_USE is enough for the optimal ramp fit (`data`), but
    `slopes_uniform_weights` says "all flags ... will be ignored": it weights every
    resultant, so data + dumo would still be the full-ramp slope (checked on 1006
    F106 SCA01: corr(dumo, data_full - data_skip2) = 0.96). This swaps in the same
    formula over resultants nskip.. only (zero weight for the dropped ones).
    In-process: only valid for a pipeline run in this interpreter."""
    import numpy as np
    from romancal.ramp_fitting import ramp_fit_step as rfs

    def slopes_uniform_weights(input_model, return_weights=False):
        allt = rfs._get_readtimes(input_model)
        stop = nkeep if 0 < nkeep < len(allt) else len(allt)
        readtimes = allt[nskip:stop]
        ni = np.array([len(t) for t in readtimes])
        ti = np.array([np.mean(t) for t in readtimes])
        N, Nt, Ntt = np.sum(ni), np.sum(ni * ti), np.sum(ni * ti ** 2)
        w = np.concatenate([np.zeros(nskip), (N * ni * ti - Nt * ni) / (N * Ntt - Nt ** 2),
                            np.zeros(len(allt) - stop)])
        if return_weights:
            return w
        data = input_model.data[0] if input_model.data.ndim == 4 else input_model.data
        return np.einsum('i,ijk->jk', w, data)

    rfs.slopes_uniform_weights = slopes_uniform_weights


def _save_diffs_before_rampfit(out_dir, info):
    """Make romancal's RampFitStep first write the consecutive differences of the
    ramp it receives, then fit as usual (so the same run also gives the normal L2).

    In romancal 1.2.0 the ramp fit input has had dq_init, saturation, refpix,
    dark_decay, wfi18_transient and **linearity** applied; dark_current comes
    *after* the ramp fit (it is subtracted from the slope), so the differences
    still contain the dark rate (constant in time; cancels in lamp-on − lamp-off).

    Written to `<out_dir>/<basename>_diffs.asdf` (lz4-compressed):
      diff  float32 (nres-1, ny, nx): (R[i+1] - R[i]) / (t[i+1] - t[i]) in DN/s
      dq    uint8   (nres-1, ny, nx): groupdq[i] | groupdq[i+1] (DO_NOT_USE=1,
            SATURATED=2; no JUMP yet: jump detection is inside the ramp fit)
      pixeldq uint32 (ny, nx), t_mid float64 (nres,) mean read time per resultant,
      t_diff (nres-1,) midpoint of each difference, read_pattern, meta (ids).
    In-process monkeypatch: only valid for a pipeline run in this interpreter."""
    import numpy as np
    import asdf
    from romancal.ramp_fitting import ramp_fit_step as rfs
    orig = rfs.RampFitStep.process
    if getattr(orig, '_saves_diffs', False):
        return

    def process(self, input_model, *a, **k):
        m = input_model
        try:
            ft = float(m.meta.exposure.frame_time)
            rp = [list(r) for r in m.meta.exposure.read_pattern]
            t = np.array([np.mean(r) * ft for r in rp])
            data = np.asarray(m.data, dtype=np.float32)
            gdq = np.asarray(m.groupdq)
            dt = np.diff(t).astype(np.float32)[:, None, None]
            diff = (data[1:] - data[:-1]) / dt
            dq = (gdq[1:] | gdq[:-1]).astype(np.uint8)
            name = os.path.basename(str(m.meta.filename or 'ramp'))
            base = name.rsplit('_', 1)[0] if name.endswith('.asdf') else name
            out = os.path.join(out_dir, f'{base}_diffs.asdf')
            tree = {'diff': diff, 'dq': dq,
                    'pixeldq': np.asarray(m.pixeldq).astype(np.uint32),
                    't_mid': t, 't_diff': 0.5 * (t[1:] + t[:-1]),
                    'read_pattern': rp, 'frame_time': ft,
                    'meta': {'filename': name,
                             'exposure_type': str(m.meta.exposure.type),
                             'start_time': str(m.meta.exposure.start_time),
                             'detector': str(m.meta.instrument.detector),
                             'optical_element': str(m.meta.instrument.optical_element),
                             'cal_step': {kk: str(v) for kk, v in
                                          m.meta.cal_step.to_flat_dict().items()},
                             'units': 'DN/s (linearity-corrected, dark not subtracted)'}}
            asdf.AsdfFile(tree).write_to(out + '.part', all_array_compression='lz4')
            os.replace(out + '.part', out)
            info['diffs_file'] = out
            info['diffs_shape'] = list(diff.shape)
            _log(f'consecutive differences {diff.shape} -> {out}')
            del data, diff, dq, gdq
        except Exception as e:                       # the L2 still gets made
            info['diffs_error'] = repr(e)
            _log(f'WARNING: could not save differences: {e!r}')
        return orig(self, input_model, *a, **k)

    process._saves_diffs = True
    rfs.RampFitStep.process = process


def _resolve_ref(name):
    """Local path for a reference: an existing path, else a CRDS file name
    fetched into the cache."""
    if os.path.exists(name):
        return os.path.abspath(name)
    _setup_crds()
    import crds
    from crds.client import api
    api.dump_references(os.environ.get('CRDS_CONTEXT') or api.get_default_context('roman'),
                        baserefs=[name], ignore_cache=False)
    return crds.locate_file(name, 'roman')


def _apply_overrides(ExposurePipeline, steps, overrides):
    """Put override_<reftype> into every pipeline step that uses reftype."""
    used = {}
    for reftype, name in overrides.items():
        path = _resolve_ref(name)
        hit = [n for n, st in ExposurePipeline.step_defs.items()
               if reftype in getattr(st, 'reference_file_types', [])]
        if not hit:
            raise SystemExit(f'--override {reftype}: no pipeline step uses that reftype')
        for n in hit:
            steps.setdefault(n, {})[f'override_{reftype}'] = path
        used[reftype] = {'file': path, 'steps': hit}
        _log(f'override {reftype} -> {path} (steps: {", ".join(hit)})')
    return used


def calibrate_file(path, out_dir, *, skip=(), prefetch=True, skip_resultants=0,
                   keep_resultants=0, save_diffs=False, overrides=None):
    """Run ExposurePipeline on one local `_uncal.asdf`, saving its products
    (`_cal`, `_wcs`, `_cat`, `_segm`) in `out_dir`. Returns a dict of
    provenance (versions, CRDS context, steps run, timings).

    `skip_resultants` N > 0: the first N resultants are flagged DO_NOT_USE
    before the ramp fit (`drop_first_resultants`; dq_init is run there and
    skipped in the pipeline; `dumo` is recomputed without them too). meta.exposure.read_pattern still lists them.
    `keep_resultants` K > 0: only resultants < K are fitted (the rest flagged
    DO_NOT_USE the same way): shorter effective ramp, brighter stars unsaturated.
    `overrides` {reftype: file}: use this reference instead of the CRDS choice
    (romancal `override_<reftype>` on every step that uses that reftype). A bare
    CRDS name (e.g. roman_wfi_linearity_0074.asdf) is fetched into CRDS_PATH."""
    ExposurePipeline = _pipeline()
    import romancal
    os.makedirs(out_dir, exist_ok=True)
    info = {'romancal': romancal.__version__, 'skip': list(skip)}
    t0 = time.perf_counter()
    if prefetch:
        prefetch_references(path, skip)
    info['prefetch_s'] = round(time.perf_counter() - t0, 1)
    info['keys_added'] = _fill_missing_keys(path)
    info['skip_resultants'] = int(skip_resultants)
    info['keep_resultants'] = int(keep_resultants)
    if save_diffs:
        _save_diffs_before_rampfit(out_dir, info)
    steps = {name: {'skip': True} for name in skip}
    if overrides:
        info['overrides'] = _apply_overrides(ExposurePipeline, steps, overrides)
    dq_dir = None
    if skip_resultants > 0 or keep_resultants > 0:
        dq_dir = os.path.join(out_dir, '.dqinit')
        with warnings.catch_warnings():
            warnings.filterwarnings('ignore', module='asdf')
            path = drop_first_resultants(path, skip_resultants, dq_dir, keep_resultants)
        steps['dq_init'] = {'skip': True}
        if keep_resultants > 0:
            steps['saturation'] = {'skip': True}
        _drop_resultants_from_dumo(skip_resultants, keep_resultants)
    t1 = time.perf_counter()
    # The ramp fitter warns once per chunk on NaN/overflow pixels (hundreds
    # of lines); asdf warns that CRDS files were written by older packages.
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        warnings.filterwarnings('ignore', module='asdf')
        try:
            result = ExposurePipeline.call(
                path, output_dir=out_dir, save_results=True, steps=steps)
        finally:
            if dq_dir:
                shutil.rmtree(dq_dir, ignore_errors=True)
    info['pipeline_s'] = round(time.perf_counter() - t1, 1)
    model = result[0] if isinstance(result, tuple) else result
    meta = model.meta
    try:
        info['crds_context'] = str(meta.ref_file.crds.context)
    except AttributeError:
        pass
    try:
        info['cal_step'] = {k.rsplit('.', 1)[-1]: str(v) for k, v in
                            meta.cal_step.to_flat_dict().items()}
    except AttributeError:
        pass
    info['peak_rss_gb'] = _peak_rss_gb()
    info['exposure_type'] = str(meta.exposure.type)
    info['n_resultants'] = len(meta.exposure.read_pattern)
    info['ma_table'] = str(meta.exposure.ma_table_name)
    return info


def cmd_calibrate(argv):
    ap = argparse.ArgumentParser(
        prog='roman-l1-batch calibrate',
        description='Run the romancal exposure pipeline on one local L1 ramp.')
    ap.add_argument('uncal', help='Local *_uncal.asdf')
    ap.add_argument('--out-dir', required=True,
                    help='Where the _cal/_wcs/_cat/_segm products go.')
    ap.add_argument('--skip', default='', metavar='STEP[,STEP]',
                    help='Pipeline steps to skip, e.g. refpix or tweakreg '
                         '(default: none, the full pipeline).')
    ap.add_argument('--skip-resultants', type=int, default=0, metavar='N',
                    help='Drop the first N resultants of the ramp (flag them '
                         'DO_NOT_USE before the ramp fit; default: 0).')
    ap.add_argument('--keep-resultants', type=int, default=0, metavar='K',
                    help='Fit only resultants 0..K-1 (flag the rest DO_NOT_USE; '
                         'dumo too). Shorter ramp: brighter stars stay '
                         'unsaturated. Default 0 = all.')
    ap.add_argument('--save-diffs', action='store_true',
                    help='Also write <name>_diffs.asdf: consecutive resultant '
                         'differences (DN/s) of the linearity-corrected ramp, '
                         'taken just before the ramp fit (dark not subtracted).')
    ap.add_argument('--no-prefetch', action='store_true',
                    help='Let the pipeline fetch CRDS files itself.')
    ap.add_argument('--override', action='append', default=[], metavar='REFTYPE=FILE',
                    help='Use FILE (path or CRDS name) instead of the CRDS choice for '
                         'REFTYPE, e.g. linearity=roman_wfi_linearity_0074.asdf. Repeatable.')
    ap.add_argument('--info-json', default=None,
                    help='Write versions, CRDS context and timings here.')
    args = ap.parse_args(argv)
    try:
        overrides = dict(o.split('=', 1) for o in args.override)
    except ValueError:
        ap.error('--override takes REFTYPE=FILE')
    info = calibrate_file(args.uncal, args.out_dir,
                          skip=parse_skip(args.skip),
                          prefetch=not args.no_prefetch,
                          skip_resultants=args.skip_resultants,
                          keep_resultants=args.keep_resultants,
                          save_diffs=args.save_diffs,
                          overrides=overrides)
    if args.info_json:
        _write_json(args.info_json, info)
    _log(f"{os.path.basename(args.uncal)}: {info['exposure_type']}, "
         f"{info['n_resultants']} resultants, pipeline {info['pipeline_s']:.0f}s")


# ---------------------------------------------------------------------------
# MAST: L1 SCA files of a program
# ---------------------------------------------------------------------------

# (CLI dest, MAST column) for the visit_id fields MAST can filter on.
_SERVER_KEYS = (('program', 'program'), ('pass_', 'pass'),
                ('segment', 'segment'), ('observation', 'observation'),
                ('visit', 'visit'), ('visit_id', 'visit_id'))


def _server_search(args):
    """MAST search dict (at most 4 filters) from the plan arguments; the
    rest is applied to the rows afterwards (see _keep_row)."""
    search = {}
    for dest, col in _SERVER_KEYS:
        val = getattr(args, dest)
        if val is not None and len(search) < _MAX_SERVER_FILTERS:
            search[col] = val
    return search


def _keep_row(item, args, scas):
    """Client-side filters (everything MAST can't or wasn't asked to do)."""
    import fnmatch
    from roman_mast import parse_visit_id
    vid = parse_visit_id(item['visit_id'])
    for dest, key in (('program', 'program'), ('pass_', 'pass'),
                      ('segment', 'segment'), ('observation', 'observation'),
                      ('visit', 'visit')):
        val = getattr(args, dest)
        if val is not None and vid[key] != int(val):
            return False
    if args.visit_id and not fnmatch.fnmatch(item['visit_id'],
                                             args.visit_id.lstrip('r')):
        return False
    if args.exposures and item['exposure'] not in args.exposures:
        return False
    if scas and item['sca'] not in scas:
        return False
    if args.filter and item['filter'] not in {
            f.strip().upper() for f in args.filter.split(',')}:
        return False
    if args.exposure_type and item['exposure_type'] not in {
            t.strip().upper() for t in args.exposure_type.split(',')}:
        return False
    return True


def _as_float(v):
    try:
        return float(v)
    except (TypeError, ValueError):     # masked MAST cell
        return None


def _rows_to_items(rows):
    from roman_mast import _FILESET_RE
    items = []
    for row in rows:
        fsn = str(row['fileSetName'])
        m = _FILESET_RE.match(fsn)
        if not m:
            continue
        element = str(row['optical_element']).upper()
        exposure = int(m.group('exposure'))
        items.append({
            'fileset': fsn,
            'filename': f'{fsn}_uncal.asdf',
            'visit_id': m.group('visit_id'),
            'exposure': exposure,
            'sca': int(m.group('sca')),
            'filter': element,
            'exposure_type': str(row['exposure_type']),
            'exposure_time': _as_float(row['exposure_time']),
            'start_time': str(row['exposure_start_time']),
            'exp_label': f"{m.group('visit_id')}_{exposure:04d}_{element.lower()}",
        })
    return items


def query_l1(args):
    """L1 SCA files matching the plan arguments, and the fileSetNames MAST
    also has an L2 (`_cal`) for."""
    import roman_mast
    from roman_mast import _filter_by_date, _query_criteria_paginated
    search = _server_search(args)
    if not search:
        sys.exit('[l1-batch] give at least --program (or --visit-id)')
    missions = roman_mast.connect()
    cols = ['fileSetName', 'optical_element', 'exposure_type',
            'exposure_time', 'exposure_start_time']
    # Per-SCA L1 rows are listed under product_type UNCAL; programs (or
    # exposures) with an archive L2 also have per-SCA rows under 'l2'.
    rows = _query_criteria_paginated(
        missions, {**search, 'product_type': 'UNCAL'}, select_cols=cols)
    if len(rows) and (args.days is not None or args.start_date):
        rows = _filter_by_date(rows, days=args.days, start_date=args.start_date)
    l2 = set()
    if not args.include_mast_l2 and len(rows):
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')     # NoResultsWarning
            l2_rows = _query_criteria_paginated(
                missions, {**search, 'product_type': 'l2'},
                select_cols=['fileSetName'])
        l2 = {str(r['fileSetName']) for r in l2_rows}
    return _rows_to_items(rows), l2


# ---------------------------------------------------------------------------
# Manifest I/O (same JSONL shape as roman-phot-batch: header line + items)
# ---------------------------------------------------------------------------

def write_manifest(path, header, items):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    tmp = path + '.tmp.asdf'
    with open(tmp, 'w') as f:
        f.write(json.dumps({'type': 'header', **header}) + '\n')
        for it in items:
            f.write(json.dumps({'type': 'sca_file', **it}) + '\n')
    os.replace(tmp, path)


def read_manifest(path):
    header, items = None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            rec = json.loads(line)
            if rec.pop('type') == 'header':
                header = rec
            else:
                items.append(rec)
    if header is None:
        raise ValueError(f'{path}: no header line')
    return header, items


def _status_dir(manifest):
    return os.path.join(os.path.dirname(os.path.abspath(manifest)), 'status')


def program_l2_dir(root, visit_id):
    """<root>/<program>/l2, with the program folder named as roman-phot
    names it (first 5 visit_id digits)."""
    return os.path.join(root, visit_id[:5], 'l2')


def item_out_dir(root, item):
    return os.path.join(program_l2_dir(root, item['visit_id']),
                        item['exp_label'])


def cal_path(root, item):
    return os.path.join(item_out_dir(root, item), f"{item['fileset']}_cal.asdf")


def is_done(root, item, redo_before=None):
    """The `_cal.asdf` exists (and, with `redo_before`, was written at or
    after it: older ones are due to be redone)."""
    p = cal_path(root, item)
    if not os.path.exists(p):
        return False
    return redo_before is None or os.path.getmtime(p) >= redo_before


# ---------------------------------------------------------------------------
# Subcommands
# ---------------------------------------------------------------------------

def cmd_plan(argv):
    from roman_mast import parse_int_spec
    ap = argparse.ArgumentParser(
        prog='roman-l1-batch plan',
        description='List L1 SCA files on MAST still to calibrate; write a '
                    'manifest. The last stdout line is the number of tasks.')
    g = ap.add_argument_group('what to calibrate (MAST)')
    g.add_argument('--program', type=int, default=None)
    g.add_argument('--pass', dest='pass_', type=int, default=None, metavar='PASS')
    g.add_argument('--segment', type=int, default=None)
    g.add_argument('--observation', type=int, default=None)
    g.add_argument('--visit', type=int, default=None)
    g.add_argument('--visit-id', default=None,
                   help='19-digit visit ID, or a wildcard (0102405027*).')
    g.add_argument('--exposures', default=None, metavar='SPEC',
                   help='Exposure numbers within the visit, e.g. 1 or 1-2.')
    g.add_argument('--filter', default=None, metavar='F[,F]',
                   help='Optical element(s), e.g. F087,F146 or DARK.')
    g.add_argument('--exposure-type', default=None, metavar='T[,T]',
                   help='e.g. WFI_IMAGE,WFI_LOLO (default: every type).')
    g.add_argument('--scas', default=None, help='e.g. 1-18 (default) or 1,4.')
    g.add_argument('--days', type=float, default=None,
                   help='Only exposures from the last N days.')
    g.add_argument('--start-date', default=None,
                   help='Only exposures on or after this UTC date.')
    g.add_argument('--include-mast-l2', action='store_true',
                   help='Also calibrate SCA files MAST already has an L2 '
                        'for (default: skip them).')
    ap.add_argument('--skip', default='', metavar='STEP[,STEP]',
                    help='Pipeline steps to skip in every task (default: '
                         'none, the full pipeline), e.g. tweakreg.')
    ap.add_argument('--skip-resultants', type=int, default=0, metavar='N',
                    help='Drop the first N resultants of every ramp before the '
                         'ramp fit. Use a separate --output-root: the files '
                         'keep the usual names, so an existing L2 is "done".')
    ap.add_argument('--manifest', required=True, help='Output manifest (.jsonl).')
    ap.add_argument('--output-root',
                    default=os.environ.get('ROMAN_PHOT_OUTPUT_ROOT') or None,
                    help='Write under ROOT/<program>/l2/ (default: '
                         '$ROMAN_PHOT_OUTPUT_ROOT).')
    ap.add_argument('--chunk', type=int, default=1,
                    help='SCA files per array task (default 1). Raise it when '
                         'there are more tasks than SLURM\'s MaxArraySize.')
    ap.add_argument('--force', action='store_true',
                    help='Redo SCA files whose _cal.asdf predates this plan '
                         '(a requeued task skips the ones it already redid).')
    ap.add_argument('--limit', type=int, default=None,
                    help='Keep only the first N SCA files (for a test run).')
    args = ap.parse_args(argv)

    if not args.output_root:
        sys.exit('[l1-batch] give --output-root or set $ROMAN_PHOT_OUTPUT_ROOT')
    if args.chunk < 1:
        sys.exit('[l1-batch] --chunk must be >= 1')
    skip = parse_skip(args.skip)
    root = os.path.abspath(os.path.expanduser(args.output_root))
    args.exposures = parse_int_spec(args.exposures)
    scas = parse_int_spec(args.scas)
    redo_before = float(int(time.time())) if args.force else None

    found, mast_l2 = query_l1(args)
    found = [it for it in found if _keep_row(it, args, scas)]
    found.sort(key=lambda it: (it['visit_id'], it['exposure'], it['sca']))
    on_mast = [it for it in found if it['fileset'] in mast_l2]
    todo = [it for it in found if it['fileset'] not in mast_l2]
    done = [it for it in todo if is_done(root, it, redo_before)]
    todo = [it for it in todo if not is_done(root, it, redo_before)]
    if args.limit is not None:
        todo = todo[:args.limit]

    # One line per exposure: what MAST has and what this plan will do.
    by_exp = {}
    for it in found:
        by_exp.setdefault(it['exp_label'], [it, 0, 0, 0])
    for lst, col in ((todo, 1), (done, 2), (on_mast, 3)):
        for it in lst:
            by_exp[it['exp_label']][col] += 1
    for label, (it, n_todo, n_done, n_l2) in by_exp.items():
        t = it['exposure_time']
        _log(f"  {label}  {it['exposure_type']:<11} "
             f"{f'{t:6.1f}s' if t is not None else '      ?'}  "
             f"{n_todo:2d} to do" + (f", {n_done} done" if n_done else '')
             + (f", {n_l2} on MAST as L2" if n_l2 else ''))

    n_tasks = -(-len(todo) // args.chunk)
    for i, it in enumerate(todo):
        it['index'] = i
        it['task'] = i // args.chunk
    header = {
        'created_utc': _utc_now(), 'argv': argv, 'output_root': root,
        'chunk': args.chunk, 'skip': list(skip), 'redo_before': redo_before,
        'skip_resultants': args.skip_resultants,
        'n_items': len(todo), 'n_tasks': n_tasks,
    }
    write_manifest(args.manifest, header, todo)
    _log(f'{len(found)} L1 SCA file(s) in {len(by_exp)} exposure(s): '
         f'{len(todo)} to calibrate, {len(done)} already done, '
         f'{len(on_mast)} with an L2 on MAST → {n_tasks} task(s), '
         f'{args.manifest}')
    if n_tasks > 1000:
        _log(f'{n_tasks} tasks may exceed SLURM MaxArraySize (often 1001); '
             f'use --chunk {-(-len(todo) // 1000)} or more')
    print(n_tasks)


def _download(missions, filename, dest_dir, attempts=3):
    """Download one MAST file into dest_dir (via a .part file). Returns the
    path. Retries on errors (expired URL, dropped connection, 401 blips)."""
    os.makedirs(dest_dir, exist_ok=True)
    dest = os.path.join(dest_dir, filename)
    part = dest + '.part'
    for i in range(1, attempts + 1):
        try:
            status, msg, _ = missions.download_file(
                filename, local_path=part, cache=False, verbose=False)
            if status == 'COMPLETE' and os.path.exists(part):
                os.replace(part, dest)
                return dest
            err = msg or status
        except Exception as e:      # requests/astroquery errors vary
            err = repr(e)
        if os.path.exists(part):
            os.remove(part)
        if i == attempts:
            raise RuntimeError(f'download of {filename} failed {attempts}x: {err}')
        _log(f'download attempt {i} of {filename} failed ({err}); retrying')
        time.sleep(15 * i)


def _run_child(cmd):
    """Run cmd; return (exit code, peak RSS of that child in GB). The RSS
    includes the parent's own peak (inherited through fork/exec), so it is
    only an upper bound; a child that finishes reports its own."""
    p = subprocess.Popen(cmd)
    try:
        _, status, ru = os.wait4(p.pid, 0)
    except BaseException:
        p.kill()
        p.wait()
        raise
    p.returncode = os.waitstatus_to_exitcode(status)
    return p.returncode, round(ru.ru_maxrss / 1024 ** 2, 2)


def run_item(item, header, *, scratch, keep_uncal=False, missions=None):
    """Download + calibrate one SCA file. Returns a status dict."""
    root = header['output_root']
    out_dir = item_out_dir(root, item)
    final = cal_path(root, item)
    st = {'index': item['index'], 'task': item['task'],
          'fileset': item['fileset'], 'exp_label': item['exp_label'],
          'sca': item['sca'], 'cal': final, 'host': socket.gethostname(),
          'job': os.environ.get('SLURM_ARRAY_JOB_ID') or os.environ.get('SLURM_JOB_ID'),
          'started_utc': _utc_now()}
    if is_done(root, item, header.get('redo_before')):
        st.update(state='ok', note='already done', finished_utc=_utc_now())
        return st
    t0 = time.time()
    uncal = None
    tmp_out = os.path.join(out_dir, f".tmp-{item['fileset']}-{os.getpid()}")
    try:
        if missions is None:
            import roman_mast
            missions = roman_mast.connect()
        uncal = _download(missions, item['filename'], scratch)
        st['download_s'] = round(time.time() - t0, 1)
        st['uncal_gb'] = round(os.path.getsize(uncal) / 1e9, 2)

        info_json = os.path.join(scratch, f"{item['fileset']}_info.json")
        cmd = [sys.executable, '-m', 'roman_l1_batch', 'calibrate', uncal,
               '--out-dir', tmp_out, '--info-json', info_json]
        if header.get('skip'):
            cmd += ['--skip', ','.join(header['skip'])]
        if header.get('skip_resultants'):
            cmd += ['--skip-resultants', str(header['skip_resultants'])]
        t1 = time.time()
        rc, st['peak_rss_gb'] = _run_child(cmd)
        st['calibrate_s'] = round(time.time() - t1, 1)
        if rc != 0:
            raise RuntimeError(
                f'pipeline exited {rc}'
                + (' (killed: out of memory?)' if rc in (-9, 137) else ''))
        if os.path.exists(info_json):
            with open(info_json) as f:
                st.update(json.load(f))
            os.remove(info_json)
        produced = sorted(os.listdir(tmp_out))
        cal_name = os.path.basename(final)
        if cal_name not in produced:
            raise RuntimeError(f'pipeline wrote no {cal_name} (got {produced})')
        # Everything else first, the _cal last: it is the done marker.
        for name in [n for n in produced if n != cal_name] + [cal_name]:
            os.replace(os.path.join(tmp_out, name), os.path.join(out_dir, name))
        st['products'] = produced
        st['state'] = 'ok'
        _write_json(os.path.join(out_dir, f"{item['fileset']}_l1.json"),
                    {k: v for k, v in st.items()
                     if k not in ('index', 'task', 'host', 'job')}
                    | {'uncal': item['filename']})
    except Exception as e:
        st.update(state='failed', error=str(e))
        _log(f"{item['fileset']}: FAILED: {e}")
    finally:
        shutil.rmtree(tmp_out, ignore_errors=True)
        if uncal and not keep_uncal and os.path.exists(uncal):
            os.remove(uncal)
    st['wall_s'] = round(time.time() - t0, 1)
    st['finished_utc'] = _utc_now()
    return st


def cmd_run(argv):
    ap = argparse.ArgumentParser(
        prog='roman-l1-batch run',
        description='Calibrate one task\'s SCA files of a manifest.')
    ap.add_argument('--manifest', required=True)
    ap.add_argument('--index', type=int,
                    default=int(os.environ.get('SLURM_ARRAY_TASK_ID', '0')),
                    help='0-based task index (default: $SLURM_ARRAY_TASK_ID).')
    ap.add_argument('--scratch', default=None,
                    help='Where the L1 ramps are downloaded (~0.5 GB each; '
                         'default: $TMPDIR).')
    ap.add_argument('--keep-uncal', action='store_true',
                    help='Keep the downloaded ramps in --scratch.')
    args = ap.parse_args(argv)

    header, items = read_manifest(args.manifest)
    mine = [it for it in items if it['task'] == args.index]
    if not mine:
        sys.exit(f"--index {args.index}: manifest has {header['n_tasks']} task(s)")
    scratch = args.scratch or os.environ.get('TMPDIR') or '/tmp'
    scratch = os.path.join(scratch, f'roman-l1-{os.getpid()}')
    sdir = _status_dir(args.manifest)
    os.makedirs(sdir, exist_ok=True)
    _log(f"task {args.index}: {len(mine)} SCA file(s), skip="
         f"{','.join(header.get('skip') or []) or 'none'}, scratch {scratch}")

    import roman_mast
    missions = None
    n_failed = 0
    try:
        for it in mine:
            if missions is None and not is_done(header['output_root'], it,
                                                header.get('redo_before')):
                missions = roman_mast.connect()
            st = run_item(it, header, scratch=scratch,
                          keep_uncal=args.keep_uncal, missions=missions)
            _write_json(os.path.join(sdir, f"sca_file_{it['index']:05d}.json"), st)
            n_failed += st['state'] != 'ok'
            _log(f"{it['fileset']}: {st['state']}"
                 + (f" ({st['note']})" if st.get('note') else '')
                 + (f", download {st['download_s']:.0f}s" if 'download_s' in st else '')
                 + (f", pipeline {st['calibrate_s'] / 60:.1f} min, peak "
                    f"{st['peak_rss_gb']:.1f} GB" if 'calibrate_s' in st else ''))
    finally:
        if not args.keep_uncal:
            shutil.rmtree(scratch, ignore_errors=True)
    if n_failed:
        sys.exit(1)


def _write_lines(path, lines):
    tmp = f'{path}.tmp{os.getpid()}'
    with open(tmp, 'w') as f:
        f.writelines(f'{x}\n' for x in lines)
    os.replace(tmp, path)


def write_cal_lists(root, items):
    """cal_files.txt in every exposure folder these items touch, and one
    per program, listing every _cal.asdf there (from this run or earlier
    ones). Returns the program-level paths."""
    progs = {}
    for it in items:
        progs.setdefault(program_l2_dir(root, it['visit_id']), set()).add(
            it['exp_label'])
    out = []
    for pdir in sorted(progs):
        if not os.path.isdir(pdir):
            continue
        every = []
        for label in sorted(os.listdir(pdir)):
            edir = os.path.join(pdir, label)
            if not os.path.isdir(edir):
                continue
            cals = sorted(os.path.join(edir, n) for n in os.listdir(edir)
                          if n.endswith('_cal.asdf'))
            if cals:
                _write_lines(os.path.join(edir, 'cal_files.txt'), cals)
            every += cals
        if every:
            _write_lines(os.path.join(pdir, 'cal_files.txt'), every)
            out.append(os.path.join(pdir, 'cal_files.txt'))
    return out


def cmd_report(argv):
    ap = argparse.ArgumentParser(
        prog='roman-l1-batch report',
        description='Summarize a run: l1_summary.csv, retry.txt, cal_files.txt.')
    ap.add_argument('--manifest', required=True)
    args = ap.parse_args(argv)

    header, items = read_manifest(args.manifest)
    run_dir = os.path.dirname(os.path.abspath(args.manifest))
    sdir = _status_dir(args.manifest)
    rows, counts = [], {}
    for it in items:
        path = os.path.join(sdir, f"sca_file_{it['index']:05d}.json")
        st = {}
        if os.path.exists(path):
            with open(path) as f:
                st = json.load(f)
        state = st.get('state', 'missing')
        counts[state] = counts.get(state, 0) + 1
        rows.append({
            'task': it['task'], 'index': it['index'], 'fileset': it['fileset'],
            'exp_label': it['exp_label'], 'sca': it['sca'],
            'exposure_type': it['exposure_type'], 'state': state,
            'note': st.get('note'),
            'n_resultants': st.get('n_resultants'),
            'download_s': st.get('download_s'),
            'pipeline_min': (round(st['calibrate_s'] / 60, 1)
                             if 'calibrate_s' in st else None),
            'peak_rss_gb': st.get('peak_rss_gb'),
            'romancal': st.get('romancal'),
            'crds_context': st.get('crds_context'),
            'host': st.get('host'), 'cal': st.get('cal'),
            'error': st.get('error'),
        })
    with open(os.path.join(run_dir, 'l1_summary.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]) if rows else ['index'])
        w.writeheader()
        w.writerows(rows)

    retry = sorted({r['task'] for r in rows if r['state'] in ('failed', 'missing')})
    retry_path = os.path.join(run_dir, 'retry.txt')
    if retry:
        _write_lines(retry_path, [','.join(map(str, retry))])
    elif os.path.exists(retry_path):
        os.remove(retry_path)

    ran = [r for r in rows if r['pipeline_min'] is not None and r['state'] == 'ok']
    _log(f"{len(items)} SCA file(s): "
         + ', '.join(f'{n} {s}' for s, n in sorted(counts.items())))
    if ran:
        t = sorted(r['pipeline_min'] for r in ran)
        m = sorted(r['peak_rss_gb'] for r in ran)
        _log(f'pipeline {t[len(t) // 2]:.1f} min median ({t[-1]:.1f} max), '
             f'peak memory {m[len(m) // 2]:.1f} GB median ({m[-1]:.1f} max)')
    for r in rows:
        if r['state'] != 'ok':
            _log(f"  task {r['task']} {r['fileset']}: {r['state']}"
                 + (f" {r['error']}" if r['error'] else ''))
    if retry:
        _log(f'rerun tasks {",".join(map(str, retry))}: '
             f'slurm/submit_l1.sh --retry {run_dir}')
    for p in write_cal_lists(header['output_root'], items):
        _log(f'L2 file list for roman-phot: {p}')
    _write_lines(os.path.join(run_dir, 'report.done'), [_utc_now()])


COMMANDS = {'plan': cmd_plan, 'run': cmd_run, 'report': cmd_report,
            'calibrate': cmd_calibrate}


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if argv[:1] in (['-h'], ['--help']):
        print(__doc__)
        print(f'usage: roman-l1-batch {{{",".join(COMMANDS)}}} ...  (roman-l1-batch <command> -h)')
        return 0
    if not argv or argv[0] not in COMMANDS:
        print(__doc__, file=sys.stderr)
        sys.exit(f'usage: roman-l1-batch {{{",".join(COMMANDS)}}} ...')
    COMMANDS[argv[0]](argv[1:])


if __name__ == '__main__':
    main()
