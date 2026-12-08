#!/usr/bin/env python
"""Run roman-phot over many exposures as a SLURM job array.

Four subcommands, built for a plan → array → report cycle that can run
unattended (see slurm/submit.sh):

    # 1. Plan: find exposures (MAST query, local L2 via --l2-dir, URI list, or
    #    S3 prefix), drop the ones already done or claimed by an unfinished
    #    run, write a manifest.
    roman-phot-batch plan --manifest runs/X/manifest.jsonl --chunk 2 \\
        --program 340 --days 2 -- --no-stpsf --bkg-superpixel 512

    # 2. Run: one array task processes exposures [I*chunk, (I+1)*chunk).
    roman-phot-batch run --manifest runs/X/manifest.jsonl --index $SLURM_ARRAY_TASK_ID

    # 3. Report: aggregate every {exp_label}_timing.json into stage stats and
    #    a run-level index (per-exposure outputs are untouched).
    roman-phot-batch report --manifest runs/X/manifest.jsonl

    # 4. Warm the shared STPSF aperture-correction cache once, up front.
    roman-phot-batch warm-cache --filters F062,F087,F106,F129,F158,F184,F213,F146

In MAST mode, plan only lists an exposure once MAST can serve a file for
every SCA it needs (all 18 by default), checked with MAST's product list for
the exposures not already done or claimed. One still short of SCAs
--partial-after hours (default 24) after it ended runs with what it has.

An exposure counts as done when its {exp_label}_timing.json exists (written
after every output, so a killed task leaves it absent and the exposure is
re-planned next cycle). With --no-timing, {exp_label}_summary.csv is used.

To redo finished exposures in place (new code or new options), add
--reprocess to plan: every selected exposure whose marker predates the plan
is run again, outputs overwritten, no folders deleted. The cutoff is stored
in the manifest, so run needs no --force, and a requeued or re-planned task
skips exposures this pass already redid. `--reprocess WHEN` uses an explicit
cutoff instead, which is how a reprocess that didn't finish is resumed.
"""

import argparse
import dataclasses
import datetime
import glob
import json
import math
import os
import sys
import time

import numpy as np

import roman_phot
import roman_cmdlog


# ---------------------------------------------------------------------------
# Manifest I/O
# ---------------------------------------------------------------------------

def _jsonable(v):
    if v is None or isinstance(v, (str, bool, int)):
        return v
    if isinstance(v, float):
        return v if math.isfinite(v) else None
    if isinstance(v, (np.integer,)):
        return int(v)
    if isinstance(v, (np.floating,)):
        return _jsonable(float(v))
    if isinstance(v, (list, tuple)):
        return [_jsonable(x) for x in v]
    if getattr(v, 'mask', False) is True:     # masked MAST cell
        return None
    try:
        return _jsonable(float(v))
    except (TypeError, ValueError):
        return str(v)


def _exposure_to_dict(exp):
    return {k: _jsonable(v) for k, v in dataclasses.asdict(exp).items()}


def _exposure_from_dict(d):
    from roman_mast import Exposure
    fields = {f.name for f in dataclasses.fields(Exposure)}
    return Exposure(**{k: v for k, v in d.items() if k in fields})


def write_manifest(path, header, items):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    tmp = path + '.tmp'
    with open(tmp, 'w') as f:
        f.write(json.dumps({'type': 'header', **header}) + '\n')
        for it in items:
            f.write(json.dumps({'type': 'exposure', **it}) + '\n')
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


def _job_from_item(item):
    if 'mast' in item:
        return roman_phot.ExposureJob(exp=_exposure_from_dict(item['mast']))
    return roman_phot.ExposureJob(pairs=[tuple(p) for p in item['uri_pairs']])


def _done_marker(out_dir, exp_label, timing=True):
    name = f'{exp_label}_timing.json' if timing else f'{exp_label}_summary.csv'
    return os.path.join(out_dir, name)


def is_done(job, output_root, timing=True, redo_before=None):
    """Outputs are complete, and (with `redo_before`, epoch seconds) were
    finished at or after that time: older ones are due for reprocessing."""
    out_dir, exp_label = roman_phot.exposure_output_dir(job, output_root)
    marker = _done_marker(out_dir, exp_label, timing)
    if not os.path.exists(marker):
        return False
    return redo_before is None or os.path.getmtime(marker) >= redo_before


def _parse_utc(value):
    """'now', '2026-09-28', '2026-09-28T18:00' or '...T18:00:00Z' (UTC) ->
    epoch seconds."""
    if value == 'now':
        return float(int(time.time()))   # whole seconds, as the manifest stores it
    try:
        dt = datetime.datetime.fromisoformat(value.strip().replace('Z', '+00:00'))
    except ValueError:
        raise argparse.ArgumentTypeError(
            f'--reprocess: expected a UTC date/time like 2026-09-28T18:00Z, got {value!r}')
    if dt.tzinfo is None:
        dt = dt.replace(tzinfo=datetime.timezone.utc)
    return dt.timestamp()


def _utc_iso(epoch):
    return time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime(epoch))


# ---------------------------------------------------------------------------
# plan
# ---------------------------------------------------------------------------

def _group_uri_pairs(pairs):
    """Group (uri, filename) pairs into exposures by (visit_id, exposure_num)."""
    groups = {}
    for uri, fn in pairs:
        try:
            meta = roman_phot.parse_filename(fn)
        except (IndexError, ValueError):
            print(f'[batch] WARNING: skipping unparseable filename {fn!r}', file=sys.stderr)
            continue
        groups.setdefault((meta['visit_id'], meta['exposure_num']), []).append((uri, fn))
    return [sorted(v, key=lambda p: roman_phot.parse_filename(p[1])['sca_num'])
            for _, v in sorted(groups.items())]


def _list_s3_prefix(prefix, pattern='*_cal.asdf'):
    import s3fs
    fs = s3fs.S3FileSystem(anon=True)
    base = prefix.rstrip('/')
    paths = fs.glob(f'{base.replace("s3://", "")}/{pattern}')
    pairs = []
    for p in sorted(paths):
        d, fn = p.rsplit('/', 1)
        pairs.append((f's3://{d}', fn))
    return pairs


def _claimed_labels(runs_root, this_manifest, stale_hours):
    """exp_labels in manifests of runs that haven't finished (no report.done).

    Keeps overlapping cron cycles from double-submitting exposures that are
    still queued or running. Claims older than `stale_hours` are ignored so a
    run that died without reporting doesn't block its exposures forever.
    """
    claimed = set()
    if not runs_root or not os.path.isdir(runs_root):
        return claimed
    now = time.time()
    for m in glob.glob(os.path.join(runs_root, '*', 'manifest.jsonl')):
        if os.path.abspath(m) == os.path.abspath(this_manifest):
            continue
        run_dir = os.path.dirname(m)
        if os.path.exists(os.path.join(run_dir, 'report.done')):
            continue
        if stale_hours and now - os.path.getmtime(m) > stale_hours * 3600:
            continue
        try:
            with open(m) as f:
                recs = [json.loads(line) for line in f if line.strip()]
        except (OSError, ValueError):
            continue
        # Skip manifests from other tools: roman-group-batch items have no
        # 'exp_label'; roman-l1-batch items are per-SCA ('type': 'sca_file')
        # and share labels with phot exposures, so key on type instead.
        claimed.update(it['exp_label'] for it in recs
                       if it.get('type') == 'exposure' and 'exp_label' in it)
    return claimed


def _needed_scas(args, phot_ns):
    """SCAs an exposure must have before it is run: all 18, cut down by
    roman-phot --scas and plan --detector."""
    from roman_mast import parse_int_spec, _norm_detector
    needed = set(range(1, 19))
    if phot_ns.scas:
        needed &= set(parse_int_spec(phot_ns.scas))
    if args.detector:
        needed &= {int(_norm_detector(args.detector)[3:])}
    return needed


def _hours_or_never(value):
    if str(value).lower() in ('never', 'none'):
        return None
    return float(value)


def _hours_since_end(exp, now):
    from astropy.time import Time
    t = exp.exposure_end_time or exp.exposure_start_time
    if t is None:
        return None
    try:
        return (now - Time(str(t), scale='utc').unix) / 3600
    except ValueError:
        return None


_VERIFIED_CACHE = 'verified_exposures.json'


def _load_verified(path):
    """Exposure keys already confirmed on MAST (json list of [visit_id, exposure])."""
    try:
        with open(path) as f:
            return {(str(v), int(e)) for v, e in json.load(f)}
    except (OSError, ValueError, TypeError):
        return set()


def _save_verified(path, keys):
    tmp = f'{path}.{os.getpid()}.tmp'
    try:
        with open(tmp, 'w') as f:
            json.dump(sorted([list(k) for k in keys]), f)
        os.replace(tmp, path)
    except OSError as exc:
        print(f'[batch] WARNING: could not write {path}: {exc}', file=sys.stderr)


def _gate_complete(res, candidates, needed, *, verify=True, partial_after=None,
                   limit=None, now=None, sentinel=True, cache_path=None):
    """Split MAST candidates into (ready, waiting).

    Ready: every SCA in `needed` has a file, per MAST's product list when
    `verify`, else per the metadata rows. Exposures already short of metadata
    rows wait without a MAST call. With `partial_after` (hours), an exposure
    that ended longer ago than that runs with the SCAs it has. Ready jobs carry
    the verified Exposure, so the worker only streams files that exist.

    sentinel: verify one SCA per exposure, not all 18 (58 min -> ~2 min for
    350 exposures). cache_path: exposures verified once (sentinel mode) are
    not sent to MAST again on later cycles.
    """
    from roman_mast import verify_exposures
    now = time.time() if now is None else now

    def stale(exp):
        if partial_after is None:
            return False
        age = _hours_since_end(exp, now)
        return age is not None and age > partial_after

    todo, waiting = [], []
    for label, job in candidates:
        if needed <= set(job.exp.scas) or stale(job.exp):
            todo.append((label, job))
        else:
            waiting.append((label, job.exp))

    known = _load_verified(cache_path) if (cache_path and sentinel) else set()
    ready = []
    # With --limit, verify a limit-sized batch at a time and stop when full.
    step = limit or max(1, len(todo))
    for i in range(0, len(todo), step):
        batch = todo[i:i + step]
        exps = [job.exp for _, job in batch]
        if verify:
            if sentinel:
                todo_v = [e for e in exps if e.key not in known]
                if len(todo_v) < len(exps):
                    print(f'[batch] {len(exps) - len(todo_v)} exposure(s) already verified '
                          f'on an earlier cycle', file=sys.stderr)
                got = {e.key: e for e in verify_exposures(res, todo_v, sentinel=True)}
                exps = [got.get(e.key, e) for e in exps]
                known.update(e.key for e in got.values() if e.scas)
                if cache_path:
                    _save_verified(cache_path, known)
            else:
                exps = verify_exposures(res, exps)
        for (label, _), exp in zip(batch, exps):
            have = needed & set(exp.scas)
            if have == needed:
                ready.append((label, roman_phot.ExposureJob(exp=exp)))
            elif have and stale(exp):
                print(f'[batch] {label}: running with {len(have)} of {len(needed)} '
                      f'SCA(s), missing {sorted(needed - have)} '
                      f'(ended {_hours_since_end(exp, now):.1f} h ago)', file=sys.stderr)
                ready.append((label, roman_phot.ExposureJob(exp=exp)))
            else:
                waiting.append((label, exp))
        if limit and len(ready) >= limit:
            break

    waiting.sort(key=lambda w: w[0])
    for label, exp in waiting[:20]:
        age = _hours_since_end(exp, now)
        age = f', ended {age:.1f} h ago' if age is not None else ''
        print(f'[batch] waiting: {label} has {len(needed & set(exp.scas))} of '
              f'{len(needed)} SCA(s), missing {sorted(needed - set(exp.scas))}{age}',
              file=sys.stderr)
    if len(waiting) > 20:
        print(f'[batch] waiting: ... and {len(waiting) - 20} more', file=sys.stderr)
    return ready, waiting


def cmd_plan(argv):
    from roman_mast import add_list_data_args

    if '--' in argv:
        i = argv.index('--')
        argv, phot_args = argv[:i], argv[i + 1:]
    else:
        phot_args = []

    ap = argparse.ArgumentParser(
        prog='roman-phot-batch plan',
        description='Write a manifest of exposures still to process. roman-phot '
                    'options (tuning, --no-stpsf, ...) go after "--".')
    add_list_data_args(ap)
    ap.add_argument('--exposures', default=None, metavar='SPEC',
                    help='Filename exposure numbers to keep (MAST mode), e.g. 1-4.')
    src = ap.add_argument_group('non-MAST inputs')
    src.add_argument('--uri-list', metavar='FILE',
                     help='Text file of S3/local URIs for many exposures (one per line).')
    src.add_argument('--s3-prefix', metavar='S3URI',
                     help='List *_cal.asdf under this anonymous S3 prefix.')
    ap.add_argument('--manifest', required=True, help='Output manifest (.jsonl).')
    ap.add_argument('--output-root', default=None,
                    help='Where roman-phot writes outputs (default: from --config / '
                         '~/config.ini / ./config.ini, as roman-phot does).')
    ap.add_argument('--chunk', type=int, default=1,
                    help='Exposures per array task (default 1). Larger chunks '
                         'amortize worker start-up + auth; aim for 10-60 min tasks.')
    ap.add_argument('--reprocess', nargs='?', const='now', default=None, metavar='BEFORE',
                    help='Redo exposures that are already done, overwriting their '
                         'outputs in place (no need to delete folders). Bare: every '
                         'selected exposure. With a UTC time (e.g. 2026-09-28T18:00Z): '
                         'only those finished before it; re-use the time to resume '
                         'a reprocess that did not finish.')
    # Old spelling, kept so existing command lines still work.
    ap.add_argument('--include-done', dest='reprocess', action='store_const', const='now',
                    help=argparse.SUPPRESS)
    ap.add_argument('--runs-root', default=None,
                    help='Skip exposures claimed by unfinished runs under this dir '
                         '(default: parent of the manifest\'s run dir).')
    ap.add_argument('--stale-hours', type=float, default=24.0,
                    help='Ignore claims from unfinished runs older than this (default 24).')
    ap.add_argument('--limit', type=int, default=None,
                    help='Plan at most this many exposures (oldest first).')
    ap.add_argument('--no-enumerate-products', dest='enumerate_products',
                    action='store_false',
                    help='The default: trust the metadata rows; the worker skips a file '
                         'it cannot stream yet. --enumerate-products asks MAST for one '
                         'SCA per candidate exposure (cached in <runs-root>/' + _VERIFIED_CACHE +
                         '); on 2026-11-12 that cost ~1.4 s per row and dropped ~7%% of '
                         'rows at random.')
    ap.add_argument('--verify-all-scas', action='store_true',
                    help='With --enumerate-products: check every SCA file, not one per '
                         'exposure (~1 h for 350 exposures).')
    ap.add_argument('--partial-after', type=_hours_or_never, default=24.0,
                    metavar='HOURS',
                    help='MAST mode: an exposure waits until every SCA it needs '
                         '(all 18, or --scas / --detector) has a file on MAST, then '
                         'runs once it ended more than HOURS ago with the SCAs it '
                         'has (default 24; a few exposures never get all 18). '
                         '"never" waits for ever.')
    ap.set_defaults(enumerate_products=False)
    ap.add_argument('--gaia', action='store_true',
                    help='Forward --gaia to roman-phot (overlay Gaia DR3 sources on '
                         'per-SCA PNGs and cache the query). Equivalent to passing '
                         '"-- --gaia".')
    ap.add_argument('--snr-threshold', type=float, default=None,
                    help='Forward --snr-threshold to roman-phot (apply SNR threshold). Equivalent to passing '
                         '"-- --snr-threshold".')
    args = ap.parse_args(argv)
    if '--gaia' not in phot_args:
        phot_args.append('--gaia')
    if args.snr_threshold is not None and '--snr-threshold' not in phot_args:
        phot_args.append('--snr-threshold {}'.format(args.snr_threshold))
    try:
        redo_before = _parse_utc(args.reprocess) if args.reprocess else None
    except argparse.ArgumentTypeError as exc:
        ap.error(str(exc))

    # Validate the roman-phot options now, not inside 500 array tasks.
    phot_ns = roman_phot.build_parser().parse_args(phot_args)
    phot_ns.quiet = getattr(phot_ns, 'quiet', False)
    if args.output_root:
        output_root = os.path.abspath(os.path.expandvars(os.path.expanduser(args.output_root)))
    else:
        output_root = roman_phot._resolve_output_root(phot_ns)
    timing = not phot_ns.no_timing

    if args.uri_list or args.s3_prefix:
        mode = 'uri'
        pairs = (roman_phot.load_uri_file(args.uri_list) if args.uri_list
                 else _list_s3_prefix(args.s3_prefix))
        if phot_ns.scas:
            # MAST jobs apply --scas in the worker; URI jobs carry explicit
            # pairs, so filter them here.
            from roman_mast import parse_int_spec
            wanted = set(parse_int_spec(phot_ns.scas))
            pairs = [(u, f) for u, f in pairs
                     if roman_phot.parse_filename(f)['sca_num'] in wanted]
        jobs = [roman_phot.ExposureJob(pairs=g) for g in _group_uri_pairs(pairs)]
    else:
        if not roman_phot.has_mast_filter(args) and args.days is None and args.start_date is None:
            sys.exit('[batch] ERROR: give MAST filters (--program/--days/...), '
                     '--l2-dir, --uri-list, or --s3-prefix')
        from roman_mast import list_data_from_args
        # --l2-dir: local L2 files (roman-l1-batch output), same exposure jobs.
        mode = 'l2' if args.l2_dir else 'mast'
        args.sca_only = True
        # The product-list check runs below, on the candidates only: over a
        # whole --days window it costs minutes, mostly on exposures already done.
        verify = args.enumerate_products
        args.enumerate_products = False
        res = list_data_from_args(args)
        jobs = [roman_phot.ExposureJob(exp=e) for e in roman_phot.select_exposures(res, args)]

    runs_root = args.runs_root or os.path.dirname(os.path.dirname(os.path.abspath(args.manifest)))
    claimed = _claimed_labels(runs_root, args.manifest, args.stale_hours)

    candidates, n_done, n_claimed = [], 0, 0
    for job in jobs:
        _, exp_label = roman_phot.exposure_output_dir(job, output_root)
        if is_done(job, output_root, timing, redo_before):
            n_done += 1
            continue
        if exp_label in claimed:
            n_claimed += 1
            continue
        candidates.append((exp_label, job))

    waiting = []
    if mode == 'mast':
        if (args.days is not None and args.partial_after is not None
                and args.partial_after >= args.days * 24):
            print(f'[batch] WARNING: --partial-after {args.partial_after:g} h is not '
                  f'shorter than --days {args.days:g}; an exposure that never gets '
                  f'all its SCAs leaves the search window before it runs',
                  file=sys.stderr)
        candidates, waiting = _gate_complete(
            res, candidates, _needed_scas(args, phot_ns), verify=verify,
            partial_after=args.partial_after, limit=args.limit,
            sentinel=not args.verify_all_scas,
            cache_path=os.path.join(runs_root, _VERIFIED_CACHE))

    items = []
    for exp_label, job in candidates:
        item = {'exp_label': exp_label}
        if job.exp is not None:
            item['mast'] = _exposure_to_dict(job.exp)
            if mode == 'l2':
                item['l2_files'] = {fn: res.missions.local_path(fn)
                                    for fn in job.exp.filenames}
        else:
            item['uri_pairs'] = [list(p) for p in job.pairs]
        items.append(item)
        if args.limit and len(items) >= args.limit:
            break

    n_tasks = math.ceil(len(items) / max(1, args.chunk)) if items else 0
    header = {
        'created_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
        'mode': mode,
        'output_root': output_root,
        'server': getattr(args, 'server', None),
        'chunk': max(1, args.chunk),
        'n_tasks': n_tasks,
        'phot_args': phot_args,
        'redo_before': _utc_iso(redo_before) if redo_before is not None else None,
    }
    write_manifest(args.manifest, header, items)
    print(f'[batch] {len(jobs)} exposure(s) found: {len(items)} to run, {n_done} already '
          f'done, {n_claimed} claimed by unfinished runs, {len(waiting)} waiting for '
          f'SCAs -> {args.manifest}', file=sys.stderr)
    if redo_before is not None:
        print(f'[batch] reprocessing outputs finished before {header["redo_before"]}; '
              f'to resume this reprocess later, plan again with '
              f'--reprocess {header["redo_before"]}', file=sys.stderr)
    if n_tasks:
        print(f'[batch] submit with: --array=0-{n_tasks - 1}  (chunk={header["chunk"]})',
              file=sys.stderr)
    # Last stdout line is machine-readable for submit.sh.
    print(n_tasks)


# ---------------------------------------------------------------------------
# run
# ---------------------------------------------------------------------------

def cmd_run(argv):
    ap = argparse.ArgumentParser(prog='roman-phot-batch run',
                                 description='Process one array task\'s slice of a manifest.')
    ap.add_argument('--manifest', required=True)
    ap.add_argument('--index', type=int,
                    default=int(os.environ.get('SLURM_ARRAY_TASK_ID', '0')),
                    help='Array task index (default: $SLURM_ARRAY_TASK_ID).')
    ap.add_argument('--chunk', type=int, default=None,
                    help='Override the manifest\'s exposures-per-task.')
    ap.add_argument('--force', action='store_true',
                    help='Re-run exposures even if their outputs are complete.')
    args = ap.parse_args(argv)

    header, items = read_manifest(args.manifest)
    chunk = args.chunk or header.get('chunk', 1)
    mine = items[args.index * chunk:(args.index + 1) * chunk]
    phot_args = roman_phot.build_parser().parse_args(header.get('phot_args', []))
    roman_phot._setup_quiet(phot_args)
    if header.get('server') and not getattr(phot_args, 'server', None):
        phot_args.server = header['server']
    output_root = header['output_root']
    timing = not phot_args.no_timing
    redo_before = (_parse_utc(header['redo_before'])
                   if header.get('redo_before') else None)

    jobs, skipped = [], []
    for it in mine:
        job = _job_from_item(it)
        if not args.force and is_done(job, output_root, timing, redo_before):
            skipped.append(it['exp_label'])
            continue
        # Reprocessing in place: drop the old done marker first, so if this
        # task dies part-way the exposure (now a mix of old and new files)
        # isn't mistaken for done by the next cycle.
        out_dir, label = roman_phot.exposure_output_dir(job, output_root)
        marker = _done_marker(out_dir, label, timing)
        if os.path.exists(marker):
            os.remove(marker)
        jobs.append((it['exp_label'], job))

    t0 = time.time()
    failed = []
    if jobs:
        missions = None
        if header.get('mode') == 'l2':
            from roman_mast import LocalMissions
            missions = LocalMissions({fn: path for it in mine
                                      for fn, path in it.get('l2_files', {}).items()})
        elif phot_args.prefetch and header.get('mode') == 'mast':
            from roman_mast import connect
            missions = connect(server=phot_args.server)
        failed = roman_phot.run_exposures(phot_args, [j for _, j in jobs],
                                          output_root=output_root, missions=missions)
    status = {
        'index': args.index,
        'finished_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
        'wall_s': round(time.time() - t0, 1),
        'host': roman_phot._host_info(roman_phot.resolve_workers(phot_args.workers,
                                                                 phot_args.mem_per_worker)),
        'done': [label for label, _ in jobs if label not in failed],
        'failed': failed,
        'skipped_already_done': skipped,
    }
    status_dir = os.path.join(os.path.dirname(os.path.abspath(args.manifest)), 'status')
    os.makedirs(status_dir, exist_ok=True)
    with open(os.path.join(status_dir, f'task_{args.index:05d}.json'), 'w') as f:
        json.dump(status, f, indent=1)
    print(f'[batch] task {args.index}: {len(status["done"])} done, {len(failed)} failed, '
          f'{len(skipped)} skipped in {status["wall_s"]}s', file=sys.stderr)
    if failed:
        sys.exit(1)


# ---------------------------------------------------------------------------
# report
# ---------------------------------------------------------------------------

def _percentiles(vals):
    a = np.asarray(vals, dtype=float)
    return {'n': int(a.size), 'total_s': round(float(a.sum()), 1),
            'p50_s': round(float(np.percentile(a, 50)), 2),
            'p90_s': round(float(np.percentile(a, 90)), 2),
            'max_s': round(float(a.max()), 2)}


def _write_csv(path, rows):
    import csv
    if not rows:
        return
    cols = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in rows:
            w.writerow({k: ('' if r.get(k) is None else r.get(k)) for k in cols})


def build_report(timing_paths):
    """Aggregate timing JSONs → (stage_rows, exposure_rows, text summary)."""
    sca_stage, main_stage, render = {}, {}, {}
    exp_rows = []
    sca_total, main_total = [], []
    for path in timing_paths:
        try:
            with open(path) as f:
                d = json.load(f)
        except (OSError, ValueError) as exc:
            print(f'[batch] WARNING: skipping {path}: {exc}', file=sys.stderr)
            continue
        scas = d.get('scas', [])
        for s in scas:
            sca_total.append(s['total_wall_s'])
            for st in s['stages']:
                sca_stage.setdefault(st['stage'], []).append(st['wall_s'])
        for st in d['main']['stages']:
            main_stage.setdefault(st['stage'], []).append(st['wall_s'])
        for r in d.get('renders', []):
            render.setdefault(r['task'].split('_sca')[0], []).append(r['wall_s'])
        main_total.append(d['main']['total_wall_s'])
        host = d.get('host', {})
        exp_rows.append({
            'exp_label': d['exp_label'],
            'written_utc': d.get('written_utc'),
            'wall_s': d['main']['total_wall_s'],
            'n_scas': len(scas),
            'sca_wall_sum_s': round(sum(s['total_wall_s'] for s in scas), 1),
            'sca_wall_max_s': max((s['total_wall_s'] for s in scas), default=None),
            'peak_rss_mb_max': max((s.get('peak_rss_mb', 0) for s in scas), default=None),
            'n_point': sum(s.get('n_point', 0) for s in scas),
            'n_extended': sum(s.get('n_extended', 0) for s in scas),
            'workers': host.get('workers'),
            'hostname': host.get('hostname'),
            'slurm_job_id': host.get('slurm_job_id'),
            'slurm_array_task_id': host.get('slurm_array_task_id'),
            'render_errors': len(d.get('render_errors', [])),
        })

    stage_rows = []
    sca_sum = sum(sca_total) or 1.0
    for level, table in (('sca', sca_stage), ('exposure', main_stage), ('render', render)):
        for name, vals in sorted(table.items(), key=lambda kv: -sum(kv[1])):
            row = {'level': level, 'stage': name, **_percentiles(vals)}
            if level == 'sca' and not name.startswith('stream.'):
                row['share_of_sca_time'] = round(sum(vals) / sca_sum, 3)
            stage_rows.append(row)

    lines = []
    if exp_rows:
        n_sca = sum(r['n_scas'] for r in exp_rows)
        lines.append(f'{len(exp_rows)} exposure(s), {n_sca} SCA(s)')
        lines.append(f'exposure wall   p50={np.median(main_total):.1f}s  '
                     f'max={max(main_total):.1f}s')
        if sca_total:
            lines.append(f'SCA wall        p50={np.median(sca_total):.1f}s  '
                         f'p90={np.percentile(sca_total, 90):.1f}s  max={max(sca_total):.1f}s  '
                         f'-> {3600.0 / np.median(sca_total):.0f} SCA/hour/worker')
        lines.append('')
        lines.append(f'{"per-SCA stage":24s} {"share":>6s} {"p50":>8s} {"p90":>8s} {"max":>8s}')
        for r in stage_rows:
            if r['level'] == 'sca':
                share = f'{100 * r["share_of_sca_time"]:5.1f}%' if 'share_of_sca_time' in r else '     -'
                lines.append(f'{r["stage"]:24s} {share:>6s} {r["p50_s"]:8.2f} '
                             f'{r["p90_s"]:8.2f} {r["max_s"]:8.2f}')
    return stage_rows, exp_rows, '\n'.join(lines)


def _run_index(labels, output_root):
    """Concatenate per-exposure summary + metadata CSVs into one index."""
    import csv
    rows = []
    for label in labels:
        matches = glob.glob(os.path.join(output_root, '*', label, f'{label}_summary.csv'))
        if not matches:
            continue
        d = os.path.dirname(matches[0])
        meta = {}
        mpath = os.path.join(d, f'{label}_metadata.csv')
        if os.path.exists(mpath):
            with open(mpath) as f:
                meta = next(csv.DictReader(f), {}) or {}
        with open(matches[0]) as f:
            for r in csv.DictReader(f):
                rows.append({'exp_label': label, **r,
                             **{k: v for k, v in meta.items() if k != 'exp_label'}})
    return rows


def cmd_report(argv):
    ap = argparse.ArgumentParser(prog='roman-phot-batch report',
                                 description='Aggregate timing JSONs into stage statistics.')
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument('--manifest', help='Report on this run\'s exposures; writes into its dir '
                                      'and marks the run finished (report.done).')
    g.add_argument('--output-root', help='Report on every *_timing.json under this dir.')
    ap.add_argument('--out-dir', default=None, help='Where to write the report CSVs.')
    args = ap.parse_args(argv)

    if args.manifest:
        header, items = read_manifest(args.manifest)
        output_root = header['output_root']
        labels = [it['exp_label'] for it in items]
        redo_before = (_parse_utc(header['redo_before']) if header.get('redo_before')
                       else None)
        # Where roman-phot actually writes (<root>/<program>/exposures/<label>/);
        # the old <root>/*/<label> glob found none of them. With --reprocess,
        # a timing file older than the plan = the exposure was killed this run
        # and still holds the previous outputs.
        paths, stale = [], []
        for it in items:
            job = _job_from_item(it)
            out_exp, label = roman_phot.exposure_output_dir(job, output_root)
            p = _done_marker(out_exp, label, True)
            if not os.path.exists(p):
                continue
            if redo_before is not None and os.path.getmtime(p) < redo_before:
                stale.append(label)
            else:
                paths.append(p)
        out_dir = args.out_dir or os.path.dirname(os.path.abspath(args.manifest))
    else:
        output_root = args.output_root
        stale, header = [], {}
        paths = sorted(glob.glob(os.path.join(output_root, '*', '*', '*_timing.json')))
        labels = [os.path.basename(p)[:-len('_timing.json')] for p in paths]
        out_dir = args.out_dir or output_root

    stage_rows, exp_rows, text = build_report(paths)
    os.makedirs(out_dir, exist_ok=True)
    _write_csv(os.path.join(out_dir, 'timing_stages.csv'), stage_rows)
    _write_csv(os.path.join(out_dir, 'timing_exposures.csv'), exp_rows)
    _write_csv(os.path.join(out_dir, 'run_summary.csv'), _run_index(labels, output_root))

    if args.manifest:
        statuses = []
        for p in sorted(glob.glob(os.path.join(out_dir, 'status', 'task_*.json'))):
            with open(p) as f:
                statuses.append(json.load(f))
        failed = sorted({l for s in statuses for l in s.get('failed', [])})
        missing = sorted(set(labels) - {r['exp_label'] for r in exp_rows})
        text += (f'\n\nmanifest: {len(labels)} exposure(s); {len(exp_rows)} with timing; '
                 f'{len(failed)} failed; {len(missing)} missing (killed/never ran)')
        if missing:
            text += '\n  missing: ' + ', '.join(missing[:20]) + (' ...' if len(missing) > 20 else '')
        if stale:
            text += (f'\n  {len(stale)} of them still hold outputs from before this '
                     f'reprocess (killed mid-run, e.g. OOM)')
        redo = sorted(set(missing) | set(failed))
        with open(os.path.join(out_dir, 'retry.txt'), 'w') as f:
            f.writelines(l + '\n' for l in redo)
        if redo:
            hint = (f' --reprocess {header["redo_before"]}' if header.get('redo_before')
                    else '')
            text += (f'\n  {len(redo)} to redo -> retry.txt; resume with the same '
                     f'submit command{hint}')
        with open(os.path.join(out_dir, 'report.done'), 'w') as f:
            f.write(time.strftime('%Y-%m-%dT%H:%M:%SZ\n', time.gmtime()))

    with open(os.path.join(out_dir, 'timing_report.txt'), 'w') as f:
        f.write(text + '\n')
    print(text)


# ---------------------------------------------------------------------------
# warm-cache
# ---------------------------------------------------------------------------

def _warm_one(filt, sca, r_ap):
    import roman_photometry as rp
    t0 = time.perf_counter()
    rp.make_aperture_correction(filt, f'WFI{sca:02d}', r_ap, grid_size=3,
                                image_shape=(4088, 4088))
    return filt, sca, time.perf_counter() - t0


def cmd_warm_cache(argv):
    from concurrent.futures import ProcessPoolExecutor, as_completed
    import multiprocessing
    from roman_mast import parse_int_spec

    ap = argparse.ArgumentParser(
        prog='roman-phot-batch warm-cache',
        description='Precompute STPSF aperture-correction grids into '
                    '$ROMAN_APCORR_CACHE_DIR so array tasks never compute PSFs.')
    ap.add_argument('--filters', required=True, help='Comma-separated, e.g. F062,F087,F106')
    ap.add_argument('--scas', default='1-18')
    ap.add_argument('--aper', type=float, default=2.5,
                    help='Aperture radius in FWHM units, as roman-phot --aper (default 2.5).')
    ap.add_argument('--workers', type=int, default=None)
    args = ap.parse_args(argv)

    if not os.environ.get('ROMAN_APCORR_CACHE_DIR'):
        print('[batch] WARNING: ROMAN_APCORR_CACHE_DIR is not set; warming '
              '~/.cache/roman-mast-tools/apcorr on this node only', file=sys.stderr)
    import roman_pointext_demo as rpd
    # photometer_points uses AP_RADIUS_FWHM (= --aper) x FWHM_POINT_PIX
    r_ap = args.aper * rpd.FWHM_POINT_PIX
    tasks = [(f.strip().upper(), s, r_ap) for f in args.filters.split(',') if f.strip()
             for s in parse_int_spec(args.scas)]
    n = roman_phot.resolve_workers(args.workers, None)
    with ProcessPoolExecutor(max_workers=n, mp_context=multiprocessing.get_context('spawn')) as pool:
        for fut in as_completed([pool.submit(_warm_one, *t) for t in tasks]):
            filt, sca, dt = fut.result()
            print(f'[batch] apcorr {filt}/WFI{sca:02d} ready ({dt:.1f}s)', file=sys.stderr)


# ---------------------------------------------------------------------------

COMMANDS = {'plan': cmd_plan, 'run': cmd_run, 'report': cmd_report,
            'warm-cache': cmd_warm_cache}


@roman_cmdlog.logged('roman-phot-batch')
def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if argv[:1] in (['-h'], ['--help']):
        print(__doc__)
        print(f'usage: roman-phot-batch {{{",".join(COMMANDS)}}} ...  (roman-phot-batch <command> -h)')
        return 0
    if not argv or argv[0] not in COMMANDS:
        print(__doc__, file=sys.stderr)
        sys.exit(f'usage: roman-phot-batch {{{",".join(COMMANDS)}}} ...')
    COMMANDS[argv[0]](argv[1:])


if __name__ == '__main__':
    main()
