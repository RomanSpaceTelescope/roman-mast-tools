#!/usr/bin/env python
"""Run roman-epsf-lib build as a SLURM job array, one task per (filter, SCA).

roman-epsf-lib build makes the (filter, SCA) ePSFs one after the other in a
single process: about half a minute to a minute each (photutils EPSFBuilder
on up to 9 x 200 stars, then the library fit to every star collected), so
a library of 8 filters x 18 SCAs takes over two hours. The pairs are
independent. This splits them: plan lists the pairs that have star files,
every array task builds its own pairs into LIB/epsf/, and report writes the
library report (LIB/report/) from all of them at the end, the same files a
single build writes. See slurm/submit_epsf_lib.sh and slurm/README.md.

    # 1. Plan: (filter, SCA) pairs with star files → manifest; the last
    #    stdout line is the number of array tasks. Takes roman-epsf-lib
    #    build's options.
    roman-epsf-lib-batch plan --manifest runs/X/manifest.jsonl LIB --filters F158 F213

    # 2. Run: array task I builds its pair(s) (--chunk pairs per task).
    roman-epsf-lib-batch run --manifest runs/X/manifest.jsonl --index $SLURM_ARRAY_TASK_ID

    # 3. Report: LIB/report/ from every pair that built (and history.csv),
    #    plus epsf_summary.csv and retry.txt in the run folder.
    roman-epsf-lib-batch report --manifest runs/X/manifest.jsonl

On one machine, roman-epsf-lib build --workers N does the same with N
processes.
"""

import argparse
import csv
import json
import os
import resource
import socket
import sys
import time
import warnings

import numpy as np

import roman_cmdlog
import roman_epsf_lib


def _log(msg):
    print(f'[epsf-lib-batch] {msg}', file=sys.stderr, flush=True)


def _utc_now():
    return time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())


def _json_default(o):
    if hasattr(o, 'item'):
        return o.item()
    return str(o)


# ---------------------------------------------------------------------------
# Manifest I/O (same JSONL shape as the other batch tools: header + items)
# ---------------------------------------------------------------------------

def write_manifest(path, header, items):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    tmp = path + '.tmp'
    with open(tmp, 'w') as f:
        f.write(json.dumps({'type': 'header', **header}) + '\n')
        for it in items:
            f.write(json.dumps({'type': 'pair', **it}) + '\n')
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


def _run_dir(manifest):
    return os.path.dirname(os.path.abspath(manifest))


def _part_path(manifest, item):
    """Report rows of one built pair (written by run, read by report)."""
    return os.path.join(_run_dir(manifest), 'parts',
                        f"{item['filter']}_sca{int(item['sca']):02d}.json")


def _status_path(manifest, item):
    return os.path.join(_run_dir(manifest), 'status',
                        f"{item['filter']}_sca{int(item['sca']):02d}.json")


# ---------------------------------------------------------------------------
# plan / run / report
# ---------------------------------------------------------------------------

def cmd_plan(argv):
    ap = argparse.ArgumentParser(
        prog='roman-epsf-lib-batch plan',
        description='List the (filter, SCA) pairs of an ePSF library that have star files '
                    'into a manifest. Takes roman-epsf-lib build\'s options. Prints the number '
                    'of array tasks as the last stdout line.')
    ap.add_argument('--manifest', required=True, help='Output manifest (.jsonl).')
    ap.add_argument('--chunk', type=int, default=1,
                    help='(filter, SCA) pairs per array task (default: %(default)s).')
    roman_epsf_lib.add_build_args(ap)
    args = ap.parse_args(argv)
    if args.chunk < 1:
        ap.error('--chunk must be >= 1')

    lib = os.path.abspath(args.lib)
    tasks = roman_epsf_lib.build_tasks(lib, filters=args.filters, scas=args.scas)
    items = []
    for i, (f, sca) in enumerate(tasks):
        d = os.path.join(lib, 'stars', f, f'sca{sca:02d}')
        n_files = sum(1 for p in os.listdir(d) if p.endswith('.fits'))
        items.append({'index': i, 'task': i // args.chunk, 'filter': f, 'sca': sca,
                      'n_files': n_files})
    n_tasks = -(-len(items) // args.chunk)
    header = {'lib': lib, 'build_kwargs': roman_epsf_lib.build_kwargs(args),
              'quiet': args.quiet, 'chunk': args.chunk, 'n_pairs': len(items),
              'n_tasks': n_tasks, 'planned_utc': _utc_now()}
    write_manifest(args.manifest, header, items)
    by_f = {}
    for it in items:
        by_f.setdefault(it['filter'], []).append(it)
    for f, its in by_f.items():
        _log(f"{f}: {len(its)} SCA(s) "
             f"({', '.join(str(it['sca']) for it in its)}), "
             f"{sum(it['n_files'] for it in its)} star file(s)")
    _log(f'{len(items)} pair(s) in {n_tasks} task(s) → {args.manifest}')
    print(n_tasks)


def cmd_run(argv):
    ap = argparse.ArgumentParser(
        prog='roman-epsf-lib-batch run',
        description='Build the (filter, SCA) pair(s) of one array task.')
    ap.add_argument('--manifest', required=True)
    ap.add_argument('--index', type=int,
                    default=int(os.environ.get('SLURM_ARRAY_TASK_ID', '0')),
                    help='0-based task index (default: $SLURM_ARRAY_TASK_ID).')
    args = ap.parse_args(argv)

    header, items = read_manifest(args.manifest)
    mine = [it for it in items if it['task'] == args.index]
    if not mine:
        sys.exit(f"--index {args.index}: manifest has {header['n_tasks']} task(s)")
    lib, kw = header['lib'], header['build_kwargs']
    rc = 0
    for it in mine:
        label = f"{it['filter']} SCA {int(it['sca']):02d}"
        status = {'index': it['index'], 'task': args.index, 'filter': it['filter'],
                  'sca': it['sca'], 'host': socket.gethostname(),
                  'job': os.environ.get('SLURM_ARRAY_JOB_ID') or os.environ.get('SLURM_JOB_ID'),
                  'started_utc': _utc_now()}
        part = _part_path(args.manifest, it)
        os.makedirs(os.path.dirname(part), exist_ok=True)
        os.makedirs(os.path.dirname(_status_path(args.manifest, it)), exist_ok=True)
        for old in (part, part[:-5] + '.npy'):   # a requeued task: don't report an old build
            if os.path.exists(old):
                os.remove(old)
        t0 = time.time()
        try:
            r = roman_epsf_lib.build_sca(lib, it['filter'], int(it['sca']),
                                         quiet=header.get('quiet', False), **kw)
        except Exception as e:          # noqa: BLE001 - record and go on to the next pair
            import traceback
            traceback.print_exc()
            state, extra, rc = 'failed', {'error': f'{type(e).__name__}: {e}'}, 1
        else:
            if r is None:
                state, extra = 'empty', {'error': 'too few stars (or none selected)'}
            else:
                zones = r[2][2]
                state = 'ok'
                extra = {'n_stars': int(np.sum(zones['n_stars'][zones['source'] == 'zone'])),
                         'n_exposures': len(r[1]), 'n_rejected': len(r[3]),
                         'n_zone_fallback': int((zones['source'] == 'sca').sum())}
                rec = {'zone_rows': r[0], 'exp_rows': r[1], 'rej_rows': r[3],
                       'wing_rows': r[4] if len(r) > 4 else [],
                       'history': roman_epsf_lib.history_row(it['filter'], int(it['sca']), r, kw)}
                # The cube as built (float64; LIB/epsf/ has float32), so the
                # report plot is the one a single build makes.
                np.save(part[:-5] + '.npy', r[2][0])
                with open(part + '.tmp', 'w') as f:
                    json.dump(rec, f, default=_json_default)
                os.replace(part + '.tmp', part)
        status.update(state=state, finished_utc=_utc_now(),
                      wall_s=round(time.time() - t0, 1),
                      max_rss_gb=round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 ** 2, 2),
                      **extra)
        with open(_status_path(args.manifest, it), 'w') as f:
            json.dump(status, f, indent=1)
        _log(f"task {args.index} {label}: {state}, {status['wall_s']:.0f} s, "
             f"peak {status['max_rss_gb']} GB")
    if rc:
        sys.exit(rc)


def _load_built(lib, f, sca, part):
    """(cube, oversampling, zones) of a built pair, as build_sca returns it."""
    g = roman_epsf_lib.load_grid(lib, f, sca)
    npy = part[:-5] + '.npy'
    if g is None or not os.path.exists(npy):
        return None
    zones = g.zones
    zones.convert_bytestring_to_unicode()
    return np.load(npy), g.oversampling, zones


def cmd_report(argv):
    ap = argparse.ArgumentParser(
        prog='roman-epsf-lib-batch report',
        description='Write the library report (LIB/report/) from every pair that built, '
                    'and summarize the run: epsf_summary.csv, retry.txt.')
    ap.add_argument('--manifest', required=True)
    args = ap.parse_args(argv)

    header, items = read_manifest(args.manifest)
    # build --out: the ePSFs and the report live there, the stars in lib.
    lib = header['build_kwargs'].get('out') or header['lib']
    run_dir = _run_dir(args.manifest)
    quiet = header.get('quiet', False)
    rows, counts, results, hist = [], {}, {}, []
    for it in items:
        st = {}
        sp = _status_path(args.manifest, it)
        if os.path.exists(sp):
            with open(sp) as f:
                st = json.load(f)
        state = st.get('state', 'missing')
        part = _part_path(args.manifest, it)
        if state == 'ok':
            built = _load_built(lib, it['filter'], int(it['sca']), part)
            if not os.path.exists(part) or built is None:
                state, st['error'] = 'failed', 'task finished but its outputs are missing'
            else:
                with open(part) as f:
                    rec = json.load(f)
                results.setdefault(it['filter'], []).append(
                    (int(it['sca']), (rec['zone_rows'], rec['exp_rows'], built, rec['rej_rows'],
                                      rec.get('wing_rows', []))))
                hist.append(rec['history'])
        counts[state] = counts.get(state, 0) + 1
        rows.append({'index': it['index'], 'task': it['task'], 'filter': it['filter'],
                     'sca': it['sca'], 'n_files': it['n_files'], 'state': state,
                     'n_stars': st.get('n_stars'), 'n_exposures': st.get('n_exposures'),
                     'n_rejected': st.get('n_rejected'),
                     'n_zone_fallback': st.get('n_zone_fallback'),
                     'wall_s': st.get('wall_s'), 'max_rss_gb': st.get('max_rss_gb'),
                     'host': st.get('host'), 'error': st.get('error')})

    rdir = os.path.join(lib, 'report')
    os.makedirs(rdir, exist_ok=True)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        for f, res in results.items():
            roman_epsf_lib.write_report(lib, f, res, quiet=quiet)
    # history.csv gets each build once, also when the report runs again
    # after a retry.
    logged_path = os.path.join(run_dir, 'history_logged.json')
    logged = set()
    if os.path.exists(logged_path):
        with open(logged_path) as f:
            logged = {tuple(k) for k in json.load(f)}
    new = [h for h in hist if (h['filter'], h['sca'], h['built_utc']) not in logged]
    roman_epsf_lib._write_csv(new, os.path.join(rdir, 'history.csv'), append=True)
    logged |= {(h['filter'], h['sca'], h['built_utc']) for h in new}
    with open(logged_path, 'w') as f:
        json.dump(sorted(logged), f)

    with open(os.path.join(run_dir, 'epsf_summary.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]) if rows else ['index'])
        w.writeheader()
        w.writerows(rows)
    # Rerun whole tasks: a task holds --chunk pairs.
    retry = sorted({r['task'] for r in rows if r['state'] in ('failed', 'missing')})
    retry_path = os.path.join(run_dir, 'retry.txt')
    if retry:
        with open(retry_path, 'w') as f:
            f.write(','.join(str(i) for i in retry) + '\n')
    elif os.path.exists(retry_path):
        os.remove(retry_path)
    walls = [r['wall_s'] for r in rows if r['state'] == 'ok' and r['wall_s'] is not None]
    rss = [r['max_rss_gb'] for r in rows if r['state'] == 'ok' and r['max_rss_gb'] is not None]
    _log(f'{len(items)} pair(s): ' + ', '.join(f'{n} {s}' for s, n in sorted(counts.items()))
         + (f'; ok pairs took {min(walls):.0f}-{max(walls):.0f} s, peak {max(rss):.2f} GB'
            if walls else ''))
    for r in rows:
        if r['state'] not in ('ok',):
            _log(f"  {r['filter']} SCA {int(r['sca']):02d} (task {r['task']}): {r['state']}"
                 + (f" {r['error']}" if r['error'] else ''))
    if retry:
        _log(f'rerun tasks {",".join(map(str, retry))}: slurm/submit_epsf_lib.sh --retry {run_dir}')
    if results:
        _log(f'report → {rdir}')
    with open(os.path.join(run_dir, 'report.done'), 'w') as f:
        f.write(_utc_now() + '\n')


COMMANDS = {'plan': cmd_plan, 'run': cmd_run, 'report': cmd_report}


@roman_cmdlog.logged('roman-epsf-lib-batch')
def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if argv[:1] in (['-h'], ['--help']):
        print(__doc__)
        print(f'usage: roman-epsf-lib-batch {{{",".join(COMMANDS)}}} ...  (roman-epsf-lib-batch <command> -h)')
        return 0
    if not argv or argv[0] not in COMMANDS:
        print(__doc__, file=sys.stderr)
        sys.exit(f'usage: roman-epsf-lib-batch {{{",".join(COMMANDS)}}} ...')
    COMMANDS[argv[0]](argv[1:])


if __name__ == '__main__':
    main()
