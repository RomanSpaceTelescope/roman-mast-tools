#!/usr/bin/env python
"""Run roman-fits --stack or roman-mosaic as a SLURM job array, one task per
--group-by group.

Both tools loop over their groups one after the other in a single process.
For a whole program (dozens of dither groups, each taking minutes to hours
of MAST downloads) that is the slow part, and the groups are independent.
This splits them: plan lists the groups once, then every array task runs the
same command for its own group (``--groups N``). See slurm/submit_groups.sh
and slurm/README.md.

    # 1. Plan: list the groups (the tool's own --list) into a manifest; the
    #    last stdout line is the number of array tasks.
    roman-group-batch plan --manifest runs/X/manifest.jsonl \\
        roman-mosaic --program 1084 --filter F158

    # 2. Run: array task I makes group I (0-based) of the manifest.
    roman-group-batch run --manifest runs/X/manifest.jsonl --index $SLURM_ARRAY_TASK_ID

    # 3. Report: one row per group (ok / failed / missing) in
    #    groups_summary.csv, plus retry.txt with the task indices to rerun.
    roman-group-batch report --manifest runs/X/manifest.jsonl

Group numbers come from the order MAST returns the exposures in, so a new
exposure on MAST between plan and run could move or change a group. Each
task therefore lists the groups again and runs the one whose members match
the plan; if none does, it fails and says so rather than make something
other than what was planned (--no-verify skips the check).

One big group (a 36-exposure dither group is ~1.6 h of downloads) can be
split too, for roman-mosaic: plan --split N gives every group a 'ref' task
(plans the grid, puts the first exposure on it), part tasks of N other
exposures each, registered against that first exposure and run side by
side, and a 'merge' task that adds the parts up and writes the mosaic.
run --stage ref|part|merge picks the task list; submit_groups.sh chains the
three arrays with dependencies.

Outputs land where the tool would put them. Without --out-dir in the tool's
arguments, plan's --output-root (default $ROMAN_PHOT_OUTPUT_ROOT) gives the
same layout the tools use by default:
<root>/<program>/exposures/<stack> and <root>/<program>/mosaics/<mosaic>.
"""

import argparse
import csv
import json
import os
import resource
import socket
import subprocess
import sys
import tempfile
import time

import roman_cmdlog

# tool → (module, sub-folder of <root>/<program>/ it writes into)
TOOLS = {
    'roman-fits': ('roman_fits', 'exposures'),
    'roman-mosaic': ('roman_mosaic', 'mosaics'),
}


def _log(msg):
    print(f'[group-batch] {msg}', file=sys.stderr, flush=True)


def _utc_now():
    return time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())


def _opt_value(args, name):
    """Value of option `name` in an argv list ('--to fits' or '--to=fits');
    True for a bare flag, None when absent. The last occurrence wins, as in
    argparse."""
    val = None
    for i, a in enumerate(args):
        if a == name:
            nxt = args[i + 1] if i + 1 < len(args) else None
            val = nxt if nxt is not None and not nxt.startswith('--') else True
        elif a.startswith(name + '='):
            val = a.split('=', 1)[1]
    return val


def check_tool_args(tool, args):
    """Reject tool arguments that can't run as one-group array tasks.
    Returns an error message or None."""
    for opt in ('--list', '--groups-json', '--from-tiles'):
        if _opt_value(args, opt) is not None:
            return f'{opt} is added per task by roman-group-batch; leave it out'
    if tool == 'roman-fits':
        if _opt_value(args, '--stack') is None:
            return 'roman-fits needs --stack (the per-group mode)'
        if _opt_value(args, '--coadd') is not None:
            return 'roman-fits --coadd has no --group-by groups'
        to = _opt_value(args, '--to')
        if to not in (None, 'fits'):
            return f'roman-fits --to {to}: batch stacks are written as FITS'
    return None


def list_groups(tool, tool_args, path, max_rows=None):
    """Run the tool's --list with --groups-json PATH and return the parsed
    JSON. The tool's printout goes to stderr."""
    module = TOOLS[tool][0]
    cmd = [sys.executable, '-m', module, *tool_args,
           '--list', '--groups-json', path]
    if max_rows is not None:
        cmd += ['--max-rows', str(max_rows)]
    r = subprocess.run(cmd, stdout=sys.stderr.fileno())
    if r.returncode != 0 or not os.path.exists(path):
        raise RuntimeError(f'{tool} --list failed (exit {r.returncode})')
    with open(path) as f:
        return json.load(f)


def _member_key(group):
    return frozenset((m['visit_id'], int(m['exposure']))
                     for m in group['members'])


def match_group(planned, groups):
    """The group in `groups` with exactly the planned members, else None
    and the best partial match (for the error message)."""
    want = _member_key(planned)
    best, best_n = None, -1
    for g in groups:
        have = _member_key(g)
        if have == want:
            return g, None
        n = len(have & want)
        if n > best_n:
            best, best_n = g, n
    return None, best


def group_out_root(header, group):
    """--out-dir to add for this group (None when the user gave one or no
    output root is set)."""
    root = header.get('output_root')
    if not root:
        return None
    prog = group.get('program')
    program = (f'{int(prog):05d}' if prog is not None
               else group['members'][0]['visit_id'][:5])
    return os.path.join(root, program, TOOLS[header['tool']][1])


STAGES = ('ref', 'part', 'merge')


def _n_parts(n_exposures, chunk):
    """Part tasks of a split group (besides ref and merge)."""
    return -(-(int(n_exposures) - 1) // int(chunk))


def stage_tasks(header, items, stage=None):
    """The array tasks of one stage, as (group item, part number or None).
    stage None = the whole-group tasks of an unsplit manifest."""
    if not header.get('split_chunk'):
        if stage is not None:
            raise ValueError('this manifest is not split; leave out --stage')
        return [(it, None) for it in items]
    if stage not in STAGES:
        raise ValueError(f'split manifest: --stage must be one of {STAGES}')
    if stage == 'part':
        return [(it, k) for it in items for k in range(1, it['n_parts'] + 1)]
    return [(it, None) for it in items]


def _status_name(stage, index):
    return f'{stage or "group"}_{index:05d}.json'


def _split_args(header, stage, part):
    if not header.get('split_chunk'):
        return []
    return ['--split-stage', str(part) if stage == 'part' else stage,
            '--split-chunk', str(header['split_chunk'])]


# ---------------------------------------------------------------------------
# Manifest I/O (same JSONL shape as roman-phot-batch: header line + items)
# ---------------------------------------------------------------------------

def write_manifest(path, header, items):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    tmp = path + '.tmp'
    with open(tmp, 'w') as f:
        f.write(json.dumps({'type': 'header', **header}) + '\n')
        for it in items:
            f.write(json.dumps({'type': 'group', **it}) + '\n')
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


# ---------------------------------------------------------------------------
# plan / run / report
# ---------------------------------------------------------------------------

def cmd_plan(argv):
    ap = argparse.ArgumentParser(
        prog='roman-group-batch plan',
        description='List the groups of a roman-fits --stack / roman-mosaic '
                    'command into a manifest, one array task per group. '
                    'Prints the number of tasks as the last stdout line.')
    ap.add_argument('--manifest', required=True, help='Output manifest (.jsonl).')
    ap.add_argument('--output-root',
                    default=os.environ.get('ROMAN_PHOT_OUTPUT_ROOT') or None,
                    help='Write under ROOT/<program>/exposures|mosaics/ when '
                         'the tool arguments have no --out-dir (default '
                         '$ROMAN_PHOT_OUTPUT_ROOT; unset = the tool\'s own '
                         'default: config.ini output_root, else the job\'s '
                         'working directory).')
    ap.add_argument('--split', type=int, default=None, metavar='N',
                    help='roman-mosaic: split every group into a ref task, '
                         'part tasks of N exposures each and a merge task. '
                         'The last stdout line is then "<groups> <parts>".')
    ap.add_argument('tool', choices=sorted(TOOLS))
    ap.add_argument('tool_args', nargs=argparse.REMAINDER,
                    help='The tool\'s arguments, as on the command line.')
    args = ap.parse_args(argv)

    err = check_tool_args(args.tool, args.tool_args)
    if err:
        ap.error(err)
    if args.split is not None:
        if args.tool != 'roman-mosaic':
            ap.error('--split is for roman-mosaic')
        if args.split < 1:
            ap.error('--split N needs N >= 1')
    for opt in ('--split-stage', '--split-chunk'):
        if _opt_value(args.tool_args, opt) is not None:
            ap.error(f'{opt} is added per task; use plan --split N')
    if (_opt_value(args.tool_args, '--split-dir') is not None
            and args.split is None):
        ap.error('--split-dir goes with plan --split N')
    run_dir = os.path.dirname(os.path.abspath(args.manifest))
    os.makedirs(run_dir, exist_ok=True)
    listing = list_groups(args.tool, args.tool_args,
                          os.path.join(run_dir, 'groups.json'))
    groups = listing['groups']
    own_out = _opt_value(args.tool_args, '--out-dir') is not None
    header = {
        'tool': args.tool,
        'tool_args': args.tool_args,
        'output_root': (None if own_out or not args.output_root
                        else os.path.abspath(args.output_root)),
        'group_by': listing.get('group_by'),
        'n_groups': len(groups),
        'split_chunk': args.split,
        'planned_utc': _utc_now(),
    }
    items = [{'index': i, **g} for i, g in enumerate(groups)]
    if args.split:
        for it in items:
            it['n_parts'] = _n_parts(it['n_exposures'], args.split)
    write_manifest(args.manifest, header, items)
    if not own_out and not header['output_root']:
        _log('no --out-dir and no --output-root/$ROMAN_PHOT_OUTPUT_ROOT: '
             'outputs go to the tool default (config.ini output_root, '
             'else each job\'s working directory)')
    for it in items:
        out = group_out_root(header, it)
        _log(f"task {it['index']}: group {it['number']} {it['label']} "
             f"({it['n_exposures']} exp, {it['n_sca_files']} SCA files)"
             + (f", ref + {it['n_parts']} part(s) + merge"
                if args.split else '')
             + (f" → {os.path.join(out, it['out_name'])}" if out else ''))
    _log(f'{len(items)} group(s) → {args.manifest}')
    if args.split:
        print(len(items), sum(it['n_parts'] for it in items))
    else:
        print(len(items))


def cmd_run(argv):
    ap = argparse.ArgumentParser(
        prog='roman-group-batch run',
        description='Make one group of a manifest (one array task).')
    ap.add_argument('--manifest', required=True)
    ap.add_argument('--index', type=int,
                    default=int(os.environ.get('SLURM_ARRAY_TASK_ID', '0')),
                    help='0-based task index (default: $SLURM_ARRAY_TASK_ID).')
    ap.add_argument('--stage', choices=STAGES, default=None,
                    help='Split manifests (plan --split): which task list '
                         '--index counts in.')
    ap.add_argument('--no-verify', action='store_true',
                    help='Use the planned group number without listing the '
                         'groups again (saves one MAST query; wrong group if '
                         'MAST gained exposures since the plan).')
    args = ap.parse_args(argv)

    header, items = read_manifest(args.manifest)
    try:
        tasks = stage_tasks(header, items, args.stage)
    except ValueError as e:
        ap.error(str(e))
    if not 0 <= args.index < len(tasks):
        sys.exit(f'--index {args.index}: manifest has {len(tasks)} '
                 f'{args.stage or "group"} task(s)')
    item, part = tasks[args.index]
    tool, tool_args = header['tool'], list(header['tool_args'])
    status = {'index': args.index, 'stage': args.stage, 'part': part,
              'group_index': item['index'], 'planned_number': item['number'],
              'label': item['label'], 'out_name': item['out_name'],
              'host': socket.gethostname(),
              'job': os.environ.get('SLURM_ARRAY_JOB_ID')
                     or os.environ.get('SLURM_JOB_ID'),
              'started_utc': _utc_now()}
    sdir = _status_dir(args.manifest)
    os.makedirs(sdir, exist_ok=True)

    def finish(state, rc, **extra):
        status.update(state=state, returncode=rc, finished_utc=_utc_now(),
                      wall_s=round(time.time() - t0, 1),
                      max_rss_gb=round(resource.getrusage(
                          resource.RUSAGE_CHILDREN).ru_maxrss / 1024 ** 2, 2),
                      **extra)
        with open(os.path.join(sdir, _status_name(args.stage, args.index)),
                  'w') as f:
            json.dump(status, f, indent=1)
        _log(f"{args.stage or ''} task {args.index} ({item['label']}"
             + (f" part {part}" if part else '')
             + f"): {state}, exit {rc}, "
             f"{status['wall_s'] / 60:.1f} min")
        if rc:
            sys.exit(rc)

    t0 = time.time()
    number = item['number']
    if not args.no_verify:
        fd, tmp = tempfile.mkstemp(suffix='.json', dir=sdir,
                                   prefix=f'list_{args.index:05d}_')
        os.close(fd)
        try:
            now = list_groups(tool, tool_args, tmp, max_rows=3)['groups']
        except RuntimeError as e:
            _log(str(e))
            return finish('failed', 3, error=str(e))
        finally:
            if os.path.exists(tmp):
                os.remove(tmp)
        g, best = match_group(item, now)
        if g is None:
            msg = (f"group {item['number']} ({item['label']}, "
                   f"{item['n_exposures']} exp) no longer matches what MAST "
                   f"returns" + (f"; closest is now group {best['number']} "
                                 f"{best['label']} ({best['n_exposures']} exp)"
                                 if best else '')
                   + '. Plan again.')
            _log(msg)
            return finish('changed', 2, error=msg)
        if g['number'] != number:
            _log(f"group {item['label']} is now number {g['number']} "
                 f"(was {number})")
        number = g['number']

    cmd = [sys.executable, '-m', TOOLS[tool][0], *tool_args,
           '--groups', str(number), *_split_args(header, args.stage, part)]
    # Each task runs one group, so roman-mosaic would write every group's
    # selfcal patterns into the same --selfcal-save folder (no filter in the
    # file name: the last group to finish wins). Give each group its own
    # sub-folder <DIR>/<out_name>, and read --selfcal-from <DIR>/<out_name>
    # when that exists (2026-12-11, 1084 deep run lost 3 of 4 filters).
    if tool == 'roman-mosaic' and header.get('n_groups', 1) > 1 \
            and item.get('out_name'):
        for opt in ('--selfcal-save', '--selfcal-from'):
            val = _opt_value(tool_args, opt)
            if isinstance(val, str):
                sub = os.path.join(val, item['out_name'])
                if opt == '--selfcal-save' or os.path.isdir(sub):
                    cmd += [opt, sub]
    out_root = group_out_root(header, item)
    if out_root:
        cmd += ['--out-dir', out_root]
    status['number'] = number
    status['out_dir'] = (os.path.join(out_root, item['out_name'])
                         if out_root and item.get('out_name')
                         and args.stage in (None, 'merge') else None)
    status['command'] = [tool, *cmd[3:]]
    _log(f"task {args.index}: {' '.join(status['command'])}")
    rc = subprocess.run(cmd).returncode
    finish('ok' if rc == 0 else 'failed', rc)


def cmd_report(argv):
    ap = argparse.ArgumentParser(
        prog='roman-group-batch report',
        description='Summarize a run: groups_summary.csv, retry.txt '
                    '(split runs: retry_ref/part/merge.txt).')
    ap.add_argument('--manifest', required=True)
    args = ap.parse_args(argv)

    header, items = read_manifest(args.manifest)
    run_dir = os.path.dirname(os.path.abspath(args.manifest))
    sdir = _status_dir(args.manifest)
    split = bool(header.get('split_chunk'))
    rows, counts = [], {}
    for stage in (STAGES if split else (None,)):
        for index, (it, part) in enumerate(stage_tasks(header, items, stage)):
            path = os.path.join(sdir, _status_name(stage, index))
            st = {}
            if os.path.exists(path):
                with open(path) as f:
                    st = json.load(f)
            state = st.get('state', 'missing')
            counts[state] = counts.get(state, 0) + 1
            row = {'index': index}
            if split:
                row.update(stage=stage, part=part)
            row.update({
                'group': st.get('number', it['number']),
                'label': it['label'], 'n_exposures': it['n_exposures'],
                'n_sca_files': it['n_sca_files'], 'state': state,
                'returncode': st.get('returncode'),
                'wall_min': (round(st['wall_s'] / 60, 1)
                             if 'wall_s' in st else None),
                'max_rss_gb': st.get('max_rss_gb'),
                'host': st.get('host'), 'out_dir': st.get('out_dir'),
                'error': st.get('error'),
            })
            rows.append(row)
    with open(os.path.join(run_dir, 'groups_summary.csv'), 'w',
              newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]) if rows else ['index'])
        w.writeheader()
        w.writerows(rows)

    # Failed or never-finished tasks can be rerun as they are; 'changed'
    # ones would fail again, they need a new plan. A split group's merge
    # fails when a part did, so rerunning every failed task of every stage
    # (in stage order) finishes it.
    retries = {}
    for stage in (STAGES if split else (None,)):
        name = f'retry_{stage}.txt' if stage else 'retry.txt'
        retry = [r['index'] for r in rows if r.get('stage') == stage
                 and r['state'] in ('failed', 'missing')]
        retry_path = os.path.join(run_dir, name)
        if retry:
            retries[name] = retry
            with open(retry_path, 'w') as f:
                f.write(','.join(str(i) for i in retry) + '\n')
        elif os.path.exists(retry_path):
            os.remove(retry_path)
    final = [r for r in rows if r.get('stage') in (None, 'merge')]
    walls = [r['wall_min'] for r in final if r['state'] == 'ok' and r['wall_min']]
    _log(f"{header['tool']}: {len(items)} group(s)"
         + (f" in {len(rows)} task(s)" if split else '') + ': '
         + ', '.join(f'{n} {s}' for s, n in sorted(counts.items()))
         + (f"; ok groups took {min(walls):.1f}-{max(walls):.1f} min"
            if walls and not split else ''))
    for r in rows:
        if r['state'] != 'ok':
            _log(f"  {r.get('stage') or ''} task {r['index']} {r['label']}"
                 + (f" part {r['part']}" if r.get('part') else '')
                 + f": {r['state']}"
                 + (f" (exit {r['returncode']})" if r['returncode'] else '')
                 + (f" {r['error']}" if r['error'] else ''))
    for name, retry in retries.items():
        _log(f'rerun {name[:-4]} tasks {",".join(map(str, retry))}')
    if retries:
        _log(f'slurm/submit_groups.sh --retry {run_dir}')
    if counts.get('changed'):
        _log('groups marked "changed" need a new plan (MAST gained or lost '
             'exposures since this one)')
    with open(os.path.join(run_dir, 'report.done'), 'w') as f:
        f.write(_utc_now() + '\n')


COMMANDS = {'plan': cmd_plan, 'run': cmd_run, 'report': cmd_report}


@roman_cmdlog.logged('roman-group-batch')
def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if not argv or argv[0] not in COMMANDS:
        print(__doc__, file=sys.stderr)
        sys.exit(f'usage: roman-group-batch {{{",".join(COMMANDS)}}} ...')
    COMMANDS[argv[0]](argv[1:])


if __name__ == '__main__':
    main()
