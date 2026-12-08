#!/usr/bin/env python
"""Download Roman WFI ASDF files from MAST to disk, as they are on MAST.

Same selection as roman-fits (the roman-mast filters, then --exposures and
--scas), but no FITS conversion: each file is saved byte for byte under its
MAST name, for ASDF viewers (Pixel Clarity) or for the other tools' --l2-dir.

    <output-root>/<program>/l2/r{visit_id}_{exp}_wfi{NN}_{filter}_cal.asdf

<program> is the 5-digit program folder roman-phot and roman-l1-batch use
(01062). L2 kinds (cal, wcs, gw, segm_sca, cat_sca) go to l2/, L1 ramps
(--kinds uncal) to l1/, L3 coadd tiles (--kinds coadd, segm, cat) to l3/.
--output-root defaults to $ROMAN_PHOT_OUTPUT_ROOT, else the current folder.

    # What would be downloaded (no download)
    roman-asdf --visit-id 0106201001001005001 --list

    # Two SCAs of exposure 1
    roman-asdf --visit-id 0106201001001005001 --exposures 1 --scas 1,10 \\
        --output-root /data/roman

    # Every F158 L2 file of program 1062, plus the per-SCA catalogs
    roman-asdf --program 1062 --filter F158 --kinds cal,cat_sca

    # Read them back without MAST
    roman-fits --l2-dir /data/roman/01062/l2 --list

Or give roman-phot exposure folders (<root>/<program>/exposures/<exp_label>/,
or a program folder for all of them): each exposure's files go into an l2/
folder inside its own exposure folder.

    # The 18 _cal.asdf of one roman-phot exposure, into its l2/ folder
    roman-asdf /data/roman/01043/exposures/0104303001001001001_0002_f062

    # Every F158 exposure roman-phot measured in 1062, SCAs 1 and 10
    roman-asdf /data/roman/01062 --filter F158 --scas 1,10

Files already on disk are skipped (--overwrite downloads them again). Each
file goes to a `.part` file first and is renamed when complete, so an
interrupted run leaves no half files under the final name. One _cal.asdf is
~130 MB, an L1 ramp ~0.5 GB.
"""

import argparse
import fnmatch
import os
import re
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

import roman_cmdlog

# Per-SCA files: r{visit_id}_{exp}_wfi{NN}_{filter}_{suffix}.{ext}
_SCA_FILE_RE = re.compile(r'^r(?P<visit_id>\d{19})_(?P<exposure>\d{4})_wfi(?P<sca>\d{2})_')
# L3 coadd tiles: r{program}_p_v{visit14}_{skycell}_{filter}_{suffix}.{ext}
_COADD_FILE_RE = re.compile(r'^r(?P<program>\d{5})_p_v')


def _log(msg):
    print(f'[roman_asdf] {msg}', file=sys.stderr, flush=True)


def level_dir(kind):
    """Folder name for a PRODUCT_KINDS kind: l1 (ramps), l2, l3 (coadds)."""
    from roman_mast import PRODUCT_KINDS
    if PRODUCT_KINDS[kind]['product_type'] == 'p_visit_coadd':
        return 'l3'
    return 'l1' if kind == 'uncal' else 'l2'


def plan_files(filenames, root, *, exposures=None, scas=None, dest_dirs=None):
    """[(filename, dest path)] for the MAST filenames to download.

    `exposures` / `scas` (sets of ints, None = all) select per-SCA files by
    the filename exposure number and SCA; coadd tiles have neither and are
    always kept. Duplicates (one fileSetName on several rows) are dropped.

    `dest_dirs` ({(visit_id, exposure): folder}, e.g. from
    `exposure_folders`): per-SCA files go to `<folder>/l2/` (`l1/` for
    ramps) instead of `<root>/<program>/l2/`, and only files of those
    exposures are kept (coadd tiles belong to no exposure: dropped).
    """
    from roman_mast import _classify_products
    kind_of = {fn: kind for kind, fns in _classify_products(filenames).items()
               for fn in fns}
    out, seen, n_coadd = [], set(), 0
    for fn in filenames:
        if fn in seen:
            continue
        seen.add(fn)
        kind = kind_of.get(fn)
        m = _SCA_FILE_RE.match(fn)
        if m:
            if exposures and int(m.group('exposure')) not in exposures:
                continue
            if scas and int(m.group('sca')) not in scas:
                continue
            program = m.group('visit_id')[:5]
            if dest_dirs is not None:
                folder = dest_dirs.get((m.group('visit_id'), int(m.group('exposure'))))
                if folder is None:
                    continue
        elif dest_dirs is not None:
            if _COADD_FILE_RE.match(fn):
                n_coadd += 1
            continue
        else:
            m = _COADD_FILE_RE.match(fn)
            if not m:
                _log(f'skipping {fn}: not a Roman WFI filename')
                continue
            program = m.group('program')
        if kind in (None, 'other'):     # a suffix PRODUCT_KINDS doesn't know
            sub = 'l2' if _SCA_FILE_RE.match(fn) else 'l3'
        else:
            sub = level_dir(kind)
        if dest_dirs is not None:
            out.append((fn, os.path.join(folder, sub, fn)))
        else:
            out.append((fn, os.path.join(root, program, sub, fn)))
    if n_coadd:
        _log(f'skipping {n_coadd} L3 coadd file(s): they belong to no single '
             f'exposure (use the search flags and --output-root for them)')
    return out


# Search flags an exposure folder name can answer (its visit_id, exposure
# and filter), as (args attribute, parse_visit_id field). The other search
# flags make no sense for exposure folders and are refused.
_FOLDER_FIELDS = (('program', 'program'), ('execution_plan', 'execution_plan'),
                  ('pass_', 'pass'), ('segment', 'segment'),
                  ('observation', 'observation'), ('visit', 'visit'))
_NOT_WITH_FOLDERS = (('detector', '--detector (use --scas)'),
                     ('exposure', '--exposure (use --exposures)'),
                     ('exposure_type', '--exposure-type'), ('days', '--days'),
                     ('start_date', '--start-date'),
                     ('output_root', '--output-root (files go into each '
                                     'exposure folder)'))


def exposure_folders(paths, *, filters=None, program=None, execution_plan=None,
                     pass_=None, segment=None, observation=None, visit=None,
                     visit_id=None, exclude_visit_id=None, exposures=None,
                     no_dark=False):
    """{(visit_id, exposure): folder} for the roman-phot exposure folders
    under `paths`.

    Each path is an exposure folder (`<root>/<program>/exposures/<exp_label>/`,
    exp_label = `{visit_id}_{exposure:04d}_{filter}`), a folder of them
    (`exposures/`) or a program folder. The rest narrow the folders by their
    name: `filters` (names, any case), `program` .. `visit` (an int, or a
    tuple/set for execution plans), `visit_id` / `exclude_visit_id`
    (comma-separated wildcards), `exposures` (set of ints), `no_dark`.
    Raises ValueError for a path with no exposure folder in it.
    """
    from roman_catalog import _LABEL_RE, _exposure_dirs
    from roman_mast import parse_visit_id
    want = dict(program=program, execution_plan=execution_plan, pass_=pass_,
                segment=segment, observation=observation, visit=visit)
    filters = {f.lower() for f in filters} if filters else None
    out = {}
    for p in paths:
        dirs = _exposure_dirs([os.path.expanduser(p)])
        if not dirs:
            raise ValueError(f'no roman-phot exposure folder in {p} (expected '
                             f'<program>/exposures/<visit_id>_<exp>_<filter>/)')
        for d in dirs:
            m = _LABEL_RE.match(os.path.basename(d))
            vid, exp = m['visit_id'], int(m['exposure'])
            fields = parse_visit_id(vid)
            if filters and m['filter'] not in filters:
                continue
            if no_dark and m['filter'] == 'dark':
                continue
            if exposures and exp not in exposures:
                continue
            if any(want[a] is not None and fields[f] not in
                   (want[a] if isinstance(want[a], (tuple, set, list)) else {want[a]})
                   for a, f in _FOLDER_FIELDS):
                continue
            if visit_id and not any(fnmatch.fnmatch(vid, w.strip())
                                    for w in visit_id.split(',')):
                continue
            if exclude_visit_id and any(fnmatch.fnmatch(vid, w.strip())
                                        for w in exclude_visit_id.split(',')):
                continue
            out[(vid, exp)] = os.path.abspath(d)
    return out


def download_one(missions, filename, dest, *, attempts=3, wait_s=15):
    """Download one MAST file to `dest` through `dest.part`.

    Returns (state, message): 'ok', 'missing' (404: MAST has no such file,
    e.g. a catalog the pipeline did not make) or 'failed' after `attempts`
    tries (expired URL, dropped connection, 401 blips).
    """
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    # pid + thread in the name: two runs (or threads) never share a .part file
    part = f'{dest}.{os.getpid()}-{threading.get_ident()}.part'
    err = None
    for i in range(1, attempts + 1):
        try:
            status, msg, _ = missions.download_file(
                filename, local_path=part, cache=False, verbose=False)
            if status == 'COMPLETE' and os.path.exists(part):
                os.replace(part, dest)
                return 'ok', None
            err = msg or status
        except Exception as e:      # requests/astroquery errors vary
            err = f'{type(e).__name__}: {e}'
        if os.path.exists(part):
            os.remove(part)
        if '404' in str(err):
            return 'missing', str(err)
        if i < attempts:
            _log(f'  {filename}: attempt {i} failed ({err}); retrying')
            time.sleep(wait_s * i)
    return 'failed', str(err)


def download_files(missions, plan, *, workers=4, overwrite=False, attempts=3, wait_s=15):
    """Download every (filename, dest) of `plan`. Returns a list of dicts
    (filename, path, state, bytes, seconds, error); state is 'ok',
    'exists' (skipped), 'missing' or 'failed'. attempts / wait_s: as
    download_one."""
    todo, rows = [], []
    for fn, dest in plan:
        if os.path.exists(dest) and not overwrite:
            rows.append(dict(filename=fn, path=dest, state='exists',
                             bytes=os.path.getsize(dest), seconds=0.0, error=None))
        else:
            todo.append((fn, dest))
    if rows:
        _log(f'{len(rows)} file(s) already on disk, skipped (--overwrite to redo)')
    if not todo:
        return rows

    n, lock, done = len(todo), threading.Lock(), [0]

    def _one(fn, dest):
        t0 = time.time()
        state, err = download_one(missions, fn, dest, attempts=attempts, wait_s=wait_s)
        dt = time.time() - t0
        size = os.path.getsize(dest) if state == 'ok' else 0
        with lock:
            done[0] += 1
            what = (f'{size / 1e6:.1f} MB in {dt:.0f}s' if state == 'ok'
                    else 'not on MAST (404)' if state == 'missing'
                    else f'FAILED: {err}')
            _log(f'  [{done[0]}/{n}] {fn}  {what}')
        return dict(filename=fn, path=dest, state=state, bytes=size,
                    seconds=round(dt, 1), error=err)

    # Threads, one shared MAST login: each file is its own signed-URL GET,
    # so this is network-bound (as roman-zoo-force's download threads).
    with ThreadPoolExecutor(max_workers=max(1, min(workers, n))) as pool:
        futs = [pool.submit(_one, fn, dest) for fn, dest in todo]
        for f in as_completed(futs):
            rows.append(f.result())
    order = {fn: i for i, (fn, _) in enumerate(plan)}
    return sorted(rows, key=lambda r: order[r['filename']])


def _default_root():
    return os.environ.get('ROMAN_PHOT_OUTPUT_ROOT') or os.getcwd()


def list_for_folders(args, dest_dirs):
    """One MAST query per visit_id of `dest_dirs` (the full visit_id alone:
    MAST ignores visit_id when exposure is also given). The other search
    flags already chose the folders; `args` keeps the file flags (--kinds,
    --data-level, --product-type, --server, ...). Returns the DataResults."""
    import copy
    from roman_mast import list_data_from_args
    results, missions = [], None
    for vid in sorted({v for v, _ in dest_dirs}):
        a = copy.copy(args)
        for name in ('program', 'execution_plan', 'pass_', 'segment', 'observation',
                     'visit', 'exclude_visit_id', 'optical_element'):
            setattr(a, name, None)
        a.no_dark, a.visit_id = False, vid
        res = list_data_from_args(a, missions=missions)
        missions = res.missions
        results.append(res)
    return results


@roman_cmdlog.logged('roman-asdf')
def main(argv=None):
    from roman_mast import (add_list_data_args, list_data_from_args,
                            parse_int_spec, print_kinds, print_summary)
    ap = argparse.ArgumentParser(
        prog='roman-asdf', description=__doc__.split('\n\n')[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog='\n\n'.join(__doc__.split('\n\n')[1:]))
    ap.add_argument('exp_dirs', nargs='*', metavar='EXPOSURE_DIR',
                    help='roman-phot exposure folder(s) '
                         '(<root>/<program>/exposures/<exp_label>/), or a '
                         'program folder for all its exposures: download '
                         "each exposure's files into <folder>/l2/. The "
                         'search flags then narrow the folders by name.')
    add_list_data_args(ap)
    ap.add_argument('--exposures', default=None,
                    help="Which exposures, by filename number (the 4-digit "
                         "'_NNNN_' field): '1', '1,3', '1-4'. Default: all.")
    ap.add_argument('--scas', default=None,
                    help="Which SCAs: '4', '1-6', '1,3,5'. Default: all.")
    ap.add_argument('--output-root', '--out-dir', dest='output_root',
                    default=None,
                    help='Root folder; files go to <root>/<program>/l2/ (l1/, '
                         'l3/ for ramps, coadds). Default: '
                         '$ROMAN_PHOT_OUTPUT_ROOT, else the current folder.')
    ap.add_argument('--workers', type=int, default=4,
                    help='Concurrent downloads (default 4).')
    ap.add_argument('--overwrite', action='store_true',
                    help='Download files that are already on disk again.')
    ap.add_argument('--list', action='store_true',
                    help='List the matching exposures and the files that '
                         'would be downloaded, then stop.')
    ap.add_argument('--max-rows', type=int, default=50,
                    help='Max exposures shown in the summary (default 50).')
    args = ap.parse_args(argv)

    if args.list_kinds:
        print_kinds()
        return 0
    if args.l2_dir:
        ap.error('--l2-dir reads local files; roman-asdf downloads from MAST')

    exposures = set(parse_int_spec(args.exposures) or [])
    scas = set(parse_int_spec(args.scas) or [])
    if args.exp_dirs:
        bad = [flag for name, flag in _NOT_WITH_FOLDERS if getattr(args, name)]
        if bad:
            ap.error(f"with exposure folders, drop {', '.join(bad)}")
        try:
            dest_dirs = exposure_folders(
                args.exp_dirs, filters=(args.optical_element.split(',')
                                        if args.optical_element else None),
                program=args.program, execution_plan=args.execution_plan,
                pass_=args.pass_, segment=args.segment,
                observation=args.observation, visit=args.visit,
                visit_id=args.visit_id, exclude_visit_id=args.exclude_visit_id,
                exposures=exposures, no_dark=args.no_dark)
        except ValueError as e:
            ap.error(str(e))
        if not dest_dirs:
            print('\nNo exposure folder matches: nothing to download.')
            return 1
        _log(f'{len(dest_dirs)} exposure folder(s), '
             f'{len({v for v, _ in dest_dirs})} visit(s)')
        try:
            results = list_for_folders(args, dest_dirs)
        except ValueError as e:
            ap.error(str(e))
        plan = plan_files([fn for r in results for fn in r.filenames], None,
                          scas=scas, dest_dirs=dest_dirs)
        got = {os.path.dirname(os.path.dirname(d)) for _, d in plan}
        for folder in sorted(dest_dirs.values()):
            if folder not in got:
                _log(f'  nothing on MAST for {os.path.basename(folder)}'
                     + (f' SCAs {args.scas}' if scas else ''))
    else:
        root = os.path.abspath(os.path.expanduser(args.output_root or _default_root()))
        try:
            results = [list_data_from_args(args)]
        except ValueError as e:     # unknown --kinds, --days with --start-date
            ap.error(str(e))
        plan = plan_files(results[0].filenames, root, exposures=exposures, scas=scas)

    if args.list:
        for res in results:
            print_summary(res, max_rows=args.max_rows)
    if not plan:
        print('\nNo files match: nothing to download.')
        return 1
    have = sum(os.path.exists(d) for _, d in plan)
    folders = sorted({os.path.dirname(d) for _, d in plan})
    _log(f"{len(plan)} file(s) → "
         + (', '.join(folders) if len(folders) <= 3 else
            f"{len(folders)} folders ({folders[0]}, ...)")
         + (f' ({have} already on disk)' if have else ''))
    if args.list:
        for fn, dest in plan:
            print(('  [on disk] ' if os.path.exists(dest) else '  ') + fn)
        return 0

    t0 = time.time()
    rows = download_files(results[-1].missions, plan, workers=args.workers,
                          overwrite=args.overwrite)
    got = [r for r in rows if r['state'] == 'ok']
    gb = sum(r['bytes'] for r in got) / 1e9
    dt = time.time() - t0
    counts = {s: sum(r['state'] == s for r in rows)
              for s in ('ok', 'exists', 'missing', 'failed')}
    _log(f"downloaded {counts['ok']} file(s), {gb:.2f} GB in {dt:.0f}s"
         + (f' ({gb * 1e3 / dt:.0f} MB/s)' if got and dt > 0 else '')
         + f"; {counts['exists']} already on disk, {counts['missing']} not on "
           f"MAST, {counts['failed']} failed")
    for r in rows:
        if r['state'] == 'failed':
            _log(f"  failed: {r['filename']} ({r['error']})")
    return 1 if counts['failed'] else 0


if __name__ == '__main__':
    sys.exit(main())
