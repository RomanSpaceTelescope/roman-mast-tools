#!/usr/bin/env python
"""roman-phot digest: which programs and exposures were processed, at a glance.

Every exposure roman-phot (or roman-phot-batch) finishes, or fails, adds one
flat record (fixed fields, see FIELDS) to

  * the central digest `~/.roman-mast-tools/roman_phot_digest.jsonl` (folder:
    `$ROMAN_CMDLOG_DIR`; another file: `$ROMAN_PHOT_DIGEST`; `ROMAN_PHOT_DIGEST=0`
    turns recording off), one JSON line per exposure, and
  * `{exp_label}_digest.json` in the exposure's output folder, so a shared
    output root carries its own records (`--scan ROOT` collects them).

A record says: program, visit, exposure, filter, start time, pointing; ok /
partial (some SCAs failed) / failed and why; SCAs done and failed; source
counts; median sky, ePSF FWHM and 5-sigma depth over the SCAs; run time; the
output folder; user, host, SLURM job, command-log run id, command line and
code version. It is built from the files roman-phot just wrote
(`_summary.csv`, `_metadata.csv`, `_errors.json`, `_timing.json`), so
`--scan` can rebuild the same record for folders written before the digest
existed.

Usage
-----
    roman-phot-digest                      # what was processed since you last looked
    roman-phot-digest --since 2026-10-15   # ... since a date (or 24h, 7d, all)
    roman-phot-digest --by exposure        # one line per exposure instead of per program
    roman-phot-digest --scan $ROMAN_PHOT_OUTPUT_ROOT --since all   # + records in output folders
    roman-phot-digest --format csv  > digest.csv     # flat table (psql \\copy ... CSV HEADER)
    roman-phot-digest --format sql --since all | psql DB   # CREATE TABLE + idempotent INSERTs
    roman-phot-digest --schema             # just the PostgreSQL table definition

The text view moves your "last looked" mark to now (`--no-mark` leaves it);
the machine formats never move it.
"""

import argparse
import csv
import glob
import io
import json
import math
import os
import re
import socket
import sys
import time
from collections import OrderedDict, defaultdict
from datetime import datetime, timedelta, timezone

import roman_cmdlog

DIGEST_NAME = 'roman_phot_digest.jsonl'
SEEN_NAME = 'roman_phot_digest_seen.json'
TABLE = 'roman_phot_digest'
SCHEMA_VERSION = 1

# (field, PostgreSQL type, what it means): the record, the CSV columns and the
# table, in this order.
FIELDS = [
    ('record_id', 'text PRIMARY KEY', 'run id + exposure label (unique per exposure per run)'),
    ('recorded_utc', 'timestamptz', 'when the exposure finished (or failed)'),
    ('status', 'text', 'ok | partial (some SCAs failed) | failed'),
    ('program', 'text', '5-digit program, e.g. 01043'),
    ('visit_id', 'text', '19-digit visit id (NULL for stacks/mosaics)'),
    ('exposure', 'integer', 'exposure number in the visit'),
    ('exp_label', 'text', 'roman-phot exposure label (output folder name)'),
    ('filter', 'text', 'optical element, e.g. F062'),
    ('exposure_start', 'timestamptz', 'exposure start (UTC)'),
    ('ra_deg', 'double precision', 'V1 pointing RA'),
    ('dec_deg', 'double precision', 'V1 pointing Dec'),
    ('pa_v3_deg', 'double precision', 'V3 position angle'),
    ('input_mode', 'text', 'mast | l2 | uri | stack | mosaic'),
    ('n_scas', 'integer', 'SCAs (mosaic tiles) with photometry'),
    ('n_scas_failed', 'integer', 'SCAs that failed'),
    ('failed_scas', 'text', 'failed SCA numbers, comma-separated'),
    ('n_stage_errors', 'integer', 'non-fatal per-SCA errors (e.g. a background map)'),
    ('n_sources', 'bigint', 'detections, all SCAs'),
    ('n_point', 'bigint', 'point sources'),
    ('n_extended', 'bigint', 'extended sources'),
    ('n_bright_stars', 'bigint', 'bright stars'),
    ('n_artifact', 'bigint', 'screened artifacts'),
    ('bkg_level_median', 'double precision', 'median sky over SCAs (MJy/sr, DN/s with --DN)'),
    ('epsf_fwhm_median', 'double precision', 'median ePSF FWHM over SCAs (pixels)'),
    ('depth_psf_median', 'double precision', 'median 5-sigma ePSF depth over SCAs (AB mag)'),
    ('wall_s', 'double precision', 'photometry + catalog writing time for this exposure (s)'),
    ('out_dir', 'text', 'output folder'),
    ('user_name', 'text', 'who ran it'),
    ('host', 'text', 'where'),
    ('slurm_job', 'text', 'SLURM job (array_job_task for arrays)'),
    ('run_id', 'text', 'roman-cmdlog run id (roman-cmdlog --grep / --json)'),
    ('tool', 'text', 'roman-phot or roman-phot-batch'),
    ('command', 'text', 'full command line'),
    ('code_version', 'text', 'roman-mast-tools version'),
    ('code_commit', 'text', 'git commit of the code'),
    ('code_branch', 'text', 'git branch of the code'),
    ('code_modified_files', 'integer', 'files with uncommitted changes in that code'),
    ('error', 'text', 'why it failed (first 2000 characters)'),
    ('source', 'text', 'live (recorded by the run) | scan (rebuilt from an output folder)'),
    ('schema_version', 'integer', 'record layout version'),
]
FIELD_NAMES = [f for f, _, _ in FIELDS]
_INT_TYPES = ('integer', 'bigint')
_FLOAT_TYPE = 'double precision'
_TYPES = {f: t.split()[0] if not t.startswith('double') else _FLOAT_TYPE
          for f, t, _ in FIELDS}

_SUBDIRS = ('exposures', 'mosaic_phot')     # roman-phot's folders in a program
_LABEL_RE = re.compile(r'^(\d{19})_(\d{4})_([a-z0-9]+)$')


# ---------------------------------------------------------------------------
# Where things live
# ---------------------------------------------------------------------------

def enabled():
    return os.environ.get('ROMAN_PHOT_DIGEST', '1').strip().lower() not in (
        '0', 'no', 'off', 'false')


def digest_path():
    p = os.environ.get('ROMAN_PHOT_DIGEST', '').strip()
    if p and enabled() and p.lower() not in ('1', 'yes', 'on', 'true'):
        return os.path.abspath(os.path.expanduser(p))
    return os.path.join(roman_cmdlog.log_dir(), DIGEST_NAME)


def seen_path():
    return os.path.join(os.path.dirname(digest_path()), SEEN_NAME)


def folder_record_path(out_dir, exp_label):
    return os.path.join(out_dir, f'{exp_label}_digest.json')


# ---------------------------------------------------------------------------
# Building a record
# ---------------------------------------------------------------------------

def _utc_iso(t=None):
    return time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime(time.time() if t is None else t))


def _parse_time(s):
    """ISO-ish date/time (MAST, metadata CSV, ours) -> aware UTC datetime, or None.
    Times without a zone are UTC (MAST's are)."""
    if s is None:
        return None
    s = str(s).strip()
    if not s or s.lower() in ('none', 'nan'):
        return None
    s = s.replace(' ', 'T', 1)
    if s.endswith('Z'):
        s = s[:-1] + '+00:00'
    m = re.match(r'^(.*T\d\d:\d\d:\d\d)\.(\d+)(.*)$', s)   # fromisoformat: <= 6 digits
    if m:
        s = f'{m.group(1)}.{m.group(2)[:6].ljust(6, "0")}{m.group(3)}'
    try:
        dt = datetime.fromisoformat(s)
    except ValueError:
        return None
    if dt.tzinfo is None:
        dt = dt.replace(tzinfo=timezone.utc)
    return dt.astimezone(timezone.utc)


def _iso_z(dt):
    return dt.strftime('%Y-%m-%dT%H:%M:%SZ') if dt else None


def _float(v):
    try:
        f = float(v)
    except (TypeError, ValueError):
        return None
    return f if math.isfinite(f) else None


def _seconds(v):
    f = _float(v)
    return None if f is None else round(f, 1)


def _median(vals):
    vals = sorted(v for v in (_float(x) for x in vals) if v is not None)
    if not vals:
        return None
    n = len(vals)
    mid = vals[n // 2] if n % 2 else 0.5 * (vals[n // 2 - 1] + vals[n // 2])
    return round(mid, 4)


def _read_csv_rows(path):
    try:
        with open(path, newline='') as f:
            return list(csv.DictReader(f))
    except (OSError, csv.Error):
        return None


def _read_json(path):
    try:
        with open(path) as f:
            return json.load(f)
    except (OSError, ValueError):
        return None


def _label_fields(exp_label):
    """visit_id, exposure, filter from an exposure label."""
    m = _LABEL_RE.match(exp_label or '')
    if m:
        return m.group(1), int(m.group(2)), m.group(3).upper()
    tail = (exp_label or '').rsplit('_', 1)[-1]
    return None, None, (tail.upper() if tail and tail != exp_label else None)


def _run_context():
    """Who/where/what ran this: the innermost roman-cmdlog run if any."""
    ctx = {'user_name': os.environ.get('USER') or os.environ.get('USERNAME'),
           'host': socket.gethostname()}
    s = {k: os.environ.get(k) for k in ('SLURM_JOB_ID', 'SLURM_ARRAY_JOB_ID',
                                        'SLURM_ARRAY_TASK_ID')}
    if s['SLURM_ARRAY_JOB_ID']:
        ctx['slurm_job'] = f"{s['SLURM_ARRAY_JOB_ID']}_{s['SLURM_ARRAY_TASK_ID']}"
    elif s['SLURM_JOB_ID']:
        ctx['slurm_job'] = s['SLURM_JOB_ID']
    run = roman_cmdlog.current_run()
    if run:
        code = run.get('code') or {}
        ctx.update(run_id=run.get('id'), tool=run.get('tool'), command=run.get('command'),
                   code_version=code.get('version'), code_commit=code.get('commit'),
                   code_branch=code.get('branch'), code_modified_files=code.get('modified_files'))
    else:
        ctx['tool'] = 'roman-phot'
        ctx['command'] = ' '.join(sys.argv) if sys.argv else None
        try:
            code = roman_cmdlog.code_info()
            ctx.update(code_version=code.get('version'), code_commit=code.get('commit'),
                       code_branch=code.get('branch'),
                       code_modified_files=code.get('modified_files'))
        except Exception:
            pass
    return ctx


def _new_record():
    return OrderedDict((f, None) for f in FIELD_NAMES)


def record_from_folder(out_dir, exp_label, *, program=None, input_mode=None,
                       wall_s=None, started=None, recorded=None):
    """A record for one finished exposure, from the files roman-phot wrote.

    `started` (epoch s): an `_errors.json` older than this belongs to an
    earlier run and is ignored. `recorded` (epoch s) defaults to the
    timing file's time, else the summary's mtime.
    """
    rec = _new_record()
    p = lambda name: os.path.join(out_dir, f'{exp_label}_{name}')   # noqa: E731
    out_dir = os.path.abspath(out_dir)
    rec['exp_label'] = exp_label
    rec['out_dir'] = out_dir
    parent = os.path.dirname(out_dir)
    rec['visit_id'], rec['exposure'], rec['filter'] = _label_fields(exp_label)
    if program is None:     # <root>/<program>/exposures|mosaic_phot/<label>/
        program = (rec['visit_id'][:5] if rec['visit_id'] else
                   os.path.basename(os.path.dirname(parent))
                   if os.path.basename(parent) in _SUBDIRS else None)
    rec['program'] = program
    if input_mode is None and os.path.basename(parent) == 'mosaic_phot':
        input_mode = 'mosaic'
    rec['input_mode'] = input_mode

    timing = _read_json(p('timing.json')) or {}
    rows = _read_csv_rows(p('summary.csv')) or []
    if wall_s is None:
        wall_s = (timing.get('main') or {}).get('total_wall_s')
    rec['wall_s'] = _seconds(wall_s)
    t_written = _parse_time(timing.get('written_utc'))
    if started is None and t_written is not None:   # scan: when that run began
        started = (t_written.timestamp() - 120 - sum(
            _float(v) or 0 for v in ((timing.get('main') or {}).get('total_wall_s'),
                                     timing.get('render_wait_s'))))
    if recorded is None:
        t = t_written
        if t is not None:
            recorded = t.timestamp()
        else:
            for name in ('summary.csv', 'errors.json'):
                if os.path.exists(p(name)):
                    recorded = os.path.getmtime(p(name))
                    break
    rec['recorded_utc'] = _utc_iso(recorded)
    if timing.get('host'):
        rec['host'] = timing['host'].get('hostname')
        if timing['host'].get('slurm_array_job_id'):
            rec['slurm_job'] = (f"{timing['host']['slurm_array_job_id']}_"
                                f"{timing['host'].get('slurm_array_task_id', '')}")
        elif timing['host'].get('slurm_job_id'):
            rec['slurm_job'] = timing['host']['slurm_job_id']

    scas = set()
    for r in rows:
        try:
            scas.add(int(float(r.get('sca'))))
        except (TypeError, ValueError):
            pass
    rec['n_scas'] = len(rows)
    for col in ('n_sources', 'n_point', 'n_extended', 'n_bright_stars', 'n_artifact'):
        vals = [_float(r.get(col)) for r in rows if col in r]
        rec[col] = int(sum(v for v in vals if v is not None)) if vals else None
    rec['bkg_level_median'] = _median(r.get('bkg_level_mjysr') for r in rows)
    rec['epsf_fwhm_median'] = _median(r.get('epsf_fwhm') for r in rows)
    rec['depth_psf_median'] = _median(r.get('depth_psf') for r in rows)

    meta = (_read_csv_rows(p('metadata.csv')) or [{}])[0]
    rec['exposure_start'] = _iso_z(_parse_time(meta.get('exp_start')))
    rec['ra_deg'] = _float(meta.get('ra_deg'))
    rec['dec_deg'] = _float(meta.get('dec_deg'))
    rec['pa_v3_deg'] = _float(meta.get('pa_v3_deg'))

    errs = None
    ep = p('errors.json')
    if os.path.exists(ep) and (started is None or os.path.getmtime(ep) >= started - 1):
        errs = _read_json(ep)
    failed, n_stage = set(), 0
    for e in errs if isinstance(errs, list) else ():
        try:
            sca = int(e.get('sca'))
        except (TypeError, ValueError, AttributeError):
            continue
        if sca in scas:
            n_stage += 1
        else:
            failed.add(sca)
    rec['n_scas_failed'] = len(failed)
    rec['failed_scas'] = ','.join(str(s) for s in sorted(failed)) or None
    rec['n_stage_errors'] = n_stage
    if not rows:
        rec['status'] = 'failed'
        first = next((e.get('error') for e in errs if isinstance(e, dict)), None) \
            if isinstance(errs, list) else None
        rec['error'] = (f'no SCAs completed successfully'
                        + (f' (first error: {first})' if first else ''))[:2000]
    else:
        rec['status'] = 'partial' if failed else 'ok'
    rec['schema_version'] = SCHEMA_VERSION
    return rec


def _finish_live(rec, out_dir=None):
    rec.update({k: v for k, v in _run_context().items() if v is not None})
    rec['source'] = 'live'
    rec['record_id'] = f"{rec.get('run_id') or 'pid' + str(os.getpid()) + '-' + _utc_iso()}" \
                       f":{rec['exp_label']}"
    write_record(rec, out_dir)
    return rec


def record_exposure(out_dir, exp_label, *, program=None, input_mode=None, wall_s=None,
                    started=None, quiet=True):
    """Record one finished exposure (called by roman-phot). Never raises."""
    if not enabled():
        return None
    try:
        rec = record_from_folder(out_dir, exp_label, program=program, input_mode=input_mode,
                                 wall_s=wall_s, started=started, recorded=time.time())
        _finish_live(rec, out_dir)
        if not quiet:
            print(f'[roman_phot] digest ({rec["status"]}) -> {digest_path()}', file=sys.stderr)
        return rec
    except Exception as exc:
        print(f'[roman_phot] WARNING: could not write the digest record for {exp_label} '
              f'({exc}); photometry is not affected', file=sys.stderr)
        return None


def record_failure(exp_label, error, *, program=None, out_dir=None, input_mode=None,
                   wall_s=None, started=None):
    """Record an exposure that failed as a whole (called by roman-phot). Never raises."""
    if not enabled():
        return None
    try:
        if out_dir and os.path.isdir(out_dir):
            rec = record_from_folder(out_dir, exp_label, program=program,
                                     input_mode=input_mode, wall_s=wall_s,
                                     started=started, recorded=time.time())
            summary = os.path.join(out_dir, f'{exp_label}_summary.csv')
            if not (os.path.exists(summary) and started is not None
                    and os.path.getmtime(summary) >= started - 1):
                # no catalog from this run: counts would be an earlier run's
                rec.update({k: None for k in ('n_scas', 'n_sources', 'n_point', 'n_extended',
                                              'n_bright_stars', 'n_artifact',
                                              'bkg_level_median', 'epsf_fwhm_median',
                                              'depth_psf_median')})
        else:
            rec = _new_record()
            rec.update(exp_label=exp_label, program=program, input_mode=input_mode,
                       out_dir=os.path.abspath(out_dir) if out_dir else None,
                       recorded_utc=_utc_iso(), wall_s=_seconds(wall_s),
                       schema_version=SCHEMA_VERSION)
            rec['visit_id'], rec['exposure'], rec['filter'] = _label_fields(exp_label)
        rec['status'] = 'failed'
        rec['error'] = str(error)[:2000]
        _finish_live(rec, out_dir if out_dir and os.path.isdir(out_dir) else None)
        return rec
    except Exception as exc:
        print(f'[roman_phot] WARNING: could not write the digest record for {exp_label} '
              f'({exc})', file=sys.stderr)
        return None


def write_record(rec, out_dir=None):
    """Append to the central digest; also {exp_label}_digest.json in out_dir."""
    path = digest_path()
    os.makedirs(os.path.dirname(path), exist_ok=True)
    roman_cmdlog.append_json_line(path, rec)
    if out_dir:
        dst = folder_record_path(out_dir, rec['exp_label'])
        tmp = dst + '.tmp'
        try:
            with open(tmp, 'w') as f:
                json.dump(rec, f, indent=1, default=str)
            os.replace(tmp, dst)
        except OSError as exc:      # e.g. a read-only or append-only mount
            print(f'[roman_phot] WARNING: could not write {dst} ({exc})', file=sys.stderr)


# ---------------------------------------------------------------------------
# Reading records
# ---------------------------------------------------------------------------

def read_log(path=None):
    path = path or digest_path()
    out = []
    try:
        f = open(path, encoding='utf-8', errors='replace')
    except FileNotFoundError:
        return out
    with f:
        for line in f:
            try:
                rec = json.loads(line)
            except ValueError:
                continue
            if isinstance(rec, dict) and rec.get('exp_label'):
                out.append(rec)
    return out


def _exposure_folders(path):
    """roman-phot exposure folders (<program>/exposures|mosaic_phot/<label>/, or
    any folder with a _digest.json) under an output root, a program folder or
    one exposure folder."""
    path = os.path.abspath(os.path.expanduser(path))
    found = set()
    for depth in ('', '*', '*/*', '*/*/*'):
        for f in glob.glob(os.path.join(path, depth, '*_*.*')):
            if not f.endswith(('_summary.csv', '_digest.json', '_errors.json')):
                continue
            d = os.path.dirname(f)
            if f.endswith('_digest.json') or os.path.basename(os.path.dirname(d)) in _SUBDIRS:
                found.add(d)
    return sorted(found)


def _labels_in(folder):
    labels = set()
    for f in os.listdir(folder):
        for suffix in ('_summary.csv', '_digest.json', '_errors.json'):
            if f.endswith(suffix):
                labels.add(f[:-len(suffix)])
    return sorted(labels)


def scan(paths):
    """Records from output folders: their _digest.json, else rebuilt from files."""
    out = []
    for path in paths:
        for folder in _exposure_folders(path):
            for label in _labels_in(folder):
                rec = _read_json(folder_record_path(folder, label))
                summary = os.path.join(folder, f'{label}_summary.csv')
                if isinstance(rec, dict) and not (
                        os.path.exists(summary) and _parse_time(rec.get('recorded_utc'))
                        and os.path.getmtime(summary) > _parse_time(
                            rec['recorded_utc']).timestamp() + 60):
                    out.append(rec)
                    continue
                rec = record_from_folder(folder, label)
                rec['source'] = 'scan'
                rec['record_id'] = f"scan:{rec['out_dir']}:{rec['recorded_utc']}"
                out.append(rec)
    return out


def merge(records):
    """Unique by record_id (first seen wins), oldest first."""
    seen, out = set(), []
    for r in records:
        rid = r.get('record_id')
        if rid in seen:
            continue
        seen.add(rid)
        out.append(r)
    return sorted(out, key=lambda r: r.get('recorded_utc') or '')


def parse_since(text, now=None):
    """'last', 'all', '24h', '7d', '90m', or a date/time -> aware UTC datetime
    (None = everything). 'last' is resolved by the caller."""
    now = now or datetime.now(timezone.utc)
    t = (text or '').strip().lower()
    if t in ('', 'all'):
        return None
    m = re.match(r'^(\d+(?:\.\d+)?)\s*([mhdw])$', t)
    if m:
        unit = {'m': 'minutes', 'h': 'hours', 'd': 'days', 'w': 'weeks'}[m.group(2)]
        return now - timedelta(**{unit: float(m.group(1))})
    dt = _parse_time(text)
    if dt is None:
        try:     # a bare date or date+time in local time
            dt = datetime.fromisoformat(text.strip().replace(' ', 'T', 1)).astimezone()
        except ValueError:
            raise SystemExit(f'[roman_phot_digest] ERROR: --since {text!r}: expected '
                             'last, all, 24h, 7d or a date like 2026-10-15')
    elif not re.search(r'(Z|[+-]\d\d:?\d\d)$', text.strip()):
        dt = dt.replace(tzinfo=None).astimezone()   # no zone given: local time
    return dt.astimezone(timezone.utc)


def read_seen():
    doc = _read_json(seen_path()) or {}
    return _parse_time(doc.get('last_viewed_utc'))


def write_seen(dt=None):
    path = seen_path()
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + '.tmp'
    with open(tmp, 'w') as f:
        json.dump({'last_viewed_utc': _iso_z(dt or datetime.now(timezone.utc))}, f)
    os.replace(tmp, path)


def select(records, since=None, program=None, status=None):
    out = []
    progs = {p.zfill(5) for p in program.split(',')} if program else None
    for r in records:
        t = _parse_time(r.get('recorded_utc'))
        if since is not None and (t is None or t < since):
            continue
        if progs and str(r.get('program') or '').zfill(5) not in progs:
            continue
        if status and r.get('status') not in status:
            continue
        out.append(r)
    return out


def latest_per_exposure(records):
    """The newest record per output folder (a re-run replaces the earlier one)."""
    best = OrderedDict()
    for r in records:      # oldest first
        key = r.get('out_dir') or (r.get('program'), r.get('exp_label'))
        best.pop(key, None)
        best[key] = r
    return list(best.values())


# ---------------------------------------------------------------------------
# Output formats
# ---------------------------------------------------------------------------

def _fmt_utc(s):
    t = _parse_time(s)
    return t.strftime('%Y-%m-%d %H:%M') if t else '?'


def _fmt_n(v):
    return '-' if v is None else f'{int(v):,}'


def _table(rows, header):
    w = [max(len(str(x)) for x in col) for col in zip(header, *rows)]
    line = lambda r: '  '.join(str(x).ljust(n) for x, n in zip(r, w)).rstrip()  # noqa: E731
    return [line(header)] + [line(r) for r in rows]


def format_text(records, *, since_label, by='program', n_runs=None):
    latest = latest_per_exposure(records)
    if not latest:
        return f'roman-phot: nothing processed {since_label}.'
    progs = defaultdict(list)
    for r in latest:
        progs[r.get('program') or '?'].append(r)
    hosts = {r.get('host') for r in latest if r.get('host')}
    n_bad = sum(r.get('status') != 'ok' for r in latest)
    head = (f'roman-phot {since_label}: {len(latest)} exposure(s) in {len(progs)} '
            f'program(s)' + (f', {n_bad} with problems' if n_bad else '')
            + (f', on {len(hosts)} hosts' if len(hosts) > 1 else '')
            + (f' ({n_runs - len(latest)} earlier run(s) of the same exposures not counted)'
               if n_runs and n_runs > len(latest) else ''))
    lines = [head, '']
    if by == 'exposure':
        rows = [[_fmt_utc(r.get('recorded_utc')), r.get('program') or '?',
                 r.get('exp_label'), r.get('filter') or '', r.get('status'),
                 f"{r.get('n_scas') or 0}/{r.get('n_scas_failed') or 0}",
                 _fmt_n(r.get('n_point')), _fmt_n(r.get('n_extended')),
                 f"{r['wall_s']:.0f}" if r.get('wall_s') is not None else '-',
                 r.get('host') or '']
                for r in latest]
        lines += _table(rows, ['finished (UTC)', 'program', 'exposure', 'filter', 'status',
                               'SCAs ok/failed', 'point', 'extended', 'wall s', 'host'])
    else:
        rows = []
        for prog in sorted(progs):
            rs = progs[prog]
            st = [r.get('status') for r in rs]
            filters = sorted({r.get('filter') for r in rs if r.get('filter')})
            rows.append([prog, len(rs), st.count('ok'), st.count('partial'), st.count('failed'),
                         ' '.join(filters),
                         f"{sum(r.get('n_scas') or 0 for r in rs)}/"
                         f"{sum(r.get('n_scas_failed') or 0 for r in rs)}",
                         _fmt_n(sum(r.get('n_point') or 0 for r in rs)),
                         _fmt_n(sum(r.get('n_extended') or 0 for r in rs)),
                         _fmt_utc(min(r.get('recorded_utc') or '' for r in rs)),
                         _fmt_utc(max(r.get('recorded_utc') or '' for r in rs))])
        lines += _table(rows, ['program', 'exposures', 'ok', 'partial', 'failed', 'filters',
                               'SCAs ok/failed', 'point', 'extended',
                               'first (UTC)', 'last (UTC)'])
    bad = [r for r in latest if r.get('status') != 'ok']
    if bad:
        lines += ['', 'Problems:']
        for r in bad:
            why = (r.get('error') or '').splitlines()[0][:160] if r.get('error') else \
                f"SCA(s) {r.get('failed_scas')} failed"
            lines.append(f"  {r.get('status'):<8} {r.get('program') or '?'}  "
                         f"{r.get('exp_label')}  {_fmt_utc(r.get('recorded_utc'))}  {why}")
    return '\n'.join(lines)


def _flat(rec):
    return [rec.get(f) for f in FIELD_NAMES]


def format_csv(records):
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator='\n')
    w.writerow(FIELD_NAMES)
    for r in records:
        w.writerow(['' if v is None else v for v in _flat(r)])
    return buf.getvalue()


def schema_sql(table=TABLE):
    cols = ',\n'.join(f'    {f} {t}' for f, t, _ in FIELDS)
    comments = '\n'.join(
        f"COMMENT ON COLUMN {table}.{f} IS {_sql_str(doc)};" for f, _, doc in FIELDS)
    return (f'CREATE TABLE IF NOT EXISTS {table} (\n{cols}\n);\n'
            f'CREATE INDEX IF NOT EXISTS {table}_program_idx ON {table} (program, recorded_utc);\n'
            f'{comments}\n')


def _sql_str(s):
    return "'" + str(s).replace("'", "''") + "'"


def _sql_value(field, v):
    if v is None or v == '':
        return 'NULL'
    t = _TYPES[field]
    if t in _INT_TYPES:
        try:
            return str(int(v))
        except (TypeError, ValueError):
            return 'NULL'
    if t == _FLOAT_TYPE:
        f = _float(v)
        return 'NULL' if f is None else repr(f)
    if t == 'timestamptz':
        dt = _parse_time(v)
        return 'NULL' if dt is None else _sql_str(_iso_z(dt))
    return _sql_str(v).replace('\x00', '')


def format_sql(records, table=TABLE, schema=True):
    out = [schema_sql(table)] if schema else []
    cols = ', '.join(FIELD_NAMES)
    for r in records:
        vals = ', '.join(_sql_value(f, r.get(f)) for f in FIELD_NAMES)
        out.append(f'INSERT INTO {table} ({cols}) VALUES ({vals}) '
                   f'ON CONFLICT (record_id) DO NOTHING;')
    return '\n'.join(out) + '\n'


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def build_parser():
    ap = argparse.ArgumentParser(
        prog='roman-phot-digest',
        description='Which programs and exposures roman-phot processed (since you last '
                    'looked, by default), as a short summary or as a machine-readable '
                    'table (CSV, JSON lines, PostgreSQL).',
        epilog=f'Digest file: {digest_path()} (ROMAN_PHOT_DIGEST=FILE to move it, '
               '=0 to stop recording).')
    ap.add_argument('--since', default=None,
                    help='last (default for the text view: since you last looked), all '
                         '(default for csv/jsonl/sql), 24h, 7d, or a date/time such as '
                         '2026-10-15 or 2026-10-15T08:00 (local time unless it ends in Z)')
    ap.add_argument('--program', help='Only these programs (comma-separated, e.g. 1043,1062)')
    ap.add_argument('--status', help='Only these statuses (comma-separated: ok,partial,failed)')
    ap.add_argument('--by', choices=('program', 'exposure'), default='program',
                    help='Text view: one line per program (default) or per exposure')
    ap.add_argument('--format', choices=('text', 'jsonl', 'csv', 'sql'), default='text',
                    help='text (default), jsonl (one record per line), csv (one row per '
                         'record, header first), sql (CREATE TABLE IF NOT EXISTS + INSERT '
                         '... ON CONFLICT DO NOTHING, safe to load twice)')
    ap.add_argument('--latest', action='store_true',
                    help='Machine formats: only the newest record per exposure folder '
                         '(default: every run, the full history)')
    ap.add_argument('--scan', nargs='+', metavar='DIR',
                    help='Also read records from output folders (an output root, a program '
                         'folder or an exposure folder); folders written before the digest '
                         'existed are rebuilt from their summary/metadata/timing files')
    ap.add_argument('--no-log', action='store_true',
                    help='With --scan: ignore the central digest file')
    ap.add_argument('--log', help=f'Digest file to read (default {digest_path()})')
    ap.add_argument('--table', default=TABLE, help=f'SQL table name (default {TABLE})')
    ap.add_argument('--schema', action='store_true',
                    help='Print only the PostgreSQL CREATE TABLE statement')
    ap.add_argument('--no-mark', action='store_true',
                    help='Text view: do not move your "last looked" mark to now')
    return ap


def main(argv=None):     # a log reader, like roman-cmdlog: not logged itself
    args = build_parser().parse_args(argv)
    if args.schema:
        sys.stdout.write(schema_sql(args.table))
        return 0
    records = [] if args.no_log and args.scan else read_log(args.log)
    if args.scan:
        records += scan(args.scan)
    records = merge(records)

    since_text = args.since or ('last' if args.format == 'text' else 'all')
    now = datetime.now(timezone.utc)
    if since_text.strip().lower() == 'last':
        since = read_seen()
        since_label = (f'since you last looked ({since.astimezone().strftime("%Y-%m-%d %H:%M %Z")})'
                       if since else 'so far (first look)')
    else:
        since = parse_since(since_text, now)
        since_label = ('so far' if since is None else
                       f'since {since.astimezone().strftime("%Y-%m-%d %H:%M %Z")}')
    status = set(args.status.split(',')) if args.status else None
    picked = select(records, since, args.program, status)

    if args.format == 'text':
        print(format_text(picked, since_label=since_label, by=args.by, n_runs=len(picked)))
        if not args.no_mark and not args.log:
            try:
                write_seen(now)
            except OSError as exc:
                print(f'[roman_phot_digest] WARNING: could not save the "last looked" '
                      f'mark ({exc})', file=sys.stderr)
        return 0
    if args.latest:
        picked = latest_per_exposure(picked)
    if args.format == 'jsonl':
        for r in picked:
            print(json.dumps({f: r.get(f) for f in FIELD_NAMES}, default=str))
    elif args.format == 'csv':
        sys.stdout.write(format_csv(picked))
    else:
        sys.stdout.write(format_sql(picked, args.table))
    return 0


if __name__ == '__main__':
    sys.exit(main())
