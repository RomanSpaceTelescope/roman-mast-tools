#!/usr/bin/env python
"""Command log: which command made which products.

Every roman-* command (and the plot_*.py scripts) records itself when it runs:

  * one start line and one end line per run in a central log,
    `~/.roman-mast-tools/commands.jsonl` (folder: `$ROMAN_CMDLOG_DIR`). Start:
    the full command, working folder, time, user, host, code version (git
    commit, branch, uncommitted changes), SLURM job/task. End: exit status,
    run time, error message, and what was written: every file when there are
    at most 20 (`$ROMAN_CMDLOG_MAX_FILES`), else the folders with file counts.
    A run killed by SLURM, OOM or Ctrl-\\ has a start line and no end line, so it
    still shows up (as "unfinished", with the files it got to).
  * a readable `roman_commands.log` in each folder that received outputs, so
    a product folder says which commands wrote into it
    (`ROMAN_CMDLOG_FOLDER_LOGS=0` turns these off).

Written files are caught with a Python audit hook (every `open` for writing,
rename, symlink), in the command itself and in its spawn workers or roman-*
subprocesses, so no tool has to report its outputs. Not caught: files
written by non-Python programs. Left out: files that are gone by the end
(memmaps in TMPDIR), tempfile-named files and folders in TMPDIR (tmp*,
roman_stack_*, ...), and caches (~/.cache, ~/.astropy, $CRDS_PATH, ...; add
more with `$ROMAN_CMDLOG_IGNORE`, os.pathsep-separated). /tmp/my_run/ is an
output like any other.
`ROMAN_CMDLOG=0` turns logging off. Logging never stops a command: any error
in it prints one warning and the command carries on.

Usage
-----
    roman-cmdlog                          # last 20 commands
    roman-cmdlog -n 100 --tool roman-phot # last 100 roman-phot runs
    roman-cmdlog --find out/1043/exposures/EXP   # who wrote this file/folder?
    roman-cmdlog --grep 1043 --since 2026-10-01
    roman-cmdlog --failed                 # errors and unfinished runs
    roman-cmdlog --shell --tool roman-mosaic     # re-runnable `cd ... && cmd` lines
    roman-cmdlog --json                   # merged records, one JSON per line

In a tool: decorate the CLI entry point,

    @roman_cmdlog.logged('roman-xyz')
    def main(argv=None): ...
"""

import argparse
import functools
import json
import os
import re
import shlex
import socket
import subprocess
import sys
import tempfile
import time
from collections import Counter
from datetime import datetime

ENV_SINK = 'ROMAN_CMDLOG_SINK'
ENV_PARENT = 'ROMAN_CMDLOG_PARENT'
LOG_NAME = 'commands.jsonl'
FOLDER_LOG = 'roman_commands.log'
MAX_DIRS = 20

_WRITE_EVENTS = frozenset(('open', 'os.rename', 'os.symlink', 'os.link'))
_WRITE_FLAGS = os.O_WRONLY | os.O_RDWR
_SKIP_SUFFIXES = ('.pyc', '.pyo', FOLDER_LOG)

_stack = []                 # active runs in this process, innermost last
_env_sink = os.environ.get(ENV_SINK) or None   # a parent run's sink (workers)
_seen = set()               # (sink, path) already appended
_hook_installed = False
_warned = False
_LOGDIR_PREFIX = None       # the log's own folder (sinks): never an output


def _flag(name, default='1'):
    return os.environ.get(name, default).strip().lower() not in ('0', 'no', 'off', 'false', '')


def enabled():
    return _flag('ROMAN_CMDLOG')


def log_dir():
    d = os.environ.get('ROMAN_CMDLOG_DIR')
    return os.path.abspath(os.path.expanduser(d)) if d else \
        os.path.join(os.path.expanduser('~'), '.roman-mast-tools')


def log_path():
    return os.path.join(log_dir(), LOG_NAME)


def _warn(msg):
    global _warned
    if not _warned:
        _warned = True
        print(f'[roman_cmdlog] WARNING: {msg} (command log only; the command '
              'is not affected)', file=sys.stderr)


# ---------------------------------------------------------------------------
# Catching written files
# ---------------------------------------------------------------------------

def _written_path(event, args):
    if event == 'open':
        path, mode, flags = args
        if isinstance(path, int):
            return None
        if isinstance(flags, int) and flags >= 0:
            if not flags & _WRITE_FLAGS:
                return None
        elif not (isinstance(mode, str) and any(c in mode for c in 'wax+')):
            return None
    else:                   # os.rename/os.replace, os.symlink, os.link: (src, dst, ...)
        path = args[1]
    try:
        path = os.fsdecode(path)
    except TypeError:
        return None
    if path.endswith(_SKIP_SUFFIXES) or path.startswith(('/dev/', '/proc/', '/sys/')):
        return None
    return os.path.abspath(path)


def _append_line(path, text):
    fd = os.open(path, os.O_WRONLY | os.O_APPEND | os.O_CREAT, 0o644)
    try:
        os.write(fd, text.encode('utf-8', 'replace'))
    finally:
        os.close(fd)


def _hook(event, args):
    if event not in _WRITE_EVENTS:
        return
    sink = _stack[-1]['sink'] if _stack else _env_sink
    if sink is None:
        return
    try:
        path = _written_path(event, args)
        if path is None or path.startswith(_LOGDIR_PREFIX) or (sink, path) in _seen:
            return
        _seen.add((sink, path))
        _append_line(sink, path + '\n')
    except Exception:
        pass


def _install_hook():
    global _hook_installed, _LOGDIR_PREFIX
    _LOGDIR_PREFIX = os.path.join(log_dir(), '')
    if not _hook_installed:
        sys.addaudithook(_hook)
        _hook_installed = True


# A spawn worker or subprocess of a logged run: report writes to its sink.
if _env_sink and enabled():
    _install_hook()


def _as_prefixes(dirs):
    out = set()
    for d in dirs:
        if d:
            d = os.path.abspath(os.path.expanduser(d))
            out.add(os.path.join(d, ''))
            out.add(os.path.join(os.path.realpath(d), ''))
    return tuple(sorted(out))


def _ignored_prefixes():
    home = os.path.expanduser('~')
    dirs = ['/dev/shm', log_dir(),
            os.path.join(home, '.cache'), os.path.join(home, '.astropy'),
            os.path.join(home, '.config'), os.path.join(home, '.matplotlib'),
            os.path.join(home, '.local'), os.path.join(home, '.ipython'),
            os.environ.get('XDG_CACHE_HOME'), os.environ.get('MPLCONFIGDIR'),
            os.environ.get('CRDS_PATH'), os.environ.get('ROMAN_APCORR_CACHE_DIR'),
            os.environ.get('ROMAN_RBT_CACHE')]
    dirs += os.environ.get('ROMAN_CMDLOG_IGNORE', '').split(os.pathsep)
    return _as_prefixes(dirs)


# tempfile names: tmpXXXXXXXX[.suffix], or mkdtemp(prefix='roman_stack_') etc.
_SCRATCH_NAME = re.compile(r'^(tmp|roman_[a-z]+_[a-z0-9_]{8}$)')


def _is_scratch(path, tmp_prefixes):
    """Under TMPDIR in a tempfile-made name; /tmp/my_run/ still counts."""
    for pre in tmp_prefixes:
        if path.startswith(pre):
            return any(_SCRATCH_NAME.match(part) for part in path[len(pre):].split(os.sep))
    return False


def _read_sink(sink):
    try:
        with open(sink, encoding='utf-8', errors='replace') as f:
            return [ln.rstrip('\n') for ln in f if ln.strip()]
    except OSError:
        return []


def _keep_outputs(paths):
    """Written paths that still exist and are not scratch/cache, sorted."""
    ignore = _ignored_prefixes()
    tmp = _as_prefixes([tempfile.gettempdir(), os.environ.get('TMPDIR')])
    return sorted({p for p in paths
                   if not p.startswith(ignore) and not _is_scratch(p, tmp)
                   and os.path.lexists(p) and not os.path.isdir(p)})


def _collapse_dirs(counts, max_dirs=MAX_DIRS):
    """{dir: n_files} merged into parent folders until at most max_dirs remain."""
    counts = Counter(counts)
    while len(counts) > max_dirs:
        deepest = max(d.count(os.sep) for d in counts)
        if deepest <= 1:
            break
        merged = Counter()
        for d, n in counts.items():
            merged[os.path.dirname(d) if d.count(os.sep) == deepest else d] += n
        counts = merged
    return counts


def summarize_outputs(files, max_files=None):
    if max_files is None:
        max_files = int(os.environ.get('ROMAN_CMDLOG_MAX_FILES', 20))
    dirs = _collapse_dirs(Counter(os.path.dirname(p) for p in files))
    out = {'n_files': len(files),
           'dirs': [[d, n] for d, n in sorted(dirs.items())]}
    if len(files) <= max_files:
        out['files'] = list(files)
    return out


# ---------------------------------------------------------------------------
# Run records
# ---------------------------------------------------------------------------

def _now():
    return datetime.now().astimezone().isoformat(timespec='seconds')


def _git(code_dir, *args):
    r = subprocess.run(['git', '-C', code_dir, *args], capture_output=True,
                       text=True, timeout=10)
    return r.stdout.strip() if r.returncode == 0 else None


def code_info():
    code_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # repo root (modules live in src/)
    info = {'path': code_dir}
    try:                    # the code's own version, not an older install's metadata
        with open(os.path.join(code_dir, 'pyproject.toml')) as f:
            info['version'] = next(ln.split('"')[1] for ln in f
                                   if ln.startswith('version = "'))
    except (OSError, StopIteration, IndexError):
        try:
            from importlib.metadata import version
            info['version'] = version('roman-mast-tools')
        except Exception:
            pass
    if os.path.exists(os.path.join(code_dir, '.git')):
        try:
            info['commit'] = _git(code_dir, 'rev-parse', '--short', 'HEAD')
            info['branch'] = _git(code_dir, 'rev-parse', '--abbrev-ref', 'HEAD')
            dirty = _git(code_dir, 'status', '--porcelain', '--untracked-files=no')
            if dirty is not None:
                info['modified_files'] = len(dirty.splitlines())
        except (OSError, subprocess.SubprocessError):
            pass
    return info


def _slurm_info():
    keys = {'SLURM_JOB_ID': 'job_id', 'SLURM_ARRAY_JOB_ID': 'array_job_id',
            'SLURM_ARRAY_TASK_ID': 'array_task_id', 'SLURM_JOB_NAME': 'job_name'}
    return {v: os.environ[k] for k, v in keys.items() if os.environ.get(k)}


def _write_record(rec):
    os.makedirs(log_dir(), exist_ok=True)
    append_json_line(log_path(), rec)


def append_json_line(path, rec):
    """Append `rec` as one JSON line, in one locked write (shared NFS homes)."""
    line = json.dumps(rec, default=str) + '\n'
    fd = os.open(path, os.O_WRONLY | os.O_APPEND | os.O_CREAT, 0o644)
    try:
        try:                # shared home over NFS: don't interleave lines
            import fcntl
            for _ in range(40):
                try:
                    fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
                    break
                except OSError:
                    time.sleep(0.05)
        except ImportError:
            pass
        os.write(fd, line.encode('utf-8', 'replace'))
    finally:
        os.close(fd)        # releases the lock


def _sink_path(run_id):
    return os.path.join(log_dir(), 'sinks', run_id + '.txt')


def _start(tool, argv):
    run_id = f"{time.strftime('%Y%m%d-%H%M%S')}-{os.getpid()}-{os.urandom(2).hex()}"
    parent = _stack[-1]['id'] if _stack else os.environ.get(ENV_PARENT)
    run = {'id': run_id, 'tool': tool, 'argv': list(argv), 't0': time.time(),
           'sink': _sink_path(run_id),
           'parent_sink': _stack[-1]['sink'] if _stack else _env_sink,
           'env_before': (os.environ.get(ENV_SINK), os.environ.get(ENV_PARENT)),
           'cwd': os.getcwd()}
    os.makedirs(os.path.dirname(run['sink']), exist_ok=True)
    open(run['sink'], 'a').close()
    if tool.endswith('.py'):        # a script: python path/to/script.py ...
        script = sys.argv[0] if sys.argv and sys.argv[0].endswith(tool) else tool
        command = shlex.join(['python', script, *argv])
    else:
        command = shlex.join([tool, *argv])
    rec = {'event': 'start', 'id': run_id, 'tool': tool,
           'command': command, 'argv': list(argv),
           'cwd': run['cwd'], 'start': _now(),
           'user': os.environ.get('USER') or os.environ.get('USERNAME'),
           'host': socket.gethostname(), 'pid': os.getpid(),
           'script': sys.argv[0] if sys.argv else None,
           'python': sys.executable, 'code': code_info()}
    slurm = _slurm_info()
    if slurm:
        rec['slurm'] = slurm
    if parent:
        rec['parent'] = parent
    _write_record(rec)
    run['start_rec'] = rec
    _install_hook()
    _stack.append(run)
    os.environ[ENV_SINK] = run['sink']
    os.environ[ENV_PARENT] = run_id
    return run


def current_run():
    """Start record of the innermost logged run in this process, or None."""
    return _stack[-1].get('start_rec') if _stack else None


def _restore_env(run):
    for key, val in zip((ENV_SINK, ENV_PARENT), run['env_before']):
        if val is None:
            os.environ.pop(key, None)
        else:
            os.environ[key] = val


def _finish(run, status, exit_code, error):
    if _stack and _stack[-1] is run:
        _stack.pop()
    _restore_env(run)
    written = _read_sink(run['sink'])
    files = _keep_outputs(written)
    outputs = summarize_outputs(files)
    elapsed = round(time.time() - run['t0'], 1)
    rec = {'event': 'end', 'id': run['id'], 'end': _now(), 'elapsed_s': elapsed,
           'status': status, 'exit_code': exit_code, 'outputs': outputs}
    if error:
        rec['error'] = error[:2000]
    _write_record(rec)
    if run['parent_sink']:          # the outer run gets everything we wrote
        try:
            with open(run['parent_sink'], 'a', encoding='utf-8') as f:
                f.writelines(p + '\n' for p in written)
        except OSError:
            pass
    try:
        os.remove(run['sink'])
    except OSError:
        pass
    if _flag('ROMAN_CMDLOG_FOLDER_LOGS'):
        merged = {**run['start_rec'], **rec}
        here = Counter(os.path.dirname(p) for p in files)
        for d, n in outputs['dirs']:    # n includes subfolders merged into d
            try:
                _append_line(os.path.join(d, FOLDER_LOG),
                             format_folder_block(merged, here[d], n - here[d]))
            except OSError:
                pass


def _status_of(exc):
    """(status, exit_code, error) for an exception leaving main()."""
    if isinstance(exc, SystemExit):
        code = exc.code
        if code is None or code == 0:
            return 'ok', 0, None
        if isinstance(code, int):
            return 'error', code, None
        return 'error', 1, str(code)
    if isinstance(exc, KeyboardInterrupt):
        return 'interrupted', 130, 'KeyboardInterrupt'
    return 'error', 1, f'{type(exc).__name__}: {exc}'


def logged(tool):
    """Decorator for a CLI entry point `main(argv=None)` or `main()`."""
    def deco(fn):
        @functools.wraps(fn)
        def wrapper(*args, **kwargs):
            try:
                import roman_env
                roman_env.apply_defaults()
            except Exception:
                pass
            argv = args[0] if args and isinstance(args[0], (list, tuple)) else \
                kwargs.get('argv')
            if argv is None:
                argv = sys.argv[1:]
            argv = [str(a) for a in argv]
            if not enabled() or '-h' in argv or '--help' in argv:
                return fn(*args, **kwargs)
            try:
                run = _start(tool, argv)
            except Exception as exc:
                _warn(f'could not start the log ({exc})')
                return fn(*args, **kwargs)
            status, code, error = 'ok', 0, None
            try:
                result = fn(*args, **kwargs)
                if isinstance(result, int) and not isinstance(result, bool) and result:
                    status, code = 'error', result
                return result
            except BaseException as exc:
                status, code, error = _status_of(exc)
                raise
            finally:
                try:
                    _finish(run, status, code, error)
                except Exception as exc:
                    _warn(f'could not finish the log ({exc})')
        return wrapper
    return deco


# ---------------------------------------------------------------------------
# Reading the log
# ---------------------------------------------------------------------------

def _fmt_elapsed(s):
    if s is None:
        return '?'
    s = int(round(s))
    if s < 60:
        return f'{s}s'
    if s < 3600:
        return f'{s // 60}m{s % 60:02d}s'
    return f'{s // 3600}h{s % 3600 // 60:02d}m'


def _fmt_code(code):
    if not code:
        return ''
    out = code.get('version', '')
    if code.get('commit'):
        out += f" @ {code['commit']}"
        if code.get('branch'):
            out += f" ({code['branch']}"
            out += f", {code['modified_files']} modified)" if code.get('modified_files') else ')'
    return out.strip()


def format_folder_block(rec, n_here, n_below=0):
    """Readable entry for a folder's roman_commands.log."""
    start = rec.get('start', '')[:19].replace('T', ' ')
    wrote = f'wrote {n_here} file(s) here' + (f', {n_below} in subfolders' if n_below else '')
    lines = [f"# {start}  {rec['tool']}  {rec['status']}  "
             f"{_fmt_elapsed(rec.get('elapsed_s'))}  {wrote}  [run {rec['id']}]",
             f"cd {shlex.quote(rec['cwd'])} && {rec['command']}"]
    extra = [f"code: {_fmt_code(rec.get('code'))}", f"host: {rec.get('host')}"]
    if rec.get('slurm'):
        s = rec['slurm']
        job = s.get('array_job_id') or s.get('job_id')
        extra.append(f"slurm: {job}" + (f"_{s['array_task_id']}" if 'array_task_id' in s else ''))
    if rec.get('parent'):
        extra.append(f"inside run {rec['parent']}")
    lines.append('#   ' + '  '.join(extra))
    if rec.get('error'):
        lines.append('#   error: ' + rec['error'].splitlines()[0][:300])
    return '\n'.join(lines) + '\n\n'


def read_runs(path=None):
    """Start and end lines joined per run, oldest first."""
    path = path or log_path()
    runs = {}
    try:
        f = open(path, encoding='utf-8', errors='replace')
    except FileNotFoundError:
        return []
    with f:
        for line in f:
            try:
                rec = json.loads(line)
            except ValueError:
                continue
            run = runs.setdefault(rec.get('id'), {})
            event = rec.pop('event', None)
            if event == 'end':
                run.update({k: v for k, v in rec.items() if k != 'id'})
            else:
                run.update(rec)
    out = []
    host = socket.gethostname()
    for run_id, run in runs.items():
        if 'tool' not in run:           # end line without its start
            continue
        if 'status' not in run:
            run['status'] = _unfinished_status(run, host)
            files = _keep_outputs(_read_sink(_sink_path(run_id)))
            run['outputs'] = summarize_outputs(files)
        out.append(run)
    return out


def _unfinished_status(run, host):
    # os.kill(pid, 0) terminates the process on Windows: only probe on POSIX
    if run.get('host') != host or not run.get('pid') or os.name == 'nt':
        return 'unfinished'
    try:
        os.kill(run['pid'], 0)
        return 'running'
    except ProcessLookupError:
        return 'unfinished'
    except OSError:
        return 'running'


def _touches(run, target):
    """Did this run write `target` (a file) or into it (a folder)?"""
    out = run.get('outputs') or {}
    inside = os.path.join(target, '')
    for p in out.get('files', []):
        if p == target or p.startswith(inside):
            return True
    for d, _ in out.get('dirs', []):
        d_slash = os.path.join(d, '')
        if d == target or target.startswith(d_slash) or d_slash.startswith(inside):
            return True
    return False


def select_runs(runs, tool=None, grep=None, since=None, failed=False, find=None):
    out = []
    for run in runs:
        if tool and run['tool'] != tool and run['tool'] != f'roman-{tool}':
            continue
        if grep and grep not in run.get('command', '') and grep not in run.get('cwd', ''):
            continue
        if since and run.get('start', '') < since:
            continue
        if failed and run['status'] == 'ok':
            continue
        if find and not _touches(run, find):
            continue
        out.append(run)
    return out


def format_run(run, full=False):
    start = run.get('start', '')[:19].replace('T', ' ')
    out = run.get('outputs') or {}
    n, dirs = out.get('n_files', 0), out.get('dirs', [])
    what = f'{n} file(s)' + (f' in {len(dirs)} folder(s)' if len(dirs) > 1 else '')
    lines = [f"{start}  {run['tool']}  {run['status']}  "
             f"{_fmt_elapsed(run.get('elapsed_s'))}  {what}  [{run['id']}]",
             f"  $ cd {shlex.quote(run.get('cwd', '.'))} && {run.get('command', '')}"]
    if run.get('error'):
        lines.append('  ! ' + run['error'].splitlines()[0][:300])
    if full:
        info = [f"code: {_fmt_code(run.get('code'))}", f"host: {run.get('host')}"]
        if run.get('slurm'):
            info.append('slurm: ' + ' '.join(f'{k}={v}' for k, v in run['slurm'].items()))
        if run.get('parent'):
            info.append(f"inside run {run['parent']}")
        lines.append('  ' + '  '.join(info))
    files = out.get('files')
    if files and (full or len(files) <= 5):
        lines += [f'    -> {p}' for p in files]
    else:
        shown = dirs if full else dirs[:5]
        lines += [f'    -> {d}/ ({k})' for d, k in shown]
        if len(shown) < len(dirs):
            lines.append(f'    -> ... {len(dirs) - len(shown)} more folder(s); --full lists all')
    return '\n'.join(lines)


def build_parser():
    ap = argparse.ArgumentParser(
        prog='roman-cmdlog',
        description='Show the log of roman-* commands: what was run, where, and '
                    'which files it wrote.',
        epilog=f'Log file: $ROMAN_CMDLOG_DIR/{LOG_NAME} '
               f'(default ~/.roman-mast-tools/{LOG_NAME}).')
    ap.add_argument('-n', type=int, default=20, help='Show the last N matching runs (default 20; 0 = all)')
    ap.add_argument('--tool', help='Only this tool, e.g. roman-phot (or just phot)')
    ap.add_argument('--grep', help='Only commands (or working folders) containing this text')
    ap.add_argument('--since', help='Only runs started on/after this date, e.g. 2026-10-01')
    ap.add_argument('--failed', action='store_true',
                    help='Only runs that did not end ok (errors, interrupted, unfinished)')
    ap.add_argument('--find', metavar='PATH',
                    help='Only runs that wrote this file, or into this folder')
    ap.add_argument('--full', action='store_true',
                    help='All output files/folders, code version, host, SLURM ids')
    ap.add_argument('--shell', action='store_true',
                    help='Print only re-runnable "cd DIR && COMMAND" lines')
    ap.add_argument('--json', action='store_true',
                    help='Print the merged records as JSON, one per line')
    ap.add_argument('--log', default=None, help=f'Log file to read (default {log_path()})')
    return ap


def main(argv=None):
    args = build_parser().parse_args(argv)
    path = args.log or log_path()
    runs = read_runs(path)
    if not runs:
        print(f'[roman_cmdlog] no commands logged in {path}', file=sys.stderr)
        return 0
    find = os.path.abspath(os.path.expanduser(args.find)) if args.find else None
    runs = select_runs(runs, args.tool, args.grep, args.since, args.failed, find)
    if args.n > 0:
        runs = runs[-args.n:]
    for run in runs:
        if args.json:
            print(json.dumps(run, default=str))
        elif args.shell:
            print(f"cd {shlex.quote(run.get('cwd', '.'))} && {run.get('command', '')}")
        else:
            print(format_run(run, args.full) + '\n')
    if not runs:
        print('[roman_cmdlog] no matching commands', file=sys.stderr)
    return 0


if __name__ == '__main__':
    sys.exit(main())
