"""WFI flux-scale (zeropoint) correction per filter and SCA (issue #213).

The CRDS flats are not normalised to 1 per SCA while photom already carries
the per-SCA level, and photom is built on the end-of-life throughput: L2 data
(and everything measured on them) read 0.05-0.3 mag faint, differently per
filter and SCA. The correction table (``calib/wfi_zp_correction_*.ecsv``, one
row per filter x SCA, column ``dmag``; the commissioning notes)
fixes it: ``mag -> mag + dmag``, i.e. ``zp_ab -> zp_ab + dmag``. Fluxes stay
as they are; tools that turn a flux into physical units through the summary's
``zp_ab`` (roman-catalog uJy, roman-catalog-force) follow.

Two users:

- roman-phot (and roman-l4 convert) apply it to new outputs by default
  (``--zp-correction PATH`` / ``--no-zp-correction``), and record per SCA in
  ``{exp}_summary.csv`` what they applied: ``zp_correction_dmag`` (0 = none)
  and ``zp_correction_table`` (the table's file name, '' = none).
- ``roman-zp-correct PATH...`` brings finished outputs to a table, in place,
  no streaming. Per SCA the shift is ``dmag(table) - zp_correction_dmag``
  (missing column = 0), so it is safe to re-run, works on outputs from before
  the correction (shift = the whole dmag), and when a newer table lands in
  ``calib/`` the same command moves everything to it (shift = the change).
  ``--remove`` takes it out again. ``--update-catalogs`` then runs
  ``roman-catalog --update`` on every catalog of the programs it changed, which
  re-reads just the changed exposures.

The default table is the newest ``calib/wfi_zp_correction_YYYY-MM-DD.ecsv``
(by name), so a new table version is picked up by both without a code change.

Not corrected: SCAs on roman-phot's 27.5 fallback zeropoint (no CRDS zp:
fix them with roman-phot-rezp first, then re-run this), GRISM/PRISM/DARK
(not in the table), roman-phot ``--mosaic-dir`` outputs (a tile mixes SCAs:
the correction belongs in the images, x k per input SCA, before mosaicking),
and the sky in MJy/sr (bkg_*, zodi/rbt ratios), which is off by the same k.
"""

import argparse
import csv
import glob
import json
import math
import os
import re
import sys
import time
from collections import Counter

import roman_cmdlog

CALIB_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'calib')   # repo root
TABLE_GLOB = 'wfi_zp_correction_*.ecsv'
DMAG_COL = 'zp_correction_dmag'
TABLE_COL = 'zp_correction_table'
FALLBACK_ZP = 27.5            # roman-phot's zeropoint when CRDS gave none
RECORD_SUFFIX = '_zp_correction.json'
TOL = 1e-9                    # mag: a shift smaller than this is no shift


def _log(msg):
    print(f'[roman_zp_correct] {msg}', file=sys.stderr)


def _float(v):
    try:
        f = float(v)
    except (TypeError, ValueError):
        return None
    return f if math.isfinite(f) else None


# ---------------------------------------------------------------------------
# The table
# ---------------------------------------------------------------------------

def default_table_path(calib_dir=CALIB_DIR):
    """Newest calib/wfi_zp_correction_*.ecsv (names carry the date), or None."""
    hits = sorted(glob.glob(os.path.join(calib_dir, TABLE_GLOB)))
    return hits[-1] if hits else None


def read_ecsv_rows(path):
    """Rows of a plain ECSV table as dicts of strings (header line = first
    non-comment line, space-separated, strings with spaces quoted). No
    astropy: roman-phot workers and roman-l4's lean env import this."""
    with open(path, newline='') as fh:
        lines = [ln for ln in fh.read().splitlines() if ln.strip() and not ln.startswith('#')]
    rows = list(csv.reader(lines, delimiter=' ', quotechar='"', skipinitialspace=True))
    if not rows:
        return []
    head = rows[0]
    return [dict(zip(head, r)) for r in rows[1:]]


class ZpCorrection:
    """dmag per (FILTER, sca) from one correction table."""

    def __init__(self, path):
        self.path = os.path.abspath(path)
        self.name = os.path.basename(path)
        self.dmag = {}
        self.refs = {}
        for r in read_ecsv_rows(path):
            try:
                key = (str(r['filter']).upper(), int(r['sca']))
                d = float(r['dmag'])
            except (KeyError, ValueError) as exc:
                raise ValueError(f'{path}: bad row {r}: {exc}') from None
            if math.isfinite(d):
                self.dmag[key] = d
                self.refs[key] = (r.get('flat_file', ''), r.get('photom_file', ''))
        if not self.dmag:
            raise ValueError(f'{path}: no (filter, sca, dmag) rows')

    def get(self, filter_name, sca):
        return self.dmag.get((str(filter_name).upper(), int(sca)))

    def spec(self):
        """What roman-phot passes to its workers (a plain dict, pickles cheaply)."""
        return {'table': self.name, 'dmag': dict(self.dmag)}


def load(path=None):
    """ZpCorrection from `path` (default: the newest table in calib/)."""
    path = path or default_table_path()
    if not path:
        raise FileNotFoundError(f'no {TABLE_GLOB} in {CALIB_DIR}')
    return ZpCorrection(path)


def from_cli(path, disabled):
    """The correction spec for roman-phot / roman-l4 options, or None when
    off. Exits with a message when the table can't be read."""
    if disabled:
        return None
    try:
        return load(path).spec()
    except (OSError, ValueError) as exc:
        raise SystemExit(f'[roman_zp_correct] --zp-correction: {exc} '
                         '(--no-zp-correction runs without it)')


def sca_number(detector):
    m = re.search(r'(\d{1,2})$', str(detector or ''))
    return int(m.group(1)) if m else None


# L2s from romancal >= 1.2.0 with CRDS context >= roman_0102 (MAST reprocessing
# from 2026-11-30) carry the fixed flats/photom: the table must not be added.
NEW_CAL_VERSION = (1, 2, 0)
NEW_CRDS_CONTEXT = 102


def _version_tuple(v):
    nums = re.findall(r'\d+', str(v or ''))
    return tuple(int(n) for n in nums[:3]) if nums else None


def _context_number(c):
    m = re.search(r'roman_(\d+)', str(c or ''))
    return int(m.group(1)) if m else None


def needs_correction(l2_cal):
    """False when the L2 was made by romancal >= 1.2.0 with CRDS context >=
    roman_0102 (`l2_cal` = (meta.calibration_software_version,
    meta.ref_file.crds.context)); True otherwise, also when unknown."""
    if not l2_cal:
        return True
    ver, ctx = _version_tuple(l2_cal[0]), _context_number(l2_cal[1])
    if ver is None or ctx is None:
        return True
    return not (ver >= NEW_CAL_VERSION and ctx >= NEW_CRDS_CONTEXT)


# The repo's L-flats (calib/lflat, program 1006) are not applied on top of
# L2s from romancal >= 1.2.0 with CRDS context >= roman_0104 (user decision
# 2026-12-03: trust romancal's own flats for those).
NEW_LFLAT_CRDS_CONTEXT = 104


def needs_lflat(l2_cal):
    """False when the L2 was made by romancal >= 1.2.0 with CRDS context >=
    roman_0104 (`l2_cal` as needs_correction); True otherwise, also when
    unknown."""
    if not l2_cal:
        return True
    ver, ctx = _version_tuple(l2_cal[0]), _context_number(l2_cal[1])
    if ver is None or ctx is None:
        return True
    return not (ver >= NEW_CAL_VERSION and ctx >= NEW_LFLAT_CRDS_CONTEXT)


def lookup(spec, filter_name, detector, zp_ab=None, l2_cal=None):
    """(dmag, table name) to add to this SCA's zp_ab; (0.0, '') when the
    correction is off, the filter/SCA isn't in the table, zp_ab is
    roman-phot's 27.5 fallback (no CRDS zeropoint to correct), or `l2_cal` =
    the L2's (calibration_software_version, crds context) is romancal >= 1.2.0
    with context >= roman_0102 (see needs_correction)."""
    if not spec:
        return 0.0, ''
    if zp_ab is not None and abs(float(zp_ab) - FALLBACK_ZP) < 1e-9:
        return 0.0, ''
    sca = sca_number(detector)
    key = (str(filter_name).upper(), sca)
    d = spec['dmag'].get(key) if sca is not None else None
    if d is None:
        return 0.0, ''
    if not needs_correction(l2_cal):
        return 0.0, ''
    return float(d), spec['table']


def add_cli_options(ap, what='magnitudes'):
    """--zp-correction / --no-zp-correction (roman-phot, roman-l4)."""
    default = default_table_path()
    ap.add_argument('--zp-correction', default=None, metavar='ECSV',
                    help=f'WFI flux-scale correction per filter x SCA added to zp_ab and all '
                         f'{what} (zp_correction_dmag / zp_correction_table in the summary; '
                         'issue #213). Default: the newest calib/wfi_zp_correction_*.ecsv '
                         f'({os.path.basename(default) if default else "none found"}). Not '
                         'applied to roman-phot --mosaic-dir tiles, GRISM/PRISM, or SCAs on the '
                         '27.5 fallback zeropoint. Older outputs: roman-zp-correct')
    ap.add_argument('--no-zp-correction', action='store_true',
                    help='Use the CRDS calibration as it is (zp_correction_dmag = 0)')


# ---------------------------------------------------------------------------
# Finished outputs: plan
# ---------------------------------------------------------------------------

def _is_mosaic_output(folder, label):
    """roman-phot --mosaic-dir output (tile rows): never corrected."""
    if os.path.basename(os.path.dirname(os.path.abspath(folder))) == 'mosaic_phot':
        return True
    p = os.path.join(folder, f'{label}_point_sources.csv')
    if os.path.exists(p):
        with open(p, newline='') as fh:
            head = next(csv.reader(fh), [])
        return 'x_mosaic' in head
    return False


def plan_exposure(folder, label, corr, remove=False):
    """Per-SCA plan {sca: dict(status, delta, zp_old, zp_new, dmag_old, dmag_new, ...)}.

    status: applied (first time), updated (other dmag or table), removed,
    current (nothing to do), and, all left alone: mosaic, no_zp (no zeropoint,
    GRISM/PRISM/failed SCA), fallback (zp 27.5), not_in_table, new_cal
    (romancal >= 1.2.0 + CRDS >= roman_0102 in the summary: no correction).
    """
    import roman_phot_rezp as rz
    rows = rz._read_rows(os.path.join(folder, f'{label}_summary.csv'))
    filt = rz._filter_of(folder, label)
    mosaic = _is_mosaic_output(folder, label)
    out = {}
    for row in rows:
        sca = _float(row.get('sca'))
        if sca is None:
            continue
        sca = int(sca)
        det = row.get('detector') or f'WFI{sca:02d}'
        zp_old = _float(row.get('zp_ab'))
        d_old = _float(row.get(DMAG_COL)) or 0.0
        t_old = (row.get(TABLE_COL) or '').strip() if d_old else ''
        base = dict(sca=sca, detector=det, filter=filt, zp_old=zp_old, zp_new=zp_old,
                    dmag_old=d_old, table_old=t_old, dmag_new=d_old, table_new=t_old, delta=0.0)
        if mosaic:
            out[sca] = dict(base, status='mosaic')
            continue
        if zp_old is None or not filt:
            out[sca] = dict(base, status='no_zp')
            continue
        if abs(zp_old - d_old - FALLBACK_ZP) < 1e-6:
            target, table, status = 0.0, '', 'fallback'
        elif not needs_correction((row.get('calibration_software_version', ''),
                                   row.get('crds_context', ''))):
            # romancal >= 1.2.0 + CRDS >= roman_0102 (summary columns written
            # by roman-phot since 2026-12-01): never corrected.
            target, table, status = 0.0, '', 'new_cal'
        elif remove:
            target, table, status = 0.0, '', 'removed'
        else:
            target = corr.get(filt, sca)
            table, status = corr.name, ('updated' if d_old else 'applied')
            if target is None:
                target, table, status = 0.0, '', 'not_in_table'
        delta = target - d_old
        if abs(delta) < TOL:
            delta = 0.0
        if delta == 0.0 and table == t_old:
            if status in ('applied', 'updated', 'removed'):
                status = 'current'
            out[sca] = dict(base, status=status)
            continue
        if status in ('fallback', 'not_in_table', 'new_cal'):
            status = 'removed'       # was corrected, table no longer covers it
        out[sca] = dict(base, status=status, delta=delta, zp_new=zp_old + delta,
                        dmag_new=target, table_new=table)
    return out, dict(filter=filt)


def _changes(sol):
    return {s: r for s, r in sol.items()
            if r['delta'] or r['table_new'] != r['table_old']}


# ---------------------------------------------------------------------------
# Finished outputs: rewrite
# ---------------------------------------------------------------------------

def _read_record(folder, label):
    p = os.path.join(folder, label + RECORD_SUFFIX)
    if not os.path.exists(p):
        return None
    try:
        with open(p) as fh:
            return json.load(fh)
    except (OSError, ValueError):
        return {'state': 'unreadable'}


def apply_exposure(folder, label, sol, corr_path, *, png=True, remove=False):
    """Shift the exposure's magnitudes/zp/depths by each SCA's delta and set
    the summary's zp_correction columns (roman_phot_rezp.apply_exposure does
    the file work: staged copies, in_progress record, summary last)."""
    import roman_phot_rezp as rz
    changed = _changes(sol)
    prev = _read_record(folder, label) or {}
    entry = dict(time=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
                 table=None if remove else os.path.basename(corr_path),
                 table_path=None if remove else corr_path, code=rz._code_version(),
                 scas={str(s): {k: r[k] for k in ('filter', 'status', 'dmag_old', 'dmag_new',
                                                  'delta', 'table_old', 'table_new',
                                                  'zp_old', 'zp_new')}
                       for s, r in sorted(changed.items())})
    record = dict(tool='roman-zp-correct', issue=213, exp_label=label,
                  history=list(prev.get('history', [])) + [entry])
    cols = {DMAG_COL: ('0.0', {s: repr(float(r['dmag_new'])) for s, r in changed.items()}),
            TABLE_COL: ('', {s: r['table_new'] for s, r in changed.items()})}
    plan = {s: dict(r) for s, r in changed.items()}
    return rz.apply_exposure(folder, label, plan, png=png, record=record,
                             record_suffix=RECORD_SUFFIX, summary_cols=cols)


# ---------------------------------------------------------------------------
# Catalogs
# ---------------------------------------------------------------------------

def find_catalogs(program_dirs):
    """[(out_dir, name, state)] of every roman-catalog catalog (state file)
    under each program's catalog/ folder."""
    import roman_catalog
    found = []
    for prog in sorted(program_dirs):
        top = os.path.join(prog, 'catalog')
        for p in sorted(glob.glob(os.path.join(top, '**', '*_catalog_state.json'),
                                  recursive=True)):
            d, name = os.path.dirname(p), os.path.basename(p)[:-len('_catalog_state.json')]
            try:
                st = roman_catalog.read_state(d, name)
            except (OSError, ValueError):
                st = None
            found.append((d, name, st))
    return found


_SEL_FLAGS = (('filter', '--filter'), ('after', '--after'),
              ('execution_plan', '--execution-plan'), ('pass_', '--pass'),
              ('segment', '--segment'), ('observation', '--observation'), ('visit', '--visit'))
_FIXED_FLAGS = (('match_radius', '--match-radius'), ('id_prefix', '--id-prefix'),
                ('max_sources', '--max-sources'), ('format', '--format'))


def catalog_argv(out_dir, name, state, mode='rebuild', extra=()):
    """roman-catalog arguments that redo a catalog from its state file.

    rebuild: the stored inputs, selection and settings, as a fresh build (the
    --max-sources cap is re-evaluated on the corrected fluxes; IDs come from
    the positions, which a zeropoint doesn't move). update: roman-catalog
    --update (keeps the stored uJy cap, which then drops sources whose
    fluxes went down)."""
    argv = list(state['paths'])
    if mode == 'update':
        argv.append('--update')
    else:
        sel = state.get('selection') or {}
        for k, flag in _SEL_FLAGS:
            if sel.get(k) is not None:
                argv += [flag, str(sel[k])]
        for k in ('select', 'exclude'):
            for v in sel.get(k) or []:
                argv += [f'--{k}', str(v)]
        for k, flag in _FIXED_FLAGS:
            if state.get(k) is not None:
                argv += [flag, str(state[k])]
        if state.get('gaia_cache_dir'):
            argv += ['--gaia-cache-dir', state['gaia_cache_dir']]
    return argv + ['--out-dir', out_dir, '--name', name, *extra]


def update_catalogs(catalogs, *, dry_run=False, mode='rebuild', extra=()):
    """Redo each catalog with roman-catalog (catalog_argv). Returns
    {out_dir/name: 'ok' | 'would run: ...' | error}."""
    import roman_catalog
    res = {}
    for d, name, st in catalogs:
        key = os.path.join(d, name)
        if not st or not st.get('paths'):
            res[key] = 'no state file with input paths: re-run roman-catalog by hand'
            continue
        if st.get('in_progress'):
            res[key] = 'state in_progress (an earlier write stopped): rebuild by hand'
            continue
        argv = catalog_argv(d, name, st, mode=mode, extra=extra)
        if dry_run:
            res[key] = 'would run: roman-catalog ' + ' '.join(argv)
            continue
        _log(f'roman-catalog {" ".join(argv)}')
        try:
            rc = roman_catalog.main(argv)
            res[key] = 'ok' if not rc else f'exit {rc}'
        except SystemExit as exc:
            res[key] = f'exit {exc.code}'
        except Exception as exc:
            res[key] = f'{type(exc).__name__}: {exc}'
    return res


def _program_of(folder):
    parent = os.path.dirname(os.path.abspath(folder))
    return os.path.dirname(parent) if os.path.basename(parent) == 'exposures' else parent


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

REPORT_COLS = ('folder', 'exp_label', 'sca', 'detector', 'filter', 'status', 'dmag_old',
               'dmag_new', 'delta', 'table_old', 'table_new', 'zp_old', 'zp_new')


def build_parser():
    ap = argparse.ArgumentParser(
        prog='roman-zp-correct',
        description='Bring finished roman-phot (or roman-l4) outputs to the WFI flux-scale '
                    'correction table in place, no streaming (issue #213): per SCA, shift every '
                    'magnitude, zp_ab and the depths by dmag(table) - the dmag already applied '
                    '(summary column zp_correction_dmag, none = 0). Safe to re-run; with a newer '
                    'table it applies the change. --update-catalogs refreshes roman-catalog.')
    ap.add_argument('paths', nargs='+', metavar='PATH',
                    help='output root, program folder(s) or exposure folder(s); searched '
                         'recursively for {exp}_summary.csv + {exp}_metadata.csv')
    g = ap.add_mutually_exclusive_group()
    g.add_argument('--table', default=None, metavar='ECSV',
                   help='Correction table (default: the newest calib/wfi_zp_correction_*.ecsv, '
                        f'now {os.path.basename(default_table_path() or "none")})')
    g.add_argument('--remove', action='store_true',
                   help='Take the correction out again (back to the CRDS zeropoints)')
    ap.add_argument('--update-catalogs', action='store_true',
                    help="Then redo every roman-catalog catalog under the changed programs' "
                         'catalog/ folders from its state file (inputs, selection, settings)')
    ap.add_argument('--catalog-mode', choices=['rebuild', 'update'], default='rebuild',
                    help='--update-catalogs: rebuild (default; the --max-sources cap is '
                         're-evaluated on the corrected fluxes) or roman-catalog --update '
                         '(keeps its stored uJy cap: sources whose flux went down can drop out)')
    ap.add_argument('--catalog-args', default='', metavar='"ARGS"',
                    help='Extra roman-catalog options for --update-catalogs, e.g. "--no-gaia" '
                         '(the state file does not record it)')
    ap.add_argument('--dry-run', action='store_true', help='Report what would change; write nothing')
    ap.add_argument('--report', metavar='CSV', help='One row per exposure and SCA')
    ap.add_argument('--no-png', action='store_true', help='Do not re-draw {exp}_magnitudes.png')
    ap.add_argument('--quiet', action='store_true', help='Only the totals')
    return ap


@roman_cmdlog.logged('roman-zp-correct')
def main(argv=None):
    import roman_phot_rezp as rz
    args = build_parser().parse_args(argv)
    corr = None
    if not args.remove:
        try:
            corr = load(args.table)
        except (OSError, ValueError) as exc:
            _log(f'ERROR: {exc}')
            return 1
    exps = rz.find_exposures(args.paths)
    if not exps:
        _log('no exposure folders found')
        return 1
    _log(f'{len(exps)} exposure folder(s); '
         + ('removing the correction' if args.remove else f'table {corr.path}')
         + (' (dry run)' if args.dry_run else ''))
    report, totals, programs, blocked = [], Counter(), set(), []
    n_changed = 0
    for folder, label in exps:
        rec = _read_record(folder, label) or {}
        if rec.get('state') in ('in_progress', 'unreadable') \
                or rz._record_state(folder, label) == 'in_progress':
            blocked.append(folder)
            _log(f'SKIP {label}: an earlier roman-zp-correct / roman-phot-rezp run stopped '
                 'half-way (record in_progress); check the files, then delete the record')
            continue
        sol, _ = plan_exposure(folder, label, corr, remove=args.remove)
        totals.update(r['status'] for r in sol.values())
        report.extend(dict(r, folder=folder, exp_label=label) for r in sol.values())
        changed = _changes(sol)
        stats = ', '.join(f'{k} {v}' for k, v in
                          sorted(Counter(r['status'] for r in sol.values()).items()))
        if changed:
            d = [r['delta'] for r in changed.values()]
            msg = (f'{label}: {stats}; shift {min(d):+.4f} … {max(d):+.4f} mag on '
                   f'{sum(1 for x in d if x)} SCA(s)')
            n_changed += 1
            programs.add(_program_of(folder))
            if not args.dry_run:
                counts = apply_exposure(folder, label, sol, corr.path if corr else '',
                                        png=not args.no_png, remove=args.remove)
                msg += f'; {len(counts)} file(s) rewritten'
        else:
            msg = f'{label}: {stats}; nothing to change'
        if not args.quiet:
            _log(msg)
    if args.report:
        os.makedirs(os.path.dirname(os.path.abspath(args.report)), exist_ok=True)
        with open(args.report, 'w', newline='') as fh:
            w = csv.DictWriter(fh, REPORT_COLS, extrasaction='ignore')
            w.writeheader()
            w.writerows(report)
        _log(f'report -> {args.report}')
    _log('SCAs: ' + (', '.join(f'{k} {v}' for k, v in sorted(totals.items())) or 'none')
         + f'; exposures {"to change" if args.dry_run else "changed"}: {n_changed} of {len(exps)}')
    if totals.get('fallback'):
        _log('fallback SCAs (zp_ab 27.5) left alone: run roman-phot-rezp on them, then this again')
    cats = find_catalogs(programs)
    done = set()
    if cats and args.update_catalogs:
        import shlex
        for key, res in update_catalogs(cats, dry_run=args.dry_run, mode=args.catalog_mode,
                                        extra=shlex.split(args.catalog_args)).items():
            _log(f'catalog {key}: {res}')
            if res == 'ok' or res.startswith('would run'):
                done.add(os.path.dirname(key))
    elif cats:
        _log('catalogs made from the old zeropoints (--update-catalogs redoes them):')
        for d, name, _ in cats:
            _log(f'  {os.path.join(d, name)}')
            done.add(d)
    stale = [(d, c) for d, c in rz.downstream(programs)
             if d not in done]
    for d, c in stale:
        c.pop('roman-zp-correct', None)
    if stale:
        _log('other outputs made from the old magnitudes / zeropoints, re-run '
             '(no streaming except roman-catalog-force / roman-zoo-force):')
        for d, cmds in stale:
            _log(f'  {d}')
            for tool, cmd in sorted(cmds.items()):
                _log(f'      {cmd}')
    return 2 if blocked else 0


if __name__ == '__main__':
    sys.exit(main())
