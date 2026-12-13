#!/usr/bin/env python3
"""
roman_nea.py
------------
Noise-equivalent angle (NEA) of the fine guidance during a Roman exposure
(issue #187): the standard deviation of the WFI fine attitude control errors
WFIF_FAC_EPSILON / _DELTA / _ZETA (rad in the MAST Engineering DB, here mas)
over the exposure's start-to-end window. Epsilon and delta are the two tilt
axes (image motion across the focal plane), zeta the roll about the
boresight; zeta's NEA is ~10x the others.

The EDB is read with `roman_telem.MASTEngDBQuery` (public: no token needed;
one is sent when found, see roman_token). The EDB samples FAC at 5 Hz, only while guiding (nothing
between visits), and also returns the last sample before the window, so the
samples are trimmed to [start, end]. MAST's exposure start/end and the EDB
ObsTime are both UTC: 1043's guide-star acquisition transients end ~12 s
before each visit's first exposure.

Used by roman-phot (`--no-nea` skips): `nea_*_mas` columns in
`{exp}_summary.csv` (every SCA row) and `{exp}_metadata.csv`, the NEA on the
pitch/roll line of the focal-plane mosaic titles, `{exp}_nea.csv` (the
samples) and `{exp}_nea.png` (ε and δ in one panel, ζ in another).

CLI `roman-nea`:
    fill PATH ...   add the NEA to exposures roman-phot wrote before it had
                    it (summary + metadata columns, samples CSV, plot); times
                    from the metadata, else one MAST query per program.
    map ROOT        NEA vs pitch and roll over every exposure under an output
                    root: heat maps of the median NEA per pitch x roll cell,
                    one panel per axis, + a CSV of the exposures. `--split`
                    (issue #190) also draws one map per category: element
                    (imaging / grism / prism), date (before / from
                    2026-10-01, when filter guiding became available;
                    `--split-date`), filter, program, or crossings such as
                    element+date, on the total map's colour scale, + NEA
                    distributions per category.
"""

from __future__ import annotations

import argparse
import csv
import os
import shutil
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

import numpy as np

import roman_cmdlog

NEA_AXES = ('epsilon', 'delta', 'zeta')
NEA_MNEMONICS = {'epsilon': 'WFIF_FAC_EPSILON', 'delta': 'WFIF_FAC_DELTA',
                 'zeta': 'WFIF_FAC_ZETA'}
GREEK = {'epsilon': 'ε', 'delta': 'δ', 'zeta': 'ζ'}
RAD_TO_MAS = (180.0 / np.pi) * 3600.0 * 1000.0
# Columns roman-phot adds to the summary (every SCA row) and the metadata.
NEA_COLUMNS = tuple(f'nea_{a}_mas' for a in NEA_AXES) + ('nea_n_samples',)
SAMPLE_COLUMNS = ('time', 't_s') + tuple(f'{a}_mas' for a in NEA_AXES)
# `roman-nea map --split` categories (issue #190). Filter guiding became
# available on 2026-10-01 (UTC); before that date the guiding is different.
SPLIT_KEYS = ('element', 'date', 'filter', 'program')
DEFAULT_SPLITS = 'element,date,element+date'
FILTER_GUIDING_DATE = '2026-10-01'


def _log(msg):
    print(f'[roman_nea] {msg}', file=sys.stderr)


def _utc(t):
    """A time (ISO string, astropy Time, datetime) as a naive UTC pd.Timestamp.
    Strings are taken as UTC (MAST's exposure times are)."""
    import pandas as pd
    if hasattr(t, 'utc') and hasattr(t, 'isot'):
        t = t.utc.isot
    ts = pd.Timestamp(str(t).strip().replace(' ', 'T'))
    return ts.tz_convert('UTC').tz_localize(None) if ts.tzinfo else ts


# ---------------------------------------------------------------------------
# EDB query + statistics
# ---------------------------------------------------------------------------

def query_fac(start, end, *, api_token=None, verbose=False):
    """FAC samples between `start` and `end` (inclusive): a DataFrame indexed
    by ObsTime (naive UTC) with columns epsilon_mas, delta_mas, zeta_mas.
    Empty when the EDB has nothing there (no guiding) or every query failed
    (roman_telem retries 3 times, then returns nothing)."""
    import pandas as pd
    from roman_telem import MASTEngDBQuery
    t0, t1 = _utc(start), _utc(end)
    q = MASTEngDBQuery(api_token=api_token)
    # The EDB takes whole seconds: widen, then trim (it also sends the last
    # sample before the window).
    wide = q.query_multiple_mnemonics(
        list(NEA_MNEMONICS.values()), t0.floor('s'), t1.ceil('s') + pd.Timedelta(seconds=1),
        combine=True, verbose=verbose)
    cols = [f'{a}_mas' for a in NEA_AXES]
    if wide is None or wide.empty:
        empty = pd.DataFrame(columns=cols)
        empty.attrs['edb_errors'] = list(getattr(q, 'last_errors', []))
        return empty
    out = pd.DataFrame(index=pd.DatetimeIndex(wide.index, name='ObsTime'))
    for a in NEA_AXES:
        m = NEA_MNEMONICS[a]
        out[f'{a}_mas'] = (pd.to_numeric(wide[m], errors='coerce') * RAD_TO_MAS
                           if m in wide.columns else np.nan)
    out = out.sort_index()
    return out[(out.index >= t0) & (out.index <= t1)]


def nea_stats(samples):
    """{nea_<axis>_mas: std (ddof=1, as pandas) of that axis, nea_n_samples}.
    NaN for an axis with < 2 finite samples."""
    rec = {}
    n = 0
    for a in NEA_AXES:
        v = np.asarray(samples[f'{a}_mas'] if len(samples) else [], float)
        v = v[np.isfinite(v)]
        n = max(n, len(v))
        rec[f'nea_{a}_mas'] = float(np.std(v, ddof=1)) if len(v) >= 2 else float('nan')
    rec['nea_n_samples'] = int(n)
    return rec


def exposure_nea(start, end, *, api_token=None, quiet=False):
    """(stats, samples) for one exposure; (None, None) when it can't be
    computed (no times, pandas missing, EDB error) - with a warning,
    so roman-phot carries on."""
    if not start or not end:
        if not quiet:
            _log('WARNING: no exposure start/end time: NEA not computed')
        return None, None
    try:
        samples = query_fac(start, end, api_token=api_token)
    except Exception as exc:                   # noqa: BLE001 - optional product
        _log(f'WARNING: NEA not computed: {type(exc).__name__}: {exc}')
        return None, None
    stats = nea_stats(samples)
    if not quiet:
        errs = samples.attrs.get('edb_errors') if hasattr(samples, 'attrs') else None
        if stats['nea_n_samples'] < 2 and errs:
            _log(f'WARNING: the Engineering DB did not answer ({errs[0].split(" for url")[0]}): '
                 'NEA = NaN; try again later')
        elif stats['nea_n_samples'] < 2:
            _log(f'WARNING: no FAC telemetry between {start} and {end} '
                 f'(not guiding?): NEA = NaN')
        else:
            _log(f'{nea_text(stats)} ({stats["nea_n_samples"]} samples)')
    return stats, samples


def nea_text(stats, sep=' / '):
    """'NEA ε/δ/ζ: 11.3 / 9.2 / 343 mas' (None when there is no NEA)."""
    if not stats or not any(np.isfinite(stats.get(f'nea_{a}_mas', np.nan) or np.nan)
                            for a in NEA_AXES):
        return None

    def f(a):
        v = stats.get(f'nea_{a}_mas')
        v = np.nan if v is None or v == '' else float(v)
        return 'nan' if not np.isfinite(v) else (f'{v:.0f}' if v >= 100 else f'{v:.1f}')
    return f'NEA ε/δ/ζ: {sep.join(f(a) for a in NEA_AXES)} mas'


# ---------------------------------------------------------------------------
# Samples CSV + plot
# ---------------------------------------------------------------------------

def sample_arrays(samples, start):
    """Plain arrays for plot_nea / the CSV: t_s (s since `start`), <axis>_mas,
    and the ISO times."""
    t0 = _utc(start)
    if samples is None or len(samples) == 0:
        out = {'time': np.array([], dtype=object), 't_s': np.array([], float)}
        out.update({f'{a}_mas': np.array([], float) for a in NEA_AXES})
        return out
    idx = samples.index
    out = {'time': np.array([t.isoformat(timespec='milliseconds') for t in idx], dtype=object),
           't_s': np.asarray((idx - t0).total_seconds(), float)}
    for a in NEA_AXES:
        out[f'{a}_mas'] = np.asarray(samples[f'{a}_mas'], float)
    return out


def write_samples_csv(arrays, path):
    with open(path, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(SAMPLE_COLUMNS)
        for i in range(len(arrays['t_s'])):
            w.writerow([arrays['time'][i], f'{arrays["t_s"][i]:.3f}']
                       + [repr(float(arrays[f'{a}_mas'][i])) for a in NEA_AXES])


def read_samples_csv(path):
    with open(path, newline='') as f:
        rows = list(csv.DictReader(f))
    out = {'time': np.array([r['time'] for r in rows], dtype=object),
           't_s': np.array([float(r['t_s']) for r in rows])}
    for a in NEA_AXES:
        out[f'{a}_mas'] = np.array([float(r[f'{a}_mas']) for r in rows])
    return out


def plot_nea(arrays, out_path, *, title=None, stats=None, duration_s=None, quiet=False):
    """ε and δ against time since the exposure start in one panel, ζ (roll,
    ~10x larger) in a second; each line labelled with its NEA (std). Dark
    frame like roman-phot's other PNGs."""
    import matplotlib
    import matplotlib.pyplot as plt
    stats = stats or nea_stats(arrays)
    t = arrays['t_s']
    fg, bg = 'white', '#1a1a1a'
    colors = {'epsilon': '#4fc3f7', 'delta': '#ffb74d', 'zeta': '#e57373'}
    with matplotlib.rc_context({'font.family': 'serif',
                                'font.serif': ['Times New Roman', 'Times', 'DejaVu Serif']}):
        fig, axes = plt.subplots(2, 1, figsize=(10, 6), sharex=True, facecolor=bg)
        for ax, axes_names in zip(axes, (('epsilon', 'delta'), ('zeta',))):
            ax.set_facecolor(bg)
            for a in axes_names:
                v = arrays[f'{a}_mas']
                s = stats.get(f'nea_{a}_mas', np.nan)
                ax.plot(t, v, lw=0.7, color=colors[a],
                        label=f'{GREEK[a]} ({a})   NEA = {s:.3g} mas, mean {np.nanmean(v):.1f}'
                        if len(v) else a)
            ax.set_ylabel('ε, δ (tilt), mas' if len(axes_names) > 1 else 'ζ (roll), mas',
                          color=fg)
            ax.tick_params(colors=fg)
            for sp in ax.spines.values():
                sp.set_color('#666666')
            ax.grid(color='#333333', lw=0.5)
            if duration_s:
                ax.axvline(0, color='#777777', lw=0.6, ls='--')
                ax.axvline(duration_s, color='#777777', lw=0.6, ls='--')
            leg = ax.legend(loc='upper right', fontsize=8, facecolor=bg, edgecolor='#555555')
            for txt in leg.get_texts():
                txt.set_color(fg)
        axes[-1].set_xlabel('time since exposure start (s)', color=fg)
        head = title or 'Roman WFI'
        sub = (f'fine guidance attitude error (WFIF_FAC_*), '
               f'{stats.get("nea_n_samples", len(t))} samples')
        if not len(t):
            sub = 'no FAC telemetry during the exposure (not guiding?)'
        axes[0].set_title(f'{head}\n{sub}', color=fg, fontsize=11)
        fig.tight_layout()
        fig.savefig(out_path, dpi=150, facecolor=bg)
        plt.close(fig)
    if not quiet:
        _log(f'NEA plot -> {out_path}')


# ---------------------------------------------------------------------------
# CSV column update (summary / metadata) without touching other cells
# ---------------------------------------------------------------------------

def _fmt(v):
    if v is None:
        return ''
    if isinstance(v, (float, np.floating)):
        return '' if not np.isfinite(v) else repr(float(v))
    return str(v)


def _install(tmp, final):
    """A rename where it works, else a copy (Mountpoint-S3 can overwrite a
    file but not rename one)."""
    try:
        os.replace(tmp, final)
    except OSError:
        shutil.copyfile(tmp, final)
        os.remove(tmp)


def set_csv_columns(path, values, *, missing='nan'):
    """Set (add or replace) columns in every row of a small CSV, other cells
    byte-identical. `values` = {column: value}; NaN/None are written as
    `missing` ('nan' in the summary, as astropy writes it; '' in the
    metadata)."""
    with open(path, newline='') as f:
        rows = list(csv.reader(f))
    if not rows:
        return False
    header = rows[0]
    for k in values:
        if k not in header:
            header.append(k)
    idx = {k: header.index(k) for k in values}
    for row in rows[1:]:
        row += [''] * (len(header) - len(row))
        for k, v in values.items():
            s = _fmt(v)
            row[idx[k]] = missing if s == '' else s
    fd, tmp = tempfile.mkstemp(prefix='.nea-', suffix='.csv')
    with os.fdopen(fd, 'w', newline='') as f:
        csv.writer(f, lineterminator='\n').writerows(rows)
    _install(tmp, path)
    return True


def read_csv_rows(path):
    try:
        with open(path, newline='') as f:
            return list(csv.DictReader(f))
    except OSError:
        return []


# ---------------------------------------------------------------------------
# fill: exposures roman-phot wrote before it had the NEA
# ---------------------------------------------------------------------------

def find_exposures(paths):
    """[(label, folder)] under each path: an exposure folder, a program folder
    (exposures/ inside), or an output root of program folders."""
    import roman_catalog
    import roman_sky
    out = []
    for p in paths:
        dirs = roman_catalog._exposure_dirs([p])
        if not dirs and os.path.isdir(p):
            for _, prog_dir, _ in roman_sky.find_programs(p):
                dirs += roman_catalog._exposure_dirs([prog_dir])
        out += [(os.path.basename(d), d) for d in dirs]
    return sorted(set(out))


def query_mast_times(programs, workers=4):
    """{exp_label: (start, end)} from one MAST query per program: WFI01 only
    (one row per exposure), times as MAST gives them (UTC)."""
    import threading
    import roman_mast as rm
    local = threading.local()

    def one(prog):
        try:
            if getattr(local, 'missions', None) is None:
                local.missions = rm.connect()
            res = rm.list_data(program=int(prog), sca_only=True, detector='WFI01',
                               columns=['fileSetName', 'optical_element', 'exposure_start_time',
                                        'exposure_end_time', 'ra_v1', 'dec_v1', 'pa_v3'],
                               missions=local.missions)
        except Exception as exc:               # noqa: BLE001 - one program, keep going
            _log(f'MAST query for program {prog} failed: {exc}')
            return {}
        got = {}
        for e in res.exposures:
            label = f'{e.visit_id}_{int(e.exposure):04d}_{str(e.optical_element).lower()}'
            got[label] = dict(start=e.exposure_start_time, end=e.exposure_end_time,
                              ra_v1=e.ra_v1, dec_v1=e.dec_v1, pa_v3=e.pa_v3)
        _log(f'MAST: program {prog}: {len(got)} exposures')
        return got

    verbose, rm.VERBOSE = rm.VERBOSE, False
    out = {}
    try:
        with ThreadPoolExecutor(max(1, min(workers, len(programs)))) as ex:
            for got in ex.map(one, sorted(programs)):
                out.update(got)
    finally:
        rm.VERBOSE = verbose
    return out


def _program_of(label):
    return str(int(label[:5]))


def _has_nea(rows):
    return bool(rows) and all(
        k in rows[0] and rows[0][k] not in ('', 'nan') for k in NEA_COLUMNS[:3])


def fill_exposure(label, folder, times, *, overwrite=False, plot=True,
                  quiet=False):
    """Add the NEA to one roman-phot exposure folder. Returns a status string:
    'filled', 'nan' (no telemetry: columns set to NaN), 'done' (already
    there), 'no_times', 'error', 'no_summary'."""
    p = lambda name: os.path.join(folder, f'{label}_{name}')
    summary = read_csv_rows(p('summary.csv'))
    if not summary:
        return 'no_summary'
    if _has_nea(summary) and not overwrite:
        return 'done'
    meta = (read_csv_rows(p('metadata.csv')) or [{}])[0]
    # MAST's times (to the ms) when looked up, else the metadata's (to the s).
    times = times or {}
    start, end = times.get('start'), times.get('end')
    if not (start and end):
        start, end = meta.get('exp_start'), meta.get('exp_end')
    if not start or not end:
        return 'no_times'
    stats, samples = exposure_nea(start, end, quiet=True)
    if stats is None:
        return 'error'
    arrays = sample_arrays(samples, start)
    write_samples_csv(arrays, p('nea.csv'))
    if plot:
        dur = (_utc(end) - _utc(start)).total_seconds()
        plot_nea(arrays, p('nea.png'), title=label, stats=stats, duration_s=dur, quiet=True)
    set_csv_columns(p('summary.csv'), stats, missing='nan')
    if os.path.exists(p('metadata.csv')):
        extra = {'exp_end': str(_utc(end).isoformat()).split('.')[0]}
        if times and not meta.get('pa_v3_deg') and times.get('pa_v3') is not None:
            extra['pa_v3_deg'] = times['pa_v3']
        set_csv_columns(p('metadata.csv'), {**extra, **stats}, missing='')
    if not quiet:
        _log(f'{label}: {nea_text(stats) or "no FAC telemetry"}')
    return 'filled' if stats['nea_n_samples'] >= 2 else 'nan'


def run_fill(args):
    exps = find_exposures(args.paths)
    if args.programs:
        want = {p.strip().lstrip('0') for p in args.programs.split(',')}
        exps = [(l, d) for l, d in exps if _program_of(l) in want]
    if not exps:
        _log('no roman-phot exposure folders found')
        return 1
    todo = []
    for label, d in exps:
        rows = read_csv_rows(os.path.join(d, f'{label}_summary.csv'))
        if rows and (args.overwrite or not _has_nea(rows)):
            todo.append((label, d))
    _log(f'{len(exps)} exposure folder(s), {len(todo)} without the NEA'
         + (' (--overwrite: all)' if args.overwrite else ''))
    if not todo:
        return 0
    times = {}
    if not args.no_mast:
        need = set()
        for label, d in todo:
            meta = (read_csv_rows(os.path.join(d, f'{label}_metadata.csv')) or [{}])[0]
            if not meta.get('exp_end') or not meta.get('pa_v3_deg'):
                need.add(_program_of(label))
        if need:
            times = query_mast_times(need, workers=args.workers)
    counts = {}

    def one(job):
        label, d = job
        try:
            return fill_exposure(label, d, times.get(label), overwrite=args.overwrite,
                                 plot=not args.no_plot, quiet=args.quiet)
        except Exception as exc:               # noqa: BLE001 - one exposure, keep going
            _log(f'{label}: failed: {type(exc).__name__}: {exc}')
            return 'error'
    with ThreadPoolExecutor(max(1, args.workers)) as ex:
        for st in ex.map(one, todo):
            counts[st] = counts.get(st, 0) + 1
    _log('done: ' + ', '.join(f'{k} {v}' for k, v in sorted(counts.items())))
    if counts.get('no_times'):
        _log(f'{counts["no_times"]} exposure(s) without a start/end time (no metadata '
             f'exp_end and not found in MAST)')
    return 0 if not counts.get('error') else 2


# ---------------------------------------------------------------------------
# map: NEA vs pitch and roll over every exposure
# ---------------------------------------------------------------------------

def _float(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return np.nan
    return v


def collect(paths, programs=None, fill_pitch_roll=True):
    """One record per exposure with the NEA in its metadata (else summary):
    program, exp_label, filter, exp_start, pitch/roll, nea_*. Pitch/roll
    missing from the metadata are computed with roman_attitude
    (roman_sky.fill_pitch_roll; needs V1 + PA_V3)."""
    import roman_sky
    exps = find_exposures(paths)
    if programs:
        want = {p.strip().lstrip('0') for p in programs.split(',')}
        exps = [(l, d) for l, d in exps if _program_of(l) in want]

    def one(job):
        label, d = job
        meta = (read_csv_rows(os.path.join(d, f'{label}_metadata.csv')) or [{}])[0]
        src = meta
        if not all(meta.get(k) not in (None, '') for k in NEA_COLUMNS[:3]):
            summ = read_csv_rows(os.path.join(d, f'{label}_summary.csv'))
            src = summ[0] if summ else {}
        rec = dict(program=_program_of(label), exp_label=label,
                   filter=label.rsplit('_', 1)[-1].upper(),
                   exp_start=meta.get('exp_start', ''),
                   ra_v1=_float(meta.get('ra_deg')), dec_v1=_float(meta.get('dec_deg')),
                   pa_v3=_float(meta.get('pa_v3_deg')),
                   pitch_deg=_float(meta.get('pitch_deg')), roll_deg=_float(meta.get('roll_deg')),
                   pitch_roll_from='metadata' if meta.get('pitch_deg') else '')
        for k in NEA_COLUMNS:
            rec[k] = _float(src.get(k))
        return rec
    with ThreadPoolExecutor(8) as ex:
        rows = list(ex.map(one, exps))
    if fill_pitch_roll:
        # ~0.2 s per exposure (one JPL Horizons query): only where there is an NEA.
        roman_sky.fill_pitch_roll([r for r in rows if np.isfinite(r['nea_epsilon_mas'])])
    return rows


# ---------------------------------------------------------------------------
# map --split: categories of exposures (issue #190)
# ---------------------------------------------------------------------------

ELEMENT_ORDER = ('imaging', 'grism', 'prism')


def element_of(filt):
    """'imaging' (F062 ... F213), 'grism' or 'prism' from the label's filter."""
    f = str(filt or '').strip().upper()
    if f in ('GRISM', 'PRISM'):
        return f.lower()
    return 'imaging' if f.startswith('F') else (f.lower() or 'unknown')


def _time(t):
    """An ISO time string (UTC) as datetime64[s]; NaT when empty/unreadable."""
    t = str(t or '').strip().replace(' ', 'T').rstrip('Z')
    try:
        return np.datetime64(t).astype('datetime64[s]') if t else np.datetime64('NaT', 's')
    except ValueError:
        return np.datetime64('NaT', 's')


def parse_split_dates(text):
    """'2026-10-01[,2026-10-15T12:00,...]' -> sorted datetime64[s] bounds (UTC)."""
    out = []
    for t in str(text or '').split(','):
        if t.strip():
            d = _time(t)
            if np.isnat(d):
                raise ValueError(f'--split-date: cannot read {t.strip()!r}')
            out.append(d)
    return sorted(set(out))


def _date_label(d):
    s = str(d)
    return s[:10] if s.endswith('T00:00:00') else s.replace(':', '')


def period_of(start, dates):
    """(index, label) of the period an exposure start falls in between the
    `dates` bounds: 'before_D1', 'D1_to_D2', ..., 'from_Dn' (a start on a
    bound goes to the later period); no start -> 'no_date' (last)."""
    t = _time(start)
    if np.isnat(t):
        return len(dates) + 1, 'no_date'
    if not dates:
        return 0, 'all'
    i = int(np.searchsorted(np.array(dates), t, side='right'))
    lab = [_date_label(d) for d in dates]
    if i == 0:
        return 0, f'before_{lab[0]}'
    if i == len(dates):
        return i, f'from_{lab[-1]}'
    return i, f'{lab[i - 1]}_to_{lab[i]}'


def add_categories(rows, dates):
    """Puts `element` and `period` on every record (in place)."""
    for r in rows:
        r['element'] = element_of(r.get('filter'))
        r['_period_i'], r['period'] = period_of(r.get('exp_start'), dates)
    return rows


def parse_splits(text):
    """'element,date,element+date' -> [('element',), ('date',),
    ('element', 'date')]; 'none' or '' -> []."""
    out = []
    for spec in str(text or '').split(','):
        spec = spec.strip().lower()
        if not spec or spec == 'none':
            continue
        keys = tuple(k.strip() for k in spec.split('+'))
        bad = [k for k in keys if k not in SPLIT_KEYS]
        if bad:
            raise ValueError(f'--split: unknown {", ".join(bad)} (use '
                             f'{", ".join(SPLIT_KEYS)}, joined with + to cross them)')
        if keys not in out:
            out.append(keys)
    return out


def _cat_value(r, key):
    return {'element': r.get('element'), 'date': r.get('period'),
            'filter': str(r.get('filter', '')).lower(),
            'program': f'{int(r["program"]):05d}'}[key]


def _cat_rank(r, key):
    if key == 'element':
        e = r.get('element')
        return (ELEMENT_ORDER.index(e) if e in ELEMENT_ORDER else len(ELEMENT_ORDER), e)
    if key == 'date':
        return (r.get('_period_i', 0), '')
    if key == 'program':
        return (int(r['program']), '')
    f = str(r.get('filter', '')).upper()
    return (0 if f.startswith('F') else 1, f)


def split_name(keys):
    return '_'.join(keys)


def split_rows(rows, keys):
    """{category: rows} for one split (a tuple of SPLIT_KEYS), in display
    order; category = the values joined by '_' ('imaging_from_2026-10-01')."""
    groups = {}
    for r in rows:
        groups.setdefault('_'.join(_cat_value(r, k) for k in keys), []).append(r)
    return dict(sorted(groups.items(),
                       key=lambda kv: tuple(_cat_rank(kv[1][0], k) for k in keys)))


def category_label(r, keys):
    """'imaging, from 2026-10-01' for titles and legends."""
    return ', '.join(_cat_value(r, k).replace('_', ' ') for k in keys)


def nea_quantiles(rows):
    """{axis: (n, median, p10, p90, max)} over the exposures with an NEA."""
    out = {}
    for a in NEA_AXES:
        v = np.array([r[f'nea_{a}_mas'] for r in rows], dtype=float)
        v = v[np.isfinite(v)]
        out[a] = ((len(v), *np.percentile(v, [50, 10, 90]), v.max()) if len(v)
                  else (0, np.nan, np.nan, np.nan, np.nan))
    return out


def plot_categories(splits, total, out_path, *, title=None, quiet=False):
    """Cumulative distributions of the NEA per category: one row per split,
    one column per axis (ε, δ, ζ), all exposures with an NEA (with or
    without pitch/roll), log x shared down each column, all exposures dashed
    grey. `splits` = [(keys, {category: rows})]."""
    import matplotlib
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter
    fg, bg = 'white', '#1a1a1a'
    xlim = {}
    for a in NEA_AXES:
        v = np.array([r[f'nea_{a}_mas'] for r in total], dtype=float)
        v = v[np.isfinite(v) & (v > 0)]
        xlim[a] = ((np.percentile(v, 0.5) / 1.5, np.percentile(v, 99.5) * 1.5)
                   if len(v) else (1.0, 10.0))

    def cdf(ax, rows, **kw):
        v = np.array([r[f'nea_{a}_mas'] for r in rows], dtype=float)
        v = np.sort(v[np.isfinite(v) & (v > 0)])
        if len(v):
            ax.step(np.r_[v[0], v], np.r_[0, np.arange(1, len(v) + 1) / len(v)],
                    where='post', **kw)
        return len(v)

    with matplotlib.rc_context({'font.family': 'serif',
                                'font.serif': ['Times New Roman', 'Times', 'DejaVu Serif']}):
        fig, axes = plt.subplots(len(splits), 3, figsize=(16, 3.4 * len(splits) + 0.8),
                                 facecolor=bg, squeeze=False)
        for row, (keys, groups) in zip(axes, splits):
            cmap = plt.get_cmap('tab10' if len(groups) <= 10 else 'tab20')
            for ax, a in zip(row, NEA_AXES):
                ax.set_facecolor(bg)
                cdf(ax, total, color='#999999', ls='--', lw=1.0, label='all')
                for k, (cat, rows) in enumerate(groups.items()):
                    q = nea_quantiles(rows)[a]
                    if not q[0]:
                        continue
                    cdf(ax, rows, color=cmap(k % cmap.N), lw=1.3,
                        label=f'{category_label(rows[0], keys)} ({q[0]}, {q[1]:.3g})')
                ax.set_xscale('log')
                ax.set_xlim(*xlim[a])
                ax.set_ylim(0, 1.02)
                ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f'{x:g}'))
                ax.set_xlabel(f'NEA {GREEK[a]} ({a}), mas', color=fg)
                ax.set_ylabel('fraction of exposures', color=fg)
                ax.set_title(f'by {" + ".join(keys)}: {GREEK[a]} ({a})', color=fg, fontsize=10)
                ax.grid(color='#444444', lw=0.5)
                ax.tick_params(colors=fg)
                for sp in ax.spines.values():
                    sp.set_color('#666666')
                leg = ax.legend(fontsize=6 if len(groups) > 6 else 7, loc='lower right',
                                facecolor=bg, edgecolor='#666666', title='(exposures, median)',
                                title_fontsize=6)
                for t in leg.get_texts():
                    t.set_color(fg)
                leg.get_title().set_color(fg)
        # Title after the layout, in a fixed 0.6 in band (tight_layout's own
        # suptitle room depends on the number of rows).
        h = fig.get_figheight()
        fig.tight_layout(rect=(0, 0, 1, 1 - 0.6 / h))
        fig.suptitle(f'{title or "Roman WFI fine guidance NEA by category"}\n'
                     f'cumulative fraction of exposures with an NEA (with or without '
                     f'pitch/roll); dashed = all {len(total)}', color=fg, fontsize=11,
                     y=1 - 0.08 / h, va='top')
        fig.savefig(out_path, dpi=150, facecolor=bg)
        plt.close(fig)
    if not quiet:
        _log(f'NEA distributions -> {out_path}')


def color_limits(rows):
    """Log colour limits per axis: 2-98th percentile of the exposures' NEA
    (> 0). Badly guided exposures (1031 on 2026-09-23: zeta 1e5 mas) would
    wash out the rest with the full range."""
    lim = {}
    for a in NEA_AXES:
        v = np.array([r[f'nea_{a}_mas'] for r in rows], dtype=float)
        pos = v[np.isfinite(v) & (v > 0)]
        vmin, vmax = (np.percentile(pos, 2), np.percentile(pos, 98)) if len(pos) else (1.0, 10.0)
        if not vmax > vmin:
            vmin, vmax = vmin * 0.9 + 1e-3, vmin * 1.1 + 1e-2
        lim[a] = (float(vmin), float(vmax))
    return lim


def _with_pitch_roll(rows):
    return [r for r in rows if np.isfinite(r['pitch_deg']) and np.isfinite(r['roll_deg'])]


def map_ranges(rows):
    """Pitch and roll extent of a map: the field of regard, grown to whole
    degrees around any exposure outside it."""
    good = _with_pitch_roll(rows)
    pitch = np.array([r['pitch_deg'] for r in good])
    roll = np.array([r['roll_deg'] for r in good])
    return ((min(-36.0, np.floor(pitch.min() if len(good) else -36)),
             max(36.0, np.ceil(pitch.max() if len(good) else 36))),
            (min(-15.0, np.floor(roll.min() if len(good) else -15)),
             max(15.0, np.ceil(roll.max() if len(good) else 15))))


def plot_map(rows, out_path, *, bin_deg=2.0, stat='median', min_n=1, title=None,
             pitch_range=None, roll_range=None, limits=None, quiet=False):
    """Heat maps of the NEA per pitch x roll cell (`bin_deg`), one panel per
    axis (ε, δ, ζ), colour = `stat` (median/mean/max) of the exposures in the
    cell, text = count. Cells with < `min_n` exposures are left empty. The
    field of regard (|pitch| <= 36, |roll| <= 15) is outlined. Log colour
    scale over the 2-98th percentile of the exposures (`color_limits`), or
    `limits` {axis: (vmin, vmax)} so category maps share the total's. Returns
    (pitch edges, roll edges, [(axis, cell values, counts)])."""
    import matplotlib
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    from matplotlib.ticker import FuncFormatter
    good = _with_pitch_roll(rows)
    pitch = np.array([r['pitch_deg'] for r in good])
    roll = np.array([r['roll_deg'] for r in good])
    auto_p, auto_r = map_ranges(good)
    lo_p, hi_p = pitch_range or auto_p
    lo_r, hi_r = roll_range or auto_r
    pe = np.arange(np.floor(lo_p / bin_deg) * bin_deg, hi_p + bin_deg, bin_deg)
    re_ = np.arange(np.floor(lo_r / bin_deg) * bin_deg, hi_r + bin_deg, bin_deg)
    fn = {'median': np.median, 'mean': np.mean, 'max': np.max}[stat]
    lim = None if limits else color_limits(good)
    fg, bg = 'white', '#1a1a1a'
    grids = []
    with matplotlib.rc_context({'font.family': 'serif',
                                'font.serif': ['Times New Roman', 'Times', 'DejaVu Serif']}):
        fig, axes = plt.subplots(1, 3, figsize=(16, 5.2), facecolor=bg)
        for ax, a in zip(axes, NEA_AXES):
            v = np.array([r[f'nea_{a}_mas'] for r in good])
            ok = np.isfinite(v)
            ip = np.digitize(pitch[ok], pe) - 1
            ir = np.digitize(roll[ok], re_) - 1
            img = np.full((len(re_) - 1, len(pe) - 1), np.nan)
            cnt = np.zeros_like(img, dtype=int)
            for i, j, x in zip(ir, ip, v[ok]):
                if 0 <= i < img.shape[0] and 0 <= j < img.shape[1]:
                    cnt[i, j] += 1
            for i, j in zip(*np.nonzero(cnt >= min_n)):
                img[i, j] = fn(v[ok][(ir == i) & (ip == j)])
            grids.append((a, img, cnt))
            ax.set_facecolor(bg)
            vmin, vmax = (limits or lim)[a]
            m = ax.pcolormesh(pe, re_, np.ma.masked_invalid(np.where(img > 0, img, np.nan)),
                              cmap='magma', norm=LogNorm(vmin=vmin, vmax=vmax),
                              shading='flat')
            if img.size <= 2000:
                for i, j in zip(*np.nonzero(cnt >= min_n)):
                    ax.text(0.5 * (pe[j] + pe[j + 1]), 0.5 * (re_[i] + re_[i + 1]),
                            str(cnt[i, j]), ha='center', va='center', fontsize=5,
                            color='#bbbbbb')
            ax.plot([-36, 36, 36, -36, -36], [-15, -15, 15, 15, -15], color='#4fc3f7',
                    lw=0.8, ls='--')
            cb = fig.colorbar(m, ax=ax, fraction=0.05, pad=0.02)
            cb.set_label(f'{stat} NEA {GREEK[a]} ({a}), mas', color=fg)
            plain = FuncFormatter(lambda x, _: f'{x:g}')
            cb.ax.yaxis.set_major_formatter(plain)
            cb.ax.yaxis.set_minor_formatter(plain)
            cb.ax.tick_params(which='minor', labelsize=6)
            cb.ax.yaxis.set_tick_params(color=fg)
            plt.setp(cb.ax.yaxis.get_ticklabels(), color=fg)
            n_ok = int(ok.sum())
            med = np.median(v[ok]) if n_ok else np.nan
            ax.set_title(f'{GREEK[a]} ({a}): {n_ok} exposures, median {med:.3g} mas',
                         color=fg, fontsize=10)
            ax.set_xlabel('pitch (°) = Sun angle − 90°', color=fg)
            ax.set_ylabel('roll (°)', color=fg)
            ax.set_xlim(pe[0], pe[-1])
            ax.set_ylim(re_[0], re_[-1])
            ax.tick_params(colors=fg)
            for sp in ax.spines.values():
                sp.set_color('#666666')
        n_all = len(rows)
        sub = (f'{len(good)} of {n_all} exposures with pitch/roll, {bin_deg:g}° cells, '
               f'numbers = exposures per cell; dashed = field of regard'
               + ('; colour scale of all exposures' if limits else ''))
        fig.suptitle(f'{title or "Roman WFI fine guidance NEA vs pitch and roll"}\n{sub}',
                     color=fg, fontsize=11)
        fig.tight_layout()
        fig.savefig(out_path, dpi=150, facecolor=bg)
        plt.close(fig)
    if not quiet:
        _log(f'NEA map -> {out_path}')
    return pe, re_, grids


def write_rows_csv(rows, path, columns):
    with open(path, 'w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(columns)
        for r in rows:
            w.writerow([_fmt(r.get(c)) for c in columns])


def run_map(args):
    try:
        dates = parse_split_dates(args.split_date)
        splits = parse_splits(args.split)
    except ValueError as e:
        _log(str(e))
        return 2
    rows = collect(args.paths, args.programs, fill_pitch_roll=not args.no_pitch_roll)
    if not rows:
        _log('no roman-phot exposure folders found')
        return 1
    add_categories(rows, dates)
    have_nea = [r for r in rows if np.isfinite(r['nea_epsilon_mas'])]
    have_pr = _with_pitch_roll(have_nea)
    _log(f'{len(rows)} exposures, {len(have_nea)} with the NEA, {len(have_pr)} of those '
         f'with pitch/roll')
    if len(have_nea) < len(rows):
        _log(f'{len(rows) - len(have_nea)} exposure(s) without the NEA: run '
             f'`roman-nea fill` on them first')
    if len(have_pr) < len(have_nea):
        _log(f'{len(have_nea) - len(have_pr)} exposure(s) without pitch/roll (no '
             f'pitch_deg/roll_deg in the metadata and no V1/PA_V3/start time, '
             f'--no-pitch-roll, or MAST\'s placeholder pointing): left out')
    out_dir = args.out_dir or os.path.join(os.path.normpath(args.paths[0]), 'analysis', 'nea')
    os.makedirs(out_dir, exist_ok=True)
    cols = ['program', 'exp_label', 'filter', 'exp_start', 'pitch_deg', 'roll_deg',
            'pitch_roll_from', 'pa_v3', *NEA_COLUMNS, 'element', 'period']
    write_rows_csv(rows, os.path.join(out_dir, 'nea_exposures.csv'), cols)
    _log(f'exposures -> {os.path.join(out_dir, "nea_exposures.csv")}')
    if not have_pr:
        _log('nothing to map')
        return 1
    pe, re_, grids = plot_map(have_nea, os.path.join(out_dir, f'nea_pitch_roll_{args.stat}.png'),
                              bin_deg=args.bin_deg, stat=args.stat, min_n=args.min_n,
                              title=args.title)
    # The cells as a table too.
    with open(os.path.join(out_dir, f'nea_pitch_roll_{args.stat}.csv'), 'w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(['axis', 'pitch_lo', 'pitch_hi', 'roll_lo', 'roll_hi', 'n', f'{args.stat}_mas'])
        _cell_rows(w, pe, re_, grids)
    if splits:
        run_splits(args, rows, have_nea, splits, out_dir)
    return 0


def _cell_rows(w, pe, re_, grids, lead=()):
    for a, img, cnt in grids:
        for i, j in zip(*np.nonzero(cnt)):
            w.writerow([*lead, a, _fmt(pe[j]), _fmt(pe[j + 1]), _fmt(re_[i]), _fmt(re_[i + 1]),
                        int(cnt[i, j]), _fmt(img[i, j])])


def run_splits(args, rows, have_nea, splits, out_dir):
    """`map --split` (issue #190): per split, one map per category on the
    total map's pitch/roll grid and colour scale (`by_<split>/`), the cells
    of all of them in one CSV; then `nea_categories.csv` (counts + NEA
    quantiles per category) and `nea_categories.png` (distributions)."""
    limits = color_limits(_with_pitch_roll(have_nea))
    p_range, r_range = map_ranges(have_nea)
    base = args.title or 'Roman WFI fine guidance NEA vs pitch and roll'
    summary, groups_all = [], []
    q = nea_quantiles(rows)
    summary.append(['all', 'all', len(rows), q['epsilon'][0], len(_with_pitch_roll(have_nea)),
                    *[x for a in NEA_AXES for x in q[a][1:]]])
    for keys in splits:
        name = split_name(keys)
        sub = os.path.join(out_dir, f'by_{name}')
        os.makedirs(sub, exist_ok=True)
        groups = split_rows(rows, keys)
        groups_all.append((keys, groups))
        with open(os.path.join(sub, f'nea_pitch_roll_{args.stat}.csv'), 'w', newline='') as f:
            w = csv.writer(f, lineterminator='\n')
            w.writerow(['category', 'axis', 'pitch_lo', 'pitch_hi', 'roll_lo', 'roll_hi', 'n',
                        f'{args.stat}_mas'])
            for cat, grows in groups.items():
                nea = [r for r in grows if np.isfinite(r['nea_epsilon_mas'])]
                n_pr = len(_with_pitch_roll(nea))
                q = nea_quantiles(grows)
                summary.append([name, cat, len(grows), q['epsilon'][0], n_pr,
                                *[x for a in NEA_AXES for x in q[a][1:]]])
                label = category_label(grows[0], keys)
                if not n_pr:
                    _log(f'by {name}: {label}: {len(grows)} exposure(s), none with the NEA and '
                         f'pitch/roll: no map')
                    continue
                pe, re_, grids = plot_map(
                    nea, os.path.join(sub, f'nea_pitch_roll_{args.stat}_{cat}.png'),
                    bin_deg=args.bin_deg, stat=args.stat, min_n=args.min_n,
                    title=f'{base}: {label}', pitch_range=p_range, roll_range=r_range,
                    limits=limits, quiet=True)
                _cell_rows(w, pe, re_, grids, lead=(cat,))
                _log(f'by {name}: {label}: {n_pr} of {len(grows)} exposures mapped')
        _log(f'by {name}: {len(groups)} categories -> {sub}')
    path = os.path.join(out_dir, 'nea_categories.csv')
    with open(path, 'w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(['split', 'category', 'n_exposures', 'n_nea', 'n_pitch_roll',
                    *[f'{a}_{s}_mas' for a in NEA_AXES for s in ('median', 'p10', 'p90', 'max')]])
        for r in summary:
            w.writerow([_fmt(x) for x in r])
    _log(f'categories -> {path}')
    plot_categories(groups_all, have_nea, os.path.join(out_dir, 'nea_categories.png'))


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

_EPILOG = """\
examples:
  # Add the NEA to every exposure under an output root (summary + metadata
  # columns, {exp}_nea.csv, {exp}_nea.png); already-filled ones are skipped
  roman-nea fill $ROMAN_PHOT_OUTPUT_ROOT
  roman-nea fill $ROMAN_PHOT_OUTPUT_ROOT/01043 --workers 8
  # NEA vs pitch and roll over all exposures -> ROOT/analysis/nea/
  roman-nea map $ROMAN_PHOT_OUTPUT_ROOT
  roman-nea map $ROMAN_PHOT_OUTPUT_ROOT --bin-deg 4 --stat max
  # + maps per filter and per program; date periods split at two dates
  roman-nea map $ROMAN_PHOT_OUTPUT_ROOT --split element,date,element+date,filter,program
  roman-nea map $ROMAN_PHOT_OUTPUT_ROOT --split date --split-date 2026-09-20,2026-10-01
  # total map only (as before issue #190)
  roman-nea map $ROMAN_PHOT_OUTPUT_ROOT --split none
"""


def _build_parser():
    ap = argparse.ArgumentParser(
        prog='roman-nea', description=__doc__.split('\n\n')[0].strip(),
        epilog=_EPILOG, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    f = sub.add_parser('fill', help='add the NEA to existing roman-phot exposure folders')
    f.add_argument('paths', nargs='+', metavar='PATH',
                   help='output root, program folder or exposure folder(s)')
    f.add_argument('--programs', help='comma-separated programs (under a root)')
    f.add_argument('--overwrite', action='store_true', help='recompute exposures that have it')
    f.add_argument('--no-plot', action='store_true', help='no {exp}_nea.png')
    f.add_argument('--no-mast', action='store_true',
                   help='times from the metadata only (exp_start + exp_end); without '
                        'exp_end the exposure is skipped')
    f.add_argument('--workers', type=int, default=4,
                   help='threads for the EDB queries (default 4)')
    f.add_argument('-q', '--quiet', action='store_true')
    m = sub.add_parser('map', help='heat map of the NEA vs pitch and roll')
    m.add_argument('paths', nargs='+', metavar='PATH',
                   help='output root, program folder or exposure folder(s)')
    m.add_argument('--programs', help='comma-separated programs (under a root)')
    m.add_argument('--bin-deg', type=float, default=2.0, help='cell size (default 2 deg)')
    m.add_argument('--stat', choices=['median', 'mean', 'max'], default='median',
                   help='NEA statistic per cell (default median)')
    m.add_argument('--min-n', type=int, default=1, help='fewest exposures per cell (default 1)')
    m.add_argument('--no-pitch-roll', '--no-opup', dest='no_pitch_roll', action='store_true',
                   help='do not compute pitch/roll missing from the metadata (roman_attitude; '
                        '--no-opup is the old name)')
    m.add_argument('--split', default=DEFAULT_SPLITS, metavar='SPLITS',
                   help='also one map per category, comma-separated splits from '
                        f'{", ".join(SPLIT_KEYS)} (element = imaging/grism/prism, date = '
                        'periods between --split-date), "+" crosses two (element+date); '
                        f'"none" = the total map only (default {DEFAULT_SPLITS})')
    m.add_argument('--split-date', default=FILTER_GUIDING_DATE, metavar='DATES',
                   help='comma-separated UTC dates/times bounding the date periods '
                        f'(default {FILTER_GUIDING_DATE}: filter guiding available)')
    m.add_argument('--title', help='figure title')
    m.add_argument('--out-dir', help='default: <first PATH>/analysis/nea')
    return ap


@roman_cmdlog.logged('roman-nea')
def main(argv=None):
    args = _build_parser().parse_args(argv)
    return run_fill(args) if args.cmd == 'fill' else run_map(args)


if __name__ == '__main__':
    sys.exit(main())
