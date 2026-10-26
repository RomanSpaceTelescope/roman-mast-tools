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

The EDB is read with `roman_telem.MASTEngDBQuery` (same token as MAST,
`MAST_API_TOKEN`). The EDB samples FAC at 5 Hz, only while guiding (nothing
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
                    one panel per axis, + a CSV of the exposures.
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

def query_fac(start, end, *, api_token=None, server='mast', verbose=False):
    """FAC samples between `start` and `end` (inclusive): a DataFrame indexed
    by ObsTime (naive UTC) with columns epsilon_mas, delta_mas, zeta_mas.
    Empty when the EDB has nothing there (no guiding) or every query failed
    (roman_telem retries 3 times, then returns nothing)."""
    import pandas as pd
    from roman_telem import MASTEngDBQuery
    t0, t1 = _utc(start), _utc(end)
    q = MASTEngDBQuery(api_token=api_token, server=server)
    # The EDB takes whole seconds: widen, then trim (it also sends the last
    # sample before the window).
    wide = q.query_multiple_mnemonics(
        list(NEA_MNEMONICS.values()), t0.floor('s'), t1.ceil('s') + pd.Timedelta(seconds=1),
        combine=True, verbose=verbose)
    cols = [f'{a}_mas' for a in NEA_AXES]
    if wide is None or wide.empty:
        return pd.DataFrame(columns=cols)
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


def exposure_nea(start, end, *, api_token=None, server='mast', quiet=False):
    """(stats, samples) for one exposure; (None, None) when it can't be
    computed (no times, no token, pandas missing, EDB error) - with a warning,
    so roman-phot carries on."""
    if not start or not end:
        if not quiet:
            _log('WARNING: no exposure start/end time: NEA not computed')
        return None, None
    try:
        samples = query_fac(start, end, api_token=api_token, server=server)
    except Exception as exc:                   # noqa: BLE001 - optional product
        _log(f'WARNING: NEA not computed: {type(exc).__name__}: {exc}')
        return None, None
    stats = nea_stats(samples)
    if not quiet:
        if stats['nea_n_samples'] < 2:
            _log(f'WARNING: no FAC telemetry between {start} and {end} '
                 f'(not guiding?): NEA = NaN')
        else:
            _log(f'NEA {nea_text(stats)} ({stats["nea_n_samples"]} samples)')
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

    if not rm.get_token():
        raise RuntimeError('no MAST token (set MAST_API_TOKEN)')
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


def fill_exposure(label, folder, times, *, overwrite=False, plot=True, server='mast',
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
    stats, samples = exposure_nea(start, end, server=server, quiet=True)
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
                                 plot=not args.no_plot, server=args.server, quiet=args.quiet)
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
    missing from the metadata are computed with roman_opup_tools when
    installed (roman_sky.fill_pitch_roll; needs V1 + PA_V3)."""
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
        # opup takes ~0.2 s per exposure: only where there is an NEA to place.
        roman_sky.fill_pitch_roll([r for r in rows if np.isfinite(r['nea_epsilon_mas'])])
    return rows


def plot_map(rows, out_path, *, bin_deg=2.0, stat='median', min_n=1, title=None,
             pitch_range=None, roll_range=None, quiet=False):
    """Heat maps of the NEA per pitch x roll cell (`bin_deg`), one panel per
    axis (ε, δ, ζ), colour = `stat` (median/mean/max) of the exposures in the
    cell, text = count. Cells with < `min_n` exposures are left empty. The
    field of regard (|pitch| <= 36, |roll| <= 15) is outlined. Log colour
    scale over the 2-98th percentile of the exposures: badly guided ones
    (1031 on 2026-09-23: zeta 1e5 mas) would wash out the rest. Returns
    (pitch edges, roll edges, [(axis, cell values, counts)])."""
    import matplotlib
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    from matplotlib.ticker import FuncFormatter
    good = [r for r in rows if np.isfinite(r['pitch_deg']) and np.isfinite(r['roll_deg'])]
    pitch = np.array([r['pitch_deg'] for r in good])
    roll = np.array([r['roll_deg'] for r in good])
    lo_p, hi_p = pitch_range or (min(-36.0, np.floor(pitch.min() if len(good) else -36)),
                                 max(36.0, np.ceil(pitch.max() if len(good) else 36)))
    lo_r, hi_r = roll_range or (min(-15.0, np.floor(roll.min() if len(good) else -15)),
                                max(15.0, np.ceil(roll.max() if len(good) else 15)))
    pe = np.arange(np.floor(lo_p / bin_deg) * bin_deg, hi_p + bin_deg, bin_deg)
    re_ = np.arange(np.floor(lo_r / bin_deg) * bin_deg, hi_r + bin_deg, bin_deg)
    fn = {'median': np.median, 'mean': np.mean, 'max': np.max}[stat]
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
            pos = v[ok][v[ok] > 0]
            vmin, vmax = ((np.percentile(pos, 2), np.percentile(pos, 98))
                          if len(pos) else (1.0, 10.0))
            if not vmax > vmin:
                vmin, vmax = vmin * 0.9 + 1e-3, vmin * 1.1 + 1e-2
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
               f'numbers = exposures per cell; dashed = field of regard')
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
    rows = collect(args.paths, args.programs, fill_pitch_roll=not args.no_opup)
    if not rows:
        _log('no roman-phot exposure folders found')
        return 1
    have_nea = [r for r in rows if np.isfinite(r['nea_epsilon_mas'])]
    have_pr = [r for r in have_nea if np.isfinite(r['pitch_deg']) and np.isfinite(r['roll_deg'])]
    _log(f'{len(rows)} exposures, {len(have_nea)} with the NEA, {len(have_pr)} of those '
         f'with pitch/roll')
    if len(have_nea) < len(rows):
        _log(f'{len(rows) - len(have_nea)} exposure(s) without the NEA: run '
             f'`roman-nea fill` on them first')
    if len(have_pr) < len(have_nea):
        _log(f'{len(have_nea) - len(have_pr)} exposure(s) without pitch/roll (no '
             f'pitch_deg/roll_deg in the metadata and roman_opup_tools not installed, '
             f'no V1/PA_V3, or MAST\'s placeholder pointing): left out')
    out_dir = args.out_dir or os.path.join(os.path.normpath(args.paths[0]), 'analysis', 'nea')
    os.makedirs(out_dir, exist_ok=True)
    cols = ['program', 'exp_label', 'filter', 'exp_start', 'pitch_deg', 'roll_deg',
            'pitch_roll_from', 'pa_v3', *NEA_COLUMNS]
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
        for a, img, cnt in grids:
            for i, j in zip(*np.nonzero(cnt)):
                w.writerow([a, _fmt(pe[j]), _fmt(pe[j + 1]), _fmt(re_[i]), _fmt(re_[i + 1]),
                            int(cnt[i, j]), _fmt(img[i, j])])
    return 0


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
    f.add_argument('--server', default='mast', choices=['mast', 'int'],
                   help='EDB server (default mast)')
    f.add_argument('-q', '--quiet', action='store_true')
    m = sub.add_parser('map', help='heat map of the NEA vs pitch and roll')
    m.add_argument('paths', nargs='+', metavar='PATH',
                   help='output root, program folder or exposure folder(s)')
    m.add_argument('--programs', help='comma-separated programs (under a root)')
    m.add_argument('--bin-deg', type=float, default=2.0, help='cell size (default 2 deg)')
    m.add_argument('--stat', choices=['median', 'mean', 'max'], default='median',
                   help='NEA statistic per cell (default median)')
    m.add_argument('--min-n', type=int, default=1, help='fewest exposures per cell (default 1)')
    m.add_argument('--no-opup', action='store_true',
                   help='do not compute missing pitch/roll with roman_opup_tools')
    m.add_argument('--title', help='figure title')
    m.add_argument('--out-dir', help='default: <first PATH>/analysis/nea')
    return ap


@roman_cmdlog.logged('roman-nea')
def main(argv=None):
    args = _build_parser().parse_args(argv)
    return run_fill(args) if args.cmd == 'fill' else run_map(args)


if __name__ == '__main__':
    sys.exit(main())
