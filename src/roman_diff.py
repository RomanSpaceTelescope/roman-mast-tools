#!/usr/bin/env python
"""Difference (A - B) or ratio (A / B) of Roman WFI L2 images, saved as ASDF.

roman-diff and roman-ratio take two selections, A and B, each made with the
usual roman-mast filters (plus roman-fits' --exposures / --scas), from MAST
or from L2 files already on disk. Each side is either one SCA or whole
exposures. Pixels are combined one to one on the detector grid (no
reprojection), SCA by SCA, and each result is written as an L2-shaped ASDF
(a roman_datamodels ImageModel with A's metadata and WCS) that ASDF viewers
and the other tools' --l2-dir open like a _cal file. Statistics of every
result go to the terminal and to a CSV + text table next to the files.

    <output-root>/<program>/diff/<A>_minus_<B>/<A file>_minus_<B file>_diff.asdf
    <output-root>/<program>/ratio/<A>_over_<B>/<A file>_over_<B file>_ratio.asdf
                                              <A>_minus_<B>_stats.csv / .txt

<A>/<B> are exposure labels ({visit_id}_{NNNN}_{filter}, as roman-phot's),
with _wfiNN added when A and B are single, different SCAs. <program> is A's
5-digit program folder. --output-root defaults to $ROMAN_PHOT_OUTPUT_ROOT
(env.sh), else the current folder.

Flags given outside --a/--b apply to both sides; --a and --b add to or
override them for one side (quote them; without --a, A is the shared
selection). A side can also be a path to local L2 files (a *_cal.asdf, a
folder or a cal_files.txt; same as --l2-dir).

    # Exposure 2 minus exposure 1 of one visit, every SCA
    roman-diff --visit-id 0105901001001005001 --a "--exposures 2" --b "--exposures 1"

    # The same for two SCAs; see what would be done first
    roman-diff --visit-id 0105901001001005001 --scas 1,10 \\
        --a "--exposures 2" --b "--exposures 1" --list

    # Ratio of SCA 7 in every pass of the 1043 ice monitor over pass 1
    roman-ratio --program 1043 --execution-plan 3 --filter F062 --exposures 2 \\
        --scas 7 --b "--pass 1"

    # Two different SCAs of one exposure
    roman-diff --visit-id 0105901001001005001 --exposures 1 \\
        --a "--scas 1" --b "--scas 10"

    # A local file against MAST
    roman-diff --a /data/roman/01059/l2/r0105901001001005001_0002_wfi01_f158_cal.asdf \\
        --b "--visit-id 0105901001001005001 --exposures 1 --scas 1"

B must be one exposure (or one SCA). A may match several exposures: each
is compared with B (e.g. every pass of a monitor over the first one; B
itself is skipped), and each B file is read once. Existing outputs are kept
(--overwrite redoes them) and their statistics read back from the file.

What the ASDF holds (L2 arrays, combined pixel by pixel):

    data          A - B                     A / B
    err           sqrt(eA^2 + eB^2)         |r| sqrt((eA/A)^2 + (eB/B)^2)
    var_*         vA + vB                   r^2 (vA/A^2 + vB/B^2)
    dumo          dA - dB                   (A+dA)/(B+dB) - r   (so data+dumo
                                            is the same operation on the
                                            uniform-weight ramp fits)
    dq            dqA | dqB
    other arrays  (chisq, reference pixels) NaN / 0: they have no meaning here
    meta          A's, + meta.arithmetic (operation, both inputs, statistics);
                  ratio files have no MJy/sr conversion (photometry None)

Statistics use the pixels that are finite and have none of the --dq-mask
bits in A or B (default: roman-fits' stack bad bits + SATURATED).
"""

import argparse
import copy
import csv
import datetime
import os
import re
import shlex
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np

import roman_cmdlog

_SCA_FILE_RE = re.compile(
    r'^(?P<fileset>r(?P<visit_id>\d{19})_(?P<exposure>\d{4})_wfi(?P<sca>\d{2})'
    r'_(?P<filter>[A-Za-z0-9]+))_')

OPS = {
    'diff': dict(tool='roman-diff', symbol='-', word='minus', folder='diff',
                 operation='A - B'),
    'ratio': dict(tool='roman-ratio', symbol='/', word='over', folder='ratio',
                  operation='A / B'),
}

# Arrays combined from A and B; every other top-level array of A is filled.
COMBINED = ('data', 'err', 'dq', 'var_poisson', 'var_rnoise', 'var_flat', 'dumo')

SATURATED = 2

STAT_KEYS = ('n_good', 'frac_good', 'mean', 'median', 'std', 'rstd',
             'clip_mean', 'clip_std', 'p01', 'p05', 'p25', 'p75', 'p95', 'p99',
             'min', 'max', 'err_median', 'pull_rstd', 'a_median', 'b_median')

# Every Nth good pixel of each SCA goes into the whole-exposure ('all') row.
ALL_STRIDE = 16


def _log(msg):
    print(f'[roman_diff] {msg}', file=sys.stderr, flush=True)


def default_dq_mask():
    from roman_fits import STACK_BAD_BITS
    return int(STACK_BAD_BITS) | SATURATED


def parse_dq_mask(text):
    """--dq-mask: 'default', 'none' (0), 'any' (every bit) or an integer."""
    t = str(text).strip().lower()
    if t == 'default':
        return default_dq_mask()
    if t in ('none', '0'):
        return 0
    if t == 'any':
        return 0xFFFFFFFF
    return int(t, 0)


# ---------------------------------------------------------------- arithmetic

def combine(op, a, b):
    """Combine two {name: array} dicts of L2 arrays (A and B) pixel by pixel.

    Returns {name: float32/uint32 array} for every name of COMBINED that is
    in both; float arrays come back as float32 (the caller casts to the
    file's dtype). See the module docstring for the formulas.
    """
    f = {k: np.asarray(v, dtype=np.float32) for k, v in a.items() if k != 'dq'}
    g = {k: np.asarray(v, dtype=np.float32) for k, v in b.items() if k != 'dq'}
    out = {}
    with np.errstate(divide='ignore', invalid='ignore', over='ignore'):
        if op == 'diff':
            out['data'] = f['data'] - g['data']
            if 'err' in f and 'err' in g:
                out['err'] = np.hypot(f['err'], g['err'])
            for v in ('var_poisson', 'var_rnoise', 'var_flat'):
                if v in f and v in g:
                    out[v] = f[v] + g[v]
            if 'dumo' in f and 'dumo' in g:
                out['dumo'] = f['dumo'] - g['dumo']
        elif op == 'ratio':
            A, B = f['data'], g['data']
            r = A / B
            r[~np.isfinite(r)] = np.nan          # B = 0
            out['data'] = r
            if 'err' in f and 'err' in g:
                out['err'] = np.abs(r) * np.hypot(f['err'] / A, g['err'] / B)
            A2, B2 = A * A, B * B
            for v in ('var_poisson', 'var_rnoise', 'var_flat'):
                if v in f and v in g:
                    out[v] = r * r * (f[v] / A2 + g[v] / B2)
            if 'dumo' in f and 'dumo' in g:
                out['dumo'] = (A + f['dumo']) / (B + g['dumo']) - r
        else:
            raise ValueError(f'unknown operation {op!r}')
    if 'dq' in a and 'dq' in b:
        out['dq'] = np.bitwise_or(np.asarray(a['dq'], np.uint32),
                                  np.asarray(b['dq'], np.uint32))
    return out


def good_mask(data, dq=None, dq_mask=0, *extra_dq):
    """Finite pixels with none of the `dq_mask` bits set (in `dq` or any of
    `extra_dq`)."""
    good = np.isfinite(data)
    if dq_mask:
        for d in (dq,) + extra_dq:
            if d is not None:
                good &= (np.asarray(d, np.uint32) & np.uint32(dq_mask)) == 0
    return good


def image_stats(values, err=None, *, a=None, b=None, n_total=None):
    """Statistics of a 1-D array of good pixel values.

    rstd = 1.4826 MAD; clip_* = 3-sigma clipped (5 iterations); pull_rstd =
    rstd of (value - median) / err, ~1 when the result is consistent with
    its propagated errors. a_median/b_median = the inputs on the same pixels.
    """
    # float32 (sums in float64): an SCA is 16 M pixels, float64 copies of
    # every temporary cost ~1 GB
    v = np.asarray(values, dtype=np.float32)
    n = int(v.size)
    s = {k: np.nan for k in STAT_KEYS}
    s['n_good'] = n
    s['frac_good'] = n / n_total if n_total else np.nan
    if n == 0:
        return s
    pct = np.percentile(v, [1, 5, 25, 50, 75, 95, 99])
    s.update(p01=pct[0], p05=pct[1], p25=pct[2], median=pct[3], p75=pct[4],
             p95=pct[5], p99=pct[6], mean=float(v.mean(dtype=np.float64)),
             std=float(v.std(dtype=np.float64)),
             min=float(v.min()), max=float(v.max()))
    med = pct[3]
    s['rstd'] = 1.4826 * float(np.median(np.abs(v - med)))
    from astropy.stats import sigma_clipped_stats
    cm, _, cs = sigma_clipped_stats(v, sigma=3.0, maxiters=5)
    s['clip_mean'], s['clip_std'] = float(cm), float(cs)
    if err is not None:
        e = np.asarray(err, dtype=np.float32)
        ok = np.isfinite(e) & (e > 0)
        if ok.any():
            s['err_median'] = float(np.median(e[ok]))
            pull = (v[ok] - np.float32(med)) / e[ok]
            s['pull_rstd'] = 1.4826 * float(np.median(np.abs(pull - np.median(pull))))
    if a is not None and len(a):
        s['a_median'] = float(np.median(a))
    if b is not None and len(b):
        s['b_median'] = float(np.median(b))
    return {k: (float(x) if k != 'n_good' else int(x)) for k, x in s.items()}


def result_stats(out, a, b, dq_mask):
    """(stats dict, subsample dict) of one combined SCA. `out` = combine()'s
    result, `a`/`b` = the input data arrays (for a_median/b_median)."""
    data = out['data']
    good = good_mask(data, out.get('dq'), dq_mask)
    vals = data[good]
    err = out['err'][good] if 'err' in out else None
    av = np.asarray(a, np.float32)[good] if a is not None else None
    bv = np.asarray(b, np.float32)[good] if b is not None else None
    st = image_stats(vals, err, a=av, b=bv, n_total=data.size)
    # copies: a view would keep the whole SCA's arrays alive until the end
    def _sub(x):
        return None if x is None else x[::ALL_STRIDE].copy()
    sub = dict(v=_sub(vals), e=_sub(err), a=_sub(av), b=_sub(bv), n_total=data.size)
    return st, sub


def combined_stats(subs):
    """Whole-exposure row from the per-SCA subsamples (every ALL_STRIDE-th
    good pixel); n_good / frac_good are scaled back to all pixels."""
    def cat(k):
        parts = [s[k] for s in subs]
        return None if any(p is None for p in parts) else np.concatenate(parts)
    st = image_stats(cat('v'), cat('e'), a=cat('a'), b=cat('b'))
    n_total = sum(s['n_total'] for s in subs)
    st['n_good'] = int(st['n_good'] * ALL_STRIDE)
    st['frac_good'] = st['n_good'] / n_total if n_total else np.nan
    return st


# ------------------------------------------------------------------ selection

def _side_parser(prog):
    from roman_mast import add_list_data_args
    p = argparse.ArgumentParser(prog=prog, add_help=False)
    add_list_data_args(p)
    add_selection_args(p)
    return p


def add_selection_args(p):
    p.add_argument('--exposures', default=None,
                   help="Which exposures, by filename number (the 4-digit "
                        "'_NNNN_' field): '1', '1,3', '1-4'. Default: all.")
    p.add_argument('--scas', default=None,
                   help="Which SCAs: '4', '1-6', '1,3,5'. Default: all.")


def side_args(spec, shared, prog):
    """Namespace for one side: the shared selection flags, then `spec` on top.

    `spec` is a string of the same flags ("--exposures 2 --pass 3") or one
    or more paths to local L2 files (folders, *_cal.asdf, cal_files.txt),
    which become that side's --l2-dir.
    """
    parser = _side_parser(prog)
    base = argparse.Namespace()
    for action in parser._actions:
        if action.dest in vars(shared):
            setattr(base, action.dest, copy.copy(getattr(shared, action.dest)))
    tokens = shlex.split(spec or '')
    if tokens and not any(t.startswith('-') for t in tokens):
        missing = [t for t in tokens if not os.path.exists(os.path.expanduser(t))]
        if missing:
            raise ValueError(f'{prog}: no such file or folder: {", ".join(missing)} '
                             "(a selection needs flags, e.g. \"--exposures 2\")")
        base.l2_dir = [os.path.expanduser(t) for t in tokens]
        tokens = []
    try:
        return parser.parse_args(tokens, namespace=base)
    except SystemExit:
        raise ValueError(f'{prog}: could not parse {spec!r}')


def _list_key(ns):
    skip = {'exposures', 'scas', 'quiet', 'color', 'list_kinds'}
    return tuple(sorted((k, str(v)) for k, v in vars(ns).items() if k not in skip))


def select_files(res, exposures=None, scas=None):
    """[dict] one per SCA file of `res` matching `exposures`/`scas` (sets of
    filename exposure numbers / SCAs; empty = all), in (visit, exposure,
    SCA) order. SCA and filter come from the filename."""
    files = []
    for exp in res.exposures:
        if exposures and int(exp.exposure) not in exposures:
            continue
        for fn in exp.filenames:
            m = _SCA_FILE_RE.match(os.path.basename(fn))
            if not m:
                continue
            sca = int(m.group('sca'))
            if scas and sca not in scas:
                continue
            files.append(dict(
                filename=fn, fileset=m.group('fileset'), visit_id=exp.visit_id,
                exposure=int(exp.exposure), sca=sca,
                filter=m.group('filter').lower(),
                start=str(exp.exposure_start_time or ''),
                missions=res.missions))
    files.sort(key=lambda f: (f['visit_id'], f['exposure'], f['sca']))
    return files


def exp_label(f):
    return f"{f['visit_id']}_{f['exposure']:04d}_{f['filter']}"


def plan_pairs(a_files, b_files, op):
    """Group A and B files into comparisons.

    Returns [dict(label, a_label, b_label, pairs=[(a, b), ...])], one per A
    exposure. B must be a single exposure (or a single SCA file). A single
    file on both sides is paired whatever its SCA; otherwise SCAs are paired
    by number and SCAs on one side only are reported and skipped.
    """
    if not a_files:
        raise ValueError('A matches no files')
    if not b_files:
        raise ValueError('B matches no files')
    b_exps = sorted({exp_label(f) for f in b_files})
    if len(b_exps) > 1:
        raise ValueError(
            f'B matches {len(b_exps)} exposures ({", ".join(b_exps[:6])}'
            f'{", ..." if len(b_exps) > 6 else ""}): narrow it to one with '
            '--exposures, --visit-id, --pass, ...')
    word = OPS[op]['word']
    by_a = {}
    for f in a_files:
        by_a.setdefault(exp_label(f), []).append(f)
    groups = []
    for a_lab, afs in by_a.items():
        b_lab = b_exps[0]
        if len(afs) == 1 and len(b_files) == 1:
            pairs = [(afs[0], b_files[0])]
            if afs[0]['sca'] != b_files[0]['sca']:
                a_lab += f"_wfi{afs[0]['sca']:02d}"
                b_lab += f"_wfi{b_files[0]['sca']:02d}"
        else:
            b_by_sca = {f['sca']: f for f in b_files}
            pairs = [(f, b_by_sca[f['sca']]) for f in afs if f['sca'] in b_by_sca]
            a_only = sorted({f['sca'] for f in afs} - set(b_by_sca))
            b_only = sorted(set(b_by_sca) - {f['sca'] for f in afs})
            if a_only:
                _log(f'{a_lab}: SCA(s) {a_only} not in B ({b_lab}); skipped')
            if b_only:
                _log(f'{a_lab}: B has SCA(s) {b_only} that A lacks; skipped')
        same = [p for p in pairs if p[0]['filename'] == p[1]['filename']]
        if same:
            _log(f'{a_lab}: A and B are the same file for SCA(s) '
                 f'{[p[0]["sca"] for p in same]}; skipped')
            pairs = [p for p in pairs if p not in same]
        if pairs:
            groups.append(dict(label=f'{a_lab}_{word}_{b_lab}', a_label=a_lab,
                               b_label=b_lab, pairs=pairs))
    return groups


def output_paths(group, root, op):
    """Folder of one comparison and the ASDF path of each of its pairs."""
    a0 = group['pairs'][0][0]
    o = OPS[op]
    folder = os.path.join(root, a0['visit_id'][:5], o['folder'], group['label'])
    files = [os.path.join(folder, f"{a['fileset']}_{o['word']}_{b['fileset']}_{op}.asdf")
             for a, b in group['pairs']]
    return folder, files


# ------------------------------------------------------------------ streaming

def _stream(f, attrs):
    """Open one SCA file (MAST or local) with `attrs` read into memory while
    the signed URL is fresh. Returns the datamodel or None."""
    from roman_fits import _stream_one_sca
    _, dm = _stream_one_sca(f['sca'], f['filename'], f['missions'],
                            extra_attrs=tuple(attrs))
    return dm


def _arrays(dm, names):
    out = {}
    for k in names:
        try:
            v = getattr(dm, k)
        except (AttributeError, KeyError):
            continue
        if v is not None:
            out[k] = np.asarray(v)
    return out


def _top_arrays(dm):
    """Names of the top-level arrays of a datamodel (data, dq, amp33, ...)."""
    names = []
    for k in list(dm._instance.keys()):
        if k == 'meta':
            continue
        v = dm._instance[k]
        if hasattr(v, 'shape') and hasattr(v, 'dtype'):
            names.append(k)
    return names


def _side_meta(f):
    return dict(filename=os.path.basename(f['filename']), visit_id=f['visit_id'],
                exposure=f['exposure'], sca=f['sca'],
                optical_element=f['filter'].upper(),
                exposure_start_time=f['start'],
                source='local' if getattr(f['missions'], 'is_local', False) else 'MAST')


def write_result(dm, out, op, a, b, stats, dq_mask, dest):
    """Put `out` (combine()'s arrays) into A's datamodel `dm` and save it.

    Arrays that are not combined (chisq, reference pixels) are filled with
    NaN (float) or 0 (int) so nothing of A alone is left looking like a
    result. Written to a temporary folder, then renamed.
    """
    for k in _top_arrays(dm):
        ref = dm._instance[k]
        if k in out:
            setattr(dm, k, out[k].astype(ref.dtype, copy=False))
        else:
            fill = np.nan if np.issubdtype(ref.dtype, np.floating) else 0
            setattr(dm, k, np.full(ref.shape, fill, dtype=ref.dtype))
    dm.meta.filename = os.path.basename(dest)
    try:
        from astropy.time import Time
        dm.meta.file_date = Time.now()
    except Exception:
        pass
    if op == 'ratio' and 'photometry' in dm.meta:
        # dimensionless: A's DN/s → MJy/sr factor does not apply
        for k in ('conversion_megajanskys', 'conversion_megajanskys_uncertainty'):
            if k in dm.meta.photometry:
                dm.meta.photometry[k] = None
    dm.meta['arithmetic'] = dict(
        operation=OPS[op]['operation'], tool=OPS[op]['tool'],
        a=_side_meta(a), b=_side_meta(b),
        created=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds'),
        grid='detector pixels of A (no reprojection); WCS = A',
        dq_mask=int(dq_mask), stats=stats)
    # save() writes the file's own name into meta.filename, so the partial
    # file keeps the final name, in a .tmp-* folder (list_local skips those)
    tmp = os.path.join(os.path.dirname(dest),
                       f'.tmp-{os.getpid()}-{threading.get_ident()}')
    os.makedirs(tmp, exist_ok=True)
    part = os.path.join(tmp, os.path.basename(dest))
    try:
        dm.save(part)
        os.replace(part, dest)
    finally:
        if os.path.exists(part):
            os.remove(part)
        os.rmdir(tmp)


def read_existing(dest, dq_mask):
    """(stats, subsample) of a result already on disk. The statistics are
    recomputed from its arrays (for this --dq-mask, and the subsample feeds
    the 'all' row); a/b medians come from the ones stored in the file."""
    import roman_datamodels as rdm
    with rdm.open(dest) as dm:
        out = _arrays(dm, ('data', 'err', 'dq'))
        st0 = (dict(dm.meta['arithmetic'].get('stats', {}))
               if 'arithmetic' in dm.meta else {})
    st, sub = result_stats(out, None, None, dq_mask)
    st['a_median'] = st0.get('a_median', np.nan)
    st['b_median'] = st0.get('b_median', np.nan)
    return st, sub


def _check_image(dm, side):
    if dm is None:
        raise RuntimeError(f'{side} could not be read (see the log above)')
    if np.ndim(dm.data) != 2:
        raise ValueError(f'{side} ({dm.meta.filename}) is not a 2-D L2 image: '
                         'only _cal files can be combined')


def load_b(b):
    """B's arrays (COMBINED) in memory; the file is closed. Kept for every
    A that is compared with it, so B is read once."""
    from roman_mast import close_streams
    dm = _stream(b, COMBINED)
    try:
        _check_image(dm, 'B')
        return _arrays(dm, COMBINED)
    finally:
        close_streams({'b': dm})


def run_pair(op, a, dest, b, b_future, *, dq_mask):
    """Stream A, combine it with B (`b_future` -> load_b's arrays), write the
    result to `dest`. Returns (stats, subsample)."""
    from roman_mast import close_streams
    dma = _stream(a, COMBINED)
    try:
        _check_image(dma, 'A')
        bv = b_future.result()
        if dma.data.shape != bv['data'].shape:
            raise ValueError(f"shapes differ: {dma.data.shape} vs {bv['data'].shape}")
        av = _arrays(dma, COMBINED)
        out = combine(op, av, bv)
        a_data = av['data']
        del av
        # the file's dtypes (err float16) before the statistics, so a re-run
        # that reads the file back gets the same numbers
        for k, v in out.items():
            ref = dma._instance.get(k)
            if hasattr(ref, 'dtype'):
                out[k] = v.astype(ref.dtype, copy=False)
        st, sub = result_stats(out, a_data, bv['data'], dq_mask)
        del a_data
        write_result(dma, out, op, a, b, st, dq_mask, dest)
        return st, sub
    finally:
        close_streams({'a': dma})


# -------------------------------------------------------------------- output

def _fmt(x):
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return 'nan'
    if isinstance(x, (int, np.integer)):
        return str(int(x))
    return f'{x:.5g}'


TABLE_COLS = [('sca', 'SCA'), ('frac_good', 'good%'), ('median', 'median'),
              ('mean', 'mean'), ('clip_mean', 'clip_mean'), ('rstd', 'rstd'),
              ('clip_std', 'clip_std'), ('err_median', 'err_med'),
              ('pull_rstd', 'pull'), ('p01', 'p01'), ('p99', 'p99'),
              ('a_median', 'A_med'), ('b_median', 'B_med')]


def format_table(group, rows, op):
    lines = [f"{group['a_label']} {OPS[op]['symbol']} {group['b_label']}"]
    cells = [[h for _, h in TABLE_COLS]]
    for r in rows:
        line = []
        for k, _ in TABLE_COLS:
            v = r.get(k)
            if k == 'frac_good':
                line.append('nan' if v is None or not np.isfinite(v) else f'{100 * v:.1f}')
            else:
                line.append(str(v) if k == 'sca' else _fmt(v))
        cells.append(line)
    widths = [max(len(c[i]) for c in cells) for i in range(len(TABLE_COLS))]
    for c in cells:
        lines.append('  '.join(s.rjust(w) for s, w in zip(c, widths)))
    return '\n'.join(lines)


CSV_COLS = (['label', 'operation', 'sca', 'a_file', 'b_file', 'output', 'state']
            + list(STAT_KEYS) + ['dq_mask'])


def write_stats(folder, group, rows, op, dq_mask):
    """{label}_stats.csv (merged with rows already there for other SCAs)
    and {label}_stats.txt (the terminal table). Returns the CSV path."""
    path = os.path.join(folder, f"{group['label']}_stats.csv")
    keep = []
    done = {str(r['sca']) for r in rows}
    if os.path.exists(path):
        with open(path, newline='') as fh:
            keep = [r for r in csv.DictReader(fh)
                    if r.get('sca') not in done and r.get('sca') != 'all']
    allrows = keep + [dict(r) for r in rows if r['sca'] != 'all']
    allrows.sort(key=lambda r: str(r['sca']))
    allrows += [r for r in rows if r['sca'] == 'all']
    with open(path, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=CSV_COLS, extrasaction='ignore')
        w.writeheader()
        for r in allrows:
            w.writerow({k: (_fmt(v) if k in STAT_KEYS and not isinstance(v, str)
                            else v) for k, v in
                        dict(r, label=group['label'], operation=OPS[op]['operation'],
                             dq_mask=dq_mask).items()})
    with open(os.path.join(folder, f"{group['label']}_stats.txt"), 'w') as fh:
        fh.write(format_table(group, allrows, op) + '\n')
    return path


def _sca_text(a, b):
    return a['sca'] if a['sca'] == b['sca'] else f"{a['sca']:02d}/{b['sca']:02d}"


def run_all(op, groups, root, *, dq_mask, workers=1, overwrite=False):
    """Make every result of `groups` (plan_pairs) and write each group's
    statistics. Work is split by B file: one task per B SCA file reads it
    once and does every A compared with it, `workers` tasks at a time.
    Returns [(group, rows, stats_csv_path)]."""
    dests = [output_paths(g, root, op)[1] for g in groups]
    jobs = {}
    for gi, g in enumerate(groups):
        for pi, (a, b) in enumerate(g['pairs']):
            jobs.setdefault(b['filename'], []).append((gi, pi))
    n = sum(len(v) for v in jobs.values())
    results, lock, done = {}, threading.Lock(), [0]

    def _task(items):
        with ThreadPoolExecutor(max_workers=1) as bpool:
            b_future = None
            for gi, pi in items:
                a, b = groups[gi]['pairs'][pi]
                dest = dests[gi][pi]
                t0, err = time.time(), None
                try:
                    if os.path.exists(dest) and not overwrite:
                        state = 'exists'
                        st, sub = read_existing(dest, dq_mask)
                    else:
                        state = 'ok'
                        if b_future is None:    # read B while A streams
                            b_future = bpool.submit(load_b, b)
                        st, sub = run_pair(op, a, dest, b, b_future, dq_mask=dq_mask)
                except Exception as e:
                    state, st, sub = 'failed', None, None
                    err = f'{type(e).__name__}: {e}'
                with lock:
                    done[0] += 1
                    what = {'ok': f'written in {time.time() - t0:.0f}s',
                            'exists': 'already on disk',
                            'failed': f'FAILED: {err}'}[state]
                    _log(f"  [{done[0]}/{n}] {groups[gi]['a_label']} SCA "
                         f"{_sca_text(a, b)}: {what}")
                    results[gi, pi] = (state, st, sub, err)

    with ThreadPoolExecutor(max_workers=max(1, min(workers, len(jobs)))) as pool:
        for f in [pool.submit(_task, items) for items in jobs.values()]:
            f.result()

    out = []
    for gi, g in enumerate(groups):
        rows, subs = [], []
        for pi, (a, b) in enumerate(g['pairs']):
            state, st, sub, err = results[gi, pi]
            row = dict(sca=_sca_text(a, b), a_file=os.path.basename(a['filename']),
                       b_file=os.path.basename(b['filename']),
                       output=os.path.basename(dests[gi][pi]), state=state)
            if st:
                row.update(st)
                subs.append(sub)
            rows.append(row)
        if len(subs) > 1:
            rows.append(dict(combined_stats(subs), sca='all', state='', a_file='',
                             b_file='', output=f'every {ALL_STRIDE}th good pixel '
                                               'of the SCAs above'))
        good = [r for r in rows if r['state'] != 'failed']
        folder = output_paths(g, root, op)[0]
        path = write_stats(folder, g, good, op, dq_mask) if subs else None
        out.append((g, rows, path))
    return out


# ----------------------------------------------------------------------- CLI

def _default_root():
    return os.environ.get('ROMAN_PHOT_OUTPUT_ROOT') or os.getcwd()


def main(argv=None, op='diff'):
    from roman_mast import (add_list_data_args, list_data_from_args,
                            parse_int_spec, print_kinds)
    o = OPS[op]
    doc = __doc__.replace('Difference (A - B) or ratio (A / B)',
                          'Difference (A - B)' if op == 'diff' else 'Ratio (A / B)')
    ap = argparse.ArgumentParser(
        prog=o['tool'], description=doc.split('\n\n')[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog='\n\n'.join(doc.split('\n\n')[1:]))
    add_list_data_args(ap)
    add_selection_args(ap)
    ap.add_argument('--a', default='', metavar='SPEC',
                    help='Selection A (numerator / minuend): flags in quotes, '
                         'e.g. "--exposures 2", on top of the shared ones; or '
                         'path(s) to local L2 files. Default: the shared '
                         'selection alone (minus B\'s own files).')
    ap.add_argument('--b', required=True, metavar='SPEC',
                    help='Selection B (the reference: one exposure or one '
                         'SCA): same forms as --a.')
    ap.add_argument('--output-root', '--out-dir', dest='output_root', default=None,
                    help=f"Root folder; results go to <root>/<program>/{o['folder']}/. "
                         'Default: $ROMAN_PHOT_OUTPUT_ROOT, else the current folder.')
    ap.add_argument('--dq-mask', default='default', type=parse_dq_mask,
                    metavar='BITS',
                    help="DQ bits that leave a pixel out of the statistics (in "
                         "A or B): 'default' (roman-fits' stack bad bits + "
                         "SATURATED), 'none', 'any', or an integer (0x... ok). "
                         'The ASDF keeps every pixel either way.')
    ap.add_argument('--workers', type=int, default=1,
                    help='SCA pairs at a time (default 1; each holds ~1.6 GB '
                         'and streams A and B at once).')
    ap.add_argument('--overwrite', action='store_true',
                    help='Recompute results that are already on disk.')
    ap.add_argument('--list', action='store_true',
                    help='Show what A and B match and the pairs that would be '
                         'made, then stop.')
    args = ap.parse_args(argv)

    if args.list_kinds:
        print_kinds()
        return 0
    root = os.path.abspath(os.path.expanduser(args.output_root or _default_root()))

    cache, sides = {}, {}
    try:
        for name, spec in (('A', args.a), ('B', args.b)):
            ns = side_args(spec, args, f"{o['tool']} --{name.lower()}")
            if ns.kinds or str(ns.data_level).strip() not in ('2', 'cal'):
                raise ValueError(f'{name}: only L2 _cal files can be combined '
                                 '(no --kinds / --data-level)')
            key = _list_key(ns)
            if key not in cache:
                _log(f'listing {name}')
                cache[key] = list_data_from_args(ns)
            sides[name] = select_files(cache[key],
                                       set(parse_int_spec(ns.exposures) or []),
                                       set(parse_int_spec(ns.scas) or []))
            exps = sorted({exp_label(f) for f in sides[name]})
            _log(f"{name}: {len(sides[name])} SCA file(s) in {len(exps)} "
                 f"exposure(s){': ' + ', '.join(exps[:4]) if exps else ''}"
                 f"{', ...' if len(exps) > 4 else ''}")
        groups = plan_pairs(sides['A'], sides['B'], op)
    except ValueError as e:
        ap.error(str(e))
    if not groups:
        print('Nothing to compare.')
        return 1

    for g in groups:
        folder, dests = output_paths(g, root, op)
        have = sum(os.path.exists(d) for d in dests)
        _log(f"{g['label']}: {len(dests)} SCA pair(s) → {folder}"
             + (f' ({have} already on disk)' if have else ''))
        if args.list:
            for (a, b), d in zip(g['pairs'], dests):
                print(f"  {os.path.basename(a['filename'])} {o['symbol']} "
                      f"{os.path.basename(b['filename'])}"
                      + ('  [on disk]' if os.path.exists(d) else ''))
    if args.list:
        return 0

    n_failed = 0
    for g, rows, path in run_all(op, groups, root, dq_mask=args.dq_mask,
                                 workers=args.workers, overwrite=args.overwrite):
        n_failed += sum(r['state'] == 'failed' for r in rows)
        shown = [r for r in rows if r['state'] != 'failed']
        if shown:
            print()
            print(format_table(g, shown, op))
        if path:
            _log(f'statistics: {path}')
    if n_failed:
        _log(f'{n_failed} SCA pair(s) failed')
    return 1 if n_failed else 0


@roman_cmdlog.logged('roman-diff')
def main_diff(argv=None):
    return main(argv, 'diff')


@roman_cmdlog.logged('roman-ratio')
def main_ratio(argv=None):
    return main(argv, 'ratio')


if __name__ == '__main__':
    # python -m roman_diff [diff|ratio] ...
    if len(sys.argv) > 1 and sys.argv[1] in OPS:
        sys.exit((main_ratio if sys.argv.pop(1) == 'ratio' else main_diff)())
    sys.exit(main_diff())
