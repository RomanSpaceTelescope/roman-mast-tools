#!/usr/bin/env python
"""Signal levels of RCS flats and darks, per SCA, in DN/s and e/s.

For every exposure with the DARK optical element and exposure type WFI_FLAT
(RCS lamp flats), plus the program's darks (WFI_IM_DARK), this measures each
SCA's median count rate over the good pixels in DN/s and in e/s (DN/s times
the CRDS gain map, pixel by pixel), counts the masked pixels, and averages
the 18 SCA medians into one e/px/s number per exposure. Flats are read from
MAST L2 (or local L2); darks have no L2 on MAST, so they come from local L2
that roman-l1-batch made from the L1 ramps (`--calibrate-darks` runs it).

    # Flats from MAST + darks already calibrated by roman-l1-batch under
    # $ROMAN_PHOT_OUTPUT_ROOT/01051/l2 (picked up automatically)
    roman-flat --program 1051 --out-dir flat_1051

    # Calibrate the darks first (romancal, one SCA file at a time), then measure
    roman-flat --program 1051 --calibrate-darks --output-root /data/roman --out-dir flat_1051

    # Local L2 only (folders searched recursively, files, or .txt lists)
    roman-flat /data/roman/01051/l2 --out-dir flat_1051

    # A quick look: one observation, three SCAs
    roman-flat --program 1051 --observation 2 --scas 1-3 --out-dir flat_test

Outputs in --out-dir: `flat_sca_stats.csv` (one row per exposure and SCA),
`flat_exposures.csv` (one row per exposure: mean of the SCA medians, spread,
masked pixels, one median column per SCA) and `flat_levels.png`.

Masked pixels: not finite, a gain that is not finite or <= 0, or any DQ bit
of roman_fits.STACK_BAD_BITS (DO_NOT_USE, DEAD, HOT, WARM, NONLINEAR,
NO_GAIN_VALUE, ...). SATURATED and JUMP_DET pixels are counted but kept: the
ramp fit uses their unsaturated resultants (fully saturated pixels carry
DO_NOT_USE). The dark level of each SCA (mean of the darks' medians) is
subtracted from the flats in the `lamp_*` columns.
"""

import argparse
import csv
import glob
import os
import re
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass, field

import numpy as np

import roman_cmdlog

FLAT_TYPES = ('WFI_FLAT',)
DARK_TYPES = ('WFI_IM_DARK',)
N_SCA = 18
REF_BORDER = 4          # CRDS reference arrays are 4096², L2 science 4088²

# roman_datamodels.dqflags.pixel bits counted in the tables.
DQ_COUNT = {'do_not_use': 1, 'saturated': 2, 'jump_det': 4, 'dead': 1024,
            'hot': 2048, 'warm': 4096, 'no_gain_value': 524288}

_NAME_RE = re.compile(r'r?(\d{19})_(\d{4})_wfi(\d{2})_(\w+?)(?:_cal)?(?:\.asdf)?$')
_MISSIONS_LOCK = threading.Lock()
_GAIN_LOCK = threading.Lock()


def _log(msg):
    print(f'[flat] {msg}', file=sys.stderr, flush=True)


def _bad_bits():
    from roman_fits import STACK_BAD_BITS
    return int(STACK_BAD_BITS)


# ---------------------------------------------------------------------------
# Which files
# ---------------------------------------------------------------------------

@dataclass
class FileInfo:
    """One L2 SCA file: where it is and what kind of exposure it belongs to."""
    key: str                    # local path, or MAST filename
    source: str                 # 'local' | 'mast'
    visit_id: str
    exposure: int
    sca: int
    exp_type: str
    exptime: float = float('nan')
    start: str = ''
    led: str = ''
    bank: str = ''
    mast_median: float = float('nan')   # MAST's image_median (all pixels)

    @property
    def fileset(self):
        return f'r{self.visit_id}_{self.exposure:04d}_wfi{self.sca:02d}_dark'

    @property
    def exp_label(self):
        return f'{self.visit_id}_{self.exposure:04d}_dark'

    @property
    def kind(self):
        return 'dark' if self.exp_type in DARK_TYPES else 'flat'


def _float(v):
    try:
        return float(v)
    except (TypeError, ValueError):     # masked MAST cell
        return float('nan')


def _str(v):
    v = str(v if v is not None else '').strip()
    return '' if v in ('None', 'N/A', '--') else v


def _keep(visit_id, sca, args, scas):
    from roman_mast import parse_visit_id
    vid = parse_visit_id(visit_id)
    for dest, key in (('program', 'program'), ('pass_', 'pass'),
                      ('observation', 'observation')):
        val = getattr(args, dest, None)
        if val is not None and vid[key] != int(val):
            return False
    return not scas or sca in scas


def scan_mast(args, scas, types):
    """FileInfo for every L2 SCA file on MAST with the DARK element and one
    of `types` (MAST takes at most 4 filters per search, product_type
    included, so pass/observation are applied to the rows)."""
    import roman_mast
    missions = _missions()
    search = {'program': int(args.program), 'optical_element': 'DARK',
              'product_type': 'l2'}
    if args.pass_ is not None:
        search['pass'] = int(args.pass_)
    cols = ['fileSetName', 'visit_id', 'exposure_type', 'exposure_time',
            'exposure_start_time', 'led', 'bank', 'image_median']
    tab = roman_mast._query_criteria_paginated(missions, search, select_cols=cols)
    out = []
    for r in tab:
        m = _NAME_RE.match(str(r['fileSetName']))
        if not m or str(r['exposure_type']) not in types:
            continue
        fi = FileInfo(key=f'{r["fileSetName"]}_cal.asdf', source='mast',
                      visit_id=m[1], exposure=int(m[2]), sca=int(m[3]),
                      exp_type=str(r['exposure_type']),
                      exptime=_float(r['exposure_time']),
                      start=str(r['exposure_start_time']), led=_str(r['led']),
                      bank=_str(r['bank']), mast_median=_float(r['image_median']))
        if _keep(fi.visit_id, fi.sca, args, scas):
            out.append(fi)
    return out


def scan_local(inputs, args, scas, types):
    """FileInfo for local `*_cal.asdf` (folders searched recursively, files,
    .txt lists), from each file's header; DARK element and `types` only."""
    import asdf
    from roman_lolo_fit import _m, local_paths
    out = []
    for p in local_paths(inputs):
        m = _NAME_RE.search(os.path.basename(p))
        if not m or m[4].lower() != 'dark' or not _keep(m[1], int(m[3]), args, scas):
            continue
        try:
            with asdf.open(p, lazy_load=True, memmap=False) as af:
                meta = af.tree['roman']['meta']
                etype = str(_m(meta, 'exposure.type', ''))
                if etype not in types:
                    continue
                out.append(FileInfo(
                    key=os.path.abspath(p), source='local', visit_id=m[1],
                    exposure=int(m[2]), sca=int(m[3]), exp_type=etype,
                    exptime=_float(_m(meta, 'exposure.exposure_time')),
                    start=str(_m(meta, 'exposure.start_time', '')),
                    led=_str(_m(meta, 'rcs.led')), bank=_str(_m(meta, 'rcs.bank'))))
        except Exception as e:      # unreadable / not a Roman L2 file
            _log(f'skipping {p}: {type(e).__name__}: {e}')
    return out


def merge_files(mast, local):
    """Local files win over MAST rows of the same SCA file."""
    by = {fi.fileset: fi for fi in mast}
    n_over = sum(fi.fileset in by for fi in local)
    if n_over:
        _log(f'{n_over} SCA file(s) on MAST and local: using the local ones')
    by.update({fi.fileset: fi for fi in local})
    return sorted(by.values(), key=lambda f: (f.start, f.visit_id, f.exposure, f.sca))


# ---------------------------------------------------------------------------
# Darks: L1 → L2 with roman-l1-batch
# ---------------------------------------------------------------------------

def calibrate_darks(args, scas):
    """Run roman-l1-batch plan + run (each task in turn, here) on the
    program's dark ramps. Returns the program's L2 folder."""
    root = os.path.abspath(os.path.expanduser(args.output_root))
    l2 = os.path.join(root, f'{int(args.program):05d}', 'l2')
    manifest = os.path.join(l2, '_darks', 'manifest.jsonl')
    py = [sys.executable, '-m', 'roman_l1_batch']
    plan = py + ['plan', '--program', str(args.program), '--exposure-type',
                 ','.join(DARK_TYPES), '--output-root', root, '--manifest', manifest]
    for flag, val in (('--pass', args.pass_), ('--observation', args.observation)):
        if val is not None:
            plan += [flag, str(val)]
    if scas:
        plan += ['--scas', ','.join(map(str, sorted(scas)))]
    if args.l1_skip:
        plan += ['--skip', args.l1_skip]
    _log('darks: ' + ' '.join(plan[2:]))
    out = subprocess.run(plan, stdout=subprocess.PIPE, text=True)
    if out.returncode != 0:
        raise RuntimeError(f'roman-l1-batch plan exited {out.returncode}')
    n_tasks = int(out.stdout.strip().splitlines()[-1])
    failed = 0
    for i in range(n_tasks):
        _log(f'darks: roman-l1-batch run, task {i + 1}/{n_tasks}')
        rc = subprocess.run(py + ['run', '--manifest', manifest, '--index', str(i)]
                            + (['--scratch', args.scratch] if args.scratch else [])).returncode
        failed += rc != 0
    if failed:
        _log(f'darks: {failed} of {n_tasks} task(s) failed (see '
             f'{os.path.dirname(manifest)}/status); measuring the rest')
    return l2


# ---------------------------------------------------------------------------
# Reading and measuring
# ---------------------------------------------------------------------------

def _missions(fresh=False):
    """One MAST login shared by the download threads."""
    import roman_phot
    with _MISSIONS_LOCK:
        return roman_phot._worker_missions(None, fresh=fresh)


def _meta_info(meta):
    from roman_lolo_fit import _m
    info = {
        'exp_type': str(_m(meta, 'exposure.type', '')),
        'start': str(_m(meta, 'exposure.start_time', '')),
        'exptime': _float(_m(meta, 'exposure.exposure_time')),
        'ma_table': str(_m(meta, 'exposure.ma_table_name', '')),
        'n_resultants': _m(meta, 'exposure.nresultants',
                           len(_m(meta, 'exposure.read_pattern', []) or [])),
        'rcs_active': str(_m(meta, 'rcs.active', '')),
        'led': _str(_m(meta, 'rcs.led')), 'bank': _str(_m(meta, 'rcs.bank')),
        'rcs_counts': _str(_m(meta, 'rcs.counts')),
        'rcs_electronics': _str(_m(meta, 'rcs.electronics')),
        'cal_sw': _str(_m(meta, 'calibration_software_version')),
        'l2_gain_ref': os.path.basename(_str(_m(meta, 'ref_file.gain'))),
    }
    for step in ('refpix', 'dark', 'linearity', 'flat_field'):
        info[f'step_{step}'] = _str(_m(meta, f'cal_step.{step}'))
    return info


def read_l2(fi, retries=2):
    """(data float32, dq uint32, meta info) of one L2 file; only the data
    and dq blocks are fetched (MAST URLs expire after 60 s)."""
    import asdf
    last = None
    for attempt in range(retries + 1):
        try:
            if fi.source == 'local':
                af = asdf.open(fi.key, lazy_load=True, memmap=False)
            else:
                af = _missions(fresh=attempt > 0).read_product(fi.key)
            try:
                r = af.tree['roman']
                info = _meta_info(r['meta'])
                data = np.array(r['data'], dtype=np.float32)
                dq = np.array(r['dq'], dtype=np.uint32)
            finally:
                af.close()
            return data, dq, info
        except Exception as e:      # expired URL, dropped connection, 5xx
            last = e
            if attempt < retries:
                _log(f'{os.path.basename(fi.key)}: {type(e).__name__}: {e}; retrying')
                time.sleep(5.0 * (attempt + 1))
    raise RuntimeError(f'could not read {fi.key}: {last}')


_GAIN_CACHE = {}


def gain_map(sca, start):
    """(4088² science-pixel gain in e/DN, reference name) from CRDS for one
    SCA (best reference in the operational context, $CRDS_CONTEXT overrides)."""
    import asdf
    from roman_crowdphot import crds_references
    det = f'WFI{sca:02d}'
    with _GAIN_LOCK:    # one download / read per reference, shared by threads
        path = crds_references(det, 'DARK', start or '2026-10-01T00:00:00',
                               reftypes=('gain',))['gain']
        name = os.path.basename(path)
        if name not in _GAIN_CACHE:
            with asdf.open(path, lazy_load=True, memmap=False) as af:
                g = np.array(af.tree['roman']['data'], dtype=np.float32)
            b = REF_BORDER
            _GAIN_CACHE[name] = g[b:-b, b:-b] if g.shape[0] == 4096 else g
        return _GAIN_CACHE[name], name


def _robust(v):
    """(median, 1.4826·MAD, 3σ-clipped mean) of a 1-D array."""
    if v.size == 0:
        return float('nan'), float('nan'), float('nan')
    med = float(np.median(v))
    sd = float(1.4826 * np.median(np.abs(v - med)))
    clip = v[np.abs(v - med) <= 3 * sd] if sd > 0 else v
    return med, sd, float(clip.mean()) if clip.size else float('nan')


def sca_stats(data, dq, gain, bad_bits=None):
    """Statistics of one SCA: median/robust σ/clipped mean in DN/s and e/s
    over the good pixels, percentiles, and masked-pixel counts."""
    bad_bits = _bad_bits() if bad_bits is None else int(bad_bits)
    finite = np.isfinite(data)
    gain_ok = np.isfinite(gain) & (gain > 0)
    good = finite & gain_ok & ((dq & np.uint32(bad_bits)) == 0)
    n = data.size
    out = {'n_pix': n, 'n_good': int(good.sum()), 'n_masked': int(n - good.sum()),
           'n_nonfinite': int(n - finite.sum()), 'n_bad_gain': int(n - gain_ok.sum()),
           'n_dq_bad': int(((dq & np.uint32(bad_bits)) != 0).sum())}
    out['frac_masked'] = out['n_masked'] / n
    for name, bit in DQ_COUNT.items():
        out[f'n_{name}'] = int(((dq & np.uint32(bit)) != 0).sum())
    dn = data[good]
    e = dn * gain[good]
    out['median_dn_s'], out['std_dn_s'], out['mean_dn_s'] = _robust(dn)
    out['median_e_s'], out['std_e_s'], out['mean_e_s'] = _robust(e)
    if e.size:
        p = np.percentile(e, [1, 5, 95, 99])
        out.update(p01_e_s=float(p[0]), p05_e_s=float(p[1]),
                   p95_e_s=float(p[2]), p99_e_s=float(p[3]))
    out['gain_median'] = float(np.median(gain[good])) if good.any() else float('nan')
    # Pixel-to-pixel spread relative to the level: flat non-uniformity
    # (left empty where the noise is bigger than the level, e.g. darks).
    med = out['median_e_s']
    out['rms_pct'] = (100 * out['std_e_s'] / med if np.isfinite(med) and med > out['std_e_s']
                      else float('nan'))
    return out


def measure_sca(files, bad_bits):
    """Rows for some of one SCA's files (a download thread: one SCA image
    at a time)."""
    rows = []
    for fi in files:
        t0 = time.time()
        row = {'kind': fi.kind, 'exp_label': fi.exp_label, 'visit_id': fi.visit_id,
               'exposure': fi.exposure, 'sca': fi.sca, 'source': fi.source,
               'file': os.path.basename(fi.key), 'mast_image_median': fi.mast_median}
        try:
            data, dq, info = read_l2(fi)
            gain, gname = gain_map(fi.sca, info['start'] or fi.start)
            if gain.shape != data.shape:
                raise ValueError(f'gain {gain.shape} vs data {data.shape}')
            row.update(info)
            row.update(sca_stats(data, dq, gain, bad_bits))
            row['gain_ref'] = gname
            row['state'] = 'ok'
            del data, dq
        except Exception as e:
            row.update(state='failed', error=f'{type(e).__name__}: {e}',
                       exp_type=fi.exp_type, start=fi.start, exptime=fi.exptime,
                       led=fi.led, bank=fi.bank)
            _log(f'{os.path.basename(fi.key)}: FAILED: {row["error"]}')
        row['read_s'] = round(time.time() - t0, 1)
        rows.append(row)
        if row['state'] == 'ok':
            _log(f"WFI{fi.sca:02d} {len(rows)}/{len(files)}: {fi.exp_label} "
                 f"{row['median_e_s']:.3f} e/s ({row['read_s']:.0f}s)")
    return rows


def measure(files, workers=4, chunk=16):
    """sca_stats for every file. Work goes out SCA by SCA in chunks of
    `chunk` files, so the threads mostly share one SCA's gain map and the
    last SCAs still use every thread; a gain map is dropped when its SCA
    is done."""
    bad_bits = _bad_bits()
    by_sca = {}
    for fi in files:
        by_sca.setdefault(fi.sca, []).append(fi)
    left = {sca: -(-len(fl) // chunk) for sca, fl in by_sca.items()}
    rows, done = [], 0
    with ThreadPoolExecutor(max_workers=max(1, workers)) as pool:
        futs = {pool.submit(measure_sca, fl[i:i + chunk], bad_bits): sca
                for sca, fl in sorted(by_sca.items())
                for i in range(0, len(fl), chunk)}
        for fut in as_completed(futs):
            sca = futs[fut]
            got = fut.result()
            rows += got
            done += len(got)
            left[sca] -= 1
            if left[sca]:
                continue
            mine = [r for r in rows if r['sca'] == sca]
            ok = sum(r['state'] == 'ok' for r in mine)
            _log(f'WFI{sca:02d}: {ok}/{len(mine)} file(s) measured '
                 f'({done}/{len(files)} total)')
            with _GAIN_LOCK:    # this SCA is done; drop its gain map
                for r in mine:
                    _GAIN_CACHE.pop(r.get('gain_ref'), None)
    rows.sort(key=lambda r: (str(r.get('start', '')), r['exp_label'], r['sca']))
    return rows


# ---------------------------------------------------------------------------
# Dark subtraction and per-exposure table
# ---------------------------------------------------------------------------

def add_dark_levels(rows):
    """Per SCA, the mean of the darks' medians; flats get `lamp_*` = their
    median minus that. Returns {sca: (dark DN/s, dark e/s, n darks)}."""
    dark = {}
    for r in rows:
        if r['kind'] == 'dark' and r['state'] == 'ok':
            dark.setdefault(r['sca'], []).append((r['median_dn_s'], r['median_e_s']))
    levels = {s: (float(np.mean([v[0] for v in d])), float(np.mean([v[1] for v in d])),
                  len(d)) for s, d in dark.items()}
    for r in rows:
        lv = levels.get(r['sca'])
        if r['state'] != 'ok' or lv is None:
            continue
        r['dark_dn_s'], r['dark_e_s'], r['n_darks'] = lv
        r['lamp_dn_s'] = r['median_dn_s'] - lv[0]
        r['lamp_e_s'] = r['median_e_s'] - lv[1]
    return levels


def _mean(v):
    v = [x for x in v if x is not None and np.isfinite(x)]
    return float(np.mean(v)) if v else float('nan')


def exposure_rows(rows):
    """One row per exposure: mean of the SCA medians (e/px/s and DN/s), the
    spread over SCAs, masked pixels, and one median column per SCA."""
    by = {}
    for r in rows:
        by.setdefault(r['exp_label'], []).append(r)
    out = []
    for label, rs in by.items():
        ok = sorted((r for r in rs if r['state'] == 'ok'), key=lambda r: r['sca'])
        first = ok[0] if ok else rs[0]
        e = [r['median_e_s'] for r in ok]
        row = {k: first.get(k, '') for k in (
            'kind', 'exp_label', 'visit_id', 'exposure', 'exp_type', 'start',
            'exptime', 'ma_table', 'n_resultants', 'led', 'bank', 'rcs_counts',
            'rcs_electronics', 'source')}
        row.update({
            'n_scas': len(ok), 'n_failed': len(rs) - len(ok),
            'mean_median_e_s': _mean(e),
            'std_median_e_s': float(np.std(e, ddof=1)) if len(e) > 1 else float('nan'),
            'min_median_e_s': min(e) if e else float('nan'),
            'max_median_e_s': max(e) if e else float('nan'),
            'min_sca': min(ok, key=lambda r: r['median_e_s'])['sca'] if ok else '',
            'max_sca': max(ok, key=lambda r: r['median_e_s'])['sca'] if ok else '',
            'mean_median_dn_s': _mean([r['median_dn_s'] for r in ok]),
            'mean_lamp_e_s': _mean([r.get('lamp_e_s') for r in ok]),
            'mean_lamp_dn_s': _mean([r.get('lamp_dn_s') for r in ok]),
            'mean_gain': _mean([r['gain_median'] for r in ok]),
            'mean_rms_pct': _mean([r['rms_pct'] for r in ok]),
            'n_masked': sum(r['n_masked'] for r in ok),
            'mean_frac_masked': _mean([r['frac_masked'] for r in ok]),
            'n_saturated': sum(r['n_saturated'] for r in ok),
            'n_jump_det': sum(r['n_jump_det'] for r in ok),
        })
        med = {r['sca']: r['median_e_s'] for r in ok}
        for s in range(1, N_SCA + 1):
            row[f'median_e_s_wfi{s:02d}'] = med.get(s, float('nan'))
        out.append(row)
    out.sort(key=lambda r: (str(r['start']), r['exp_label']))
    return out


SCA_COLS = [
    'kind', 'exp_label', 'visit_id', 'exposure', 'sca', 'state', 'exp_type',
    'start', 'exptime', 'ma_table', 'n_resultants', 'rcs_active', 'led', 'bank',
    'rcs_counts', 'rcs_electronics', 'median_dn_s', 'median_e_s', 'mean_dn_s',
    'mean_e_s', 'std_dn_s', 'std_e_s', 'rms_pct', 'p01_e_s', 'p05_e_s',
    'p95_e_s', 'p99_e_s', 'dark_dn_s', 'dark_e_s', 'n_darks', 'lamp_dn_s',
    'lamp_e_s', 'gain_median', 'n_pix', 'n_good', 'n_masked', 'frac_masked',
    'n_nonfinite', 'n_bad_gain', 'n_dq_bad'] + [f'n_{k}' for k in DQ_COUNT] + [
    'mast_image_median', 'gain_ref', 'l2_gain_ref', 'cal_sw', 'step_refpix',
    'step_dark', 'step_linearity', 'step_flat_field', 'source', 'file',
    'read_s', 'error']


def write_csv(path, rows, cols=None):
    cols = cols or list(dict.fromkeys(k for r in rows for k in r))
    tmp = f'{path}.tmp{os.getpid()}'
    with open(tmp, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction='ignore')
        w.writeheader()
        for r in rows:
            w.writerow({k: ('' if isinstance(v, float) and not np.isfinite(v) else v)
                        for k, v in r.items()})
    os.replace(tmp, path)


# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------

# LED bands 1-6 in a fixed categorical order; darks in gray.
LED_COLORS = {'1': '#2a78d6', '2': '#eb6834', '3': '#1baf7a', '4': '#eda100',
              '5': '#e87ba4', '6': '#008300'}
DARK_COLOR = '#6b6b6b'


def plot_levels(path, exps, sca_rows):
    """Top: mean of the SCA medians (e/px/s) per exposure in time order,
    bars = lowest to highest SCA. Bottom: each SCA's median over the
    exposure mean (SCA-to-SCA response of the lamp)."""
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    exps = [e for e in exps if e['n_scas'] > 0]
    if not exps:
        return None
    x = np.arange(len(exps))
    fig, (ax, ax2) = plt.subplots(2, 1, figsize=(max(8, 0.16 * len(exps) + 3), 8.5),
                                  height_ratios=[1.2, 1], constrained_layout=True)
    for i, e in enumerate(exps):
        c = DARK_COLOR if e['kind'] == 'dark' else LED_COLORS.get(str(e['led']), DARK_COLOR)
        mk = 'o' if str(e['bank']) != '2' else 's'
        y = e['mean_median_e_s']
        lo, hi = e['min_median_e_s'], e['max_median_e_s']
        ax.plot([i, i], [lo, hi], color=c, lw=2, alpha=0.6, solid_capstyle='round')
        if e['kind'] == 'flat':
            ax.plot(i, y, mk, color=c, ms=8, mec='white', mew=1.5)
        else:
            ax.plot(i, y, mk, color=c, ms=8, mfc='none', mew=1.5)
    pos = [e['mean_median_e_s'] for e in exps]
    if min(pos) > 0:
        ax.set_yscale('log')
    else:
        ax.set_yscale('symlog', linthresh=1.0)
    ax.set_ylabel('mean of SCA medians (e/px/s)')
    ax.set_xlim(-1, len(exps))
    ax.set_xticks(x)
    ax.set_xticklabels([f"o{int(e['visit_id'][13:16])}e{e['exposure']}" for e in exps],
                       rotation=90, fontsize=7)
    ax.grid(axis='y', color='#dddddd', lw=0.6)
    ax.set_axisbelow(True)
    handles = [Line2D([], [], marker='o', ls='', color=c, ms=8, label=f'LED {k}')
               for k, c in LED_COLORS.items()
               if any(str(e['led']) == k and e['kind'] == 'flat' for e in exps)]
    handles += [Line2D([], [], marker='o', ls='', color='#444444', ms=8, label='bank 1'),
                Line2D([], [], marker='s', ls='', color='#444444', ms=8, label='bank 2')]
    if any(e['kind'] == 'dark' for e in exps):
        handles.append(Line2D([], [], marker='o', ls='', color=DARK_COLOR, mfc='none',
                              ms=8, label='dark'))
    ax.legend(handles=handles, fontsize=8, frameon=False, loc='upper left',
              bbox_to_anchor=(1.01, 1.0))
    prog = exps[0]['visit_id'][:5]
    ax.set_title(f'Program {prog}: RCS flats and darks, median count rate per '
                 f'exposure (bar = lowest to highest SCA)', fontsize=10)

    # SCA x exposure ratio map (flats only, where the ratio means something).
    flats = [e for e in exps if e['kind'] == 'flat' and e['mean_median_e_s'] > 0]
    if flats:
        scas = [s for s in range(1, N_SCA + 1)
                if any(np.isfinite(e[f'median_e_s_wfi{s:02d}']) for e in flats)]
        M = np.array([[e[f'median_e_s_wfi{s:02d}'] / e['mean_median_e_s']
                       for e in flats] for s in scas], dtype=float)
        dev = np.nanmax(np.abs(M - 1)) if np.isfinite(M).any() else 0.1
        dev = max(0.02, min(dev, 0.5))
        im = ax2.imshow(M, aspect='auto', cmap='RdBu_r', vmin=1 - dev, vmax=1 + dev,
                        interpolation='nearest')
        ax2.set_yticks(range(len(scas)))
        ax2.set_yticklabels([f'WFI{s:02d}' for s in scas], fontsize=7)
        ax2.set_xticks(range(len(flats)))
        ax2.set_xticklabels([f"o{int(e['visit_id'][13:16])}e{e['exposure']}"
                             for e in flats], rotation=90, fontsize=7)
        fig.colorbar(im, ax=ax2, label='SCA median / exposure mean', shrink=0.9)
        ax2.set_title(f'Flats: each SCA relative to the mean of the {len(scas)} measured',
                      fontsize=10)
    else:
        ax2.set_visible(False)
    fig.savefig(path, dpi=130)
    plt.close(fig)
    return path


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def _summary(exps, levels):
    for e in exps:
        lamp = e['mean_lamp_e_s']
        _log(f"  {e['exp_label']}  {e['kind']:<4} LED {e['led'] or '-'} bank "
             f"{e['bank'] or '-'}  {e['exptime']:6.1f}s  {e['n_scas']:2d} SCA  "
             f"mean median {e['mean_median_e_s']:10.3f} e/s "
             f"({e['mean_median_dn_s']:9.3f} DN/s)"
             + (f", lamp {lamp:10.3f} e/s" if np.isfinite(lamp) else '')
             + f", masked {100 * e['mean_frac_masked']:.2f} %")
    if levels:
        _log('dark level per SCA (e/s): ' + ', '.join(
            f'{s}: {v[1]:.3f}' for s, v in sorted(levels.items())))


@roman_cmdlog.logged('roman-flat')
def main(argv=None):
    from roman_mast import parse_int_spec
    ap = argparse.ArgumentParser(
        prog='roman-flat', description=__doc__.split('\n\n')[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog='\n\n'.join(__doc__.split('\n\n')[1:]))
    ap.add_argument('inputs', nargs='*',
                    help='Local L2: folders (searched recursively for *_cal.asdf), '
                         'files or .txt lists. Default with --program: '
                         '$ROMAN_PHOT_OUTPUT_ROOT/<program>/l2 if it exists '
                         '(where roman-l1-batch puts calibrated darks).')
    ap.add_argument('--program', type=int, default=None,
                    help='APT program: its flats are read from MAST L2.')
    ap.add_argument('--pass', dest='pass_', type=int, default=None, metavar='PASS')
    ap.add_argument('--observation', type=int, default=None)
    ap.add_argument('--scas', default=None, help='e.g. 1-18 (default) or 1,4.')
    ap.add_argument('--no-darks', action='store_true',
                    help='Flats only (no WFI_IM_DARK, no dark subtraction).')
    ap.add_argument('--no-mast', action='store_true',
                    help='Local files only, even with --program.')
    ap.add_argument('--calibrate-darks', action='store_true',
                    help='First run roman-l1-batch (romancal) on the program\'s dark '
                         'ramps (WFI_IM_DARK) into --output-root, one SCA file at a '
                         'time; files already done are skipped. Needs romancal.')
    ap.add_argument('--output-root', default=os.environ.get('ROMAN_PHOT_OUTPUT_ROOT'),
                    help='Root for --calibrate-darks and the default dark folder '
                         '(default: $ROMAN_PHOT_OUTPUT_ROOT).')
    ap.add_argument('--l1-skip', default='', metavar='STEP[,STEP]',
                    help='romancal steps --calibrate-darks skips (e.g. refpix).')
    ap.add_argument('--scratch', default=None,
                    help='Where --calibrate-darks downloads the ramps (default $TMPDIR).')
    ap.add_argument('--out-dir', default='flat_stats', help='Output folder.')
    ap.add_argument('--workers', type=int, default=4,
                    help='Download threads (default 4; ~0.3 GB each).')
    ap.add_argument('--no-plot', action='store_true')
    ap.add_argument('--list', action='store_true',
                    help='Only list the files that would be measured.')
    args = ap.parse_args(argv)

    if args.program is None and not args.inputs:
        ap.error('give --program and/or local L2 inputs')
    scas = set(parse_int_spec(args.scas) or [])
    types = FLAT_TYPES + (() if args.no_darks else DARK_TYPES)
    inputs = list(args.inputs)
    if args.calibrate_darks and not args.no_darks:
        if args.program is None or not args.output_root:
            ap.error('--calibrate-darks needs --program and --output-root '
                     '(or $ROMAN_PHOT_OUTPUT_ROOT)')
        inputs.append(calibrate_darks(args, scas))
    elif not inputs and args.program is not None and args.output_root:
        l2 = os.path.join(os.path.expanduser(args.output_root),
                          f'{args.program:05d}', 'l2')
        if os.path.isdir(l2):
            _log(f'local L2 (darks): {l2}')
            inputs.append(l2)
    inputs = list(dict.fromkeys(inputs))

    mast = scan_mast(args, scas, types) if args.program is not None and not args.no_mast else []
    local = scan_local(inputs, args, scas, types) if inputs else []
    files = merge_files(mast, local)
    n_dark = len({f.exp_label for f in files if f.kind == 'dark'})
    n_flat = len({f.exp_label for f in files if f.kind == 'flat'})
    _log(f'{len(files)} SCA file(s): {n_flat} flat exposure(s), {n_dark} dark '
         f'exposure(s) ({len(mast)} on MAST, {len(local)} local)')
    if not args.no_darks and not n_dark:
        _log('no darks found: no dark subtraction (calibrate them with '
             '--calibrate-darks, or roman-l1-batch, and point at their L2 folder)')
    if args.list or not files:
        for f in files:
            print(f'{f.kind}\t{f.exp_type}\t{f.start}\t{f.source}\t{f.key}')
        return 0 if files else 1

    os.makedirs(args.out_dir, exist_ok=True)
    t0 = time.time()
    rows = measure(files, workers=args.workers)
    levels = add_dark_levels(rows)
    exps = exposure_rows(rows)
    p1 = os.path.join(args.out_dir, 'flat_sca_stats.csv')
    p2 = os.path.join(args.out_dir, 'flat_exposures.csv')
    write_csv(p1, rows, SCA_COLS)
    write_csv(p2, exps)
    _summary(exps, levels)
    n_fail = sum(r['state'] != 'ok' for r in rows)
    _log(f'{len(rows) - n_fail}/{len(rows)} SCA file(s) in {time.time() - t0:.0f}s → {p1}, {p2}')
    if not args.no_plot:
        import matplotlib
        matplotlib.use('Agg')
        p3 = plot_levels(os.path.join(args.out_dir, 'flat_levels.png'), exps, rows)
        if p3:
            _log(f'plot → {p3}')
    return 1 if n_fail == len(rows) else 0


if __name__ == '__main__':
    sys.exit(main())
