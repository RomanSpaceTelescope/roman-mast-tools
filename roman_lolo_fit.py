#!/usr/bin/env python
"""Lamp-on / lamp-off (LOLO) count-rate non-linearity fit on Roman WFI L2.

A LOLO set is a lamp-off observation of a star field (WFI_IMAGE) and one or
more lamp-on observations of the same field at the same pointing
(WFI_LOLO: the RCS LED adds a near-uniform pedestal). If the detector is
reciprocal, adding the pedestal adds the same rate to every pixel, faint or
bright. If not, the added rate depends on how bright the pixel already was.
Program 1024 (pass 27) is the precursor: per filter, 2 lamp-off exposures
then 2 lamp-on exposures; F106 has 4 lamp-on levels (LED counts 60, 300,
600, 1200).

Model (roman-lolo, RomanSpaceTelescope/roman-lolo, notebook LOLO_clean):
a power-law count-rate non-linearity (CRNL)

    S = S_cal * (s / S_cal)**alpha          (measured S, true rate s)

so with a true pedestal phi added,

    s      = S_cal * (S_off / S_cal)**(1/alpha)
    S_on   = S_cal * ((s + phi) / S_cal)**alpha
    Delta  = S_on - S_off                   (= phi for every pixel at alpha = 1)

alpha - 1 is the CRNL; (10**(alpha-1) - 1) * 100 is the % per decade of rate,
and (10**((alpha-1)*4.4) - 1) * 100 is the %/4.4dex normalization used
internally (fractional response change over ~4.4 dex of WFI dynamic range,
read-noise floor ~1 DN/s to saturation ~1e5 DN/s). S_cal (default 100 DN/s)
is only the rate where measured = true: changing it rescales phi, not alpha.

On real data the lamp is not uniform: phi = k * P(x, y), with P the smooth
map of Delta over source-free pixels (median in --box px boxes) and k one
fitted scale per lamp level. Two estimators, both fitted with alpha shared
across all lamp levels of a set (joint) and per level:

    pixel  every pixel with S_off/err > --snr-min and S_off > --rate-min:
           least squares on Delta (the roman-lolo per-pixel fit, with the
           pedestal map instead of a scalar).
    star   isolated stars, sum of Delta over a --aperture px circle vs the
           sum of the per-pixel model. Sub-pixel pointing or PSF changes
           between the on and off exposures move flux between pixels; the
           aperture sum does not care, the per-pixel fit does. A change of
           the stars' total flux between exposures (seen in F106 pass 27:
           bright stars ~0.5% faint in lamp-off exposure 1) enters both.

Both are sigma-clipped (5 sigma, robust), errors from the L2 err arrays,
scaled by sqrt(chi2/dof) when that is above 1. That chi2 is per pixel or
star; the binned chi2 (data bins about model bins, chi2_bin) is the one
that sees a misfit of the trend, and alpha_consistency tests whether the
per-level alphas allow one shared alpha. Two null tests use the same
binning: lamp-on exposure 2 minus 1 and lamp-off exposure 2 minus 1 (no
lamp change): whatever shows up there is not the lamp. exposure_flux.csv/
.png give the model-free star flux of every exposure relative to lamp-off
exposure 1, and with two lamp-off exposures the fit is repeated against
each one alone (off_exposure_fits; --off-exposure picks the main one).
Star centroid shifts
and width changes between the lamp-off and lamp-on observations are
reported too (shift_x/_y, width_change): they move flux between pixels,
which the pixel fit reads as non-linearity.

Inputs: local romancal L2 (`*_cal.asdf`, e.g. roman-l1-batch's
<root>/<program>/l2/; a folder, files, or a cal_files.txt), or MAST L2 with
--program. Lamp state comes from meta.rcs (active/led/counts) and
meta.exposure.type; sets are formed per pass and filter, each lamp-on
observation paired with the last lamp-off observation before it.

Outputs (--out-dir):

    lolo_files.csv                 every input file and its lamp state
    lolo_sets.csv                  one row per set: lamp-off + lamp-on observations
    <set>/sca_NN/fit.json          fits (per level, joint), per method
    <set>/sca_NN/bins.csv          binned Delta / pedestal vs rate, model, null test
    <set>/sca_NN/stars.csv         per star: position, flux, Delta sum, model
    <set>/sca_NN/lolo.png          response vs rate (pixel, star) + pedestal map
    <set>/sca_NN/images.png        off / on / Δ / P, one row per level (notebook §2)
    <set>/sca_NN/pedestal_resid.png cell median / map − 1 heatmap per level (§2b)
    <set>/sca_NN/rl_plots.png      roman-lolo Plot 1 + Plot 2, per level (§3)
    <set>/sca_NN/stars.png         per-star ratio vs flux + spatial scatter (§4b)
    <set>/sca_NN/exposure_flux.csv/.png  star flux per exposure vs lamp-off 1
    <set>/sca_NN/joint_money.png   joint fit, model per level, both chi2
    <set>/sca_NN/delta_minus_pedestal_counts<N>.fits
                                    Δ − k·P (DN/s), per lamp level: residual
                                    structure vs rate is the CRNL signal
    lolo_summary.csv               (report) one row per set, SCA, level, method
    lolo_alpha.png                 (report) CRNL per filter and vs pedestal
    lolo_focal_plane.png           (report) 18-SCA at-a-glance focal-plane overview

Usage
-----
    roman-lolo list /data/phot/01024/l2                    # sets found
    roman-lolo run /data/phot/01024/l2 --out-dir lolo --scas 1 --filter F106
    roman-lolo run /data/phot/01024/l2 --out-dir lolo --workers 4
    roman-lolo run --program 1024 --pass 27 --out-dir lolo  # MAST L2 (none yet)
    roman-lolo report lolo

    # SLURM: one array task per (set, SCA) unit; `list` prints the count
    roman-lolo list DIR --out-dir lolo                     # -> lolo/lolo_files.csv
    sbatch --array=0-125 slurm/run_tool.sbatch roman-lolo run --inventory \
        lolo/lolo_files.csv --out-dir lolo --slurm-array
    sbatch slurm/run_tool.sbatch roman-lolo report lolo

The notebook notebooks/lolo_exploration.ipynb walks through one SCA and
filter with the same functions.
"""

import argparse
import csv
import glob
import json
import os
import re
import sys
import time
from dataclasses import dataclass, asdict, field
from typing import List, Optional

import numpy as np

import roman_cmdlog

S_CAL_DEFAULT = 100.0           # DN/s
_BINS = 20

# roman_datamodels.dqflags.pixel values (kept literal: the reader also works
# without roman_datamodels installed). JUMP_DET is not here: it marks the
# cores of bright stars, whose rates are fine.
DQ_BITS = {'DO_NOT_USE': 1, 'SATURATED': 2, 'GW_AFFECTED_DATA': 16,
           'OUTLIER': 128, 'DEAD': 1024, 'HOT': 2048, 'NONLINEAR': 65536,
           'NO_FLAT_FIELD': 262144, 'NO_GAIN_VALUE': 524288,
           'NO_LIN_CORR': 1048576, 'NO_SAT_CHECK': 2097152,
           'REFERENCE_PIXEL': 2147483648}
BAD_DQ = int(sum(DQ_BITS.values()))


def _log(msg):
    print(f'[lolo] {msg}', file=sys.stderr, flush=True)


# ---------------------------------------------------------------------------
# Model
# ---------------------------------------------------------------------------

def true_rate(S, alpha, s_cal=S_CAL_DEFAULT):
    """Measured rate -> true rate for S = s_cal * (s / s_cal)**alpha."""
    return s_cal * (np.maximum(S, 1e-6) / s_cal) ** (1.0 / alpha)


def measured_rate(s, alpha, s_cal=S_CAL_DEFAULT):
    return s_cal * (np.maximum(s, 1e-6) / s_cal) ** alpha


def delta_model(S_off, phi, alpha, s_cal=S_CAL_DEFAULT):
    """Lamp-on minus lamp-off for a pixel measured at S_off, true pedestal phi."""
    return measured_rate(true_rate(S_off, alpha, s_cal) + phi, alpha, s_cal) - S_off


def ratio_model(S_off, phi, alpha, s_cal=S_CAL_DEFAULT):
    """roman-lolo's observable R = S_on / S_off = (1 + phi / s)**alpha."""
    return (1.0 + phi / true_rate(S_off, alpha, s_cal)) ** alpha


def crnl_pct_per_dex(alpha):
    return (10.0 ** (np.asarray(alpha) - 1.0) - 1.0) * 100.0


# Internal normalization: fractional response change over 4.4 dex of WFI
# dynamic range (saturation ~1e5 DN/s to read-noise ~1e0.6 DN/s).
_DEX_4P4 = 4.4


def crnl_pct_per_4p4dex(alpha):
    return (10.0 ** ((np.asarray(alpha) - 1.0) * _DEX_4P4) - 1.0) * 100.0


def simulate_pair(s_true, P, alpha, *, k=1.0, s_cal=S_CAL_DEFAULT,
                  exptime=145.0, gain=1.8, read_noise=0.07, seed=1):
    """(S_off, err_off, S_on, err_on) for a true-rate image s_true (DN/s)
    and pedestal k * P, with Poisson (gain e/DN) + rate read noise (DN/s).
    For checking that the fit returns the alpha it was given."""
    rng = np.random.default_rng(seed)
    out = []
    for ped in (0.0, k * P):
        S = measured_rate(s_true + ped, alpha, s_cal)
        sig = np.sqrt(np.maximum(S, 0) / (gain * exptime) + read_noise ** 2)
        out += [(S + rng.normal(size=S.shape) * sig).astype(np.float32),
                sig.astype(np.float32)]
    return tuple(out)


# ---------------------------------------------------------------------------
# Inventory: files, lamp state, sets
# ---------------------------------------------------------------------------

_NAME_RE = re.compile(r'r(\d{19})_(\d{4})_wfi(\d{2})_([a-z0-9]+)_cal', re.I)


@dataclass
class FileInfo:
    key: str                    # local path, or MAST filename
    source: str                 # 'local' | 'mast'
    visit_id: str
    exposure: int
    sca: int
    filter: str
    exp_type: str
    rcs_active: bool
    led: str = ''
    counts: Optional[int] = None
    exptime: float = float('nan')
    start: str = ''

    @property
    def lamp(self):
        if self.filter in ('DARK', '') or 'DARK' in self.exp_type:
            return None
        if self.rcs_active or self.exp_type == 'WFI_LOLO':
            return 'on'
        if self.exp_type == 'WFI_IMAGE':
            return 'off'
        return None


def _m(node, path, default=None):
    """meta lookup that works on roman_datamodels nodes and plain dicts."""
    cur = node
    for part in path.split('.'):
        if cur is None:
            return default
        try:
            cur = cur[part]
        except (KeyError, TypeError, IndexError):
            cur = getattr(cur, part, None)
    return default if cur is None else cur


def _as_bool(v):
    if isinstance(v, str):
        return v.strip().upper() in ('T', 'TRUE', '1', 'Y', 'YES')
    return bool(v) if v is not None else False


def _led(v):
    v = str(v if v is not None else '').strip()
    return '' if v in ('None', 'N/A', '--') else v


def _as_int(v):
    try:
        return int(v)
    except (TypeError, ValueError):
        return None


def read_local_info(path):
    """FileInfo from a local L2 ASDF (header only), filename as fallback."""
    import asdf
    m = _NAME_RE.search(os.path.basename(path))
    with asdf.open(path, lazy_load=True, memmap=False) as af:
        meta = af.tree['roman']['meta']
        vid = str(_m(meta, 'observation.visit_id', m[1] if m else ''))
        det = str(_m(meta, 'instrument.detector', f'WFI{m[3]}' if m else 'WFI00'))
        return FileInfo(
            key=os.path.abspath(path), source='local', visit_id=vid,
            exposure=int(_m(meta, 'observation.exposure', int(m[2]) if m else 0)),
            sca=int(re.sub(r'\D', '', det) or 0),
            filter=str(_m(meta, 'instrument.optical_element',
                          m[4] if m else '')).upper(),
            exp_type=str(_m(meta, 'exposure.type', '')),
            rcs_active=_as_bool(_m(meta, 'rcs.active', False)),
            led=_led(_m(meta, 'rcs.led', '')),
            counts=_as_int(_m(meta, 'rcs.counts')),
            exptime=float(_m(meta, 'exposure.exposure_time', np.nan)),
            start=str(_m(meta, 'exposure.start_time', '')))


def local_paths(inputs):
    """Folders (searched recursively for *_cal.asdf), files, or .txt lists."""
    out = []
    for p in inputs:
        if os.path.isdir(p):
            out += sorted(glob.glob(os.path.join(p, '**', '*_cal.asdf'),
                                    recursive=True))
        elif p.endswith('.txt'):
            with open(p) as f:
                for line in f:
                    line = line.strip()
                    if not line or line.startswith('#'):
                        continue
                    if '://' in line:
                        _log(f'skipping URI (local files only): {line}')
                        continue
                    out.append(line)
        else:
            out.append(p)
    return list(dict.fromkeys(out))


def scan_local(inputs, *, scas=None, filters=None):
    infos = []
    for p in local_paths(inputs):
        m = _NAME_RE.search(os.path.basename(p))
        if m and scas and int(m[3]) not in scas:
            continue
        if m and filters and m[4].upper() not in filters:
            continue
        try:
            infos.append(read_local_info(p))
        except Exception as e:      # unreadable / not a Roman L2 file
            _log(f'skipping {p}: {type(e).__name__}: {e}')
    return infos


def scan_mast(program, *, pass_=None, scas=None, filters=None):
    """FileInfo for every L2 cal file of a program on MAST (one query per
    SCA when --scas is given; MAST takes at most 4 filters per search)."""
    import roman_mast
    missions = roman_mast.connect()
    cols = ['fileSetName', 'visit_id', 'detector', 'optical_element',
            'exposure_type', 'active', 'led', 'counts', 'exposure_time',
            'exposure_start_time']
    searches = []
    for det in (scas or [None]):
        s = {'program': int(program), 'product_type': 'l2'}
        if pass_ is not None:
            s['pass'] = int(pass_)
        if det is not None:
            s['detector'] = f'WFI{int(det):02d}'
        searches.append(s)
    infos = []
    for s in searches:
        tab = roman_mast._query_criteria_paginated(missions, s, select_cols=cols)
        for r in tab:
            fs = str(r['fileSetName'])
            m = _NAME_RE.search(fs + '_cal')
            if not m:
                continue
            fi = FileInfo(
                key=fs + '_cal.asdf', source='mast', visit_id=str(r['visit_id']),
                exposure=int(m[2]), sca=int(m[3]),
                filter=str(r['optical_element']).upper(),
                exp_type=str(r['exposure_type']),
                rcs_active=_as_bool(r['active']),
                led=_led(r['led']),
                counts=_as_int(r['counts']),
                exptime=float(r['exposure_time']),
                start=str(r['exposure_start_time']))
            if filters and fi.filter not in filters:
                continue
            infos.append(fi)
    return infos


@dataclass
class LoloSet:
    label: str
    filter: str
    off_visit: str
    on_visits: List[str]
    files: List[FileInfo] = field(default_factory=list)

    def scas(self):
        off = {f.sca for f in self.files if f.visit_id == self.off_visit}
        on = {f.sca for f in self.files if f.visit_id in self.on_visits}
        return sorted(off & on)

    def exposures(self, visit_id, sca):
        return sorted((f for f in self.files
                       if f.visit_id == visit_id and f.sca == sca),
                      key=lambda f: f.exposure)


def find_sets(infos):
    """Group lamp-off and lamp-on observations per pass and filter; each
    lamp-on observation goes with the last lamp-off one that started before
    it (else the nearest)."""
    by_key = {}
    for f in infos:
        if f.lamp is None:
            continue
        by_key.setdefault((f.visit_id[:10], f.filter), []).append(f)
    sets = []
    for (pass_id, filt), files in sorted(by_key.items()):
        start = {}
        for f in files:
            start[f.visit_id] = min(start.get(f.visit_id, f.start), f.start)
        offs = sorted({f.visit_id for f in files if f.lamp == 'off'},
                      key=lambda v: start[v])
        ons = sorted({f.visit_id for f in files if f.lamp == 'on'},
                     key=lambda v: start[v])
        if not offs or not ons:
            continue
        pairs = {}
        for on in ons:
            before = [v for v in offs if start[v] <= start[on]]
            off = before[-1] if before else offs[0]
            pairs.setdefault(off, []).append(on)
        for off, on_list in pairs.items():
            keep = {off, *on_list}
            sets.append(LoloSet(
                label=f'{off}_{filt.lower()}', filter=filt, off_visit=off,
                on_visits=on_list,
                files=[f for f in files if f.visit_id in keep]))
    return sets


def units(sets, *, set_labels=None):
    """[(set, sca)] in a stable order: the SLURM task index runs over this."""
    out = []
    for s in sets:
        if set_labels and s.label not in set_labels:
            continue
        out += [(s, sca) for sca in s.scas()]
    return out


def read_inventory(path):
    """FileInfo list from a lolo_files.csv written by `list`/`run`."""
    out = []
    with open(path, newline='') as f:
        for r in csv.DictReader(f):
            out.append(FileInfo(
                key=r['key'], source=r['source'], visit_id=r['visit_id'],
                exposure=int(r['exposure']), sca=int(r['sca']), filter=r['filter'],
                exp_type=r['exp_type'], rcs_active=_as_bool(r['rcs_active']),
                led=r['led'], counts=_as_int(r['counts']),
                exptime=float(r['exptime'] or 'nan'), start=r['start']))
    return out


def _replace_write(path, write):
    tmp = f'{path}.tmp{os.getpid()}'
    with open(tmp, 'w', newline='') as f:
        write(f)
    os.replace(tmp, path)


def write_inventory(out_dir, infos, sets):
    """lolo_files.csv + lolo_sets.csv (atomic: array tasks all write them)."""
    os.makedirs(out_dir, exist_ok=True)

    def files(f):
        w = csv.writer(f)
        w.writerow([fl.name for fl in FileInfo.__dataclass_fields__.values()]
                   + ['lamp'])
        for fi in sorted(infos, key=lambda x: (x.visit_id, x.exposure, x.sca)):
            w.writerow(list(asdict(fi).values()) + [fi.lamp or ''])

    def set_rows(f):
        w = csv.writer(f)
        w.writerow(['set', 'filter', 'off_visit', 'on_visits', 'led', 'counts',
                    'n_scas'])
        for s in sets:
            lev = [s.exposures(v, s.scas()[0])[0] if s.scas() else None
                   for v in s.on_visits]
            w.writerow([s.label, s.filter, s.off_visit, ' '.join(s.on_visits),
                        ' '.join(str(e.led) for e in lev if e),
                        ' '.join(str(e.counts) for e in lev if e),
                        len(s.scas())])

    _replace_write(os.path.join(out_dir, 'lolo_files.csv'), files)
    _replace_write(os.path.join(out_dir, 'lolo_sets.csv'), set_rows)


# ---------------------------------------------------------------------------
# Arrays
# ---------------------------------------------------------------------------

def read_arrays(fi, missions=None, image='data', jumps='clip'):
    """(data, err, dq) of one L2 file as float32/float32/uint32.

    image='dumo' returns data + dumo (the uniform-weight ramp fit, via
    roman_dumo.uniform_delta with `jumps`); err and dq stay those of data."""
    dumo = None
    if fi.source == 'local':
        import asdf
        with asdf.open(fi.key, lazy_load=True, memmap=False) as af:
            r = af.tree['roman']
            d = np.array(r['data'], dtype=np.float32)
            e = np.array(r['err'], dtype=np.float32)
            q = np.array(r['dq'], dtype=np.uint32)
            if image == 'dumo':
                if 'dumo' not in r:
                    raise RuntimeError(f'{fi.key} has no dumo array')
                dumo = np.array(r['dumo'], dtype=np.float32)
    else:
        import roman_fits
        from roman_mast import close_streams
        _, dm = roman_fits._stream_one_sca(
            fi.sca, fi.key, missions,
            extra_attrs=('dumo',) if image == 'dumo' else ())
        if dm is None:
            raise RuntimeError(f'could not stream {fi.key} from MAST')
        try:
            d = np.array(dm.data, dtype=np.float32)
            e = np.array(dm.err, dtype=np.float32)
            q = np.array(dm.dq, dtype=np.uint32)
            if image == 'dumo':
                dumo = np.array(dm.dumo, dtype=np.float32)
        finally:
            close_streams({fi.sca: dm})
    if dumo is not None:
        from roman_dumo import uniform_delta
        delta, _, _ = uniform_delta(d, dumo, q, e, jumps=jumps)
        d = d + delta
    return d, e, q


@dataclass
class Obs:
    """One observation on one SCA: mean of its exposures."""
    visit_id: str
    data: np.ndarray
    err: np.ndarray
    dq: np.ndarray
    n_exp: int
    first: Optional[tuple] = None           # (data, err) of exposures 1, 2
    second: Optional[tuple] = None
    led: str = ''
    counts: Optional[int] = None
    exptime: float = float('nan')


def load_obs(files, missions=None, keep_pair=False, image='data', jumps='clip'):
    data = var = dq = None
    first = second = None
    for i, fi in enumerate(files):
        d, e, q = read_arrays(fi, missions, image, jumps)
        if keep_pair and i == 0:
            first = (d.copy(), e.copy())
        if keep_pair and i == 1:
            second = (d.copy(), e.copy())
        if data is None:
            data, var, dq = d.astype(np.float64), e.astype(np.float64) ** 2, q
        else:
            data += d
            var += e.astype(np.float64) ** 2
            dq |= q
    n = len(files)
    return Obs(visit_id=files[0].visit_id, data=(data / n).astype(np.float32),
               err=(np.sqrt(var) / n).astype(np.float32), dq=dq, n_exp=n,
               first=first, second=second, led=files[0].led,
               counts=files[0].counts, exptime=files[0].exptime)


# ---------------------------------------------------------------------------
# Pedestal map, pixel and star selections
# ---------------------------------------------------------------------------

def bad_mask(*dqs):
    m = np.zeros(dqs[0].shape, bool)
    for q in dqs:
        m |= (q & BAD_DQ) != 0
    return m


def source_mask(S_off, err_off, bad, *, nsig=3.0, grow=2):
    """Pixels with sky-subtracted S_off above nsig * err, grown by `grow` px."""
    from scipy import ndimage
    sky = float(np.nanmedian(S_off[~bad]))
    src = ((S_off - sky) > nsig * err_off) & ~bad
    if grow:
        src = ndimage.binary_dilation(src, iterations=grow)
    return src, sky


def _cell_medians(img, mask, cell):
    ny, nx = (img.shape[0] // cell) * cell, (img.shape[1] // cell) * cell
    a = np.where(mask, np.nan, img)[:ny, :nx].reshape(ny // cell, cell, nx // cell, cell)
    a = a.transpose(0, 2, 1, 3).reshape(ny // cell, nx // cell, -1)
    frac = np.isfinite(a).mean(-1)
    with np.errstate(all='ignore'):
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)
            med = np.nanmedian(a, axis=-1)
    yc = (np.arange(ny // cell) + 0.5) * cell - 0.5
    xc = (np.arange(nx // cell) + 0.5) * cell - 0.5
    return med, frac, yc, xc


def _poly_terms(x, y, deg):
    return np.stack([x ** i * y ** j for i in range(deg + 1)
                     for j in range(deg + 1 - i)], -1)


def pedestal_map(delta, mask, *, kind='poly', deg=4, cell=32, box=128,
                 channels=False):
    """Smooth map of Delta = on - off over unmasked (source-free) pixels.

    kind='poly': median of each cell x cell block (blocks at least a quarter
    unmasked), then a 2-D polynomial of degree `deg` fitted to them (3-sigma
    clipped twice). kind='box': photutils Background2D medians in box x box
    cells, 3x3 filtered and interpolated. Returns (map, rms of the cell
    medians about the map relative to its median: lamp structure the map
    does not follow). channels=True adds one offset per 128-column readout
    channel (median of Delta - map over the channel's unmasked pixels):
    bias steps between exposures show up there as stripes."""
    ny, nx = delta.shape
    bad = mask | ~np.isfinite(delta)
    med, frac, yc, xc = _cell_medians(delta, bad, cell)
    if kind == 'box':
        from astropy.stats import SigmaClip
        from photutils.background import Background2D, MedianBackground
        d = np.where(np.isfinite(delta), delta, 0.0).astype(np.float32)
        P = Background2D(d, box, mask=bad, filter_size=3,
                         sigma_clip=SigmaClip(sigma=3.0),
                         bkg_estimator=MedianBackground(),
                         exclude_percentile=50).background.astype(np.float32)
    else:
        Y, X = np.meshgrid(yc, xc, indexing='ij')
        ok = (frac >= 0.25) & np.isfinite(med)
        u, v = 2 * X / (nx - 1) - 1, 2 * Y / (ny - 1) - 1
        A = _poly_terms(u[ok], v[ok], deg)
        z = med[ok]
        use = np.ones(len(z), bool)
        for _ in range(3):
            coef, *_ = np.linalg.lstsq(A[use], z[use], rcond=None)
            r = z - A @ coef
            sd = 1.4826 * np.median(np.abs(r[use] - np.median(r[use])))
            use = np.abs(r) < 3 * max(sd, 1e-12)
        uu = (2 * np.arange(nx) / (nx - 1) - 1).astype(np.float64)
        vv = (2 * np.arange(ny) / (ny - 1) - 1).astype(np.float64)
        P = np.zeros((ny, nx), np.float32)
        t = 0
        for i in range(deg + 1):
            for j in range(deg + 1 - i):
                P += (coef[t] * np.outer(vv ** j, uu ** i)).astype(np.float32)
                t += 1
    if channels:
        for x0 in range(0, nx, 128):
            sl = np.s_[:, x0:x0 + 128]
            ok = ~bad[sl]
            if ok.sum() > 1000:
                P[sl] += np.float32(np.median((delta[sl] - P[sl])[ok]))
    Pc = P[np.clip(np.round(yc).astype(int), 0, ny - 1)][:, np.clip(
        np.round(xc).astype(int), 0, nx - 1)]
    ok = (frac >= 0.25) & np.isfinite(med)
    rel = med[ok] / Pc[ok] - 1
    rms = float(1.4826 * np.median(np.abs(rel - np.median(rel)))) if ok.any() else np.nan
    return P, rms


def aperture_offsets(r):
    n = int(np.ceil(r))
    yy, xx = np.mgrid[-n:n + 1, -n:n + 1]
    keep = xx ** 2 + yy ** 2 <= r * r
    return yy[keep], xx[keep]


def find_stars(S_off, err_off, bad, sky, *, r=3.0, nsig=10.0, isolation=None,
               max_stars=20000):
    """Isolated local maxima of the lamp-off image whose aperture has no bad
    pixel. Returns (y, x) integer arrays."""
    from photutils.detection import find_peaks
    from scipy.spatial import cKDTree
    img = np.where(bad | ~np.isfinite(S_off), 0.0, S_off - sky)
    thr = nsig * float(np.nanmedian(err_off[~bad]))
    tab = find_peaks(img, thr, box_size=5, border_width=int(np.ceil(r)) + 2)
    if tab is None or len(tab) == 0:
        return np.zeros(0, int), np.zeros(0, int)
    y = np.asarray(tab['y_peak'], int)
    x = np.asarray(tab['x_peak'], int)
    iso = isolation if isolation is not None else 2 * r + 1
    tree = cKDTree(np.c_[x, y])
    nn = np.array([len(v) for v in tree.query_ball_point(np.c_[x, y], iso)])
    keep = nn == 1
    dy, dx = aperture_offsets(r)
    clean = ~bad[y[:, None] + dy[None], x[:, None] + dx[None]].any(1)
    keep &= clean
    y, x = y[keep], x[keep]
    if len(y) > max_stars:
        order = np.argsort(-S_off[y, x])[:max_stars]
        y, x = y[order], x[order]
    return y, x


def gather(img, y, x, dy, dx):
    return img[y[:, None] + dy[None], x[:, None] + dx[None]].astype(np.float64)


def star_moments(stamps, dy, dx):
    """Flux-weighted centroid offsets and mean r^2 (px^2) per stamp row."""
    f = stamps.sum(1)
    cx = (stamps * dx).sum(1) / f
    cy = (stamps * dy).sum(1) / f
    r2 = (stamps * ((dx - cx[:, None]) ** 2 + (dy - cy[:, None]) ** 2)).sum(1) / f
    return cx, cy, r2


def image_motion(off_img, on_img, P, sky, sy, sx, dy, dx, n=500):
    """How the stars moved or changed shape from lamp-off to lamp-on: median
    centroid shift (px) and fractional change of the second moment, over
    the n brightest stars (pedestal and sky removed from the lamp-on
    stamps). Non-zero values move flux between pixels, which the per-pixel
    fit reads as non-linearity and the star fit does not."""
    if len(sy) < 10:
        return {}
    a = gather(off_img, sy, sx, dy, dx) - sky
    order = np.argsort(-a.sum(1))[:n]
    a = a[order]
    b = (gather(on_img, sy[order], sx[order], dy, dx)
         - gather(P, sy[order], sx[order], dy, dx) - sky)
    ax_, ay_, ar = star_moments(a, dy, dx)
    bx_, by_, br = star_moments(b, dy, dx)
    out = {}
    for k, v in (('shift_x', bx_ - ax_), ('shift_y', by_ - ay_),
                 ('width_change', br / ar - 1)):
        med, err = _robust(v)
        out[k], out[k + '_err'] = float(med), float(err)
    return out


# ---------------------------------------------------------------------------
# Fit
# ---------------------------------------------------------------------------

def true_pedestal(P, sky, alpha, k=1.0, s_cal=S_CAL_DEFAULT):
    """True pedestal behind a pedestal map measured on the sky: the rate
    that, added to the true sky, gives sky + P measured. Equals k * P at
    alpha = 1; k absorbs the overall lamp scale."""
    return k * (true_rate(sky + P, alpha, s_cal) - true_rate(sky, alpha, s_cal))


def _block_model(b, alpha, k, s_cal):
    phi = true_pedestal(b['P'], b.get('sky', 0.0), alpha, k, s_cal)
    d = delta_model(b['S'], phi, alpha, s_cal)
    return d if b['kind'] == 'pixel' else d.sum(1)


def fit_lolo(blocks, *, s_cal=S_CAL_DEFAULT, clip=5.0, n_iter=3,
             alpha_bounds=(0.9, 1.1)):
    """Fit one alpha shared by every block plus one pedestal scale k per
    block. A block is one lamp level: dict(kind='pixel'|'star', S=S_off
    (N,) or (N, npix), P=pedestal map at the same pixels, D=observed Delta
    (N,), sig=its error (N,)). Robust sigma clipping at `clip`.

    Returns dict(alpha, alpha_err, k, k_err, chi2r, n, n_clip, crnl_pct_dex,
    keep=[mask per block])."""
    from scipy.optimize import least_squares
    L = len(blocks)
    keep = [np.isfinite(b['D']) & np.isfinite(b['sig']) & (b['sig'] > 0)
            for b in blocks]
    x0 = np.r_[1.0, [max(np.nanmedian(b['D'][kp] / (b['P'] if b['P'].ndim == 1
                                                      else b['P'].sum(1))[kp]), 1e-3)
                     if kp.any() else 1.0 for b, kp in zip(blocks, keep)]]
    lo = np.r_[alpha_bounds[0], np.full(L, 1e-4)]
    hi = np.r_[alpha_bounds[1], np.full(L, 1e4)]
    x0 = np.clip(x0, lo * 1.0001, hi * 0.9999)
    res = None
    for it in range(n_iter + 1):
        if not any(kp.sum() > 2 for kp in keep):
            break
        sub = [{**b, 'S': b['S'][kp], 'P': b['P'][kp], 'D': b['D'][kp],
                'sig': b['sig'][kp]} for b, kp in zip(blocks, keep)]

        def resid(th):
            return np.concatenate([(b['D'] - _block_model(b, th[0], th[1 + j], s_cal))
                                   / b['sig'] for j, b in enumerate(sub)])

        res = least_squares(resid, x0, bounds=(lo, hi), method='trf',
                            x_scale='jac')
        x0 = res.x
        if it == n_iter:
            break
        changed = False
        for j, b in enumerate(blocks):
            pull = (b['D'] - _block_model(b, x0[0], x0[1 + j], s_cal)) / b['sig']
            ok = np.isfinite(pull)
            if not keep[j].any():
                continue
            mad = 1.4826 * np.nanmedian(np.abs(pull[keep[j]]
                                               - np.nanmedian(pull[keep[j]])))
            new = ok & (np.abs(pull - np.nanmedian(pull[keep[j]]))
                        < clip * max(mad, 1e-12))
            new &= np.isfinite(b['D']) & (b['sig'] > 0)
            changed |= bool((new != keep[j]).any())
            keep[j] = new
        if not changed:
            break
    if res is None:
        return None
    n = int(sum(kp.sum() for kp in keep))
    dof = max(n - len(x0), 1)
    chi2 = float(np.sum(res.fun ** 2))
    try:
        cov = np.linalg.inv(res.jac.T @ res.jac) * max(chi2 / dof, 1.0)
        perr = np.sqrt(np.diag(cov))
        corr = float(cov[0, 1] / (perr[0] * perr[1])) if L else float('nan')
    except np.linalg.LinAlgError:
        perr = np.full(len(x0), np.nan)
        corr = float('nan')
    n_all = int(sum(np.isfinite(b['D']).sum() for b in blocks))
    return {'alpha': float(x0[0]), 'alpha_err': float(perr[0]),
            'crnl_pct_dex': float(crnl_pct_per_dex(x0[0])),
            'crnl_pct_dex_err': float(np.log(10) * 10 ** (x0[0] - 1) * perr[0] * 100),
            'crnl_pct_4p4dex': float(crnl_pct_per_4p4dex(x0[0])),
            'crnl_pct_4p4dex_err': float(np.log(10) * _DEX_4P4
                                         * 10 ** ((x0[0] - 1) * _DEX_4P4)
                                         * perr[0] * 100),
            'k': [float(v) for v in x0[1:]], 'k_err': [float(v) for v in perr[1:]],
            'corr_alpha_k': corr, 'chi2r': chi2 / dof, 'n': n,
            'n_clip': n_all - n, 'success': bool(res.success), 'keep': keep}


def _robust(v):
    v = v[np.isfinite(v)]
    if len(v) < 5:
        return np.nan, np.nan
    med = float(np.median(v))
    mad = 1.4826 * float(np.median(np.abs(v - med)))
    return med, 1.2533 * mad / np.sqrt(len(v))


def binned(x, g, *, edges):
    idx = np.digitize(x, edges) - 1
    rows = []
    for i in range(len(edges) - 1):
        sel = idx == i
        med, err = _robust(g[sel]) if sel.sum() >= 5 else (np.nan, np.nan)
        rows.append((edges[i], edges[i + 1],
                     float(np.median(x[sel])) if sel.any() else np.nan,
                     int(sel.sum()), med, err))
    return rows


# ---------------------------------------------------------------------------
# One (set, SCA) unit
# ---------------------------------------------------------------------------

@dataclass
class Params:
    s_cal: float = S_CAL_DEFAULT
    snr_min: float = 10.0
    rate_min: float = 1.0
    pedestal: str = 'poly'
    deg: int = 4
    channels: bool = False
    box: int = 128
    aperture: float = 3.0
    star_nsig: float = 10.0
    max_pixels: int = 400_000
    clip: float = 5.0
    seed: int = 0
    # Mask pixels whose local (32-px cell) |(delta - P) / P| exceeds this
    # fraction. 0 disables the cut (default). Experiments on SCAs 9 and 18
    # show the LED illumination there has a ~2% residual the polynomial
    # can't follow, but masking the bright regions removes ~75% of the
    # pixels and biases alpha toward whatever subset survives. Those SCAs
    # need a different pedestal model (per-level, not shared), not a mask.
    max_pedestal_resid: float = 0.0
    # Drop stars whose aperture pixels have a bad DQ (incl. SATURATED) in
    # the brightest lamp-on exposure of the set, so the same star sample is
    # usable at every lamp level. Protects against stars that saturate only
    # at the top pedestal.
    sat_check_max_pedestal: bool = True
    # Reuse a pedestal shape fitted at a moderate-flux lamp level (lowest
    # P_cell_rms) across all levels: P_j(x,y) = amp_j * shape(x,y). Off by
    # default: on SCAs 9 and 18 the LED illumination shape varies with
    # intensity, so a shared shape is wrong model. Opt in when you have
    # evidence the lamp shape is stable.
    shared_pedestal_shape: bool = False
    # Which lamp-off exposure Delta is taken against when there are two:
    # 'both' (default; each in turn, the other one selects), '1' or '2'
    # (Delta against that exposure, the other one selects). F106 pass 27:
    # bright stars are ~0.5% fainter in lamp-off exposure 1 than in every
    # later exposure, lamp-off 2 included, which 'both' reads as CRNL.
    off_exposure: str = 'both'
    # With two lamp-off exposures, also fit with each one alone as the
    # reference and report those alphas (fit.json 'off_exposure_fits').
    compare_off_exposures: bool = True
    # Image fitted: 'data' or 'dumo' (= data + dumo, the uniform-weight ramp fit).
    image: str = 'data'
    dumo_jumps: str = 'clip'


def write_delta_minus_pedestal_fits(path, delta, P, k, alpha, lv_info,
                                     counts, led, visit_id, off_visit, filter_,
                                     sca):
    """FITS of Δ − k·P (pedestal-subtracted lamp-on minus lamp-off), DN/s.
    Residual should be ~0 if the lamp map is right and the detector is
    reciprocal; its structure vs rate is the CRNL signal."""
    from astropy.io import fits
    hdr = fits.Header()
    hdr['BUNIT'] = 'DN/s'
    hdr['FILTER'] = filter_
    hdr['SCA'] = sca
    hdr['OFFVISIT'] = off_visit
    hdr['ONVISIT'] = visit_id
    hdr['LED'] = str(led)
    hdr['COUNTS'] = (counts if counts is not None else 0)
    hdr['K'] = float(k)
    hdr['ALPHA'] = float(alpha)
    hdr['PHI_MED'] = float(lv_info.get('P_median', np.nan))
    hdr['SKY_OFF'] = float(lv_info.get('sky_off', np.nan))
    hdr['COMMENT'] = 'Image = (lamp_on - lamp_off) - k*P, DN/s'
    img = (delta - k * P).astype(np.float32)
    fits.PrimaryHDU(data=img, header=hdr).writeto(path, overwrite=True)


def level_blocks(off, on, p, rng, *, sat_dq=None, pedestal_shape=None):
    """Pixel and star blocks (plus what the plots/bins need) for one level.

    Selecting pixels on S_off/err and fitting Delta = on - off with the same
    S_off ties the selection to the noise in Delta (pixels that scatter up
    in the lamp-off frame pass the cut and have a low Delta), which biases
    alpha up. With two lamp-off exposures the selection and the model use
    one and Delta uses the other, both ways round ('split'); the two halves
    share the lamp-on noise, so each point's error is inflated by
    sqrt(1 + rho), rho = var_on / (var_on + var_off). The null test is
    lamp-on exposure 2 minus 1 (no lamp change, independent of the lamp-off
    noise), divided by the same pedestal.

    `sat_dq`: optional DQ array of the brightest lamp-on observation of the
    set. When given, stars whose aperture touches a BAD_DQ pixel in that
    DQ are excluded, so the same star sample is usable at every lamp level.
    `pedestal_shape`: optional (shape(x,y), p_rms) tuple of a template
    pedestal normalised to its median (so median(shape) = 1). When given,
    the per-level pedestal map is amp * shape with amp fit by a 3-sigma
    clipped median of delta / shape; the polynomial fit is skipped."""
    delta = on.data - off.data
    bad = bad_mask(off.dq, on.dq) | ~np.isfinite(delta) | ~np.isfinite(off.data)
    src, sky = source_mask(off.data, off.err, bad)
    if pedestal_shape is None:
        P, p_rms = pedestal_map(delta, bad | src, kind=p.pedestal, deg=p.deg,
                                box=p.box, channels=p.channels)
    else:
        shape, _ = pedestal_shape
        # Clipped-median amplitude: amp = median(delta / shape) over
        # unmasked pixels where the shape is positive.
        ok = ~(bad | src) & np.isfinite(delta) & (shape > 0)
        if ok.sum() < 1000:
            P, p_rms = pedestal_map(delta, bad | src, kind=p.pedestal,
                                    deg=p.deg, box=p.box, channels=p.channels)
        else:
            ratio = (delta[ok] / shape[ok]).astype(np.float64)
            med = float(np.median(ratio))
            mad = 1.4826 * float(np.median(np.abs(ratio - med)))
            kp = np.abs(ratio - med) < 3.0 * max(mad, 1e-12)
            amp = float(np.median(ratio[kp]))
            P = (amp * shape).astype(np.float32)
            # Residual rms of the shape fit, same definition as pedestal_map.
            cell = 32
            med32, frac32, yc32, xc32 = _cell_medians(delta, bad | src, cell)
            Pc = P[np.clip(np.round(yc32).astype(int), 0, P.shape[0] - 1)][
                :, np.clip(np.round(xc32).astype(int), 0, P.shape[1] - 1)]
            ok32 = (frac32 >= 0.25) & np.isfinite(med32) & (Pc > 0)
            rel = (med32[ok32] / Pc[ok32] - 1) if ok32.any() else np.array([])
            p_rms = (float(1.4826 * np.median(np.abs(rel - np.median(rel))))
                     if len(rel) else float('nan'))
    delta_full = delta        # keep for FITS Δ − k·P written after the fit
    P_full = P
    # Mask cells where the pedestal map does not follow the lamp (SCA 9/18
    # pay a ~2% penalty from LED non-uniformity the polynomial can't absorb).
    n_bad_resid = 0
    if p.max_pedestal_resid > 0:
        cell = 32
        med, frac, yc, xc = _cell_medians(delta, bad | src, cell)
        with np.errstate(invalid='ignore', divide='ignore'):
            Pc = P[np.clip(np.round(yc).astype(int), 0, P.shape[0] - 1)][
                :, np.clip(np.round(xc).astype(int), 0, P.shape[1] - 1)]
            resid = np.where((frac >= 0.25) & (Pc > 0), med / Pc - 1, np.nan)
        bad_cells = np.abs(resid) > p.max_pedestal_resid
        if bad_cells.any():
            ny, nx = P.shape
            ncy, ncx = bad_cells.shape
            # Upsample the cell mask back to pixel resolution.
            cell_mask = np.repeat(np.repeat(bad_cells, cell, axis=0),
                                  cell, axis=1)
            resid_bad = np.zeros_like(bad)
            resid_bad[:cell_mask.shape[0], :cell_mask.shape[1]] = cell_mask
            n_bad_resid = int(resid_bad.sum())
            bad = bad | resid_bad
    split = off.first is not None and off.second is not None
    if split:
        # (selection + model exposure, Delta reference exposure)
        halves = [(off.first, off.second), (off.second, off.first)]
        if p.off_exposure in ('1', '2'):
            halves = [halves[1] if p.off_exposure == '1' else halves[0]]
    else:
        halves = [((off.data, off.err), (off.data, off.err))]
    null_img = None
    if on.first is not None and on.second is not None:
        null_img = on.second[0] - on.first[0]
    # Lamp-off null: off 2 - off 1, no lamp in either. Anything here (e.g. a
    # flux change of the bright stars) enters Delta directly.
    off_null_img = off.second[0] - off.first[0] if split else None
    dy, dx = aperture_offsets(p.aperture)
    var_on = on.err ** 2
    parts = {'pixel': [], 'star': []}
    n_cand = 0
    for (x_img, x_err), (r_img, r_err) in halves:
        D = on.data - r_img
        sig = var_on + r_err ** 2
        if len(halves) > 1:     # sig = sqrt(var * (1 + var_on / var))
            sig += var_on
        np.sqrt(sig, out=sig)
        with np.errstate(invalid='ignore', divide='ignore'):
            sel = (~bad & (x_img >= p.rate_min) & (x_img / x_err >= p.snr_min)
                   & (P > 0) & np.isfinite(sig) & (sig > 0) & np.isfinite(D))
        iy, ix = np.nonzero(sel)
        n_cand += len(iy)
        cap = p.max_pixels // len(halves)
        if len(iy) > cap:
            pick = rng.choice(len(iy), cap, replace=False)
            iy, ix = iy[pick], ix[pick]
        parts['pixel'].append({
            'S': x_img[iy, ix].astype(np.float64), 'P': P[iy, ix].astype(np.float64),
            'D': D[iy, ix].astype(np.float64), 'sig': sig[iy, ix],
            'x': x_img[iy, ix].astype(np.float64),
            'null': null_img[iy, ix].astype(np.float64) if null_img is not None
            else np.full(len(iy), np.nan),
            'null_off': off_null_img[iy, ix].astype(np.float64)
            if off_null_img is not None else np.full(len(iy), np.nan)})
        # For star selection, add the brightest-lamp-on DQ (SATURATED etc.)
        # so the same stars survive at every lamp level of the set.
        star_bad = bad
        if sat_dq is not None:
            star_bad = star_bad | ((sat_dq & BAD_DQ) != 0)
        sy, sx = find_stars(x_img, x_err, star_bad, sky, r=p.aperture,
                            nsig=p.star_nsig)
        S_pix = gather(x_img, sy, sx, dy, dx)
        flux = S_pix.sum(1) - sky * len(dy)
        ferr = np.sqrt((gather(x_err, sy, sx, dy, dx) ** 2).sum(1))
        g = flux / ferr >= p.snr_min
        sy, sx, S_pix, flux = sy[g], sx[g], S_pix[g], flux[g]
        parts['star'].append({
            'S': S_pix, 'P': gather(P, sy, sx, dy, dx),
            'D': gather(D, sy, sx, dy, dx).sum(1),
            'sig': np.sqrt((gather(sig, sy, sx, dy, dx) ** 2).sum(1)),
            'x': flux, 'sy': sy, 'sx': sx,
            'null': gather(null_img, sy, sx, dy, dx).sum(1) if null_img is not None
            else np.full(len(sy), np.nan),
            'null_off': gather(off_null_img, sy, sx, dy, dx).sum(1)
            if off_null_img is not None else np.full(len(sy), np.nan)})
    out = {}
    for m, lst in parts.items():
        out[m] = {'kind': m, 'sky': max(sky, 1e-3),
                  **{k: np.concatenate([d[k] for d in lst]) for k in lst[0]}}
    info = {'sky_off': sky, 'P_median': float(np.nanmedian(P[~bad])),
            'P_cell_rms': p_rms, 'split': split, 'off_exposure': p.off_exposure,
            'null': null_img is not None, 'null_off': off_null_img is not None,
            'n_pix_candidates': int(n_cand), 'n_stars': int(len(out['star']['D'])),
            'n_bad_resid': n_bad_resid,
            **image_motion(off.data, on.data, P, sky, sy, sx, dy, dx)}
    # 4x-subsampled snapshots for the per-level diagnostic plots (16 MB -> 1 MB
    # per array). Cell-median residual of the pedestal map (full res, saved in
    # 32-px cells, ~16k cells) for the pedestal residual heatmap.
    med32, frac32, yc32, xc32 = _cell_medians(on.data - off.data, bad | src, 32)
    with np.errstate(invalid='ignore'):
        Pc = P[np.clip(np.round(yc32).astype(int), 0, P.shape[0] - 1)][
            :, np.clip(np.round(xc32).astype(int), 0, P.shape[1] - 1)]
        resid_pct = np.where(frac32 >= 0.25, med32 / Pc - 1, np.nan) * 100
    snap = {
        'off_small': off.data[::4, ::4].copy(),
        'on_small': on.data[::4, ::4].copy(),
        'delta_small': (on.data - off.data)[::4, ::4].copy(),
        'P_full_small': P[::4, ::4].copy(),
        'pedestal_resid_pct': resid_pct.astype(np.float32),
    }
    return {**out, 'P_small': P[::8, ::8].copy(), 'info': info, 'n_ap': len(dy),
            'delta_full': delta_full, 'P_full': P_full, **snap}


def _fit_summary(fit, j=0):
    if fit is None:
        return None
    return {k: (v[j] if isinstance(v, list) else v) for k, v in fit.items()
            if k != 'keep'}


def analyse_unit(lset, sca, p, missions=None, out_dir=None, plot=True):
    """Load one set on one SCA, fit, write the products. Returns the fit dict.

    When the set has more than one lamp level and p.shared_pedestal_shape
    is True, we do two passes: pass 1 computes each level's pedestal map
    and residual, pass 2 refits every level with the pedestal shape of the
    best-conditioned (lowest-residual) level, scaled by a per-level
    amplitude. When p.sat_check_max_pedestal is True, the brightest
    lamp-on observation's DQ is also OR'd into the star selection of every
    level, so stars that saturate at the top pedestal are excluded in all
    levels (same star sample for the joint fit)."""
    t0 = time.time()
    rng = np.random.default_rng(p.seed)
    off_files = lset.exposures(lset.off_visit, sca)
    off = load_obs(off_files, missions, keep_pair=len(off_files) >= 2,
                   image=p.image, jumps=p.dumo_jumps)

    # Load every lamp-on observation and compute each level's pedestal map
    # (no star/pixel selection yet). Keeps DQ + counts so we can pick the
    # saturation reference and the pedestal-shape reference.
    ons = []
    for v in lset.on_visits:
        files = lset.exposures(v, sca)
        if not files:
            continue
        on = load_obs(files, missions, keep_pair=len(files) >= 2,
                      image=p.image, jumps=p.dumo_jumps)
        delta = on.data - off.data
        bad0 = (bad_mask(off.dq, on.dq) | ~np.isfinite(delta)
                | ~np.isfinite(off.data))
        src0, _ = source_mask(off.data, off.err, bad0)
        P0, p_rms0 = pedestal_map(delta, bad0 | src0, kind=p.pedestal,
                                   deg=p.deg, box=p.box, channels=p.channels)
        ons.append({'on': on, 'visit_id': v, 'P': P0, 'p_rms': float(p_rms0)})

    # Saturation reference: DQ of the brightest-pedestal lamp-on observation.
    sat_dq = None
    if p.sat_check_max_pedestal and len(ons) >= 2:
        imax = int(np.argmax([o['on'].counts or np.nanmedian(o['P'])
                              for o in ons]))
        sat_dq = ons[imax]['on'].dq
        _log(f'{lset.label} SCA {sca:02d}: saturation check uses DQ of '
             f'{ons[imax]["visit_id"]} (counts {ons[imax]["on"].counts}, '
             f'P_median {np.nanmedian(ons[imax]["P"]):.3g} DN/s)')

    # Pedestal-shape reference: the level with the lowest P_cell_rms (the
    # most believable polynomial). Normalize to its median so median(shape)=1.
    pedestal_shape = None
    if p.shared_pedestal_shape and len(ons) >= 2:
        ibest = int(np.argmin([o['p_rms'] if np.isfinite(o['p_rms']) else np.inf
                               for o in ons]))
        best = ons[ibest]
        with np.errstate(invalid='ignore'):
            med = float(np.nanmedian(best['P'][np.isfinite(best['P'])
                                                & (best['P'] > 0)]))
        if med > 0 and np.isfinite(med):
            shape = (best['P'] / med).astype(np.float32)
            pedestal_shape = (shape, best['p_rms'])
            _log(f'{lset.label} SCA {sca:02d}: shared pedestal shape from '
                 f'{best["visit_id"]} (counts {best["on"].counts}, '
                 f'P_cell_rms={best["p_rms"]:.4f})')

    def fit_levels(pp, light=False):
        levels = []
        for o in ons:
            on = o['on']
            lv = level_blocks(off, on, pp, rng, sat_dq=sat_dq,
                              pedestal_shape=pedestal_shape)
            if light:       # alternative reference: keep only what is fitted
                lv = {k: lv[k] for k in ('pixel', 'star', 'info')}
            lv.update(visit_id=o['visit_id'], led=on.led, counts=on.counts,
                      exptime=on.exptime, n_exp=on.n_exp)
            levels.append(lv)
        fl_list = [{m: fit_lolo([lv[m]], s_cal=pp.s_cal, clip=pp.clip)
                    for m in ('pixel', 'star')} for lv in levels]
        joint = {}
        if len(levels) > 1:
            joint = {m: fit_lolo([lv[m] for lv in levels], s_cal=pp.s_cal,
                                 clip=pp.clip) for m in ('pixel', 'star')}
        bins = add_bin_stats(fl_list, joint, levels, pp)
        return levels, fl_list, joint, bins

    levels, fits_per_level, joint, bins = fit_levels(p)
    for lv in levels:
        # Record which reference(s) were used, for traceability.
        lv['info']['sat_dq_from'] = (ons[int(np.argmax([
            o2['on'].counts or np.nanmedian(o2['P']) for o2 in ons]))]['visit_id']
            if sat_dq is not None else '')
        lv['info']['pedestal_shape_from'] = (ons[int(np.argmin([
            o2['p_rms'] if np.isfinite(o2['p_rms']) else np.inf
            for o2 in ons]))]['visit_id']
            if pedestal_shape is not None else '')
        _log(f'{lset.label} SCA {sca:02d} {lv["visit_id"]}: pedestal '
             f'{lv["info"]["P_median"]:.3g} DN/s, {len(lv["pixel"]["D"])} px, '
             f'{len(lv["star"]["D"])} stars')
    result = {'set': lset.label, 'filter': lset.filter, 'sca': sca,
              'off_visit': lset.off_visit, 'n_off_exp': off.n_exp,
              'params': asdict(p), 'levels': [], 'joint': {}}
    for lv, fl in zip(levels, fits_per_level):
        result['levels'].append({
            'on_visit': lv['visit_id'], 'led': lv['led'], 'counts': lv['counts'],
            'exptime': lv['exptime'], 'n_on_exp': lv['n_exp'], **lv['info'],
            'pixel': _fit_summary(fl['pixel']), 'star': _fit_summary(fl['star'])})
    for m, jf in joint.items():
        result['joint'][m] = {k: v for k, v in (jf or {}).items() if k != 'keep'}
        cons = alpha_consistency(fits_per_level, jf, m)
        if jf and cons:
            result['joint'][m]['alpha_consistency'] = cons
            if cons['p'] < 0.01:
                _log(f'{lset.label} SCA {sca:02d} {m}: WARNING per-level alphas '
                     f'disagree with one shared alpha (chi2 {cons["chi2"]:.1f} '
                     f'for {cons["dof"]} dof, p = {cons["p"]:.2g})')
    # Same fit with each lamp-off exposure alone as the Delta reference: if
    # the alphas differ, the two lamp-off exposures differ (see off null).
    split = off.first is not None and off.second is not None
    result['off_exposure_fits'] = {}
    if split and p.compare_off_exposures and p.off_exposure == 'both':
        from dataclasses import replace
        for ref in ('1', '2'):
            lv_r, fl_r, jt_r, _ = fit_levels(replace(p, off_exposure=ref),
                                             light=True)
            keys = ('alpha', 'alpha_err', 'crnl_pct_dex', 'crnl_pct_4p4dex',
                    'crnl_pct_4p4dex_err', 'chi2r', 'chi2_bin', 'n')
            result['off_exposure_fits'][ref] = {
                'levels': [{'counts': lv['counts'],
                            **{m: {k: fl[m].get(k) for k in keys}
                               for m in ('pixel', 'star') if fl[m]}}
                           for lv, fl in zip(lv_r, fl_r)],
                'joint': {m: {k: jf.get(k) for k in keys}
                          for m, jf in jt_r.items() if jf}}
            js = result['off_exposure_fits'][ref]['joint'].get('star', {})
            if js:
                _log(f'{lset.label} SCA {sca:02d}: Delta vs lamp-off exposure '
                     f'{ref} only: star alpha = {js["alpha"]:.5f} '
                     f'± {js["alpha_err"]:.5f}')
            del lv_r
    ef_rows, ef_summ = exposure_fluxes(off, ons, p)
    result['exposure_flux'] = ef_summ
    # Free the per-level lamp-on arrays now that fits are done.
    for o in ons:
        o['on'] = None
    del ons
    result['seconds'] = round(time.time() - t0, 1)
    if out_dir:
        d = os.path.join(out_dir, lset.label, f'sca_{sca:02d}')
        os.makedirs(d, exist_ok=True)
        write_bins(os.path.join(d, 'bins.csv'), bins)
        write_rows(os.path.join(d, 'exposure_flux.csv'), ef_rows)
        for lv, fl in zip(levels, fits_per_level):
            fit = fl.get('pixel')
            if fit is None or 'delta_full' not in lv:
                continue
            cnt = lv.get('counts')
            tag = f'counts{cnt}' if cnt is not None else f"v{lv['visit_id']}"
            write_delta_minus_pedestal_fits(
                os.path.join(d, f'delta_minus_pedestal_{tag}.fits'),
                lv['delta_full'], lv['P_full'], fit['k'][0], fit['alpha'],
                lv['info'], cnt, lv.get('led', ''), lv['visit_id'],
                result['off_visit'], result['filter'], sca)
        # Free the full-res arrays now that FITS is written.
        for lv in levels:
            lv.pop('delta_full', None)
            lv.pop('P_full', None)
        write_stars(os.path.join(d, 'stars.csv'), levels, fits_per_level, p)
        with open(os.path.join(d, 'fit.json'), 'w') as f:
            json.dump(result, f, indent=1, default=float)
        if plot:
            plot_unit(os.path.join(d, 'lolo.png'), result, levels, bins)
            plot_images(os.path.join(d, 'images.png'), result, levels)
            plot_pedestal_resid(os.path.join(d, 'pedestal_resid.png'),
                                result, levels)
            plot_rl_plots(os.path.join(d, 'rl_plots.png'), result, levels,
                          fits_per_level, p)
            plot_stars_scatter(os.path.join(d, 'stars.png'), result, levels,
                               fits_per_level, p)
            plot_exposure_flux(os.path.join(d, 'exposure_flux.png'), result,
                               ef_rows)
            if len(levels) > 1 and joint:
                plot_joint_money(os.path.join(d, 'joint_money.png'),
                                 result, levels, joint, p)
    return result


def block_bins(b, a, k, p, *, a_joint=None, k_joint=None):
    """Binned g = Delta / (k P) of one block vs lamp-off rate/flux: data,
    model at (a, k), optionally the joint model at (a_joint, k_joint) on
    the same k P scale, and the two null tests (lamp-on 2 - 1, lamp-off
    2 - 1) on that scale. Bins are geometric between the 0.5 and 99.9
    percentiles of x."""
    x = b['x']
    Psum = b['P'] if b['kind'] == 'pixel' else b['P'].sum(1)
    den = k * Psum
    edges = np.geomspace(max(np.nanpercentile(x, 0.5), 1e-3),
                         np.nanpercentile(x, 99.9), _BINS + 1)
    gb = binned(x, b['D'] / den, edges=edges)
    mb = binned(x, _block_model(b, a, k, p.s_cal) / den, edges=edges)
    jb = (binned(x, _block_model(b, a_joint, k_joint, p.s_cal) / (k_joint * Psum),
                 edges=edges) if a_joint is not None else None)
    nulls = {}
    for key in ('null', 'null_off'):
        v = b.get(key)
        nulls[key] = (binned(x, v / den, edges=edges)
                      if v is not None and np.isfinite(v).any() else None)
    rows = []
    for i, (x0, x1, xm, n, med, err) in enumerate(gb):
        r = {'x_lo': x0, 'x_hi': x1, 'x_med': xm, 'n': n, 'g': med,
             'g_err': err, 'g_model': mb[i][4],
             'g_model_joint': jb[i][4] if jb else np.nan,
             'alpha': a, 'k': k}
        for key, nb in nulls.items():
            r[f'g_{key}'] = nb[i][4] if nb else np.nan
            r[f'g_{key}_err'] = nb[i][5] if nb else np.nan
        rows.append(r)
    return rows


def bin_chi2(rows, model_key='g_model'):
    """(chi2, n_bins) of binned data about a binned model. The per-point
    chi2r of the fit cannot see a trend that is small against one star's
    noise but large against a bin's error; this one can."""
    c, n = 0.0, 0
    for r in rows:
        g, e, m = r['g'], r['g_err'], r[model_key]
        if np.isfinite(g) and np.isfinite(e) and e > 0 and np.isfinite(m):
            c += ((g - m) / e) ** 2
            n += 1
    return float(c), n


def alpha_consistency(fits_per_level, joint_fit, m):
    """chi2 of the per-level alphas about the joint alpha (errors of the
    per-level fits), dof = levels - 1, and its p-value. A small p means
    one shared alpha does not describe the levels."""
    from scipy.stats import chi2 as chi2_dist
    a, e = [], []
    for fl in fits_per_level:
        f = fl.get(m)
        if f and np.isfinite(f['alpha_err']) and f['alpha_err'] > 0:
            a.append(f['alpha'])
            e.append(f['alpha_err'])
    if len(a) < 2 or not joint_fit:
        return None
    c = float(np.sum(((np.array(a) - joint_fit['alpha']) / np.array(e)) ** 2))
    dof = len(a) - 1
    return {'chi2': c, 'dof': dof, 'p': float(chi2_dist.sf(c, dof))}


def add_bin_stats(fl_list, joint, levels, p):
    """Bins per level and method (rows for bins.csv) and binned chi2 in the
    fit dicts: 'chi2_bin' / 'n_bin' per level (own model), and for the
    joint fit (joint model over every level's bins, dof = bins - 1 - L)."""
    rows = []
    for m in ('pixel', 'star'):
        jf = joint.get(m)
        jc, jn = 0.0, 0
        for j, (lv, fl) in enumerate(zip(levels, fl_list)):
            fit, b = fl[m], lv[m]
            if fit is None or len(b['D']) < 10:
                continue
            br = block_bins(b, fit['alpha'], fit['k'][0], p,
                            a_joint=jf['alpha'] if jf else None,
                            k_joint=jf['k'][j] if jf else None)
            c, n = bin_chi2(br)
            fit['chi2_bin'], fit['n_bin'] = c / max(n - 2, 1), n
            if jf:
                c, n = bin_chi2(br, 'g_model_joint')
                jc, jn = jc + c, jn + n
            for r in br:
                rows.append({'level': j, 'on_visit': lv['visit_id'],
                             'counts': lv['counts'], 'method': m, **r})
        if jf:
            jf['chi2_bin'] = jc / max(jn - 1 - len(jf['k']), 1)
            jf['n_bin'] = jn
    return rows


def unit_bins(levels, fits_per_level, joint, p):
    """Rows of bins.csv (see add_bin_stats, which also stores chi2_bin)."""
    return add_bin_stats(fits_per_level, joint or {}, levels, p)


def exposure_fluxes(off, ons, p, n_bins=8):
    """Model-free star photometry in every exposure of the set: aperture
    flux (lamp pedestal map of the observation and sky removed) of the
    isolated lamp-off stars, relative to lamp-off exposure 1, binned by
    that flux. With no non-linearity and a stable scene every exposure is
    at 0; a change of the stars between two exposures without a lamp
    change (off 2 vs off 1) is not CRNL but enters Delta all the same.

    Returns (rows for exposure_flux.csv, per-exposure summary over the
    stars brighter than the 90th percentile)."""
    bad = bad_mask(off.dq, *[o['on'].dq for o in ons]) | ~np.isfinite(off.data)
    src, sky = source_mask(off.data, off.err, bad)
    sy, sx = find_stars(off.data, off.err, bad, sky, r=p.aperture,
                        nsig=p.star_nsig)
    if len(sy) < 20:
        return [], []
    dy, dx = aperture_offsets(p.aperture)
    zero = np.zeros_like(off.data)
    exps = []
    for tag, obs, P, counts in ([('off', off, zero, 0)]
                                + [(f"on{o['on'].counts}", o['on'], o['P'],
                                    o['on'].counts) for o in ons]):
        imgs = ([obs.first[0], obs.second[0]] if obs.first is not None
                and obs.second is not None else [obs.data])
        for i, img in enumerate(imgs):
            r = img - P
            s = float(np.nanmedian(r[~(bad | src)]))
            exps.append((f'{tag}_{i + 1}' if len(imgs) > 1 else tag,
                         obs.visit_id, i + 1, counts,
                         gather(r, sy, sx, dy, dx).sum(1) - s * len(dy)))
    ref = exps[0][4]
    ok = ref > 0
    edges = np.geomspace(np.percentile(ref[ok], 25), np.percentile(ref[ok], 99.9),
                         n_bins + 1)
    bright = ref >= np.percentile(ref[ok], 90)
    rows, summ = [], []
    for label, visit, n_exp, counts, F in exps:
        with np.errstate(invalid='ignore', divide='ignore'):
            q = np.where(ok, F / ref - 1, np.nan)
        for x0, x1, xm, n, med, err in binned(ref, q, edges=edges):
            rows.append({'exposure': label, 'visit_id': visit, 'exp': n_exp,
                         'counts': counts, 'x_lo': x0, 'x_hi': x1, 'x_med': xm,
                         'n': n, 'ratio_m1': med, 'ratio_m1_err': err})
        med, err = _robust(q[bright & ok])
        summ.append({'exposure': label, 'visit_id': visit, 'exp': n_exp,
                     'counts': counts, 'bright_flux_min': float(np.min(ref[bright])),
                     'bright_pct': 100 * med, 'bright_pct_err': 100 * err,
                     'n_bright': int((bright & ok).sum())})
    return rows, summ


def write_rows(path, rows):
    if not rows:
        return
    cols = list(rows[0])
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in rows:
            w.writerow({c: (f'{r[c]:.6g}' if isinstance(r[c], float) else r[c])
                        for c in cols})


def write_bins(path, rows):
    cols = ['level', 'on_visit', 'counts', 'method', 'x_lo', 'x_hi', 'x_med', 'n',
            'g', 'g_err', 'g_model', 'g_model_joint', 'g_null', 'g_null_err',
            'g_null_off', 'g_null_off_err', 'alpha', 'k']
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in rows:
            w.writerow({c: (f'{r[c]:.6g}' if isinstance(r[c], float) else r[c])
                        for c in cols})


def write_stars(path, levels, fits_per_level, p):
    with open(path, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['level', 'on_visit', 'x', 'y', 'flux_off', 'delta_sum',
                    'delta_err', 'pedestal_sum', 'model_sum', 'null_sum', 'kept'])
        for j, (lv, fl) in enumerate(zip(levels, fits_per_level)):
            b, fit = lv['star'], fl['star']
            if fit is None:
                continue
            model = _block_model(b, fit['alpha'], fit['k'][0], p.s_cal)
            for i in range(len(b['D'])):
                w.writerow([j, lv['visit_id'], int(b['sx'][i]), int(b['sy'][i]),
                            f"{b['x'][i]:.5g}", f"{b['D'][i]:.5g}",
                            f"{b['sig'][i]:.4g}", f"{b['P'][i].sum():.5g}",
                            f'{model[i]:.5g}', f"{b['null'][i]:.4g}",
                            int(fit['keep'][0][i])])


# ---------------------------------------------------------------------------
# Plots
# ---------------------------------------------------------------------------

def plot_unit(path, result, levels, bins):
    import matplotlib
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 3, figsize=(16, 8.5), sharex='col',
                             gridspec_kw={'height_ratios': [3, 1.3]})
    colors = plt.cm.viridis(np.linspace(0.05, 0.85, max(len(levels), 1)))
    for c, m in enumerate(('pixel', 'star')):
        ax, axn = axes[0, c], axes[1, c]
        for j, lv in enumerate(levels):
            rows = [r for r in bins if r['level'] == j and r['method'] == m]
            if not rows:
                continue
            x = np.array([r['x_med'] for r in rows], float)
            lr = result['levels'][j][m] or {}
            c44 = lr.get('crnl_pct_4p4dex', np.nan)
            lab = (f"counts {lv['counts']}: φ≈{lv['info']['P_median']:.3g} DN/s, "
                   f"α={lr.get('alpha', np.nan):.4f}±{lr.get('alpha_err', np.nan):.4f} "
                   f"({c44:+.2f} %/4.4dex)")
            ax.errorbar(x, [r['g'] for r in rows], yerr=[r['g_err'] for r in rows],
                        fmt='o', ms=4, color=colors[j], label=lab, capsize=2)
            ax.plot(x, [r['g_model'] for r in rows], '-', color=colors[j], lw=1.2)
            axn.errorbar(x, [r['g_null'] for r in rows],
                         yerr=[r['g_null_err'] for r in rows], fmt='s', ms=3,
                         color=colors[j], capsize=2,
                         label='on2 − on1' if j == 0 else None)
            axn.errorbar(x, [r['g_null_off'] for r in rows],
                         yerr=[r['g_null_off_err'] for r in rows], fmt='^',
                         ms=4, mfc='none', color=colors[j], capsize=2,
                         label='off2 − off1' if j == 0 else None)
        ax.axhline(1, color='k', ls=':', lw=1)
        axn.axhline(0, color='k', ls=':', lw=1)
        ax.set_xscale('log')
        ax.set_ylabel('Δ / (k·P)   (1 = reciprocal)')
        jt = result['joint'].get(m)
        ttl = f'{m}: Δ = on − off, relative to the pedestal'
        if jt:
            ttl += (f"\njoint α = {jt['alpha']:.5f} ± {jt['alpha_err']:.5f} "
                    f"({jt['crnl_pct_dex']:+.2f} %/dex, "
                    f"{jt['crnl_pct_4p4dex']:+.2f} %/4.4dex)")
        ax.set_title(ttl, fontsize=10)
        ax.legend(fontsize=7, loc='best')
        ax.grid(alpha=0.3, which='both')
        axn.set_xscale('log')
        axn.set_ylabel('null / (k·P)', fontsize=8)
        axn.legend(fontsize=7, loc='best')
        axn.set_xlabel('lamp-off pixel rate (DN/s)' if m == 'pixel'
                       else 'lamp-off star flux in aperture (DN/s)')
        axn.grid(alpha=0.3, which='both')
    if levels:
        P = levels[-1]['P_small']
        ax = axes[0, 2]
        v = np.nanpercentile(P, [1, 99])
        im = ax.imshow(P, origin='lower', cmap='magma', vmin=v[0], vmax=v[1],
                       extent=(0, 8 * P.shape[1], 0, 8 * P.shape[0]))
        fig.colorbar(im, ax=ax, label='DN/s')
        ax.set_title(f"pedestal map P, counts {levels[-1]['counts']}", fontsize=10)
        ax.set_xlabel('x (px)')
        ax.set_ylabel('y (px)')
        ax = axes[1, 2]
        prof = np.nanmedian(P, axis=0) / np.nanmedian(P)
        ax.plot(8 * np.arange(len(prof)), prof, lw=1, label='column median / median')
        ax.plot(8 * np.arange(P.shape[0]), np.nanmedian(P, axis=1) / np.nanmedian(P),
                lw=1, label='row median / median')
        ax.legend(fontsize=7)
        ax.grid(alpha=0.3)
        ax.set_xlabel('x or y (px)')
    fig.suptitle(f"LOLO {result['set']}  SCA {result['sca']:02d}  "
                 f"({result['filter']}, off {result['off_visit']}, "
                 f"{result['n_off_exp']} exp)", fontsize=12)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def _ptile(a, q):
    a = a[np.isfinite(a)]
    if a.size == 0:
        return 0.0, 1.0
    return float(np.percentile(a, q[0])), float(np.percentile(a, q[1]))


def plot_images(path, result, levels):
    """One row per lamp level: lamp-off, lamp-on, Δ, pedestal map P
    (notebook section 2). Arrays are 4x subsampled snapshots stashed on
    each level dict."""
    import matplotlib.pyplot as plt
    if not levels:
        return
    nl = len(levels)
    fig, axes = plt.subplots(nl, 4, figsize=(18, 4.3 * nl), squeeze=False)
    for r, lv in enumerate(levels):
        off_s = lv.get('off_small')
        on_s = lv.get('on_small')
        d_s = lv.get('delta_small')
        P_s = lv.get('P_full_small')
        if off_s is None:
            continue
        H, W = off_s.shape
        ext = (0, W * 4, 0, H * 4)
        panels = [
            (axes[r, 0], off_s, f'lamp off ({result["off_visit"]})',
             _ptile(off_s, (5, 99.5))),
            (axes[r, 1], on_s, f'lamp on ({lv["visit_id"]}, counts {lv["counts"]})',
             _ptile(on_s, (5, 99.5))),
            (axes[r, 2], d_s, 'Δ = on − off', _ptile(d_s, (2, 98))),
            (axes[r, 3], P_s, 'pedestal map P', _ptile(P_s, (0.5, 99.5))),
        ]
        for ax, img, t, (lo, hi) in panels:
            im = ax.imshow(img, origin='lower', cmap='magma', vmin=lo, vmax=hi,
                           extent=ext)
            ax.set_title(t, fontsize=10)
            fig.colorbar(im, ax=ax, shrink=0.8, label='DN/s')
    fig.suptitle(f"LOLO images  {result['set']}  SCA {result['sca']:02d}  "
                 f"({result['filter']})", fontsize=12)
    fig.tight_layout()
    fig.savefig(path, dpi=90)
    plt.close(fig)


def plot_pedestal_resid(path, result, levels):
    """Cell-median / map − 1 heatmap per level (notebook section 2b).
    Shows lamp structure the polynomial map does not follow."""
    import matplotlib.pyplot as plt
    if not levels:
        return
    nl = len(levels)
    cols = min(nl, 4)
    rows = (nl + cols - 1) // cols
    fig, axes = plt.subplots(rows, cols, figsize=(5 * cols, 4.5 * rows),
                             squeeze=False)
    for i, lv in enumerate(levels):
        ax = axes[i // cols, i % cols]
        r = lv.get('pedestal_resid_pct')
        if r is None:
            ax.axis('off')
            continue
        H, W = r.shape
        im = ax.imshow(r, origin='lower', cmap='RdBu_r', vmin=-1, vmax=1,
                       extent=(0, W * 32, 0, H * 32))
        fig.colorbar(im, ax=ax, label='cell median / map − 1 (%)')
        ax.set_title(f"counts {lv['counts']}  (φ≈{lv['info']['P_median']:.3g} DN/s)",
                     fontsize=10)
    for j in range(nl, rows * cols):
        axes[j // cols, j % cols].axis('off')
    fig.suptitle(f"pedestal residual, 32-px cells  {result['set']}  "
                 f"SCA {result['sca']:02d}  ({result['filter']})", fontsize=12)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def plot_rl_plots(path, result, levels, fits_per_level, p):
    """roman-lolo's canonical plots (notebook section 3), per level, pixel
    method: Plot 1 (Q = (R−1)·S_off/φ vs S_off) + Plot 2 (Δ vs S_off,
    log-log)."""
    import matplotlib.pyplot as plt
    if not levels:
        return
    rng = np.random.default_rng(0)
    nl = len(levels)
    fig, axes = plt.subplots(nl, 2, figsize=(14, 4.5 * nl), squeeze=False)
    for r, (lv, fl) in enumerate(zip(levels, fits_per_level)):
        b = lv['pixel']
        fit = fl['pixel']
        if fit is None or len(b['D']) < 10:
            for c in (0, 1):
                axes[r, c].axis('off')
            continue
        a, k = fit['alpha'], fit['k'][0]
        phi = true_pedestal(b['P'], b.get('sky', 0.0), a, k, p.s_cal)
        S_off = b['S']
        S_on = S_off + b['D']
        with np.errstate(invalid='ignore', divide='ignore'):
            R = S_on / S_off
            Q = (R - 1) * S_off / phi
        lo = max(np.nanpercentile(S_off, 0.5), p.rate_min)
        hi = np.nanpercentile(S_off, 99.9)
        edges = np.geomspace(lo, hi, 25)
        br = binned(S_off, Q, edges=edges)
        xs = np.geomspace(edges[0], edges[-1], 200)
        phim = float(np.median(phi))
        sub = rng.choice(len(S_off), min(len(S_off), 30000), replace=False)
        a1, a2 = axes[r, 0], axes[r, 1]
        a1.scatter(S_off[sub], Q[sub], s=0.3, alpha=0.15, color='steelblue',
                   rasterized=True)
        xm = np.array([x[2] for x in br], float)
        qm = np.array([x[4] for x in br], float)
        qe = np.array([x[5] for x in br], float)
        a1.errorbar(xm, qm, qe, fmt='ko', ms=4, capsize=2, label='binned medians')
        a1.plot(xs, (ratio_model(xs, phim, a, p.s_cal) - 1) * xs / phim, 'g--',
                label=f'fit α = {a:.5f}')
        a1.axhline(1, color='gray', ls=':', label='α = 1')
        # Tighten y to the central 95% of Q, with a 10% pad.
        qf = Q[np.isfinite(Q)]
        if qf.size > 20:
            qlo, qhi = np.percentile(qf, [2.5, 97.5])
            pad = 0.1 * max(qhi - qlo, 1e-3)
            a1.set_ylim(qlo - pad, qhi + pad)
        c44 = fit.get('crnl_pct_4p4dex', np.nan)
        a1.set(xscale='log', xlabel='S_off (DN/s)',
               ylabel='Q = (R−1)·S_off/φ',
               title=f"counts {lv['counts']}  α={a:.5f}  Plot 1")
        a1.legend(fontsize=8)
        a1.grid(alpha=0.3, which='both')
        a2.scatter(S_off[sub], b['D'][sub], s=0.3, alpha=0.15, color='steelblue',
                   rasterized=True)
        a2.plot(xs, delta_model(xs, phim, a, p.s_cal), 'g--', label='fit')
        a2.axhline(phim, color='gray', ls=':', label=f'α = 1: Δ = φ = {phim:.2f}')
        # Tighten y to the central 95% of Δ (positive values only for log).
        df = b['D']
        df = df[np.isfinite(df) & (df > 0)]
        if df.size > 20:
            dlo, dhi = np.percentile(df, [2.5, 97.5])
            a2.set_ylim(dlo * 0.9, dhi * 1.1)
        a2.set(xscale='log', yscale='log', xlabel='S_off (DN/s)',
               ylabel='Δ = S_on − S_off (DN/s)',
               title=f"counts {lv['counts']}  ({c44:+.2f} %/4.4dex)  Plot 2")
        a2.legend(fontsize=8)
        a2.grid(alpha=0.3, which='both')
    fig.suptitle(f"roman-lolo plots (pixel)  {result['set']}  "
                 f"SCA {result['sca']:02d}  ({result['filter']})", fontsize=12)
    fig.tight_layout()
    fig.savefig(path, dpi=100)
    plt.close(fig)


def plot_stars_scatter(path, result, levels, fits_per_level, p):
    """Per-star observed/model ratio vs flux, and spatial scatter of
    (obs/model − 1), one row per level (notebook section 4b)."""
    import matplotlib.pyplot as plt
    if not levels:
        return
    nl = len(levels)
    fig, axes = plt.subplots(nl, 2, figsize=(14, 4.5 * nl), squeeze=False)
    for r, (lv, fl) in enumerate(zip(levels, fits_per_level)):
        s = lv['star']
        fit = fl['star']
        if fit is None or len(s['D']) < 5:
            for c in (0, 1):
                axes[r, c].axis('off')
            continue
        model = _block_model(s, fit['alpha'], fit['k'][0], p.s_cal)
        with np.errstate(invalid='ignore', divide='ignore'):
            ratio = s['D'] / model
        keep = fit['keep'][0]
        a1, a2 = axes[r, 0], axes[r, 1]
        a1.scatter(s['x'][keep], ratio[keep], s=4, alpha=0.4)
        a1.scatter(s['x'][~keep], ratio[~keep], s=10, color='r', label='clipped')
        a1.axhline(1, color='k', ls=':')
        c44 = fit.get('crnl_pct_4p4dex', np.nan)
        a1.set(xscale='log', ylim=(0.9, 1.1), xlabel='star flux (DN/s)',
               ylabel='Δ observed / model',
               title=f"counts {lv['counts']}  α={fit['alpha']:.5f}  ({c44:+.2f} %/4.4dex)")
        a1.legend(fontsize=8)
        a1.grid(alpha=0.3, which='both')
        sc = a2.scatter(s['sx'], s['sy'], c=(ratio - 1) * 100, s=5,
                        cmap='RdBu_r', vmin=-3, vmax=3)
        fig.colorbar(sc, ax=a2, label='observed / model − 1 (%)')
        a2.set(aspect='equal', xlabel='x (px)', ylabel='y (px)',
               title=f"counts {lv['counts']}  per star")
    fig.suptitle(f"stars  {result['set']}  SCA {result['sca']:02d}  "
                 f"({result['filter']})", fontsize=12)
    fig.tight_layout()
    fig.savefig(path, dpi=100)
    plt.close(fig)


def plot_exposure_flux(path, result, rows):
    """Star flux in every exposure relative to lamp-off exposure 1 vs star
    flux (left) and, for the brightest 10% of stars, vs exposure order
    (right). A reciprocal detector and a stable scene give 0 everywhere;
    lamp-off 2 away from 0 means the two lamp-off references differ."""
    import matplotlib.pyplot as plt
    if not rows:
        return
    labels = list(dict.fromkeys(r['exposure'] for r in rows))
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(14, 5),
                                  gridspec_kw={'width_ratios': [3, 2]})
    colors = plt.cm.viridis(np.linspace(0.05, 0.9, len(labels)))
    for c, lab in zip(colors, labels):
        rr = [r for r in rows if r['exposure'] == lab]
        off = lab.startswith('off')
        ax.errorbar([r['x_med'] for r in rr],
                    [100 * r['ratio_m1'] for r in rr],
                    [100 * r['ratio_m1_err'] for r in rr],
                    fmt='s-' if off else 'o-', ms=4, lw=1, capsize=2,
                    color='k' if off else c, mfc='none' if off else c,
                    label=lab)
    ax.axhline(0, color='gray', ls=':', lw=1)
    ax.set_xscale('log')
    ax.set_xlabel('lamp-off exposure 1 star flux in aperture (DN/s)')
    ax.set_ylabel('flux / flux(off_1) − 1  (%)')
    ax.set_title('pedestal-subtracted aperture flux, per exposure', fontsize=10)
    ax.legend(fontsize=7, ncol=2)
    ax.grid(alpha=0.3, which='both')
    s = result.get('exposure_flux') or []
    if s:
        ax2.errorbar(range(len(s)), [e['bright_pct'] for e in s],
                     [e['bright_pct_err'] for e in s], fmt='o', capsize=2,
                     color='k')
        ax2.set_xticks(range(len(s)))
        ax2.set_xticklabels([e['exposure'] for e in s], rotation=45,
                            ha='right', fontsize=8)
        ax2.axhline(0, color='gray', ls=':', lw=1)
        ax2.set_ylabel('flux / flux(off_1) − 1  (%)')
        ax2.set_title(f"stars > {s[0]['bright_flux_min']:.3g} DN/s "
                      f"(brightest 10%, n={s[0]['n_bright']})", fontsize=10)
        ax2.grid(alpha=0.3)
    fig.suptitle(f"Exposure-to-exposure star flux  —  {result['set']}  "
                 f"SCA {result['sca']:02d}  ({result['filter']})", fontsize=12)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def plot_joint_money(path, result, levels, joint, p):
    """Joint-fit money plot: for a set with several lamp pedestals, show
    that all pedestals collapse onto a single CRNL curve when fit with one
    shared alpha.

    Pixel panel: roman-lolo's observable Q = (R-1)*S_off/phi vs S_off,
    binned per pedestal, with the joint-alpha model.
    At alpha = 1, Q = 1 for every pedestal (no CRNL). The farther Q
    departs from 1, the more non-reciprocal the detector.

    Star panel: Delta summed in a 3-px aperture divided by k_j*P_sum
    (per-level k from the joint fit) vs star flux. At alpha = 1 every
    pedestal lands at 1.

    The joint model depends on each level's pedestal, so it is drawn once
    per level (binned exactly like the data, in that level's colour), and
    the residual panel is data minus that level's model. Titles give both
    chi2: per point (what the fit minimises) and per bin (what the eye
    sees), plus the p-value of one alpha for all levels."""
    import matplotlib.pyplot as plt
    nl = len(levels)
    if nl < 2 or not joint:
        return
    fig, axes = plt.subplots(2, 2, figsize=(14, 9), sharex='col',
                             gridspec_kw={'height_ratios': [3, 1]})
    colors = plt.cm.viridis(np.linspace(0.05, 0.85, nl))
    for c, m in enumerate(('pixel', 'star')):
        ax, axr = axes[0, c], axes[1, c]
        jf = joint.get(m)
        if jf is None:
            ax.axis('off')
            axr.axis('off')
            continue
        a = jf['alpha']
        ks = jf['k']
        for j, lv in enumerate(levels):
            b = lv[m]
            if len(b['D']) < 10:
                continue
            k = ks[j] if j < len(ks) else 1.0
            x = b['x']
            # Observable: Q = Delta / (k * P_sum) for both methods (sums for
            # stars, per-pixel for pixels). At alpha = 1 this equals 1.
            if m == 'pixel':
                phi = k * b['P']
            else:
                phi = k * b['P'].sum(1)
            with np.errstate(invalid='ignore', divide='ignore'):
                q = b['D'] / phi
                qmod = _block_model(b, a, k, p.s_cal) / phi
            lo = max(np.nanpercentile(x, 0.5), 1e-3)
            hi = np.nanpercentile(x, 99.9)
            edges = np.geomspace(lo, hi, _BINS + 1)
            br = binned(x, q, edges=edges)
            xm = np.array([r[2] for r in br], float)
            qm = np.array([r[4] for r in br], float)
            qe = np.array([r[5] for r in br], float)
            mm = np.array([r[4] for r in binned(x, qmod, edges=edges)], float)
            lab = (f"counts {lv['counts']}: "
                   f"φ={lv['info']['P_median']:.3g} DN/s, k={k:.4f}")
            ax.errorbar(xm, qm, qe, fmt='o', ms=5, color=colors[j],
                        label=lab, capsize=2)
            ax.plot(xm, mm, '-', color=colors[j], lw=1.3)
            axr.errorbar(xm, (qm - mm) * 100, qe * 100, fmt='o', ms=4,
                         color=colors[j], capsize=2, alpha=0.8)
        ax.plot([], [], 'k-', lw=1.3, label='joint α model (per level)')
        ax.axhline(1, color='gray', ls=':', lw=1, label='α = 1 (reciprocal)')
        axr.axhline(0, color='gray', ls=':', lw=1)
        ax.set_xscale('log')
        ax.set_ylabel('Δ / (k·P)   [1 if reciprocal]')
        cons = alpha_consistency([{m: f.get(m)} for f in result['levels']],
                                 jf, m)
        ttl = (f"{m}:  joint α = {a:.5f} ± {jf['alpha_err']:.5f}   "
               f"({jf['crnl_pct_4p4dex']:+.3f} %/4.4dex)\n"
               f"χ²/dof per point = {jf['chi2r']:.2f},  "
               f"per bin = {jf.get('chi2_bin', np.nan):.1f}")
        if cons:
            ttl += f",  one α for all levels: p = {cons['p']:.2g}"
        ax.set_title(ttl, fontsize=10)
        ax.legend(fontsize=7, loc='best')
        ax.grid(alpha=0.3, which='both')
        axr.set_xscale('log')
        axr.set_ylabel('data − model (%)', fontsize=8)
        axr.set_xlabel('lamp-off pixel rate (DN/s)' if m == 'pixel'
                       else 'lamp-off star flux in aperture (DN/s)')
        axr.grid(alpha=0.3, which='both')
    fig.suptitle(
        f"Joint-α money plot  —  {result['set']}  SCA {result['sca']:02d}  "
        f"({result['filter']}, {nl} pedestals)",
        fontsize=12)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Report
# ---------------------------------------------------------------------------

_SUMMARY_COLS = ['set', 'filter', 'sca', 'level', 'on_visit', 'led', 'counts',
                 'exptime', 'pedestal', 'method', 'alpha', 'alpha_err',
                 'crnl_pct_dex', 'crnl_pct_dex_err',
                 'crnl_pct_4p4dex', 'crnl_pct_4p4dex_err',
                 'k', 'k_err', 'chi2r', 'chi2_bin', 'n_bin', 'n',
                 'n_clip', 'P_cell_rms', 'shift_x', 'shift_y', 'width_change']


def summary_rows(results):
    rows = []
    for r in results:
        base = {'set': r['set'], 'filter': r['filter'], 'sca': r['sca']}
        for j, lv in enumerate(r['levels']):
            for m in ('pixel', 'star'):
                f = lv.get(m)
                if not f:
                    continue
                rows.append({**base, 'level': j, 'on_visit': lv['on_visit'],
                             'led': lv['led'], 'counts': lv['counts'],
                             'exptime': lv['exptime'], 'pedestal': lv['P_median'],
                             'method': m, **{k: f.get(k) for k in _SUMMARY_COLS
                                             if k in f},
                             **{k: lv.get(k) for k in ('P_cell_rms', 'shift_x',
                                                       'shift_y', 'width_change')}})
        for m, f in (r.get('joint') or {}).items():
            if not f:
                continue
            rows.append({**base, 'level': 'joint', 'method': m,
                         'k': ' '.join(f'{v:.4g}' for v in f['k']),
                         'k_err': ' '.join(f'{v:.2g}' for v in f['k_err']),
                         **{k: f.get(k) for k in _SUMMARY_COLS
                            if k in f and k not in ('k', 'k_err')}})
        for ref, v in (r.get('off_exposure_fits') or {}).items():
            for m, f in (v.get('joint') or {}).items():
                rows.append({**base, 'level': f'joint_off{ref}', 'method': m,
                             **{k: f.get(k) for k in _SUMMARY_COLS if k in f}})
    return rows


_FILTER_ORDER = ['F062', 'F087', 'F106', 'F129', 'F158', 'F146', 'F184', 'F213']


def report(out_dir):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    paths = sorted(glob.glob(os.path.join(out_dir, '*', 'sca_*', 'fit.json')))
    # Fallback for folders written by an older version of the tool.
    paths += sorted(glob.glob(os.path.join(out_dir, '*', 'sca_*_fit.json')))
    results = [json.load(open(p)) for p in paths]
    rows = summary_rows(results)
    out = os.path.join(out_dir, 'lolo_summary.csv')
    with open(out, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=_SUMMARY_COLS, extrasaction='ignore')
        w.writeheader()
        for r in rows:
            w.writerow({k: (f'{v:.6g}' if isinstance(v, float) else v)
                        for k, v in r.items()})
    _log(f'{len(results)} fits -> {out}')
    if not rows:
        return out
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 4.8))
    filts = [f for f in _FILTER_ORDER if any(r['filter'] == f for r in rows)]
    filts += sorted({r['filter'] for r in rows} - set(filts))
    for m, mk, dx in (('pixel', 'o', -0.12), ('star', 's', 0.12)):
        for i, filt in enumerate(filts):
            sel = [r for r in rows if r['filter'] == filt and r['method'] == m
                   and not str(r['level']).startswith('joint_')]
            joint = [r for r in sel if r['level'] == 'joint']
            use = joint or sel
            y = np.array([r['crnl_pct_dex'] for r in use], float)
            e = np.array([r['crnl_pct_dex_err'] for r in use], float)
            a1.errorbar(np.full(len(y), i + dx), y, yerr=e, fmt=mk, ms=4,
                        alpha=0.6, color='C0' if m == 'pixel' else 'C3',
                        label=m if i == 0 else None)
        for lset, sca in sorted({(r['set'], r['sca']) for r in rows}):
            sel = sorted([r for r in rows if r['method'] == m and r['sca'] == sca
                          and r['set'] == lset and isinstance(r['level'], int)],
                         key=lambda r: r['pedestal'] or 0)
            if len(sel) > 1:
                a2.errorbar([r['pedestal'] for r in sel],
                            [r['crnl_pct_dex'] for r in sel],
                            yerr=[r['crnl_pct_dex_err'] for r in sel], fmt=mk + '-',
                            ms=4, alpha=0.6, color='C0' if m == 'pixel' else 'C3',
                            label=f'{m}, SCA {sca:02d} ({sel[0]["filter"]})')
    a1.set_xticks(range(len(filts)))
    a1.set_xticklabels(filts)
    a1.axhline(0, color='k', ls=':', lw=1)
    a1.set_ylabel('CRNL (% per decade of rate)')
    a1.set_title('CRNL per filter (joint fit over lamp levels; one point per SCA)',
                 fontsize=10)
    # Secondary axis: same data in %/4.4dex (internal normalization over WFI dynamic range)
    def _pct_dex_to_4p4(y):
        a = np.log10(np.asarray(y, float) / 100.0 + 1.0) + 1.0
        return crnl_pct_per_4p4dex(a)
    def _4p4_to_pct_dex(y):
        a = np.log10(np.asarray(y, float) / 100.0 + 1.0) / _DEX_4P4 + 1.0
        return crnl_pct_per_dex(a)
    a1b = a1.secondary_yaxis('right', functions=(_pct_dex_to_4p4, _4p4_to_pct_dex))
    a1b.set_ylabel('CRNL (% / 4.4 dex)')
    a1.legend(fontsize=8)
    a1.grid(alpha=0.3)
    a2.set_xscale('log')
    a2.axhline(0, color='k', ls=':', lw=1)
    a2.set_xlabel('lamp pedestal (median of map, DN/s)')
    a2.set_ylabel('CRNL (% per decade of rate)')
    a2.set_title('per lamp level (sets with several levels)', fontsize=10)
    a2b = a2.secondary_yaxis('right', functions=(_pct_dex_to_4p4, _4p4_to_pct_dex))
    a2b.set_ylabel('CRNL (% / 4.4 dex)')
    a2.grid(alpha=0.3, which='both')
    if a2.lines:
        a2.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, 'lolo_alpha.png'), dpi=110)
    plt.close(fig)
    plot_focal_plane(os.path.join(out_dir, 'lolo_focal_plane.png'), rows)
    return out


def plot_focal_plane(path, rows):
    """At-a-glance 18-SCA focal-plane overview: one tile per SCA at its real
    WFI focal-plane position, colored by joint-fit CRNL (%/dex), with per-SCA
    α, null-test spread and n_stars annotated. One panel per method (pixel,
    star); one figure per filter × set so filters are not mixed on one
    colorbar."""
    import matplotlib.pyplot as plt
    import matplotlib.patches as mpatches
    from matplotlib.colors import Normalize
    try:
        from roman_phot import _WFI_SCA_LAYOUT
    except Exception as e:
        _log(f'focal-plane overview skipped: {e}')
        return
    joint = [r for r in rows if r.get('level') == 'joint']
    if not joint:
        _log('focal-plane overview skipped: no joint fits')
        return
    sets = sorted({(r['set'], r['filter']) for r in joint})
    n = len(sets)
    fig, axes = plt.subplots(n, 2, figsize=(13, 5.8 * n), squeeze=False)
    xs = [cx for cx, _, _ in _WFI_SCA_LAYOUT.values()]
    ys = [cy for _, cy, _ in _WFI_SCA_LAYOUT.values()]
    xmin, xmax = min(xs), max(xs)
    ymin, ymax = min(ys), max(ys)
    for ri, (lset, filt) in enumerate(sets):
        for ci, method in enumerate(('pixel', 'star')):
            ax = axes[ri, ci]
            sel = [r for r in joint if r['set'] == lset and r['filter'] == filt
                   and r['method'] == method]
            by_sca = {r['sca']: r for r in sel}
            vals = [r['crnl_pct_dex'] for r in sel
                    if r.get('crnl_pct_dex') is not None]
            if vals:
                vmax = max(0.5, max(abs(v) for v in vals))
            else:
                vmax = 0.5
            norm = Normalize(vmin=-vmax, vmax=vmax)
            cmap = plt.cm.RdBu_r
            for sca, (cx, cy, _) in _WFI_SCA_LAYOUT.items():
                r = by_sca.get(sca)
                color = cmap(norm(r['crnl_pct_dex'])) if r else '0.9'
                ax.add_patch(mpatches.Rectangle(
                    (cx - 20, cy - 20), 40, 40, facecolor=color,
                    edgecolor='k', lw=0.6))
                if r:
                    a = r.get('alpha', float('nan'))
                    ae = r.get('alpha_err', float('nan'))
                    c44 = r.get('crnl_pct_4p4dex', float('nan'))
                    ax.text(cx, cy + 8, f'SCA {sca:02d}',
                            ha='center', va='center', fontsize=7, fontweight='bold')
                    ax.text(cx, cy + 1, f'α={a:.4f}',
                            ha='center', va='center', fontsize=7)
                    ax.text(cx, cy - 6, f'±{ae:.4f}',
                            ha='center', va='center', fontsize=6, color='0.3')
                    ax.text(cx, cy - 13, f'{c44:+.2f} %/4.4dex',
                            ha='center', va='center', fontsize=6, color='0.1')
                else:
                    ax.text(cx, cy, f'SCA {sca:02d}\nn/a', ha='center',
                            va='center', fontsize=7, color='0.5')
            ax.set_xlim(xmax + 40, xmin - 40)
            ax.set_ylim(ymin - 40, ymax + 40)
            ax.set_aspect('equal')
            ax.set_title(f'{method}  —  {lset}  ({filt})', fontsize=10)
            ax.set_xticks([])
            ax.set_yticks([])
            sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
            fig.colorbar(sm, ax=ax, label='CRNL (%/dex)', shrink=0.75)
    fig.suptitle('LOLO CRNL across the WFI focal plane (joint fit)', fontsize=12)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def _int_list(s):
    if not s:
        return None
    out = []
    for part in str(s).split(','):
        if '-' in part:
            a, b = part.split('-')
            out += list(range(int(a), int(b) + 1))
        elif part.strip():
            out.append(int(part))
    return out


def _add_input_args(ap):
    ap.add_argument('inputs', nargs='*',
                    help='Local L2: folders (searched for *_cal.asdf), files, '
                         'or .txt lists of paths (e.g. roman-l1-batch cal_files.txt).')
    ap.add_argument('--program', type=int, help='Use MAST L2 of this program instead.')
    ap.add_argument('--pass', dest='pass_', type=int, help='MAST: only this pass.')
    ap.add_argument('--scas', type=_int_list, help='SCAs, e.g. 1,2 or 1-6 (default all).')
    ap.add_argument('--filter', type=lambda s: [f.strip().upper() for f in s.split(',')],
                    help='Filters, e.g. F106,F158 (default all).')
    ap.add_argument('--sets', type=lambda s: s.split(','),
                    help='Only these set labels (see `roman-lolo list`).')
    ap.add_argument('--inventory', metavar='CSV',
                    help='Reuse the lolo_files.csv of an earlier `list --out-dir` '
                         '(no header reads; what SLURM array tasks should use).')


def _inventory(args):
    if args.inventory:
        infos = read_inventory(args.inventory)
        if args.filter:
            infos = [f for f in infos if f.filter in args.filter]
    elif args.program is not None:
        if args.inputs:
            raise SystemExit('[lolo] give local inputs or --program, not both')
        infos = scan_mast(args.program, pass_=args.pass_, scas=args.scas,
                          filters=args.filter)
    elif args.inputs:
        infos = scan_local(args.inputs, scas=args.scas, filters=args.filter)
    else:
        raise SystemExit('[lolo] give local L2 inputs or --program')
    if args.scas:
        infos = [f for f in infos if f.sca in args.scas]
    sets = find_sets(infos)
    return infos, sets


def _print_sets(sets, todo):
    for s in sets:
        on = []
        for v in s.on_visits:
            ex = [f for f in s.files if f.visit_id == v]
            on.append(f'{v[-9:]}(led {ex[0].led}, counts {ex[0].counts})')
        print(f'{s.label}  {s.filter}  off {s.off_visit[-9:]}  on {" ".join(on)}  '
              f'SCAs {len(s.scas())}')
    print(f'{len(todo)} (set, SCA) units')


def _run_unit(task):
    lset, sca, p, out_dir, plot, use_mast = task
    missions = None
    if use_mast:
        import roman_mast
        missions = roman_mast.connect()
    try:
        r = analyse_unit(lset, sca, p, missions=missions, out_dir=out_dir, plot=plot)
        j = r.get('joint', {}).get('pixel') or (r['levels'][0]['pixel']
                                                if r['levels'] else None)
        return lset.label, sca, None, j
    except Exception as e:      # keep the other units going
        import traceback
        traceback.print_exc()
        return lset.label, sca, f'{type(e).__name__}: {e}', None


def cmd_run(argv):
    ap = argparse.ArgumentParser(prog='roman-lolo run',
                                 description='Fit LOLO sets, one (set, SCA) at a time.')
    _add_input_args(ap)
    ap.add_argument('--out-dir', required=True)
    ap.add_argument('--s-cal', type=float, default=S_CAL_DEFAULT,
                    help='Pivot rate where measured = true (DN/s, default 100).')
    ap.add_argument('--snr-min', type=float, default=10.0,
                    help='Pixels/stars used: lamp-off S/err above this (default 10).')
    ap.add_argument('--rate-min', type=float, default=1.0,
                    help='Pixels used: lamp-off rate above this, DN/s (default 1).')
    ap.add_argument('--pedestal', choices=('poly', 'box'), default='poly',
                    help='Lamp pedestal map: 2-D polynomial over 32-px cell '
                         'medians (default) or photutils box medians.')
    ap.add_argument('--deg', type=int, default=4,
                    help='Polynomial degree of the pedestal map (default 4).')
    ap.add_argument('--box', type=int, default=128,
                    help='Cell size for --pedestal box, px (default 128).')
    ap.add_argument('--channels', action='store_true',
                    help='Add one offset per 128-column readout channel to the '
                         'pedestal map (bias steps between exposures).')
    ap.add_argument('--aperture', type=float, default=3.0,
                    help='Star aperture radius, px (default 3).')
    ap.add_argument('--max-pixels', type=int, default=400_000,
                    help='Random subsample of fitted pixels per level (default 4e5).')
    ap.add_argument('--max-pedestal-resid', type=float, default=0.0,
                    metavar='FRAC',
                    help='Mask pixels whose local (32-px cell) |(Delta - P) / P| '
                         'exceeds FRAC before the fit. 0 = disabled (default). '
                         'Experiments on SCAs 9 and 18 show that masking the '
                         'bright regions where the LED polynomial fails '
                         'biases alpha toward whatever subset survives; those '
                         'SCAs need a different pedestal model, not a mask.')
    ap.add_argument('--no-sat-check-max-pedestal', dest='sat_check_max_pedestal',
                    action='store_false',
                    help='Disable the "same stars at every level" cut. By '
                         'default stars whose aperture touches a BAD_DQ pixel '
                         '(incl. SATURATED) in the brightest-pedestal lamp-on '
                         'observation are dropped at every level, so the joint '
                         'fit sees the same star sample at every pedestal.')
    ap.set_defaults(sat_check_max_pedestal=True)
    ap.add_argument('--shared-pedestal-shape', action='store_true',
                    help='Reuse a pedestal shape fitted at the lowest-residual '
                         'level across all levels (P_j = amp_j * shape). '
                         'Stabilises faint-pedestal levels when the polynomial '
                         'fit is noisy. Off by default: on SCAs where the LED '
                         'shape varies with intensity (9, 18) a shared shape '
                         'is the wrong model.')
    ap.add_argument('--off-exposure', choices=('both', '1', '2'), default='both',
                    help='With two lamp-off exposures: take Delta against each '
                         'in turn (both, default) or only against exposure 1 '
                         'or 2 (the other selects the pixels/stars). See '
                         'exposure_flux.png: if lamp-off 2 differs from 1, '
                         'the choice changes alpha.')
    ap.add_argument('--no-compare-off-exposures', dest='compare_off_exposures',
                    action='store_false',
                    help='Skip the extra fits with each lamp-off exposure '
                         'alone (fit.json off_exposure_fits; ~2x run time).')
    ap.add_argument('--image', choices=('data', 'dumo'), default='data',
                    help='Image to fit: the L2 data (default) or data + dumo, '
                         'the uniform-weight ramp fit (use a separate --out-dir).')
    ap.add_argument('--dumo-jumps', choices=('clip', 'keep', 'data'), default='clip',
                    help='With --image dumo: what happens on JUMP_DET pixels '
                         '(see roman_dumo.uniform_delta).')
    ap.add_argument('--workers', type=int, default=1,
                    help='Units in parallel (processes, ~1.5 GB each).')
    ap.add_argument('--task', type=int, help='Run only unit TASK of NTASKS (round robin).')
    ap.add_argument('--ntasks', type=int, default=1)
    ap.add_argument('--slurm-array', action='store_true',
                    help='--task/--ntasks from SLURM_ARRAY_TASK_ID/_COUNT.')
    ap.add_argument('--no-plots', action='store_true')
    args = ap.parse_args(argv)
    infos, sets = _inventory(args)
    todo = units(sets, set_labels=args.sets)
    if not args.inventory:
        write_inventory(args.out_dir, infos, sets)
    if args.slurm_array:
        args.task = int(os.environ['SLURM_ARRAY_TASK_ID'])
        args.ntasks = int(os.environ.get('SLURM_ARRAY_TASK_COUNT') or
                          int(os.environ['SLURM_ARRAY_TASK_MAX'])
                          - int(os.environ.get('SLURM_ARRAY_TASK_MIN', 0)) + 1)
    if args.task is not None:
        todo = todo[args.task::args.ntasks]
    _print_sets(sets, todo)
    p = Params(s_cal=args.s_cal, snr_min=args.snr_min, rate_min=args.rate_min,
               pedestal=args.pedestal, deg=args.deg, box=args.box,
               channels=args.channels,
               aperture=args.aperture, max_pixels=args.max_pixels,
               max_pedestal_resid=args.max_pedestal_resid,
               sat_check_max_pedestal=args.sat_check_max_pedestal,
               shared_pedestal_shape=args.shared_pedestal_shape,
               off_exposure=args.off_exposure,
               compare_off_exposures=args.compare_off_exposures,
               image=args.image, dumo_jumps=args.dumo_jumps)
    tasks = [(s, sca, p, args.out_dir, not args.no_plots,
              any(f.source == 'mast' for f in s.files)) for s, sca in todo]
    failed = []
    if args.workers > 1 and len(tasks) > 1:
        import multiprocessing as mp
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(args.workers, mp_context=mp.get_context('spawn')) as ex:
            results = list(ex.map(_run_unit, tasks))
    else:
        results = [_run_unit(t) for t in tasks]
    for label, sca, err, j in results:
        if err:
            failed.append((label, sca, err))
            _log(f'FAILED {label} SCA {sca:02d}: {err}')
        elif j:
            _log(f'{label} SCA {sca:02d}: pixel alpha = {j["alpha"]:.5f} '
                 f'± {j["alpha_err"]:.5f} ({j["crnl_pct_dex"]:+.3f} %/dex, '
                 f'{j["crnl_pct_4p4dex"]:+.3f} %/4.4dex)')
    if args.task is None:
        report(args.out_dir)
    return 1 if failed else 0


def cmd_list(argv):
    ap = argparse.ArgumentParser(prog='roman-lolo list',
                                 description='List the LOLO sets in the inputs.')
    _add_input_args(ap)
    ap.add_argument('--out-dir', help='Also write lolo_files.csv / lolo_sets.csv here.')
    args = ap.parse_args(argv)
    infos, sets = _inventory(args)
    if args.out_dir:
        write_inventory(args.out_dir, infos, sets)
    _print_sets(sets, units(sets, set_labels=args.sets))
    return 0


def cmd_report(argv):
    ap = argparse.ArgumentParser(prog='roman-lolo report',
                                 description='Combine sca_*_fit.json into lolo_summary.csv.')
    ap.add_argument('out_dir')
    args = ap.parse_args(argv)
    print(report(args.out_dir))
    return 0


@roman_cmdlog.logged('roman-lolo')
def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    cmds = {'run': cmd_run, 'list': cmd_list, 'report': cmd_report}
    if not argv or argv[0] not in cmds:
        print(__doc__)
        print('commands: list | run | report  (roman-lolo <command> -h)')
        return 2
    import matplotlib
    matplotlib.use('Agg')
    return cmds[argv[0]](argv[1:])


if __name__ == '__main__':
    sys.exit(main())
