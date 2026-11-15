"""roman-phot-rezp: correct the zeropoint of finished roman-phot outputs in place.

Until 2026-10-21 roman-phot measured L2 data converted to MJy/sr but took the
zeropoint for DN/s data (CRDS ``photmjsr`` x pixel area), so the conversion
was counted twice. Every magnitude was off by the same amount per SCA, and
the fluxes were right. A magnitude is ``-2.5 log10(flux) + zp_ab``, so the
fix is a shift per SCA, ``zp_new - zp_old``, with ``zp_old`` the value in
``{exp}_summary.csv`` and ``zp_new = -2.5 log10(1e6 * pixel_area) + 8.90``
(what roman-phot uses now). No data are streamed.

The pixel area is not in the outputs. It comes from the CRDS photom reference
file of each SCA (``pixelareasr``; the same number romancal writes to the L2
``meta.photometry.pixel_area``). There are two generations of those files:
the pre-flight ones (contexts up to roman_0067) and the flight ones
(roman_0072, 2026-09-24, on). Their pixel areas differ by ~0.3 % and their
``photmjsr`` by up to 25 %, so the stored ``zp_old`` says which pair roman-phot
used: each candidate ``(photmjsr, area)`` from both generations is tried,
and the one that reproduces ``zp_old`` to 1e-6 mag gives the exact area.

Per SCA, the status is

- ``ok``: ``zp_old`` already is the MJy/sr zeropoint (fixed roman-phot,
  CrowdPhot SCAs, or a folder fixed before): nothing to do.
- ``fixed``: ``zp_old`` is a CRDS DN/s zeropoint; shifted exactly.
- ``fallback``: ``zp_old`` = 27.5 (roman-phot ran without the ``crds``
  package). The area is the flight one, or the pre-flight one when the
  background columns show the L2 conversion of that generation; ~3 mmag
  uncertain when neither can be told apart.
- ``dn``: the photometry ran in DN/s (``--DN``); its zeropoint was right.
- ``unknown``: no candidate matches (e.g. ``--mosaic-dir`` outputs, which
  were never affected); left alone.
- ``no_zp``: no zeropoint (GRISM/PRISM, failed SCA).

Files changed in each exposure folder (only SCAs with a shift):

- ``*_point_sources.csv``, ``*_bright_stars.csv``, ``*_extended_sources.csv``,
  ``*_sources.csv``, ``*_artifacts.csv`` and ``--per-sca`` ``*_scaNN_*.csv``:
  every ``mag_*`` column that is not an error. The rest of each line is
  kept byte for byte.
- ``*_summary.csv``: ``zp_ab``, ``depth_ap``/``depth_psf`` (+ ``_pred``),
  ``depth_*_sigma_ujy``.
- ``*_magnitudes.png`` re-drawn from the corrected catalogs; ``zoo/*_zoo.html``
  and ``*_zoo_stamps.fits`` get the shifted magnitudes; ``*_digest.json``
  its ``depth_psf_median``.
- ``*_zp_fix.json``: what was done (old/new zeropoint per SCA, the CRDS file
  behind it), so the change can be audited or undone.

Not changed: the extended-source zoo PNGs (their labels are 0.1 mag and
re-cutting the stamps needs the images), the central digest log, and anything
downstream. Re-run the CSV-only tools after this (roman-catalog,
roman-catalog-plots, roman-trend, roman-ext-vet, ...); the end of the run
lists the downstream folders it found and the commands that made them.
"""

import argparse
import csv
import json
import math
import os
import re
import shutil
import sys
import tempfile
import time
from collections import Counter
from functools import lru_cache

import roman_cmdlog

ZP_TOL = 1e-6                 # mag: a candidate reproduces the stored zeropoint
OK_TOL = 1e-4                 # already the MJy/sr zeropoint (CrowdPhot uses 2.5 log10 3631)
FALLBACK_ZP = 27.5            # roman-phot's zeropoint when CRDS was unavailable
NOMINAL_PIXEL_AREA = (0.11 / 206265.0) ** 2   # roman-phot's area when the L2 has none
# Last CRDS context with the pre-flight photom files (roman_wfi_photom_0037-0054);
# roman_0072 (2026-09-24) brought the flight ones (0073-0090).
PREFLIGHT_CONTEXT = 'roman_0067.pmap'

CATALOG_KINDS = ('point_sources', 'bright_stars', 'extended_sources', 'sources', 'artifacts')
DEPTH_MAG_COLS = ('depth_ap', 'depth_ap_pred', 'depth_psf', 'depth_psf_pred')
DEPTH_UJY_COLS = ('depth_ap_sigma_ujy', 'depth_psf_sigma_ujy')
RECORD_SUFFIX = '_zp_fix.json'
# Outputs of the CSV-only tools that read roman-phot's magnitudes / zeropoints.
DOWNSTREAM_DIRS = ('catalog', 'analysis')


def _log(msg):
    print(f'[roman_phot_rezp] {msg}', file=sys.stderr)


def mjysr_zp(area):
    """AB zeropoint of a sum of MJy/sr pixels of area `area` sr (roman_phot.mosaic_zp_ab)."""
    return -2.5 * math.log10(1e6 * area) + 8.90


def crds_zp(photmjsr, area):
    """The DN/s zeropoint roman-phot applied (roman_photometry.apply_pam_and_get_zeropoint)."""
    return -2.5 * math.log10(photmjsr * 1e6 * area) + 8.90


def is_mag_column(name):
    return name.startswith('mag_') and not name.endswith('_err')


def _float(v):
    try:
        f = float(v)
    except (TypeError, ValueError):
        return None
    return f if math.isfinite(f) else None


# ---------------------------------------------------------------------------
# CRDS photom candidates
# ---------------------------------------------------------------------------

class Photom:
    """(photmjsr, pixelareasr) per (detector, filter, date) from the CRDS photom
    files of each context, through roman_crowdphot's JSON-RPC client (no
    crds package; files cached under $CRDS_PATH, ~120 kB each)."""

    def __init__(self, contexts):
        self.contexts = list(contexts)

    @lru_cache(maxsize=None)
    def _file(self, context, detector, day):
        import roman_crowdphot
        ctx = None if context == 'operational' else context
        return roman_crowdphot.crds_references(detector, 'F158', f'{day}T12:00:00',
                                               reftypes=('photom',), context=ctx)['photom']

    @lru_cache(maxsize=None)
    def _table(self, path):
        import asdf
        out = {}
        with asdf.open(path, lazy_load=True, memmap=False) as af:
            for filt, row in af['roman']['phot_table'].items():
                if not row:
                    continue
                vals = [row.get(k) for k in ('photmjsr', 'pixelareasr')]
                vals = [_float(getattr(v, 'value', v)) for v in vals]
                if all(vals):
                    out[str(filt).upper()] = tuple(vals)
        return out

    def candidates(self, detector, filter_name, start):
        """[{context, file, photmjsr, area}] in context order; raises when CRDS fails."""
        day = (start or '2026-10-01')[:10]
        out, seen = [], set()
        for ctx in self.contexts:
            path = self._file(ctx, str(detector).upper(), day)
            name = os.path.basename(path)
            if name in seen:
                continue
            seen.add(name)
            row = self._table(path).get(str(filter_name).upper())
            if row:
                out.append(dict(context=ctx, file=name, photmjsr=row[0], area=row[1]))
        return out


def solve_sca(zp_old, cands, conv_est=None):
    """Status and new zeropoint of one SCA. cands from Photom.candidates;
    conv_est = the L2 DN/s -> MJy/sr factor measured from the background
    columns (or None)."""
    res = dict(zp_old=zp_old, zp_new=zp_old, delta=0.0, file='', context='', area=None)
    if zp_old is None:
        return dict(res, status='no_zp')
    areas = [(c['area'], c) for c in cands] + [(NOMINAL_PIXEL_AREA, None)]
    for area, c in areas:
        if abs(zp_old - mjysr_zp(area)) < OK_TOL:
            return dict(res, status='ok', area=area, file=c['file'] if c else 'nominal',
                        context=c['context'] if c else '')
    for c in cands:
        for area, ca in areas:
            if abs(zp_old - crds_zp(c['photmjsr'], area)) < ZP_TOL:
                zp_new = mjysr_zp(area)
                return dict(res, status='fixed', zp_new=zp_new, delta=zp_new - zp_old,
                            area=area, file=c['file'], context=c['context'],
                            area_file=ca['file'] if ca else 'nominal')
    if abs(zp_old - FALLBACK_ZP) < ZP_TOL and cands:
        pick, note = cands[0], 'first context'
        if conv_est and len(cands) > 1:
            off = sorted((abs(math.log(c['photmjsr'] / conv_est)), i) for i, c in enumerate(cands))
            if off[0][0] < 0.01 and off[1][0] > 0.02:
                pick, note = cands[off[0][1]], 'L2 conversion from the background columns'
        zp_new = mjysr_zp(pick['area'])
        return dict(res, status='fallback', zp_new=zp_new, delta=zp_new - zp_old,
                    area=pick['area'], file=pick['file'], context=pick['context'], note=note)
    return dict(res, status='unknown')


# ---------------------------------------------------------------------------
# Finding exposure folders
# ---------------------------------------------------------------------------

def find_exposures(paths):
    """(folder, exp_label) of every roman-phot exposure folder under `paths`:
    a {label}_summary.csv with a {label}_metadata.csv next to it."""
    found = []
    for path in paths:
        if os.path.isfile(path):
            path = os.path.dirname(os.path.abspath(path))
        for d, dirs, files in os.walk(path):
            dirs[:] = sorted(x for x in dirs if not x.startswith('.tmp')
                             and x not in ('overlays', 'zoo', 'background', 'image'))
            names = set(files)
            for f in sorted(files):
                if f.endswith('_summary.csv') and f[:-12] + '_metadata.csv' in names:
                    found.append((d, f[:-12]))
    return sorted(set(found))


def _read_rows(path):
    with open(path, newline='') as fh:
        return list(csv.DictReader(fh))


def _filter_of(folder, label):
    m = re.search(r'_(f\d{3}|grism|prism)$', label, re.I)
    if m:
        return m.group(1).upper()
    p = os.path.join(folder, f'{label}_point_sources.csv')
    if os.path.exists(p):
        with open(p, newline='') as fh:
            row = next(csv.DictReader(fh), None)
        if row and row.get('filter'):
            return row['filter'].upper()
    return None


def _ran_in_dn(folder):
    """True when the last roman-phot command logged in this folder had --DN."""
    p = os.path.join(folder, 'roman_commands.log')
    if not os.path.exists(p):
        return False
    cmd, tool = None, None
    with open(p, errors='replace') as fh:
        for line in fh:
            if line.startswith('# ') and not line.startswith('#   '):
                parts = line.split()
                tool = parts[3] if len(parts) > 3 else None
            elif line.startswith('cd ') and tool == 'roman-phot':
                cmd = line
    return bool(cmd) and re.search(r'\s--DN(\s|$)', cmd) is not None


def _conv_estimates(row):
    """(L2 DN/s -> MJy/sr factor, photometry-image / DN/s sky ratio) from the
    summary's background columns: bkg_fit_mjysr is the DN/s map times the L2
    conversion, bkg_fit_median the DN/s map, bkg_level_mjysr the sky of the
    image the photometry ran on."""
    dn = _float(row.get('bkg_fit_median'))
    mj = _float(row.get('bkg_fit_mjysr'))
    lvl = _float(row.get('bkg_level_mjysr'))
    if not dn or dn <= 0:
        return None, None
    conv = mj / dn if mj and mj > 0 else None
    ratio = lvl / dn if lvl and lvl > 0 else None
    return conv, ratio


def plan_exposure(folder, label, photom):
    """Per-SCA solution for one exposure folder: dict(sca -> result), info."""
    rows = _read_rows(os.path.join(folder, f'{label}_summary.csv'))
    filt = _filter_of(folder, label)
    meta = (_read_rows(os.path.join(folder, f'{label}_metadata.csv')) or [{}])[0]
    start = meta.get('exp_start') or None
    dn_log = _ran_in_dn(folder)
    out = {}
    for row in rows:
        try:
            sca = int(float(row['sca']))
        except (KeyError, TypeError, ValueError):
            continue
        det = row.get('detector') or f'WFI{sca:02d}'
        zp_old = _float(row.get('zp_ab'))
        base = dict(sca=sca, detector=det, filter=filt, zp_old=zp_old, zp_new=zp_old,
                    delta=0.0, file='', context='', area=None)
        # roman-zp-correct / roman-phot's WFI correction (issue #213) sits on
        # top of the CRDS zeropoint: solve without it, keep it in zp_new.
        applied = _float(row.get('zp_correction_dmag')) or 0.0
        if applied:
            base['zp_correction_dmag'] = applied
        conv, ratio = _conv_estimates(row)
        if dn_log or (conv and ratio and abs(math.log(conv)) > math.log(1.15)
                      and abs(math.log(ratio)) < abs(math.log(ratio / conv))):
            out[sca] = dict(base, status='dn')
            continue
        if zp_old is None or not filt or filt in ('GRISM', 'PRISM'):
            out[sca] = dict(base, status='no_zp')
            continue
        try:
            cands = photom.candidates(det, filt, start)
        except Exception as exc:
            out[sca] = dict(base, status='no_crds', note=f'{type(exc).__name__}: {exc}')
            continue
        res = solve_sca(zp_old - applied, cands, conv)
        res['zp_old'], res['zp_new'] = zp_old, res['zp_new'] + applied
        out[sca] = dict(base, **res)
    return out, dict(filter=filt, start=start)


# ---------------------------------------------------------------------------
# Rewriting
# ---------------------------------------------------------------------------

def _fmt(x):
    return repr(float(x))


def shift_csv(src, dst, deltas, sca=None):
    """Copy CSV src to dst with every mag_* (not *_err) value shifted by
    deltas[row sca]. Only those cells change. Returns rows changed."""
    with open(src, newline='') as fh:
        text = fh.read()
    lines = text.splitlines(keepends=True)
    if not lines:
        return 0
    header = next(csv.reader([lines[0]]))
    cols = [i for i, c in enumerate(header) if is_mag_column(c)]
    i_sca = header.index('sca') if 'sca' in header else None
    if not cols or (i_sca is None and sca is None):
        return 0
    n = 0
    out = [lines[0]]
    for line in lines[1:]:
        body = line.rstrip('\r\n')
        if not body:
            out.append(line)
            continue
        vals = next(csv.reader([body]))
        try:
            d = deltas.get(int(float(vals[i_sca])) if i_sca is not None else sca)
        except (ValueError, IndexError):
            d = None
        if not d:
            out.append(line)
            continue
        changed = False
        for i in cols:
            v = _float(vals[i]) if i < len(vals) else None
            if v is not None:
                vals[i] = _fmt(v + d)
                changed = True
        if not changed:
            out.append(line)
            continue
        buf = _CsvLine()
        csv.writer(buf, lineterminator='').writerow(vals)
        out.append(buf.text + line[len(body):])
        n += 1
    with open(dst, 'w', newline='') as fh:
        fh.write(''.join(out))
    return n


class _CsvLine:
    def __init__(self):
        self.text = ''

    def write(self, s):
        self.text += s


def shift_summary(src, dst, sol, cols=None):
    """Summary with the new zp_ab and depths for the SCAs in `sol` with a shift.

    cols = {column: (default, {sca: value})} also sets those columns (strings)
    on the SCAs given, appending the column (default on the other rows) when
    the summary has none yet (roman-zp-correct)."""
    with open(src, newline='') as fh:
        lines = fh.read().splitlines(keepends=True)
    header = next(csv.reader([lines[0]]))
    cols = cols or {}
    new = [c for c in cols if c not in header]
    if new:
        eol = lines[0][len(lines[0].rstrip('\r\n')):]
        header += new
        buf = _CsvLine()
        csv.writer(buf, lineterminator='').writerow(header)
        lines[0] = buf.text + eol
    idx = {c: i for i, c in enumerate(header)}
    out = [lines[0]]
    for line in lines[1:]:
        body = line.rstrip('\r\n')
        vals = next(csv.reader([body])) if body else []
        try:
            sca = int(float(vals[idx['sca']]))
        except (KeyError, ValueError, IndexError):
            sca = None
        r = sol.get(sca) if sca is not None else None
        if not body or (not new and not (r and (r['delta'] or cols))):
            out.append(line)
            continue
        vals += [cols[c][0] for c in new]
        for c, (_, per_sca) in cols.items():
            if sca in per_sca:
                vals[idx[c]] = per_sca[sca]
        d = r['delta'] if r else 0.0
        if not d:
            buf = _CsvLine()
            csv.writer(buf, lineterminator='').writerow(vals)
            out.append(buf.text + line[len(body):])
            continue
        vals[idx['zp_ab']] = _fmt(r['zp_new'])
        for c in DEPTH_MAG_COLS:
            if c in idx and _float(vals[idx[c]]) is not None:
                vals[idx[c]] = _fmt(float(vals[idx[c]]) + d)
        for c in DEPTH_UJY_COLS:
            if c in idx and _float(vals[idx[c]]) is not None:
                vals[idx[c]] = _fmt(float(vals[idx[c]]) * 10 ** (-0.4 * d))
        buf = _CsvLine()
        csv.writer(buf, lineterminator='').writerow(vals)
        out.append(buf.text + line[len(body):])
    with open(dst, 'w', newline='') as fh:
        fh.write(''.join(out))


_ZOO_ROW_RE = re.compile(r'("sca":(\d+),"x":[^,]*,"y":[^,]*,"w":[^,]*,"ra":[^,]*,"dec":[^,]*,'
                         r'"mag":)(-?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)')


def shift_zoo_html(src, dst, deltas):
    """The zoo page's rows carry "sca" and "mag" (3 decimals): shift them."""
    with open(src, encoding='utf-8') as fh:
        text = fh.read()
    n = [0]

    def sub(m):
        d = deltas.get(int(m.group(2)))
        if not d:
            return m.group(0)
        n[0] += 1
        return m.group(1) + json.dumps(round(float(m.group(3)) + d, 3))
    text = _ZOO_ROW_RE.sub(sub, text)
    with open(dst, 'w', encoding='utf-8') as fh:
        fh.write(text)
    return n[0]


def shift_zoo_fits(src, dst, deltas):
    import numpy as np
    from astropy.io import fits
    with fits.open(src) as hdul:
        cat = hdul['CATALOG'].data
        mag = np.asarray(cat['mag_ab'], float).copy()
        sca = np.asarray(cat['sca'], int)
        for s, d in deltas.items():
            mag[sca == s] += d
        cat['mag_ab'] = mag
        hdul.writeto(dst, overwrite=True)
    return int(np.isin(sca, list(deltas)).sum())


def redraw_magnitudes(folder, label, dst):
    """Re-draw {label}_magnitudes.png from the (corrected) catalogs, as roman-phot does."""
    import numpy as np
    from astropy.table import Table
    import roman_phot
    pt_path = os.path.join(folder, f'{label}_point_sources.csv')
    bs_path = os.path.join(folder, f'{label}_bright_stars.csv')
    pt = Table.read(pt_path, format='ascii.csv')
    if 'mag_ab' not in pt.colnames:
        return False
    bs = Table.read(bs_path, format='ascii.csv') if os.path.exists(bs_path) else None
    bs = bs if bs is not None and 'mag_ab' in bs.colnames else None
    mags = [np.asarray(pt['mag_ab'], float)] + ([np.asarray(bs['mag_ab'], float)] if bs else [])
    import matplotlib
    # roman-phot's render workers have the serif font of its mosaic renders
    # set globally by the time the histogram is drawn: look the same.
    with matplotlib.rc_context({'font.family': 'serif',
                                'font.serif': ['Times New Roman', 'Times', 'DejaVu Serif']}):
        roman_phot.make_histograms_from_csv(None, dst, columns=['mag_ab'],
                                            table=Table({'mag_ab': np.concatenate(mags)}),
                                            overlay_table=bs, highlight_label='Bright stars')
    return True


def _install(tmp, final):
    """Move a staged file over the original. A rename where it works; else a
    copy (another filesystem, or a Mountpoint-S3 output root, which can
    overwrite a file but not rename one)."""
    try:
        os.replace(tmp, final)
    except OSError:
        shutil.copyfile(tmp, final)
        os.remove(tmp)


def apply_exposure(folder, label, sol, *, png=True, record=None, record_suffix=RECORD_SUFFIX,
                   summary_cols=None):
    """Rewrite the exposure's outputs for the SCAs with a shift. Everything is
    staged in a local temporary folder first, then put in place (summary
    last); a record marked in_progress meanwhile stops a second run from
    shifting twice after a crash.

    record / record_suffix / summary_cols (shift_summary's cols): another
    tool's record and summary columns (roman-zp-correct); default = this
    tool's {label}_zp_fix.json."""
    deltas = {s: r['delta'] for s, r in sol.items() if r['delta']}
    if not deltas and not summary_cols:
        return {}
    p = lambda name: os.path.join(folder, name)
    rec_path = p(label + record_suffix)
    with tempfile.TemporaryDirectory(prefix='rezp-') as stage:
        jobs = []      # (original, staged copy)
        counts = {}
        names = [f'{label}_{k}.csv' for k in CATALOG_KINDS]
        names += sorted(f for f in os.listdir(folder) if re.fullmatch(
            re.escape(label) + r'_sca\d\d_(point|ext|artifact|bright_star)\.csv', f))
        for name in names:
            if not os.path.exists(p(name)):
                continue
            m = re.search(r'_sca(\d\d)_', name)
            t = os.path.join(stage, name)
            n = shift_csv(p(name), t, deltas, sca=int(m.group(1)) if m else None)
            if n:
                jobs.append((p(name), t))
                counts[name] = n
        for path, fn in ((os.path.join(folder, 'zoo', f'{label}_zoo.html'), shift_zoo_html),
                         (p(f'{label}_zoo_stamps.fits'), shift_zoo_fits)):
            if os.path.exists(path):
                t = os.path.join(stage, os.path.basename(path))
                n = fn(path, t, deltas)
                if n:
                    jobs.append((path, t))
                    counts[os.path.relpath(path, folder)] = n
        summ = p(f'{label}_summary.csv')
        t_summ = os.path.join(stage, os.path.basename(summ))
        shift_summary(summ, t_summ, sol, cols=summary_cols)
        record = dict(record, state='in_progress', files=counts) if record is not None else dict(
                      tool='roman-phot-rezp', issue=171, state='in_progress',
                      time=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
                      code=_code_version(), exp_label=label,
                      scas={str(s): {k: r.get(k) for k in ('detector', 'filter', 'status',
                                                           'zp_old', 'zp_new', 'delta', 'file',
                                                           'context', 'area', 'area_file', 'note')
                                     if k in r}
                            for s, r in sorted(sol.items())},
                      files=counts)
        with open(rec_path, 'w') as fh:
            json.dump(record, fh, indent=1)
        for final, t in jobs:
            _install(t, final)
        _install(t_summ, summ)
    counts[os.path.basename(summ)] = len(deltas) or len(sol)
    # Derived outputs, from the corrected files.
    dig = p(f'{label}_digest.json')
    if os.path.exists(dig):
        try:
            import roman_phot_digest
            with open(dig) as fh:
                d = json.load(fh)
            if 'depth_psf_median' in d:
                d['depth_psf_median'] = roman_phot_digest._median(
                    r.get('depth_psf') for r in _read_rows(summ))
                with open(dig, 'w') as fh:
                    json.dump(d, fh, indent=1)
                counts[os.path.basename(dig)] = 1
        except Exception as exc:
            _log(f'WARNING {label}: digest not updated: {type(exc).__name__}: {exc}')
    mag_png = p(f'{label}_magnitudes.png')
    if png and os.path.exists(mag_png):
        try:
            if redraw_magnitudes(folder, label, mag_png):
                counts[os.path.basename(mag_png)] = 1
        except Exception as exc:
            _log(f'WARNING {label}: magnitudes.png not re-drawn: {type(exc).__name__}: {exc}')
    record.update(state='done', files=counts)
    with open(rec_path, 'w') as fh:
        json.dump(record, fh, indent=1)
    return counts


def _code_version():
    try:
        info = roman_cmdlog.code_info()
        return f"{info.get('version', '')} @ {info.get('commit', '')}".strip()
    except Exception:
        return ''


def _record_state(folder, label):
    path = os.path.join(folder, label + RECORD_SUFFIX)
    if not os.path.exists(path):
        return None
    try:
        with open(path) as fh:
            return json.load(fh).get('state')
    except (OSError, ValueError):
        return 'unreadable'


# ---------------------------------------------------------------------------
# Downstream outputs
# ---------------------------------------------------------------------------

def _logged_commands(folder):
    """{tool: last command} from a folder's roman_commands.log."""
    p = os.path.join(folder, 'roman_commands.log')
    out, tool = {}, None
    if not os.path.exists(p):
        return out
    with open(p, errors='replace') as fh:
        for line in fh:
            if line.startswith('# ') and not line.startswith('#   '):
                parts = line.split()
                tool = parts[3] if len(parts) > 3 else None
            elif line.startswith('cd ') and tool:
                out[tool] = line.strip()
    return out


def downstream(program_dirs):
    """[(folder, {tool: command})] under each program's catalog/ and analysis/:
    outputs made from the old magnitudes. Folders with a roman_commands.log
    give the command that made them; a top folder without any is listed bare."""
    found = []
    for prog in sorted(program_dirs):
        for sub in DOWNSTREAM_DIRS:
            top = os.path.join(prog, sub)
            if not os.path.isdir(top):
                continue
            here = []
            for d, dirs, files in os.walk(top):
                dirs.sort()
                cmds = _logged_commands(d) if 'roman_commands.log' in files else {}
                cmds.pop('roman-phot-rezp', None)
                if cmds:
                    here.append((d, cmds))
            found.extend(here or [(top, {})])
    return found


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

REPORT_COLS = ('folder', 'exp_label', 'sca', 'detector', 'filter', 'status', 'zp_old', 'zp_new',
               'delta', 'file', 'context', 'area', 'note')


def build_parser():
    ap = argparse.ArgumentParser(
        prog='roman-phot-rezp',
        description='Correct the zeropoint of finished roman-phot outputs in place (no streaming): '
                    'roman-phot before 2026-10-21 applied the CRDS DN/s zeropoint to MJy/sr data. '
                    'Shifts every magnitude per SCA, fixes zp_ab and the depths in summary.csv, '
                    're-draws magnitudes.png. Safe to re-run: fixed folders read as ok.')
    ap.add_argument('paths', nargs='+', metavar='PATH',
                    help='roman-phot output root, program folder(s) or exposure folder(s); '
                         'searched recursively for {exp}_summary.csv + {exp}_metadata.csv')
    ap.add_argument('--dry-run', action='store_true',
                    help='Report what would change; write nothing')
    ap.add_argument('--report', metavar='CSV',
                    help='Write one row per exposure and SCA (status, old/new zp, shift, CRDS file)')
    ap.add_argument('--crds-context', action='append', metavar='PMAP',
                    help="CRDS contexts whose photom files are tried (repeatable; default: the "
                         f"operational one and {PREFLIGHT_CONTEXT}, the last pre-flight one)")
    ap.add_argument('--no-png', action='store_true', help='Do not re-draw {exp}_magnitudes.png')
    ap.add_argument('--quiet', action='store_true', help='Only the totals')
    return ap


@roman_cmdlog.logged('roman-phot-rezp')
def main(argv=None):
    args = build_parser().parse_args(argv)
    exps = find_exposures(args.paths)
    if not exps:
        _log('no roman-phot exposure folders found')
        return 1
    photom = Photom(args.crds_context or ['operational', PREFLIGHT_CONTEXT])
    _log(f'{len(exps)} exposure folder(s){" (dry run)" if args.dry_run else ""}')
    report, totals, programs, interrupted = [], Counter(), set(), []
    n_shift = 0
    for folder, label in exps:
        state = _record_state(folder, label)
        if state == 'in_progress':
            interrupted.append(folder)
            _log(f'SKIP {label}: an earlier run stopped half-way ({label}{RECORD_SUFFIX} '
                 'in_progress); check the files, then delete the record to retry')
            continue
        sol, _ = plan_exposure(folder, label, photom)
        totals.update(r['status'] for r in sol.values())
        report.extend(dict(r, folder=folder, exp_label=label) for r in sol.values())
        shifted = {s: r for s, r in sol.items() if r['delta']}
        stats = ', '.join(f'{k} {v}' for k, v in
                          sorted(Counter(r['status'] for r in sol.values()).items()))
        if shifted:
            d = [r['delta'] for r in shifted.values()]
            msg = (f'{label}: {stats}; shift {min(d):+.4f} … {max(d):+.4f} mag '
                   f'on {len(d)} SCA(s)')
            n_shift += 1
            if not args.dry_run:
                counts = apply_exposure(folder, label, sol, png=not args.no_png)
                msg += f'; {len(counts)} file(s) rewritten'
            parent = os.path.dirname(os.path.abspath(folder))
            programs.add(os.path.dirname(parent) if os.path.basename(parent) == 'exposures'
                         else parent)
        else:
            msg = f'{label}: {stats}; nothing to change'
        if not args.quiet:
            _log(msg)
        for r in sol.values():
            if r['status'] in ('unknown', 'no_crds') and not args.quiet:
                _log(f'  SCA {r["sca"]:02d}: {r["status"]} (zp_ab {r["zp_old"]})'
                     + (f': {r["note"]}' if r.get('note') else ''))
    if args.report:
        os.makedirs(os.path.dirname(os.path.abspath(args.report)), exist_ok=True)
        with open(args.report, 'w', newline='') as fh:
            w = csv.DictWriter(fh, REPORT_COLS, extrasaction='ignore')
            w.writeheader()
            w.writerows(report)
        _log(f'report -> {args.report}')
    _log('SCAs: ' + (', '.join(f'{k} {v}' for k, v in sorted(totals.items())) or 'none')
         + f'; exposures {"to change" if args.dry_run else "changed"}: {n_shift} of {len(exps)}')
    if totals.get('fallback'):
        _log('fallback SCAs (zp_ab 27.5, roman-phot ran without crds): area from the CRDS photom '
             'file, ~3 mmag uncertain when the L2 generation could not be told')
    stale = downstream(programs)
    if stale:
        _log('made from the old magnitudes, re-run (no streaming except roman-catalog-force / '
             'roman-zoo-force):')
        for d, cmds in stale:
            _log(f'  {d}')
            for tool, cmd in sorted(cmds.items()):
                _log(f'      {cmd}')
    return 2 if interrupted else 0


if __name__ == '__main__':
    sys.exit(main())
