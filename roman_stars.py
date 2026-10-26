#!/usr/bin/env python
"""Every good star in a roman-phot output tree: one catalog, Gaia/2MASS
matches and population plots (issue #169).

roman-phot writes one folder per exposure ({root}/{program}/exposures/{label}/).
This tool walks every program under ROOT, keeps the stellar detections with
clean photometry (cuts below), cross-matches them on the sky across all
exposures and programs, and gives each star a mean magnitude per filter.
Stars with a Gaia DR3 counterpart get Gaia photometry, parallax and GSP-Phot
parameters, plus 2MASS, Pan-STARRS1 and AllWISE through Gaia's own
best-neighbour tables.

Outputs (ROOT/analysis/stars/ unless --out-dir):

    stars_catalog.csv      one row per star: ra, dec, programs, n_det, and per
                           filter {f}_mag, {f}_mag_err, {f}_nobs, {f}_rms,
                           {f}_chi2r (scatter after removing each exposure x
                           SCA's zeropoint offset), {f}_nsat (saturated-core
                           detections); gaia_*, tmass_*, ps1_*, wise_*.
                           Same column names as roman-catalog, so
                           roman-catalog-plots reads it too (--only
                           cmd,ccd,counts,depth,gaia: its sky plot assumes one
                           field and runs out of memory on a whole tree).
    stars_exposures.csv    per exposure: detections read, kept, why the rest
                           were cut, zeropoint fallback, median Roman - Gaia G
                           and Roman - 2MASS offsets (zeropoint check),
                           relative zeropoint offset vs the other exposures
    stars_programs.csv     per program x filter: stars, depth, Gaia/2MASS
                           matches and their median offsets
    stars_scas.csv         the same offsets per program x filter x SCA
                           (detector-to-detector zeropoint check)
    stars_variables.csv    stars whose relative scatter is far above their
                           errors (>= 5 detections, chi2r > 10, rms > 0.05)
    stars_cuts.json        the cuts used and how many detections each removed
    stars_cmd.png          Hess diagrams, adjacent filter pairs, all stars
    stars_cmd_programs.png one Hess diagram per program (its best-covered pair)
    stars_gaia_cmd.png     Gaia CMD (apparent and absolute), Kiel diagram,
                           GSP-Phot distances: what kind of stars these are
    stars_vs_gaia.png      Roman - Gaia G vs BP-RP per filter
    stars_vs_2mass.png     Roman - 2MASS (AB) vs J-Ks, F106 and redder
    stars_vs_ps1.png       Roman - Pan-STARRS1 vs g-i: F062 - r, F087 - z, F106 - y
    stars_color_terms.csv  running medians of those comparisons (colour terms)
    stars_teff.png         Roman colours vs GSP-Phot Teff
    stars_counts.png       magnitude distributions per filter and program
    stars_repeat.png       repeatability: rms vs magnitude per filter
    stars_sky.png          where the stars are (galactic Mollweide)

Good detection (per exposure, before matching; see CUTS / the options):
point-source or bright-star catalog, ePSF magnitude (flux_method psf), fit
not failed and not 'extrapolated' (> 90 % of the PSF masked), no psf_flag
except 'unmeasured' (size_locus, pair, ... are off the stellar locus or
blended), no ext_flag, not a bright star's neighbour (halo), at least
--edge px from the SCA edge, ePSF SNR >= --min-snr. Saturated bright stars
fitted on their wings stay in (marked {f}_nsat, drawn separately in the
comparison plots); --no-saturated drops them.

Big roots: `roman-stars ROOT --count` prints the number of array tasks, then
`sbatch --array=0-N slurm/run_tool.sbatch roman-stars ROOT --slurm-array` reads
--chunk (50) exposures per task into OUT/cache/parts, and a last `roman-stars ROOT`
(or the same sbatch job, after the array) matches them. Catalogs are read in
500k-row chunks, so a 5 GB point-source CSV costs ~1 GB.

Parallel: exposures are read by --workers processes; the sky is cut into
--cell-deg cells (with a 1" margin) that are cross-matched by the same
number of processes; Gaia cones (cached per 0.3 deg cell) run in
--gaia-workers threads. Each program's kept detections are cached in
OUT/cache/, so a re-run only re-reads exposures that changed.

Usage
-----
    roman-stars /data/phot                        # every program under the root
    roman-stars /data/phot --programs 1043,1062 --filters F062,F106,F158
    roman-stars /data/phot --workers 16 --min-snr 20 --out-dir stars20
    roman-stars /data/phot --no-gaia              # no network
    roman-stars /data/phot --only cmd,gaia        # just these plots
"""

import argparse
import glob
import hashlib
import json
import os
import re
import sys
import time
from concurrent.futures import (FIRST_COMPLETED, ProcessPoolExecutor, ThreadPoolExecutor,
                                wait)
from multiprocessing import get_context

import numpy as np

import roman_cmdlog

_LABEL_RE = re.compile(r'^(?P<visit_id>\d{19})_(?P<exposure>\d{4})_(?P<filter>f\d{3})$')

# Detection cuts (defaults of the CLI options).
CUTS = {'min_snr': 10.0, 'edge': 10, 'saturated': True, 'bs_neighbours': False,
        'max_chi2r': None, 'zp_fallback': True, 'crowded': True}
_OK_PSF_FLAGS = ('', 'unmeasured')
CUT_REASONS = ('not_point', 'no_mag', 'not_epsf', 'psf_failed', 'psf_extrapolated',
               'psf_flag', 'ext_flag', 'bs_neighbour', 'edge', 'snr', 'chi2r', 'saturated',
               'zp_fallback', 'crowded')
SAT_MASKED = 0.2                # psf_masked_frac above this: saturated core (25x25 box fit)
ZP_FALLBACK = 27.5              # roman-phot's zp_ab when CRDS has none
CROWD_FRAC = 0.1                # roman-phot summary crowd_frac above this: crowded SCA
NPIX = 4088
_READ_COLS = ('x', 'y', 'ra', 'dec', 'sca', 'mag_ab', 'mag_err', 'snr', 'snr_psf', 'class',
              'bs_flag', 'psf_flag', 'ext_flag', 'psf_fit_flag', 'flux_method', 'psf_chi2r',
              'psf_masked_frac')
_CACHE_VERSION = 1

# 2MASS band (Vega -> AB) compared with each Roman filter; x axis J - Ks.
# F062/F087 are too far from J for one colour to carry the term: PS1 instead.
TMASS_BAND = {'f106': 'j', 'f129': 'j', 'f146': 'h', 'f158': 'h', 'f184': 'h', 'f213': 'ks'}
# Pan-STARRS1 band (AB) for the blue filters; x axis g - i.
PS1_BAND = {'f062': 'r', 'f087': 'z', 'f106': 'y'}
TMASS_AB = {'j': 0.91, 'h': 1.39, 'ks': 1.85}
GAIA_REF = (0.8, 1.2)           # BP-RP window for the per-program/exposure Roman - G offset
TMASS_REF = (0.4, 0.7)          # J-Ks window for the Roman - 2MASS offset

# Gaia archive queries (TAP upload of the matched source_ids, see
# roman_seds.query_archive); 2MASS/PS1/AllWISE through Gaia's best neighbours.
_GAIA_QUERY = """SELECT u.source_id, g.phot_g_mean_mag, g.phot_bp_mean_mag,
 g.phot_rp_mean_mag, g.parallax, g.parallax_error, g.pmra, g.pmdec, g.ruwe,
 g.phot_variable_flag, g.non_single_star, ap.teff_gspphot, ap.logg_gspphot, ap.mh_gspphot,
 ap.ag_gspphot, ap.ebpminrp_gspphot, ap.distance_gspphot, ap.classprob_dsc_combmod_star
FROM tap_upload.ids AS u JOIN gaiadr3.gaia_source AS g ON g.source_id = u.source_id
LEFT JOIN gaiadr3.astrophysical_parameters AS ap ON ap.source_id = u.source_id"""
SURVEYS = ('tmass', 'ps1', 'wise')


def _log(msg):
    print(f'[roman_stars] {msg}', file=sys.stderr, flush=True)


# ---------------------------------------------------------------------------
# Finding and reading exposures
# ---------------------------------------------------------------------------

def find_exposures(root, programs=None, filters=None, threads=16):
    """[(program, label, folder, stamp)] for every roman-phot exposure under root.

    stamp = sizes and mtimes of the catalogs + summary (None: unfinished run,
    no summary). Listings and stats run in threads (S3/network mounts).
    """
    from roman_sky import find_programs
    filters = {f.lower() for f in filters} if filters else None
    jobs = []
    for prog, _, labels in find_programs(root, programs):
        for label, d in labels:
            m = _LABEL_RE.match(label)
            if m and (not filters or m['filter'] in filters):
                jobs.append((prog, label, d))

    def stamp(job):
        _, label, d = job
        out = []
        for suffix in ('summary', 'point_sources', 'bright_stars'):
            try:
                st = os.stat(os.path.join(d, f'{label}_{suffix}.csv'))
                out.append(f'{st.st_size}:{int(st.st_mtime)}')
            except OSError:
                if suffix == 'summary':
                    return None
                out.append('-')
        return ';'.join(out) if out[1:] != ['-', '-'] else None

    with ThreadPoolExecutor(max(1, threads)) as ex:
        stamps = list(ex.map(stamp, jobs))
    out = [(*j, s) for j, s in zip(jobs, stamps) if s is not None]
    if len(out) < len(jobs):
        _log(f'{len(jobs) - len(out)} exposure folder(s) without a summary or star catalog '
             f'skipped (unfinished runs?)')
    return out


def _read(path, cols):
    import pandas as pd
    return pd.read_csv(path, usecols=lambda c: c in cols, low_memory=False)


def _str(t, col):
    if col not in t:
        return np.full(len(t), '', dtype=object)
    return t[col].fillna('').astype(str).str.strip().to_numpy()


def _num(t, col, fill=np.nan):
    if col not in t:
        return np.full(len(t), fill)
    import pandas as pd
    return pd.to_numeric(t[col], errors='coerce').to_numpy(float)


CHUNK_ROWS = 500_000        # rows per pandas chunk: a 5 GB catalog never sits in memory whole


def _read_chunks(path, cols):
    import pandas as pd
    return pd.read_csv(path, usecols=lambda c: c in cols, low_memory=False,
                       chunksize=CHUNK_ROWS)


def _cut_chunk(t, rec, zp, crowd, cuts):
    """Apply the cuts to one table: (kept detection arrays or None, ok-position ra, dec).
    Adds the per-reason counts to rec."""
    n = len(t)
    rec['n_read'] += n
    if n == 0 or 'ra' not in t:
        return None, np.empty(0), np.empty(0)
    ra, dec = _num(t, 'ra'), _num(t, 'dec')
    ok = np.isfinite(ra) & np.isfinite(dec)
    sca = np.nan_to_num(_num(t, 'sca', 0), nan=0).astype(int)
    mag, err = _num(t, 'mag_ab'), _num(t, 'mag_err')
    x, y = _num(t, 'x'), _num(t, 'y')
    method = _str(t, 'flux_method')
    snr = np.where(method == 'psf', _num(t, 'snr_psf'), _num(t, 'snr'))
    chi2r = _num(t, 'psf_chi2r')
    masked = np.nan_to_num(_num(t, 'psf_masked_frac'), nan=0.0)
    fit_flag = _str(t, 'psf_fit_flag')
    sat = masked > SAT_MASKED
    zpfb = np.array([zp.get(s, np.nan) == ZP_FALLBACK for s in sca])
    crowded = np.array([crowd.get(s, 0.0) > CROWD_FRAC for s in sca])
    e = cuts['edge']
    tests = {
        'not_point': (_str(t, 'class') == 'point') if 'class' in t else np.ones(n, bool),
        'no_mag': ok & np.isfinite(mag) & np.isfinite(err) & (err > 0),
        'not_epsf': method == 'psf',
        'psf_failed': fit_flag != 'failed',
        'psf_extrapolated': fit_flag != 'extrapolated',
        'psf_flag': np.isin(_str(t, 'psf_flag'), _OK_PSF_FLAGS),
        'ext_flag': _str(t, 'ext_flag') == '',
        'bs_neighbour': (np.ones(n, bool) if cuts['bs_neighbours']
                         else _str(t, 'bs_flag') != 'bs_neighbour'),
        'edge': (x >= e) & (x <= NPIX - 1 - e) & (y >= e) & (y <= NPIX - 1 - e),
        'snr': snr >= cuts['min_snr'],
        'chi2r': (np.ones(n, bool) if cuts['max_chi2r'] is None
                  else ~(chi2r > cuts['max_chi2r'])),
        'saturated': np.ones(n, bool) if cuts['saturated'] else ~sat,
        'zp_fallback': np.ones(n, bool) if cuts['zp_fallback'] else ~zpfb,
        'crowded': np.ones(n, bool) if cuts['crowded'] else ~crowded,
    }
    keep = np.ones(n, bool)
    for r in CUT_REASONS:           # each detection counted under the first cut it fails
        fail = keep & ~tests[r]
        rec[f'cut_{r}'] += int(fail.sum())
        keep &= ~fail
    rec['n_kept'] += int(keep.sum())
    det = None
    if keep.any():
        det = {'ra': ra[keep], 'dec': dec[keep], 'mag': mag[keep].astype(np.float32),
               'err': err[keep].astype(np.float32), 'snr': snr[keep].astype(np.float32),
               'sca': sca[keep].astype(np.int8), 'sat': sat[keep], 'zpfb': zpfb[keep],
               'crowded': crowded[keep]}
    return det, ra[ok].astype(np.float32), dec[ok].astype(np.float32)


def read_exposure(job):
    """(exposure record, detection arrays) after the cuts. Runs in a worker.

    The catalogs are read in chunks of CHUNK_ROWS rows (some are > 5 GB)."""
    import pandas as pd
    prog, label, d, cuts = job
    m = _LABEL_RE.match(label)
    rec = {'program': prog, 'exp_label': label, 'visit_id': m['visit_id'],
           'exposure': int(m['exposure']), 'filter': m['filter'], 'exp_start': '',
           'gal_b': np.nan, 'n_read': 0, 'n_kept': 0, 'error': ''}
    rec.update({f'cut_{r}': 0 for r in CUT_REASONS})
    dets, ras, decs = [], [], []
    try:
        s = _read(os.path.join(d, f'{label}_summary.csv'), {'sca', 'zp_ab', 'crowd_frac'})
        zp = dict(zip(s['sca'].astype(int), _num(s, 'zp_ab')))
        crowd = dict(zip(s['sca'].astype(int), _num(s, 'crowd_frac')))
        meta = os.path.join(d, f'{label}_metadata.csv')
        if os.path.exists(meta):
            mt = _read(meta, {'exp_start', 'gal_b_deg'})
            if len(mt):
                rec['exp_start'] = str(mt['exp_start'].iloc[0]) if 'exp_start' in mt else ''
                rec['gal_b'] = float(_num(mt, 'gal_b_deg')[0])
        rec['n_scas'] = len(zp)
        rec['zp_fallback'] = bool(any(z == ZP_FALLBACK for z in zp.values()))
        rec['crowded_scas'] = int(sum(c > CROWD_FRAC for c in crowd.values()
                                      if np.isfinite(c)))
        for suffix in ('point_sources', 'bright_stars'):
            p = os.path.join(d, f'{label}_{suffix}.csv')
            if os.path.exists(p) and os.path.getsize(p) > 0:
                for t in _read_chunks(p, set(_READ_COLS)):
                    det, ra, dec = _cut_chunk(t, rec, zp, crowd, cuts)
                    ras.append(ra)
                    decs.append(dec)
                    if det is not None:
                        dets.append(det)
    except Exception as e:          # one bad file must not stop a tree-wide sweep
        return dict(rec, error=f'{type(e).__name__}: {e}'), None
    ra, dec = (np.concatenate(v) if v else np.empty(0) for v in (ras, decs))
    if len(ra):
        rec['ra_c'] = float(np.median(ra))
        rec['dec_c'] = float(np.median(dec))
    if not dets:
        return rec, None
    return rec, {k: np.concatenate([x[k] for x in dets]) for k in dets[0]}


_DET_KEYS = ('ra', 'dec', 'mag', 'err', 'snr', 'sca', 'sat', 'zpfb', 'crowded')


def _cuts_key(cuts):
    return hashlib.sha1(json.dumps([_CACHE_VERSION, sorted(cuts.items())]).encode()).hexdigest()[:12]


def _load_cache(path, key):
    """{label: (stamp, rec, det)} from a program cache file, or {}."""
    if not os.path.exists(path):
        return {}
    try:
        z = np.load(path, allow_pickle=False)
        if str(z['cuts_key']) != key:
            return {}
        recs = json.loads(str(z['recs']))
        labels = [r['exp_label'] for r in recs]
        stamps = json.loads(str(z['stamps']))
        bounds = z['bounds']
        arr = {k: z[k] for k in _DET_KEYS}      # NpzFile re-reads on every access
        out = {}
        for i, (lab, rec, st) in enumerate(zip(labels, recs, stamps)):
            a, b = bounds[i], bounds[i + 1]
            det = {k: arr[k][a:b] for k in _DET_KEYS} if b > a else None
            out[lab] = (st, rec, det)
        return out
    except Exception as e:
        _log(f'WARNING ignoring unreadable cache {path}: {type(e).__name__}: {e}')
        return {}


def _save_cache(path, key, items):
    """items: [(stamp, rec, det)] of one program."""
    sizes = [0 if det is None else len(det['ra']) for _, _, det in items]
    bounds = np.concatenate([[0], np.cumsum(sizes)]).astype(np.int64)
    arrays = {}
    for k in _DET_KEYS:
        parts = [det[k] for _, _, det in items if det is not None]
        arrays[k] = np.concatenate(parts) if parts else np.array([])
    tmp = path + '.tmp.npz'
    np.savez(tmp, cuts_key=key, recs=json.dumps([r for _, r, _ in items], default=float),
             stamps=json.dumps([s for s, _, _ in items]), bounds=bounds, **arrays)
    os.replace(tmp, path)


def collect(root, *, programs=None, filters=None, cuts=None, workers=8, threads=16,
            cache_dir=None, after=None, before=None, stage=None):
    """(exposure records, detection arrays with 'exp' = record index).

    Exposures are read by `workers` processes; each program's kept detections
    are cached in cache_dir and reused while the files' sizes/mtimes and the
    cuts are unchanged.
    """
    cuts = dict(CUTS, **(cuts or {}))
    t0 = time.time()
    jobs = find_exposures(root, programs, filters, threads)
    _log(f'{len(jobs)} exposure(s) in {len({j[0] for j in jobs})} program(s) '
         f'({time.time() - t0:.1f} s listing)')
    key = _cuts_key(cuts)
    by_prog = {}
    for j in jobs:
        by_prog.setdefault(j[0], []).append(j)
    cached = {}
    if cache_dir:
        os.makedirs(cache_dir, exist_ok=True)
        for prog in by_prog:
            cached[prog] = _load_cache(os.path.join(cache_dir, f'det_{prog}.npz'), key)
        # exposures read by the SLURM array stage (--slurm-array) wait in parts/
        for pf in sorted(glob.glob(os.path.join(cache_dir, 'parts', 'part_*.npz'))):
            for label, item in _load_cache(pf, key).items():
                cached.setdefault(item[1]['program'], {}).setdefault(label, item)
    todo = [(prog, label, d, cuts) for prog, label, d, st in jobs
            if cached.get(prog, {}).get(label, (None,))[0] != st]
    if stage is not None:       # ('count', chunk) or ('task', chunk, k)
        chunk = stage[1]
        if stage[0] == 'count':
            print(-(-len(todo) // chunk))
            return None, None
        mine = todo[stage[2] * chunk:(stage[2] + 1) * chunk]
        _log(f'task {stage[2]}: {len(mine)} of {len(todo)} exposure(s) to read')
        if not mine:
            return None, None
        stamps = {j[1]: j[3] for j in jobs}
        items = []
        for k, job in enumerate(mine):
            rec, det = read_exposure(job)
            if rec.get('error'):
                _log(f'WARNING {rec["exp_label"]}: {rec["error"]}')
            else:
                items.append((stamps[job[1]], rec, det))
            if (k + 1) % 10 == 0:
                _log(f'  {k + 1}/{len(mine)} read ({time.time() - t0:.0f} s)')
        pdir = os.path.join(cache_dir, 'parts')
        os.makedirs(pdir, exist_ok=True)
        name = hashlib.sha1(' '.join(j[1] for j in mine).encode()).hexdigest()[:12]
        if items:
            _save_cache(os.path.join(pdir, f'part_{name}.npz'), key, items)
        _log(f'task {stage[2]} done: {len(items)} exposure(s) in {time.time() - t0:.0f} s')
        return None, None
    _log(f'reading {len(todo)} exposure(s) with {workers} process(es) '
         f'({len(jobs) - len(todo)} from cache)')
    fresh = {}
    t1 = time.time()
    if todo:
        if workers > 1 and len(todo) > 1:
            with ProcessPoolExecutor(workers, mp_context=get_context('spawn')) as ex:
                for k, (job, res) in enumerate(zip(todo, ex.map(read_exposure, todo,
                                                                chunksize=4))):
                    fresh[job[1]] = res
                    if (k + 1) % 200 == 0:
                        _log(f'  {k + 1}/{len(todo)} read ({time.time() - t1:.0f} s)')
        else:
            for job in todo:
                fresh[job[1]] = read_exposure(job)
        _log(f'read {len(todo)} exposure(s) in {time.time() - t1:.0f} s')
    recs, dets = [], []
    for prog, items in by_prog.items():
        prog_items = []
        for _, label, _, st in items:
            rec, det = fresh[label] if label in fresh else cached[prog][label][1:]
            prog_items.append((st, rec, det))
        if cache_dir and any(label in fresh for _, label, _, _ in items):
            _save_cache(os.path.join(cache_dir, f'det_{prog}.npz'), key,
                        [(st, r, d) for st, r, d in prog_items if not r.get('error')])
        for st, rec, det in prog_items:
            if rec.get('error'):
                _log(f'WARNING {rec["exp_label"]}: {rec["error"]}')
            if after and rec['exp_start'] and rec['exp_start'] < after:
                continue
            if before and rec['exp_start'] and rec['exp_start'] >= before:
                continue
            recs.append(rec)
            dets.append(det)
    det = {}
    for k in _DET_KEYS:
        parts = [d[k] for d in dets if d is not None]
        det[k] = np.concatenate(parts) if parts else np.array([])
    det['exp'] = np.concatenate([np.full(len(d['ra']), i, np.int32)
                                 for i, d in enumerate(dets) if d is not None]
                                or [np.array([], np.int32)])
    fb = [r['exp_label'] for r in recs if r.get('zp_fallback')]
    if fb:
        _log(f'WARNING {len(fb)} of {len(recs)} exposure(s) use roman-phot\'s zp_ab = '
             f'{ZP_FALLBACK} fallback on some SCAs: their magnitudes are not calibrated '
             f'(--no-zp-fallback drops those detections)')
    _log(f'{len(det["ra"])} good detection(s) from {len(recs)} exposure(s)')
    return recs, det


# ---------------------------------------------------------------------------
# Sky cells and cross-matching
# ---------------------------------------------------------------------------

def _band_cells(j, cell_deg):
    dec_c = -90.0 + (j + 0.5) * cell_deg
    return np.maximum(1, np.floor(360.0 * np.cos(np.radians(dec_c)) / cell_deg)).astype(int)


def cell_of(ra, dec, cell_deg):
    """Cell key (band * 100000 + index in band) of each position."""
    nb = int(np.ceil(180.0 / cell_deg))
    j = np.clip(np.floor((np.asarray(dec) + 90.0) / cell_deg).astype(int), 0, nb - 1)
    n = _band_cells(j, cell_deg)
    i = np.floor(np.mod(ra, 360.0) / (360.0 / n)).astype(int) % n
    return j.astype(np.int64) * 100000 + i


def assign_cells(ra, dec, cell_deg, margin_arcsec):
    """{cell key: detection indices} with each cell's 'margin' neighbours too.

    A star belongs to the cell its mean position falls in; the margin makes
    sure that cell sees all of its detections even when some fall over the edge.
    """
    m = margin_arcsec / 3600.0
    nb = int(np.ceil(180.0 / cell_deg))
    ra = np.mod(ra, 360.0)
    j0 = np.clip(np.floor((dec + 90.0) / cell_deg).astype(int), 0, nb - 1)
    lo = -90.0 + j0 * cell_deg
    keys, idx = [], []
    cosd = np.maximum(np.cos(np.radians(dec)), 1e-6)
    for dj in (-1, 0, 1):
        j = j0 + dj
        sel = (j >= 0) & (j < nb)
        if dj == -1:
            sel &= dec - lo < m
        elif dj == 1:
            sel &= lo + cell_deg - dec < m
        w = np.flatnonzero(sel)
        if not len(w):
            continue
        jj = j[w]
        n = _band_cells(jj, cell_deg)
        width = 360.0 / n
        i = np.floor(ra[w] / width).astype(int) % n
        pos = ra[w] - i * width
        mra = m / cosd[w]
        for di in (-1, 0, 1):
            s = (np.ones(len(w), bool) if di == 0 else
                 (pos < mra) if di == -1 else (width - pos < mra))
            s &= (n > 1) | (di == 0)
            keys.append(jj[s].astype(np.int64) * 100000 + (i[s] + di) % n[s])
            idx.append(w[s])
    keys, idx = np.concatenate(keys), np.concatenate(idx)
    order = np.lexsort((idx, keys))
    keys, idx = keys[order], idx[order]
    # A detection can reach one cell twice (narrow polar bands); keep it once.
    first = np.r_[True, (keys[1:] != keys[:-1]) | (idx[1:] != idx[:-1])]
    keys, idx = keys[first], idx[first]
    cut = np.flatnonzero(np.diff(keys)) + 1
    return {int(k[0]): v for k, v in zip(np.split(keys, cut), np.split(idx, cut))}


def _star_stats(src, n_src, filt, n_filt, mag, err, sat):
    """Per star and filter: inverse-variance mean mag (in flux), its error,
    number of detections, rms of the detections and chi2 per dof about the mean,
    number of saturated-core detections."""
    out = {}
    f = 10.0 ** (-0.4 * (mag.astype(float) - 25.0))
    fe = f * err.astype(float) / 1.0857
    for k in range(n_filt):
        m = filt == k
        s = src[m]
        w = 1.0 / fe[m] ** 2
        sw = np.bincount(s, w, n_src)
        n = np.bincount(s, minlength=n_src)
        with np.errstate(invalid='ignore', divide='ignore'):
            mean_f = np.bincount(s, w * f[m], n_src) / sw
            mean = np.where(n > 0, -2.5 * np.log10(mean_f) + 25.0, np.nan)
            emean = np.where(n > 0, 1.0857 / (np.sqrt(sw) * mean_f), np.nan)
            dm = mag[m] - mean[s]
            ss = np.bincount(s, dm ** 2, n_src)
            chi = np.bincount(s, (dm / err[m]) ** 2, n_src)
            rms = np.where(n > 1, np.sqrt(ss / np.maximum(n - 1, 1)), np.nan)
            chi2r = np.where(n > 1, chi / np.maximum(n - 1, 1), np.nan)
        out[k] = {'mag': mean, 'err': emean, 'n': n, 'rms': rms, 'chi2r': chi2r,
                  'nsat': np.bincount(s, sat[m].astype(float), n_src).astype(int)}
    return out


def match_cell(args):
    """Cross-match one sky cell; returns the stars it owns. Runs in a worker.

    args: (key, cell_deg, radius_arcsec, n_filt, idx, ra, dec, exp, filt, mag, err, sat)
    """
    import roman_catalog as rc
    key, cell_deg, radius, n_filt, idx, ra, dec, exp, filt, mag, err, sat = args
    xyz = rc._unit(ra, dec)
    _, exp_c = np.unique(exp, return_inverse=True)
    src = rc.match_detections(xyz, exp_c.astype(np.int64), radius)
    n_src = int(src.max()) + 1
    sums = np.column_stack([np.bincount(src, xyz[:, k], n_src) for k in range(3)])
    sra, sdec = rc._radec(sums)
    owned = cell_of(sra, sdec, cell_deg) == key
    keep = owned[src]
    new = np.full(n_src, -1, np.int64)
    new[owned] = np.arange(int(owned.sum()))
    src = new[src[keep]]
    n = int(owned.sum())
    stats = _star_stats(src, n, filt[keep], n_filt, mag[keep], err[keep], sat[keep])
    return {'key': key, 'det': idx[keep], 'src': src, 'ra': sra[owned], 'dec': sdec[owned],
            'stats': stats}


def match_all(det, filters, *, cell_deg=0.5, radius=0.25, workers=8):
    """Stars from all detections: (star table dict, star index per detection, cells).

    Cells are matched in `workers` processes (largest first)."""
    t0 = time.time()
    cells = assign_cells(det['ra'], det['dec'], cell_deg, margin_arcsec=4 * radius)
    fidx = det['filt']
    jobs = sorted(cells.items(), key=lambda kv: -len(kv[1]))
    _log(f'cross-matching {len(det["ra"])} detections in {len(cells)} sky cell(s) of '
         f'{cell_deg} deg ({workers} process(es), radius {radius}")')

    def args(k, ix):
        return (k, cell_deg, radius, len(filters), ix, det['ra'][ix], det['dec'][ix],
                det['exp'][ix], fidx[ix], det['mag'][ix], det['err'][ix], det['sat'][ix])

    results = []
    if workers > 1 and len(jobs) > 1:
        # At most 2 cells per worker in flight: each submitted cell holds a
        # copy of its detections until a worker picks it up.
        with ProcessPoolExecutor(workers, mp_context=get_context('spawn')) as ex:
            pending = set()
            for k, ix in jobs:
                if len(pending) >= 2 * workers:
                    done, pending = wait(pending, return_when=FIRST_COMPLETED)
                    results += [f.result() for f in done]
                pending.add(ex.submit(match_cell, args(k, ix)))
            results += [f.result() for f in pending]
        results.sort(key=lambda r: r['key'])
    else:
        results = [match_cell(args(k, ix)) for k, ix in sorted(jobs)]
    star_of = np.full(len(det['ra']), -1, np.int64)
    cols = {'ra': [], 'dec': [], 'cell': []}
    per_f = {k: {s: [] for s in ('mag', 'err', 'n', 'rms', 'chi2r', 'nsat')}
             for k in range(len(filters))}
    off = 0
    for r in results:
        n = len(r['ra'])
        star_of[r['det']] = r['src'] + off
        cols['ra'].append(r['ra'])
        cols['dec'].append(r['dec'])
        cols['cell'].append(np.full(n, r['key'], np.int64))
        for k in range(len(filters)):
            for s in per_f[k]:
                per_f[k][s].append(r['stats'][k][s])
        off += n
    stars = {c: np.concatenate(v) if v else np.array([]) for c, v in cols.items()}
    for k, f in enumerate(filters):
        for s, v in per_f[k].items():
            stars[f'{f}_{s}'] = np.concatenate(v) if v else np.array([])
    lost = int((star_of < 0).sum())
    _log(f'{off} star(s) in {time.time() - t0:.0f} s'
         + (f' ({lost} detection(s) lost on cell edges)' if lost else ''))
    return stars, star_of


# ---------------------------------------------------------------------------
# Star table
# ---------------------------------------------------------------------------

def finish_stars(stars, star_of, det, recs, filters):
    """Star-level columns: names, n_det, n_exp, programs, flags."""
    import roman_catalog as rc
    n = len(stars['ra'])
    m = star_of >= 0
    s = star_of[m]
    stars['n_det'] = np.bincount(s, minlength=n)
    stars['n_filters'] = sum((stars[f'{f}_n'] > 0).astype(int) for f in filters)
    e = det['exp'][m]
    pair = np.unique(s.astype(np.int64) * (len(recs) + 1) + e)
    stars['n_exp'] = np.bincount(pair // (len(recs) + 1), minlength=n)
    prog_names = sorted({r['program'] for r in recs})
    pidx = np.array([prog_names.index(r['program']) for r in recs])[e]
    pp, pc = np.unique(s.astype(np.int64) * len(prog_names) + pidx, return_counts=True)
    ps, pi = pp // len(prog_names), pp % len(prog_names)
    progs = [[] for _ in range(n)]
    best = np.full(n, -1)
    bestc = np.zeros(n)
    for a, b, c in zip(ps, pi, pc):
        progs[a].append(prog_names[b])
        if c > bestc[a]:
            best[a], bestc[a] = b, c
    stars['programs'] = np.array([';'.join(p) for p in progs], dtype=object)
    stars['program'] = np.array([prog_names[b] if b >= 0 else '' for b in best], dtype=object)
    stars['n_programs'] = np.array([len(p) for p in progs])
    stars['zp_fallback'] = np.bincount(s, det['zpfb'][m].astype(float), n) > 0
    stars['crowded'] = np.bincount(s, det['crowded'][m].astype(float), n) > 0
    mjd = _mjd([r['exp_start'] for r in recs])
    stars['mjd_first'] = _group_min(s, mjd[e], n)
    stars['mjd_last'] = -_group_min(s, -mjd[e], n)
    stars['roman_source_id'] = rc.iau_names(stars['ra'], stars['dec'], prefix='ROMANSTAR')
    stars['class'] = np.full(n, 'star', dtype=object)
    from astropy.coordinates import SkyCoord
    c = SkyCoord(stars['ra'], stars['dec'], unit='deg').galactic
    stars['gal_l'], stars['gal_b'] = c.l.deg, c.b.deg
    return stars


def _mjd(starts):
    from astropy.time import Time
    out = np.full(len(starts), np.nan)
    for i, t in enumerate(starts):
        if t:
            try:
                out[i] = Time(t).mjd
            except ValueError:
                pass
    return out


def _group_min(s, v, n):
    out = np.full(n, np.inf)
    ok = np.isfinite(v)
    np.minimum.at(out, s[ok], v[ok])
    return np.where(np.isfinite(out), out, np.nan)


def relative_repeat(stars, star_of, det, filters, *, max_err=0.02, min_n=3):
    """Re-do {f}_rms / {f}_chi2r on relative photometry.

    Exposure-level zeropoint changes (settling, ice, a different calibration)
    would make every star look variable. Each exposure x SCA gets an offset =
    median(detection - star mean) over its unsaturated stars with errors <
    max_err seen at least min_n times; rms and chi2 are then measured about
    the star's mean after removing it. The means themselves are not changed.
    Returns the offset per detection (0 where none could be measured).
    """
    n = len(stars['ra'])
    m = star_of >= 0
    s = np.where(m, star_of, 0)
    mean = np.full(len(s), np.nan)
    nobs = np.zeros(len(s), int)
    for k, f in enumerate(filters):
        sel = det['filt'] == k
        mean[sel] = stars[f'{f}_mag'][s[sel]]
        nobs[sel] = stars[f'{f}_n'][s[sel]]
    dm = det['mag'] - mean
    ref = m & ~det['sat'] & (det['err'] < max_err) & (nobs >= min_n) & np.isfinite(dm)
    key = det['exp'].astype(np.int64) * 64 + det['sca']
    off = np.zeros(len(s))
    if ref.any():
        uk, inv = np.unique(key[ref], return_inverse=True)
        order = np.argsort(inv, kind='stable')
        bounds = np.searchsorted(inv[order], np.arange(len(uk) + 1))
        vals = dm[ref][order]
        med = np.array([np.median(vals[a:b]) if b - a >= 5 else 0.0
                        for a, b in zip(bounds[:-1], bounds[1:])])
        pos = np.clip(np.searchsorted(uk, key), 0, len(uk) - 1)
        off = np.where(uk[pos] == key, med[pos], 0.0)
    st = _star_stats(s[m], n, det['filt'][m], len(filters), (det['mag'] - off)[m],
                     det['err'][m], det['sat'][m])
    for k, f in enumerate(filters):
        stars[f'{f}_rms'] = st[k]['rms']
        stars[f'{f}_chi2r'] = st[k]['chi2r']
    return off


# ---------------------------------------------------------------------------
# Gaia and the surveys behind it
# ---------------------------------------------------------------------------

def gaia_cone_esa(ra, dec, radius_deg, *, g_limit=21.0, tries=3):
    """One Gaia DR3 cone from the ESA Gaia archive (TAP), the same columns as
    roman_phot.query_gaia_region (MAST)."""
    from astroquery.gaia import Gaia
    from roman_phot import _GAIA_COLS
    q = (f"SELECT {', '.join(_GAIA_COLS)} FROM gaiadr3.gaia_source WHERE "
         f"1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, "
         f"{radius_deg:.6f})) AND phot_g_mean_mag < {g_limit}")
    for k in range(tries):
        try:
            return Gaia.launch_job_async(q, verbose=False).get_results()
        except Exception as e:
            if k == tries - 1:
                raise
            _log(f'Gaia archive cone failed ({str(e).splitlines()[0][:120]}), retrying')
            time.sleep(10 * (k + 1))


def gaia_cone_query(source='auto', probe=(266.4, -29.0)):
    """Cone function for roman_catalog.gaia_for_positions: 'mast'
    (roman_phot.query_gaia_region), 'esa' (gaia_cone_esa), or 'auto' = MAST if
    a tiny probe cone works in this environment (astroquery versions differ),
    else ESA."""
    from roman_phot import query_gaia_region
    if source == 'mast':
        return query_gaia_region
    if source == 'esa':
        return gaia_cone_esa
    try:
        query_gaia_region(*probe, 0.002, g_limit=21.0)
        return query_gaia_region
    except Exception as e:
        _log(f'MAST Gaia cone does not work here ({type(e).__name__}: '
             f'{str(e).splitlines()[0][:100]}); using the ESA Gaia archive')
        return gaia_cone_esa


def add_gaia(stars, det, star_of, recs, *, cache_dir, g_limit=21.0, radius=0.3, workers=4,
             source='auto'):
    """Gaia DR3 match per sky cell (cones cached per 0.3 deg cell, moved to each
    cell's median observation epoch): gaia_source_id, gaia_sep_arcsec,
    gaia_g_mag, gaia_rp_mag."""
    import roman_catalog as rc
    from astropy.time import Time
    query = gaia_cone_query(source)
    n = len(stars['ra'])
    stars['gaia_source_id'] = np.zeros(n, np.int64)
    stars['gaia_sep_arcsec'] = np.full(n, np.nan)
    stars['gaia_g_mag'] = np.full(n, np.nan)
    stars['gaia_rp_mag'] = np.full(n, np.nan)
    mjd = _mjd([r['exp_start'] for r in recs])
    m = star_of >= 0
    cell_mjd = {}
    for k in np.unique(stars['cell']):
        own = np.flatnonzero(stars['cell'] == k)
        dm = mjd[det['exp'][m][np.isin(star_of[m], own)]]
        dm = dm[np.isfinite(dm)]
        cell_mjd[int(k)] = (own, float(np.median(dm)) if len(dm) else None)
    t0 = time.time()

    def one(item):
        k, (own, epoch) = item
        res = rc.gaia_for_positions(stars['ra'][own], stars['dec'][own], g_limit=g_limit,
                                    cache_dir=cache_dir, quiet=True, query=query,
                                    epoch=Time(epoch, format='mjd').isot if epoch else None)
        if res is None:
            return own, None
        g, gra, gdec = res
        gi, sep = rc.match_gaia(rc._unit(stars['ra'][own], stars['dec'][own]), gra, gdec,
                                radius)
        return own, (g, gi, sep)

    done = 0
    with ThreadPoolExecutor(max(1, workers)) as ex:
        for own, res in ex.map(one, cell_mjd.items()):
            done += 1
            if res is None:
                continue
            g, gi, sep = res
            hit = gi >= 0
            rows = own[hit]
            stars['gaia_source_id'][rows] = np.asarray(g['source_id'], np.int64)[gi[hit]]
            stars['gaia_sep_arcsec'][rows] = sep[hit]
            for col, name in (('phot_g_mean_mag', 'gaia_g_mag'),
                              ('phot_rp_mean_mag', 'gaia_rp_mag')):
                stars[name][rows] = np.asarray(np.ma.filled(g[col], np.nan), float)[gi[hit]]
    nm = int((stars['gaia_source_id'] > 0).sum())
    _log(f'Gaia: {nm} of {n} stars matched within {radius}" ({len(cell_mjd)} cell(s), '
         f'{time.time() - t0:.0f} s)')


def add_archive(stars, *, cache_dir, surveys=SURVEYS, workers=3):
    """Gaia DR3 photometry/astrometry/GSP-Phot and 2MASS, PS1, AllWISE for the
    Gaia-matched stars (Gaia archive TAP, uploaded ids, cached)."""
    import roman_seds
    ids = stars['gaia_source_id'][stars['gaia_source_id'] > 0]
    if not len(ids):
        return
    queries = {'gaia': _GAIA_QUERY}
    queries.update({s: roman_seds._QUERIES[s] for s in surveys})
    arch = roman_seds.query_archive(ids, cache_dir, queries=queries, workers=workers)
    n = len(stars['ra'])
    sid = stars['gaia_source_id']
    rename = {'gaia': {'phot_g_mean_mag': 'gaia_g_mag', 'phot_bp_mean_mag': 'gaia_bp_mag',
                       'phot_rp_mean_mag': 'gaia_rp_mag'},
              'tmass': {}, 'ps1': {}, 'wise': {}}
    prefix = {'gaia': 'gaia_', 'tmass': 'tmass_', 'ps1': 'ps1_', 'wise': 'wise_'}
    for name, df in arch.items():
        if not len(df):
            continue
        src = np.asarray(df['source_id'], np.int64)
        order = np.argsort(src)
        pos = np.searchsorted(src[order], sid)
        pos = np.clip(pos, 0, len(src) - 1)
        hit = (sid > 0) & (src[order][pos] == sid)
        rows = order[pos[hit]]
        for col in df.columns:
            if col == 'source_id':
                continue
            out = rename[name].get(col, prefix[name] + col.replace('_gspphot', '')
                                   .replace('_mean_psf_mag', ''))
            v = df[col].to_numpy()
            if v.dtype.kind in 'fiub':
                arr = np.full(n, np.nan)
                arr[hit] = v[rows].astype(float)
            else:
                arr = np.full(n, '', dtype=object)
                arr[hit] = [('' if x is None or (isinstance(x, float) and np.isnan(x))
                             else str(x)) for x in v[rows]]
            stars[out] = arr
    # 2MASS in AB, only bands with a good detection (ph_qual A/B, error < 0.1)
    if 'tmass_j_m' in stars:
        q = stars.get('tmass_ph_qual', np.full(n, '', dtype=object))
        for k, b in enumerate(('j', 'h', 'ks')):
            ok = (np.array([len(x) == 3 and x[k] in 'AB' for x in q])
                  & (stars[f'tmass_{b}_msigcom'] < 0.1))
            stars[f'tmass_{b}_ab'] = np.where(ok, stars[f'tmass_{b}_m'] + TMASS_AB[b], np.nan)
    _log('archive: ' + ', '.join(f'{k} {len(v)}' for k, v in arch.items()))


# ---------------------------------------------------------------------------
# Summary tables
# ---------------------------------------------------------------------------

def _ref_offsets(stars, star_of, det, filters):
    """Per detection: detection mag - Gaia G (stars with BP-RP in GAIA_REF) and
    - 2MASS (nearest band, J-Ks in TMASS_REF); NaN otherwise."""
    m = star_of >= 0
    s = np.where(m, star_of, 0)
    dg = np.full(len(s), np.nan)
    dt = np.full(len(s), np.nan)
    if 'gaia_bp_mag' in stars:
        bprp = stars['gaia_bp_mag'] - stars['gaia_rp_mag']
        okg = (bprp >= GAIA_REF[0]) & (bprp <= GAIA_REF[1])
        g = np.where(okg, stars['gaia_g_mag'], np.nan)
        dg = np.where(m & ~det['sat'], det['mag'] - g[s], np.nan)
    if 'tmass_j_ab' in stars:
        jk = stars['tmass_j_m'] - stars['tmass_ks_m']
        okt = (jk >= TMASS_REF[0]) & (jk <= TMASS_REF[1])
        for k, f in enumerate(filters):
            if f not in TMASS_BAND:
                continue
            band = stars[f'tmass_{TMASS_BAND[f]}_ab']
            sel = m & (det['filt'] == k) & ~det['sat']
            dt[sel] = det['mag'][sel] - np.where(okt, band, np.nan)[s[sel]]
    return dg, dt


def _med(x):
    x = x[np.isfinite(x)]
    return (float(np.median(x)), len(x)) if len(x) else (np.nan, 0)


def exposure_table(recs, det, star_of, stars, filters, zp_off=None):
    dg, dt = _ref_offsets(stars, star_of, det, filters)
    order = np.argsort(det['exp'], kind='stable')
    bounds = np.searchsorted(det['exp'][order], np.arange(len(recs) + 1))
    rows = []
    for i, r in enumerate(recs):
        ix = order[bounds[i]:bounds[i + 1]]
        row = dict(r)
        row['gaia_dmag'], row['gaia_n'] = _med(dg[ix])
        row['tmass_dmag'], row['tmass_n'] = _med(dt[ix])
        if zp_off is not None and len(ix):
            # median over SCAs of the relative zeropoint offset (relative_repeat)
            _, first = np.unique(det['sca'][ix], return_index=True)
            o = zp_off[ix][first]
            row['rel_zp_offset'] = float(np.median(o))
            row['rel_zp_offset_sca_spread'] = float(np.ptp(o)) if len(o) > 1 else np.nan
        row['n_gaia_stars'] = int((stars['gaia_source_id'][star_of[ix][star_of[ix] >= 0]]
                                   > 0).sum()) if len(ix) and 'gaia_source_id' in stars else 0
        rows.append(row)
    return rows


def program_table(recs, det, star_of, stars, filters):
    """Per program x filter: exposures, detections, stars, magnitudes (1/50/99 %),
    depth (mag where the star errors reach 0.1), Gaia/2MASS matches and offsets."""
    dg, dt = _ref_offsets(stars, star_of, det, filters)
    prog = np.array([r['program'] for r in recs])[det['exp']]
    gal_b = {}
    for r in recs:
        gal_b.setdefault(r['program'], []).append(r['gal_b'])
    rows = []
    for p in sorted(set(prog)):
        for k, f in enumerate(filters):
            sel = (prog == p) & (det['filt'] == k) & (star_of >= 0)
            if not sel.any():
                continue
            st = np.unique(star_of[sel])
            mags = stars[f'{f}_mag'][st]
            errs = stars[f'{f}_err'][st]
            q = np.nanpercentile(mags, [1, 50, 99])
            faint = mags[(errs > 0.08) & (errs < 0.12)]
            gid = stars.get('gaia_source_id', np.zeros(len(stars['ra']), np.int64))[st]
            tm = stars.get(f'tmass_{TMASS_BAND.get(f)}_ab',
                           np.full(len(stars['ra']), np.nan))[st]
            g_off, g_n = _med(dg[sel])
            t_off, t_n = _med(dt[sel])
            rows.append({'program': p, 'filter': f.upper(),
                         'n_exposures': len(np.unique(det['exp'][sel])),
                         'n_detections': int(sel.sum()), 'n_stars': len(st),
                         'mag_p01': q[0], 'mag_median': q[1], 'mag_p99': q[2],
                         'mag_err_0p1': float(np.median(faint)) if len(faint) >= 5 else np.nan,
                         'n_gaia': int((gid > 0).sum()), 'n_2mass': int(np.isfinite(tm).sum()),
                         'gaia_dmag': g_off, 'gaia_dmag_n': g_n,
                         'tmass_dmag': t_off, 'tmass_dmag_n': t_n,
                         'gal_b_median': float(np.nanmedian(gal_b[p])) if np.isfinite(
                             gal_b[p]).any() else np.nan})
    return rows


def sca_table(recs, det, star_of, stars, filters):
    """Per program x filter x SCA: median detection - Gaia G (BP-RP in
    GAIA_REF) and - 2MASS (J-Ks in TMASS_REF), unsaturated stars: the
    detector-to-detector zeropoint check."""
    dg, dt = _ref_offsets(stars, star_of, det, filters)
    prog = np.array([r['program'] for r in recs])[det['exp']]
    rows = []
    for p in sorted(set(prog)):
        for k, f in enumerate(filters):
            pf = (prog == p) & (det['filt'] == k)
            for sca in np.unique(det['sca'][pf]):
                sel = pf & (det['sca'] == sca)
                g_off, g_n = _med(dg[sel])
                t_off, t_n = _med(dt[sel])
                rows.append({'program': p, 'filter': f.upper(), 'sca': int(sca),
                             'n_detections': int(sel.sum()),
                             'gaia_dmag': g_off, 'gaia_dmag_n': g_n,
                             'tmass_dmag': t_off, 'tmass_dmag_n': t_n})
    return rows


def variables(stars, filters, *, min_n=5, min_chi2r=10.0, min_rms=0.05):
    """Stars whose repeat scatter is far above their errors in some filter."""
    n = len(stars['ra'])
    flag = np.zeros(n, bool)
    for f in filters:
        flag |= ((stars[f'{f}_n'] >= min_n) & (stars[f'{f}_chi2r'] > min_chi2r)
                 & (stars[f'{f}_rms'] > min_rms) & (stars[f'{f}_nsat'] == 0))
    return np.flatnonzero(flag)


# ---------------------------------------------------------------------------
# Writing
# ---------------------------------------------------------------------------

def star_columns(stars, filters):
    """Output column order (renaming the per-filter stats to roman-catalog's names)."""
    cols = ['roman_source_id', 'ra', 'dec', 'gal_l', 'gal_b', 'class', 'n_det', 'n_exp',
            'n_filters', 'n_programs', 'program', 'programs', 'mjd_first', 'mjd_last',
            'zp_fallback', 'crowded']
    for f in filters:
        cols += [(f'{f}_mag', f'{f}_mag'), (f'{f}_err', f'{f}_mag_err'),
                 (f'{f}_n', f'{f}_nobs'), (f'{f}_rms', f'{f}_rms'),
                 (f'{f}_chi2r', f'{f}_chi2r'), (f'{f}_nsat', f'{f}_nsat')]
    rest = [c for c in stars if c.startswith(('gaia_', 'tmass_', 'ps1_', 'wise_'))]
    out = []
    for c in cols + rest:
        src, name = c if isinstance(c, tuple) else (c, c)
        if src in stars:
            out.append((src, name))
    return out


def write_stars(stars, filters, path, rows=None):
    import pandas as pd
    cols = star_columns(stars, filters)
    df = pd.DataFrame({name: (stars[src] if rows is None else stars[src][rows])
                       for src, name in cols})
    if 'gaia_source_id' in df:
        df['gaia_source_id'] = [str(v) if v > 0 else '' for v in df['gaia_source_id']]
    df.to_csv(path, index=False, float_format='%.6g')
    _log(f'wrote {path} ({len(df)} rows)')


def write_rows(rows, path):
    import pandas as pd
    pd.DataFrame(rows).to_csv(path, index=False, float_format='%.6g')
    _log(f'wrote {path} ({len(rows)} rows)')


def write_detections(det, star_of, recs, stars, filters, path):
    import pandas as pd
    m = star_of >= 0
    labels = np.array([r['exp_label'] for r in recs], dtype=object)
    df = pd.DataFrame({'roman_source_id': stars['roman_source_id'][star_of[m]],
                       'exp_label': labels[det['exp'][m]],
                       'filter': np.array([f.upper() for f in filters])[det['filt'][m]],
                       'sca': det['sca'][m], 'ra': det['ra'][m], 'dec': det['dec'][m],
                       'mag': det['mag'][m], 'mag_err': det['err'][m], 'snr': det['snr'][m],
                       'saturated': det['sat'][m]})
    df.to_csv(path, index=False, float_format='%.7g')
    _log(f'wrote {path} ({len(df)} rows)')


# ---------------------------------------------------------------------------
# Plots
# ---------------------------------------------------------------------------

PLOTS = ('cmd', 'cmd_programs', 'gaia_cmd', 'gaia', 'tmass', 'ps1', 'teff', 'counts', 'repeat',
         'sky')
_UNSAT = '#3987e5'
_SAT = '#d95926'
_PROG_COLORS = ('#3987e5', '#d95926', '#5bb35b', '#c88fe0', '#e3c04b', '#4fc4c4', '#e36b9b',
                '#a3a3a3', '#8f6be3', '#9bd15b')


def _hess(ax, x, y, xlim, ylim, hue, bins=90):
    from matplotlib.colors import LogNorm
    import roman_catalog_plots as cp
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() == 0:
        return
    h, xe, ye = np.histogram2d(x[ok], y[ok], bins=bins, range=(sorted(xlim), sorted(ylim)))
    h = np.ma.masked_equal(h.T, 0)
    if h.count():
        ax.pcolormesh(xe, ye, h, cmap=cp._density_cmap(hue),
                      norm=LogNorm(1, max(2, h.max())), rasterized=True)


def _mag_range(m):
    m = m[np.isfinite(m)]
    if len(m) < 10:
        return (28.0, 12.0)
    return (np.percentile(m, 99.8) + 0.3, np.percentile(m, 0.1) - 0.3)


def _good(stars, f, max_err):
    return np.isfinite(stars[f'{f}_mag']) & (stars[f'{f}_err'] < max_err)


def best_pairs(stars, filters, max_err, k=None):
    """Adjacent filter pairs, ordered by how many stars have both."""
    pairs = [(a, b) for a, b in zip(filters[:-1], filters[1:])]
    n = [int((_good(stars, a, max_err) & _good(stars, b, max_err)).sum()) for a, b in pairs]
    out = [p for p, c in zip(pairs, n) if c > 0]
    return out if k is None else sorted(out, key=lambda p: -n[pairs.index(p)])[:k]


def plot_cmd(stars, filters, path, *, max_err, title):
    import roman_catalog_plots as cp
    plt = cp._plt()
    pairs = best_pairs(stars, filters, max_err)
    if not pairs:
        _log('no filter pair with stars in both: no CMD')
        return
    fig, axes = cp._grid(plt, len(pairs), panel=(3.6, 3.8))
    for ax, (b, r) in zip(axes, pairs):
        ok = _good(stars, b, max_err) & _good(stars, r, max_err)
        col = stars[f'{b}_mag'] - stars[f'{r}_mag']
        xlim = cp._color_range(col[ok])
        ylim = _mag_range(stars[f'{r}_mag'][ok])
        _hess(ax, col[ok], stars[f'{r}_mag'][ok], xlim, ylim, _UNSAT)
        ax.set_xlim(xlim)
        ax.set_ylim(ylim)
        ax.set_xlabel(f'{b.upper()} - {r.upper()} (AB)', fontsize=9)
        ax.set_ylabel(f'{r.upper()} (AB)', fontsize=9)
        ax.set_title(f'{b.upper()}-{r.upper()}', fontsize=10)
        cp._note(ax, f'N={int(ok.sum())}')
    cp._finish(fig, plt, path, f'{title}: stellar Hess diagrams (mag errors < {max_err})')


def plot_cmd_programs(stars, filters, path, *, max_err, title):
    """One Hess diagram per program (stars whose main program it is), its best pair."""
    import roman_catalog_plots as cp
    progs = [p for p in sorted(set(stars['program'])) if p]
    panels = []
    for p in progs:
        m = stars['program'] == p
        sub = {k: v[m] for k, v in stars.items() if isinstance(v, np.ndarray) and len(v) == len(m)}
        pr = best_pairs(sub, filters, max_err, k=1)
        if pr:
            panels.append((p, sub, pr[0]))
    if not panels:
        return
    plt = cp._plt()
    fig, axes = cp._grid(plt, len(panels), panel=(3.3, 3.5))
    for ax, (p, sub, (b, r)) in zip(axes, panels):
        ok = _good(sub, b, max_err) & _good(sub, r, max_err)
        col = sub[f'{b}_mag'] - sub[f'{r}_mag']
        xlim = cp._color_range(col[ok])
        ylim = _mag_range(sub[f'{r}_mag'][ok])
        _hess(ax, col[ok], sub[f'{r}_mag'][ok], xlim, ylim, _UNSAT, bins=60)
        ax.set_xlim(xlim)
        ax.set_ylim(ylim)
        ax.set_xlabel(f'{b.upper()} - {r.upper()}', fontsize=9)
        ax.set_ylabel(r.upper(), fontsize=9)
        b_med = np.nanmedian(sub['gal_b'])
        ax.set_title(f'{p}  (b = {b_med:+.1f}°)', fontsize=10)
        cp._note(ax, f'N={int(ok.sum())}')
    cp._finish(fig, plt, path, f'{title}: one Hess diagram per program')


def plot_gaia_cmd(stars, path, *, title, min_plx_snr=5.0, max_ruwe=1.4):
    """Gaia view of the matched stars: apparent and absolute CMD, Kiel diagram,
    GSP-Phot distances per program."""
    import roman_catalog_plots as cp
    if 'gaia_bp_mag' not in stars:
        _log('no Gaia archive columns: no Gaia CMD')
        return
    plt = cp._plt()
    fig, axes = cp._grid(plt, 4, panel=(4.0, 3.8), ncols=4)
    g, bprp = stars['gaia_g_mag'], stars['gaia_bp_mag'] - stars['gaia_rp_mag']
    ok = np.isfinite(g) & np.isfinite(bprp)
    xlim = cp._color_range(bprp[ok], clip=(-0.8, 5.0))
    ax = axes[0]
    _hess(ax, bprp[ok], g[ok], xlim, _mag_range(g[ok]), _UNSAT)
    ax.set_xlim(xlim)
    ax.set_ylim(_mag_range(g[ok]))
    ax.set_xlabel('BP - RP', fontsize=9)
    ax.set_ylabel('G', fontsize=9)
    ax.set_title('Gaia CMD (all matches)', fontsize=10)
    cp._note(ax, f'N={int(ok.sum())}')
    ax = axes[1]
    plx, eplx = stars.get('gaia_parallax'), stars.get('gaia_parallax_error')
    ruwe = stars.get('gaia_ruwe', np.full(len(g), np.nan))
    if plx is not None:
        with np.errstate(invalid='ignore', divide='ignore'):
            good = ok & (plx / eplx > min_plx_snr) & (ruwe < max_ruwe) & (plx > 0)
            mg = g + 5 * np.log10(plx / 100.0)
        if good.sum():
            ylim = (np.nanpercentile(mg[good], 99.8) + 0.5, np.nanpercentile(mg[good], 0.2) - 0.5)
            _hess(ax, bprp[good], mg[good], xlim, ylim, _UNSAT, bins=70)
            ax.set_ylim(ylim)
        ax.set_xlim(xlim)
        cp._note(ax, f'N={int(good.sum())}\nϖ/σ > {min_plx_snr:g}, RUWE < {max_ruwe}')
    ax.set_xlabel('BP - RP', fontsize=9)
    ax.set_ylabel('M_G (no extinction)', fontsize=9)
    ax.set_title('absolute CMD', fontsize=10)
    ax = axes[2]
    teff, logg = stars.get('gaia_teff'), stars.get('gaia_logg')
    if teff is not None:
        k = np.isfinite(teff) & np.isfinite(logg)
        if k.sum():
            _hess(ax, teff[k], logg[k], (np.nanpercentile(teff[k], 99.5) + 200, 2800),
                  (5.5, 0.0), _UNSAT, bins=70)
            ax.set_xlim(np.nanpercentile(teff[k], 99.5) + 200, 2800)
            ax.set_ylim(5.5, 0.0)
        cp._note(ax, f'N={int(k.sum())} (GSP-Phot)', loc='lower left')
    ax.set_xlabel('Teff (K)', fontsize=9)
    ax.set_ylabel('log g', fontsize=9)
    ax.set_title('Kiel diagram', fontsize=10)
    ax = axes[3]
    dist = stars.get('gaia_distance')
    if dist is not None:
        bins = np.logspace(1.5, 4.7, 40)
        for i, p in enumerate(sorted(p for p in set(stars['program']) if p)):
            d = dist[(stars['program'] == p) & np.isfinite(dist)]
            if len(d):
                ax.hist(d, bins, histtype='step', lw=1.3, color=_PROG_COLORS[i % 10],
                        label=f'{p} ({len(d)})')
        ax.set_xscale('log')
        ax.legend(fontsize=7, frameon=False, labelcolor=cp._TEXT)
    ax.set_xlabel('GSP-Phot distance (pc)', fontsize=9)
    ax.set_ylabel('stars', fontsize=9)
    ax.set_title('distances per program', fontsize=10)
    cp._finish(fig, plt, path, f'{title}: Gaia DR3 view of the Roman stars')


def _compare(stars, filters, path, *, xcol, ycol_of, xlabel, ylabel_of, title, max_err):
    """Roman - reference vs reference colour per filter; unsaturated density +
    running median, saturated-core stars on top."""
    import roman_catalog_plots as cp
    x = xcol(stars)
    panels = []
    for f in filters:
        ref = ycol_of(stars, f)
        if ref is None:
            continue
        ok = _good(stars, f, max_err) & np.isfinite(x) & np.isfinite(ref)
        if ok.sum() >= 5:
            panels.append((f, ok, stars[f'{f}_mag'] - ref))
    if not panels:
        _log(f'no stars for {os.path.basename(path)}')
        return []
    plt = cp._plt()
    fig, axes = cp._grid(plt, len(panels), panel=(5.0, 4.2) if len(panels) < 3 else (3.6, 3.2))
    rows = []
    for ax, (f, ok, y) in zip(axes, panels):
        sat = stars[f'{f}_nsat'] > 0
        u, s = ok & ~sat, ok & sat
        xlim = cp._color_range(x[ok], clip=(-1.0, 5.0))
        lo, hi = np.nanpercentile(y[ok], [1, 99])
        ylim = (lo - 0.4, hi + 0.4)
        if u.sum() > 300:
            _hess(ax, x[u], y[u], xlim, ylim, _UNSAT, bins=70)
        else:
            ax.scatter(x[u], y[u], s=4, color=_UNSAT, lw=0, alpha=0.7, rasterized=True)
        ax.scatter(x[s], y[s], s=4, color=_SAT, lw=0, alpha=0.6, rasterized=True)
        stats = {}
        for name, m, colr in (('unsat', u, cp._INK), ('sat', s, _SAT)):
            if m.sum() >= 20:
                edges = np.arange(xlim[0], xlim[1] + 0.1, 0.1)
                c, med = cp.binned(x[m], y[m], edges, min_n=10)
                k = np.isfinite(med)
                ax.plot(c[k], med[k], color=colr, lw=1.4)
                if k.sum() > 1:
                    stats[name] = (cp.robust_sigma(y[m] - np.interp(x[m], c[k], med[k])),
                                   int(m.sum()))
                    nb = np.histogram(x[m], edges)[0]
                    rows += [{'filter': f.upper(), 'stars': name, 'color': round(cc, 3),
                              'median_dmag': mm, 'n_bin': int(nn), 'n': int(m.sum()),
                              'sigma_about_median': stats[name][0]}
                             for cc, mm, nn in zip(c[k], med[k], nb[k])]
        ax.set_xlim(xlim)
        ax.set_ylim(ylim)
        ax.set_xlabel(xlabel, fontsize=9)
        ax.set_ylabel(ylabel_of(f), fontsize=9)
        ax.set_title(f.upper(), fontsize=10)
        cp._note(ax, '\n'.join([f'N={int(u.sum())} + {int(s.sum())} sat']
                               + [f'σ {k} {v[0]:.3f}' for k, v in stats.items()]))
    cp._finish(fig, plt, path, title,
               legend=cp._legend(plt, [(_UNSAT, 'unsaturated', 's', ''),
                                       (_SAT, 'saturated core (wing fit)', 'o', ''),
                                       (cp._INK, 'running median', '', '-')]))
    return rows


def plot_vs_gaia(stars, filters, path, *, title, max_err):
    if 'gaia_bp_mag' not in stars:
        _log('no Gaia BP/RP: no Roman vs Gaia plot')
        return []
    return _compare(stars, filters, path,
                    xcol=lambda s: s['gaia_bp_mag'] - s['gaia_rp_mag'],
                    ycol_of=lambda s, f: s['gaia_g_mag'], xlabel='Gaia BP - RP',
                    ylabel_of=lambda f: f'{f.upper()} - G', max_err=max_err,
                    title=f'{title}: Roman minus Gaia G for Gaia-matched stars')


def plot_vs_2mass(stars, filters, path, *, title, max_err):
    if 'tmass_j_ab' not in stars:
        _log('no 2MASS columns: no Roman vs 2MASS plot')
        return []
    return _compare(stars, filters, path,
                    xcol=lambda s: s['tmass_j_m'] - s['tmass_ks_m'],
                    ycol_of=lambda s, f: (s[f'tmass_{TMASS_BAND[f]}_ab'] if f in TMASS_BAND
                                          else None),
                    xlabel='2MASS J - Ks (Vega)',
                    ylabel_of=lambda f: f'{f.upper()} - {TMASS_BAND[f].upper()} (AB)',
                    max_err=max_err,
                    title=f'{title}: Roman minus 2MASS (AB) for 2MASS stars (ph_qual A/B)')


def plot_vs_ps1(stars, filters, path, *, title, max_err):
    if 'ps1_g' not in stars:
        _log('no Pan-STARRS1 columns: no Roman vs PS1 plot')
        return []

    def ps1(s, b):
        # PS1 mean PSF mags (AB); keep errors < 0.05, drop PS1's -999 blanks
        v, e = s[f'ps1_{b}'], s[f'ps1_{b}_error']
        return np.where((v > 0) & (e < 0.05), v, np.nan)
    return _compare(stars, filters, path,
                    xcol=lambda s: ps1(s, 'g') - ps1(s, 'i'),
                    ycol_of=lambda s, f: ps1(s, PS1_BAND[f]) if f in PS1_BAND else None,
                    xlabel='PS1 g - i', ylabel_of=lambda f: f'{f.upper()} - {PS1_BAND[f]}',
                    max_err=max_err,
                    title=f'{title}: Roman minus Pan-STARRS1 (AB) for the blue filters')


def plot_teff(stars, filters, path, *, title, max_err):
    import roman_catalog_plots as cp
    teff = stars.get('gaia_teff')
    if teff is None:
        _log('no GSP-Phot Teff: no Teff plot')
        return
    pairs = best_pairs(stars, filters, max_err, k=4)
    if len(filters) > 2:
        span = (filters[0], filters[-1])
        if span not in pairs and (_good(stars, *span[:1], max_err)
                                  & _good(stars, span[1], max_err)).sum():
            pairs = pairs[:3] + [span]
    pairs = [p for p in pairs if (np.isfinite(teff) & _good(stars, p[0], max_err)
                                  & _good(stars, p[1], max_err)).sum() >= 5]
    if not pairs:
        return
    plt = cp._plt()
    fig, axes = cp._grid(plt, len(pairs))
    for ax, (b, r) in zip(axes, pairs):
        ok = np.isfinite(teff) & _good(stars, b, max_err) & _good(stars, r, max_err)
        col = stars[f'{b}_mag'] - stars[f'{r}_mag']
        sat = (stars[f'{b}_nsat'] > 0) | (stars[f'{r}_nsat'] > 0)
        ax.scatter(teff[ok & ~sat], col[ok & ~sat], s=4, color=_UNSAT, lw=0, alpha=0.6,
                   rasterized=True)
        ax.scatter(teff[ok & sat], col[ok & sat], s=4, color=_SAT, lw=0, alpha=0.6,
                   rasterized=True)
        edges = np.arange(3000, 10001, 250)
        c, med = cp.binned(teff[ok & ~sat], col[ok & ~sat], edges, min_n=10)
        k = np.isfinite(med)
        ax.plot(c[k], med[k], color=cp._INK, lw=1.4)
        ax.set_xlim(np.nanpercentile(teff[ok], 99.5) + 200, max(2800, np.nanmin(teff[ok]) - 200))
        ax.set_ylim(cp._color_range(col[ok]))
        ax.set_xlabel('GSP-Phot Teff (K)', fontsize=9)
        ax.set_ylabel(f'{b.upper()} - {r.upper()} (AB)', fontsize=9)
        ax.set_title(f'{b.upper()}-{r.upper()}', fontsize=10)
        cp._note(ax, f'N={int(ok.sum())}', loc='upper right')
    cp._finish(fig, plt, path, f'{title}: Roman colour vs Gaia GSP-Phot Teff '
                               '(not dereddened)',
               legend=cp._legend(plt, [(_UNSAT, 'unsaturated', 'o', ''),
                                       (_SAT, 'saturated core', 'o', ''),
                                       (cp._INK, 'running median', '', '-')]))


def plot_counts(stars, filters, path, *, title):
    import roman_catalog_plots as cp
    plt = cp._plt()
    fig, axes = cp._grid(plt, len(filters))
    progs = sorted(p for p in set(stars['program']) if p)
    for ax, f in zip(axes, filters):
        m = stars[f'{f}_mag']
        ok = np.isfinite(m)
        if not ok.any():
            continue
        bins = np.arange(np.floor(np.nanmin(m[ok])), np.ceil(np.nanmax(m[ok])) + 0.25, 0.25)
        ax.hist(m[ok], bins, histtype='step', color=cp._INK, lw=1.5)
        for i, p in enumerate(progs):
            s = ok & (stars['program'] == p)
            if s.any():
                ax.hist(m[s], bins, histtype='step', color=_PROG_COLORS[i % 10], lw=1.0)
        ax.set_yscale('log')
        ax.set_xlabel(f'{f.upper()} (AB)', fontsize=9)
        ax.set_ylabel('stars per 0.25 mag', fontsize=9)
        ax.set_title(f.upper(), fontsize=10)
        cp._note(ax, f'N={int(ok.sum())}')
    items = [(cp._INK, 'all', '', '-')] + [(_PROG_COLORS[i % 10], p, '', '-')
                                            for i, p in enumerate(progs)]
    cp._finish(fig, plt, path, f'{title}: stellar magnitude distributions per program',
               legend=cp._legend(plt, items), ncol=min(len(items), 8))


def plot_repeat(stars, filters, path, *, title, min_n=3):
    """rms of a star's detections vs its magnitude, with the median error."""
    import roman_catalog_plots as cp
    fs = [f for f in filters if (stars[f'{f}_n'] >= min_n).sum() >= 10]
    if not fs:
        _log(f'no filter with stars seen >= {min_n} times: no repeatability plot')
        return
    plt = cp._plt()
    fig, axes = cp._grid(plt, len(fs))
    for ax, f in zip(axes, fs):
        m = (stars[f'{f}_n'] >= min_n) & (stars[f'{f}_nsat'] == 0)
        mag, rms = stars[f'{f}_mag'][m], stars[f'{f}_rms'][m]
        err1 = stars[f'{f}_err'][m] * np.sqrt(stars[f'{f}_n'][m])     # one detection
        ax.scatter(mag, np.maximum(rms, 1e-4), s=3, color=_UNSAT, lw=0, alpha=0.4,
                   rasterized=True)
        edges = np.arange(np.floor(np.nanmin(mag)), np.ceil(np.nanmax(mag)) + 0.5, 0.5)
        c, med = cp.binned(mag, rms, edges, min_n=10)
        c2, med2 = cp.binned(mag, err1, edges, min_n=10)
        ax.plot(c, med, color=cp._INK, lw=1.4)
        ax.plot(c2, med2, color=_SAT, lw=1.2, ls='--')
        ax.set_yscale('log')
        ax.set_ylim(1e-3, 1.0)
        ax.set_xlabel(f'{f.upper()} (AB)', fontsize=9)
        ax.set_ylabel('rms of detections (mag)', fontsize=9)
        ax.set_title(f.upper(), fontsize=10)
        cp._note(ax, f'N={int(m.sum())} (n ≥ {min_n})')
    cp._finish(fig, plt, path, f'{title}: repeatability of unsaturated stars '
                               '(exposure x SCA zeropoint offsets removed)',
               legend=cp._legend(plt, [(_UNSAT, 'star', 'o', ''),
                                       (cp._INK, 'median rms', '', '-'),
                                       (_SAT, 'median quoted error (one detection)', '', '--')]))


def plot_sky(stars, path, *, title, max_points=200000):
    import roman_catalog_plots as cp
    plt = cp._plt()
    fig = plt.figure(figsize=(10, 5.6), facecolor=cp._SURFACE)
    ax = fig.add_subplot(111, projection='mollweide')
    cp._style(ax)
    progs = sorted(p for p in set(stars['program']) if p)
    rng = np.random.default_rng(0)
    for i, p in enumerate(progs):
        idx = np.flatnonzero(stars['program'] == p)
        if len(idx) > max_points // max(1, len(progs)):
            idx = rng.choice(idx, max_points // max(1, len(progs)), replace=False)
        lon = -np.radians(((stars['gal_l'][idx] + 180) % 360) - 180)    # l increases left
        ax.scatter(lon, np.radians(stars['gal_b'][idx]), s=6, color=_PROG_COLORS[i % 10],
                   lw=0, alpha=0.6, rasterized=True)
        n = int((stars['program'] == p).sum())
        ax.annotate(f'{p}\n{n}', (np.median(lon), np.median(np.radians(stars['gal_b'][idx]))),
                    color=_PROG_COLORS[i % 10], fontsize=7, xytext=(4, 4),
                    textcoords='offset points')
    ax.set_xticklabels([f'{v}°' for v in (150, 120, 90, 60, 30, 0, 330, 300, 270, 240, 210)],
                       color=cp._TEXT, fontsize=7)
    ax.set_xlabel('galactic l', fontsize=9)
    ax.set_ylabel('galactic b', fontsize=9)
    cp._finish(fig, plt, path, f'{title}: stars per program (galactic)')


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def build_parser():
    p = argparse.ArgumentParser(
        prog='roman-stars', formatter_class=argparse.RawDescriptionHelpFormatter,
        description='Sweep every good star out of a roman-phot output tree: one '
                    'cross-matched catalog, Gaia/2MASS matches and population plots.',
        epilog=__doc__.split('Usage\n-----\n', 1)[-1])
    p.add_argument('root', help='roman-phot output root (folders {program}/exposures/{label}/)')
    p.add_argument('--out-dir', default=None, help='default ROOT/analysis/stars')
    p.add_argument('--programs', default=None, help='comma list (default: all)')
    p.add_argument('--filters', default=None, help='comma list, e.g. F062,F158 (default: all)')
    p.add_argument('--after', default=None, help='only exposures starting at/after this ISO time')
    p.add_argument('--before', default=None, help='only exposures starting before this ISO time')
    g = p.add_argument_group('star cuts (per detection)')
    g.add_argument('--min-snr', type=float, default=CUTS['min_snr'],
                   help='ePSF SNR (default %(default)s)')
    g.add_argument('--edge', type=int, default=CUTS['edge'],
                   help='px from the SCA edge (default %(default)s)')
    g.add_argument('--max-chi2r', type=float, default=None,
                   help='ePSF fit chi2/dof (default: no cut; bright stars run high)')
    g.add_argument('--no-saturated', action='store_true',
                   help='drop saturated-core stars (ePSF fitted on the wings)')
    g.add_argument('--keep-bs-neighbours', action='store_true',
                   help="keep detections roman-phot flagged as a bright star's neighbour")
    g.add_argument('--no-zp-fallback', action='store_true',
                   help=f'drop SCAs where roman-phot used zp_ab = {ZP_FALLBACK} (uncalibrated)')
    g.add_argument('--no-crowded', action='store_true',
                   help=f'drop SCAs with crowd_frac > {CROWD_FRAC} (e.g. M13)')
    g.add_argument('--max-err', type=float, default=0.05,
                   help='star mean-mag error for the plots and offsets (default %(default)s)')
    g = p.add_argument_group('matching and parallelism')
    g.add_argument('--match-radius', type=float, default=0.25,
                   help='arcsec, detection to star (default %(default)s)')
    g.add_argument('--cell-deg', type=float, default=0.5,
                   help='sky cell size for parallel matching (default %(default)s)')
    g.add_argument('--workers', type=int, default=min(8, os.cpu_count() or 1),
                   help='processes for reading and matching (default %(default)s)')
    g.add_argument('--io-threads', type=int, default=16,
                   help='threads listing/stat-ing exposure folders (default %(default)s)')
    g.add_argument('--count', action='store_true',
                   help='print the number of --slurm-array tasks needed (exposures not yet '
                        'cached / --chunk) and exit')
    g.add_argument('--slurm-array', action='store_true',
                   help='read stage of a SLURM array: read exposures [K*chunk, (K+1)*chunk) '
                        'of the uncached ones (K = $SLURM_ARRAY_TASK_ID or --task) into '
                        'OUT/cache/parts and exit; a normal run afterwards finds them')
    g.add_argument('--task', type=int, default=None, help='array task K (default: SLURM_ARRAY_TASK_ID)')
    g.add_argument('--chunk', type=int, default=50,
                   help='exposures per array task (default %(default)s)')
    g.add_argument('--no-cache', action='store_true',
                   help='re-read every exposure (default: reuse OUT/cache/)')
    g = p.add_argument_group('reference catalogs')
    g.add_argument('--no-gaia', action='store_true', help='no Gaia/2MASS/... (no network)')
    g.add_argument('--gaia-radius', type=float, default=0.3, help='arcsec (default %(default)s)')
    g.add_argument('--gaia-g-limit', type=float, default=21.0, help='(default %(default)s)')
    g.add_argument('--gaia-source', choices=('auto', 'mast', 'esa'), default='auto',
                   help='where the Gaia cones come from: MAST (as roman-catalog), the ESA '
                        'Gaia archive, or auto = MAST if it works here (default %(default)s)')
    g.add_argument('--gaia-workers', type=int, default=4,
                   help='threads for the Gaia cone queries (default %(default)s)')
    g.add_argument('--surveys', default=','.join(SURVEYS),
                   help='through Gaia best neighbours: tmass,ps1,wise or none '
                        '(default %(default)s)')
    g = p.add_argument_group('outputs')
    g.add_argument('--only', default=None, help=f'plots to make: {",".join(PLOTS)}')
    g.add_argument('--no-plots', action='store_true')
    g.add_argument('--detections', action='store_true',
                   help='also write stars_detections.csv (one row per kept detection; large)')
    g.add_argument('--title', default=None, help='plot title prefix')
    return p


@roman_cmdlog.logged('roman-stars')
def main(argv=None):
    import roman_catalog_plots as cp
    args = build_parser().parse_args(argv)
    t0 = time.time()
    root = os.path.abspath(args.root)
    out = args.out_dir or os.path.join(root, 'analysis', 'stars')
    os.makedirs(out, exist_ok=True)
    cache = os.path.join(out, 'cache')
    cuts = {'min_snr': args.min_snr, 'edge': args.edge, 'max_chi2r': args.max_chi2r,
            'saturated': not args.no_saturated, 'bs_neighbours': args.keep_bs_neighbours,
            'zp_fallback': not args.no_zp_fallback, 'crowded': not args.no_crowded}
    stage = None
    if args.count or args.slurm_array:
        if args.no_cache:
            raise SystemExit('[roman_stars] --count/--slurm-array need the cache')
        k = args.task if args.task is not None else os.environ.get('SLURM_ARRAY_TASK_ID')
        if args.slurm_array and k is None:
            raise SystemExit('[roman_stars] --slurm-array: no --task or SLURM_ARRAY_TASK_ID')
        stage = ('count', args.chunk) if args.count else ('task', args.chunk, int(k))
    recs, det = collect(root, programs=args.programs,
                        filters=args.filters.split(',') if args.filters else None,
                        cuts=cuts, workers=args.workers, threads=args.io_threads,
                        cache_dir=None if args.no_cache else cache,
                        after=args.after, before=args.before, stage=stage)
    if stage:
        return
    if not len(det['ra']):
        raise SystemExit('[roman_stars] no good stellar detections found')
    filters = cp.filter_order(sorted({r['filter'] for r in recs}))
    det['filt'] = np.array([filters.index(r['filter']) for r in recs],
                           np.int8)[det['exp']]
    stars, star_of = match_all(det, filters, cell_deg=args.cell_deg, radius=args.match_radius,
                               workers=args.workers)
    stars = finish_stars(stars, star_of, det, recs, filters)
    zp_off = relative_repeat(stars, star_of, det, filters)
    if not args.no_gaia:
        os.makedirs(cache, exist_ok=True)
        add_gaia(stars, det, star_of, recs, cache_dir=os.path.join(cache, 'gaia_cones'),
                 g_limit=args.gaia_g_limit, radius=args.gaia_radius, workers=args.gaia_workers,
                 source=args.gaia_source)
        surveys = [s for s in args.surveys.split(',') if s and s != 'none']
        try:
            add_archive(stars, cache_dir=os.path.join(cache, 'gaia_archive'), surveys=surveys)
        except Exception as e:
            _log(f'WARNING Gaia archive query failed ({type(e).__name__}: {e}); '
                 f'no BP/parallax/GSP-Phot/2MASS columns')

    write_stars(stars, filters, os.path.join(out, 'stars_catalog.csv'))
    write_rows(exposure_table(recs, det, star_of, stars, filters, zp_off),
               os.path.join(out, 'stars_exposures.csv'))
    write_rows(program_table(recs, det, star_of, stars, filters),
               os.path.join(out, 'stars_programs.csv'))
    write_rows(sca_table(recs, det, star_of, stars, filters),
               os.path.join(out, 'stars_scas.csv'))
    var = variables(stars, filters)
    write_stars(stars, filters, os.path.join(out, 'stars_variables.csv'), rows=var)
    if args.detections:
        write_detections(det, star_of, recs, stars, filters,
                         os.path.join(out, 'stars_detections.csv'))
    cut_tot = {r: int(sum(e[f'cut_{r}'] for e in recs)) for r in CUT_REASONS}
    with open(os.path.join(out, 'stars_cuts.json'), 'w') as f:
        json.dump({'root': root, 'cuts': cuts, 'sat_masked_frac': SAT_MASKED,
                   'n_exposures': len(recs), 'n_read': int(sum(e['n_read'] for e in recs)),
                   'n_kept': int(sum(e['n_kept'] for e in recs)), 'removed_by': cut_tot,
                   'n_stars': int(len(stars['ra'])), 'filters': filters}, f, indent=1)

    if not args.no_plots:
        only = set(args.only.split(',')) if args.only else set(PLOTS)
        bad = only - set(PLOTS)
        if bad:
            raise SystemExit(f'[roman_stars] unknown plot(s) {",".join(bad)}; '
                             f'choose from {",".join(PLOTS)}')
        title = args.title or f'{len(set(r["program"] for r in recs))} program(s)'
        if any(r.get('zp_fallback') for r in recs) and cuts['zp_fallback']:
            title = f'[zp_ab {ZP_FALLBACK} fallback in some SCAs: not calibrated]\n{title}'
        kw = {'title': title}
        P = lambda name: os.path.join(out, f'stars_{name}.png')     # noqa: E731
        if 'cmd' in only:
            plot_cmd(stars, filters, P('cmd'), max_err=args.max_err, **kw)
        if 'cmd_programs' in only:
            plot_cmd_programs(stars, filters, P('cmd_programs'), max_err=args.max_err, **kw)
        if 'gaia_cmd' in only:
            plot_gaia_cmd(stars, P('gaia_cmd'), **kw)
        rows = []
        if 'gaia' in only:
            rows += [dict(r, ref='gaia_g') for r in
                     plot_vs_gaia(stars, filters, P('vs_gaia'), max_err=args.max_err, **kw)]
        if 'tmass' in only:
            rows += [dict(r, ref='2mass') for r in
                     plot_vs_2mass(stars, filters, P('vs_2mass'), max_err=args.max_err, **kw)]
        if 'ps1' in only:
            rows += [dict(r, ref='ps1') for r in
                     plot_vs_ps1(stars, filters, P('vs_ps1'), max_err=args.max_err, **kw)]
        if rows:
            write_rows(rows, os.path.join(out, 'stars_color_terms.csv'))
        if 'teff' in only:
            plot_teff(stars, filters, P('teff'), max_err=args.max_err, **kw)
        if 'counts' in only:
            plot_counts(stars, filters, P('counts'), **kw)
        if 'repeat' in only:
            plot_repeat(stars, filters, P('repeat'), **kw)
        if 'sky' in only:
            plot_sky(stars, P('sky'), **kw)
    _log(f'done: {len(stars["ra"])} stars, {len(var)} variable candidate(s), '
         f'{time.time() - t0:.0f} s -> {out}')


if __name__ == '__main__':
    main()
