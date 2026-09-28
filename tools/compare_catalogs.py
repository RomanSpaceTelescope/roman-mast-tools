"""Regression harness for roman-phot: run the per-SCA pipeline from any code
tree on cached/MAST SCAs, then compare two runs catalog by catalog.

There is no test suite; this is the check that a speedup is output-identical
(or, for a result-changing change, how much it moves the catalogs).

    # 1. run a code tree (one subprocess per SCA, CLI defaults, STPSF off)
    python tools/compare_catalogs.py run --tree ../base --out runs/base perf20
    python tools/compare_catalogs.py run --tree .       --out runs/new  perf20 \\
        --cli="--fwhm-detect-start 2.0"
    # 2. compare: exact first (rows, values, dtypes, meta, bkg maps); if not
    #    exact, rows added/removed, class changes and flux-difference percentiles
    python tools/compare_catalogs.py compare runs/base runs/new
    # 3. stage times side by side
    python tools/compare_catalogs.py timing runs/base runs/new

SCAs are `visit_id:exposure:sca`, or the name of a set in SCA_SETS. Arrays
come from notebooks/nb_common's .npz cache; SCAs not cached are streamed from
MAST into the first --cache-dir (needs $MAST_API_TOKEN, the astroquery fork
with MastMissions.read_product, and CRDS_SERVER_URL/CRDS_PATH for STPSF).
"""
import argparse
import json
import os
import pickle
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parent.parent
CATALOGS = ('point_table', 'ext_table', 'bright_star_table', 'artifact_table')
CLASS_OF = {'point_table': 'point', 'ext_table': 'extended',
            'bright_star_table': 'bright', 'artifact_table': 'artifact'}
BKG_MAPS = ('bkg_map_fit', 'bkg_map_residual', 'bkg_map_full_fit', 'bkg_map_full_residual')

# The 20 SCAs used to validate #13 (all WFI04, exposure 1 unless noted).
SCA_SETS = {
    'lmc': ['0102801001001003001:1:4', '0102801001001003001:2:4', '0102801002001003001:1:4',
            '0102803004001003001:1:4', '0102803004001006001:1:4', '0102804005001001001:1:4'],
    'hilat': ['0102001002001001001:1:4', '0102001002001005001:1:4', '0102001002001005001:2:4',
              '0102001002001005001:3:4', '0102001002001005001:4:4'],
    'nep': ['0103101001001002001:1:4', '0103101001001008001:1:4', '0103102002001002001:1:4',
            '0103102002001007001:1:4'],
    'mast5': ['0104701001001003001:1:4', '0104701001001007001:1:4', '0104701001001009001:1:4',
              '0105401002001001001:1:4', '0105401002001001002:1:4'],
}
SCA_SETS['perf20'] = SCA_SETS['lmc'] + SCA_SETS['hilat'] + SCA_SETS['nep'] + SCA_SETS['mast5']
# One SCA per regime, for quick checks.
SCA_SETS['quick3'] = ['0102801001001003001:1:4', '0104701001001007001:1:4',
                      '0102001002001005001:1:4']


def expand(specs):
    out = []
    for s in specs:
        out.extend(SCA_SETS.get(s, [s]))
    return out


def stem(spec):
    vid, exp, sca = spec.split(':')[:3]
    return f'{vid}_{int(exp):04d}_sca{int(sca):02d}'


# ---------------------------------------------------------------- run one SCA

def _run_one(a):
    """In a fresh interpreter: import roman_phot from --tree and run one SCA."""
    tree = str(Path(a.tree).resolve())
    sys.path[:0] = [tree, tree + '/notebooks']
    import warnings
    warnings.simplefilter('ignore')
    import contextlib
    import io
    import shlex
    import roman_phot as rph
    import nb_common as nb
    if not rph.__file__.startswith(tree):
        raise SystemExit(f'roman_phot imported from {rph.__file__}, not {tree}')

    vid, exp, sca = a.spec.split(':')
    z = None
    for cdir in a.cache_dir:
        if nb.cache_path(vid, exp, sca, cdir).exists():
            z = nb.load_sca(vid, int(exp), int(sca), cache_dir=cdir)
            break
    if z is None:
        z = nb.load_sca(vid, int(exp), int(sca), cache_dir=a.cache_dir[0])

    args = rph.build_parser().parse_args(['--no-stpsf'] + shlex.split(a.cli or ''))
    pk = rph.phot_kwargs_from_args(args)
    bk = rph.bkg_kwargs_from_args(args)
    timer = rph.StageTimer(a.spec)
    sink = io.StringIO()
    t0 = time.perf_counter()
    with contextlib.redirect_stdout(sink):
        res = rph._phot_sca_core(
            z['data'], z['dq'], z['err'], z['detector'], int(sca), phot_kwargs=pk,
            bkg_kwargs=bk, image_mosaic=False, quiet=True,
            conversion_megajanskys=z['photcal'], use_mjy=True, filter_name=z['filter'],
            start_time=z['start_time'], pixel_area=z['pixel_area'], wcs_hdr=z['wcs_hdr'],
            timer=timer)
    wall = time.perf_counter() - t0

    out = Path(a.out)
    t = timer.as_dict()
    t.update(wall=wall, spec=a.spec, filter=z['filter'], cli=a.cli or '',
             stage_errors=[e['error'] for e in res['stage_errors']],
             diag={k: (v.item() if isinstance(v, np.generic) else v)
                   for k, v in res['diag'].items()
                   if isinstance(v, (int, float, str, bool, np.generic))})
    (out / f'{stem(a.spec)}_timing.json').write_text(json.dumps(t, indent=1, default=str))
    with open(out / f'{stem(a.spec)}_cats.pkl', 'wb') as f:
        pickle.dump({k: res[k] for k in CATALOGS + BKG_MAPS}, f)
    (out / f'{stem(a.spec)}_stdout.txt').write_text(sink.getvalue())


def cmd_run(a):
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    for spec in expand(a.specs):
        done = out / f'{stem(spec)}_timing.json'
        if done.exists() and not a.force:
            print(f'{spec}: already done', flush=True)
            continue
        cmd = [sys.executable, __file__, '_one', '--tree', a.tree, '--out', a.out,
               '--spec', spec, '--cli=' + (a.cli or '')]
        for c in a.cache_dir:
            cmd += ['--cache-dir', c]
        t0 = time.perf_counter()
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode:
            why = (f'killed by signal {-r.returncode} (out of memory?)' if r.returncode < 0
                   else f'exit {r.returncode}')
            print(f'{spec}: FAILED, {why}\n{r.stderr[-3000:]}', flush=True)
            continue
        t = json.loads(done.read_text())
        print(f'{spec} {t["filter"]}: {t["wall"]:.1f} s, peak {t["peak_rss_mb"]:.0f} MB '
              f'(process {time.perf_counter() - t0:.0f} s) errors={t["stage_errors"]}', flush=True)


# ------------------------------------------------------------------ compare

def _max_rel(x, y):
    with np.errstate(invalid='ignore', divide='ignore'):
        d = np.abs(y - x) / np.maximum(np.abs(x), np.abs(y))
    d = d[np.isfinite(d)]
    return float(d.max()) if len(d) else 0.0


def exact(a, b, rtol=0.0):
    """'identical', or which columns differ. Float columns within rtol
    (relative, NaNs in the same places) count as equal."""
    if a is None or b is None:
        return 'identical' if (a is None) == (b is None) else 'one is None'
    if a.colnames != b.colnames:
        return f'columns differ: {sorted(set(a.colnames) ^ set(b.colnames))}'
    if len(a) != len(b):
        return f'{len(a)} vs {len(b)} rows'
    bad = []
    for c in a.colnames:
        x, y = np.asarray(a[c]), np.asarray(b[c])
        if x.dtype != y.dtype:
            bad.append(f'{c} (dtype {x.dtype} vs {y.dtype})')
        elif x.dtype.kind == 'f':
            if not np.array_equal(x, y, equal_nan=True):
                nan_same = np.array_equal(np.isnan(x), np.isnan(y))
                r = _max_rel(x.astype(float), y.astype(float))
                if not nan_same or r > rtol:
                    bad.append(f'{c} (max rel {r:.2g}{"" if nan_same else ", NaNs differ"})')
        elif not np.array_equal(x, y):
            bad.append(c)
    # 'date' is the table's creation time
    if ({k: v for k, v in a.meta.items() if k != 'date'} !=
            {k: v for k, v in b.meta.items() if k != 'date'}):
        bad.append('meta')
    return 'identical' if not bad else 'differ: ' + ', '.join(bad)


def _xy(t):
    for cx, cy in (('x_centroid', 'y_centroid'), ('xcentroid', 'ycentroid'), ('x', 'y')):
        if cx in t.colnames:
            return np.column_stack([np.asarray(t[cx], float), np.asarray(t[cy], float)])
    raise KeyError(f'no position columns in {t.colnames}')


def _match(pa, pb, tol):
    """Row pairs (ia, ib) within tol px, and the unmatched rows of each side."""
    from scipy.spatial import cKDTree
    oka = np.flatnonzero(np.all(np.isfinite(pa), 1))
    okb = np.flatnonzero(np.all(np.isfinite(pb), 1))
    if not len(oka) or not len(okb):
        return np.array([], int), np.array([], int), oka, okb
    d, j = cKDTree(pb[okb]).query(pa[oka], distance_upper_bound=tol)
    hit = np.isfinite(d)
    ia, ib = oka[hit], okb[j[hit]]
    return ia, ib, np.setdiff1d(np.arange(len(pa)), ia), np.setdiff1d(np.arange(len(pb)), ib)


def quantify(a, b, tol):
    ia, ib, oa, ob = _match(_xy(a), _xy(b), tol)
    res = dict(rows_a=len(a), rows_b=len(b), matched=len(ia), only_a=len(oa), only_b=len(ob))
    for fc in ('flux_corrected', 'flux', 'flux_kron'):
        if fc in a.colnames and fc in b.colnames and len(ia):
            fa, fb = np.asarray(a[fc], float)[ia], np.asarray(b[fc], float)[ib]
            with np.errstate(invalid='ignore', divide='ignore'):
                rel = np.abs(fb - fa) / np.abs(fa)
            rel = rel[np.isfinite(rel)]
            if len(rel):
                res[f'{fc}_rel_p50_p99_max'] = [float(np.median(rel)),
                                                float(np.percentile(rel, 99)), float(rel.max())]
            break
    return res


def class_changes(A, B, tol):
    def allrows(C):
        xy, cls = [], []
        for k in CATALOGS:
            t = C[k]
            if t is not None and len(t):
                xy.append(_xy(t))
                cls.append(np.full(len(t), CLASS_OF[k]))
        return (np.vstack(xy), np.concatenate(cls)) if xy else (np.zeros((0, 2)), np.array([]))
    pa, ca = allrows(A)
    pb, cb = allrows(B)
    ia, ib, oa, ob = _match(pa, pb, tol)
    ch = ca[ia] != cb[ib]
    return dict(changes={f'{x}->{y}': n for (x, y), n in Counter(zip(ca[ia][ch], cb[ib][ch])).items()},
                only_a=dict(Counter(ca[oa])), only_b=dict(Counter(cb[ob])),
                n_rows_a=len(pa), n_changed=int(ch.sum()) + len(oa) + len(ob))


def compare_one(pa, pb, tol=0.5, rtol=0.0, rtol_bkg=0.0):
    A = pickle.load(open(pa, 'rb'))
    B = pickle.load(open(pb, 'rb'))
    rep = {}
    for k in CATALOGS:
        e = exact(A[k], B[k], rtol)
        rep[k] = e
        if e != 'identical' and A[k] is not None and B[k] is not None and len(A[k]) and len(B[k]):
            rep[k + '_diff'] = quantify(A[k], B[k], tol)
    for k in BKG_MAPS:
        x, y = A.get(k), B.get(k)
        if x is None or y is None:
            rep[k] = 'identical' if (x is None) == (y is None) else 'one is None'
        elif np.array_equal(x, y, equal_nan=True):
            rep[k] = 'identical'
        else:
            with np.errstate(invalid='ignore', divide='ignore'):
                r = np.nanmax(np.abs(y - x) / np.maximum(np.abs(x), 1e-30))
            rep[k] = 'identical' if r <= rtol_bkg else f'max rel diff {r:.3g}'
    if any(rep[k] != 'identical' for k in CATALOGS):
        rep['classes'] = class_changes(A, B, tol)
    return rep


def cmd_compare(a):
    da, db = Path(a.a), Path(a.b)
    stems = sorted({p.name[:-9] for p in da.glob('*_cats.pkl')} &
                   {p.name[:-9] for p in db.glob('*_cats.pkl')})
    n_same = 0
    reports = {}
    for s in stems:
        rep = compare_one(da / f'{s}_cats.pkl', db / f'{s}_cats.pkl', a.tol, a.rtol, a.rtol_bkg)
        reports[s] = rep
        same = all(rep[k] == 'identical' for k in CATALOGS + BKG_MAPS)
        n_same += same
        if same:
            print(f'{s}: identical')
        else:
            print(f'{s}:')
            for k, v in rep.items():
                if v != 'identical':
                    print(f'  {k}: {v}')
    print(f'\n{n_same}/{len(stems)} SCAs identical (catalogs + bkg maps)')
    if a.json:
        Path(a.json).write_text(json.dumps(reports, indent=1, default=str))
    return 0 if n_same == len(stems) else 1


# ------------------------------------------------------------------- timing

def _stage_totals(p):
    t = json.loads(Path(p).read_text())
    agg = Counter()
    for s in t['stages']:
        agg[s['stage']] += s['wall_s']
    return t, agg


def cmd_timing(a):
    dirs = [Path(d) for d in a.dirs]
    stems = sorted(set.intersection(*[{p.name[:-12] for p in d.glob('*_timing.json')}
                                      for d in dirs]))
    grand = [Counter() for _ in dirs]
    for s in stems:
        rows = [_stage_totals(d / f'{s}_timing.json') for d in dirs]
        walls = '  '.join(f'{t["wall"]:7.1f}' for t, _ in rows)
        print(f'{s} {rows[0][0]["filter"]:5s} wall {walls}')
        if a.stages:
            for st in sorted(set().union(*[g.keys() for _, g in rows]), key=lambda k: -rows[0][1][k]):
                print(f'    {st:22s}' + '  '.join(f'{g[st]:7.2f}' for _, g in rows))
        for i, (t, g) in enumerate(rows):
            grand[i]['wall'] += t['wall']
            grand[i].update(g)
    print('\nTotal over', len(stems), 'SCAs:')
    for st in sorted(grand[0].keys(), key=lambda k: -grand[0][k]):
        print(f'    {st:22s}' + '  '.join(f'{g[st]:8.1f}' for g in grand))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    sub = ap.add_subparsers(dest='cmd', required=True)
    default_cache = [os.environ.get('ROMAN_PHOT_CACHE', str(REPO / 'notebooks' / 'cache'))]

    r = sub.add_parser('run', help='run the per-SCA pipeline from a code tree')
    r.add_argument('specs', nargs='+', help='vid:exp:sca or a set name: ' + ', '.join(SCA_SETS))
    r.add_argument('--tree', default=str(REPO), help='repo checkout to import roman_phot from')
    r.add_argument('--out', required=True)
    r.add_argument('--cache-dir', action='append', help='.npz caches, searched in order; '
                   'MAST downloads land in the first (default notebooks/cache)')
    r.add_argument('--cli', default='', help='extra roman-phot flags, e.g. --cli="--share-bkg"')
    r.add_argument('--force', action='store_true', help='rerun SCAs already in --out')

    o = sub.add_parser('_one')
    o.add_argument('--tree', required=True)
    o.add_argument('--out', required=True)
    o.add_argument('--spec', required=True)
    o.add_argument('--cache-dir', action='append')
    o.add_argument('--cli', default='')

    c = sub.add_parser('compare', help='compare two run directories')
    c.add_argument('a')
    c.add_argument('b')
    c.add_argument('--tol', type=float, default=0.5,
                   help='position match for the row/class diffs, px (a re-deblended source '
                        'moves by a few 0.01 px; default %(default)s)')
    c.add_argument('--rtol', type=float, default=0.0,
                   help='relative tolerance for float catalog columns (rows, ints, strings, '
                        'classes stay exact)')
    c.add_argument('--rtol-bkg', type=float, default=0.0, help='bkg-map relative tolerance')
    c.add_argument('--json', help='write the full report here')

    t = sub.add_parser('timing', help='stage times of one or more run directories')
    t.add_argument('dirs', nargs='+')
    t.add_argument('--stages', action='store_true', help='per-SCA stage breakdown')

    a = ap.parse_args(argv)
    if getattr(a, 'cache_dir', None) is None and a.cmd in ('run', '_one'):
        a.cache_dir = default_cache
    return {'run': cmd_run, '_one': _run_one, 'compare': cmd_compare,
            'timing': cmd_timing}[a.cmd](a)


if __name__ == '__main__':
    sys.exit(main())
