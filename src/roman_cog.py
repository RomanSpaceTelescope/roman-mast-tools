"""roman-cog: per-exposure aperture corrections from each exposure's own stars.

roman-phot measures point sources in a fixed 3.75 px aperture with a static STPSF
ap_corr, so when the PSF changes (1043: EP3 P4 -> P5, EE80 -5 % to +4 % per SCA)
the measured flux changes with it. roman-trend --ee-correct rescales by the EE of
the exposure's own ePSF, but that ePSF is normalised over its own footprint and
misses light moved into or out of the far wings.

This tool re-reads the L2 data of each (exposure, SCA), takes bright isolated
unsaturated point sources from roman-phot's catalogue and measures them in the
small aperture and in larger ones (same sky annulus for all), and writes per
(exposure, SCA) the median ratio F(r_small)/F(R) for every R. roman-trend
--cog-correct turns that into a flux factor (median ratio over the filter and
SCA's exposures / this exposure's ratio).

    roman-cog PROGRAM_DIR --count [--select ...]        # number of tasks (exposures)
    sbatch --array=0-N slurm/run_tool.sbatch roman-cog PROGRAM_DIR --slurm-array
    roman-cog PROGRAM_DIR --merge                       # -> analysis/cog/cog_ratios.csv
    roman-cog PROGRAM_DIR --workers 8                   # everything in one process
"""
import argparse
import glob
import json
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np

import roman_cmdlog

RADII = (3.75, 5.0, 7.5, 10.0, 15.0)      # px; the first = roman-phot's aperture
ANNULUS = (20.0, 30.0)                    # px, sky for every radius
ISOLATION = 25.0                          # px: no other detection this close
BRIGHTER_FRAC = 0.01                      # ... with more than this fraction of the flux


def _log(msg):
    print(f'[roman-cog] {msg}', flush=True)


def exposure_dirs(program_dir, select=None):
    """Exposure folders (F-filter roman-phot outputs), optionally visit_id prefixes."""
    out = []
    for d in sorted(glob.glob(os.path.join(program_dir, 'exposures', '*_*_f*'))):
        lab = os.path.basename(d)
        if not os.path.isdir(d) or not glob.glob(os.path.join(d, f'{lab}_point_sources.csv')):
            continue
        if select and not any(lab.startswith(s) for s in select):
            continue
        out.append(d)
    return out


def pick_stars(pts, others, *, min_snr, max_stars, edge, n=4088):
    """Bright isolated point sources of one SCA: index into `pts`."""
    from scipy.spatial import cKDTree
    x, y = pts['x'].to_numpy(float), pts['y'].to_numpy(float)
    f = pts['flux_bkgsub'].to_numpy(float)
    ok = ((pts['class'] == 'point').to_numpy() & (pts['snr'].to_numpy(float) >= min_snr)
          & np.isfinite(x) & np.isfinite(y) & (f > 0)
          & (x > edge) & (y > edge) & (x < n - 1 - edge) & (y < n - 1 - edge))
    if 'psf_masked_frac' in pts:
        ok &= ~(pts['psf_masked_frac'].to_numpy(float) > 0)
    if 'bs_flag' in pts:
        ok &= pts['bs_flag'].fillna('').astype(str).eq('').to_numpy()
    ax, ay, af = [x], [y], [f]
    for t in others:
        if len(t):
            fx = t['flux_bkgsub'] if 'flux_bkgsub' in t else t.get('segment_flux', np.inf + 0 * t['x'])
            ax.append(t['x'].to_numpy(float)); ay.append(t['y'].to_numpy(float))
            af.append(np.nan_to_num(np.asarray(fx, float), nan=np.inf))
    ax, ay, af = map(np.concatenate, (ax, ay, af))
    tree = cKDTree(np.column_stack([ax, ay]))
    for i in np.flatnonzero(ok):
        for j in tree.query_ball_point([x[i], y[i]], ISOLATION):
            if (ax[j] != x[i] or ay[j] != y[i]) and af[j] > BRIGHTER_FRAC * f[i]:
                ok[i] = False
                break
    idx = np.flatnonzero(ok)
    return idx[np.argsort(-f[idx])][:max_stars]


def measure(data, bad, x, y, radii=RADII, annulus=ANNULUS, max_bad_frac=0.02):
    """Sky-subtracted flux in each radius (rows = stars). Bad pixels outside the
    smallest radius count as sky (a few cosmic rays / hot pixels in the wings);
    NaN for a star with a bad pixel inside the smallest radius or more than
    `max_bad_frac` of the largest one bad. Exact-overlap photutils apertures."""
    from photutils.aperture import CircularAperture, CircularAnnulus, ApertureStats
    from astropy.stats import SigmaClip
    pos = np.column_stack([x, y])
    sky = ApertureStats(data, CircularAnnulus(pos, *annulus), mask=bad,
                        sigma_clip=SigmaClip(3.0, maxiters=5)).median
    d0 = np.where(bad, 0.0, data)
    b = bad.astype(float)
    out = np.empty((len(x), len(radii)))
    for k, r in enumerate(radii):
        ap = CircularAperture(pos, r)
        s = ApertureStats(d0, ap, sum_method='exact').sum
        nb = ApertureStats(b, ap, sum_method='exact').sum      # bad pixels -> sky
        out[:, k] = s + sky * nb - sky * ap.area
        if k == 0:
            reject = nb > 0
        if k == len(radii) - 1:
            reject |= nb > max_bad_frac * ap.area
    out[reject | ~np.isfinite(sky)] = np.nan
    return out


def run_sca(exp_dir, sca, tabs, args, missions=None):
    import roman_catalog_force as rcf
    import roman_fits
    lab = os.path.basename(exp_dir)
    pts = tabs['pts'][tabs['pts'].sca == sca]
    others = [t[t.sca == sca] for t in tabs['others']]
    row = dict(exp_label=lab, sca=sca, filter=lab[-4:], n_cand=0, n_stars=0)
    idx = pick_stars(pts, others, min_snr=args.min_snr, max_stars=args.max_stars,
                     edge=max(RADII[-1], ANNULUS[1]) + 2)
    row['n_cand'] = len(idx)
    if len(idx) < args.min_stars:
        row['status'] = 'few_stars'
        return row, None
    a = rcf.stream_sca(rcf.cal_filename(lab, sca), sca, server=args.server,
                       missions=missions, dumo=args.dumo)
    if a is None:
        row['status'] = 'stream_failed'
        return row, None
    data = a['data'].astype(float)
    if args.dumo and a.get('dumo') is not None:
        data = data + a['dumo']
    bad = ~np.isfinite(data)
    if a.get('dq') is not None:
        bad |= (a["dq"] & (roman_fits.STACK_BAD_BITS | 2)) != 0   # 2 = SATURATED
    p = pts.iloc[idx]
    fl = measure(data, bad, p['x'].to_numpy(float), p['y'].to_numpy(float))
    good = np.isfinite(fl).all(1) & (fl[:, -1] > 0)
    row['n_stars'] = int(good.sum())
    stars = None
    if good.sum():
        stars = p[['x', 'y', 'flux_bkgsub', 'snr']].iloc[np.flatnonzero(good)].copy()
        for k, r in enumerate(RADII):
            stars[f'flux_r{r:g}'] = fl[good, k]
        stars.insert(0, 'sca', sca)
        stars.insert(0, 'exp_label', lab)
    if good.sum() < args.min_stars:
        row['status'] = 'few_good'
        return row, stars
    for k, r in enumerate(RADII[1:], 1):
        q = fl[good, 0] / fl[good, k]
        med = np.median(q)
        row[f'ratio_r{r:g}'] = med
        row[f'ratio_r{r:g}_err'] = 1.2533 * 1.4826 * np.median(np.abs(q - med)) / np.sqrt(len(q))
    row['status'] = 'ok'
    return row, stars


def _read_tabs(exp_dir):
    import pandas as pd
    lab = os.path.basename(exp_dir)
    rd = lambda s, c: (pd.read_csv(os.path.join(exp_dir, f'{lab}_{s}.csv'),     # noqa: E731
                                   usecols=lambda k: k in c)
                       if os.path.exists(os.path.join(exp_dir, f'{lab}_{s}.csv')) else pd.DataFrame(columns=list(c)))
    pts = rd('point_sources', {'x', 'y', 'sca', 'class', 'snr', 'flux_bkgsub', 'psf_masked_frac', 'bs_flag'})
    others = [rd(s, {'x', 'y', 'sca', 'flux_bkgsub', 'segment_flux'})
              for s in ('bright_stars', 'extended_sources', 'artifacts')]
    return dict(pts=pts, others=[t for t in others if {'x', 'y', 'sca'} <= set(t.columns)])


def run_exposure(exp_dir, args, parts_dir):
    import pandas as pd
    import roman_phot
    lab = os.path.basename(exp_dir)
    t0 = time.time()
    tabs = _read_tabs(exp_dir)
    scas = args.scas or sorted(int(s) for s in tabs['pts'].sca.dropna().unique())
    missions = roman_phot._worker_missions(args.server)
    with ThreadPoolExecutor(args.workers) as pool:
        res = list(pool.map(lambda s: run_sca(exp_dir, s, tabs, args, missions), scas))
    rows = pd.DataFrame([r for r, _ in res])
    stars = [s for _, s in res if s is not None]
    os.makedirs(parts_dir, exist_ok=True)
    rows.to_csv(os.path.join(parts_dir, f'{lab}_ratios.csv.tmp'), index=False)
    os.replace(os.path.join(parts_dir, f'{lab}_ratios.csv.tmp'), os.path.join(parts_dir, f'{lab}_ratios.csv'))
    if stars:
        pd.concat(stars).to_csv(os.path.join(parts_dir, f'{lab}_stars.csv.gz'), index=False)
    _log(f'{lab}: {int((rows.status == "ok").sum())}/{len(rows)} SCAs ok, '
         f'{int(rows.n_stars.sum())} stars, {time.time() - t0:.0f} s')


def merge(out_dir, parts_dir):
    import pandas as pd
    f = sorted(glob.glob(os.path.join(parts_dir, '*_ratios.csv')))
    if not f:
        _log(f'no parts in {parts_dir}')
        return 1
    t = pd.concat([pd.read_csv(x) for x in f], ignore_index=True)
    t = t.sort_values(['exp_label', 'sca']).reset_index(drop=True)
    path = os.path.join(out_dir, 'cog_ratios.csv')
    t.to_csv(path, index=False)
    _log(f'wrote {path}: {len(t)} (exposure, SCA) rows from {len(f)} exposures, '
         f'{int((t.status == "ok").sum())} ok')
    return 0


def build_parser():
    ap = argparse.ArgumentParser(prog='roman-cog', description=__doc__.split('\n\n')[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('program_dir')
    ap.add_argument('--out-dir', help='default PROGRAM_DIR/analysis/cog')
    ap.add_argument('--select', nargs='+', metavar='PREFIX',
                    help='exposure labels starting with any of these (e.g. 0104303 0104304)')
    ap.add_argument('--scas', type=int, nargs='+')
    ap.add_argument('--min-snr', type=float, default=100.0)
    ap.add_argument('--max-stars', type=int, default=150, help='brightest N per SCA')
    ap.add_argument('--min-stars', type=int, default=10)
    ap.add_argument('--dumo', action='store_true', help='measure data + dumo (aper_dumo fluxes)')
    ap.add_argument('--workers', type=int, default=6, help='SCA threads per exposure')
    ap.add_argument('--server', default=None)
    ap.add_argument('--overwrite', action='store_true')
    g = ap.add_mutually_exclusive_group()
    g.add_argument('--count', action='store_true', help='print the number of exposures to do')
    g.add_argument('--slurm-array', action='store_true', help='one exposure per SLURM_ARRAY_TASK_ID')
    g.add_argument('--merge', action='store_true')
    return ap


@roman_cmdlog.logged('roman-cog')
def main(argv=None):
    args = build_parser().parse_args(argv)
    out_dir = args.out_dir or os.path.join(args.program_dir, 'analysis', 'cog')
    parts = os.path.join(out_dir, 'parts')
    if args.merge:
        return merge(out_dir, parts)
    dirs = exposure_dirs(args.program_dir, args.select)
    if not args.overwrite:
        dirs = [d for d in dirs if not os.path.exists(
            os.path.join(parts, f'{os.path.basename(d)}_ratios.csv'))]
    if args.count or args.slurm_array:
        list_path = os.path.join(out_dir, 'todo.json')
        if args.count:
            os.makedirs(out_dir, exist_ok=True)
            json.dump([os.path.abspath(d) for d in dirs], open(list_path, 'w'))
            print(len(dirs))
            return 0
        todo = json.load(open(list_path))
        i = int(os.environ['SLURM_ARRAY_TASK_ID'])
        if i >= len(todo):
            return 0
        run_exposure(todo[i], args, parts)
        return 0
    _log(f'{len(dirs)} exposures to do')
    for d in dirs:
        run_exposure(d, args, parts)
    return merge(out_dir, parts)


if __name__ == '__main__':
    sys.exit(main())
