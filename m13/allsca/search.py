# Transit/eclipse search over the whole SCA02 with m13_lc_tools, on the clean bright-but-unsaturated set:
#   not saturated / near_saturated, iso (no master neighbour > 0.3x within 2 px), M13_FMIN < flux_nat <
#   M13_FMAX (default 200-5000 DN/s: above ~5000 the cores saturate within 66 s and jump x1.9),
#   > 80 % of exposures, star / aperture light > M13_MINFRAC (0.3).
#   M13_DITHER=0: no per-pointing (dither) correction, for DIA light curves (their reference is already per pointing);
#   M13_ISO=0: no isolation cut (DIA: crowded stars too).
#   python search.py search     SLURM task K of M13_NTASK: stars[K::N] -> <lc>/search/part_KK.csv
#   python search.py report     merge parts, candidates, completeness (injections), figures, summary.txt
import os, sys, glob, json, time
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.table import Table, vstack
sys.path.insert(0, '/home/mrizzo/roman-mast-tools/notebooks')
import m13_lc_tools as lct

import sys as _s; _s.path.insert(0, str(Path(__file__).resolve().parent)); import common as _C   # all-SCA copy (m13_allsca_plan.md)
W = _C.S
LCDIR = Path(os.environ['M13_LCDIR']) if 'M13_LCDIR' in os.environ else \
    W / os.environ.get('M13_PHOT', 'phot') / f'lc_r{os.environ.get("M13_R", "2.5")}'
FMIN, FMAX = float(os.environ.get('M13_FMIN', 200)), float(os.environ.get('M13_FMAX', 5000))
MINFRAC = float(os.environ.get('M13_MINFRAC', 0.3))
SD = LCDIR / 'search'; SD.mkdir(exist_ok=True)
_stk = sorted(W.glob(f'stack/*/sca_{_C.SCA:02d}.fits'))
if _stk:                                   # viewer cutouts from the observation-4 native stack
    lct.configure(_C.SCA, _stk[0], oversample=1)
DITHER = os.environ.get('M13_DITHER', '1') == '1'
ISO = os.environ.get('M13_ISO', '1') == '1'


def selection(lc):
    d = np.load(LCDIR / 'lightcurves.npz')
    frac = d['star_light'] / d['aperture_light']
    iso = np.array([str(v) == 'True' for v in lc.m['iso']]) if ISO else np.ones(len(lc.m), bool)
    fn = np.asarray(lc.m['flux_nat'], float)
    sel = lc.clean & iso & (fn > FMIN) & (fn < FMAX) & (lc.nobs > 0.8 * len(lc.exps)) & (frac > MINFRAC)
    return np.flatnonzero(sel), frac


def tile_of(lc):
    return (np.clip(lc.y // 512, 0, 7) * 8 + np.clip(lc.x // 512, 0, 7)).astype(int)


def do_search():
    K = int(os.environ.get('SLURM_ARRAY_TASK_ID', 0)); NT = int(os.environ.get('M13_NTASK', 1))
    lc = lct.load(LCDIR, master=W / 'master.csv', dither_correct=DITHER)
    sel, _ = selection(lc)
    st = sel[K::NT]
    t0 = time.time()
    c = lct.search(lc, stars=st)
    c.write(SD / f'part_{K:02d}.csv', overwrite=True)
    print(f'task {K}: {len(st)} of {len(sel)} selected stars, {time.time() - t0:.0f} s')


def report():
    lc = lct.load(LCDIR, master=W / 'master.csv', dither_correct=DITHER)
    sel, frac = selection(lc)
    parts = sorted(SD.glob('part_*.csv'))
    cand = vstack([Table.read(p) for p in parts])
    cand.write(LCDIR / 'transit_search_clean.csv', overwrite=True)
    lines = [f'light curves {LCDIR}', f'{len(lc.m)} master sources, selection {len(sel)} '
             f'(clean, {"iso" if ISO else "any isolation"}, dither correction {DITHER}, {FMIN:g}-{FMAX:g} DN/s, > 80 % coverage, star/aperture light > {MINFRAC}), searched {len(cand)} '
             f'from {len(parts)} parts']
    edges, thr = lct.false_alarm_threshold(cand, 1e-3)
    cc = lct.candidates(cand, frac=1e-3)
    cc = cc[np.asarray(cc['depth']) < 1]
    cc.write(LCDIR / 'candidates_clean.csv', overwrite=True)
    lines.append(f'candidates (frac 1e-3, vetted, depth < 1): {len(cc)}')
    # dips vs brightenings above SNR 10 per magnitude
    mb = np.nanpercentile(cand['mag_inst'], np.linspace(0, 100, 7))
    for a, b in zip(mb[:-1], mb[1:]):
        s = (cand['mag_inst'] >= a) & (cand['mag_inst'] <= b)
        lines.append(f'  mag_inst {a:6.2f}..{b:6.2f}: n {s.sum():6d}, dips SNR>10 {(cand["snr"][s] > 10).sum():5d}, '
                     f'brightenings SNR>10 {(cand["snr_up"][s] > 10).sum():5d}, median rms {np.median(cand["rms"][s]):.4f}')
    # rms vs flux per tile (robust rms per exposure of the selection)
    tt = tile_of(lc)
    fn = np.asarray(lc.m['flux_nat'], float)
    rows = []
    for t in range(64):
        for lo, hi in ((300, 700), (700, 1500), (1500, 3000), (3000, 5000)):
            s = sel[(tt[sel] == t) & (fn[sel] > lo) & (fn[sel] < hi)]
            if len(s) >= 10:
                rows.append(dict(tile=t, fmin=lo, fmax=hi, n=len(s), rms=float(np.median(lc.sig[s]))))
    rt = Table(rows) if rows else Table(names=('tile', 'fmin', 'fmax', 'n', 'rms'), dtype=(int, int, int, int, float))
    rt.write(LCDIR / 'rms_per_tile.csv', overwrite=True)
    for lo in (300, 700, 1500, 3000):
        r = rt[rt['fmin'] == lo]
        if len(r):
            lines.append(f'  rms {lo}-{r["fmax"][0]} DN/s per tile: median {np.median(r["rms"]):.4f}, '
                         f'range {r["rms"].min():.4f}-{r["rms"].max():.4f} over {len(r)} tiles')
    fig, ax = plt.subplots(1, 2, figsize=(13, 5))
    ok = np.isfinite(lc.sig) & lc.clean
    ax[0].scatter(fn[ok], lc.sig[ok], s=.2, c='0.6', rasterized=True)
    ax[0].scatter(fn[sel], lc.sig[sel], s=.3, c='C0', rasterized=True)
    ax[0].set(xscale='log', yscale='log', xlabel='flux_nat (DN/s)', ylabel='robust rms per exposure',
              title='clean (grey), searched selection (blue)'); ax[0].set_ylim(1e-3, 1)
    im = np.full((8, 8), np.nan)
    for r in rt[rt['fmin'] == 700]:
        im[r['tile'] // 8, r['tile'] % 8] = r['rms']
    p = ax[1].imshow(im * 100, origin='lower', cmap='viridis'); plt.colorbar(p, ax=ax[1], label='rms % (700-1500 DN/s)')
    ax[1].set(title='rms per 512-px tile', xlabel='tile col (x)', ylabel='tile row (y)')
    plt.tight_layout(); fig.savefig(LCDIR / 'rms_vs_flux.png', dpi=90); plt.close(fig)
    # completeness: inject boxes into real light curves of the selection
    rng = np.random.default_rng(1)
    res = []
    for depth in (0.005, 0.01, 0.02, 0.05):
        for dur in (30, 120):
            st = rng.choice(sel, min(400, len(sel)), replace=False)
            lci, t0 = lct.inject(lc, st, depth, dur)
            c = lct.search(lci, stars=st, periodic=False)
            ib = np.clip(np.digitize(c['mag_inst'], edges) - 1, 0, len(thr) - 1)
            hit = (c['snr'] > thr[ib]) & (np.abs(c['t0_h'] - np.array([t0[k] for k in c['id']])) < dur / 60)
            res += [(depth, dur, m_, h) for m_, h in zip(c['mag_inst'], hit)]
    res = np.array(res, float)
    Table(res, names=('depth', 'dur_min', 'mag_inst', 'recovered')).write(LCDIR / 'completeness.csv', overwrite=True)
    lines.append('completeness (recovered fraction, brightest / middle / faintest third of the selection):')
    tb = np.nanpercentile(res[:, 2], [0, 33.3, 66.7, 100])
    for depth in (0.005, 0.01, 0.02, 0.05):
        for dur in (30, 120):
            s = (res[:, 0] == depth) & (res[:, 1] == dur)
            ib = np.clip(np.digitize(res[s, 2], tb) - 1, 0, 2)
            lines.append(f'  {100 * depth:4.1f} % {dur:3d} min: ' + ' / '.join(f'{res[s, 3][ib == k].mean():.2f}' for k in range(3)))
    figs = LCDIR / 'figs'; figs.mkdir(exist_ok=True)
    for row in cc[:40]:
        try:
            lct.show(lc, int(row['id']), event=row, save=figs / f'cand_{int(row["id"])}.png'); plt.close('all')
        except Exception as e:
            lines.append(f'  show failed for {row["id"]}: {e}')
    if len(cc):
        lines.append('top candidates: ' + ', '.join(f'#{int(r["id"])} snr {r["snr"]:.1f} depth {r["depth"]:.3f}' for r in cc[:20]))
    txt = '\n'.join(lines)
    print(txt)
    open(LCDIR / 'summary.txt', 'w').write(txt + '\n')


if __name__ == '__main__':
    {'search': do_search, 'report': report}[sys.argv[1]]()
