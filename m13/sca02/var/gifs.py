# Snapshot GIFs of candidates + known variables: one frame per visit (first exposure), L2 data + dumo cutout,
# difference from the median frame, and the light curve with the frame's time marked.
#   gifs.py cut     reads each L2 file once, writes cutouts.npz
#   gifs.py render  [LCDIR]  writes gifs/<label>.gif (light curve from LCDIR, default phot/lc_r2.5)
import sys, re
from pathlib import Path
import numpy as np, pandas as pd

V = Path(__file__).resolve().parent
S = V.parent
L2 = Path('/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/l2_mast/F146_wfi02')
HALF = 15

# known variables (incl. saturated ones: their light shows in the cutout even without a light curve)
KNOWN = {349666: 'NGC6205-206_RRLyr', 523288: 'V5_RRLyr', 507760: 'NGC6205-806_RRLyr', 349648: 'V2_WVir',
         496000: 'PK3_faint_neighbour', 481244: 'n481245_faint_neighbour'}


def targets():
    c = pd.read_csv(V / 'candidates_final.csv')
    lab = {int(r.id): f"{int(r.id)}_{re.sub('[^A-Za-z0-9]+', '', r.type)}"
           + (f"_{re.sub('[^A-Za-z0-9]+', '', r.catalogue.replace('known', ''))}" if r.catalogue.startswith('known') else '')
           for r in c.itertuples()}
    lab.update({k: f'{k}_{v}' for k, v in KNOWN.items()})
    return lab


def frames():
    d = np.load(S / 'phot/lc_r2.5/lightcurves.npz', allow_pickle=True)
    exps = d['exps'].astype(str)
    first = {}
    for j, e in enumerate(exps):
        first.setdefault(e[:19], j)
    return np.array(sorted(first.values())), exps, d['mjd']


def cut():
    import asdf
    from scipy.ndimage import map_coordinates
    lab = targets(); ids = np.array(sorted(lab))
    js, exps, mjd = frames()
    m = pd.read_csv(S / 'master_sca02.csv', usecols=['x_nat', 'y_nat'])
    P = np.load(S / 'phot/lc_r2.5/positions.npz')
    X, Y = P['X'], P['Y']
    xr, yr = m.x_nat.values, m.y_nat.values
    n = 2 * HALF + 1
    out = np.full((len(ids), len(js), n, n), np.nan, np.float32)
    cen = np.zeros((len(ids), len(js), 2), np.float32)
    for c, j in enumerate(js):
        # per-exposure shift from all stars (saturated stars may have no position of their own)
        ok = np.isfinite(X[:, j])
        sx, sy = np.median(X[ok, j] - xr[ok]), np.median(Y[ok, j] - yr[ok])
        with asdf.open(L2 / f'r{exps[j]}_wfi02_f146_cal.asdf', lazy_load=True, memmap=False) as af:
            im = np.asarray(af['roman']['data'], np.float32) + np.asarray(af['roman']['dumo'], np.float32)
        for t, i in enumerate(ids):
            x = X[i, j] if np.isfinite(X[i, j]) else xr[i] + sx
            y = Y[i, j] if np.isfinite(Y[i, j]) else yr[i] + sy
            # resample onto a grid centred on the star's WCS position (integer cuts jump by up to 0.5 px
            # between dithers); bilinear so bad (NaN) pixels stay local
            g = np.arange(-HALF, HALF + 1)
            if HALF + 1 <= x < im.shape[1] - HALF - 1 and HALF + 1 <= y < im.shape[0] - HALF - 1:
                yy, xx = np.meshgrid(y + g, x + g, indexing='ij')
                out[t, c] = map_coordinates(im, [yy, xx], order=1, cval=np.nan)
            x0, y0 = x - HALF, y - HALF
            cen[t, c] = x - x0, y - y0
        print(f'{c + 1}/{len(js)} {exps[j]}', flush=True)
    np.savez(V / 'cutouts.npz', ids=ids, js=js, cut=out, cen=cen)


def render(lcdir):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    from matplotlib.animation import FuncAnimation, PillowWriter
    lab = targets()
    q = np.load(V / 'cutouts.npz')
    ids, js, C, cen = q['ids'], q['js'], q['cut'], q['cen']
    d = np.load(lcdir / 'lightcurves.npz', allow_pickle=True)
    F, mjd = d['F'], d['mjd']; t = (mjd - mjd[0]) * 24
    outdir = V / 'gifs' / lcdir.name; outdir.mkdir(parents=True, exist_ok=True)
    m = pd.read_csv(S / 'master_sca02.csv', usecols=['x_nat', 'y_nat', 'flux_nat'])
    vs = pd.read_csv(V / 'var_stats.csv')
    vs['score'] = vs.std_obs / (1.25 * vs.rms_exp / np.sqrt(72))
    variables = set(d['variables']) if 'variables' in d.files else set()
    pool = vs[(vs.score < 2) & vs.iso & ~vs.near_saturated & (vs.coverage > 0.95) & (vs.flux_nat > 50)
              & ~vs.id.isin(variables)]
    for a, i in enumerate(ids):
        # comparison: a constant star near the cutout edge (8-13 px), flux closest to the target's
        dist = np.hypot(pool.x_nat - m.x_nat[i], pool.y_nat - m.y_nat[i])
        cand = pool[(dist > 8) & (dist < 13)]
        if not len(cand):
            cand = pool[(dist > 5) & (dist < 14)]
        comp = None
        if len(cand):
            comp = int(cand.id.values[np.argmin(np.abs(np.log(cand.flux_nat.values / max(m.flux_nat[i], 1))))])
            cxy = cen[a, 0] + np.array([m.x_nat[comp] - m.x_nat[i], m.y_nat[comp] - m.y_nat[i]])
        cube = C[a]
        med = np.nanmedian(cube, 0)
        lo, hi = np.nanpercentile(med, [5, 99.7])
        diff = cube - med
        dl = np.nanpercentile(np.abs(diff), 99) or 1
        r = F[i] / np.nanmedian(F[i])
        fig = plt.figure(figsize=(11, 3.6))
        gs = fig.add_gridspec(1, 3, width_ratios=(1, 1, 2.2), wspace=.25)
        a0, a1, a2 = fig.add_subplot(gs[0]), fig.add_subplot(gs[1]), fig.add_subplot(gs[2])
        stretch = lambda im: np.arcsinh((im - lo) / (0.05 * (hi - lo))) / np.arcsinh(1 / 0.05)
        i0 = a0.imshow(stretch(cube[0]), origin='lower', cmap='gray', vmin=0, vmax=1)
        i1 = a1.imshow(diff[0], origin='lower', cmap='RdBu_r', vmin=-dl, vmax=dl)
        for ax in (a0, a1):
            ax.plot(*cen[a, 0], '+', color='C1', ms=10, mew=1.2); ax.set_xticks([]); ax.set_yticks([])
            if comp is not None:
                ax.plot(*cxy, 'o', mfc='none', mec='c', ms=9, mew=1.2)
        a0.set_title('L2 data + dumo', fontsize=9); a1.set_title(f'minus median (±{dl:.0f} DN/s)', fontsize=9)
        lims = []
        if np.isfinite(r).any():
            a2.plot(t, r, '.', ms=2, color='0.5', label=f'target #{int(i)} ({m.flux_nat[i]:.0f} DN/s)')
            lims.append(np.nanpercentile(r, [0.5, 99.5]))
        else:
            a2.text(.5, .5, 'no light curve (saturated)', ha='center', transform=a2.transAxes)
        if comp is not None:
            rc = F[comp] / np.nanmedian(F[comp])
            a2.plot(t, rc, '.', ms=2, color='c', alpha=.7, label=f'comparison #{comp} ({m.flux_nat[comp]:.0f} DN/s)')
            lims.append(np.nanpercentile(rc, [0.5, 99.5]))
        if lims:
            lo2, hi2 = min(l[0] for l in lims), max(l[1] for l in lims); pad = 0.1 * (hi2 - lo2) + 0.005
            a2.set_ylim(lo2 - pad, hi2 + pad)
            a2.legend(fontsize=7, markerscale=3, loc='lower left')
        a2.set_xlabel('hours'); a2.set_ylabel('flux / median')
        vl = a2.axvline(t[js[0]], color='C3')
        fig.suptitle(lab[int(i)], fontsize=10)

        def upd(f):
            i0.set_data(stretch(cube[f])); i1.set_data(diff[f]); vl.set_xdata([t[js[f]]] * 2)
            return i0, i1, vl
        FuncAnimation(fig, upd, frames=len(js), blit=False).save(outdir / f'{lab[int(i)]}.gif', writer=PillowWriter(fps=8), dpi=70)
        plt.close(fig)
        print(lab[int(i)], flush=True)


if __name__ == '__main__':
    if sys.argv[1] == 'cut':
        cut()
    else:
        render(Path(sys.argv[2]) if len(sys.argv) > 2 else S / 'phot/lc_r2.5')
