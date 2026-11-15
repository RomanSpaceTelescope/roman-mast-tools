# Candidate pages on the decontaminated light curves: drizzle cutout (target, 3 nearest neighbours, 3 constant stars
# 8-13 px away marked) | target light curve | the 6 others stacked with offsets, same time axis, rms in the label.
#   python cand_pages.py [LCDIR [OUTNAME]]   -> var/<OUTNAME, default figs_decontam>/page_<id>.png
#   M13_DITHER=0: no per-pointing correction (use it for DIA light curves)
import os, sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

V = Path(__file__).resolve().parent; S = V.parent
sys.path.insert(0, '/home/mrizzo/roman-mast-tools/notebooks')
import m13_lc_tools as lct

HALF = 15
lcdir = Path(sys.argv[1]) if len(sys.argv) > 1 else S / 'phot/lc_r2.5_decontam'
d = np.load(lcdir / 'lightcurves.npz', allow_pickle=True)
lc = lct.load(lcdir, master=S / 'master_sca02.csv', dither_correct=os.environ.get('M13_DITHER', '1') != '0')     # dither-corrected ratios, as lct.show
t = lc.t_h
variables = set(d['variables']) if 'variables' in d.files else set()
m = pd.read_csv(S / 'master_sca02.csv', usecols=['x_nat', 'y_nat', 'flux_nat', 'saturated'])
x, y, fl = m.x_nat.values, m.y_nat.values, m.flux_nat.values
vs = pd.read_csv(V / 'var_stats.csv')
vs['score'] = vs.std_obs / (1.25 * vs.rms_exp / np.sqrt(72))
pool = vs[(vs.score < 2) & vs.iso & ~vs.near_saturated & (vs.coverage > 0.95) & (vs.flux_nat > 50) & ~vs.id.isin(variables)]
cands = pd.read_csv(V / 'candidates_final.csv')
out = V / (sys.argv[2] if len(sys.argv) > 2 else 'figs_decontam'); out.mkdir(exist_ok=True)
o = np.argsort(t); nb = len(t) // 6
tb = t[o][:nb * 6].reshape(nb, 6).mean(1)
binned = lambda r: np.nanmedian(r[o][:nb * 6].reshape(nb, 6), 1)
rms = lambda r: (lambda q: (q[1] - q[0]) / 2)(np.nanpercentile(r, [16, 84]))
norm = lambda k: lc.R[k] / np.nanmedian(lc.R[k])

for c in cands.itertuples():
    i = int(c.id)
    dd = np.hypot(x - x[i], y - y[i])
    near = [k for k in np.argsort(dd)[1:40] if fl[k] > 10 and fl[k] > 30 and np.isfinite(lc.R[k]).mean() > 0.5][:3]
    dp = np.hypot(pool.x_nat - x[i], pool.y_nat - y[i])
    ring = pool[(dp > 8) & (dp < 13) & ~pool.id.isin(near)]
    if len(ring) < 6:   # crowded or sparse: wider ring, looser cuts
        loose = vs[(vs.score < 3) & ~vs.near_saturated & (vs.coverage > 0.9) & (vs.flux_nat > 30) & ~vs.id.isin(variables)
                   & ~vs.id.isin(near) & (vs.id != i)]
        dl = np.hypot(loose.x_nat - x[i], loose.y_nat - y[i])
        ring = pd.concat([ring, loose[(dl > 6) & (dl < 15)]]).drop_duplicates('id')
    # three edge stars spread in angle, flux closest to the target's within each third of the circle
    ang = np.arctan2(ring.y_nat - y[i], ring.x_nat - x[i])
    edge = []
    for s in range(3):
        sec = ring[(ang >= -np.pi + s * 2 * np.pi / 3) & (ang < -np.pi + (s + 1) * 2 * np.pi / 3)]
        if len(sec):
            edge.append(int(sec.id.values[np.argmin(np.abs(np.log(sec.flux_nat.values / max(fl[i], 1))))]))
    for k in ring.sort_values('flux_nat', ascending=False).id:   # fill to 3 if a sector was empty
        if len(edge) >= 3: break
        if int(k) not in edge: edge.append(int(k))
    fig = plt.figure(figsize=(15, 8))
    gs = fig.add_gridspec(2, 2, width_ratios=(1, 2.6), height_ratios=(1, 2.2), hspace=.3, wspace=.12)
    ax_im = fig.add_subplot(gs[:, 0]); ax_t = fig.add_subplot(gs[0, 1]); ax_o = fig.add_subplot(gs[1, 1], sharex=ax_t)
    im, ext = lct.drizzle_cutout(x[i], y[i], half=HALF)
    lo, hi = np.nanpercentile(im, [5, 99.7])
    ax_im.imshow(np.arcsinh((im - lo) / (0.05 * (hi - lo))), origin='lower', cmap='gray', extent=ext)
    ax_im.plot(x[i], y[i], '+', color='C3', ms=14, mew=1.5)
    cols = {}
    for n, k in enumerate(near):
        cols[k] = f'C{n + 1}'; ax_im.plot(x[k], y[k], 's', mfc='none', mec=cols[k], ms=10, mew=1.3)
    for n, k in enumerate(edge):
        cols[k] = ['c', 'm', 'y'][n]; ax_im.plot(x[k], y[k], 'o', mfc='none', mec=cols[k], ms=12, mew=1.3)
    ax_im.set_title(f'#{i} ×4 drizzle (native px)\nsquares: nearest, circles: constant edge stars', fontsize=9)
    r = norm(i)
    if np.isfinite(r).any():
        ax_t.plot(t, r, '.', ms=2, color='0.6'); ax_t.plot(tb, binned(r), 'o-', ms=3, color='C3')
        q = np.nanpercentile(r, [0.5, 99.5]); ax_t.set_ylim(q[0] - 0.05 * np.ptp(q) - .005, q[1] + 0.05 * np.ptp(q) + .005)
    ax_t.set_title(f'#{i} {c.type}: {c.signal}  ({fl[i]:.0f} DN/s, rms {rms(r) * 100:.2f} %)', fontsize=9)
    ax_t.set_ylabel('flux / median')
    # others: offset by 1.5 × the target's full range so all are on the same scale as the target
    span = max(np.nanpercentile(r, 99.5) - np.nanpercentile(r, 0.5), 0.05) if np.isfinite(r).any() else 0.2
    for n, k in enumerate(near + edge):
        rk = norm(k); off = -1.2 * span * n
        ax_o.plot(t, rk + off, '.', ms=1.5, color=cols[k], alpha=.35)
        ax_o.plot(tb, binned(rk) + off, '-', color=cols[k], lw=1.2)
        kind = 'nearest' if k in near else 'edge'
        ax_o.text(1.005, 1 + off, f'#{k} {kind}\n{dd[k]:.1f} px, {fl[k]:.0f} DN/s\nrms {rms(rk) * 100:.2f} %',
                  transform=ax_o.get_yaxis_transform(), fontsize=7, va='center', color=cols[k])
    ax_o.set_ylim(1 - 1.2 * span * (len(near + edge) - 1) - 0.8 * span, 1 + 0.8 * span)
    ax_o.set_yticks([]); ax_o.set_xlabel('hours since first exposure')
    ax_o.set_title('neighbours and constant stars near the cutout edge (same scale as the target, offset)', fontsize=9)
    fig.savefig(out / f'page_{i}.png', dpi=90, bbox_inches='tight'); plt.close(fig)
    print(i, 'near', near, 'edge', edge, flush=True)
