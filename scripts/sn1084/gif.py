"""Animated GIFs of candidates through the F158 epochs (60x60 px = 6.5" cut-outs from the epoch mosaics).
One GIF per candidate (image + light curve with the current epoch marked) and one 2x3 grid GIF of all.
  python scripts/sn1084/gif.py --cids 18695,9524,18841,2272,18934,12514 [--half 30]"""
import argparse, os, sys, numpy as np, pandas as pd
from astropy.io import fits
sys.path.insert(0, os.path.dirname(__file__)); from events import epoch_tile_paths
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
plt.rcParams.update({'font.family': 'serif', 'font.size': 9})
ap = argparse.ArgumentParser(); ap.add_argument('--root', default='/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/transients')
ap.add_argument('--cids', required=True); ap.add_argument('--half', type=int, default=30)
ap.add_argument('--out', default='notes/figures/sn1084/real/gif'); ap.add_argument('--name', default='sn_like_grid'); ap.add_argument('--no-single', action='store_true'); a = ap.parse_args()
os.makedirs(a.out, exist_ok=True); H = a.half
cd = pd.read_csv(f'{a.root}/events/candidates.csv').set_index('cid')
lc = pd.read_csv(f'{a.root}/events/lightcurves.csv'); lc['plan'] = lc.plan.astype(str).str.zfill(2)
paths = epoch_tile_paths(a.root); plans = sorted(paths, key=lambda p: lc[lc.plan == p].mjd.min())
t0 = lc.mjd.min(); cids = [int(c) for c in a.cids.split(',')]
cut = {}
for cid in cids:
    c = cd.loc[cid]; X0, Y0 = int(c.tile[1:3]) * 4096, int(c.tile[4:6]) * 4096
    ix, iy = int(round(c.x - X0)), int(round(c.y - Y0)); cut[cid] = {}
    for p in plans:
        f = paths[p].get(c.tile)
        if f is None: continue
        with fits.open(f, memmap=True) as h:
            s = np.array(h[0].data[iy - H:iy + H + 1, ix - H:ix + H + 1], float)
            n = np.array(h['NEXP'].data[iy - H:iy + H + 1, ix - H:ix + H + 1])
        s[n == 0] = np.nan; cut[cid][p] = s - np.nanmedian(s)
def stretch(cid):
    allv = np.concatenate([v.ravel() for v in cut[cid].values()])
    return np.nanpercentile(allv, 1), np.nanpercentile(allv, 99.7)
def mjd(p): return lc[lc.plan == p].mjd.min() - t0
def draw_img(ax, cid, p, lim):
    ax.clear(); s = cut[cid].get(p)
    ax.imshow(s if s is not None else np.full((2 * H + 1,) * 2, np.nan), origin='lower', cmap='gray_r',
              vmin=lim[0], vmax=lim[1], interpolation='nearest')
    ax.add_patch(plt.Circle((H, H), 4.5, fill=False, color='#d62728', lw=1))
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_title(f'#{cid}   plan {p}   day {mjd(p):.1f}' + ('' if s is not None else '  (not observed)'), fontsize=9)
    ax.plot([3, 3 + 1 / 0.108], [3, 3], color='k', lw=2); ax.text(3, 5, '1″', fontsize=8)
# per-candidate GIFs
for cid in ([] if a.no_single else cids):
    l = lc[lc.cid == cid].sort_values('mjd'); lim = stretch(cid)
    fig, (a0, a1) = plt.subplots(1, 2, figsize=(8, 3.8), gridspec_kw={'width_ratios': [1, 1.3]})
    def frame(i, cid=cid, l=l, lim=lim, a0=a0, a1=a1):
        p = plans[i]; draw_img(a0, cid, p, lim); a1.clear()
        a1.errorbar(l.mjd - t0, l.dflux * 1e3, l.dflux_err * 1e3, fmt='o-', color='#d62728', ms=4, lw=1)
        a1.axhline(0, color='k', lw=.5); a1.axvline(mjd(p), color='#1f77b4', lw=1.5)
        a1.set_xlabel('days since 2026-10-01'); a1.set_ylabel('F158 ΔF (10⁻³ MJy/sr·px)')
        c = cd.loc[cid]; a1.set_title(f'RA {c.ra:.5f}  Dec {c.dec:+.5f}  peak {c.peak_mag:.1f} AB', fontsize=9)
        fig.tight_layout()
    FuncAnimation(fig, frame, frames=len(plans)).save(f'{a.out}/cand_{cid}.gif', writer=PillowWriter(fps=1.2), dpi=90)
    plt.close(fig)
# grid GIF of all
nc = 3; nr = int(np.ceil(len(cids) / nc))
fig, axs = plt.subplots(nr, nc, figsize=(3.2 * nc, 3.3 * nr)); axs = np.atleast_1d(axs).ravel()
lims = {cid: stretch(cid) for cid in cids}
def gframe(i):
    for ax, cid in zip(axs, cids): draw_img(ax, cid, plans[i], lims[cid])
    fig.suptitle(f'PID 1084 F158 epoch mosaics — plan {plans[i]}, day {mjd(plans[i]):.1f}'); fig.tight_layout()
FuncAnimation(fig, gframe, frames=len(plans)).save(f'{a.out}/{a.name}.gif', writer=PillowWriter(fps=1.2), dpi=90)
print('wrote', a.out)
