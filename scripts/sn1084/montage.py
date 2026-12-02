"""Candidates x epochs montage of epoch-mosaic cut-outs, stretch set by each candidate's own peak.
  python scripts/sn1084/montage.py --cids a,b,c --name final13 [--half 20]"""
import argparse, os, sys, numpy as np, pandas as pd
from astropy.io import fits
sys.path.insert(0, os.path.dirname(__file__)); from events import epoch_tile_paths
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 8})
ap = argparse.ArgumentParser(); ap.add_argument('--root', default='/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/transients')
ap.add_argument('--cids', required=True); ap.add_argument('--name', default='montage'); ap.add_argument('--half', type=int, default=20)
ap.add_argument('--out', default='/home/mrizzo/roman-mast-tools/notes/figures/sn1084/real'); a = ap.parse_args(); H = a.half
cd = pd.read_csv(f'{a.root}/events/candidates.csv').set_index('cid')
lc = pd.read_csv(f'{a.root}/events/lightcurves.csv'); lc['plan'] = lc.plan.astype(str).str.zfill(2); lc['s'] = lc.dflux / lc.dflux_err
paths = epoch_tile_paths(a.root); plans = sorted(paths, key=lambda p: lc[lc.plan == p].mjd.min()); t0 = lc.mjd.min()
cids = [int(c) for c in a.cids.split(',')]
fig, ax = plt.subplots(len(cids), len(plans), figsize=(1.25 * len(plans), 1.35 * len(cids)), squeeze=False)
for r, cid in enumerate(cids):
    c = cd.loc[cid]; X0, Y0 = int(c.tile[1:3]) * 4096, int(c.tile[4:6]) * 4096; ix, iy = int(round(c.x - X0)), int(round(c.y - Y0))
    cuts = {}
    for p in plans:
        f = paths[p].get(c.tile)
        if f is None: continue
        with fits.open(f, memmap=True) as h:
            s = np.array(h[0].data[max(iy - H, 0):iy + H + 1, max(ix - H, 0):ix + H + 1], float); n = np.array(h['NEXP'].data[max(iy - H, 0):iy + H + 1, max(ix - H, 0):ix + H + 1])
        s[n == 0] = np.nan; cuts[p] = s - np.nanmedian(s)
    pk = max(np.nanmax(v[H - 2:H + 3, H - 2:H + 3]) if v.shape == (2 * H + 1,) * 2 and np.isfinite(v[H - 2:H + 3, H - 2:H + 3]).any() else 0 for v in cuts.values())
    noise = np.nanmedian([1.4826 * np.nanmedian(np.abs(v - np.nanmedian(v))) for v in cuts.values()])
    for j, p in enumerate(plans):
        A = ax[r, j]; A.set_xticks([]); A.set_yticks([])
        if p in cuts: A.imshow(cuts[p], origin='lower', cmap='gray_r', vmin=-2 * noise, vmax=max(pk, 5 * noise), interpolation='nearest')
        A.add_patch(plt.Circle((H, H), 3.5, fill=False, color='#d62728', lw=.7))
        s = lc[(lc.cid == cid) & (lc.plan == p)].s
        A.set_title(f'{s.iloc[0]:.0f}σ' if len(s) else '', fontsize=7, color='#d62728' if len(s) and s.iloc[0] >= 3 else 'k', pad=1)
        if r == 0: A.text(0.5, 1.35, f'plan {p}\nday {lc[lc.plan == p].mjd.min() - t0:.0f}', transform=A.transAxes, ha='center', fontsize=7)
    ax[r, 0].set_ylabel(f'#{cid}\n{c.peak_mag:.1f} AB', fontsize=7)
fig.suptitle('PID 1084 F158: survivors of every veto, 4.4″ cut-outs; title = forced light-curve S/N', y=0.995, fontsize=9)
fig.tight_layout(); fig.savefig(f'{a.out}/{a.name}_montage.png', dpi=110)
